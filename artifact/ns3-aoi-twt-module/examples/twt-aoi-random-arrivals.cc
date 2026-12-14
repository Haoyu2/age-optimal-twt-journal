/*
 * Copyright (c) 2026
 *
 * SPDX-License-Identifier: GPL-2.0-only
 */

/**
 * @file
 *
 * Single-station validation of the random-arrival AoI closed forms.
 *
 * The STA's source generates samples as a Poisson process of rate lambda
 * and keeps only the freshest one. Before each TWT service period the
 * station enqueues a fresh copy of that sample either always ("always"
 * policy) or only if the sample has not been delivered yet ("whennew"
 * policy); with the transmit-when-new policy the TwtPowerSaveManager
 * skips service periods with nothing queued (SkipEmptySp), so energy is
 * spent per delivered event rather than per period. A copy that failed
 * in its SP expires from the MAC queue before the next SP (queue
 * MaxDelay < wake interval), so the station always transmits its freshest
 * sample: the one-packet "freshest-first" buffer of the model.
 *
 * Measured: time-average AoI at the AP (exact sawtooth integration on the
 * generation timestamps), mean age at delivery, fraction of service
 * periods in which the STA woke. Predicted (journal extension, random
 * arrivals): always-transmit E[A] = delta + T (1/p - 1/2) + 1/lambda;
 * transmit-when-new E[A] = delta + E[X^2]/(2 E[X]) + E[Z'] and awake
 * fraction (1/p) / (1/q + 1/p - 1), q = 1 - exp(-lambda T).
 */

#include "ns3/applications-module.h"
#include "ns3/core-module.h"
#include "ns3/internet-module.h"
#include "ns3/mobility-module.h"
#include "ns3/network-module.h"
#include "ns3/seq-ts-header.h"
#include "ns3/wifi-module.h"

#include <cmath>
#include <iomanip>
#include <iostream>
#include <limits>
#include <map>

using namespace ns3;

NS_LOG_COMPONENT_DEFINE("TwtAoiRandomArrivals");

/// Exact integrator of the AoI sawtooth process at the receiver.
struct AoiTracker
{
    Time lastEvent;      ///< time of the last reception
    Time ageAtLast;      ///< age right after the last reception
    double areaSec2{0};  ///< accumulated integral of the age process [s^2]
    Time firstEvent;     ///< time of the first reception
    uint64_t rxCount{0}; ///< number of receptions
    Time delaySum;       ///< sum of ages at delivery (fresh deliveries only)
    uint64_t freshCount{0}; ///< deliveries that lowered the age
    double peakSumSec{0}; ///< sum of the ages just before fresh (informative) deliveries
    uint64_t peakCount{0}; ///< number of such peaks (fresh deliveries after the first)

    /**
     * Account for a status update received now.
     * @param genTime the generation (sampling) time carried by the update
     */
    void Update(Time genTime)
    {
        Time now = Simulator::Now();
        Time newAge = now - genTime;
        if (rxCount == 0)
        {
            firstEvent = now;
            ageAtLast = newAge;
            lastEvent = now;
            ++rxCount;
            ++freshCount;
            delaySum += newAge;
            return;
        }
        double elapsed = (now - lastEvent).GetSeconds();
        areaSec2 += elapsed * ageAtLast.GetSeconds() + elapsed * elapsed / 2;
        Time grown = ageAtLast + (now - lastEvent);
        if (newAge < grown)
        {
            // a fresher sample: the age drops. The age just before this
            // informative delivery is a peak of the conventional peak AoI
            // (stale duplicates do not reset the age and are not peaks).
            peakSumSec += grown.GetSeconds();
            ++peakCount;
            ageAtLast = newAge;
            delaySum += newAge;
            ++freshCount;
        }
        else
        {
            // stale duplicate: the age keeps growing
            ageAtLast = grown;
        }
        lastEvent = now;
        ++rxCount;
    }

    /**
     * Close the integral and return the time-average AoI.
     * @return the time-average AoI between the first and last accounted instants
     */
    Time GetMeanAoi()
    {
        if (rxCount < 2)
        {
            return Time::Max();
        }
        Time now = Simulator::Now();
        double elapsed = (now - lastEvent).GetSeconds();
        double area = areaSec2 + elapsed * ageAtLast.GetSeconds() + elapsed * elapsed / 2;
        return Seconds(area / (now - firstEvent).GetSeconds());
    }
};

AoiTracker g_aoi;                      ///< the AoI tracker
std::map<std::string, Time> g_phyTime; ///< accumulated time per PHY state (STA)
uint64_t g_sleepIntervals = 0;         ///< number of SLEEP intervals (= dozes between wakes)
Time g_spAnchor;                       ///< SP grid anchor (for the in-SP delay)
Time g_spPeriod;                       ///< SP period
Time g_inSpDelaySum;                   ///< sum over receptions of (now - SP start)
uint64_t g_inSpDelayCount = 0;         ///< receptions counted

/// Packet tag carrying the generation time of a sample (for delivery tracking).
class SampleTag : public Tag
{
  public:
    /**
     * @brief Get the type ID.
     * @return the object TypeId
     */
    static TypeId GetTypeId()
    {
        static TypeId tid = TypeId("SampleTag").SetParent<Tag>().AddConstructor<SampleTag>();
        return tid;
    }

    TypeId GetInstanceTypeId() const override
    {
        return GetTypeId();
    }

    uint32_t GetSerializedSize() const override
    {
        return 8;
    }

    void Serialize(TagBuffer i) const override
    {
        i.WriteU64(m_gen);
    }

    void Deserialize(TagBuffer i) override
    {
        m_gen = i.ReadU64();
    }

    void Print(std::ostream& os) const override
    {
        os << "gen=" << m_gen;
    }

    uint64_t m_gen{0}; ///< generation time in nanoseconds
};

/**
 * Error model corrupting only frames larger than a size threshold, with one
 * verdict per coherence window (per-SP block fading).
 */
class DataFrameErrorModel : public ErrorModel
{
  public:
    /**
     * @brief Get the type ID.
     * @return the object TypeId
     */
    static TypeId GetTypeId()
    {
        static TypeId tid = TypeId("DataFrameErrorModelRa")
                                .SetParent<ErrorModel>()
                                .AddConstructor<DataFrameErrorModel>();
        return tid;
    }

    DataFrameErrorModel()
        : m_rng(CreateObject<UniformRandomVariable>())
    {
    }

    /**
     * Configure the model.
     * @param rate the corruption probability for matching frames
     * @param sizeThreshold corrupt only frames larger than this many bytes
     * @param coherenceTime block fading window (one verdict per window)
     */
    void Configure(double rate, uint32_t sizeThreshold, Time coherenceTime)
    {
        m_rate = rate;
        m_sizeThreshold = sizeThreshold;
        m_coherenceTime = coherenceTime;
    }

  private:
    bool DoCorrupt(Ptr<Packet> p) override
    {
        if (p->GetSize() <= m_sizeThreshold)
        {
            return false;
        }
        auto window = Simulator::Now().GetNanoSeconds() / m_coherenceTime.GetNanoSeconds();
        if (window != m_lastWindow)
        {
            m_lastWindow = window;
            m_verdict = m_rng->GetValue() < m_rate;
        }
        return m_verdict;
    }

    void DoReset() override
    {
    }

    double m_rate{0};                        ///< corruption probability per window
    uint32_t m_sizeThreshold{150};           ///< minimum frame size to corrupt
    Ptr<UniformRandomVariable> m_rng;        ///< random source
    Time m_coherenceTime{MilliSeconds(100)}; ///< block fading window
    int64_t m_lastWindow{-1};                ///< index of the last fading window seen
    bool m_verdict{false};                   ///< current window verdict
};

/**
 * Source with Poisson sample arrivals and a one-sample (freshest-first)
 * buffer, enqueuing a copy of the freshest sample just before each SP
 * according to the configured policy.
 */
class FreshestSampleApp : public Application
{
  public:
    /**
     * @brief Get the type ID.
     * @return the object TypeId
     */
    static TypeId GetTypeId()
    {
        static TypeId tid =
            TypeId("FreshestSampleApp")
                .SetParent<Application>()
                .AddConstructor<FreshestSampleApp>()
                .AddAttribute("Remote",
                              "Destination address",
                              AddressValue(),
                              MakeAddressAccessor(&FreshestSampleApp::m_remote),
                              MakeAddressChecker())
                .AddAttribute("Rate",
                              "Sample arrival rate lambda (per second)",
                              DoubleValue(10.0),
                              MakeDoubleAccessor(&FreshestSampleApp::m_lambda),
                              MakeDoubleChecker<double>(0.0))
                .AddAttribute("WhenNew",
                              "Transmit-when-new policy (enqueue only undelivered samples)",
                              BooleanValue(false),
                              MakeBooleanAccessor(&FreshestSampleApp::m_whenNew),
                              MakeBooleanChecker())
                .AddAttribute("PacketSize",
                              "Payload bytes",
                              UintegerValue(100),
                              MakeUintegerAccessor(&FreshestSampleApp::m_size),
                              MakeUintegerChecker<uint32_t>(1))
                .AddAttribute("SpAnchor",
                              "Absolute time of an SP start (grid anchor)",
                              TimeValue(Seconds(1)),
                              MakeTimeAccessor(&FreshestSampleApp::m_anchor),
                              MakeTimeChecker())
                .AddAttribute("WakeInterval",
                              "SP period",
                              TimeValue(MilliSeconds(100)),
                              MakeTimeAccessor(&FreshestSampleApp::m_period),
                              MakeTimeChecker())
                .AddAttribute("Lead",
                              "How long before each SP start the copy is enqueued",
                              TimeValue(MilliSeconds(1)),
                              MakeTimeAccessor(&FreshestSampleApp::m_lead),
                              MakeTimeChecker());
        return tid;
    }

    /**
     * Record that the sample generated at the given time was acknowledged.
     * @param gen generation time in nanoseconds
     */
    void NotifyDelivered(uint64_t gen)
    {
        m_delivered = std::max(m_delivered, gen);
    }

    uint64_t m_enqueued{0}; ///< copies enqueued
    uint64_t m_arrivals{0}; ///< samples generated

  private:
    void StartApplication() override
    {
        m_socket = Socket::CreateSocket(GetNode(), UdpSocketFactory::GetTypeId());
        m_socket->Bind();
        m_socket->Connect(m_remote);
        m_exp = CreateObject<ExponentialRandomVariable>();
        m_exp->SetAttribute("Mean", DoubleValue(1.0 / m_lambda));
        Simulator::Schedule(Seconds(m_exp->GetValue()), &FreshestSampleApp::Arrival, this);
        // first pre-SP instant strictly after now
        Time now = Simulator::Now();
        int64_t k = (now - m_anchor + m_lead).GetNanoSeconds() / m_period.GetNanoSeconds() + 1;
        Time next = m_anchor + m_period * k - m_lead;
        while (next <= now)
        {
            next += m_period;
        }
        m_preSp = Simulator::Schedule(next - now, &FreshestSampleApp::PreSp, this);
    }

    void StopApplication() override
    {
        m_preSp.Cancel();
        m_arrival.Cancel();
    }

    /// A new sample arrives: it replaces the buffered one.
    void Arrival()
    {
        ++m_arrivals;
        m_fresh = Create<Packet>(m_size);
        SeqTsHeader hdr; // timestamped now = generation time
        hdr.SetSeq(static_cast<uint32_t>(m_arrivals));
        m_fresh->AddHeader(hdr);
        SampleTag tag;
        tag.m_gen = Simulator::Now().GetNanoSeconds();
        m_fresh->AddPacketTag(tag);
        m_freshGen = tag.m_gen;
        m_arrival = Simulator::Schedule(Seconds(m_exp->GetValue()), &FreshestSampleApp::Arrival, this);
    }

    /// Just before an SP: enqueue a copy of the freshest sample per policy.
    void PreSp()
    {
        if (m_fresh && (!m_whenNew || m_freshGen > m_delivered))
        {
            m_socket->Send(m_fresh->Copy());
            ++m_enqueued;
        }
        m_preSp = Simulator::Schedule(m_period, &FreshestSampleApp::PreSp, this);
    }

    Address m_remote;                     ///< destination
    double m_lambda{10.0};                ///< arrival rate
    bool m_whenNew{false};                ///< policy
    uint32_t m_size{100};                 ///< payload
    Time m_anchor;                        ///< SP grid anchor
    Time m_period;                        ///< SP period
    Time m_lead;                          ///< enqueue lead before SP
    Ptr<Socket> m_socket;                 ///< UDP socket
    Ptr<ExponentialRandomVariable> m_exp; ///< inter-arrival times
    Ptr<Packet> m_fresh;                  ///< freshest sample (timestamped at generation)
    uint64_t m_freshGen{0};               ///< its generation time (ns)
    uint64_t m_delivered{0};              ///< generation time of the freshest ACKed sample
    EventId m_preSp;                      ///< next pre-SP event
    EventId m_arrival;                    ///< next arrival event
};

/**
 * Trace sink for UdpServer RxWithAddresses: extract the generation timestamp.
 * @param packet the received packet (SeqTsHeader still attached)
 * @param from the sender address
 * @param to the receiver address
 */
void
RxTrace(Ptr<const Packet> packet, const Address& from, const Address& to)
{
    SeqTsHeader seqTs;
    packet->Copy()->RemoveHeader(seqTs);
    g_aoi.Update(seqTs.GetTs());
    // in-SP delivery delay delta: time since the start of the current SP
    int64_t sinceAnchor = (Simulator::Now() - g_spAnchor).GetNanoSeconds();
    g_inSpDelaySum += NanoSeconds(sinceAnchor % g_spPeriod.GetNanoSeconds());
    ++g_inSpDelayCount;
}

/**
 * Trace sink for the STA WifiMac AckedMpdu trace: mark the acknowledged
 * sample as delivered.
 * @param app the source application
 * @param mpdu the acknowledged MPDU
 */
void
AckedTrace(Ptr<FreshestSampleApp> app, Ptr<const WifiMpdu> mpdu)
{
    SampleTag tag;
    if (mpdu->GetPacket()->PeekPacketTag(tag))
    {
        app->NotifyDelivered(tag.m_gen);
    }
}

/**
 * Trace sink for the STA WifiPhyStateHelper State trace.
 * @param start the time the state began
 * @param duration the time spent in the state
 * @param state the PHY state
 */
void
PhyStateTrace(Time start, Time duration, WifiPhyState state)
{
    std::ostringstream oss;
    oss << state;
    g_phyTime[oss.str()] += duration;
    if (state == WifiPhyState::SLEEP)
    {
        ++g_sleepIntervals;
    }
}

/**
 * Closed form of the transmit-when-new mean AoI (without delta).
 * @param T wake interval (s)
 * @param p per-SP success probability
 * @param lambda arrival rate (1/s)
 * @return E[X^2]/(2 E[X]) + E[Z'] in seconds
 */
static double
AoiWhenNew(double T, double p, double lambda)
{
    double q = 1.0 - std::exp(-lambda * T);
    double m = 1.0 / q + 1.0 / p - 1.0;
    double var = (1.0 - q) / (q * q) + (1.0 - p) / (p * p);
    double ex2 = var + m * m;
    double ez = 1.0 / lambda - T * ((1.0 - q) / q) * p / (1.0 - (1.0 - p) * (1.0 - q));
    return T * ex2 / (2.0 * m) + ez;
}

int
main(int argc, char* argv[])
{
    Time wakeInterval = MilliSeconds(100);
    Time wakeDuration = MilliSeconds(8);
    double simTime = 300;   // seconds
    double lambda = 10;     // samples per second
    bool whenNew = false;
    double errorRate = 0;   // per-SP loss probability
    uint32_t payload = 100; // bytes
    double appStart = 2;    // seconds
    bool csv = false;
    bool announced = true;

    CommandLine cmd(__FILE__);
    cmd.AddValue("announced", "Announce SP boundaries with PM-bit null frames", announced);
    cmd.AddValue("wakeInterval", "TWT wake interval", wakeInterval);
    cmd.AddValue("wakeDuration", "TWT SP duration", wakeDuration);
    cmd.AddValue("simTime", "Simulation time in seconds", simTime);
    cmd.AddValue("lambda", "Sample arrival rate (per second)", lambda);
    cmd.AddValue("whenNew", "Transmit-when-new policy (else always transmit)", whenNew);
    cmd.AddValue("errorRate", "Per-SP loss probability (block fading)", errorRate);
    cmd.AddValue("payload", "Status update payload in bytes", payload);
    cmd.AddValue("csv", "Print one CSV line instead of the report", csv);
    cmd.Parse(argc, argv);

    NodeContainer apNode(1);
    NodeContainer staNode(1);

    YansWifiChannelHelper channel = YansWifiChannelHelper::Default();
    YansWifiPhyHelper phy;
    phy.SetChannel(channel.Create());
    phy.Set("ChannelSettings", StringValue("{0, 20, BAND_2_4GHZ, 0}"));

    WifiHelper wifi;
    wifi.SetStandard(WIFI_STANDARD_80211ax);
    wifi.SetRemoteStationManager("ns3::ConstantRateWifiManager",
                                 "DataMode",
                                 StringValue("HeMcs3"),
                                 "ControlMode",
                                 StringValue("HeMcs0"));

    Ssid ssid = Ssid("twt-aoi");
    const Time anchor = Seconds(1);
    g_spAnchor = anchor;
    g_spPeriod = wakeInterval;

    WifiMacHelper staMac;
    staMac.SetType("ns3::StaWifiMac",
                   "Ssid",
                   SsidValue(ssid),
                   "MaxMissedBeacons",
                   UintegerValue(std::numeric_limits<uint32_t>::max()));
    staMac.SetPowerSaveManager("ns3::TwtPowerSaveManager",
                               "PowerSaveMode",
                               StringValue("0 1"),
                               "WakeInterval",
                               TimeValue(wakeInterval),
                               "WakeDuration",
                               TimeValue(wakeDuration),
                               "AnchorTime",
                               TimeValue(anchor),
                               "SkipEmptySp",
                               BooleanValue(whenNew),
                               "Announced",
                               BooleanValue(announced));
    NetDeviceContainer staDevice = wifi.Install(phy, staMac, staNode);

    WifiMacHelper apMac;
    apMac.SetType("ns3::ApWifiMac", "Ssid", SsidValue(ssid));
    NetDeviceContainer apDevice = wifi.Install(phy, apMac, apNode);

    // One attempt per SP (block fading: retries within the SP cannot help)
    // and a queue lifetime shorter than the wake interval, so that a copy
    // that failed in its SP expires before the next one: the station then
    // always transmits its freshest sample.
    Config::Set("/NodeList/*/DeviceList/*/$ns3::WifiNetDevice/Mac/FrameRetryLimit",
                UintegerValue(1));
    Config::Set("/NodeList/*/DeviceList/*/$ns3::WifiNetDevice/Mac/BE_MaxAmpduSize",
                UintegerValue(0));
    Config::Set("/NodeList/1/DeviceList/*/$ns3::WifiNetDevice/Mac/BE_Txop/Queue/MaxDelay",
                TimeValue(wakeInterval - MilliSeconds(3)));

    Ptr<DataFrameErrorModel> errorModel;
    if (errorRate > 0)
    {
        errorModel = CreateObject<DataFrameErrorModel>();
        errorModel->Configure(errorRate, payload + 20, wakeInterval);
        auto apPhy = DynamicCast<WifiNetDevice>(apDevice.Get(0))->GetPhy();
        Simulator::Schedule(Seconds(1.5),
                            &WifiPhy::SetPostReceptionErrorModel,
                            apPhy,
                            Ptr<ErrorModel>(errorModel));
    }

    MobilityHelper mobility;
    Ptr<ListPositionAllocator> positions = CreateObject<ListPositionAllocator>();
    positions->Add(Vector(0, 0, 0));
    positions->Add(Vector(5, 0, 0));
    mobility.SetPositionAllocator(positions);
    mobility.SetMobilityModel("ns3::ConstantPositionMobilityModel");
    mobility.Install(apNode);
    mobility.Install(staNode);

    InternetStackHelper internet;
    internet.Install(apNode);
    internet.Install(staNode);
    Ipv4AddressHelper ipv4;
    ipv4.SetBase("10.0.0.0", "255.255.255.0");
    Ipv4InterfaceContainer apIf = ipv4.Assign(apDevice);
    ipv4.Assign(staDevice);
    NeighborCacheHelper neighborCache;
    neighborCache.PopulateNeighborCache();

    uint16_t port = 4000;
    UdpServerHelper server(port);
    ApplicationContainer serverApp = server.Install(apNode.Get(0));
    serverApp.Start(Seconds(0));
    serverApp.Get(0)->TraceConnectWithoutContext("RxWithAddresses", MakeCallback(&RxTrace));

    Ptr<FreshestSampleApp> app = CreateObject<FreshestSampleApp>();
    app->SetAttribute("Remote", AddressValue(InetSocketAddress(apIf.GetAddress(0), port)));
    app->SetAttribute("Rate", DoubleValue(lambda));
    app->SetAttribute("WhenNew", BooleanValue(whenNew));
    app->SetAttribute("PacketSize", UintegerValue(payload));
    app->SetAttribute("SpAnchor", TimeValue(anchor));
    app->SetAttribute("WakeInterval", TimeValue(wakeInterval));
    staNode.Get(0)->AddApplication(app);
    app->SetStartTime(Seconds(appStart));

    // delivery feedback: acknowledged MPDUs carry the sample tag
    Config::ConnectWithoutContext("/NodeList/1/DeviceList/*/$ns3::WifiNetDevice/Mac/AckedMpdu",
                                  MakeBoundCallback(&AckedTrace, app));

    Config::ConnectWithoutContext(
        "/NodeList/1/DeviceList/*/$ns3::WifiNetDevice/Phy/State/State",
        MakeCallback(&PhyStateTrace));

    Simulator::Stop(Seconds(simTime));
    Simulator::Run();

    double T = wakeInterval.GetSeconds();
    double p = 1.0 - errorRate;
    Time meanDelay = g_aoi.freshCount > 0 ? g_aoi.delaySum / static_cast<int64_t>(g_aoi.freshCount)
                                          : Time{0};
    // delta is the in-SP delivery delay, measured directly on the SP grid
    double measured = g_aoi.GetMeanAoi().GetSeconds();
    double q = 1.0 - std::exp(-lambda * T);
    double predNoDelta = whenNew ? AoiWhenNew(T, p, lambda) : T * (1.0 / p - 0.5) + 1.0 / lambda;
    // model's mean age of a FRESH sample at its (successful) SP start: for
    // whenNew E[Z']; for always, the backward recurrence given an arrival
    // in the last period, 1/lambda - T (1-q)/q
    double ez = whenNew ? 1.0 / lambda - T * ((1.0 - q) / q) * p / (1.0 - (1.0 - p) * (1.0 - q))
                        : 1.0 / lambda - T * (1.0 - q) / q;
    double delta = g_inSpDelayCount > 0 ? g_inSpDelaySum.GetSeconds() / g_inSpDelayCount : 0.0;
    double predicted = predNoDelta + delta;
    // conventional peak AoI: the age just before each informative delivery,
    // delta + E[X] + E[Z'] over the success-to-success cycle (the stale
    // successes of always-transmit are not peaks)
    double peakPred = delta + T * (1.0 / q + 1.0 / p - 1.0) + 1.0 / lambda -
                      T * ((1.0 - q) / q) * p / (1.0 - (1.0 - p) * (1.0 - q));
    double peakMeas = g_aoi.peakCount > 0 ? g_aoi.peakSumSec / g_aoi.peakCount : 0.0;
    auto nSp = static_cast<uint64_t>((simTime - appStart) / T);
    double awakeFrac = nSp > 0 ? static_cast<double>(g_sleepIntervals) / nSp : 0;
    double awakePred = whenNew ? (1.0 / p) / (1.0 / q + 1.0 / p - 1.0) : 1.0;

    if (csv)
    {
        std::cout << std::fixed << std::setprecision(6) << (whenNew ? "whennew" : "always") << ","
                  << lambda << "," << T << "," << p << "," << measured << "," << predicted << ","
                  << delta << "," << awakeFrac << "," << awakePred << "," << app->m_arrivals
                  << "," << app->m_enqueued << "," << g_aoi.freshCount << "," << peakMeas << ","
                  << peakPred << "\n";
    }
    else
    {
        std::cout << std::fixed << std::setprecision(3);
        std::cout << "\n--- TWT AoI with Poisson arrivals (" << (whenNew ? "transmit-when-new" : "always-transmit")
                  << ") ---\n";
        std::cout << "lambda T:            " << lambda * T << "\n";
        std::cout << "Samples generated:   " << app->m_arrivals << ", copies enqueued "
                  << app->m_enqueued << ", fresh deliveries " << g_aoi.freshCount << "\n";
        std::cout << "Mean age at delivery:" << meanDelay.GetMilliSeconds()
                  << " ms (model: fresh-sample age at SP start " << 1e3 * ez
                  << " ms + measured in-SP delay " << 1e3 * delta << " ms)\n";
        std::cout << "Measured mean AoI:   " << 1e3 * measured << " ms\n";
        std::cout << "Predicted mean AoI:  " << 1e3 * predicted << " ms (error "
                  << 100 * std::abs(measured - predicted) / predicted << " %)\n";
        std::cout << "Peak AoI (fresh deliveries): " << 1e3 * peakMeas << " ms measured, "
                  << 1e3 * peakPred << " ms predicted\n";
        std::cout << "Awake SP fraction:   " << awakeFrac << " (predicted " << awakePred << ")\n";
        for (const auto& [state, time] : g_phyTime)
        {
            std::cout << "  PHY " << state << ": " << time.GetSeconds() << " s\n";
        }
    }

    Simulator::Destroy();
    return 0;
}
