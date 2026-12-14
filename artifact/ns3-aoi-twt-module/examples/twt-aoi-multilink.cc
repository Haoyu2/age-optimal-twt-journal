/*
 * Copyright (c) 2026
 *
 * SPDX-License-Identifier: GPL-2.0-only
 */

/**
 * @file
 *
 * Multi-link TWT AoI experiment (journal extension): an EHT AP MLD with
 * one link per band (2.4 / 5 / 6 GHz, different MCS so that SP airtimes are
 * band dependent) serves a heterogeneous population of non-AP MLDs. The
 * MultiLinkTwtScheduler assigns every station to exactly one link and
 * schedules each link with a single-link scheduler; each station runs
 * TwtPowerSaveManager with the agreement installed on its link and dozes
 * permanently on the others. The script reports per-station AoI against the
 * model, duty cycles, the assignment, and the a posteriori certificate.
 *
 * Baselines: --assignment=RoundRobin (link-blind), --assignment=LeastLoaded
 * (Graham list scheduling of the density shares), and the per-link scheduler
 * --linkScheduler=ns3::EqualIntervalTwtScheduler or
 * ns3::EnergyGreedyTwtScheduler.
 */

#include "ns3/applications-module.h"
#include "ns3/core-module.h"
#include "ns3/internet-module.h"
#include "ns3/mobility-module.h"
#include "ns3/network-module.h"
#include "ns3/seq-ts-header.h"
#include "ns3/spectrum-module.h"
#include "ns3/twt-multilink-scheduler.h"
#include "ns3/twt-schedule.h"
#include "ns3/twt-scheduler.h"
#include "ns3/wifi-module.h"

#include <array>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <limits>
#include <map>

using namespace ns3;

NS_LOG_COMPONENT_DEFINE("TwtAoiMultiLink");

/**
 * Per-source block-fading error model (one verdict per service period),
 * as in twt-aoi-multista.cc; one instance per AP link.
 */
class SpFadingErrorModelMl : public ErrorModel
{
  public:
    /**
     * @brief Get the type ID.
     * @return the object TypeId
     */
    static TypeId GetTypeId()
    {
        static TypeId tid = TypeId("SpFadingErrorModelMl")
                                .SetParent<ErrorModel>()
                                .AddConstructor<SpFadingErrorModelMl>();
        return tid;
    }

    SpFadingErrorModelMl()
        : m_rng(CreateObject<UniformRandomVariable>())
    {
    }

    /**
     * Set the per-SP loss probability for a source.
     * @param src the source IPv4 address
     * @param rate the per-SP loss probability
     */
    void SetRate(Ipv4Address src, double rate)
    {
        m_state[src].rate = rate;
    }

    uint32_t m_sizeThreshold{120}; ///< corrupt only frames larger than this
    Time m_newSpGap{MilliSeconds(10)}; ///< silence from a source that starts a new SP verdict

  private:
    /// Per-source fading state
    struct SourceState
    {
        double rate{0};             ///< per-SP loss probability
        Time lastSeen{Seconds(-1)}; ///< last data reception from this source
        bool verdict{false};        ///< current SP verdict
    };

    bool DoCorrupt(Ptr<Packet> p) override
    {
        if (p->GetSize() <= m_sizeThreshold)
        {
            return false;
        }
        auto copy = p->Copy();
        LlcSnapHeader llc;
        copy->RemoveHeader(llc);
        Ipv4Header ip;
        copy->RemoveHeader(ip);
        auto it = m_state.find(ip.GetSource());
        if (it == m_state.end())
        {
            return false;
        }
        auto& src = it->second;
        Time now = Simulator::Now();
        if (now - src.lastSeen > m_newSpGap)
        {
            src.verdict = m_rng->GetValue() < src.rate;
        }
        src.lastSeen = now;
        return src.verdict;
    }

    void DoReset() override
    {
    }

    std::map<Ipv4Address, SourceState> m_state; ///< per-source state
    Ptr<UniformRandomVariable> m_rng;           ///< random source
};

/// Exact integrator of the AoI sawtooth process for one source.
struct AoiTrackerMl
{
    Time lastEvent;        ///< time of the last reception
    Time ageAtLast;        ///< age right after the last reception
    double areaSec2{0};    ///< accumulated integral of the age process [s^2]
    Time firstEvent;       ///< time of the first reception
    uint64_t rxCount{0};   ///< number of receptions
    double peakSumSec{0};  ///< sum of per-cycle peak ages [s]
    uint64_t peakCount{0}; ///< number of peaks

    /**
     * Account for a status update received now.
     * @param genTime the generation time carried by the update
     */
    void Update(Time genTime)
    {
        Time now = Simulator::Now();
        if (rxCount == 0)
        {
            firstEvent = now;
        }
        else
        {
            double elapsed = (now - lastEvent).GetSeconds();
            areaSec2 += elapsed * ageAtLast.GetSeconds() + elapsed * elapsed / 2;
            peakSumSec += ageAtLast.GetSeconds() + elapsed;
            ++peakCount;
        }
        ageAtLast = now - genTime;
        lastEvent = now;
        ++rxCount;
    }

    /// @return the mean per-cycle peak AoI
    Time GetMeanPeakAoi() const
    {
        return peakCount > 0 ? Seconds(peakSumSec / peakCount) : Time::Max();
    }

    /// @return the time-average AoI between the first reception and now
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

std::map<uint32_t, AoiTrackerMl> g_aoi;      ///< per-station AoI trackers (by sta id)
std::map<Ipv4Address, uint32_t> g_addrToId;  ///< source address -> station id
std::map<uint32_t, Time> g_awake;            ///< per-node non-sleep PHY time (all links)

/**
 * Trace sink for UdpServer RxWithAddresses.
 * @param packet the received packet
 * @param from the sender address
 * @param to the receiver address
 */
void
RxTraceMl(Ptr<const Packet> packet, const Address& from, const Address& to)
{
    SeqTsHeader seqTs;
    packet->Copy()->RemoveHeader(seqTs);
    auto src = InetSocketAddress::ConvertFrom(from).GetIpv4();
    if (auto it = g_addrToId.find(src); it != g_addrToId.end())
    {
        g_aoi[it->second].Update(seqTs.GetTs());
    }
}

/**
 * Trace sink for STA PHY state changes (context carries the node id).
 * @param context the trace context path
 * @param start the time the state began
 * @param duration the time spent in the state
 * @param state the PHY state
 */
void
PhyStateTraceMl(std::string context, Time start, Time duration, WifiPhyState state)
{
    uint32_t nodeId = std::stoul(context.substr(10));
    if (state != WifiPhyState::SLEEP)
    {
        g_awake[nodeId] += duration;
    }
}

/// Band-dependent link profile: channel settings, rates, airtime estimate.
struct LinkProfile
{
    std::string channel;    ///< ChannelSettings string
    FrequencyRange range;   ///< spectrum range
    std::string dataMode;   ///< data MCS
    std::string ctrlMode;   ///< control rate
    double rateMbps;        ///< PHY data rate of the MCS (20 MHz, one stream)
    double referenceLoss;   ///< LogDistance reference loss (dB)
};

int
main(int argc, char* argv[])
{
    uint32_t nStations = 12;
    uint32_t nLinks = 3;
    double simTime = 300;   // seconds
    uint32_t payload = 100; // bytes
    double appStart = 3;    // seconds
    std::string linkScheduler = "ns3::HarmonicGreedyTwtScheduler";
    std::string assignment = "ReducedCost";
    bool announced = false;
    double budgetScale = 1.0;
    double uniformBudget = 0;
    double weightSkew = 0;
    bool fading = false;
    bool identicalLinks = false;
    bool staticSetup = true;
    double wakeOverheadUs = 2000;
    uint32_t wakeDurationUnitUs = 0; // round SPs up to this unit (256 in the TWT element; 0 = off)
    double linkLossSpread = 0; // per-link loss diversity: loss on link l scaled by 1 + spread * (l - 1)

    CommandLine cmd(__FILE__);
    cmd.AddValue("nStations", "Number of stations", nStations);
    cmd.AddValue("nLinks", "Number of links of the AP MLD (1..3: 2.4, 5, 6 GHz)", nLinks);
    cmd.AddValue("simTime", "Simulation time in seconds", simTime);
    cmd.AddValue("payload", "Status update payload in bytes", payload);
    cmd.AddValue("linkScheduler", "TypeId of the single-link scheduler run per link", linkScheduler);
    cmd.AddValue("assignment", "Assignment rule: ReducedCost, LeastLoaded or RoundRobin", assignment);
    cmd.AddValue("announced", "Announce SP boundaries by PM bit toggling", announced);
    cmd.AddValue("budgetScale", "Scale factor on all duty cycle budgets", budgetScale);
    cmd.AddValue("uniformBudget", "If > 0, give every station this duty-cycle budget", uniformBudget);
    cmd.AddValue("weightSkew", "If > 0, alternate AoI weights between 1 and this value", weightSkew);
    cmd.AddValue("fading", "Enable per-source per-SP block fading", fading);
    cmd.AddValue("identicalLinks",
                 "Use the same MCS (and airtime estimate) on every link; otherwise the "
                 "2.4/5/6 GHz links use EhtMcs0/3/7",
                 identicalLinks);
    cmd.AddValue("staticSetup", "Use static association/BA setup", staticSetup);
    cmd.AddValue("wakeOverheadUs", "Per-wake overhead c_w given to the scheduler (us)", wakeOverheadUs);
    cmd.AddValue("wakeDurationUnitUs",
                 "Round every SP duration up to a multiple of this many microseconds (the "
                 "TWT element uses 256); 0 keeps the durations as computed",
                 wakeDurationUnitUs);
    cmd.AddValue("linkLossSpread",
                 "Per-link loss diversity under fading: the loss rate on link l is scaled by "
                 "1 + linkLossSpread * (l - 1), i.e. the 2.4 GHz link is more reliable and the "
                 "6 GHz link less, so that p_il differs across links",
                 linkLossSpread);
    cmd.Parse(argc, argv);
    NS_ABORT_MSG_IF(nLinks < 1 || nLinks > 3, "nLinks must be in 1..3");

    // --- Link profiles (band dependent) ---
    std::array<LinkProfile, 3> profiles = {
        LinkProfile{"{0, 20, BAND_2_4GHZ, 0}", WIFI_SPECTRUM_2_4_GHZ, "EhtMcs0",
                    "ErpOfdmRate6Mbps", 8.6, 40},
        LinkProfile{"{0, 20, BAND_5GHZ, 0}", WIFI_SPECTRUM_5_GHZ, "EhtMcs3", "OfdmRate6Mbps",
                    34.4, 46},
        LinkProfile{"{0, 20, BAND_6GHZ, 0}", WIFI_SPECTRUM_6_GHZ, "EhtMcs7", "EhtMcs0", 77.4,
                    48},
    };
    if (identicalLinks)
    {
        for (auto& p : profiles)
        {
            p.dataMode = "EhtMcs3";
            p.rateMbps = 34.4;
        }
    }
    // airtime estimate of one update exchange: preamble, headers, ack and
    // contention (~200 us) plus the payload at the PHY rate of the band
    auto airtimeOf = [&](const LinkProfile& p) {
        return MicroSeconds(200 + static_cast<int64_t>(payload * 8 / p.rateMbps));
    };

    // --- Station population ---
    std::vector<TwtMultiLinkStationInfo> stations;
    std::vector<double> lossRates(nStations, 0.0);
    // loss rate of station i on link l (per-link diversity around the station's base rate)
    auto linkLoss = [&](uint32_t i, uint32_t l) {
        return std::min(0.9, lossRates[i] * (1.0 + linkLossSpread * (static_cast<double>(l) - 1.0)));
    };
    for (uint32_t i = 0; i < nStations; ++i)
    {
        TwtMultiLinkStationInfo sta;
        sta.id = i;
        sta.weight = weightSkew > 0 ? ((i % 2) ? weightSkew : 1.0) : 1.0 + (i % 3);
        sta.dutyCycleBudget =
            uniformBudget > 0 ? uniformBudget : budgetScale * (0.04 + 0.01 * (i % 4));
        lossRates[i] = fading ? 0.15 + 0.15 * (i % 4) : 0.0;
        sta.wakeOverhead = MicroSeconds(wakeOverheadUs);
        for (uint32_t l = 0; l < nLinks; ++l)
        {
            TwtLinkParams link;
            link.attemptAirtime = airtimeOf(profiles[l]);
            link.attemptSuccessProb = 1.0 - linkLoss(i, l);
            sta.links.push_back(link);
        }
        stations.push_back(sta);
    }

    // --- Schedule ---
    Ptr<MultiLinkTwtScheduler> scheduler = CreateObject<MultiLinkTwtScheduler>();
    scheduler->SetAttribute("LinkScheduler", TypeIdValue(TypeId::LookupByName(linkScheduler)));
    scheduler->SetAttribute("Assignment", StringValue(assignment));
    scheduler->SetAttribute("WakeDurationUnit", TimeValue(MicroSeconds(wakeDurationUnitUs)));
    if (fading)
    {
        // block fading: batching attempts within an SP cannot help
        scheduler->SetAttribute("MaxAttemptsPerSp", UintegerValue(1));
    }
    auto computed = scheduler->Recompute(stations);
    NS_ABORT_MSG_IF(computed.size() != stations.size(), "Not all stations were scheduled");
    auto cert = scheduler->GetLastCertificate();

    std::vector<TwtScheduleEntry> schedule(nStations);
    for (const auto& entry : computed)
    {
        NS_ABORT_MSG_IF(entry.stationId >= nStations, "Unknown station id " << entry.stationId);
        schedule[entry.stationId] = entry;
    }
    std::cout << "Schedule (" << linkScheduler << ", " << assignment << ", " << nLinks
              << " links):\n";
    for (const auto& entry : schedule)
    {
        std::cout << "  sta " << entry.stationId << ": link " << +entry.linkId
                  << ", T=" << std::fixed << std::setprecision(2)
                  << entry.wakeInterval.GetSeconds() * 1e3
                  << " ms, d=" << entry.wakeDuration.GetSeconds() * 1e3
                  << " ms, phi=" << entry.offset.GetSeconds() * 1e3 << " ms\n";
    }
    std::cout << "Certificate: variant=" << cert.variant << " cost=" << cert.cost << " dual=" << cert.dualBound
              << " ratio=" << std::setprecision(3) << cert.ratio << " gamma=" << cert.gamma
              << " loads=";
    for (double load : cert.loads)
    {
        std::cout << load << " ";
    }
    std::cout << "\n";

    // --- Topology: EHT AP MLD + non-AP MLDs, one link per band ---
    NodeContainer apNode(1);
    NodeContainer staNodes(nStations);

    WifiHelper wifi;
    wifi.SetStandard(WIFI_STANDARD_80211be);
    for (uint32_t l = 0; l < nLinks; ++l)
    {
        wifi.SetRemoteStationManager(l,
                                     "ns3::ConstantRateWifiManager",
                                     "DataMode",
                                     StringValue(profiles[l].dataMode),
                                     "ControlMode",
                                     StringValue(profiles[l].ctrlMode));
    }

    SpectrumWifiPhyHelper phy(nLinks);
    for (uint32_t l = 0; l < nLinks; ++l)
    {
        phy.Set(l, "ChannelSettings", StringValue(profiles[l].channel));
        auto spectrumChannel = CreateObject<MultiModelSpectrumChannel>();
        auto lossModel = CreateObject<LogDistancePropagationLossModel>();
        lossModel->SetAttribute("ReferenceLoss", DoubleValue(profiles[l].referenceLoss));
        spectrumChannel->AddPropagationLossModel(lossModel);
        phy.AddChannel(spectrumChannel, profiles[l].range);
    }

    Ssid ssid = Ssid("twt-aoi-ml");
    Time anchor = Seconds(2);
    std::string psMode;
    for (uint32_t l = 0; l < nLinks; ++l)
    {
        psMode += (l ? "," : "") + std::to_string(l) + " 1";
    }

    NetDeviceContainer staDevices;
    for (uint32_t i = 0; i < nStations; ++i)
    {
        WifiMacHelper staMac;
        staMac.SetType("ns3::StaWifiMac",
                       "Ssid",
                       SsidValue(ssid),
                       "MaxMissedBeacons",
                       UintegerValue(std::numeric_limits<uint32_t>::max()));
        staMac.SetPowerSaveManager("ns3::TwtPowerSaveManager",
                                   "PowerSaveMode",
                                   StringValue(psMode),
                                   "AnchorTime",
                                   TimeValue(anchor),
                                   "Announced",
                                   BooleanValue(announced));
        auto dev = wifi.Install(phy, staMac, staNodes.Get(i));
        staDevices.Add(dev);
        // install the agreement on the assigned link, doze on the others
        auto mac = DynamicCast<StaWifiMac>(DynamicCast<WifiNetDevice>(dev.Get(0))->GetMac());
        auto psm = DynamicCast<TwtPowerSaveManager>(mac->GetPowerSaveManager());
        NS_ABORT_MSG_IF(!psm, "TwtPowerSaveManager expected");
        const auto& entry = schedule[i];
        for (uint32_t l = 0; l < nLinks; ++l)
        {
            if (l == entry.linkId)
            {
                psm->SetLinkSchedule(l, {entry.wakeInterval, entry.wakeDuration, entry.offset});
            }
            else
            {
                psm->SetLinkDozing(l);
            }
        }
    }

    WifiMacHelper apMac;
    apMac.SetType("ns3::ApWifiMac", "Ssid", SsidValue(ssid));
    NetDeviceContainer apDevice = wifi.Install(phy, apMac, apNode);

    MobilityHelper mobility;
    Ptr<ListPositionAllocator> positions = CreateObject<ListPositionAllocator>();
    positions->Add(Vector(0, 0, 0));
    for (uint32_t i = 0; i < nStations; ++i)
    {
        double angle = 2 * M_PI * i / nStations;
        positions->Add(Vector(5 * std::cos(angle), 5 * std::sin(angle), 0));
    }
    mobility.SetPositionAllocator(positions);
    mobility.SetMobilityModel("ns3::ConstantPositionMobilityModel");
    mobility.Install(apNode);
    mobility.Install(staNodes);

    InternetStackHelper internet;
    internet.Install(apNode);
    internet.Install(staNodes);
    Ipv4AddressHelper ipv4;
    ipv4.SetBase("10.0.0.0", "255.255.255.0");
    Ipv4InterfaceContainer apIf = ipv4.Assign(apDevice);
    Ipv4InterfaceContainer staIfs = ipv4.Assign(staDevices);

    NeighborCacheHelper neighborCache;
    neighborCache.PopulateNeighborCache();

    auto apWifiDev = DynamicCast<WifiNetDevice>(apDevice.Get(0));
    if (staticSetup)
    {
        WifiStaticSetupHelper::SetStaticAssociation(apWifiDev, staDevices);
        WifiStaticSetupHelper::SetStaticBlockAck(apWifiDev, staDevices, {0});
    }

    if (fading)
    {
        // Block fading: every attempt within an SP shares the SP verdict, so
        // in-SP retries cannot help; they only overrun the SP into the next
        // station's SP (on the slow 2.4 GHz link a 0.85 ms retry against a
        // 0.5 ms wake overhead collided with the neighbour and cascaded).
        // One attempt per SP, no aggregation: the next SP carries a fresh
        // sample anyway (generate-at-will).
        Config::Set("/NodeList/*/DeviceList/*/$ns3::WifiNetDevice/Mac/FrameRetryLimit",
                    UintegerValue(1));
        Config::Set("/NodeList/*/DeviceList/*/$ns3::WifiNetDevice/Mac/BE_MaxAmpduSize",
                    UintegerValue(0));
        for (uint32_t l = 0; l < nLinks; ++l)
        {
            Ptr<SpFadingErrorModelMl> model = CreateObject<SpFadingErrorModelMl>();
            model->m_sizeThreshold = payload + 20;
            // a new per-SP verdict after a silence shorter than any period
            // (periods can be below the 10 ms default of the single-link driver)
            Time minInterval = Time::Max();
            for (const auto& e : schedule)
            {
                minInterval = std::min(minInterval, e.wakeInterval);
            }
            model->m_newSpGap = minInterval / 2;
            for (uint32_t i = 0; i < nStations; ++i)
            {
                model->SetRate(staIfs.GetAddress(i), linkLoss(i, l));
            }
            Simulator::Schedule(Seconds(1.5),
                                &WifiPhy::SetPostReceptionErrorModel,
                                apWifiDev->GetPhy(l),
                                Ptr<ErrorModel>(model));
        }
    }

    // --- Status update traffic: one update per wake interval per station ---
    uint16_t port = 4000;
    UdpServerHelper server(port);
    ApplicationContainer serverApp = server.Install(apNode.Get(0));
    serverApp.Start(Seconds(0));
    serverApp.Get(0)->TraceConnectWithoutContext("RxWithAddresses", MakeCallback(&RxTraceMl));

    for (uint32_t i = 0; i < nStations; ++i)
    {
        g_addrToId[staIfs.GetAddress(i)] = i;
        // Generate-at-will: a sample not delivered in its SP is superseded
        // by the next one, so let it expire from the MAC queue before the
        // next SP. Without this a link whose SP fits a single frame (2.4 GHz
        // at EhtMcs0: 0.85 ms of 1.35 ms) can never drain a failed frame
        // plus a new one, the backlog grows and the queue's default 500 ms
        // lifetime caps the age at ~500 ms (seen under fading).
        Config::Set("/NodeList/" + std::to_string(staNodes.Get(i)->GetId()) +
                        "/DeviceList/*/$ns3::WifiNetDevice/Mac/BE_Txop/Queue/MaxDelay",
                    TimeValue(schedule[i].wakeInterval - MilliSeconds(1)));
        UdpClientHelper client(apIf.GetAddress(0), port);
        client.SetAttribute("MaxPackets", UintegerValue(0));
        client.SetAttribute("Interval", TimeValue(schedule[i].wakeInterval));
        client.SetAttribute("PacketSize", UintegerValue(payload));
        ApplicationContainer app = client.Install(staNodes.Get(i));
        double phase = std::fmod((anchor + schedule[i].offset).GetSeconds(),
                                 schedule[i].wakeInterval.GetSeconds());
        double start = appStart - std::fmod(appStart - phase, schedule[i].wakeInterval.GetSeconds()) +
                       schedule[i].wakeInterval.GetSeconds() - 0.002;
        app.Start(Seconds(start));
    }

    Config::Connect("/NodeList/*/DeviceList/*/$ns3::WifiNetDevice/Phys/*/State/State",
                    MakeCallback(&PhyStateTraceMl));

    Simulator::Stop(Seconds(simTime));
    Simulator::Run();

    // --- Results ---
    std::cout << "\n--- Results (" << linkScheduler << ", " << assignment << ", " << simTime
              << " s) ---\n";
    std::cout << std::setw(4) << "sta" << std::setw(6) << "link" << std::setw(8) << "w"
              << std::setw(10) << "rx" << std::setw(14) << "AoI [ms]" << std::setw(14)
              << "pred [ms]" << std::setw(12) << "duty" << std::setw(12) << "budget" << "\n";
    double weightedAoi = 0;
    double weightedPred = 0;
    double weightedPeak = 0;
    double dutySum = 0;
    double totalWeight = 0;
    for (uint32_t i = 0; i < nStations; ++i)
    {
        Time measured = g_aoi[i].GetMeanAoi();
        // reset value: the 2 ms generation guard before the SP plus the
        // delivery airtime of the assigned band
        Time delta = MilliSeconds(2) + airtimeOf(profiles[schedule[i].linkId]);
        Time predicted = TwtAoiModel::MeanAoi(schedule[i].wakeInterval,
                                              1.0 - linkLoss(i, schedule[i].linkId),
                                              delta);
        uint32_t nodeId = staNodes.Get(i)->GetId();
        // awake radio time per unit of simulated time, summed over the links
        // (a link that dozes from association to the end emits no state
        // change, so the per-state totals cannot serve as the denominator)
        double duty = g_awake[nodeId].GetSeconds() / simTime;
        weightedAoi += stations[i].weight * measured.GetSeconds() * 1e3;
        weightedPred += stations[i].weight * predicted.GetSeconds() * 1e3;
        weightedPeak += stations[i].weight * g_aoi[i].GetMeanPeakAoi().GetSeconds() * 1e3;
        dutySum += duty;
        totalWeight += stations[i].weight;
        std::cout << std::setw(4) << i << std::setw(6) << +schedule[i].linkId << std::setw(8)
                  << stations[i].weight << std::setw(10) << g_aoi[i].rxCount << std::setw(14)
                  << std::setprecision(2) << measured.GetSeconds() * 1e3 << std::setw(14)
                  << predicted.GetSeconds() * 1e3 << std::setw(12) << std::setprecision(4) << duty
                  << std::setw(12) << stations[i].dutyCycleBudget << "\n";
    }
    std::cout << "Weighted mean AoI: " << std::setprecision(2) << weightedAoi / totalWeight
              << " ms (predicted " << weightedPred / totalWeight << " ms)\n";
    std::cout << "SUMMARY aoi_ms=" << weightedAoi / totalWeight
              << " peak_ms=" << weightedPeak / totalWeight << " duty=" << std::setprecision(5)
              << dutySum / nStations << " ratio=" << std::setprecision(3) << cert.ratio
              << " dual_ms=" << cert.dualBound * 1e3 / totalWeight << "\n";

    Simulator::Destroy();
    return 0;
}
