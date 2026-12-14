/*
 * Copyright (c) 2026
 *
 * SPDX-License-Identifier: GPL-2.0-only
 */

/**
 * @file
 *
 * Multi-station TWT AoI experiment: schedule algorithm vs baseline.
 *
 * A heterogeneous population of 802.11ax stations (different AoI weights,
 * duty-cycle budgets) sends periodic status updates to one AP. A TWT
 * scheduler from the aoi-twt contrib module computes the (period, offset,
 * duration) triple for each station; each station runs TwtPowerSaveManager
 * with SPs aligned on a common absolute time grid (AnchorTime). The script
 * reports per-station and weighted mean AoI (exact sawtooth integration),
 * compares them against the TwtAoiModel predictions, and reports per-station
 * duty cycles.
 *
 * Run with --scheduler=ns3::EqualIntervalTwtScheduler (baseline) or
 * --scheduler=ns3::HarmonicGreedyTwtScheduler (AoI-aware).
 */

#include "ns3/applications-module.h"
#include "ns3/core-module.h"
#include "ns3/energy-module.h"
#include "ns3/internet-module.h"
#include "ns3/mobility-module.h"
#include "ns3/network-module.h"
#include "ns3/seq-ts-header.h"
#include "ns3/twt-local-search-scheduler.h"
#include "ns3/twt-schedule.h"
#include "ns3/twt-scheduler.h"
#include "ns3/wifi-module.h"
#include "ns3/wifi-radio-energy-model-helper.h"

#include <cmath>
#include <functional>
#include <iomanip>
#include <iostream>
#include <limits>
#include <map>
#include <memory>
#include <numeric>
#include <random>
#include <set>
#include <sstream>

using namespace ns3;

NS_LOG_COMPONENT_DEFINE("TwtAoiMultiSta");

/**
 * Per-source block-fading error model: corrupts data-sized frames with a
 * per-source probability, drawing one verdict per service period (frames
 * from the same source separated by less than a gap threshold share the
 * verdict; the TWT queue gating guarantees inter-SP silence per source).
 * The source is recovered from the IPv4 header inside the MSDU.
 */
class SpFadingErrorModel : public ErrorModel
{
  public:
    /**
     * @brief Get the type ID.
     * @return the object TypeId
     */
    static TypeId GetTypeId()
    {
        static TypeId tid = TypeId("SpFadingErrorModel")
                                .SetParent<ErrorModel>()
                                .AddConstructor<SpFadingErrorModel>();
        return tid;
    }

    SpFadingErrorModel()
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

  private:
    /// Per-source fading state
    struct SourceState
    {
        double rate{0};           ///< per-SP loss probability
        Time lastSeen{Seconds(-1)}; ///< last data reception from this source
        bool verdict{false};      ///< current SP verdict
    };

    bool DoCorrupt(Ptr<Packet> p) override
    {
        if (p->GetSize() <= m_sizeThreshold)
        {
            return false;
        }
        // recover the source address: MSDU = LLC/SNAP + IPv4 + ...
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
        if (now - src.lastSeen > MilliSeconds(10))
        {
            // new service period for this source: draw a fresh verdict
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
struct AoiTracker
{
    Time lastEvent;      ///< time of the last reception
    Time ageAtLast;      ///< age right after the last reception
    double areaSec2{0};  ///< accumulated integral of the age process [s^2]
    Time firstEvent;     ///< time of the first reception
    uint64_t rxCount{0}; ///< number of receptions
    double peakSumSec{0}; ///< sum of per-cycle peak ages [s]
    uint64_t peakCount{0}; ///< number of peaks (age-resetting receptions)
    double resetSumSec{0}; ///< sum of the ages right after each reception [s]
    uint64_t resetCount{0}; ///< number of receptions counted in resetSumSec

    /**
     * Account for a status update received at the current simulation time.
     * @param genTime the generation (sampling) time carried by the update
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
            // age just before this reception = a per-cycle peak
            peakSumSec += ageAtLast.GetSeconds() + elapsed;
            ++peakCount;
        }
        ageAtLast = now - genTime;
        resetSumSec += ageAtLast.GetSeconds();
        ++resetCount;
        lastEvent = now;
        ++rxCount;
    }

    /**
     * @return the measured mean reset age delta (age right after a
     *         reception: generation guard plus in-SP delivery delay), or
     *         zero before the first reception
     */
    Time GetMeanResetAge() const
    {
        return resetCount > 0 ? Seconds(resetSumSec / resetCount) : Seconds(0);
    }

    /**
     * Restart the integral at the current time, keeping the current age, so
     * that the statistics from now on cover a window (e.g. after a channel
     * change). The reception count keeps running; callers that need the
     * number of receptions in the window record rxCount at the restart.
     */
    void Restart()
    {
        Time now = Simulator::Now();
        if (rxCount > 0)
        {
            ageAtLast = ageAtLast + (now - lastEvent);
            lastEvent = now;
        }
        firstEvent = now;
        areaSec2 = 0;
        peakSumSec = 0;
        peakCount = 0;
        resetSumSec = 0;
        resetCount = 0;
    }

    /**
     * @return the mean per-cycle peak AoI
     */
    Time GetMeanPeakAoi() const
    {
        return peakCount > 0 ? Seconds(peakSumSec / peakCount) : Time::Max();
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

/**
 * Generate-at-will sender aligned on the station's SP grid: one update of
 * the configured size, time-stamped with a SeqTsHeader, is sent a small
 * guard before every SP start (anchor + offset + k * interval). The grid
 * can be changed at run time (SetSchedule), which is what an AP-side
 * re-plan needs; the next send is recomputed on the new grid.
 */
class GridSender : public Application
{
  public:
    /**
     * @brief Get the type ID.
     * @return the object TypeId
     */
    static TypeId GetTypeId()
    {
        static TypeId tid = TypeId("GridSender").SetParent<Application>().AddConstructor<GridSender>();
        return tid;
    }

    /**
     * Configure the destination and payload.
     * @param remote destination (IPv4 + port)
     * @param payload payload size in bytes
     */
    void Setup(Address remote, uint32_t payload)
    {
        m_remote = remote;
        m_payload = payload;
    }

    /**
     * Set (or replace) the SP grid to follow.
     * @param anchor grid epoch
     * @param offset SP offset within the interval
     * @param interval wake interval
     */
    void SetSchedule(Time anchor, Time offset, Time interval)
    {
        m_anchor = anchor;
        m_offset = offset;
        m_interval = interval;
        if (m_running)
        {
            m_sendEvent.Cancel();
            ScheduleNext();
        }
    }

  private:
    void StartApplication() override
    {
        m_socket = Socket::CreateSocket(GetNode(), UdpSocketFactory::GetTypeId());
        m_socket->Connect(m_remote);
        m_running = true;
        ScheduleNext();
    }

    void StopApplication() override
    {
        m_running = false;
        m_sendEvent.Cancel();
        if (m_socket)
        {
            m_socket->Close();
        }
    }

    /// Schedule the send that precedes the next SP start after now.
    void ScheduleNext()
    {
        const int64_t T = m_interval.GetNanoSeconds();
        const int64_t now = Simulator::Now().GetNanoSeconds();
        const int64_t phase = (m_anchor + m_offset - m_guard).GetNanoSeconds();
        // first grid point strictly after now
        int64_t k = (now - phase) / T + 1;
        if (phase + (k - 1) * T > now)
        {
            k -= 1;
        }
        m_sendEvent = Simulator::Schedule(NanoSeconds(phase + k * T - now), &GridSender::Send, this);
    }

    /// Send one time-stamped update and schedule the next.
    void Send()
    {
        SeqTsHeader seqTs;
        seqTs.SetSeq(m_seq++);
        Ptr<Packet> p = Create<Packet>(m_payload > 12 ? m_payload - 12 : 0);
        p->AddHeader(seqTs);
        m_socket->Send(p);
        ScheduleNext();
    }

    Address m_remote;             ///< destination
    uint32_t m_payload{100};      ///< payload bytes (incl. the 12-byte SeqTsHeader)
    Time m_anchor;                ///< grid epoch
    Time m_offset;                ///< SP offset
    Time m_interval{Seconds(1)};  ///< wake interval
    Time m_guard{MilliSeconds(2)}; ///< generation guard before the SP start
    Ptr<Socket> m_socket;         ///< UDP socket
    EventId m_sendEvent;          ///< next send
    bool m_running{false};        ///< between Start and Stop
    uint32_t m_seq{0};            ///< sequence number
};

std::map<uint32_t, AoiTracker> g_aoi;      ///< per-station AoI trackers (by sta id)
std::map<Ipv4Address, uint32_t> g_addrToId; ///< source address -> station id
std::map<uint32_t, Time> g_awake;          ///< per-station non-sleep PHY time
std::map<uint32_t, Time> g_phyTotal;       ///< per-station total PHY state time

/**
 * Trace sink for UdpServer RxWithAddresses.
 * @param packet the received packet (SeqTsHeader still attached)
 * @param from the sender address
 * @param to the receiver address
 */
void
RxTrace(Ptr<const Packet> packet, const Address& from, const Address& to)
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
PhyStateTrace(std::string context, Time start, Time duration, WifiPhyState state)
{
    // context: /NodeList/<id>/DeviceList/...
    uint32_t nodeId = std::stoul(context.substr(10));
    g_phyTotal[nodeId] += duration;
    if (state != WifiPhyState::SLEEP)
    {
        g_awake[nodeId] += duration;
    }
}

int
main(int argc, char* argv[])
{
    uint32_t nStations = 10;
    double simTime = 300;   // seconds
    uint32_t payload = 100; // bytes
    double appStart = 3;    // seconds
    std::string schedulerType = "ns3::HarmonicGreedyTwtScheduler";
    bool announced = false;
    double budgetScale = 1.0;
    double weightSkew = 0; // 0 = mild default weights 1..3
    bool fading = false;
    bool staticSetup = true;
    bool dyadic = false;
    double densityTarget = 0.9; // scheduler density target rho* (Harmonic-Greedy and subclasses)
    bool reinvestSlack = true;  // Harmonic-Greedy step 3c (halve heavy periods into the rounding slack)
    bool compactOffsets = false; // Equal-Interval: offsets back to back instead of uniform slots
    uint32_t weightPhase = 0;   // which parity of station ids carries the heavy weight under weightSkew
    double uniformBudget = 0;
    double budgetSpread = 0;  // > 0: energy floors spread geometrically over this factor (max/min)
    double load = 1.2;        // with budgetSpread: schedule density if every station sat on its floor
    uint32_t popSeed = 1;     // with budgetSpread: which station gets which floor (a permutation)
    bool weightGeo = false;   // with weightSkew: weights spread geometrically from 1 to weightSkew
    bool mixedMcs = false;
    bool energy = false;
    double sleepCurrentA = 0.033;
    double pBias = 0;        // relative error of the success probabilities given to the scheduler
    double replanEvery = 0;  // seconds between AP-side re-plans (0 = never)
    bool estimate = false;   // re-plan with success probabilities estimated from SP outcomes
    double clockDriftPpm = 0; // STA clock rate error, alternating sign across stations
    double resyncEvery = 0;   // seconds between grid resyncs on the AP timeline (0 = never)
    uint32_t legacy = 0;      // non-TWT stations with saturated uplink traffic
    bool rtwt = false;        // protect the SPs from the legacy stations (R-TWT emulation)
    uint32_t wakeDurationUnitUs = 0; // round SPs up to this unit (256 in the TWT element; 0 = off)
    double lossScale = 1;     // multiplier on every loss rate, known to the scheduler (oracle of a change)
    double pChangeAt = 0;     // time (s) at which the per-SP loss rates change (0 = never)
    double pChangeFactor = 1; // loss rates are multiplied by this factor at pChangeAt (clamped to 0.85)
    std::string pChangeSet;   // station ids (comma separated) affected at pChangeAt; empty = all
    bool pChangeKnown = false; // the scheduler plans with the post-change loss rates (oracle)
    double statsFrom = 0;      // start of the AoI statistics window in seconds (0 = whole run)

    CommandLine cmd(__FILE__);
    cmd.AddValue("nStations", "Number of stations", nStations);
    cmd.AddValue("simTime", "Simulation time in seconds", simTime);
    cmd.AddValue("payload", "Status update payload in bytes", payload);
    cmd.AddValue("scheduler", "TypeId of the TWT scheduler to use", schedulerType);
    cmd.AddValue("wakeDurationUnitUs",
                 "Round every SP duration up to a multiple of this many microseconds (the "
                 "TWT element uses 256); 0 keeps the durations as computed",
                 wakeDurationUnitUs);
    cmd.AddValue("announced", "Announce SP boundaries by PM bit toggling", announced);
    cmd.AddValue("budgetScale", "Scale factor on all duty cycle budgets", budgetScale);
    cmd.AddValue("uniformBudget",
                 "If > 0, give every station this exact duty-cycle budget "
                 "(overrides budgetScale); isolates AoI-weighting from budget "
                 "heterogeneity",
                 uniformBudget);
    cmd.AddValue("weightSkew",
                 "If > 0, alternate AoI weights between 1 and this value "
                 "(0 = mild default weights 1..3)",
                 weightSkew);
    cmd.AddValue("fading",
                 "Enable per-source per-SP block fading (heterogeneous loss "
                 "probabilities across stations)",
                 fading);
    cmd.AddValue("staticSetup",
                 "Use static association/BA setup (disable to reproduce the "
                 "in-band PM-mode-switch wedge)",
                 staticSetup);
    cmd.AddValue("dyadic",
                 "Use the dyadic-reservation scheduler variant covered by the "
                 "approximation analysis (DensityTarget 0.25)",
                 dyadic);
    cmd.AddValue("densityTarget",
                 "Density target rho* of the Harmonic-Greedy family (the paper's default 0.9)",
                 densityTarget);
    cmd.AddValue("reinvestSlack",
                 "Harmonic-Greedy step 3c: halve the heaviest periods into the density that "
                 "rounding left unused (0 = the conference pipeline)",
                 reinvestSlack);
    cmd.AddValue("compactOffsets",
                 "Equal-Interval baseline: place offsets back to back (period max(sum d_i, "
                 "floors)) instead of on N uniform slots (period max(N d_max, floors))",
                 compactOffsets);
    cmd.AddValue("budgetSpread",
                 "If > 0, replace the four budget levels by energy floors spread geometrically "
                 "over this factor (max/min), T_i^min = T_base * spread^{u_i} with u_i the "
                 "quantiles 0..1 dealt to the stations by the permutation of popSeed; T_base is "
                 "set by --load (overrides budgetScale and uniformBudget; not with mixedMcs)",
                 budgetSpread);
    cmd.AddValue("load",
                 "With budgetSpread: the schedule density sum_i d_i / T_i^min if every station "
                 "sat on its energy floor (below 0.9 the floors fit, above 1 they overbook)",
                 load);
    cmd.AddValue("popSeed",
                 "With budgetSpread: seed of the permutation that deals the floors to the stations",
                 popSeed);
    cmd.AddValue("weightGeo",
                 "With weightSkew > 0: weights spread geometrically from 1 to weightSkew over the "
                 "station ids instead of alternating between the two values",
                 weightGeo);
    cmd.AddValue("weightPhase",
                 "With weightSkew > 0, the heavy weight goes to odd station ids (0, the default) "
                 "or to even ones (1), which flips the alignment of weights with budgets",
                 weightPhase);
    cmd.AddValue("mixedMcs",
                 "Alternate stations between HeMcs0 and HeMcs7 (heterogeneous "
                 "SP airtimes); pair with a larger payload, e.g. 700 bytes",
                 mixedMcs);
    cmd.AddValue("energy",
                 "Account radio energy in joules with WifiRadioEnergyModel (TX/RX/idle/"
                 "CCA-busy/switching/sleep currents) and report mJ per station",
                 energy);
    cmd.AddValue("pBias",
                 "Robustness: the scheduler is given p_i (1 + pBias) (clamped to (0, 1]) "
                 "instead of the true per-SP success probability",
                 pBias);
    cmd.AddValue("replanEvery",
                 "Robustness: seconds between AP-side re-plans (0 = plan once); each "
                 "re-plan recomputes the schedule and re-anchors every station",
                 replanEvery);
    cmd.AddValue("estimate",
                 "Robustness: re-plan with per-station success probabilities estimated "
                 "at the AP from SP outcomes (EWMA, alpha 0.5) instead of the nominal ones",
                 estimate);
    cmd.AddValue("clockDriftPpm",
                 "Robustness: STA clock rate error in ppm (sign alternates across "
                 "stations); the SP grids drift apart unless resynced",
                 clockDriftPpm);
    cmd.AddValue("resyncEvery",
                 "Robustness: seconds between a station's grid resyncs on the AP "
                 "timeline (0 = never)",
                 resyncEvery);
    cmd.AddValue("legacy",
                 "Robustness: number of non-TWT stations sending saturated uplink "
                 "traffic that contends with the SPs",
                 legacy);
    cmd.AddValue("rtwt",
                 "Robustness: emulate 802.11be restricted TWT by holding the legacy "
                 "stations' uplink queues during every TWT service period",
                 rtwt);
    cmd.AddValue("lossScale",
                 "Robustness: multiply every loss rate by this factor from the start, with "
                 "the scheduler told the result (the oracle for a channel change)",
                 lossScale);
    cmd.AddValue("pChangeAt",
                 "Robustness: simulation time at which every station's per-SP loss rate "
                 "is multiplied by pChangeFactor (0 = stationary channel)",
                 pChangeAt);
    cmd.AddValue("pChangeFactor", "Robustness: loss-rate multiplier applied at pChangeAt", pChangeFactor);
    cmd.AddValue("pChangeSet",
                 "Robustness: comma-separated station ids whose loss rate changes at "
                 "pChangeAt (empty = every station)",
                 pChangeSet);
    cmd.AddValue("pChangeKnown",
                 "Robustness: plan with the post-change loss rates from the start (the "
                 "oracle of the change; the channel still changes at pChangeAt)",
                 pChangeKnown);
    cmd.AddValue("statsFrom",
                 "Start of the AoI statistics window in seconds (0 = whole run); the AoI "
                 "integrals and the measured per-SP success restart at this time",
                 statsFrom);
    cmd.AddValue("sleepCurrentA",
                 "Radio sleep current in ampere for --energy (ns-3 default 0.033; modern "
                 "low-power radios are closer to 0.001)",
                 sleepCurrentA);
    cmd.Parse(argc, argv);

    // --- Station population (heterogeneous weights and energy budgets) ---
    std::vector<TwtStationInfo> stations;
    std::vector<double> lossRates(nStations, 0.0);
    // loss rates after the channel change at pChangeAt (equal to lossRates
    // outside the changed set, or when no change is scheduled)
    std::vector<double> changedLoss(nStations, 0.0);
    std::set<uint32_t> changedSet;
    {
        std::stringstream ss(pChangeSet);
        std::string tok;
        while (std::getline(ss, tok, ','))
        {
            if (!tok.empty())
            {
                changedSet.insert(static_cast<uint32_t>(std::stoul(tok)));
            }
        }
    }
    // --budgetSpread: floor quantiles u_i = perm[i] / (n - 1), dealt by a
    // Fisher-Yates permutation (written out so that it is the same on every
    // platform), and the base floor that realizes the requested load for the
    // one-attempt SP duration of the default airtimes (1 ms + 2 ms overhead)
    NS_ABORT_MSG_IF(budgetSpread > 0 && (mixedMcs || nStations < 2),
                    "budgetSpread needs equal SP durations and at least two stations");
    std::vector<uint32_t> floorRank(nStations);
    std::iota(floorRank.begin(), floorRank.end(), 0);
    double spreadBaseFloor = 0;
    const double spreadSp = 3e-3;
    if (budgetSpread > 0)
    {
        std::mt19937 gen(popSeed);
        for (uint32_t i = nStations - 1; i > 0; --i)
        {
            std::swap(floorRank[i], floorRank[gen() % (i + 1)]);
        }
        double sum = 0;
        for (uint32_t i = 0; i < nStations; ++i)
        {
            sum += std::pow(budgetSpread, -static_cast<double>(floorRank[i]) / (nStations - 1));
        }
        spreadBaseFloor = spreadSp * sum / load;
    }
    for (uint32_t i = 0; i < nStations; ++i)
    {
        TwtStationInfo sta;
        sta.id = i;
        sta.weight = weightSkew > 0 ? (((i + weightPhase) % 2) ? weightSkew : 1.0) : 1.0 + (i % 3);
        if (weightSkew > 0 && weightGeo)
        {
            sta.weight = std::pow(weightSkew, static_cast<double>(i) / (nStations - 1));
        }
        sta.dutyCycleBudget =
            uniformBudget > 0 ? uniformBudget : budgetScale * (0.04 + 0.01 * (i % 4));
        if (budgetSpread > 0)
        {
            const double floor =
                spreadBaseFloor *
                std::pow(budgetSpread, static_cast<double>(floorRank[i]) / (nStations - 1));
            sta.dutyCycleBudget = std::min(1.0, spreadSp / floor);
        }
        // under block fading all in-SP attempts share the SP verdict, so the
        // per-SP success probability equals 1 - lossRate independent of the
        // number of attempts
        lossRates[i] = fading ? std::min(0.85, (0.15 + 0.15 * (i % 4)) * lossScale) : 0.0;
        changedLoss[i] = lossRates[i];
        if (pChangeAt > 0 && (changedSet.empty() || changedSet.count(i)))
        {
            changedLoss[i] = std::min(0.85, lossRates[i] * pChangeFactor);
        }
        // what the scheduler is told (pBias = 0: the truth; pChangeKnown: the
        // post-change truth)
        const double told = 1.0 - (pChangeKnown ? changedLoss[i] : lossRates[i]);
        sta.attemptSuccessProb = std::min(1.0, std::max(0.01, told * (1.0 + pBias)));
        if (mixedMcs)
        {
            // heterogeneous airtimes: HeMcs0 vs HeMcs7 exchange estimates
            // for a ~700 byte payload (data + ack + contention)
            sta.attemptAirtime = (i % 2) ? MicroSeconds(300) : MicroSeconds(900);
            sta.wakeOverhead = MicroSeconds(500);
        }
        else
        {
            // effective airtime of one update exchange (data + ack + contention)
            sta.attemptAirtime = MilliSeconds(1);
            // per-wake overhead: PM announcements and radio settling
            sta.wakeOverhead = MilliSeconds(2);
        }
        stations.push_back(sta);
    }

    // --- Compute the TWT schedule ---
    ObjectFactory factory(schedulerType);
    // HarmonicGreedy and its subclasses (EnergyGreedy, LocalSearch) share
    // these attributes; only EqualInterval does not.
    bool isGreedy = schedulerType.find("EqualInterval") == std::string::npos;
    if (fading && isGreedy)
    {
        // block fading: batching attempts within an SP cannot raise the SP
        // success probability
        factory.Set("MaxAttemptsPerSp", UintegerValue(1));
    }
    if (isGreedy)
    {
        factory.Set("DensityTarget", DoubleValue(densityTarget));
        // step 3c belongs to the AoI-weighted scheduler (and to the local
        // search that starts from it); the energy-first baseline keeps the
        // conference pipeline, since it has no weights to spend slack on
        const bool weighted = schedulerType.find("EnergyGreedy") == std::string::npos;
        factory.Set("ReinvestSlack", BooleanValue(weighted && reinvestSlack));
    }
    else if (compactOffsets)
    {
        factory.Set("CompactOffsets", BooleanValue(true));
    }
    if (dyadic && isGreedy)
    {
        factory.Set("DyadicReservations", BooleanValue(true));
        factory.Set("DensityTarget", DoubleValue(0.25));
    }
    factory.Set("WakeDurationUnit", TimeValue(MicroSeconds(wakeDurationUnitUs)));
    Ptr<TwtScheduler> scheduler = factory.Create<TwtScheduler>();
    auto computed = scheduler->Recompute(stations);
    NS_ABORT_MSG_IF(computed.size() != stations.size(), "Not all stations were scheduled");
    if (auto hg = DynamicCast<HarmonicGreedyTwtScheduler>(scheduler))
    {
        // which candidate produced the schedule: "practical" is the default
        // pipeline; anything else means the certified chain was used
        // (certified mode, or the default mode's fallback on a packing
        // failure, Algorithm 1 line 6)
        auto cert = hg->GetLastCertificate();
        std::cout << "CERT variant=" << (cert.variant.empty() ? "practical" : cert.variant)
                  << " fallback=" << (cert.fallback ? 1 : 0) << " gamma=" << cert.gamma
                  << " density=" << cert.density << " bound=" << cert.approxBound << "\n";
    }

    // index by station id (schedulers may return entries in packing order)
    std::vector<TwtScheduleEntry> schedule(nStations);
    for (const auto& entry : computed)
    {
        NS_ABORT_MSG_IF(entry.stationId >= nStations,
                        "Scheduler returned an unknown station id " << entry.stationId);
        schedule[entry.stationId] = entry;
    }

    if (auto ls = DynamicCast<LocalSearchTwtScheduler>(scheduler))
    {
        auto rep = ls->GetLastReport();
        std::cout << "local search: Harmonic-Greedy model cost " << rep.harmonicCost
                  << ", best start " << rep.bestStartCost << ", final " << rep.finalCost
                  << " (" << rep.winner << ", " << rep.iterations << " moves, "
                  << rep.evaluations << " packings)\n";
        std::cout << "LOCALSEARCH hg_cost=" << rep.harmonicCost << " final_cost=" << rep.finalCost
                  << " winner=" << rep.winner << "\n";
    }
    std::cout << "Schedule (" << schedulerType << "):\n";
    for (const auto& entry : schedule)
    {
        std::cout << "  sta " << entry.stationId << ": T=" << std::fixed
                  << std::setprecision(2) << entry.wakeInterval.GetSeconds() * 1e3
                  << " ms, d=" << entry.wakeDuration.GetSeconds() * 1e3
                  << " ms, phi=" << entry.offset.GetSeconds() * 1e3 << " ms\n";
    }

    // --- Topology ---
    NodeContainer apNode(1);
    NodeContainer staNodes(nStations);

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

    Ssid ssid = Ssid("twt-aoi-multi");
    Time anchor = Seconds(2); // common SP grid epoch (after all associations)

    NetDeviceContainer staDevices;
    for (uint32_t i = 0; i < nStations; ++i)
    {
        const auto& entry = schedule[i];

        if (mixedMcs)
        {
            wifi.SetRemoteStationManager("ns3::ConstantRateWifiManager",
                                         "DataMode",
                                         StringValue((i % 2) ? "HeMcs7" : "HeMcs0"),
                                         "ControlMode",
                                         StringValue("HeMcs0"));
        }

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
                                   TimeValue(entry.wakeInterval),
                                   "WakeDuration",
                                   TimeValue(entry.wakeDuration),
                                   "FirstSpOffset",
                                   TimeValue(entry.offset),
                                   "AnchorTime",
                                   TimeValue(anchor),
                                   "Announced",
                                   BooleanValue(announced),
                                   "ClockDriftPpm",
                                   DoubleValue((i % 2) ? clockDriftPpm : -clockDriftPpm),
                                   "ResyncInterval",
                                   TimeValue(Seconds(resyncEvery)));
        staDevices.Add(wifi.Install(phy, staMac, staNodes.Get(i)));
    }

    // Legacy (non-TWT) stations: always awake, saturated uplink UDP.
    NodeContainer legacyNodes(legacy);
    NetDeviceContainer legacyDevices;
    if (legacy > 0)
    {
        WifiMacHelper legacyMac;
        legacyMac.SetType("ns3::StaWifiMac",
                          "Ssid",
                          SsidValue(ssid),
                          "MaxMissedBeacons",
                          UintegerValue(std::numeric_limits<uint32_t>::max()));
        legacyDevices = wifi.Install(phy, legacyMac, legacyNodes);
    }

    if (mixedMcs)
    {
        // restore a common AP rate configuration
        wifi.SetRemoteStationManager("ns3::ConstantRateWifiManager",
                                     "DataMode",
                                     StringValue("HeMcs3"),
                                     "ControlMode",
                                     StringValue("HeMcs0"));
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
    if (legacy > 0)
    {
        MobilityHelper legacyMobility;
        legacyMobility.SetPositionAllocator("ns3::UniformDiscPositionAllocator",
                                            "rho",
                                            DoubleValue(5.0));
        legacyMobility.SetMobilityModel("ns3::ConstantPositionMobilityModel");
        legacyMobility.Install(legacyNodes);
    }

    InternetStackHelper internet;
    internet.Install(apNode);
    internet.Install(staNodes);
    internet.Install(legacyNodes);
    Ipv4AddressHelper ipv4;
    ipv4.SetBase("10.0.0.0", "255.255.255.0");
    Ipv4InterfaceContainer apIf = ipv4.Assign(apDevice);
    Ipv4InterfaceContainer staIfs = ipv4.Assign(staDevices);
    Ipv4InterfaceContainer legacyIfs = ipv4.Assign(legacyDevices);

    NeighborCacheHelper neighborCache;
    neighborCache.PopulateNeighborCache();

    // --- Radio energy accounting: joules instead of awake time ---
    energy::DeviceEnergyModelContainer energyModels;
    if (energy)
    {
        BasicEnergySourceHelper sourceHelper;
        // never deplete: the source only integrates the drawn current
        sourceHelper.Set("BasicEnergySourceInitialEnergyJ", DoubleValue(1e4));
        auto sources = sourceHelper.Install(staNodes);
        WifiRadioEnergyModelHelper radioHelper;
        radioHelper.Set("SleepCurrentA", DoubleValue(sleepCurrentA));
        energyModels = radioHelper.Install(staDevices, sources);
    }

    // Static association, PM mode alignment and Block Ack establishment:
    // bypasses the frame exchanges that would otherwise collide when many
    // stations associate simultaneously at startup. Disable (--staticSetup=0)
    // to reproduce the in-band PM-mode-switch wedge (see THEORY-NOTES f).
    auto apWifiDev = DynamicCast<WifiNetDevice>(apDevice.Get(0));
    if (staticSetup)
    {
        WifiStaticSetupHelper::SetStaticAssociation(apWifiDev, staDevices);
        WifiStaticSetupHelper::SetStaticBlockAck(apWifiDev, staDevices, {0});
        if (legacy > 0)
        {
            WifiStaticSetupHelper::SetStaticAssociation(apWifiDev, legacyDevices);
            WifiStaticSetupHelper::SetStaticBlockAck(apWifiDev, legacyDevices, {0});
        }
    }
    // saturated uplink from the legacy stations (1000-byte UDP at 20 Mb/s each)
    for (uint32_t i = 0; i < legacy; ++i)
    {
        UdpClientHelper client(apIf.GetAddress(0), 5000);
        client.SetAttribute("MaxPackets", UintegerValue(0));
        client.SetAttribute("Interval", TimeValue(MicroSeconds(400)));
        client.SetAttribute("PacketSize", UintegerValue(1000));
        ApplicationContainer app = client.Install(legacyNodes.Get(i));
        app.Start(Seconds(appStart));
    }
    ApplicationContainer legacySink;
    if (legacy > 0)
    {
        UdpServerHelper sink(5000);
        legacySink = sink.Install(apNode.Get(0));
        legacySink.Start(Seconds(0));
    }
    // R-TWT emulation: the legacy stations defer during every SP of the
    // schedule (the union of all stations' SPs); a counter handles overlaps.
    if (rtwt && legacy > 0)
    {
        auto gate = std::make_shared<int>(0);
        auto bssid = apWifiDev->GetMac()->GetAddress();
        std::vector<Ptr<WifiMac>> legacyMacs;
        for (uint32_t i = 0; i < legacy; ++i)
        {
            legacyMacs.push_back(DynamicCast<WifiNetDevice>(legacyDevices.Get(i))->GetMac());
        }
        auto setGate = [=](int delta) {
            int before = *gate;
            *gate += delta;
            if (before == 0 && *gate > 0)
            {
                for (auto& mac : legacyMacs)
                {
                    mac->BlockUnicastTxOnLinks(WifiQueueBlockedReason::WAIT_UNTIL_DTIM, bssid, {0});
                }
            }
            else if (before > 0 && *gate == 0)
            {
                for (auto& mac : legacyMacs)
                {
                    mac->UnblockUnicastTxOnLinks(WifiQueueBlockedReason::WAIT_UNTIL_DTIM, bssid, {0});
                }
            }
        };
        for (uint32_t i = 0; i < nStations; ++i)
        {
            const Time T = schedule[i].wakeInterval;
            const Time d = schedule[i].wakeDuration;
            for (Time t = anchor + schedule[i].offset; t < Seconds(simTime); t += T)
            {
                if (t < Seconds(appStart))
                {
                    continue;
                }
                Simulator::Schedule(t - Simulator::Now(), [setGate]() { setGate(+1); });
                Simulator::Schedule(t + d - Simulator::Now(), [setGate]() { setGate(-1); });
            }
        }
    }

    std::vector<double> trueLoss = lossRates; // the loss rates in force (may change at pChangeAt)
    if (fading)
    {
        Ptr<SpFadingErrorModel> fadingModel = CreateObject<SpFadingErrorModel>();
        fadingModel->m_sizeThreshold = payload + 20;
        for (uint32_t i = 0; i < nStations; ++i)
        {
            fadingModel->SetRate(staIfs.GetAddress(i), lossRates[i]);
        }
        Simulator::Schedule(Seconds(1.5),
                            &WifiPhy::SetPostReceptionErrorModel,
                            apWifiDev->GetPhy(),
                            Ptr<ErrorModel>(fadingModel));
        if (pChangeAt > 0)
        {
            // a channel change the scheduler was not told about
            Simulator::Schedule(Seconds(pChangeAt), [&, fadingModel]() {
                for (uint32_t i = 0; i < nStations; ++i)
                {
                    trueLoss[i] = changedLoss[i];
                    fadingModel->SetRate(staIfs.GetAddress(i), trueLoss[i]);
                }
            });
        }
    }

    // --- Status update traffic: one update per wake interval per station ---
    uint16_t port = 4000;
    UdpServerHelper server(port);
    ApplicationContainer serverApp = server.Install(apNode.Get(0));
    serverApp.Start(Seconds(0));
    serverApp.Get(0)->TraceConnectWithoutContext("RxWithAddresses", MakeCallback(&RxTrace));

    std::vector<Ptr<GridSender>> senders(nStations);
    for (uint32_t i = 0; i < nStations; ++i)
    {
        g_addrToId[staIfs.GetAddress(i)] = i;
        // Generate-at-will: a sample that missed its SP is superseded by the
        // next one, so it must expire from the MAC queue before the next SP
        // (otherwise losses build a backlog of stale samples; see the
        // multi-link driver). Lifetime = wake interval - 1 ms.
        Config::Set("/NodeList/" + std::to_string(staNodes.Get(i)->GetId()) +
                        "/DeviceList/*/$ns3::WifiNetDevice/Mac/BE_Txop/Queue/MaxDelay",
                    TimeValue(schedule[i].wakeInterval - MilliSeconds(1)));
        // generate just before each SP (generate-at-will): the sender
        // follows the station's SP grid and any later re-plan of it
        Ptr<GridSender> app = CreateObject<GridSender>();
        app->Setup(InetSocketAddress(apIf.GetAddress(0), port), payload);
        app->SetSchedule(anchor, schedule[i].offset, schedule[i].wakeInterval);
        staNodes.Get(i)->AddApplication(app);
        app->SetStartTime(Seconds(appStart));
        senders[i] = app;
    }

    // --- Robustness: AP-side re-planning with estimated success rates ---
    std::vector<double> pHat(nStations, 0.0);
    std::vector<uint64_t> rxAtLastPlan(nStations, 0);
    // SP opportunities each station has had: integrated from the schedule
    // history (periods change at re-plans), so the measured per-SP success
    // divides receptions by the actual number of SPs, not by a count
    // inferred from the final period
    std::vector<double> spOpportunities(nStations, 0.0);
    std::vector<double> spSince(nStations, appStart);
    auto accrueSps = [&](uint32_t i, double now) {
        spOpportunities[i] += (now - spSince[i]) / schedule[i].wakeInterval.GetSeconds();
        spSince[i] = now;
    };
    // statistics window: AoI integrals, reception and SP counts restart at
    // statsFrom (e.g. right after a channel change)
    std::vector<uint64_t> rxAtRestart(nStations, 0);
    std::vector<double> spAtRestart(nStations, 0.0);
    if (statsFrom > 0)
    {
        Simulator::Schedule(Seconds(statsFrom), [&]() {
            for (uint32_t i = 0; i < nStations; ++i)
            {
                g_aoi[i].Restart();
                accrueSps(i, Simulator::Now().GetSeconds());
                rxAtRestart[i] = g_aoi[i].rxCount;
                spAtRestart[i] = spOpportunities[i];
            }
        });
    }
    uint32_t nReplans = 0;
    std::function<void()> replan;
    replan = [&]() {
        Time now = Simulator::Now();
        std::vector<TwtStationInfo> input = stations;
        for (uint32_t i = 0; i < nStations; ++i)
        {
            double spsBefore = spOpportunities[i];
            accrueSps(i, now.GetSeconds());
            if (estimate)
            {
                // SP outcomes since the last plan: receptions over the SPs
                // the station actually had in the window
                double sps = spOpportunities[i] - spsBefore;
                double rx = static_cast<double>(g_aoi[i].rxCount - rxAtLastPlan[i]);
                double sample = std::min(1.0, std::max(0.01, rx / std::max(sps, 1.0)));
                pHat[i] = nReplans == 0 ? sample : 0.5 * pHat[i] + 0.5 * sample;
                input[i].attemptSuccessProb = pHat[i];
            }
            rxAtLastPlan[i] = g_aoi[i].rxCount;
        }
        auto fresh = scheduler->Recompute(input);
        if (fresh.size() != nStations)
        {
            std::cout << "re-plan at " << now.GetSeconds() << " s left a station unplaced; kept\n";
        }
        else
        {
            uint32_t changed = 0;
            std::cout << "re-plan at " << now.GetSeconds() << " s:";
            for (const auto& e : fresh)
            {
                if (e.wakeInterval != schedule[e.stationId].wakeInterval)
                {
                    ++changed;
                }
                std::cout << " " << std::setprecision(2) << input[e.stationId].attemptSuccessProb
                          << "/" << e.wakeInterval.GetMilliSeconds();
            }
            std::cout << " (" << changed << " intervals changed)\n";
            for (const auto& e : fresh)
            {
                schedule[e.stationId] = e;
                auto mac = DynamicCast<StaWifiMac>(
                    DynamicCast<WifiNetDevice>(staDevices.Get(e.stationId))->GetMac());
                auto psm = DynamicCast<TwtPowerSaveManager>(mac->GetPowerSaveManager());
                psm->SetLinkSchedule(0, {e.wakeInterval, e.wakeDuration, e.offset});
                psm->Reanchor(0);
                senders[e.stationId]->SetSchedule(anchor, e.offset, e.wakeInterval);
                // the queue lifetime follows the new interval (one SP, one sample)
                Config::Set("/NodeList/" + std::to_string(staNodes.Get(e.stationId)->GetId()) +
                                "/DeviceList/*/$ns3::WifiNetDevice/Mac/BE_Txop/Queue/MaxDelay",
                            TimeValue(e.wakeInterval - MilliSeconds(1)));
            }
            ++nReplans;
        }
        Simulator::Schedule(Seconds(replanEvery), replan);
    };
    if (replanEvery > 0)
    {
        Simulator::Schedule(Seconds(appStart + replanEvery), replan);
    }

    Config::Connect("/NodeList/*/DeviceList/*/$ns3::WifiNetDevice/Phy/State/State",
                    MakeCallback(&PhyStateTrace));

    Simulator::Stop(Seconds(simTime));
    Simulator::Run();

    // --- Results ---
    std::cout << "\n--- Results (" << schedulerType << ", " << simTime << " s";
    if (statsFrom > 0)
    {
        std::cout << ", statistics from " << statsFrom << " s";
    }
    std::cout << ") ---\n";
    std::cout << std::setw(4) << "sta" << std::setw(8) << "w" << std::setw(10) << "rx"
              << std::setw(14) << "AoI [ms]" << std::setw(14) << "pred [ms]" << std::setw(8)
              << "pSucc" << std::setw(12) << "pred@p" << std::setw(12) << "duty"
              << std::setw(12) << "budget" << (energy ? "     mJ" : "") << "\n";
    double energySum = 0;
    double weightedPredMeas = 0;

    double weightedAoi = 0;
    double weightedPred = 0;
    double weightedDelta = 0;
    double weightedPeak = 0;
    double dutySum = 0;
    double totalWeight = 0;
    for (uint32_t i = 0; i < nStations; ++i)
    {
        Time measured = g_aoi[i].GetMeanAoi();
        // generate-at-will just before the SP: the reset value delta is the
        // generation guard plus the in-SP delivery delay, MEASURED per
        // station as the mean age right after a reception (as the
        // validation and arrivals drivers do; a 4 ms constant was used
        // before and biased the model by about 1.9 ms); per-SP success
        // probability = 1 - loss rate in force at the end of the run
        // (block fading: independent of the number of in-SP attempts)
        const Time delta = g_aoi[i].resetCount > 0 ? g_aoi[i].GetMeanResetAge() : MilliSeconds(2);
        Time predicted = TwtAoiModel::MeanAoi(schedule[i].wakeInterval, 1.0 - trueLoss[i], delta);
        accrueSps(i, simTime);
        uint32_t nodeId = staNodes.Get(i)->GetId();
        double duty = g_phyTotal[nodeId].IsZero()
                          ? 0
                          : g_awake[nodeId].GetSeconds() / g_phyTotal[nodeId].GetSeconds();

        // measured per-SP success: receptions over the SPs the station had
        // since its sender started (the schedule may have been re-planned;
        // the current interval is used)
        double pMeas = std::min(1.0,
                                (g_aoi[i].rxCount - rxAtRestart[i]) /
                                    std::max(spOpportunities[i] - spAtRestart[i], 1.0));
        Time predictedMeas =
            TwtAoiModel::MeanAoi(schedule[i].wakeInterval, std::max(pMeas, 0.01), delta);
        weightedDelta += stations[i].weight * delta.GetSeconds() * 1e3;
        weightedPredMeas += stations[i].weight * predictedMeas.GetSeconds() * 1e3;
        weightedAoi += stations[i].weight * measured.GetSeconds() * 1e3;
        weightedPred += stations[i].weight * predicted.GetSeconds() * 1e3;
        weightedPeak += stations[i].weight * g_aoi[i].GetMeanPeakAoi().GetSeconds() * 1e3;
        dutySum += duty;
        totalWeight += stations[i].weight;

        std::cout << std::setw(4) << i << std::setw(8) << stations[i].weight << std::setw(10)
                  << g_aoi[i].rxCount << std::setw(14) << std::setprecision(2)
                  << measured.GetSeconds() * 1e3 << std::setw(14)
                  << predicted.GetSeconds() * 1e3 << std::setw(8) << std::setprecision(3)
                  << pMeas << std::setw(12) << std::setprecision(2)
                  << predictedMeas.GetSeconds() * 1e3 << std::setw(12) << std::setprecision(4)
                  << duty << std::setw(12) << stations[i].dutyCycleBudget;
        if (energy)
        {
            double mJ = energyModels.Get(i)->GetTotalEnergyConsumption() * 1e3;
            energySum += mJ;
            std::cout << std::setw(12) << std::setprecision(1) << mJ;
        }
        std::cout << "\n";
    }
    std::cout << "Weighted mean AoI: " << std::setprecision(2) << weightedAoi / totalWeight
              << " ms (predicted " << weightedPred / totalWeight << " ms; with measured "
              << "per-SP success " << weightedPredMeas / totalWeight << " ms)\n";
    std::cout << "SUMMARY aoi_ms=" << weightedAoi / totalWeight
              << " peak_ms=" << weightedPeak / totalWeight
              << " duty=" << std::setprecision(5) << dutySum / nStations
              << " delta_ms=" << std::setprecision(3) << weightedDelta / totalWeight;
    if (energy)
    {
        // mean radio energy per station over the whole run, in mJ
        std::cout << " energy_mJ=" << std::setprecision(1) << energySum / nStations;
    }
    if (replanEvery > 0)
    {
        std::cout << " replans=" << nReplans;
    }
    if (legacy > 0)
    {
        // legacy uplink throughput (1000-byte datagrams) as the price of protection
        auto sink = DynamicCast<UdpServer>(legacySink.Get(0));
        std::cout << " legacy_mbps=" << std::setprecision(2)
                  << sink->GetReceived() * 1000.0 * 8 / ((simTime - appStart) * 1e6);
    }
    std::cout << "\n";

    Simulator::Destroy();
    return 0;
}
