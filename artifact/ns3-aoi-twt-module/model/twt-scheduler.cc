#include "twt-scheduler.h"

#include "ns3/abort.h"
#include "ns3/assert.h"
#include "ns3/boolean.h"
#include "ns3/double.h"
#include "ns3/log.h"
#include "ns3/nstime.h"
#include "ns3/uinteger.h"

#include <algorithm>
#include <cmath>
#include <limits>
#include <numeric>

namespace ns3
{

NS_LOG_COMPONENT_DEFINE("TwtScheduler");

NS_OBJECT_ENSURE_REGISTERED(TwtScheduler);
NS_OBJECT_ENSURE_REGISTERED(EqualIntervalTwtScheduler);
NS_OBJECT_ENSURE_REGISTERED(HarmonicGreedyTwtScheduler);
NS_OBJECT_ENSURE_REGISTERED(EnergyGreedyTwtScheduler);

/// Tolerance for treating two SP boundaries as non-overlapping (seconds)
static constexpr double TIME_EPS = 1e-12;

TypeId
TwtScheduler::GetTypeId()
{
    static TypeId tid =
        TypeId("ns3::TwtScheduler")
            .SetParent<Object>()
            .SetGroupName("AoiTwt")
            .AddAttribute("WakeDurationUnit",
                          "Round every SP duration up to a multiple of this unit before "
                          "the schedule is computed (the TWT element carries the nominal "
                          "minimum wake duration in units of 256 microseconds). Zero "
                          "leaves the durations as computed.",
                          TimeValue(Seconds(0)),
                          MakeTimeAccessor(&TwtScheduler::m_wakeDurationUnit),
                          MakeTimeChecker(Seconds(0)));
    return tid;
}

double
TwtScheduler::RoundUpDuration(double seconds) const
{
    if (!m_wakeDurationUnit.IsStrictlyPositive())
    {
        return seconds;
    }
    const double unit = m_wakeDurationUnit.GetSeconds();
    return std::ceil(seconds / unit - 1e-9) * unit;
}

Time
TwtScheduler::RoundUpDuration(Time duration) const
{
    if (!m_wakeDurationUnit.IsStrictlyPositive())
    {
        return duration;
    }
    const int64_t unit = m_wakeDurationUnit.GetNanoSeconds();
    const int64_t d = duration.GetNanoSeconds();
    return NanoSeconds(((d + unit - 1) / unit) * unit);
}

TypeId
EqualIntervalTwtScheduler::GetTypeId()
{
    static TypeId tid = TypeId("ns3::EqualIntervalTwtScheduler")
                            .SetParent<TwtScheduler>()
                            .SetGroupName("AoiTwt")
                            .AddConstructor<EqualIntervalTwtScheduler>()
                            .AddAttribute("CompactOffsets",
                                          "Place offsets back-to-back (period >= sum_i d_i) "
                                          "instead of on uniform slots of width period / N "
                                          "(period >= N d_max). Only differs when service "
                                          "period durations are heterogeneous.",
                                          BooleanValue(false),
                                          MakeBooleanAccessor(
                                              &EqualIntervalTwtScheduler::m_compactOffsets),
                                          MakeBooleanChecker());
    return tid;
}

std::vector<TwtScheduleEntry>
EqualIntervalTwtScheduler::Recompute(const std::vector<TwtStationInfo>& stations)
{
    NS_LOG_FUNCTION(this << stations.size());
    std::vector<TwtScheduleEntry> entries;
    if (stations.empty())
    {
        return entries;
    }

    // Single attempt per SP; common period large enough that all SPs fit
    // back-to-back and every duty-cycle budget is respected.
    double maxDuration = 0.0;
    double minPeriod = 0.0;
    for (const auto& sta : stations)
    {
        double d = RoundUpDuration(sta.attemptAirtime + sta.wakeOverhead).GetSeconds();
        maxDuration = std::max(maxDuration, d);
        minPeriod = std::max(minPeriod, d / sta.dutyCycleBudget);
    }
    // Uniform slots need room for N copies of the longest SP; packing the SPs
    // back-to-back needs only their total. The two agree when the durations
    // are equal, which is the case in every equal-duration regime.
    double sumDuration = 0.0;
    for (const auto& sta : stations)
    {
        sumDuration += RoundUpDuration(sta.attemptAirtime + sta.wakeOverhead).GetSeconds();
    }
    const double packed = m_compactOffsets ? sumDuration : stations.size() * maxDuration;
    double period = std::max(packed, minPeriod);

    // exact integer grid: one stored period (rounded up to a whole ns) and
    // integer offsets, so the schedule is exactly periodic and disjoint
    auto periodNs = static_cast<int64_t>(std::ceil(period * 1e9 - 1e-6));
    const int64_t slotNs = periodNs / static_cast<int64_t>(stations.size());
    int64_t cursorNs = 0;
    for (uint32_t i = 0; i < stations.size(); ++i)
    {
        TwtScheduleEntry entry;
        entry.stationId = stations[i].id;
        entry.wakeInterval = NanoSeconds(periodNs);
        entry.wakeDuration =
            RoundUpDuration(stations[i].attemptAirtime + stations[i].wakeOverhead);
        if (m_compactOffsets)
        {
            entry.offset = NanoSeconds(cursorNs);
            cursorNs += entry.wakeDuration.GetNanoSeconds();
        }
        else
        {
            entry.offset = NanoSeconds(i * slotNs);
        }
        entries.push_back(entry);
    }
    return entries;
}

TypeId
HarmonicGreedyTwtScheduler::GetTypeId()
{
    static TypeId tid =
        TypeId("ns3::HarmonicGreedyTwtScheduler")
            .SetParent<TwtScheduler>()
            .SetGroupName("AoiTwt")
            .AddConstructor<HarmonicGreedyTwtScheduler>()
            .AddAttribute("DensityTarget",
                          "Maximum schedule density sum(d_i/T_i) before harmonic rounding",
                          DoubleValue(0.9),
                          MakeDoubleAccessor(&HarmonicGreedyTwtScheduler::m_densityTarget),
                          MakeDoubleChecker<double>(0.0, 1.0))
            .AddAttribute("MaxAttemptsPerSp",
                          "Maximum number of transmission attempts per service period",
                          UintegerValue(8),
                          MakeUintegerAccessor(&HarmonicGreedyTwtScheduler::m_maxAttempts),
                          MakeUintegerChecker<uint32_t>(1))
            .AddAttribute("ReinvestSlack",
                          "After rounding, halve the periods of the stations that gain the most "
                          "per unit of density while the density target allows it (step 3c)",
                          BooleanValue(true),
                          MakeBooleanAccessor(&HarmonicGreedyTwtScheduler::m_reinvestSlack),
                          MakeBooleanChecker())
            .AddAttribute("DyadicReservations",
                          "Place SPs via small-first best-fit over dyadic reservations "
                          "(the variant analysed in the conference paper; combine "
                          "with DensityTarget 0.25). If false, use earliest-fit "
                          "placement of the true SP durations. Ignored when "
                          "CertifyPacking is enabled.",
                          BooleanValue(false),
                          MakeBooleanAccessor(&HarmonicGreedyTwtScheduler::m_dyadicReservations),
                          MakeBooleanChecker())
            .AddAttribute("CertifyPacking",
                          "Always return a complete schedule with an approximation "
                          "bound. The practical candidate at DensityTarget is packed "
                          "first (the default mode's schedule); if it does not place "
                          "every station, three repairs are added: the halvings of step 3c "
                          "that still pack, the smallest uniform stretch of the "
                          "periods that packs (at most U + d_max/T_min by Theorem A), and "
                          "the pipeline at the lowered density target 1 - d_max/T_min; two "
                          "unconditional fallbacks (density 1/2 with floors 2 d_max, "
                          "min-period and candidate-argmin anchors) plus the uniform "
                          "schedule are always available. The cheapest complete "
                          "candidate is returned; see GetLastCertificate().",
                          BooleanValue(false),
                          MakeBooleanAccessor(&HarmonicGreedyTwtScheduler::m_certifyPacking),
                          MakeBooleanChecker());
    return tid;
}

std::vector<double>
HarmonicGreedyTwtScheduler::ComputeIdealPeriods(const std::vector<double>& minPeriods,
                                               const std::vector<double>& durations,
                                               const std::vector<double>& sqrtCoeffs,
                                               double densityTarget) const
{
    auto periodsFor = [&](double lambda) {
        std::vector<double> periods(minPeriods.size());
        for (size_t i = 0; i < minPeriods.size(); ++i)
        {
            periods[i] = std::max(minPeriods[i], std::sqrt(lambda * sqrtCoeffs[i]));
        }
        return periods;
    };
    auto densityOf = [&](const std::vector<double>& periods) {
        double density = 0.0;
        for (size_t i = 0; i < periods.size(); ++i)
        {
            density += durations[i] / periods[i];
        }
        return density;
    };

    // Energy-tight periods already meet the target: no relaxation needed.
    if (densityOf(periodsFor(0.0)) <= densityTarget)
    {
        return periodsFor(0.0);
    }

    // Density is monotone decreasing in lambda: grow an upper bracket,
    // then bisect.
    double hi = 1.0;
    while (densityOf(periodsFor(hi)) > densityTarget)
    {
        hi *= 2.0;
        NS_ABORT_MSG_IF(hi > 1e18, "Density target unreachable");
    }
    double lo = 0.0;
    for (int iter = 0; iter < 100; ++iter)
    {
        double mid = (lo + hi) / 2.0;
        if (densityOf(periodsFor(mid)) > densityTarget)
        {
            lo = mid;
        }
        else
        {
            hi = mid;
        }
    }
    return periodsFor(hi);
}

HarmonicGreedyTwtScheduler::Prepared
HarmonicGreedyTwtScheduler::Prepare(const std::vector<TwtStationInfo>& stations) const
{
    // Step 1: per-station SP sizing (energy-tight optimal attempt count).
    size_t n = stations.size();
    Prepared prep;
    prep.durations.resize(n);
    prep.minPeriods.resize(n);
    prep.sqrtCoeffs.resize(n);
    prep.ageCoeffs.resize(n);
    for (size_t i = 0; i < n; ++i)
    {
        const auto& sta = stations[i];
        double airtime = sta.attemptAirtime.GetSeconds();
        double overhead = sta.wakeOverhead.GetSeconds();
        NS_ABORT_MSG_IF(airtime <= 0, "Station " << sta.id << ": attempt airtime must be > 0");
        NS_ABORT_MSG_IF(sta.dutyCycleBudget <= 0 || sta.dutyCycleBudget > 1,
                        "Station " << sta.id << ": duty cycle budget must be in (0, 1]");
        NS_ABORT_MSG_IF(sta.weight <= 0, "Station " << sta.id << ": weight must be > 0");
        uint32_t k = TwtAoiModel::OptimalAttemptsPerSp(sta.attemptSuccessProb,
                                                       overhead / airtime,
                                                       m_maxAttempts);
        // The wake overhead is counted as part of the SP: it consumes both
        // energy and schedule space (the station is awake, the AP defers).
        prep.durations[i] = RoundUpDuration(k * airtime + overhead);
        prep.minPeriods[i] = prep.durations[i] / sta.dutyCycleBudget;
        double pSucc = TwtAoiModel::SuccessProbPerSp(sta.attemptSuccessProb, k);
        // weighted age coefficient w_i * a_i of the cost sum w_i a_i T_i
        prep.ageCoeffs[i] = sta.weight * (1.0 / pSucc - 0.5);
        prep.sqrtCoeffs[i] = prep.durations[i] / prep.ageCoeffs[i];
    }

    // Every period must be at least the largest SP duration: a longer SP
    // necessarily contains a wake-start of a shorter-period station, so the
    // relaxation floor is max(T_i^min, d_max) (Lemma "long SPs dominate
    // periods"). Fold d_max into the per-station floor.
    prep.dMax = *std::max_element(prep.durations.begin(), prep.durations.end());
    for (size_t i = 0; i < n; ++i)
    {
        prep.minPeriods[i] = std::max(prep.minPeriods[i], prep.dMax);
    }
    return prep;
}

double
HarmonicGreedyTwtScheduler::AssignPeriods(const Prepared& prep,
                                         double densityTarget,
                                         double floorMultiple,
                                         bool candidateAnchor,
                                         std::vector<double>& ideal,
                                         std::vector<double>& periods) const
{
    size_t n = prep.durations.size();
    std::vector<double> minPeriods = prep.minPeriods;
    if (floorMultiple > 1.0)
    {
        for (auto& t : minPeriods)
        {
            t = std::max(t, floorMultiple * prep.dMax);
        }
    }

    // Step 2: period assignment (square-root law by default; subclasses may
    // substitute a different policy).
    ideal = ComputeIdealPeriods(minPeriods, prep.durations, prep.sqrtCoeffs, densityTarget);

    // Step 3: round periods up to a harmonic grid t0 * 2^j. The choice of
    // the grid anchor t0 matters: each ideal period, folded by powers of
    // two into (tmin/2, tmin], is a candidate anchor (it makes that
    // station's rounding lossless); pick the candidate minimizing the
    // weighted AoI estimate of the rounded periods. The unconditional
    // fallback instead anchors at the smallest ideal period.
    double tmin = *std::min_element(ideal.begin(), ideal.end());
    auto roundedPeriods = [&](double t0) {
        std::vector<double> out(n);
        for (size_t i = 0; i < n; ++i)
        {
            double exponent = std::ceil(std::log2(ideal[i] / t0) - 1e-9);
            out[i] = t0 * std::pow(2.0, std::max(0.0, exponent));
        }
        return out;
    };
    auto costOf = [&](const std::vector<double>& p) {
        double cost = 0.0;
        for (size_t i = 0; i < n; ++i)
        {
            // weighted AoI estimate: w_i * a_i * T_i (constant terms omitted)
            cost += prep.ageCoeffs[i] * p[i];
        }
        return cost;
    };

    double bestAnchor = tmin;
    double bestCost = std::numeric_limits<double>::max();
    if (candidateAnchor)
    {
        for (size_t c = 0; c < n; ++c)
        {
            double fold = std::ceil(std::log2(ideal[c] / tmin) - 1e-9);
            double anchor = ideal[c] / std::pow(2.0, fold);
            double cost = costOf(roundedPeriods(anchor));
            if (cost < bestCost)
            {
                bestCost = cost;
                bestAnchor = anchor;
            }
        }
    }
    periods = roundedPeriods(bestAnchor);
    return costOf(periods);
}

void
HarmonicGreedyTwtScheduler::Reexpand(const std::vector<TwtStationInfo>& stations,
                                    const std::vector<double>& ideal,
                                    const std::vector<double>& periods,
                                    std::vector<double>& durations,
                                    double densityTarget) const
{
    // Step 3b: re-expand SPs. Rounding the period up leaves unused energy
    // and schedule budget; spending it on extra in-SP attempts raises the
    // SP success probability at zero AoI cost (at fixed T, more attempts
    // never hurt). Cap the expansion so each station keeps both its duty
    // cycle d/T <= rho and its allocated density share d/T_ideal.
    // The per-station share cap alone does not bound the total once step
    // 3c has halved a period (a halved station already exceeds its share),
    // so the expansion also draws on the remaining slack of the target and
    // the schedule's density never exceeds it. Without halvings the shares
    // sum to at most the target and the slack cap never binds. Finally,
    // two SPs fit together only if d_i + d_j <= gcd(T_i, T_j), which on
    // the harmonic grid is min(T_i, T_j) (Lemma "long SPs dominate
    // periods" is the case of the largest SP); an expansion that broke
    // this would make the schedule unpackable for every packer, so it is
    // capped there too.
    double slack = densityTarget;
    for (size_t i = 0; i < stations.size(); ++i)
    {
        slack -= durations[i] / periods[i];
    }
    for (size_t i = 0; i < stations.size(); ++i)
    {
        const auto& sta = stations[i];
        if (sta.attemptSuccessProb >= 1.0)
        {
            // extra attempts cannot raise the SP success probability:
            // expanding the SP would only waste energy
            continue;
        }
        double airtime = sta.attemptAirtime.GetSeconds();
        double overhead = sta.wakeOverhead.GetSeconds();
        double pairCap = std::numeric_limits<double>::max();
        for (size_t j = 0; j < stations.size(); ++j)
        {
            if (j != i)
            {
                pairCap = std::min(pairCap, std::min(periods[i], periods[j]) - durations[j]);
            }
        }
        double maxDuration = std::min({durations[i] * periods[i] / ideal[i],
                                       sta.dutyCycleBudget * periods[i],
                                       durations[i] + slack * periods[i],
                                       pairCap});
        if (maxDuration < durations[i])
        {
            continue;
        }
        auto k = static_cast<uint32_t>(std::floor((maxDuration - overhead) / airtime));
        k = std::min(k, m_maxAttempts);
        // with a wake-duration unit the expanded SP is rounded up as well
        // and must still fit under the caps
        while (k > 0 && RoundUpDuration(k * airtime + overhead) > maxDuration * (1.0 + 1e-12))
        {
            --k;
        }
        const double expanded = std::max(durations[i], RoundUpDuration(k * airtime + overhead));
        slack -= (expanded - durations[i]) / periods[i];
        durations[i] = expanded;
    }
}

uint32_t
HarmonicGreedyTwtScheduler::ReinvestSlack(
    const Prepared& prep,
    double densityTarget,
    std::vector<double>& periods,
    const std::function<bool(const std::vector<double>&)>& accept) const
{
    const size_t n = periods.size();
    std::vector<bool> blocked(n, false);
    auto density = [&]() {
        double u = 0.0;
        for (size_t i = 0; i < n; ++i)
        {
            u += prep.durations[i] / periods[i];
        }
        return u;
    };
    uint32_t halvings = 0;
    double u = density();
    while (true)
    {
        // the halving that lowers the cost the most per unit of density it
        // adds: gain a_i T_i / 2 for an extra density of d_i / T_i
        size_t best = n;
        double bestScore = 0.0;
        for (size_t i = 0; i < n; ++i)
        {
            const double half = periods[i] / 2.0;
            if (blocked[i] || half < prep.minPeriods[i] * (1.0 - 1e-12))
            {
                continue; // rejected before, energy floor or largest-SP floor
            }
            const double extra = prep.durations[i] / periods[i];
            if (u + extra > densityTarget * (1.0 + 1e-12))
            {
                continue;
            }
            const double score = prep.ageCoeffs[i] * periods[i] / 2.0 / extra;
            if (score > bestScore)
            {
                bestScore = score;
                best = i;
            }
        }
        if (best == n)
        {
            break;
        }
        const double extra = prep.durations[best] / periods[best];
        periods[best] /= 2.0;
        if (accept && !accept(periods))
        {
            periods[best] *= 2.0;
            blocked[best] = true;
            continue;
        }
        u += extra;
        ++halvings;
    }
    return halvings;
}

std::vector<TwtScheduleEntry>
HarmonicGreedyTwtScheduler::PackEarliestFit(const std::vector<TwtStationInfo>& stations,
                                           const std::vector<double>& periods,
                                           const std::vector<double>& durations,
                                           bool longestFirst) const
{
    // Exact integer grid. The real-arithmetic periods are t0 * 2^j; their
    // ratios to the smallest one are exact powers of two in floating point,
    // so the stored periods are derived from ONE quantized base by integer
    // multiplication (exact harmonicity), durations are rounded up and the
    // packing runs on the stored nanosecond values. Rounding the base up
    // keeps every energy budget and density target satisfied.
    size_t n = stations.size();
    std::vector<int64_t> periodsNs(n);
    std::vector<int64_t> durationsNs(n);
    std::vector<double> budgets(n);
    for (size_t i = 0; i < n; ++i)
    {
        budgets[i] = stations[i].dutyCycleBudget;
    }
    QuantizeHarmonic(periods, durations, budgets, periodsNs, durationsNs);

    std::vector<size_t> order(n);
    std::iota(order.begin(), order.end(), 0);
    std::sort(order.begin(), order.end(), [&](size_t a, size_t b) {
        if (longestFirst && periodsNs[a] == periodsNs[b])
        {
            return durationsNs[a] > durationsNs[b];
        }
        return periodsNs[a] < periodsNs[b];
    });

    std::vector<TwtScheduleEntry> entries;
    const int64_t hyperperiod = *std::max_element(periodsNs.begin(), periodsNs.end());
    // Occupied SP intervals [start, end) over [0, hyperperiod), sorted by start.
    std::vector<std::pair<int64_t, int64_t>> occupied;

    auto isFree = [&](int64_t start, int64_t end) {
        for (const auto& [s, e] : occupied)
        {
            if (start < e && s < end)
            {
                return false;
            }
        }
        return true;
    };

    for (size_t idx : order)
    {
        const int64_t period = periodsNs[idx];
        const int64_t duration = durationsNs[idx];
        NS_ASSERT_MSG(hyperperiod % period == 0, "stored periods are not harmonic");
        const int64_t reps = hyperperiod / period;

        // Candidate offsets: zero, plus every occupied-interval end folded
        // into [0, period). Scanned in increasing order this is exactly
        // earliest-fit: the left end of the leftmost free gap that fits.
        std::vector<int64_t> candidates{0};
        for (const auto& [s, e] : occupied)
        {
            candidates.push_back(e % period);
        }
        std::sort(candidates.begin(), candidates.end());
        candidates.erase(std::unique(candidates.begin(), candidates.end()), candidates.end());

        bool placed = false;
        for (int64_t phi : candidates)
        {
            if (phi + duration > period)
            {
                continue;
            }
            bool feasible = true;
            for (int64_t j = 0; j < reps && feasible; ++j)
            {
                feasible = isFree(phi + j * period, phi + j * period + duration);
            }
            if (feasible)
            {
                for (int64_t j = 0; j < reps; ++j)
                {
                    occupied.emplace_back(phi + j * period, phi + j * period + duration);
                }
                std::sort(occupied.begin(), occupied.end());

                TwtScheduleEntry entry;
                entry.stationId = stations[idx].id;
                entry.wakeInterval = NanoSeconds(period);
                entry.wakeDuration = NanoSeconds(duration);
                entry.offset = NanoSeconds(phi);
                entries.push_back(entry);
                placed = true;
                break;
            }
        }
        if (!placed)
        {
            NS_LOG_WARN("Could not place station " << stations[idx].id
                                                   << " (period=" << periods[idx]
                                                   << "s, duration=" << durations[idx] << "s)");
        }
    }
    return entries;
}

void
HarmonicGreedyTwtScheduler::QuantizeHarmonic(const std::vector<double>& periods,
                                            const std::vector<double>& durations,
                                            const std::vector<double>& budgets,
                                            std::vector<int64_t>& periodsNs,
                                            std::vector<int64_t>& durationsNs)
{
    // The TWT element carries the wake interval as a 16-bit mantissa times
    // 2^e microseconds and the target wake time as a TSF value in
    // microseconds, so the stored grid is the MICROSECOND grid: durations
    // are rounded up to whole microseconds, the base is rounded up to a
    // whole microsecond and then raised, if needed, to the smallest whole
    // microsecond at which every rounded duration still meets its duty
    // budget on the stored values (d'_i <= rho_i base 2^j_i). Every period
    // is the base times an exact power of two, so the stored schedule is
    // exactly harmonic, and the offsets the packer derives from stored
    // ends are whole microseconds as well.
    size_t n = periods.size();
    periodsNs.resize(n);
    durationsNs.resize(n);
    double base = *std::min_element(periods.begin(), periods.end());
    std::vector<int> levels(n);
    std::vector<int64_t> durationsUs(n);
    auto baseUs = static_cast<int64_t>(std::ceil(base * 1e6 - 1e-6));
    for (size_t i = 0; i < n; ++i)
    {
        double ratio = periods[i] / base;
        auto j = static_cast<int>(std::lround(std::log2(ratio)));
        NS_ASSERT_MSG(j >= 0 && std::abs(ratio - std::ldexp(1.0, j)) < 1e-9 * ratio,
                      "period " << periods[i] << " is not a power-of-two multiple of " << base);
        levels[i] = j;
        durationsUs[i] = static_cast<int64_t>(std::ceil(durations[i] * 1e6 - 1e-6));
        if (i < budgets.size() && budgets[i] > 0)
        {
            // smallest base (whole microseconds) with d'_i <= rho_i base 2^j
            auto need = static_cast<int64_t>(
                std::ceil(static_cast<double>(durationsUs[i]) / (budgets[i] * std::ldexp(1.0, j)) -
                          1e-9));
            baseUs = std::max(baseUs, need);
        }
    }
    for (size_t i = 0; i < n; ++i)
    {
        periodsNs[i] = (baseUs * 1000) << levels[i];
        durationsNs[i] = durationsUs[i] * 1000;
    }
}

bool
HarmonicGreedyTwtScheduler::PackDyadic(const std::vector<TwtStationInfo>& stations,
                                      const std::vector<double>& periods,
                                      const std::vector<double>& durations,
                                      std::vector<TwtScheduleEntry>& entries) const
{
    // Small-first best-fit over dyadic reservations: the placement
    // analysed in the conference paper. Each station reserves the
    // smallest dyadic divisor of the grid base that fits its SP; it
    // transmits only for its true duration inside the reservation.
    size_t n = stations.size();
    std::vector<size_t> order(n);
    std::iota(order.begin(), order.end(), 0);
    std::sort(order.begin(), order.end(), [&](size_t a, size_t b) {
        return periods[a] < periods[b];
    });

    double base = *std::min_element(periods.begin(), periods.end());
    if (!std::all_of(durations.begin(), durations.end(), [&](double d) {
            return d <= base + TIME_EPS;
        }))
    {
        return false;
    }

    struct FreeBlock
    {
        double pos;  ///< block start
        double size; ///< block length
    };

    std::vector<FreeBlock> blocks{{0.0, base}};
    double window = base;
    for (size_t idx : order)
    {
        while (periods[idx] > window * (1 + 1e-9))
        {
            size_t m = blocks.size();
            for (size_t b = 0; b < m; ++b)
            {
                blocks.push_back({blocks[b].pos + window, blocks[b].size});
            }
            window *= 2;
        }
        // smallest dyadic divisor of the base that fits the SP
        double dres =
            base / std::pow(2.0, std::floor(std::log2(base / durations[idx]) + 1e-9));

        auto best = blocks.end();
        for (auto it = blocks.begin(); it != blocks.end(); ++it)
        {
            if (it->size >= dres - TIME_EPS && (best == blocks.end() || it->size < best->size))
            {
                best = it;
            }
        }
        if (best == blocks.end())
        {
            NS_LOG_WARN("Dyadic packing failed for station " << stations[idx].id
                                                             << " (reservation=" << dres
                                                             << "s)");
            continue;
        }

        TwtScheduleEntry entry;
        entry.stationId = stations[idx].id;
        entry.wakeInterval = Seconds(periods[idx]);
        entry.wakeDuration = Seconds(durations[idx]);
        entry.offset = Seconds(best->pos);
        entries.push_back(entry);

        // carve the reservation from the left end; return the
        // staircase remainder (sizes dres, 2 dres, ..., size/2)
        double pos = best->pos;
        double size = best->size;
        blocks.erase(best);
        double off = pos + dres;
        double s = dres;
        while (off < pos + size - TIME_EPS)
        {
            blocks.push_back({off, s});
            off += s;
            s *= 2;
        }
    }
    return true;
}

TwtPackingCertificate
HarmonicGreedyTwtScheduler::Certify(const std::vector<double>& periods,
                                   const std::vector<double>& durations)
{
    TwtPackingCertificate cert;
    double tmin = *std::min_element(periods.begin(), periods.end());
    double dmax = *std::max_element(durations.begin(), durations.end());
    double density = 0.0;
    for (size_t i = 0; i < periods.size(); ++i)
    {
        density += durations[i] / periods[i];
    }
    cert.gamma = dmax / tmin;
    cert.density = density;
    // Theorem A: earliest-fit places every station if d_max <= T_min (1 - U).
    cert.certified = dmax <= tmin * (1.0 - density) + TIME_EPS;
    return cert;
}

std::vector<TwtScheduleEntry>
HarmonicGreedyTwtScheduler::PackWithRetry(const std::vector<TwtStationInfo>& stations,
                                         const std::vector<double>& periods,
                                         const std::vector<double>& durations) const
{
    // Earliest-fit fails mostly when, among stations of one period, short
    // SPs fragment the gaps before a long one arrives. Any nondecreasing
    // period order is covered by the packing certificate, so a second
    // attempt with the longest SP first costs nothing in the analysis.
    auto entries = PackEarliestFit(stations, periods, durations);
    if (entries.size() == stations.size())
    {
        return entries;
    }
    auto retry = PackEarliestFit(stations, periods, durations, true);
    return retry.size() > entries.size() ? retry : entries;
}

HarmonicGreedyTwtScheduler::Candidate
HarmonicGreedyTwtScheduler::SelectCertified(const std::vector<TwtStationInfo>& stations,
                                           const Prepared& prep) const
{
    // The approximation chain of a candidate (relaxation at target rho,
    // anchor rule, rounding) is valid for every schedule the packer
    // completes; the inequality d_max <= T_min (1 - U) (Theorem A) predicts
    // completion a priori, but completion itself is what the bound needs,
    // so every candidate is packed and judged by its outcome. The practical
    // candidate is the default mode's schedule; when it does not pack, its
    // repairs (pack-aware halvings, the smallest stretch, a lowered density
    // target) are added before the unconditional candidates.
    const double ln2 = std::log(2.0);
    const size_t n = stations.size();
    std::vector<Candidate> candidates;

    auto finish = [&](Candidate& c, double target, const std::string& variant, double bound) {
        c.cert = Certify(c.periods, c.durations);
        c.cert.densityTarget = target;
        c.cert.variant = variant;
        c.approxBound = bound;
        c.entries = PackWithRetry(stations, c.periods, c.durations);
        c.complete = c.entries.size() == n;
        candidates.push_back(c);
    };
    auto costOf = [&](const std::vector<double>& periods) {
        double cost = 0.0;
        for (size_t i = 0; i < n; ++i)
        {
            cost += prep.ageCoeffs[i] * periods[i];
        }
        return cost;
    };

    // (a) Practical candidate at the configured target: Algorithm 1,
    // lines 2-4, the default mode's schedule.
    {
        Candidate c;
        c.estCost = AssignPeriods(prep, m_densityTarget, 1.0, true, c.ideal, c.periods);
        if (m_reinvestSlack)
        {
            ReinvestSlack(prep, m_densityTarget, c.periods);
            c.estCost = costOf(c.periods);
        }
        c.durations = prep.durations;
        Reexpand(stations, c.ideal, c.periods, c.durations, m_densityTarget);
        finish(c, m_densityTarget, "practical", 1.0 / (m_densityTarget * ln2));
    }
    const bool practicalPacks = candidates.front().complete;

    // (a') Pack-aware reinvestment. The practical candidate fails because
    // of its halvings (step 3c shortens the base period and raises gamma).
    // Start again from the rounded schedule of line 3 and apply the same
    // greedy halvings, keeping each one only if the schedule still packs.
    // The result costs at most the rounded schedule, so the chain of
    // Theorem 2 applies to it unchanged (bound 1 / (rho ln 2)). If the
    // rounded schedule itself does not pack, this candidate is incomplete.
    if (m_reinvestSlack && !practicalPacks)
    {
        Candidate c;
        AssignPeriods(prep, m_densityTarget, 1.0, true, c.ideal, c.periods);
        auto packs = [&](const std::vector<double>& periods) {
            std::vector<double> durations = prep.durations;
            Reexpand(stations, c.ideal, periods, durations, m_densityTarget);
            return PackWithRetry(stations, periods, durations).size() == n;
        };
        if (packs(c.periods))
        {
            ReinvestSlack(prep, m_densityTarget, c.periods, packs);
        }
        c.estCost = costOf(c.periods);
        c.durations = prep.durations;
        Reexpand(stations, c.ideal, c.periods, c.durations, m_densityTarget);
        finish(c, m_densityTarget, "pack-aware", 1.0 / (m_densityTarget * ln2));
    }

    // (a'') Stretch. Multiplying every period of a schedule by s >= 1 keeps
    // it harmonic and within every energy budget, keeps a packing if there
    // was one (scale the offsets), and by Theorem A earliest-fit places
    // every station once s >= U + gamma. So the smallest stretch that packs
    // lies in [1, U + gamma]; bisect for it. The stretched schedule costs s
    // times the practical candidate: bound s / (rho ln 2).
    if (!practicalPacks)
    {
        const Candidate base = candidates.front();
        auto stretched = [&](double s) {
            std::vector<double> periods(n);
            for (size_t i = 0; i < n; ++i)
            {
                periods[i] = s * base.periods[i];
            }
            return periods;
        };
        auto packs = [&](double s) {
            return PackWithRetry(stations, stretched(s), base.durations).size() == n;
        };
        // the stored grid rounds durations and the base period up to whole
        // microseconds, hence the small margin on the Theorem A value
        double hi = std::max(1.0, base.cert.density + base.cert.gamma) * 1.002;
        bool found = packs(hi);
        for (int attempt = 0; attempt < 8 && !found; ++attempt)
        {
            hi *= 1.01;
            found = packs(hi);
        }
        if (found)
        {
            double lo = 1.0;
            for (int iter = 0; iter < 12; ++iter)
            {
                const double mid = (lo + hi) / 2.0;
                if (packs(mid))
                {
                    hi = mid;
                }
                else
                {
                    lo = mid;
                }
            }
            Candidate c;
            c.periods = stretched(hi);
            c.ideal = c.periods;
            c.durations = base.durations;
            c.estCost = hi * base.estCost;
            finish(c, m_densityTarget, "stretched", hi / (m_densityTarget * ln2));
        }
    }

    // (a''') Lowered target. Re-run lines 2-4 at the density target
    // 1 - gamma, the largest one for which Theorem A certifies earliest-fit
    // given the failed schedule's gamma, at most three times. Unlike the
    // stretch this re-solves the relaxation, so the density that has to go
    // is taken from the stations whose age suffers least; it is the
    // cheapest repair on some populations and the stretch on others (bound
    // 1 / (rho' ln 2) at the lowered target rho'). Re-expansion is capped at
    // d'_i <= T_min (1 - rho') so that Theorem A applies.
    if (!practicalPacks)
    {
        double target = m_densityTarget;
        double gamma = candidates.front().cert.gamma;
        for (int iter = 0; iter < 3; ++iter)
        {
            const double next = std::min(target, 1.0 - gamma);
            if (next < 0.05 || next > target - 1e-9)
            {
                break;
            }
            target = next;
            Candidate c;
            c.estCost = AssignPeriods(prep, target, 1.0, true, c.ideal, c.periods);
            if (m_reinvestSlack)
            {
                ReinvestSlack(prep, target, c.periods);
                c.estCost = costOf(c.periods);
            }
            c.durations = prep.durations;
            Reexpand(stations, c.ideal, c.periods, c.durations, target);
            const double cap =
                *std::min_element(c.periods.begin(), c.periods.end()) * (1.0 - target);
            for (size_t i = 0; i < n; ++i)
            {
                if (c.durations[i] > cap && c.durations[i] > prep.durations[i])
                {
                    const double airtime = stations[i].attemptAirtime.GetSeconds();
                    const double overhead = stations[i].wakeOverhead.GetSeconds();
                    double k = std::floor((cap - overhead) / airtime);
                    while (k > 0 && RoundUpDuration(k * airtime + overhead) > cap * (1.0 + 1e-12))
                    {
                        k -= 1.0;
                    }
                    c.durations[i] =
                        std::max(prep.durations[i], RoundUpDuration(k * airtime + overhead));
                }
            }
            finish(c, target, "lowered-target", 1.0 / (target * ln2));
            if (candidates.back().complete)
            {
                break;
            }
            gamma = candidates.back().cert.gamma;
        }
    }

    // (b) Unconditional fallbacks (Theorem C): density 1/2 with floors
    // 2 d_max. Rounding up keeps every period at or above the relaxation's
    // smallest period, hence at or above 2 d_max, so gamma <= 1/2 = 1 - rho
    // for ANY anchor and Theorem A packs. With the min-period anchor the
    // rounding costs below 2 (bound 4); with the candidate-argmin anchor it
    // costs 1/ln 2 (bound 2/ln 2 = 2.89), and since the min-period anchor
    // is one of the candidates the second is never worse.
    {
        Candidate c;
        c.estCost = AssignPeriods(prep, 0.5, 2.0, false, c.ideal, c.periods);
        c.durations = prep.durations;
        finish(c, 0.5, "theoremC-minanchor", 4.0);
    }
    {
        Candidate c;
        c.estCost = AssignPeriods(prep, 0.5, 2.0, true, c.ideal, c.periods);
        c.durations = prep.durations;
        finish(c, 0.5, "theoremC-candidate", 2.0 / ln2);
    }

    // (c) Uniform schedule: always packs back-to-back; it carries no bound
    // of its own but inherits the best bound of the complete candidates it
    // beats.
    {
        Candidate c;
        double uniformPeriod =
            std::max(*std::max_element(prep.minPeriods.begin(), prep.minPeriods.end()),
                     std::accumulate(prep.durations.begin(), prep.durations.end(), 0.0));
        c.periods.assign(n, uniformPeriod);
        c.ideal = c.periods;
        c.durations = prep.durations;
        c.estCost = 0.0;
        for (size_t i = 0; i < n; ++i)
        {
            c.estCost += prep.ageCoeffs[i] * uniformPeriod;
        }
        c.uniform = true;
        finish(c, 0.0, "uniform", 0.0);
    }

    double bestBound = 0.0;
    for (const auto& c : candidates)
    {
        if (c.complete && !c.uniform)
        {
            bestBound = bestBound == 0.0 ? c.approxBound : std::min(bestBound, c.approxBound);
        }
    }
    const Candidate* best = nullptr;
    for (const auto& c : candidates)
    {
        if (c.complete && (best == nullptr || c.estCost < best->estCost))
        {
            best = &c;
        }
    }
    NS_ASSERT_MSG(best != nullptr, "The uniform candidate always packs");
    Candidate chosen = *best;
    chosen.cert.approxBound = bestBound;
    NS_LOG_DEBUG("Certified mode returns " << chosen.cert.variant << " (gamma="
                                            << chosen.cert.gamma << ", U="
                                            << chosen.cert.density << ", a-priori certified="
                                            << chosen.cert.certified << ", bound=" << bestBound
                                            << ")");
    return chosen;
}

TwtPackingCertificate
HarmonicGreedyTwtScheduler::GetLastCertificate() const
{
    return m_lastCertificate;
}

std::vector<TwtScheduleEntry>
HarmonicGreedyTwtScheduler::Recompute(const std::vector<TwtStationInfo>& stations)
{
    NS_LOG_FUNCTION(this << stations.size());
    m_lastCertificate = TwtPackingCertificate();
    if (stations.empty())
    {
        return {};
    }
    Prepared prep = Prepare(stations);

    if (m_certifyPacking)
    {
        Candidate chosen = SelectCertified(stations, prep);
        m_lastCertificate = chosen.cert;
        return chosen.entries;
    }

    size_t n = stations.size();
    std::vector<double> ideal;
    std::vector<double> periods;
    double bestCost = AssignPeriods(prep, m_densityTarget, 1.0, true, ideal, periods);

    // Best-of safeguard: the rounding loss can make the multi-level harmonic
    // schedule worse than the best single-period (uniform) schedule, which
    // is always feasible if all SPs fit back-to-back; never return a
    // schedule worse than uniform.
    double uniformPeriod =
        std::max(*std::max_element(prep.minPeriods.begin(), prep.minPeriods.end()),
                 std::accumulate(prep.durations.begin(), prep.durations.end(), 0.0));
    double uniformCost = 0.0;
    for (size_t i = 0; i < n; ++i)
    {
        uniformCost += prep.ageCoeffs[i] * uniformPeriod;
    }
    // step 3c: rounding up left density unused; halve heavy periods while
    // the target allows (the halved periods stay harmonic).
    if (m_reinvestSlack)
    {
        const uint32_t halved = ReinvestSlack(prep, m_densityTarget, periods);
        if (halved > 0)
        {
            bestCost = 0.0;
            for (size_t i = 0; i < n; ++i)
            {
                bestCost += prep.ageCoeffs[i] * periods[i];
            }
        }
        NS_LOG_DEBUG("Reinvested rounding slack: " << halved << " halvings");
    }

    // Algorithm 1, line 6 (safeguard), against the schedule line 4 produced
    bool uniformChosen = false;
    if (uniformCost < bestCost)
    {
        NS_LOG_DEBUG("Uniform schedule (T=" << uniformPeriod
                                            << "s) beats the harmonic assignment");
        periods.assign(n, uniformPeriod);
        ideal = periods; // no rounding slack to re-expand
        uniformChosen = true;
    }

    std::vector<double> durations = prep.durations;
    Reexpand(stations, ideal, periods, durations, m_densityTarget);

    if (m_dyadicReservations && !uniformChosen)
    {
        std::vector<TwtScheduleEntry> entries;
        if (PackDyadic(stations, periods, durations, entries))
        {
            return entries;
        }
        NS_LOG_WARN("An SP exceeds the grid base; falling back to greedy placement");
    }
    auto entries = PackEarliestFit(stations, periods, durations);
    if (entries.size() == n)
    {
        return entries;
    }
    // Algorithm 1, line 6: a schedule that leaves a station out is never
    // returned. Run the certified chain, which always completes: the same
    // schedule packed longest-SP-first, its repairs (the halvings that
    // still pack; the smallest stretch that packs; the pipeline at a lowered
    // density target), the unconditional candidates and the uniform schedule. Its certificate is recorded so
    // callers can see that the fallback fired.
    NS_LOG_INFO("Earliest-fit left " << n - entries.size()
                                     << " station(s) unplaced; certified fallback");
    Candidate chosen = SelectCertified(stations, prep);
    m_lastCertificate = chosen.cert;
    m_lastCertificate.fallback = true;
    return chosen.entries;
}

TypeId
EnergyGreedyTwtScheduler::GetTypeId()
{
    static TypeId tid = TypeId("ns3::EnergyGreedyTwtScheduler")
                            .SetParent<HarmonicGreedyTwtScheduler>()
                            .SetGroupName("AoiTwt")
                            .AddConstructor<EnergyGreedyTwtScheduler>();
    return tid;
}

std::vector<double>
EnergyGreedyTwtScheduler::ComputeIdealPeriods(const std::vector<double>& minPeriods,
                                             const std::vector<double>& durations,
                                             const std::vector<double>& sqrtCoeffs,
                                             double densityTarget) const
{
    // Energy-greedy: start from the most aggressive (shortest) period each
    // duty-cycle budget allows, then -- if the schedule is overbooked --
    // stretch every period by a common factor to meet the density target.
    // Unlike the base class, the stretch is AoI-weight-unaware (uniform),
    // which is exactly the ingredient this baseline lacks.
    (void)sqrtCoeffs;
    (void)densityTarget;
    std::vector<double> periods = minPeriods;
    double density = 0.0;
    for (size_t i = 0; i < periods.size(); ++i)
    {
        density += durations[i] / periods[i];
    }
    // Stretch only enough to be just feasible (density 1); the downstream
    // harmonic rounding provides any remaining slack. Stretching all the way
    // to the density target would discard the aggressive short periods that
    // make this baseline strong on a uniform channel.
    if (density > 1.0)
    {
        for (double& T : periods)
        {
            T *= density;
        }
    }
    return periods;
}

} // namespace ns3
