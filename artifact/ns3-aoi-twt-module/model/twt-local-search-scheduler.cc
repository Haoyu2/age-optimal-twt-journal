#include "twt-local-search-scheduler.h"

#include "ns3/abort.h"
#include "ns3/boolean.h"
#include "ns3/double.h"
#include "ns3/log.h"
#include "ns3/object-factory.h"
#include "ns3/string.h"
#include "ns3/uinteger.h"

#include <algorithm>
#include <cmath>
#include <sstream>

namespace ns3
{

NS_LOG_COMPONENT_DEFINE("LocalSearchTwtScheduler");
NS_OBJECT_ENSURE_REGISTERED(LocalSearchTwtScheduler);

TypeId
LocalSearchTwtScheduler::GetTypeId()
{
    static TypeId tid =
        TypeId("ns3::LocalSearchTwtScheduler")
            .SetParent<HarmonicGreedyTwtScheduler>()
            .SetGroupName("AoiTwt")
            .AddConstructor<LocalSearchTwtScheduler>()
            .AddAttribute("MaxIterations",
                          "Cap on the improving moves applied per descent",
                          UintegerValue(1000),
                          MakeUintegerAccessor(&LocalSearchTwtScheduler::m_maxIterations),
                          MakeUintegerChecker<uint32_t>(1))
            .AddAttribute("TuneAttempts",
                          "Search over the attempts per SP as well as the periods",
                          BooleanValue(true),
                          MakeBooleanAccessor(&LocalSearchTwtScheduler::m_tuneAttempts),
                          MakeBooleanChecker())
            .AddAttribute("Starts",
                          "Comma-separated start schedules: Harmonic, Energy, Equal",
                          StringValue("Harmonic,Energy,Equal"),
                          MakeStringAccessor(&LocalSearchTwtScheduler::m_starts),
                          MakeStringChecker());
    return tid;
}

LocalSearchTwtScheduler::Report
LocalSearchTwtScheduler::GetLastReport() const
{
    return m_report;
}

void
LocalSearchTwtScheduler::Evaluate(const std::vector<TwtStationInfo>& stations, State& state)
{
    ++m_evaluations;
    const size_t n = stations.size();
    state.feasible = false;
    state.cost = 0.0;
    state.entries.clear();
    std::vector<double> periods(n);
    std::vector<double> durations(n);
    for (size_t i = 0; i < n; ++i)
    {
        const auto& sta = stations[i];
        periods[i] = state.base * std::ldexp(1.0, state.levels[i]);
        durations[i] = RoundUpDuration(state.attempts[i] * sta.attemptAirtime.GetSeconds() +
                                       sta.wakeOverhead.GetSeconds());
        if (durations[i] > sta.dutyCycleBudget * periods[i] * (1.0 + 1e-12))
        {
            return; // duty-cycle budget violated
        }
        const double pSucc = TwtAoiModel::SuccessProbPerSp(sta.attemptSuccessProb,
                                                           state.attempts[i]);
        state.cost += sta.weight * (1.0 / pSucc - 0.5) * periods[i];
    }
    state.entries = PackEarliestFit(stations, periods, durations);
    state.feasible = state.entries.size() == n;
}

bool
LocalSearchTwtScheduler::StateFromEntries(const std::vector<TwtStationInfo>& stations,
                                          const std::vector<TwtScheduleEntry>& entries,
                                          State& state)
{
    const size_t n = stations.size();
    if (entries.size() != n)
    {
        return false;
    }
    std::vector<Time> periods(n);
    std::vector<Time> durations(n);
    for (const auto& e : entries)
    {
        if (e.stationId >= n)
        {
            return false;
        }
        periods[e.stationId] = e.wakeInterval;
        durations[e.stationId] = e.wakeDuration;
    }
    const Time base = *std::min_element(periods.begin(), periods.end());
    state.base = base.GetSeconds();
    state.levels.assign(n, 0);
    state.attempts.assign(n, 1);
    for (size_t i = 0; i < n; ++i)
    {
        const double ratio = periods[i].GetSeconds() / base.GetSeconds();
        const double level = std::log2(ratio);
        const auto j = static_cast<int32_t>(std::lround(level));
        if (std::fabs(level - j) > 1e-6)
        {
            return false; // not harmonic
        }
        state.levels[i] = j;
        const auto& sta = stations[i];
        const double k =
            (durations[i] - sta.wakeOverhead).GetSeconds() / sta.attemptAirtime.GetSeconds();
        state.attempts[i] = static_cast<uint32_t>(std::max(1L, std::lround(k)));
        if (m_wakeDurationUnit.IsStrictlyPositive())
        {
            // the stored duration was rounded up to the unit: the attempt
            // count is the largest one whose rounded SP is that duration
            auto fit = static_cast<uint32_t>(std::max(1.0, std::floor(k + 1e-9)));
            while (fit > 1 && RoundUpDuration(fit * sta.attemptAirtime.GetSeconds() +
                                              sta.wakeOverhead.GetSeconds()) >
                                  durations[i].GetSeconds() * (1.0 + 1e-12))
            {
                --fit;
            }
            state.attempts[i] = fit;
        }
    }
    Evaluate(stations, state);
    return state.feasible;
}

uint32_t
LocalSearchTwtScheduler::Descend(const std::vector<TwtStationInfo>& stations, State& state)
{
    const size_t n = stations.size();
    static const double kBaseFactors[] = {std::exp2(-0.25),
                                          std::exp2(-0.125),
                                          std::exp2(0.125),
                                          std::exp2(0.25)};
    uint32_t moves = 0;
    while (moves < m_maxIterations)
    {
        State best = state;
        bool improved = false;
        auto consider = [&](State& cand) {
            // normalize: the smallest level is zero (the base carries it)
            const int32_t minLevel = *std::min_element(cand.levels.begin(), cand.levels.end());
            if (minLevel != 0)
            {
                cand.base *= std::ldexp(1.0, minLevel);
                for (auto& j : cand.levels)
                {
                    j -= minLevel;
                }
            }
            Evaluate(stations, cand);
            if (cand.feasible && cand.cost < best.cost * (1.0 - 1e-9))
            {
                best = cand;
                improved = true;
            }
        };

        for (size_t i = 0; i < n; ++i)
        {
            for (int32_t step : {-1, +1})
            {
                State cand = state;
                cand.levels[i] += step;
                consider(cand);
            }
            if (m_tuneAttempts)
            {
                if (state.attempts[i] > 1)
                {
                    State cand = state;
                    --cand.attempts[i];
                    consider(cand);
                }
                if (state.attempts[i] < m_maxAttempts)
                {
                    State cand = state;
                    ++cand.attempts[i];
                    consider(cand);
                }
            }
            for (size_t l = i + 1; l < n; ++l)
            {
                if (state.levels[i] != state.levels[l])
                {
                    State cand = state;
                    std::swap(cand.levels[i], cand.levels[l]);
                    consider(cand);
                }
            }
        }
        for (double f : kBaseFactors)
        {
            State cand = state;
            cand.base *= f;
            consider(cand);
        }
        if (!improved)
        {
            break;
        }
        state = best;
        ++moves;
    }
    return moves;
}

std::vector<TwtScheduleEntry>
LocalSearchTwtScheduler::Recompute(const std::vector<TwtStationInfo>& stations)
{
    NS_LOG_FUNCTION(this << stations.size());
    m_report = Report();
    m_evaluations = 0;
    if (stations.empty())
    {
        return {};
    }

    // start schedules from the constructive schedulers, configured alike
    std::vector<std::pair<std::string, std::string>> starts;
    std::stringstream ss(m_starts);
    std::string tok;
    while (std::getline(ss, tok, ','))
    {
        if (tok == "Harmonic")
        {
            starts.emplace_back(tok, "ns3::HarmonicGreedyTwtScheduler");
        }
        else if (tok == "Energy")
        {
            starts.emplace_back(tok, "ns3::EnergyGreedyTwtScheduler");
        }
        else if (tok == "Equal")
        {
            starts.emplace_back(tok, "ns3::EqualIntervalTwtScheduler");
        }
        else if (!tok.empty())
        {
            NS_LOG_WARN("Unknown start '" << tok << "' ignored");
        }
    }
    NS_ABORT_MSG_IF(starts.empty(), "LocalSearchTwtScheduler: no start schedule configured");

    State best;
    bool haveBest = false;
    for (const auto& [name, typeId] : starts)
    {
        ObjectFactory factory(typeId);
        if (typeId != "ns3::EqualIntervalTwtScheduler")
        {
            factory.Set("DensityTarget", DoubleValue(m_densityTarget));
            factory.Set("MaxAttemptsPerSp", UintegerValue(m_maxAttempts));
        }
        Ptr<TwtScheduler> starter = factory.Create<TwtScheduler>();
        State state;
        if (!StateFromEntries(stations, starter->Recompute(stations), state))
        {
            NS_LOG_INFO("Start " << name << " gave no complete harmonic schedule; skipped");
            continue;
        }
        if (name == "Harmonic")
        {
            m_report.harmonicCost = state.cost;
        }
        if (!haveBest || state.cost < m_report.bestStartCost)
        {
            m_report.bestStartCost = state.cost;
        }
        const double startCost = state.cost;
        const uint32_t moves = Descend(stations, state);
        NS_LOG_INFO("Start " << name << ": cost " << startCost << " -> " << state.cost << " in "
                             << moves << " moves");
        if (!haveBest || state.cost < best.cost)
        {
            best = state;
            haveBest = true;
            m_report.winner = name;
            m_report.iterations = moves;
        }
    }
    m_report.evaluations = m_evaluations;
    if (!haveBest)
    {
        NS_LOG_WARN("No start schedule was feasible; returning the Harmonic-Greedy schedule");
        return HarmonicGreedyTwtScheduler::Recompute(stations);
    }
    m_report.finalCost = best.cost;
    return best.entries;
}

} // namespace ns3
