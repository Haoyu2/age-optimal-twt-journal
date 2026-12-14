#ifndef TWT_LOCAL_SEARCH_SCHEDULER_H
#define TWT_LOCAL_SEARCH_SCHEDULER_H

#include "twt-scheduler.h"

#include <cstdint>
#include <string>
#include <vector>

namespace ns3
{

/**
 * @ingroup aoi-twt
 *
 * Local-search comparator with the same feasible-schedule interface as
 * HarmonicGreedyTwtScheduler: harmonic periods T_i = T0 * 2^(j_i), per-SP
 * attempt counts k_i, exact earliest-fit packing, per-station duty-cycle
 * budgets. It starts from the schedules of the existing schedulers
 * (Harmonic-Greedy, Energy-Greedy and Equal-Interval), applies
 * best-improvement moves on the model cost sum_i w_i (1 / P_i(k_i) - 1/2)
 * T_i until no move improves it, and returns the best of the converged
 * schedules. Moves: one station one octave up or down, one attempt more
 * or fewer, a swap of two stations' octaves, and a rescaling of the grid
 * base by 2^(+-1/8) or 2^(+-1/4). Every move is checked for feasibility
 * (duty budgets and a complete earliest-fit packing) before it is scored.
 *
 * The comparator exists to measure how much weighted age the constructive
 * scheduler leaves on the table inside the harmonic feasible space; it is
 * not meant for on-line use (its running time is quadratic in the number
 * of stations per iteration).
 */
class LocalSearchTwtScheduler : public HarmonicGreedyTwtScheduler
{
  public:
    /**
     * Register this type.
     * @return The object TypeId.
     */
    static TypeId GetTypeId();

    std::vector<TwtScheduleEntry> Recompute(
        const std::vector<TwtStationInfo>& stations) override;

    /**
     * Summary of the last search.
     */
    struct Report
    {
        double harmonicCost{0.0};  ///< Model cost of the Harmonic-Greedy start
        double bestStartCost{0.0}; ///< Model cost of the best start schedule
        double finalCost{0.0};     ///< Model cost of the returned schedule
        std::string winner;        ///< Start whose descent produced the result
        uint32_t iterations{0};    ///< Improving moves applied in that descent
        uint32_t evaluations{0};   ///< Packings evaluated over all descents
    };

    /**
     * @return The summary of the last call to Recompute().
     */
    Report GetLastReport() const;

  private:
    /**
     * A point of the search space.
     */
    struct State
    {
        double base{0.0};              ///< Grid base T0 (seconds)
        std::vector<int32_t> levels;   ///< Octave j_i of every station
        std::vector<uint32_t> attempts; ///< Attempts per SP k_i
        double cost{0.0};              ///< Model cost (valid when feasible)
        bool feasible{false};          ///< Duty budgets met and packing complete
        std::vector<TwtScheduleEntry> entries; ///< Packed schedule when feasible
    };

    /**
     * Score and pack a state: durations from the attempt counts, periods
     * from the base and the levels; infeasible states get feasible = false.
     *
     * @param stations Per-station inputs.
     * @param state [in,out] The state to evaluate.
     */
    void Evaluate(const std::vector<TwtStationInfo>& stations, State& state);

    /**
     * Build the search state that reproduces the schedule returned by
     * another scheduler (its periods must be harmonic).
     *
     * @param stations Per-station inputs.
     * @param entries The schedule to start from (one entry per station).
     * @param state [out] The corresponding state, evaluated.
     * @return true if the schedule was complete and harmonic.
     */
    bool StateFromEntries(const std::vector<TwtStationInfo>& stations,
                          const std::vector<TwtScheduleEntry>& entries,
                          State& state);

    /**
     * Best-improvement descent from a state.
     *
     * @param stations Per-station inputs.
     * @param state [in,out] Start state on entry, converged state on exit.
     * @return The number of improving moves applied.
     */
    uint32_t Descend(const std::vector<TwtStationInfo>& stations, State& state);

    uint32_t m_maxIterations{1000}; ///< Cap on improving moves per descent
    bool m_tuneAttempts{true};      ///< Include the attempt-count moves
    std::string m_starts{"Harmonic,Energy,Equal"}; ///< Start schedules to descend from
    Report m_report;                ///< Summary of the last search
    uint32_t m_evaluations{0};      ///< Packings evaluated in the current search
};

} // namespace ns3

#endif // TWT_LOCAL_SEARCH_SCHEDULER_H
