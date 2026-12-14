#ifndef TWT_SCHEDULER_H
#define TWT_SCHEDULER_H

#include "twt-schedule.h"

#include "ns3/object.h"

#include <cstdint>
#include <functional>
#include <string>
#include <vector>

namespace ns3
{

/**
 * @ingroup aoi-twt
 *
 * Abstract base class for AP-side TWT schedule policies.
 *
 * A scheduler maps per-station characteristics (AoI weight, energy budget,
 * channel quality) to a set of TWT agreements, i.e. (period, offset,
 * duration) triples. Concrete subclasses implement specific policies; the
 * MAC-layer mechanism that installs the agreements is intentionally kept
 * separate so that policies can be developed and unit-tested standalone.
 */
class TwtScheduler : public Object
{
  public:
    /**
     * Register this type.
     * @return The object TypeId.
     */
    static TypeId GetTypeId();

    /**
     * Compute a TWT schedule for a set of stations.
     *
     * @param stations Per-station inputs.
     * @return One schedule entry per station that could be scheduled;
     *         stations that could not be placed are omitted (a warning is
     *         logged).
     */
    virtual std::vector<TwtScheduleEntry> Recompute(
        const std::vector<TwtStationInfo>& stations) = 0;

  protected:
    /**
     * Round an SP duration up to the wake-duration unit (the TWT element
     * carries the nominal minimum wake duration in units of 256
     * microseconds). The identity when no unit is set.
     *
     * @param seconds SP duration in seconds.
     * @return The smallest multiple of the unit that is at least the duration.
     */
    double RoundUpDuration(double seconds) const;

    /**
     * Round an SP duration up to the wake-duration unit.
     *
     * @param duration SP duration.
     * @return The smallest multiple of the unit that is at least the duration.
     */
    Time RoundUpDuration(Time duration) const;

    Time m_wakeDurationUnit; ///< Unit of the SP durations (0: none, durations as computed)
};

/**
 * @ingroup aoi-twt
 *
 * Naive baseline: all stations share one wake interval with offsets
 * staggered uniformly.
 *
 * The common wake interval is chosen as the smallest value that respects
 * every station's duty-cycle budget and fits all service periods
 * back-to-back.
 *
 * Two offset layouts are available, selected by the CompactOffsets attribute.
 * With uniform slots (the default) every station is given a slot of width
 * T / N, so the period must satisfy T >= N d_max and short stations leave
 * their slot partly idle. With compact offsets each station is placed
 * immediately after its predecessor, so the period need only satisfy
 * T >= sum_i d_i. The two coincide when all service periods are equally
 * long, and differ by up to a factor N when they are not. Both layouts are
 * dominated by the duty-cycle floor max_i d_i / rho_i whenever that floor is
 * larger, which is the common case at small station counts.
 */
class EqualIntervalTwtScheduler : public TwtScheduler
{
  public:
    /**
     * Register this type.
     * @return The object TypeId.
     */
    static TypeId GetTypeId();

    std::vector<TwtScheduleEntry> Recompute(
        const std::vector<TwtStationInfo>& stations) override;

  private:
    /// Pack offsets back-to-back (T >= sum d_i) instead of on uniform slots
    /// of width T / N (T >= N d_max).
    bool m_compactOffsets{false};
};

/**
 * @ingroup aoi-twt
 *
 * Packing certificate attached to the schedule most recently computed by
 * HarmonicGreedyTwtScheduler (populated when its CertifyPacking attribute
 * is enabled).
 *
 * Earliest-fit placement in nondecreasing period order provably places
 * every station whenever the largest service period is at most
 * T_min (1 - U), where T_min is the smallest wake interval of the
 * schedule and U = sum_i d_i / T_i its density (the free set inside a
 * window of length T_min 2^j consists of at most 2^j gaps, because gaps
 * are only ever consumed from their left end). When that inequality holds
 * for the returned schedule, the approximation bound of the candidate that
 * produced it applies: 1 / (rho ln 2) for a candidate-argmin anchor at
 * density target rho, 2 / rho for the min-period anchor.
 */
struct TwtPackingCertificate
{
    bool certified{false};     ///< d_max <= T_min (1 - U) holds a priori for the returned schedule
    bool fallback{false};      ///< the default mode fell back to the certified chain (Algorithm 1, line 6)
    double gamma{0.0};         ///< d_max / T_min of the returned schedule
    double density{0.0};       ///< sum_i d_i / T_i of the returned schedule
    double densityTarget{0.0}; ///< density target of the returned candidate
    double approxBound{0.0};   ///< best approximation factor certified over all candidates (0 if none)
    std::string variant;       ///< candidate that was returned ("practical", "pack-aware", "stretched", "lowered-target", "theoremC-*", "uniform")
};

/**
 * @ingroup aoi-twt
 *
 * Weighted AoI-aware scheduler: square-root-law period assignment with
 * harmonic rounding and greedy non-overlapping offset packing.
 *
 * Algorithm:
 * 1. Per station, pick the energy-tight optimal SP length (attempt count)
 *    via TwtAoiModel::OptimalAttemptsPerSp.
 * 2. Assign ideal periods T_i = max(d_i / rho_i, sqrt(lambda d_i / (w_i a_i)))
 *    where a_i = 1/pSucc_i - 1/2, with lambda found by bisection so that the
 *    schedule density sum_i d_i / T_i meets the configured target.
 * 3. Round periods up to the harmonic grid T0 * 2^j (T0 = smallest ideal
 *    period), preserving energy feasibility and guaranteeing packability.
 * 4. Place offsets greedily in increasing period order, checking conflicts
 *    over the hyperperiod.
 */
class HarmonicGreedyTwtScheduler : public TwtScheduler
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
     * Packing certificate of the schedule returned by the last call to
     * Recompute(). Only populated when the CertifyPacking attribute is
     * enabled; otherwise the default (uncertified) value is returned. The
     * approxBound field is the approximation factor guaranteed for the
     * returned schedule (it packed completely, so the cost chain of its
     * candidate applies); the certified flag says whether Theorem A
     * predicted that packing a priori.
     *
     * @return The certificate of the last computed schedule.
     */
    TwtPackingCertificate GetLastCertificate() const;

  protected:
    /**
     * Compute the ideal (unrounded) per-station periods that the rounding
     * and packing stages operate on. The base class uses the AoI-weighted
     * square-root-law relaxation; subclasses may override to obtain a
     * different period-assignment policy while reusing the shared rounding,
     * packing and safeguard machinery.
     *
     * @param minPeriods Per-station floors max(d_i / rho_i, d_max) (seconds),
     *                   possibly raised further by the certified fallback.
     * @param durations Per-station SP durations (seconds).
     * @param sqrtCoeffs Per-station coefficients d_i / (w_i a_i) of the
     *                   square-root law.
     * @param densityTarget Maximum schedule density sum_i d_i / T_i.
     * @return Per-station ideal (unrounded) periods in seconds.
     */
    virtual std::vector<double> ComputeIdealPeriods(const std::vector<double>& minPeriods,
                                                    const std::vector<double>& durations,
                                                    const std::vector<double>& sqrtCoeffs,
                                                    double densityTarget) const;

    double m_densityTarget{0.9};      ///< Max schedule density before rounding
    bool m_reinvestSlack{true};       ///< Spend rounding slack on halving heavy periods (step 3c)
    uint32_t m_maxAttempts{8};        ///< Max attempts per SP considered
    bool m_dyadicReservations{false}; ///< Pack via SF-BF over dyadic reservations
    bool m_certifyPacking{false};     ///< Return only schedules carrying a packing certificate

    // The pipeline stages below are protected so that comparators with the
    // same feasible-schedule interface (LocalSearchTwtScheduler) can reuse
    // the SP sizing and the exact packer.

    /**
     * Per-station quantities derived from the station inputs (step 1 of the
     * algorithm): SP sizing and the coefficients of the relaxation.
     */
    struct Prepared
    {
        std::vector<double> durations;  ///< SP durations d_i = k_i s_i + c_w,i (seconds)
        std::vector<double> minPeriods; ///< Floors max(d_i / rho_i, d_max) (seconds)
        std::vector<double> sqrtCoeffs; ///< d_i / (w_i a_i) for the square-root law
        std::vector<double> ageCoeffs;  ///< w_i a_i = w_i (1 / pSucc_i - 1/2)
        double dMax{0.0};               ///< Largest SP duration (seconds)
    };

    /**
     * One candidate schedule considered by the certified mode.
     */
    struct Candidate
    {
        std::vector<double> ideal;     ///< Unrounded periods (seconds)
        std::vector<double> periods;   ///< Rounded periods (seconds)
        std::vector<double> durations; ///< SP durations after re-expansion (seconds)
        double estCost{0.0};           ///< sum_i w_i a_i T_i with pre-expansion coefficients
        double approxBound{0.0};       ///< Approximation factor if certified
        bool uniform{false};           ///< Uniform (single-period) schedule
        bool complete{false};          ///< Earliest-fit placed every station
        std::vector<TwtScheduleEntry> entries; ///< Packed schedule of this candidate
        TwtPackingCertificate cert;    ///< Certificate of this candidate
    };

    /**
     * Step 1: SP sizing and relaxation coefficients.
     * @param stations Per-station inputs.
     * @return Derived per-station quantities.
     */
    Prepared Prepare(const std::vector<TwtStationInfo>& stations) const;

    /**
     * Steps 2-3: relaxation at a density target, anchor choice and
     * power-of-two rounding.
     *
     * @param prep Derived per-station quantities.
     * @param densityTarget Density target of the relaxation.
     * @param floorMultiple Raise every period floor to at least this multiple
     *                      of d_max (1 leaves the floors unchanged).
     * @param candidateAnchor Choose the grid anchor by candidate-argmin
     *                        (true) or use the smallest ideal period (false).
     * @param ideal [out] Unrounded periods (seconds).
     * @param periods [out] Rounded periods (seconds).
     * @return The weighted-AoI estimate sum_i w_i a_i T_i of the rounded periods.
     */
    double AssignPeriods(const Prepared& prep,
                         double densityTarget,
                         double floorMultiple,
                         bool candidateAnchor,
                         std::vector<double>& ideal,
                         std::vector<double>& periods) const;

    /**
     * Step 3c: spend the density that rounding up left unused on shorter
     * periods. Rounding every period up to the grid lowers the density
     * below the target; while the target allows it, halve the period of
     * the station whose cost falls the most per unit of density added
     * (largest a_i T_i^2 / d_i), subject to its floor max(d_i/rho_i, d_max).
     * Halving keeps the schedule harmonic, lowers the cost sum a_i T_i and
     * keeps the density at or below the target, so the certificate chain
     * of the certified variant is unchanged for every schedule the packer
     * completes.
     *
     * @param prep Derived per-station quantities (floors, durations, coefficients).
     * @param densityTarget Density the halved schedule may not exceed.
     * @param periods [in,out] Rounded harmonic periods (seconds).
     * @param accept Optional test applied to the periods after each
     *               tentative halving; a halving it rejects is undone and
     *               that station is not halved again. The repair of
     *               Algorithm 1, line 6 passes "the schedule still packs",
     *               so that only halvings that keep a packing are kept.
     * @return The number of halvings applied.
     */
    uint32_t ReinvestSlack(
        const Prepared& prep,
        double densityTarget,
        std::vector<double>& periods,
        const std::function<bool(const std::vector<double>&)>& accept = {}) const;

    /**
     * Step 3b: spend rounding slack on extra in-SP attempts (only when
     * pSucc < 1), keeping each station's duty cycle and density share and
     * the schedule's density at most the target (Algorithm 1, line 4:
     * "into the remaining slack").
     *
     * @param stations Per-station inputs.
     * @param ideal Unrounded periods (seconds).
     * @param periods Rounded periods (seconds).
     * @param durations [in,out] SP durations (seconds).
     * @param densityTarget Density the expanded schedule may not exceed.
     *
     * Each expansion also keeps d_i + d_j <= min(T_i, T_j) for every other
     * station j, a necessary condition for two SPs on the harmonic grid to
     * be disjoint.
     */
    void Reexpand(const std::vector<TwtStationInfo>& stations,
                  const std::vector<double>& ideal,
                  const std::vector<double>& periods,
                  std::vector<double>& durations,
                  double densityTarget) const;

    /**
     * Step 4 (practical): earliest-fit offset packing in nondecreasing
     * period order over the hyperperiod.
     *
     * @param stations Per-station inputs.
     * @param periods Rounded periods (seconds).
     * @param durations SP durations (seconds).
     * @param longestFirst Among stations of equal period, place the longest
     *                     SP first (still a nondecreasing period order, so
     *                     the packing certificate applies unchanged).
     * @return Schedule entries for the stations that could be placed.
     */
    std::vector<TwtScheduleEntry> PackEarliestFit(const std::vector<TwtStationInfo>& stations,
                                                  const std::vector<double>& periods,
                                                  const std::vector<double>& durations,
                                                  bool longestFirst = false) const;

    /**
     * Earliest-fit in the default order and, if that leaves a station out,
     * once more with the longest SP first among equal periods.
     *
     * @param stations Per-station inputs.
     * @param periods Rounded periods (seconds).
     * @param durations SP durations (seconds).
     * @return The entries of the attempt that placed more stations.
     */
    std::vector<TwtScheduleEntry> PackWithRetry(const std::vector<TwtStationInfo>& stations,
                                                const std::vector<double>& periods,
                                                const std::vector<double>& durations) const;

    /**
     * Step 4 (analysis variant of the conference paper): small-first
     * best-fit over dyadic reservations.
     *
     * @param stations Per-station inputs.
     * @param periods Rounded periods (seconds).
     * @param durations SP durations (seconds).
     * @param entries [out] Schedule entries for the stations that could be placed.
     * @return false if some SP exceeds the grid base, in which case the
     *         caller should fall back to earliest-fit placement.
     */
    bool PackDyadic(const std::vector<TwtStationInfo>& stations,
                    const std::vector<double>& periods,
                    const std::vector<double>& durations,
                    std::vector<TwtScheduleEntry>& entries) const;

    /**
     * Derive exact integer periods and durations on the microsecond grid
     * of the TWT element from the real-arithmetic harmonic ones: durations
     * are rounded up to whole microseconds, the smallest period is rounded
     * up to a whole microsecond and raised, if needed, so that every
     * rounded duration still meets its duty budget on the stored values,
     * and every other period is that base times its exact power of two.
     * The stored schedule is then exactly harmonic, representable in the
     * TWT element, and the packer works on the stored values.
     *
     * @param periods Harmonic periods t0 * 2^j (seconds).
     * @param durations SP durations (seconds).
     * @param budgets Per-station duty-cycle budgets (empty: not enforced).
     * @param periodsNs [out] Stored periods (ns), whole microseconds, exactly harmonic.
     * @param durationsNs [out] Stored durations (ns), whole microseconds.
     */
    static void QuantizeHarmonic(const std::vector<double>& periods,
                                 const std::vector<double>& durations,
                                 const std::vector<double>& budgets,
                                 std::vector<int64_t>& periodsNs,
                                 std::vector<int64_t>& durationsNs);

    /**
     * Evaluate the earliest-fit packing certificate d_max <= T_min (1 - U).
     *
     * @param periods Rounded periods (seconds).
     * @param durations SP durations (seconds).
     * @return The certificate (variant, target and bound left unset).
     */
    static TwtPackingCertificate Certify(const std::vector<double>& periods,
                                         const std::vector<double>& durations);

    /**
     * Certified mode: build and pack the candidate schedules (practical;
     * if it does not pack, its repairs "pack-aware", "stretched" and
     * "lowered-target";
     * two unconditional fallbacks; uniform), keep the ones that placed
     * every station and return the cheapest; its bound is the best bound
     * among the complete candidates.
     *
     * @param stations Per-station inputs.
     * @param prep Derived per-station quantities.
     * @return The selected candidate.
     */
    Candidate SelectCertified(const std::vector<TwtStationInfo>& stations,
                              const Prepared& prep) const;

    TwtPackingCertificate m_lastCertificate; ///< Certificate of the last schedule
};

/**
 * @ingroup aoi-twt
 *
 * Energy-first greedy scheduler, our rendering of a TASPER-style heuristic
 * (max energy efficiency with AoI as a soft constraint). Each station is
 * given its most energy-efficient period (the longest one its duty-cycle
 * budget allows, T_i = max(d_i / rho_i, d_max)); the shared harmonic
 * rounding, greedy packing and best-of-uniform safeguard then make the
 * schedule feasible. It differs from HarmonicGreedyTwtScheduler only in
 * lacking the AoI-weighted period assignment, so any AoI gain of the latter
 * is attributable to that step alone. Used as an evaluation baseline.
 */
class EnergyGreedyTwtScheduler : public HarmonicGreedyTwtScheduler
{
  public:
    /**
     * Register this type.
     * @return The object TypeId.
     */
    static TypeId GetTypeId();

  protected:
    std::vector<double> ComputeIdealPeriods(const std::vector<double>& minPeriods,
                                            const std::vector<double>& durations,
                                            const std::vector<double>& sqrtCoeffs,
                                            double densityTarget) const override;
};

} // namespace ns3

#endif // TWT_SCHEDULER_H
