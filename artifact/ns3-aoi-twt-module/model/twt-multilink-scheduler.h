#ifndef TWT_MULTILINK_SCHEDULER_H
#define TWT_MULTILINK_SCHEDULER_H

#include "twt-schedule.h"
#include "twt-scheduler.h"

#include "ns3/object.h"
#include "ns3/type-id.h"

#include <string>
#include <vector>

namespace ns3
{

/**
 * @ingroup aoi-twt
 *
 * A posteriori certificate of a multi-link schedule: the cost of the
 * returned schedule against the dual lower bound D(mu; 1) of the
 * multi-link relaxation, which bounds the optimum over all assignments and
 * schedules from below for every multiplier vector mu (weak duality).
 */
struct TwtMultiLinkCertificate
{
    double cost{0.0};          ///< sum_i c_{i,l(i)} T_i of the returned schedule (pre-expansion coefficients)
    double dualBound{0.0};     ///< D(mu; 1): lower bound on the multi-link optimum
    double ratio{0.0};         ///< cost / dualBound (certified approximation factor), 0 if undefined
    double gamma{0.0};         ///< Largest density share d_il / T_il(mu) among assigned (i, l)
    double floorInflation{1.0}; ///< max_l max_{i on l} d_max,l / T_il(mu): >1 when a link's largest SP binds
    double densityTarget{0.0}; ///< Density target used for the assignment
    std::vector<double> loads; ///< Per-link density after assignment, at the relaxation periods
    std::string variant;       ///< Rounding candidate that produced the schedule (PLAIN, CAPACITY, REPAIR, FLOOR)
};

/**
 * @ingroup aoi-twt
 *
 * Multi-link TWT scheduler: assign every station to exactly one link, then
 * run a single-link scheduler on each link independently.
 *
 * Algorithm (journal extension):
 * 1. Per station and link, size the SP as the single-link scheduler does
 *    (optimal attempt count), giving durations d_il, weighted age
 *    coefficients c_il = w_i (1/pSucc_il - 1/2) and floors f_il = d_il / rho_i.
 * 2. Solve the multi-link relaxation at the density target by subgradient
 *    ascent on its dual D(mu; rho) = sum_i min_l g_il(mu_l) - rho sum_l mu_l,
 *    g_il(mu) = min_{T >= f_il} (c_il T + mu d_il / T): an m-dimensional
 *    water-filling.
 * 3. Round the assignment. Default: three reduced-cost roundings are built
 *    (argmin_l g_il(mu_l) with least-loaded ties; the same restricted to the
 *    links where the station still fits under the target; the first followed
 *    by cheapest-move repairs of overloaded links), each is scheduled per
 *    link, and the cheapest complete result is kept -- the best-of candidate
 *    philosophy of the single-link scheduler. Alternatives: least load
 *    (Graham list scheduling of the density shares; exact for identical
 *    links) and round-robin (baseline).
 * 4. Per link, build the TwtStationInfo vector of the assigned stations and
 *    call the configured single-link scheduler (HarmonicGreedy by default);
 *    tag the entries with the link id.
 * 5. Certify a posteriori: cost of the returned schedule over D(mu; 1).
 *
 * With one link the result is exactly that of the single-link scheduler.
 */
class MultiLinkTwtScheduler : public Object
{
  public:
    /**
     * Register this type.
     * @return The object TypeId.
     */
    static TypeId GetTypeId();

    /// Rule used to round the fractional assignment to one link per station.
    enum AssignmentRule
    {
        REDUCED_COST, ///< best of three reduced-cost roundings by per-link pipeline cost
        LEAST_LOADED, ///< least-loaded link in density share (Graham list scheduling)
        ROUND_ROBIN   ///< station i to link i mod m (baseline)
    };

    /**
     * Compute a multi-link TWT schedule.
     *
     * @param stations Per-station inputs; every station must list the same
     *                 number of links (at least one).
     * @return One schedule entry (with linkId set) per station that the
     *         per-link scheduler could place.
     */
    std::vector<TwtScheduleEntry> Recompute(const std::vector<TwtMultiLinkStationInfo>& stations);

    /**
     * Certificate of the schedule returned by the last call to Recompute().
     * @return The certificate.
     */
    TwtMultiLinkCertificate GetLastCertificate() const;

    /**
     * Link assigned to each station (by input index) in the last call.
     * @return The assignment.
     */
    std::vector<uint8_t> GetLastAssignment() const;

  private:
    /// Per-(station, link) inputs after SP sizing.
    struct Prepared
    {
        size_t n{0};                              ///< Number of stations
        size_t m{0};                              ///< Number of links
        std::vector<std::vector<double>> d;       ///< SP durations d_il (seconds)
        std::vector<std::vector<double>> c;       ///< Weighted age coefficients c_il
        std::vector<std::vector<double>> f;       ///< Energy floors f_il (seconds)
        std::vector<std::vector<double>> pSucc;   ///< Per-SP success probability
        std::vector<std::vector<uint32_t>> k;     ///< Attempts per SP
    };

    /**
     * Size the SPs on every link.
     * @param stations Inputs.
     * @return The prepared arrays.
     */
    Prepared Prepare(const std::vector<TwtMultiLinkStationInfo>& stations) const;

    /**
     * Reduced cost g_il(mu) and its minimizing period.
     * @param prep Prepared arrays.
     * @param i Station index.
     * @param l Link index.
     * @param mu Multiplier of link l.
     * @param period [out] The minimizing period max(f_il, sqrt(mu d_il / c_il)).
     * @return g_il(mu).
     */
    static double ReducedCost(const Prepared& prep, size_t i, size_t l, double mu, double& period);

    /**
     * Dual function D(mu; target) and the per-link loads of the
     * station-wise minimizers.
     * @param prep Prepared arrays.
     * @param mu Multipliers.
     * @param target Density target.
     * @param load [out] Per-link density at the minimizers.
     * @return D(mu; target).
     */
    static double Dual(const Prepared& prep,
                       const std::vector<double>& mu,
                       double target,
                       std::vector<double>& load);

    /**
     * Subgradient ascent on the dual.
     * @param prep Prepared arrays.
     * @param target Density target.
     * @param value [out] Best dual value found.
     * @return The best multipliers found.
     */
    std::vector<double> DualAscent(const Prepared& prep, double target, double& value) const;

    /// Variant of the reduced-cost rounding.
    enum RoundingVariant
    {
        PLAIN,    ///< argmin reduced cost, ties to the least-loaded link
        CAPACITY, ///< argmin reduced cost among the links with room, else least overload
        REPAIR,   ///< PLAIN followed by cheapest moves off overloaded links
        FLOOR     ///< reduced cost plus the cost increase the link's largest-SP floor would cause
    };

    /**
     * Round the assignment.
     * @param prep Prepared arrays.
     * @param mu Multipliers of the relaxation at the density target.
     * @param rule Assignment rule.
     * @param variant Reduced-cost rounding variant (REDUCED_COST only).
     * @param gamma [out] Largest assigned density share.
     * @param load [out] Per-link density after assignment.
     * @return Link per station.
     */
    std::vector<uint8_t> Assign(const Prepared& prep,
                                const std::vector<double>& mu,
                                AssignmentRule rule,
                                RoundingVariant variant,
                                double& gamma,
                                std::vector<double>& load) const;

    /**
     * Run the per-link scheduler on an assignment.
     * @param stations Inputs.
     * @param prep Prepared arrays.
     * @param assign Link per station.
     * @param cost [out] sum_i c_{i,l(i)} T_i of the placed stations.
     * @return The entries (linkId set); fewer than stations.size() if a link failed to pack.
     */
    std::vector<TwtScheduleEntry> SchedulePerLink(
        const std::vector<TwtMultiLinkStationInfo>& stations,
        const Prepared& prep,
        const std::vector<uint8_t>& assign,
        double& cost) const;

    double m_densityTarget{0.9};              ///< Density target of the relaxation
    uint32_t m_maxAttempts{8};                ///< Max attempts per SP considered
    Time m_wakeDurationUnit;                  ///< Unit of the SP durations (0: none)
    uint32_t m_dualIterations{4000};          ///< Subgradient iterations
    AssignmentRule m_assignment{REDUCED_COST}; ///< Rounding rule
    TypeId m_linkSchedulerType;               ///< Single-link scheduler run per link
    TwtMultiLinkCertificate m_lastCertificate; ///< Certificate of the last schedule
    std::vector<uint8_t> m_lastAssignment;     ///< Assignment of the last schedule
};

} // namespace ns3

#endif // TWT_MULTILINK_SCHEDULER_H
