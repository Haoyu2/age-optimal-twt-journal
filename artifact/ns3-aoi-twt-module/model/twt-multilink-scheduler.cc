#include "twt-multilink-scheduler.h"

#include "ns3/abort.h"
#include "ns3/double.h"
#include "ns3/enum.h"
#include "ns3/log.h"
#include "ns3/nstime.h"
#include "ns3/object-factory.h"
#include "ns3/uinteger.h"

#include <algorithm>
#include <cmath>
#include <limits>
#include <numeric>

namespace ns3
{

NS_LOG_COMPONENT_DEFINE("MultiLinkTwtScheduler");

NS_OBJECT_ENSURE_REGISTERED(MultiLinkTwtScheduler);

TypeId
MultiLinkTwtScheduler::GetTypeId()
{
    static TypeId tid =
        TypeId("ns3::MultiLinkTwtScheduler")
            .SetParent<Object>()
            .SetGroupName("AoiTwt")
            .AddConstructor<MultiLinkTwtScheduler>()
            .AddAttribute("DensityTarget",
                          "Density target of the multi-link relaxation (per link); also "
                          "passed to the per-link scheduler when it has such an attribute.",
                          DoubleValue(0.9),
                          MakeDoubleAccessor(&MultiLinkTwtScheduler::m_densityTarget),
                          MakeDoubleChecker<double>(0.0, 1.0))
            .AddAttribute("MaxAttemptsPerSp",
                          "Upper bound on transmission attempts per SP when sizing SPs.",
                          UintegerValue(8),
                          MakeUintegerAccessor(&MultiLinkTwtScheduler::m_maxAttempts),
                          MakeUintegerChecker<uint32_t>(1))
            .AddAttribute("WakeDurationUnit",
                          "Round every SP duration up to a multiple of this unit (256 "
                          "microseconds in the TWT element); zero leaves the durations as "
                          "computed. Passed on to the single-link scheduler.",
                          TimeValue(Seconds(0)),
                          MakeTimeAccessor(&MultiLinkTwtScheduler::m_wakeDurationUnit),
                          MakeTimeChecker(Seconds(0)))
            .AddAttribute("DualIterations",
                          "Subgradient iterations of the dual ascent.",
                          UintegerValue(4000),
                          MakeUintegerAccessor(&MultiLinkTwtScheduler::m_dualIterations),
                          MakeUintegerChecker<uint32_t>(1))
            .AddAttribute("Assignment",
                          "Rule that rounds the fractional assignment to one link per station.",
                          EnumValue(REDUCED_COST),
                          MakeEnumAccessor<AssignmentRule>(&MultiLinkTwtScheduler::m_assignment),
                          MakeEnumChecker(REDUCED_COST,
                                          "ReducedCost",
                                          LEAST_LOADED,
                                          "LeastLoaded",
                                          ROUND_ROBIN,
                                          "RoundRobin"))
            .AddAttribute("LinkScheduler",
                          "TypeId of the single-link scheduler run on each link.",
                          TypeIdValue(HarmonicGreedyTwtScheduler::GetTypeId()),
                          MakeTypeIdAccessor(&MultiLinkTwtScheduler::m_linkSchedulerType),
                          MakeTypeIdChecker());
    return tid;
}

MultiLinkTwtScheduler::Prepared
MultiLinkTwtScheduler::Prepare(const std::vector<TwtMultiLinkStationInfo>& stations) const
{
    Prepared prep;
    prep.n = stations.size();
    prep.m = stations.empty() ? 0 : stations[0].links.size();
    NS_ABORT_MSG_IF(prep.m == 0, "Multi-link stations must list at least one link");
    prep.d.assign(prep.n, std::vector<double>(prep.m));
    prep.c.assign(prep.n, std::vector<double>(prep.m));
    prep.f.assign(prep.n, std::vector<double>(prep.m));
    prep.pSucc.assign(prep.n, std::vector<double>(prep.m));
    prep.k.assign(prep.n, std::vector<uint32_t>(prep.m));
    for (size_t i = 0; i < prep.n; ++i)
    {
        const auto& sta = stations[i];
        NS_ABORT_MSG_IF(sta.links.size() != prep.m,
                        "Station " << sta.id << ": every station must list " << prep.m
                                   << " links");
        NS_ABORT_MSG_IF(sta.dutyCycleBudget <= 0 || sta.dutyCycleBudget > 1,
                        "Station " << sta.id << ": duty cycle budget must be in (0, 1]");
        NS_ABORT_MSG_IF(sta.weight <= 0, "Station " << sta.id << ": weight must be > 0");
        double overhead = sta.wakeOverhead.GetSeconds();
        for (size_t l = 0; l < prep.m; ++l)
        {
            double airtime = sta.links[l].attemptAirtime.GetSeconds();
            double p = sta.links[l].attemptSuccessProb;
            NS_ABORT_MSG_IF(airtime <= 0,
                            "Station " << sta.id << ": attempt airtime must be > 0 on link "
                                       << l);
            uint32_t k = TwtAoiModel::OptimalAttemptsPerSp(p, overhead / airtime, m_maxAttempts);
            prep.k[i][l] = k;
            prep.d[i][l] = k * airtime + overhead;
            if (m_wakeDurationUnit.IsStrictlyPositive())
            {
                const double unit = m_wakeDurationUnit.GetSeconds();
                prep.d[i][l] = std::ceil(prep.d[i][l] / unit - 1e-9) * unit;
            }
            prep.pSucc[i][l] = TwtAoiModel::SuccessProbPerSp(p, k);
            prep.c[i][l] = sta.weight * (1.0 / prep.pSucc[i][l] - 0.5);
            prep.f[i][l] = prep.d[i][l] / sta.dutyCycleBudget;
        }
    }
    return prep;
}

double
MultiLinkTwtScheduler::ReducedCost(const Prepared& prep,
                                   size_t i,
                                   size_t l,
                                   double mu,
                                   double& period)
{
    double unconstrained = mu > 0 ? std::sqrt(mu * prep.d[i][l] / prep.c[i][l]) : 0.0;
    period = std::max(prep.f[i][l], unconstrained);
    return prep.c[i][l] * period + mu * prep.d[i][l] / period;
}

double
MultiLinkTwtScheduler::Dual(const Prepared& prep,
                            const std::vector<double>& mu,
                            double target,
                            std::vector<double>& load)
{
    load.assign(prep.m, 0.0);
    double value = -target * std::accumulate(mu.begin(), mu.end(), 0.0);
    for (size_t i = 0; i < prep.n; ++i)
    {
        double best = std::numeric_limits<double>::infinity();
        double bestShare = 0.0;
        size_t bestLink = 0;
        for (size_t l = 0; l < prep.m; ++l)
        {
            double period;
            double g = ReducedCost(prep, i, l, mu[l], period);
            if (g < best)
            {
                best = g;
                bestShare = prep.d[i][l] / period;
                bestLink = l;
            }
        }
        value += best;
        load[bestLink] += bestShare;
    }
    return value;
}

std::vector<double>
MultiLinkTwtScheduler::DualAscent(const Prepared& prep, double target, double& value) const
{
    // Initial multiplier: the single-link water-filling multiplier of the
    // aggregate instance (per station, the cheapest link) at target m * rho.
    std::vector<double> a(prep.n);
    std::vector<double> d(prep.n);
    std::vector<double> f(prep.n);
    for (size_t i = 0; i < prep.n; ++i)
    {
        a[i] = *std::min_element(prep.c[i].begin(), prep.c[i].end());
        d[i] = *std::min_element(prep.d[i].begin(), prep.d[i].end());
        f[i] = *std::min_element(prep.f[i].begin(), prep.f[i].end());
    }
    auto densityAt = [&](double lambda) {
        double density = 0.0;
        for (size_t i = 0; i < prep.n; ++i)
        {
            density += d[i] / std::max(f[i], std::sqrt(lambda * d[i] / a[i]));
        }
        return density;
    };
    double aggregate = target * prep.m;
    double lambda = 0.0;
    if (densityAt(0.0) > aggregate)
    {
        double hi = 1.0;
        while (densityAt(hi) > aggregate)
        {
            hi *= 2.0;
            NS_ABORT_MSG_IF(hi > 1e18, "Density target unreachable");
        }
        double lo = 0.0;
        for (int iter = 0; iter < 100; ++iter)
        {
            double mid = (lo + hi) / 2.0;
            (densityAt(mid) > aggregate ? lo : hi) = mid;
        }
        lambda = hi;
    }
    double scale = lambda;
    for (size_t i = 0; i < prep.n; ++i)
    {
        scale = std::max(scale, a[i] * f[i] * f[i] / d[i]);
    }

    std::vector<double> mu(prep.m, lambda);
    std::vector<double> load;
    std::vector<double> bestMu = mu;
    value = Dual(prep, mu, target, load);
    for (uint32_t k = 1; k <= m_dualIterations; ++k)
    {
        double v = Dual(prep, mu, target, load);
        if (v > value)
        {
            value = v;
            bestMu = mu;
        }
        // dD/dmu_l = load_l - target (concave dual)
        double step = 0.5 * scale / std::sqrt(static_cast<double>(k));
        for (size_t l = 0; l < prep.m; ++l)
        {
            mu[l] = std::max(0.0, mu[l] + step * (load[l] - target) / target);
        }
    }
    return bestMu;
}

std::vector<uint8_t>
MultiLinkTwtScheduler::Assign(const Prepared& prep,
                              const std::vector<double>& mu,
                              AssignmentRule rule,
                              RoundingVariant variant,
                              double& gamma,
                              std::vector<double>& load) const
{
    const double target = m_densityTarget;
    std::vector<std::vector<double>> share(prep.n, std::vector<double>(prep.m));
    std::vector<std::vector<double>> g(prep.n, std::vector<double>(prep.m));
    for (size_t i = 0; i < prep.n; ++i)
    {
        for (size_t l = 0; l < prep.m; ++l)
        {
            double period;
            g[i][l] = ReducedCost(prep, i, l, mu[l], period);
            share[i][l] = prep.d[i][l] / period;
        }
    }
    std::vector<size_t> order(prep.n);
    std::iota(order.begin(), order.end(), 0);
    if (rule == REDUCED_COST && variant == FLOOR)
    {
        // longest SP first: a long SP decides which link it will burden with
        // its floor before the short-period stations are placed around it
        std::stable_sort(order.begin(), order.end(), [&](size_t x, size_t y) {
            return *std::max_element(prep.d[x].begin(), prep.d[x].end()) >
                   *std::max_element(prep.d[y].begin(), prep.d[y].end());
        });
    }
    else if (rule != ROUND_ROBIN)
    {
        // largest share first (list scheduling)
        std::stable_sort(order.begin(), order.end(), [&](size_t x, size_t y) {
            return *std::max_element(share[x].begin(), share[x].end()) >
                   *std::max_element(share[y].begin(), share[y].end());
        });
    }
    load.assign(prep.m, 0.0);
    std::vector<uint8_t> assign(prep.n, 0);
    for (size_t i : order)
    {
        size_t chosen = 0;
        switch (rule)
        {
        case ROUND_ROBIN:
            chosen = i % prep.m;
            break;
        case LEAST_LOADED:
            chosen = std::min_element(load.begin(), load.end()) - load.begin();
            break;
        case REDUCED_COST: {
            double gmin = *std::min_element(g[i].begin(), g[i].end());
            double bestKey = std::numeric_limits<double>::infinity();
            bool found = false;
            if (variant == FLOOR)
            {
                // Every station on a link must have a period of at least the
                // link's largest SP (the per-link relaxation floor). Charge
                // each link the cost increase that floor would cause if the
                // station joined it: its own period raised to the link's
                // largest SP, and the others' periods raised to its SP.
                std::vector<double> T(prep.n);
                std::vector<double> dmaxL(prep.m, 0.0);
                for (size_t j = 0; j < prep.n; ++j)
                {
                    ReducedCost(prep, j, assign[j], mu[assign[j]], T[j]);
                }
                // periods of placed stations at their assigned links
                std::vector<bool> placed(prep.n, false);
                for (size_t j : order)
                {
                    if (j == i)
                    {
                        break;
                    }
                    placed[j] = true;
                    dmaxL[assign[j]] = std::max(dmaxL[assign[j]], prep.d[j][assign[j]]);
                }
                for (size_t l = 0; l < prep.m; ++l)
                {
                    double period;
                    double cost = ReducedCost(prep, i, l, mu[l], period);
                    double dmaxNew = std::max(dmaxL[l], prep.d[i][l]);
                    // the joining station's floor
                    cost += prep.c[i][l] * std::max(0.0, dmaxNew - period);
                    // the floors the joining station imposes on the others
                    for (size_t j = 0; j < prep.n; ++j)
                    {
                        if (placed[j] && assign[j] == l)
                        {
                            cost += prep.c[j][l] * std::max(0.0, prep.d[i][l] - std::max(T[j], dmaxL[l]));
                        }
                    }
                    double key = cost * (1.0 + 1e-9 * load[l] / std::max(target, 1e-9));
                    if (key < bestKey)
                    {
                        bestKey = key;
                        chosen = l;
                    }
                }
            }
            else if (variant == CAPACITY)
            {
                // cheapest link among those with room (ties by load)
                for (size_t l = 0; l < prep.m; ++l)
                {
                    if (load[l] + share[i][l] <= target + 1e-12)
                    {
                        double key = g[i][l] * (1.0 + 1e-9 * load[l] / std::max(target, 1e-9));
                        if (key < bestKey)
                        {
                            bestKey = key;
                            chosen = l;
                            found = true;
                        }
                    }
                }
                if (!found)
                {
                    // fits nowhere: least resulting overload
                    for (size_t l = 0; l < prep.m; ++l)
                    {
                        double over = load[l] + share[i][l] - target;
                        if (over < bestKey)
                        {
                            bestKey = over;
                            chosen = l;
                        }
                    }
                }
            }
            else
            {
                // argmin reduced cost; ties (relative 1e-6) to the least-loaded link
                for (size_t l = 0; l < prep.m; ++l)
                {
                    if (g[i][l] <= gmin * (1.0 + 1e-6) && load[l] < bestKey)
                    {
                        bestKey = load[l];
                        chosen = l;
                    }
                }
            }
            break;
        }
        }
        assign[i] = static_cast<uint8_t>(chosen);
        load[chosen] += share[i][chosen];
    }
    if (rule == REDUCED_COST && variant == REPAIR)
    {
        // move stations off overloaded links to links with room, cheapest
        // reduced-cost increase first
        for (size_t iter = 0; iter < 4 * prep.n; ++iter)
        {
            bool overloaded = false;
            for (size_t l = 0; l < prep.m; ++l)
            {
                overloaded = overloaded || load[l] > target + 1e-12;
            }
            if (!overloaded)
            {
                break;
            }
            double bestDelta = std::numeric_limits<double>::infinity();
            size_t bestSta = 0;
            size_t bestLink = 0;
            for (size_t i = 0; i < prep.n; ++i)
            {
                size_t l = assign[i];
                if (load[l] <= target + 1e-12)
                {
                    continue;
                }
                for (size_t l2 = 0; l2 < prep.m; ++l2)
                {
                    if (l2 == l || load[l2] + share[i][l2] > target + 1e-12)
                    {
                        continue;
                    }
                    double delta = g[i][l2] - g[i][l];
                    if (delta < bestDelta)
                    {
                        bestDelta = delta;
                        bestSta = i;
                        bestLink = l2;
                    }
                }
            }
            if (bestDelta == std::numeric_limits<double>::infinity())
            {
                break;
            }
            load[assign[bestSta]] -= share[bestSta][assign[bestSta]];
            assign[bestSta] = static_cast<uint8_t>(bestLink);
            load[bestLink] += share[bestSta][bestLink];
        }
    }
    gamma = 0.0;
    for (size_t i = 0; i < prep.n; ++i)
    {
        gamma = std::max(gamma, share[i][assign[i]]);
    }
    return assign;
}

std::vector<TwtScheduleEntry>
MultiLinkTwtScheduler::SchedulePerLink(const std::vector<TwtMultiLinkStationInfo>& stations,
                                       const Prepared& prep,
                                       const std::vector<uint8_t>& assign,
                                       double& cost) const
{
    ObjectFactory factory;
    factory.SetTypeId(m_linkSchedulerType);
    TypeId::AttributeInformation info;
    if (m_linkSchedulerType.LookupAttributeByName("DensityTarget", &info))
    {
        factory.Set("DensityTarget", DoubleValue(m_densityTarget));
    }
    if (m_linkSchedulerType.LookupAttributeByName("MaxAttemptsPerSp", &info))
    {
        factory.Set("MaxAttemptsPerSp", UintegerValue(m_maxAttempts));
    }
    factory.Set("WakeDurationUnit", TimeValue(m_wakeDurationUnit));
    std::vector<TwtScheduleEntry> entries;
    cost = 0.0;
    for (size_t l = 0; l < prep.m; ++l)
    {
        std::vector<TwtStationInfo> linkStations;
        std::vector<size_t> index;
        for (size_t i = 0; i < prep.n; ++i)
        {
            if (assign[i] != l)
            {
                continue;
            }
            TwtStationInfo sta;
            sta.id = stations[i].id;
            sta.weight = stations[i].weight;
            sta.dutyCycleBudget = stations[i].dutyCycleBudget;
            sta.attemptSuccessProb = stations[i].links[l].attemptSuccessProb;
            sta.attemptAirtime = stations[i].links[l].attemptAirtime;
            sta.wakeOverhead = stations[i].wakeOverhead;
            linkStations.push_back(sta);
            index.push_back(i);
        }
        if (linkStations.empty())
        {
            continue;
        }
        Ptr<TwtScheduler> scheduler = factory.Create<TwtScheduler>();
        auto linkEntries = scheduler->Recompute(linkStations);
        for (auto& e : linkEntries)
        {
            e.linkId = static_cast<uint8_t>(l);
            entries.push_back(e);
            for (size_t i : index)
            {
                if (stations[i].id == e.stationId)
                {
                    cost += prep.c[i][l] * e.wakeInterval.GetSeconds();
                    break;
                }
            }
        }
    }
    return entries;
}

std::vector<TwtScheduleEntry>
MultiLinkTwtScheduler::Recompute(const std::vector<TwtMultiLinkStationInfo>& stations)
{
    NS_LOG_FUNCTION(this << stations.size());
    m_lastCertificate = TwtMultiLinkCertificate();
    m_lastAssignment.clear();
    if (stations.empty())
    {
        return {};
    }
    Prepared prep = Prepare(stations);
    m_lastCertificate.densityTarget = m_densityTarget;

    // Step 2: relaxation at the target.
    std::vector<double> mu(prep.m, 0.0);
    if (prep.m > 1)
    {
        double value;
        mu = DualAscent(prep, m_densityTarget, value);
    }

    // Steps 3-4: rounding candidates, each scheduled per link; keep the
    // cheapest complete one (a complete candidate beats an incomplete one).
    std::vector<RoundingVariant> variants = {PLAIN};
    if (m_assignment == REDUCED_COST && prep.m > 1)
    {
        variants = {PLAIN, CAPACITY, REPAIR, FLOOR};
    }
    std::vector<TwtScheduleEntry> best;
    double bestCost = std::numeric_limits<double>::infinity();
    bool bestComplete = false;
    for (auto variant : variants)
    {
        double gamma;
        std::vector<double> load;
        auto assign = Assign(prep, mu, m_assignment, variant, gamma, load);
        double cost;
        auto entries = SchedulePerLink(stations, prep, assign, cost);
        bool complete = entries.size() == prep.n;
        if ((complete && !bestComplete) || (complete == bestComplete && cost < bestCost))
        {
            best = entries;
            bestCost = cost;
            bestComplete = complete;
            m_lastAssignment = assign;
            m_lastCertificate.gamma = gamma;
            m_lastCertificate.loads = load;
            static const char* const kNames[] = {"PLAIN", "CAPACITY", "REPAIR", "FLOOR"};
            m_lastCertificate.variant = kNames[static_cast<int>(variant)];
            // floor inflation: how far the assigned links' largest SPs sit
            // above the relaxation periods of the stations placed with them
            // (1 when no largest-SP floor binds; the a priori bound of the
            // paper assumes that)
            std::vector<double> dmaxL(prep.m, 0.0);
            for (size_t i = 0; i < prep.n; ++i)
            {
                dmaxL[assign[i]] = std::max(dmaxL[assign[i]], prep.d[i][assign[i]]);
            }
            double phi = 1.0;
            for (size_t i = 0; i < prep.n; ++i)
            {
                double period;
                ReducedCost(prep, i, assign[i], mu[assign[i]], period);
                phi = std::max(phi, dmaxL[assign[i]] / period);
            }
            m_lastCertificate.floorInflation = phi;
        }
    }

    // Step 5: a posteriori certificate against D(mu; 1).
    m_lastCertificate.cost = bestCost;
    double bound;
    DualAscent(prep, 1.0, bound);
    m_lastCertificate.dualBound = bound;
    // the ratio certifies only a complete schedule
    m_lastCertificate.ratio = (bestComplete && bound > 0) ? bestCost / bound : 0.0;
    NS_LOG_DEBUG("Multi-link schedule: " << best.size() << "/" << prep.n << " placed, cost "
                                         << bestCost << ", dual bound " << bound << ", ratio "
                                         << m_lastCertificate.ratio);
    return best;
}

TwtMultiLinkCertificate
MultiLinkTwtScheduler::GetLastCertificate() const
{
    return m_lastCertificate;
}

std::vector<uint8_t>
MultiLinkTwtScheduler::GetLastAssignment() const
{
    return m_lastAssignment;
}

} // namespace ns3
