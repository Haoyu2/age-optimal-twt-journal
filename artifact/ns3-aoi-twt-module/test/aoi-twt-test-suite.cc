#include "ns3/boolean.h"
#include "ns3/double.h"
#include "ns3/enum.h"
#include "ns3/nstime.h"
#include "ns3/object-factory.h"
#include "ns3/test.h"
#include "ns3/twt-schedule.h"
#include "ns3/twt-local-search-scheduler.h"
#include "ns3/twt-multilink-scheduler.h"
#include "ns3/twt-scheduler.h"

#include <algorithm>
#include <cmath>
#include <limits>
#include <numeric>
#include <random>
#include <string>
#include <vector>

using namespace ns3;

/**
 * @defgroup aoi-twt-tests Tests for aoi-twt
 * @ingroup aoi-twt
 * @ingroup tests
 */

/**
 * Exact check that two schedule entries never overlap on the air over the
 * infinite horizon: the stored periods must be harmonic (the longer an
 * exact integer multiple of the shorter) and, reduced modulo the shorter
 * period, the SPs must be disjoint. No tolerance: the scheduler stores
 * exact integer nanoseconds.
 *
 * @param a First schedule entry.
 * @param b Second schedule entry.
 * @return true if no service periods of a and b overlap.
 */
static bool
EntriesDisjoint(const TwtScheduleEntry& a, const TwtScheduleEntry& b)
{
    const int64_t ta = a.wakeInterval.GetNanoSeconds();
    const int64_t tb = b.wakeInterval.GetNanoSeconds();
    const int64_t tmin = std::min(ta, tb);
    const int64_t tmax = std::max(ta, tb);
    if (tmax % tmin != 0)
    {
        // non-harmonic periods: with positive SPs the copies eventually overlap
        return false;
    }
    const int64_t da = a.wakeDuration.GetNanoSeconds();
    const int64_t db = b.wakeDuration.GetNanoSeconds();
    if (da > tmin || db > tmin)
    {
        return false;
    }
    // every copy of the longer-period station sits at the same phase modulo
    // the shorter period, so one circular window of length tmin decides
    const int64_t sa = ((a.offset.GetNanoSeconds() % tmin) + tmin) % tmin;
    const int64_t sb = ((b.offset.GetNanoSeconds() % tmin) + tmin) % tmin;
    for (int64_t shift : {-tmin, int64_t{0}, tmin})
    {
        if (sa + shift < sb + db && sb < sa + shift + da)
        {
            return false;
        }
    }
    return true;
}

/**
 * @ingroup aoi-twt-tests
 * Validate the closed-form AoI expressions of TwtAoiModel.
 */
class TwtAoiModelTestCase : public TestCase
{
  public:
    TwtAoiModelTestCase()
        : TestCase("TwtAoiModel closed-form expressions")
    {
    }

  private:
    void DoRun() override
    {
        // SP success probability: 1 - (1-p)^k
        NS_TEST_ASSERT_MSG_EQ_TOL(TwtAoiModel::SuccessProbPerSp(0.5, 2),
                                  0.75,
                                  1e-12,
                                  "Wrong SP success probability");
        NS_TEST_ASSERT_MSG_EQ_TOL(TwtAoiModel::SuccessProbPerSp(1.0, 1),
                                  1.0,
                                  1e-12,
                                  "Perfect channel must give pSucc = 1");

        // Reliable channel: classic periodic-sampling age delta + T/2.
        Time meanAoi = TwtAoiModel::MeanAoi(Seconds(1.0), 1.0, Seconds(0.0));
        NS_TEST_ASSERT_MSG_EQ_TOL(meanAoi.GetSeconds(),
                                  0.5,
                                  1e-9,
                                  "Mean AoI for reliable channel must be T/2");

        // Lossy channel: delta + T (1/pSucc - 1/2).
        meanAoi = TwtAoiModel::MeanAoi(Seconds(2.0), 0.5, Seconds(0.1));
        NS_TEST_ASSERT_MSG_EQ_TOL(meanAoi.GetSeconds(),
                                  0.1 + 2.0 * 1.5,
                                  1e-9,
                                  "Mean AoI for lossy channel is wrong");

        Time peakAoi = TwtAoiModel::PeakAoi(Seconds(2.0), 0.5, Seconds(0.1));
        NS_TEST_ASSERT_MSG_EQ_TOL(peakAoi.GetSeconds(),
                                  0.1 + 4.0,
                                  1e-9,
                                  "Peak AoI is wrong");

        // Zero per-wake overhead: k* = 1 for every p, since
        // f(2) - f(1) = p / (2 (2 - p)) > 0.
        NS_TEST_ASSERT_MSG_EQ(TwtAoiModel::OptimalAttemptsPerSp(1.0, 0.0, 8),
                              1,
                              "k* must be 1 without wake overhead (p = 1)");
        NS_TEST_ASSERT_MSG_EQ(TwtAoiModel::OptimalAttemptsPerSp(0.2, 0.0, 8),
                              1,
                              "k* must be 1 without wake overhead (p = 0.2)");
        // Substantial per-wake overhead amortizes across batched retries.
        NS_TEST_ASSERT_MSG_GT(TwtAoiModel::OptimalAttemptsPerSp(0.3, 5.0, 8),
                              1,
                              "k* must exceed 1 with large wake overhead");
    }
};

/**
 * @ingroup aoi-twt-tests
 * Validate that schedulers produce non-overlapping, energy-feasible
 * schedules for a heterogeneous station population.
 */
class TwtSchedulerFeasibilityTestCase : public TestCase
{
  public:
    /**
     * Constructor.
     * @param schedulerTypeId TypeId name of the scheduler under test.
     * @param name Test case name.
     * @param dyadic Configure dyadic reservations (analysis variant).
     */
    TwtSchedulerFeasibilityTestCase(std::string schedulerTypeId, std::string name, bool dyadic)
        : TestCase(name),
          m_schedulerTypeId(schedulerTypeId),
          m_dyadic(dyadic)
    {
    }

  private:
    void DoRun() override
    {
        ObjectFactory factory(m_schedulerTypeId);
        if (m_dyadic)
        {
            factory.Set("DyadicReservations", BooleanValue(true));
            factory.Set("DensityTarget", DoubleValue(0.25));
        }
        Ptr<TwtScheduler> scheduler = factory.Create<TwtScheduler>();

        std::vector<TwtStationInfo> stations;
        for (uint32_t i = 0; i < 12; ++i)
        {
            TwtStationInfo sta;
            sta.id = i;
            sta.weight = 1.0 + (i % 3);             // heterogeneous weights
            sta.dutyCycleBudget = 0.02 + 0.01 * (i % 4);
            sta.attemptSuccessProb = 0.4 + 0.15 * (i % 4);
            sta.attemptAirtime = MilliSeconds(1 + (i % 2));
            sta.wakeOverhead = MicroSeconds(500);
            stations.push_back(sta);
        }

        auto entries = scheduler->Recompute(stations);
        NS_TEST_ASSERT_MSG_EQ(entries.size(),
                              stations.size(),
                              "All stations must be scheduled");

        // Pairwise disjoint service periods.
        for (size_t i = 0; i < entries.size(); ++i)
        {
            for (size_t j = i + 1; j < entries.size(); ++j)
            {
                NS_TEST_ASSERT_MSG_EQ(EntriesDisjoint(entries[i], entries[j]),
                                      true,
                                      "Service periods of stations "
                                          << entries[i].stationId << " and "
                                          << entries[j].stationId << " overlap");
            }
        }

        // Per-station duty-cycle budget respected.
        for (const auto& entry : entries)
        {
            const auto& sta = stations[entry.stationId];
            double dutyCycle =
                entry.wakeDuration.GetSeconds() / entry.wakeInterval.GetSeconds();
            NS_TEST_ASSERT_MSG_LT_OR_EQ(dutyCycle,
                                        sta.dutyCycleBudget + 1e-9,
                                        "Duty cycle budget violated for station "
                                            << entry.stationId);
        }
    }

    std::string m_schedulerTypeId; ///< TypeId name of the scheduler under test
    bool m_dyadic;                 ///< configure the dyadic-reservation variant
};

/**
 * @ingroup aoi-twt-tests
 * The local-search comparator never returns a schedule with a higher model
 * cost than its Harmonic-Greedy start, and reports consistently.
 */
class TwtLocalSearchTestCase : public TestCase
{
  public:
    TwtLocalSearchTestCase()
        : TestCase("LocalSearchTwtScheduler improves on its starts")
    {
    }

  private:
    void DoRun() override
    {
        Ptr<LocalSearchTwtScheduler> ls = CreateObject<LocalSearchTwtScheduler>();
        std::vector<TwtStationInfo> stations;
        for (uint32_t i = 0; i < 10; ++i)
        {
            TwtStationInfo sta;
            sta.id = i;
            sta.weight = (i % 2) ? 8.0 : 1.0;
            sta.dutyCycleBudget = 0.12;
            sta.attemptSuccessProb = 0.85 - 0.15 * (i % 4);
            sta.attemptAirtime = MicroSeconds(900);
            sta.wakeOverhead = MicroSeconds(500);
            stations.push_back(sta);
        }
        auto entries = ls->Recompute(stations);
        NS_TEST_ASSERT_MSG_EQ(entries.size(), stations.size(), "All stations must be scheduled");
        auto report = ls->GetLastReport();
        NS_TEST_ASSERT_MSG_GT(report.harmonicCost, 0.0, "Harmonic start must be recorded");
        NS_TEST_ASSERT_MSG_LT_OR_EQ(report.finalCost,
                                    report.bestStartCost + 1e-12,
                                    "Local search must not worsen the best start");
        NS_TEST_ASSERT_MSG_LT_OR_EQ(report.finalCost,
                                    report.harmonicCost + 1e-12,
                                    "Local search must not worsen Harmonic-Greedy");
        for (size_t i = 0; i < entries.size(); ++i)
        {
            for (size_t j = i + 1; j < entries.size(); ++j)
            {
                NS_TEST_ASSERT_MSG_EQ(EntriesDisjoint(entries[i], entries[j]),
                                      true,
                                      "Service periods overlap");
            }
        }
    }
};

/**
 * @ingroup aoi-twt-tests
 * Validate the certified mode of HarmonicGreedyTwtScheduler: the returned
 * schedule always carries the earliest-fit packing certificate, all
 * stations are placed, and on the exact-fit lower-bound instance the
 * practical candidate is returned with lossless rounding.
 */
class TwtCertifiedPackingTestCase : public TestCase
{
  public:
    TwtCertifiedPackingTestCase()
        : TestCase("HarmonicGreedyTwtScheduler certified packing")
    {
    }

  private:
    /**
     * Run the certified scheduler on a population and check placement,
     * disjointness and the certificate.
     *
     * @param stations Station inputs.
     * @param name Label for assertion messages.
     * @param cert [out] The certificate of the returned schedule.
     */
    void Check(const std::vector<TwtStationInfo>& stations,
               const std::string& name,
               TwtPackingCertificate& cert)
    {
        ObjectFactory factory("ns3::HarmonicGreedyTwtScheduler");
        factory.Set("CertifyPacking", BooleanValue(true));
        Ptr<HarmonicGreedyTwtScheduler> scheduler =
            factory.Create<HarmonicGreedyTwtScheduler>();
        auto entries = scheduler->Recompute(stations);
        NS_TEST_ASSERT_MSG_EQ(entries.size(), stations.size(), name << ": all stations placed");
        for (size_t i = 0; i < entries.size(); ++i)
        {
            for (size_t j = i + 1; j < entries.size(); ++j)
            {
                NS_TEST_ASSERT_MSG_EQ(EntriesDisjoint(entries[i], entries[j]),
                                      true,
                                      name << ": SPs of " << entries[i].stationId << " and "
                                           << entries[j].stationId << " overlap");
            }
        }
        cert = scheduler->GetLastCertificate();
        // Re-derive gamma, U and the a-priori inequality from the emitted
        // schedule and check them against the reported certificate.
        double tmin = 1e9;
        double dmax = 0;
        double density = 0;
        for (const auto& e : entries)
        {
            tmin = std::min(tmin, e.wakeInterval.GetSeconds());
            dmax = std::max(dmax, e.wakeDuration.GetSeconds());
            density += e.wakeDuration.GetSeconds() / e.wakeInterval.GetSeconds();
        }
        NS_TEST_ASSERT_MSG_EQ_TOL(cert.gamma, dmax / tmin, 1e-4, name << ": gamma");
        NS_TEST_ASSERT_MSG_EQ_TOL(cert.density, density, 1e-4, name << ": density (Time-rounded)");
        if (cert.variant != "uniform")
        {
            NS_TEST_ASSERT_MSG_EQ(cert.certified,
                                  dmax <= tmin * (1.0 - density) + 1e-9,
                                  name << ": a-priori certificate flag must match the schedule");
        }
        NS_TEST_ASSERT_MSG_GT(cert.approxBound, 0.0, name << ": a bound must be certified");
        NS_TEST_ASSERT_MSG_LT_OR_EQ(cert.approxBound, 4.0 + 1e-9, name << ": bound <= 4");
    }

    void DoRun() override
    {
        // (1) Exact-fit lower-bound instance D1: four harmonic levels with
        // counts (8, 8, 8, 16), weights 4^-j, d = 1 ms. At target 0.9 the
        // practical candidate is certified (gamma = 0.9/16) and returns
        // periods 16 d 2^j / 0.9 exactly (lossless rounding).
        std::vector<TwtStationInfo> d1;
        const std::vector<uint32_t> counts{8, 8, 8, 16};
        uint32_t id = 0;
        for (uint32_t j = 0; j < counts.size(); ++j)
        {
            for (uint32_t c = 0; c < counts[j]; ++c)
            {
                TwtStationInfo s;
                s.id = id++;
                s.weight = std::pow(4.0, -static_cast<double>(j));
                s.dutyCycleBudget = 1.0;
                s.attemptSuccessProb = 1.0;
                s.attemptAirtime = MilliSeconds(1);
                s.wakeOverhead = Seconds(0);
                d1.push_back(s);
            }
        }
        TwtPackingCertificate cert;
        Check(d1, "D1", cert);
        NS_TEST_ASSERT_MSG_EQ(cert.variant, "practical", "D1: practical candidate expected");
        NS_TEST_ASSERT_MSG_EQ_TOL(cert.gamma, 0.9 / 16.0, 1e-9, "D1: gamma = rho*/16");
        NS_TEST_ASSERT_MSG_EQ(cert.certified, true, "D1: certified a priori (gamma <= 1 - U)");
        NS_TEST_ASSERT_MSG_EQ_TOL(cert.approxBound,
                                  1.0 / (0.9 * std::log(2.0)),
                                  1e-9,
                                  "D1: bound 1/(0.9 ln 2)");
        {
            ObjectFactory factory("ns3::HarmonicGreedyTwtScheduler");
            factory.Set("CertifyPacking", BooleanValue(true));
            auto sched = factory.Create<HarmonicGreedyTwtScheduler>();
            auto entries = sched->Recompute(d1);
            for (const auto& e : entries)
            {
                uint32_t level = e.stationId < 8 ? 0 : (e.stationId < 16 ? 1 : (e.stationId < 24 ? 2 : 3));
                double expected = 16e-3 * std::pow(2.0, level) / 0.9;
                // the stored grid is whole microseconds (TWT element), so the
                // period may exceed the real-arithmetic value by up to 1 us
                const double us = 1e-6 * std::pow(2.0, level); // base rounding scaled by 2^level
                NS_TEST_ASSERT_MSG_EQ_TOL(e.wakeInterval.GetSeconds(), expected + us / 2, us / 2 + 1e-9,
                                          "D1: lossless rounding at density 0.9 (microsecond grid)");
            }
        }

        // (2) Coarse population: large duty budgets make SPs a sizeable
        // fraction of the smallest period, so Theorem A's a-priori
        // inequality fails; the schedule still packs and therefore still
        // carries its candidate's bound.
        std::vector<TwtStationInfo> coarse;
        for (uint32_t i = 0; i < 6; ++i)
        {
            TwtStationInfo s;
            s.id = i;
            s.weight = (i % 2) ? 8.0 : 1.0;
            s.dutyCycleBudget = 0.3;
            s.attemptSuccessProb = 1.0;
            s.attemptAirtime = MilliSeconds(3);
            s.wakeOverhead = MicroSeconds(500);
            coarse.push_back(s);
        }
        Check(coarse, "coarse", cert);
        NS_TEST_ASSERT_MSG_EQ(cert.certified,
                              false,
                              "coarse: the a-priori inequality fails (gamma > 1 - U) although "
                              "the practical candidate packed, which is what the bound needs");

        // (3) Heterogeneous lossy population (the feasibility test's
        // population): certified mode must place everything, with
        // re-expansion capped so the certificate survives.
        std::vector<TwtStationInfo> het;
        for (uint32_t i = 0; i < 12; ++i)
        {
            TwtStationInfo s;
            s.id = i;
            s.weight = 1.0 + (i % 3);
            s.dutyCycleBudget = 0.02 + 0.01 * (i % 4);
            s.attemptSuccessProb = 0.4 + 0.15 * (i % 4);
            s.attemptAirtime = MilliSeconds(1 + (i % 2));
            s.wakeOverhead = MicroSeconds(500);
            het.push_back(s);
        }
        Check(het, "heterogeneous", cert);

        // (4) Default mode leaves the certificate unset when its own packing
        // completes.
        ObjectFactory plain("ns3::HarmonicGreedyTwtScheduler");
        auto sched = plain.Create<HarmonicGreedyTwtScheduler>();
        sched->Recompute(het);
        NS_TEST_ASSERT_MSG_EQ(sched->GetLastCertificate().certified,
                              false,
                              "default mode carries no certificate");
        NS_TEST_ASSERT_MSG_EQ(sched->GetLastCertificate().fallback,
                              false,
                              "default mode did not fall back on this population");

        // (5) Algorithm 1, line 6: when earliest-fit leaves a station out,
        // the default mode falls back to the certified chain and still
        // returns a complete, budget-feasible schedule with a certificate.
        // The populations are those of scratch/twt-pack-probe.cc (lossy
        // stations with re-expanded SPs, heterogeneous or one binding
        // uniform budget), among which the probe found the packing
        // failures reported in the article.
        {
            uint32_t fallbacks = 0;
            for (uint32_t seed = 1; seed <= 400 && fallbacks < 3; ++seed)
            {
                std::mt19937 gen(seed);
                std::uniform_real_distribution<double> budget(0.05, 0.30);
                std::uniform_real_distribution<double> psucc(0.4, 1.0);
                const bool uniform = (seed % 2) == 0;
                std::vector<TwtStationInfo> pop;
                for (uint32_t i = 0; i < 8; ++i)
                {
                    TwtStationInfo st;
                    st.id = i;
                    st.weight = (i % 5 == 0) ? 8.0 : 1.0;
                    st.attemptSuccessProb = psucc(gen);
                    st.attemptAirtime = MilliSeconds(i % 2 ? 1 : 3);
                    st.wakeOverhead = MicroSeconds(500);
                    st.dutyCycleBudget = uniform ? 1.2 / 8 : budget(gen);
                    pop.push_back(st);
                }
                auto entries = sched->Recompute(pop);
                NS_TEST_ASSERT_MSG_EQ(entries.size(), pop.size(), "default mode must place every station");
                for (const auto& e : entries)
                {
                    double duty = e.wakeDuration.GetSeconds() / e.wakeInterval.GetSeconds();
                    NS_TEST_ASSERT_MSG_LT_OR_EQ(duty,
                                                pop[e.stationId].dutyCycleBudget + 1e-12,
                                                "duty budget on the stored (microsecond) grid");
                    NS_TEST_ASSERT_MSG_EQ(e.wakeInterval.GetNanoSeconds() % 1000,
                                          0,
                                          "stored periods are whole microseconds");
                    NS_TEST_ASSERT_MSG_EQ(e.offset.GetNanoSeconds() % 1000,
                                          0,
                                          "stored offsets are whole microseconds");
                }
                auto cert = sched->GetLastCertificate();
                if (cert.fallback)
                {
                    ++fallbacks;
                    NS_TEST_ASSERT_MSG_GT(cert.approxBound, 0.0, "fallback carries a bound");
                    NS_TEST_ASSERT_MSG_LT_OR_EQ(cert.approxBound,
                                                4.0 + 1e-9,
                                                "fallback bound is at most the unconditional 4");
                }
            }
            NS_TEST_ASSERT_MSG_GT(fallbacks, 0, "no population triggered the default-mode fallback");
        }
    }
};

/**
 * @ingroup aoi-twt-tests
 *
 * MultiLinkTwtScheduler: one link reproduces HarmonicGreedy exactly; on
 * identical links the assign-then-pack guarantee of Theorem M holds against
 * the aggregate relaxation; on heterogeneous links every station is placed
 * on one link, per-link SPs are disjoint and the certificate is consistent.
 */
class TwtMultiLinkTestCase : public TestCase
{
  public:
    TwtMultiLinkTestCase()
        : TwtMultiLinkTestCase("MultiLinkTwtScheduler assign-then-pack")
    {
    }

  private:
    /**
     * Constructor.
     * @param name Test case name.
     */
    explicit TwtMultiLinkTestCase(const std::string& name)
        : TestCase(name)
    {
    }

    /**
     * Build a deterministic multi-link population.
     *
     * @param n Number of stations.
     * @param m Number of links.
     * @param identical If true, all links have the same airtime and success
     *                  probability.
     * @return The stations.
     */
    static std::vector<TwtMultiLinkStationInfo> Population(size_t n, size_t m, bool identical)
    {
        std::vector<TwtMultiLinkStationInfo> stations(n);
        const double rate[3] = {1.0, 2.5, 4.0};
        for (size_t i = 0; i < n; ++i)
        {
            auto& sta = stations[i];
            sta.id = static_cast<uint32_t>(i);
            sta.weight = (i % 4 == 0) ? 8.0 : (i % 3 == 0) ? 2.0 : 1.0;
            sta.dutyCycleBudget = 0.3 + 0.6 * ((i * 7) % 10) / 10.0;
            sta.wakeOverhead = MicroSeconds(500);
            double airtime = 0.5e-3 + 1.5e-3 * ((i * 3) % 7) / 7.0;
            for (size_t l = 0; l < m; ++l)
            {
                TwtLinkParams link;
                link.attemptAirtime = Seconds(airtime / (identical ? 1.0 : rate[l % 3]));
                link.attemptSuccessProb =
                    identical ? 0.6 + 0.4 * ((i * 5) % 9) / 9.0
                              : 0.5 + 0.5 * (((i + 2 * l) * 5) % 9) / 9.0;
                sta.links.push_back(link);
            }
        }
        return stations;
    }

    /**
     * Single-link water-filling (relaxation optimum) of an identical-link
     * population at an aggregate density target.
     *
     * @param stations The population (identical links).
     * @param target Aggregate density target.
     * @return The relaxation cost sum_i c_i T_i.
     */
    static double AggregateRelaxation(const std::vector<TwtMultiLinkStationInfo>& stations,
                                      double target)
    {
        size_t n = stations.size();
        std::vector<double> a(n);
        std::vector<double> d(n);
        std::vector<double> f(n);
        for (size_t i = 0; i < n; ++i)
        {
            double airtime = stations[i].links[0].attemptAirtime.GetSeconds();
            double overhead = stations[i].wakeOverhead.GetSeconds();
            double p = stations[i].links[0].attemptSuccessProb;
            uint32_t k = TwtAoiModel::OptimalAttemptsPerSp(p, overhead / airtime, 8);
            d[i] = k * airtime + overhead;
            a[i] = stations[i].weight * (1.0 / TwtAoiModel::SuccessProbPerSp(p, k) - 0.5);
            f[i] = d[i] / stations[i].dutyCycleBudget;
        }
        auto periods = [&](double lambda) {
            std::vector<double> T(n);
            for (size_t i = 0; i < n; ++i)
            {
                T[i] = std::max(f[i], std::sqrt(lambda * d[i] / a[i]));
            }
            return T;
        };
        auto density = [&](const std::vector<double>& T) {
            double u = 0.0;
            for (size_t i = 0; i < n; ++i)
            {
                u += d[i] / T[i];
            }
            return u;
        };
        double hi = 1.0;
        while (density(periods(hi)) > target)
        {
            hi *= 2.0;
        }
        double lo = 0.0;
        for (int iter = 0; iter < 200; ++iter)
        {
            double mid = (lo + hi) / 2.0;
            (density(periods(mid)) > target ? lo : hi) = mid;
        }
        auto T = periods(hi);
        double cost = 0.0;
        for (size_t i = 0; i < n; ++i)
        {
            cost += a[i] * T[i];
        }
        return cost;
    }

    void DoRun() override
    {
        // (1) One link: identical to HarmonicGreedy on the same inputs.
        {
            auto stations = Population(12, 1, true);
            std::vector<TwtStationInfo> single;
            for (const auto& s : stations)
            {
                TwtStationInfo sta;
                sta.id = s.id;
                sta.weight = s.weight;
                sta.dutyCycleBudget = s.dutyCycleBudget;
                sta.attemptSuccessProb = s.links[0].attemptSuccessProb;
                sta.attemptAirtime = s.links[0].attemptAirtime;
                sta.wakeOverhead = s.wakeOverhead;
                single.push_back(sta);
            }
            Ptr<HarmonicGreedyTwtScheduler> hg = CreateObject<HarmonicGreedyTwtScheduler>();
            auto ref = hg->Recompute(single);
            Ptr<MultiLinkTwtScheduler> ml = CreateObject<MultiLinkTwtScheduler>();
            auto got = ml->Recompute(stations);
            NS_TEST_ASSERT_MSG_EQ(got.size(), ref.size(), "one link: same number of entries");
            for (size_t i = 0; i < std::min(got.size(), ref.size()); ++i)
            {
                NS_TEST_ASSERT_MSG_EQ(got[i].stationId, ref[i].stationId, "one link: station order");
                NS_TEST_ASSERT_MSG_EQ(got[i].wakeInterval, ref[i].wakeInterval, "one link: period");
                NS_TEST_ASSERT_MSG_EQ(got[i].offset, ref[i].offset, "one link: offset");
                NS_TEST_ASSERT_MSG_EQ(got[i].wakeDuration, ref[i].wakeDuration, "one link: SP");
                NS_TEST_ASSERT_MSG_EQ(+got[i].linkId, 0, "one link: link id");
            }
            auto cert = ml->GetLastCertificate();
            NS_TEST_ASSERT_MSG_GT_OR_EQ(cert.ratio, 1.0 - 1e-9, "one link: ratio >= 1");
        }

        // (2) Identical links: Theorem M against the aggregate relaxation.
        for (size_t m : {2, 3})
        {
            auto stations = Population(18, m, true);
            Ptr<MultiLinkTwtScheduler> ml = CreateObject<MultiLinkTwtScheduler>();
            ml->SetAttribute("Assignment", EnumValue(MultiLinkTwtScheduler::LEAST_LOADED));
            auto entries = ml->Recompute(stations);
            NS_TEST_ASSERT_MSG_EQ(entries.size(), stations.size(), m << " links: all placed");
            auto cert = ml->GetLastCertificate();
            double target = 0.9;
            double lb = AggregateRelaxation(stations, static_cast<double>(m));
            double bound = (1.0 + cert.gamma / target) / (target * std::log(2.0));
            NS_TEST_ASSERT_MSG_LT_OR_EQ(cert.cost, bound * lb * (1 + 1e-9),
                                        m << " links: Theorem M bound");
            NS_TEST_ASSERT_MSG_LT_OR_EQ(cert.dualBound, lb * (1 + 1e-6),
                                        m << " links: weak duality");
            NS_TEST_ASSERT_MSG_GT_OR_EQ(cert.dualBound, 0.9 * lb,
                                        m << " links: dual ascent quality");
            for (size_t l = 0; l < m; ++l)
            {
                NS_TEST_ASSERT_MSG_LT_OR_EQ(cert.loads[l], target + cert.gamma + 1e-9,
                                            m << " links: Graham load bound on link " << l);
            }
        }

        // (2b) Largest-SP floor: three stations, two identical links. Two
        // short stations (1 ms SPs, floor 10 ms) and one long station (1 s SP,
        // floor 10 s). Any assignment that pairs a short station with the long
        // one forces the short one's period up to 1 s (the link's largest SP);
        // the optimum isolates the long station and costs 1.02 (the floors
        // bind). The scheduler must find it: certified ratio ~ 1 and no floor
        // inflation.
        {
            std::vector<TwtMultiLinkStationInfo> stations(3);
            for (size_t i = 0; i < 3; ++i)
            {
                stations[i].id = static_cast<uint32_t>(i);
                stations[i].weight = (i < 2) ? 2.0 : 0.2;
                stations[i].dutyCycleBudget = 0.1;
                stations[i].wakeOverhead = Time(0);
                for (size_t l = 0; l < 2; ++l)
                {
                    TwtLinkParams link;
                    link.attemptAirtime = (i < 2) ? MilliSeconds(1) : Seconds(1);
                    link.attemptSuccessProb = 1.0;
                    stations[i].links.push_back(link);
                }
            }
            Ptr<MultiLinkTwtScheduler> ml = CreateObject<MultiLinkTwtScheduler>();
            auto entries = ml->Recompute(stations);
            NS_TEST_ASSERT_MSG_EQ(entries.size(), 3, "floor example: all placed");
            auto cert = ml->GetLastCertificate();
            NS_TEST_ASSERT_MSG_LT(cert.ratio, 1.05, "floor example: optimum found (cost 1.02)");
            NS_TEST_ASSERT_MSG_LT(cert.floorInflation, 1.0 + 1e-9, "floor example: no floor binds");
            auto assign = ml->GetLastAssignment();
            NS_TEST_ASSERT_MSG_EQ(assign[0], assign[1], "floor example: short stations together");
            NS_TEST_ASSERT_MSG_NE(assign[0], assign[2], "floor example: long station isolated");
        }

        // (3) Heterogeneous links: placement, disjointness per link, certificate.
        for (auto rule : {MultiLinkTwtScheduler::REDUCED_COST,
                          MultiLinkTwtScheduler::LEAST_LOADED,
                          MultiLinkTwtScheduler::ROUND_ROBIN})
        {
            auto stations = Population(20, 3, false);
            Ptr<MultiLinkTwtScheduler> ml = CreateObject<MultiLinkTwtScheduler>();
            ml->SetAttribute("Assignment", EnumValue(rule));
            auto entries = ml->Recompute(stations);
            // the load-aware rules must place everyone; round-robin may
            // overload a link and lose a station to the packer
            if (rule != MultiLinkTwtScheduler::ROUND_ROBIN)
            {
                NS_TEST_ASSERT_MSG_EQ(entries.size(),
                                      stations.size(),
                                      "hetero: all placed (rule " << rule << ")");
            }
            NS_TEST_ASSERT_MSG_LT_OR_EQ(entries.size(), stations.size(), "hetero: no extra entries");
            for (size_t i = 0; i < entries.size(); ++i)
            {
                NS_TEST_ASSERT_MSG_LT(+entries[i].linkId, 3, "hetero: link id in range");
                for (size_t j = i + 1; j < entries.size(); ++j)
                {
                    if (entries[i].linkId == entries[j].linkId)
                    {
                        NS_TEST_ASSERT_MSG_EQ(EntriesDisjoint(entries[i], entries[j]),
                                              true,
                                              "hetero: SPs disjoint on link "
                                                  << +entries[i].linkId);
                    }
                }
            }
            auto cert = ml->GetLastCertificate();
            NS_TEST_ASSERT_MSG_GT(cert.dualBound, 0.0, "hetero: dual bound positive");
            if (entries.size() == stations.size())
            {
                NS_TEST_ASSERT_MSG_GT_OR_EQ(cert.ratio, 1.0 - 1e-9, "hetero: ratio >= 1");
                NS_TEST_ASSERT_MSG_LT(cert.ratio, 4.0, "hetero: ratio sane");
            }
            else
            {
                NS_TEST_ASSERT_MSG_EQ(cert.ratio, 0.0, "hetero: no ratio for a partial schedule");
            }
            auto assign = ml->GetLastAssignment();
            NS_TEST_ASSERT_MSG_EQ(assign.size(), stations.size(), "hetero: assignment size");
        }
    }
};

/**
 * @ingroup aoi-twt-tests
 * The schedule Harmonic-Greedy returns never exceeds its density target,
 * also when step 3c halves periods and step 3b re-expands the SPs of
 * lossy stations (Algorithm 1, line 4: re-expansion spends only the
 * remaining slack). The uniform safeguard schedule is exempt: its density
 * is set by the SPs, not by the target.
 */
class TwtReexpandDensityTestCase : public TestCase
{
  public:
    TwtReexpandDensityTestCase()
        : TestCase("HarmonicGreedyTwtScheduler density after halving and re-expansion")
    {
    }

  private:
    void DoRun() override
    {
        const double target = 0.9;
        ObjectFactory factory("ns3::HarmonicGreedyTwtScheduler");
        factory.Set("DensityTarget", DoubleValue(target));
        Ptr<TwtScheduler> scheduler = factory.Create<TwtScheduler>();

        std::mt19937 gen(20261124);
        std::uniform_int_distribution<uint32_t> count(4, 16);
        std::uniform_real_distribution<double> unit(0.0, 1.0);
        const double weights[] = {1.0, 2.0, 4.0, 8.0};
        uint32_t harmonic = 0;
        for (uint32_t trial = 0; trial < 400; ++trial)
        {
            std::vector<TwtStationInfo> stations;
            const uint32_t n = count(gen);
            for (uint32_t i = 0; i < n; ++i)
            {
                TwtStationInfo sta;
                sta.id = i;
                sta.weight = weights[static_cast<size_t>(unit(gen) * 4) % 4];
                sta.dutyCycleBudget = 0.03 + 0.3 * unit(gen);
                sta.attemptSuccessProb = 0.3 + 0.65 * unit(gen);
                sta.attemptAirtime = MicroSeconds(200 + static_cast<int64_t>(1800 * unit(gen)));
                sta.wakeOverhead = MicroSeconds(100 + static_cast<int64_t>(400 * unit(gen)));
                stations.push_back(sta);
            }
            auto entries = scheduler->Recompute(stations);
            if (entries.size() != n)
            {
                continue; // feasibility is checked elsewhere
            }
            bool uniform = true;
            double density = 0.0;
            for (const auto& e : entries)
            {
                uniform = uniform && e.wakeInterval == entries.front().wakeInterval;
                density += e.wakeDuration.GetSeconds() / e.wakeInterval.GetSeconds();
            }
            if (uniform)
            {
                continue;
            }
            ++harmonic;
            NS_TEST_ASSERT_MSG_LT_OR_EQ(density,
                                        target + 1e-9,
                                        "trial " << trial << ": density " << density
                                                 << " exceeds the target " << target);
        }
        NS_TEST_ASSERT_MSG_GT(harmonic, 100u, "too few harmonic schedules to test the bound");
    }
};

/**
 * @ingroup aoi-twt-tests
 * Exposes the protected pipeline steps of HarmonicGreedyTwtScheduler.
 */
class TwtPipelineProbe : public HarmonicGreedyTwtScheduler
{
  public:
    using HarmonicGreedyTwtScheduler::AssignPeriods;
    using HarmonicGreedyTwtScheduler::PackWithRetry;
    using HarmonicGreedyTwtScheduler::Prepare;
    using HarmonicGreedyTwtScheduler::Prepared;
    using HarmonicGreedyTwtScheduler::Reexpand;
    using HarmonicGreedyTwtScheduler::ReinvestSlack;
};

/// Random lossy population of the re-expansion tests.
static std::vector<TwtStationInfo>
RandomLossyStations(std::mt19937& gen)
{
    std::uniform_int_distribution<uint32_t> count(4, 16);
    std::uniform_real_distribution<double> unit(0.0, 1.0);
    const double weights[] = {1.0, 2.0, 4.0, 8.0};
    std::vector<TwtStationInfo> stations;
    const uint32_t n = count(gen);
    for (uint32_t i = 0; i < n; ++i)
    {
        TwtStationInfo sta;
        sta.id = i;
        sta.weight = weights[static_cast<size_t>(unit(gen) * 4) % 4];
        sta.dutyCycleBudget = 0.03 + 0.3 * unit(gen);
        sta.attemptSuccessProb = 0.3 + 0.65 * unit(gen);
        sta.attemptAirtime = MicroSeconds(200 + static_cast<int64_t>(1800 * unit(gen)));
        sta.wakeOverhead = MicroSeconds(100 + static_cast<int64_t>(400 * unit(gen)));
        stations.push_back(sta);
    }
    return stations;
}

/**
 * @ingroup aoi-twt-tests
 * Re-expansion never breaks the pairwise condition d_i + d_j <= min(T_i,
 * T_j), without which no packer can place two SPs on the harmonic grid.
 */
class TwtReexpandPairTestCase : public TestCase
{
  public:
    TwtReexpandPairTestCase()
        : TestCase("HarmonicGreedyTwtScheduler re-expansion keeps SP pairs packable")
    {
    }

  private:
    void DoRun() override
    {
        auto probe = CreateObject<TwtPipelineProbe>();
        std::mt19937 gen(20261203);
        uint32_t expanded = 0;
        for (uint32_t trial = 0; trial < 400; ++trial)
        {
            auto stations = RandomLossyStations(gen);
            auto prep = probe->Prepare(stations);
            std::vector<double> ideal;
            std::vector<double> periods;
            probe->AssignPeriods(prep, 0.9, 1.0, true, ideal, periods);
            probe->ReinvestSlack(prep, 0.9, periods);
            std::vector<double> durations = prep.durations;
            probe->Reexpand(stations, ideal, periods, durations, 0.9);
            for (size_t i = 0; i < durations.size(); ++i)
            {
                expanded += durations[i] > prep.durations[i] ? 1 : 0;
                for (size_t j = i + 1; j < durations.size(); ++j)
                {
                    const double limit = std::min(periods[i], periods[j]);
                    if (prep.durations[i] + prep.durations[j] > limit)
                    {
                        continue; // violated before re-expansion: not its doing
                    }
                    NS_TEST_ASSERT_MSG_LT_OR_EQ(durations[i] + durations[j],
                                                limit * (1 + 1e-12),
                                                "trial " << trial << ": pair (" << i << ", "
                                                         << j << ") exceeds min(T_i, T_j)");
                }
            }
        }
        NS_TEST_ASSERT_MSG_GT(expanded, 100u, "too few re-expanded SPs to test the cap");
    }
};

/**
 * @ingroup aoi-twt-tests
 * Repair of a schedule that earliest-fit cannot place (Algorithm 1, line
 * 6). With C the cost sum_i a_i T_i in the scheduler's own estimate:
 * the returned schedule never costs more than the default mode's; when the
 * schedule of lines 2-4 packs it is returned (or a cheaper one); when it
 * does not, the repair costs at most (U + gamma) times it (the stretch
 * guaranteed by the packing theorem) and at most the rounded schedule of
 * line 3 whenever that one packs (pack-aware reinvestment).
 */
class TwtRepairTestCase : public TestCase
{
  public:
    TwtRepairTestCase()
        : TestCase("HarmonicGreedyTwtScheduler repair of unpackable schedules is bounded")
    {
    }

  private:
    void DoRun() override
    {
        auto probe = CreateObject<TwtPipelineProbe>();
        ObjectFactory plainF("ns3::HarmonicGreedyTwtScheduler");
        ObjectFactory certF("ns3::HarmonicGreedyTwtScheduler");
        certF.Set("CertifyPacking", BooleanValue(true));
        Ptr<TwtScheduler> plain = plainF.Create<TwtScheduler>();
        Ptr<TwtScheduler> cert = certF.Create<TwtScheduler>();
        // the populations of the certified-mode study (scratch/twt-pack-probe.cc,
        // regime "het", N = 8), where the first packing fails most often
        std::mt19937 gen(20261204);
        std::uniform_real_distribution<double> budget(0.05, 0.30);
        std::uniform_real_distribution<double> psucc(0.4, 1.0);
        // returned periods sit on the microsecond grid (rounded up), so they
        // exceed the real-valued periods by up to 1 us in about 8 ms
        const double kGrid = 1e-3;
        uint32_t repairs = 0;
        uint32_t keptHalvings = 0;
        for (uint32_t trial = 0; trial < 300; ++trial)
        {
            std::vector<TwtStationInfo> stations(8);
            for (uint32_t i = 0; i < 8; ++i)
            {
                auto& sta = stations[i];
                sta.id = i;
                sta.weight = (i % 5 == 0) ? 8.0 : 1.0;
                sta.attemptSuccessProb = psucc(gen);
                sta.attemptAirtime = MilliSeconds(i % 2 ? 1 : 3);
                sta.wakeOverhead = MicroSeconds(500);
                sta.dutyCycleBudget = budget(gen);
            }
            const size_t n = stations.size();
            auto prep = probe->Prepare(stations);
            auto costOfPeriods = [&](const std::vector<double>& periods) {
                double c = 0.0;
                for (size_t i = 0; i < n; ++i)
                {
                    c += prep.ageCoeffs[i] * periods[i];
                }
                return c;
            };
            auto cost = [&](const std::vector<TwtScheduleEntry>& entries) {
                double c = 0.0;
                for (const auto& e : entries)
                {
                    c += prep.ageCoeffs[e.stationId] * e.wakeInterval.GetSeconds();
                }
                return c;
            };
            auto ep = plain->Recompute(stations);
            auto ec = cert->Recompute(stations);
            NS_TEST_ASSERT_MSG_EQ(ec.size(), n, "certified mode left a station out");
            NS_TEST_ASSERT_MSG_EQ(ep.size(), n, "default mode left a station out");
            NS_TEST_ASSERT_MSG_LT_OR_EQ(cost(ec),
                                        cost(ep) * (1 + 1e-6),
                                        "trial " << trial << ": certified mode costlier");

            // lines 2-4 by hand
            std::vector<double> ideal;
            std::vector<double> rounded;
            probe->AssignPeriods(prep, 0.9, 1.0, true, ideal, rounded);
            std::vector<double> periods = rounded;
            probe->ReinvestSlack(prep, 0.9, periods);
            std::vector<double> durations = prep.durations;
            probe->Reexpand(stations, ideal, periods, durations, 0.9);
            const bool packs = probe->PackWithRetry(stations, periods, durations).size() == n;
            if (packs)
            {
                NS_TEST_ASSERT_MSG_LT_OR_EQ(cost(ec),
                                            costOfPeriods(periods) * (1 + kGrid),
                                            "trial " << trial << ": packable schedule not used");
                continue;
            }
            ++repairs;
            double density = 0.0;
            for (size_t i = 0; i < n; ++i)
            {
                density += durations[i] / periods[i];
            }
            const double gamma = *std::max_element(durations.begin(), durations.end()) /
                                 *std::min_element(periods.begin(), periods.end());
            // 3%: the microsecond grid margin of the stretch search
            NS_TEST_ASSERT_MSG_LT_OR_EQ(cost(ec),
                                        std::max(1.0, density + gamma) * 1.03 *
                                            costOfPeriods(periods),
                                        "trial " << trial << ": repair beyond the stretch bound");
            std::vector<double> roundedDurations = prep.durations;
            probe->Reexpand(stations, ideal, rounded, roundedDurations, 0.9);
            if (probe->PackWithRetry(stations, rounded, roundedDurations).size() == n)
            {
                NS_TEST_ASSERT_MSG_LT_OR_EQ(cost(ec),
                                            costOfPeriods(rounded) * (1 + kGrid),
                                            "trial " << trial << ": repair costlier than line 3");
                keptHalvings += cost(ec) < costOfPeriods(rounded) * (1 - kGrid) ? 1 : 0;
            }
        }
        NS_TEST_ASSERT_MSG_GT(repairs, 5u, "too few unpackable schedules to test the repair");
        NS_TEST_ASSERT_MSG_GT(keptHalvings, 2u, "the repair never improved on line 3");
    }
};

/**
 * @ingroup aoi-twt-tests
 * The lowered-target candidate of line 6. When the schedule of lines 2-4
 * does not pack, the pipeline re-run at the density target 1 - gamma (the
 * largest target for which the packing theorem certifies earliest-fit) is
 * one of the candidates, so the returned schedule never costs more than
 * it. Populations as in scratch/twt-diversity-probe.cc (one attempt per
 * SP, p = 1, two weight levels, energy floors spread geometrically), where
 * this candidate is sometimes the cheapest repair.
 */
class TwtLoweredTargetTestCase : public TestCase
{
  public:
    TwtLoweredTargetTestCase()
        : TestCase("HarmonicGreedyTwtScheduler repair is never costlier than a lowered target")
    {
    }

  private:
    void DoRun() override
    {
        auto probe = CreateObject<TwtPipelineProbe>();
        const uint32_t n = 10;
        const double d = 3e-3;
        const double kGrid = 1e-3; // microsecond grid of the returned periods
        std::mt19937 gen(20261206);
        // Fisher-Yates on the raw generator output: std::shuffle is not the
        // same permutation on every standard library
        auto permutation = [&]() {
            std::vector<uint32_t> perm(n);
            std::iota(perm.begin(), perm.end(), 0);
            for (uint32_t i = n - 1; i > 0; --i)
            {
                std::swap(perm[i], perm[gen() % (i + 1)]);
            }
            return perm;
        };
        uint32_t repairs = 0;
        uint32_t loweredPacks = 0;
        uint32_t loweredReturned = 0;
        for (double spread : {8.0, 32.0})
        {
            for (double heavy : {16.0, 64.0})
            {
                for (double load : {1.2, 1.8, 2.5})
                {
                    for (uint32_t trial = 0; trial < 20; ++trial)
                    {
                        auto pu = permutation();
                        auto pv = permutation();
                        double s = 0.0;
                        for (uint32_t i = 0; i < n; ++i)
                        {
                            s += std::pow(spread, -static_cast<double>(pu[i]) / (n - 1));
                        }
                        const double tBase = d * s / load;
                        std::vector<TwtStationInfo> stations(n);
                        for (uint32_t i = 0; i < n; ++i)
                        {
                            auto& sta = stations[i];
                            sta.id = i;
                            const double u = static_cast<double>(pu[i]) / (n - 1);
                            sta.weight = pv[i] % 2 ? heavy : 1.0;
                            sta.dutyCycleBudget =
                                std::min(1.0, d / std::max(d, tBase * std::pow(spread, u)));
                            sta.attemptSuccessProb = 1.0;
                            sta.attemptAirtime = MilliSeconds(1);
                            sta.wakeOverhead = MilliSeconds(2);
                        }
                        auto prep = probe->Prepare(stations);
                        auto costOfPeriods = [&](const std::vector<double>& periods) {
                            double c = 0.0;
                            for (size_t i = 0; i < n; ++i)
                            {
                                c += prep.ageCoeffs[i] * periods[i];
                            }
                            return c;
                        };
                        auto entries = probe->Recompute(stations);
                        NS_TEST_ASSERT_MSG_EQ(entries.size(), n, "a station was left out");
                        double returned = 0.0;
                        for (const auto& e : entries)
                        {
                            returned += prep.ageCoeffs[e.stationId] * e.wakeInterval.GetSeconds();
                        }
                        const std::string variant = probe->GetLastCertificate().variant;

                        // lines 2-4 by hand; with p = 1 line 4 has no re-expansion
                        std::vector<double> ideal;
                        std::vector<double> periods;
                        double target = 0.9;
                        probe->AssignPeriods(prep, target, 1.0, true, ideal, periods);
                        probe->ReinvestSlack(prep, target, periods);
                        if (probe->PackWithRetry(stations, periods, prep.durations).size() == n)
                        {
                            continue;
                        }
                        ++repairs;
                        for (int iter = 0; iter < 3; ++iter)
                        {
                            const double gamma =
                                *std::max_element(prep.durations.begin(), prep.durations.end()) /
                                *std::min_element(periods.begin(), periods.end());
                            const double next = std::min(target, 1.0 - gamma);
                            if (next < 0.05 || next > target - 1e-9)
                            {
                                break;
                            }
                            target = next;
                            probe->AssignPeriods(prep, target, 1.0, true, ideal, periods);
                            probe->ReinvestSlack(prep, target, periods);
                            if (probe->PackWithRetry(stations, periods, prep.durations).size() ==
                                n)
                            {
                                ++loweredPacks;
                                NS_TEST_ASSERT_MSG_LT_OR_EQ(
                                    returned,
                                    costOfPeriods(periods) * (1 + kGrid),
                                    "spread " << spread << " heavy " << heavy << " load " << load
                                              << " trial " << trial
                                              << ": repair costlier than the lowered target "
                                              << target);
                                break;
                            }
                        }
                        loweredReturned += variant == "lowered-target" ? 1 : 0;
                    }
                }
            }
        }
        NS_TEST_ASSERT_MSG_GT(repairs, 20u, "too few unpackable schedules");
        NS_TEST_ASSERT_MSG_GT(loweredPacks, 10u, "the lowered target rarely packs");
        NS_TEST_ASSERT_MSG_GT(loweredReturned, 0u, "the lowered target is never the repair");
    }
};

/**
 * @ingroup aoi-twt-tests
 * The wake-duration unit (WakeDurationUnit attribute; 256 microseconds in
 * the TWT element): every scheduler returns SPs that are whole multiples of
 * the unit, at least as long as one attempt plus the wake overhead, within
 * the duty budget and pairwise disjoint; the unit set to zero changes
 * nothing.
 */
class TwtWakeDurationUnitTestCase : public TestCase
{
  public:
    TwtWakeDurationUnitTestCase()
        : TestCase("WakeDurationUnit rounds SPs up in every scheduler")
    {
    }

  private:
    /**
     * Check a single-link schedule computed with the unit.
     *
     * @param stations The stations.
     * @param entries The schedule.
     * @param unitNs The unit in nanoseconds.
     * @param what Label for messages.
     */
    void CheckSchedule(const std::vector<TwtStationInfo>& stations,
                       const std::vector<TwtScheduleEntry>& entries,
                       int64_t unitNs,
                       const std::string& what)
    {
        for (const auto& e : entries)
        {
            const auto& sta = stations[e.stationId];
            const int64_t d = e.wakeDuration.GetNanoSeconds();
            NS_TEST_ASSERT_MSG_EQ(d % unitNs, 0, what << ": SP is not a multiple of the unit");
            NS_TEST_ASSERT_MSG_GT_OR_EQ(d,
                                        (sta.attemptAirtime + sta.wakeOverhead).GetNanoSeconds(),
                                        what << ": SP shorter than one attempt plus overhead");
            NS_TEST_ASSERT_MSG_LT_OR_EQ(static_cast<double>(d),
                                        sta.dutyCycleBudget *
                                                static_cast<double>(
                                                    e.wakeInterval.GetNanoSeconds()) +
                                            1.0,
                                        what << ": duty budget exceeded");
        }
        for (size_t i = 0; i < entries.size(); ++i)
        {
            for (size_t j = i + 1; j < entries.size(); ++j)
            {
                NS_TEST_ASSERT_MSG_EQ(EntriesDisjoint(entries[i], entries[j]),
                                      true,
                                      what << ": SPs overlap");
            }
        }
    }

    void DoRun() override
    {
        const Time unit = MicroSeconds(256);
        const int64_t unitNs = unit.GetNanoSeconds();
        struct Config
        {
            const char* type; ///< scheduler TypeId
            bool certify;     ///< certified mode
            uint32_t trials;  ///< random populations
        };
        const std::vector<Config> configs{
            {"ns3::EqualIntervalTwtScheduler", false, 100},
            {"ns3::EnergyGreedyTwtScheduler", false, 100},
            {"ns3::HarmonicGreedyTwtScheduler", false, 100},
            {"ns3::HarmonicGreedyTwtScheduler", true, 100},
            {"ns3::LocalSearchTwtScheduler", false, 10},
        };
        for (const auto& cfg : configs)
        {
            std::mt19937 gen(20261207);
            uint32_t complete = 0;
            for (uint32_t trial = 0; trial < cfg.trials; ++trial)
            {
                auto stations = RandomLossyStations(gen);
                ObjectFactory factory(cfg.type);
                if (cfg.certify)
                {
                    factory.Set("CertifyPacking", BooleanValue(true));
                }
                auto plain = factory.Create<TwtScheduler>()->Recompute(stations);
                factory.Set("WakeDurationUnit", TimeValue(Seconds(0)));
                auto zero = factory.Create<TwtScheduler>()->Recompute(stations);
                NS_TEST_ASSERT_MSG_EQ(plain.size(), zero.size(), cfg.type << ": unit 0 differs");
                for (size_t i = 0; i < plain.size(); ++i)
                {
                    NS_TEST_ASSERT_MSG_EQ((plain[i].stationId == zero[i].stationId &&
                                           plain[i].wakeInterval == zero[i].wakeInterval &&
                                           plain[i].wakeDuration == zero[i].wakeDuration &&
                                           plain[i].offset == zero[i].offset),
                                          true,
                                          cfg.type << ": unit 0 changes the schedule");
                }
                factory.Set("WakeDurationUnit", TimeValue(unit));
                auto rounded = factory.Create<TwtScheduler>()->Recompute(stations);
                CheckSchedule(stations, rounded, unitNs, cfg.type);
                complete += rounded.size() == stations.size() ? 1 : 0;
            }
            NS_TEST_ASSERT_MSG_GT(complete * 10, cfg.trials * 9, cfg.type << ": too few complete");
        }

        // multi-link: the unit reaches the per-link schedulers
        std::vector<TwtMultiLinkStationInfo> ml;
        for (uint32_t i = 0; i < 12; ++i)
        {
            TwtMultiLinkStationInfo sta;
            sta.id = i;
            sta.weight = (i % 3 == 0) ? 8.0 : 1.0;
            sta.dutyCycleBudget = 0.2;
            sta.wakeOverhead = MicroSeconds(500);
            sta.links.push_back({MicroSeconds(300), 0.9});
            sta.links.push_back({MicroSeconds(900), 0.7});
            ml.push_back(sta);
        }
        auto mls = CreateObject<MultiLinkTwtScheduler>();
        mls->SetAttribute("WakeDurationUnit", TimeValue(unit));
        auto entries = mls->Recompute(ml);
        NS_TEST_ASSERT_MSG_EQ(entries.size(), ml.size(), "multi-link: incomplete schedule");
        for (size_t i = 0; i < entries.size(); ++i)
        {
            NS_TEST_ASSERT_MSG_EQ(entries[i].wakeDuration.GetNanoSeconds() % unitNs,
                                  0,
                                  "multi-link: SP is not a multiple of the unit");
            for (size_t j = i + 1; j < entries.size(); ++j)
            {
                if (entries[i].linkId == entries[j].linkId)
                {
                    NS_TEST_ASSERT_MSG_EQ(EntriesDisjoint(entries[i], entries[j]),
                                          true,
                                          "multi-link: SPs overlap on a link");
                }
            }
        }
    }
};

/**
 * @ingroup aoi-twt-tests
 * TestSuite for module aoi-twt
 */
class AoiTwtTestSuite : public TestSuite
{
  public:
    AoiTwtTestSuite()
        : TestSuite("aoi-twt", Type::UNIT)
    {
        AddTestCase(new TwtAoiModelTestCase, TestCase::Duration::QUICK);
        AddTestCase(new TwtSchedulerFeasibilityTestCase(
                        "ns3::EqualIntervalTwtScheduler",
                        "EqualIntervalTwtScheduler feasibility",
                        false),
                    TestCase::Duration::QUICK);
        AddTestCase(new TwtSchedulerFeasibilityTestCase(
                        "ns3::HarmonicGreedyTwtScheduler",
                        "HarmonicGreedyTwtScheduler feasibility",
                        false),
                    TestCase::Duration::QUICK);
        AddTestCase(new TwtSchedulerFeasibilityTestCase(
                        "ns3::HarmonicGreedyTwtScheduler",
                        "HarmonicGreedyTwtScheduler dyadic-reservation feasibility",
                        true),
                    TestCase::Duration::QUICK);
        AddTestCase(new TwtSchedulerFeasibilityTestCase(
                        "ns3::LocalSearchTwtScheduler",
                        "LocalSearchTwtScheduler feasibility",
                        false),
                    TestCase::Duration::QUICK);
        AddTestCase(new TwtLocalSearchTestCase, TestCase::Duration::QUICK);
        AddTestCase(new TwtCertifiedPackingTestCase, TestCase::Duration::QUICK);
        AddTestCase(new TwtMultiLinkTestCase, TestCase::Duration::QUICK);
        AddTestCase(new TwtReexpandDensityTestCase, TestCase::Duration::QUICK);
        AddTestCase(new TwtReexpandPairTestCase, TestCase::Duration::QUICK);
        AddTestCase(new TwtRepairTestCase, TestCase::Duration::QUICK);
        AddTestCase(new TwtLoweredTargetTestCase, TestCase::Duration::QUICK);
        AddTestCase(new TwtWakeDurationUnitTestCase, TestCase::Duration::QUICK);
    }
};

/**
 * @ingroup aoi-twt-tests
 * Static variable for test initialization
 */
static AoiTwtTestSuite g_aoiTwtTestSuite;
