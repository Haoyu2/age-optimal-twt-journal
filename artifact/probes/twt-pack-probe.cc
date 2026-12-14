// Probe (not part of the module): how far can the practical
// first-fit packer's density target be pushed before placement fails, and
// how far is each variant from the relaxation lower bound?
//
// Modes:
//   default      CSV: regime,n,seed,target,variant,placed,cost_ratio,uniform
//   --dump=1     schedule dump for the certificate cross-check (practical
//                variant, MaxAttemptsPerSp=1 so durations are fixed and the
//                failed station's (T, d) appears in the TwtScheduler warn
//                log). Everything goes to stderr so it interleaves with
//                NS_LOG output; run with NS_LOG="TwtScheduler=level_warn".
//                Lines: "RUN,regime,n,seed,target,placed" then
//                "E,id,T,d,phi" per placed station.
//   --candidates=1  CSV of the practical candidate of the certified mode
//                at the default target 0.9 (Algorithm 1 lines 2-4, the
//                first candidate of CertifyPacking, before any repair), on
//                the stored integer grid: regime,n,seed,station,T_ns,d_ns,
//                ef_placed (stations earliest-fit placed for the whole
//                candidate). Input of journal/scripts/pack_check.py.
//                --reinvest=0 dumps the rounded schedule (line 3, no
//                halvings) instead. --target=x and --attempts=k change
//                the density target and MaxAttemptsPerSp (k = 1 fixes
//                the SP durations; 0 keeps the scheduler default), for
//                the threshold check of journal/scripts/threshold_check.py.

#include "ns3/boolean.h"
#include "ns3/command-line.h"
#include "ns3/core-module.h"
#include "ns3/double.h"
#include "ns3/twt-scheduler.h"
#include "ns3/uinteger.h"

#include <cmath>
#include <cstdio>
#include <iostream>
#include <limits>
#include <random>
#include <vector>

using namespace ns3;

// Exposes the protected pipeline steps so the probe can rebuild the
// practical candidate of the certified mode exactly as the scheduler does
// (HarmonicGreedyTwtScheduler::Recompute with CertifyPacking, first pass).
class CandidateProbe : public HarmonicGreedyTwtScheduler
{
  public:
    size_t Practical(const std::vector<TwtStationInfo>& st,
                     double target,
                     std::vector<int64_t>& periodsNs,
                     std::vector<int64_t>& durationsNs,
                     bool reinvest = true) const
    {
        Prepared prep = Prepare(st);
        std::vector<double> ideal;
        std::vector<double> periods;
        AssignPeriods(prep, target, 1.0, true, ideal, periods);
        if (reinvest)
        {
            ReinvestSlack(prep, target, periods);
        }
        std::vector<double> durations = prep.durations;
        Reexpand(st, ideal, periods, durations, target);
        std::vector<double> budgets;
        for (const auto& s : st)
        {
            budgets.push_back(s.dutyCycleBudget);
        }
        QuantizeHarmonic(periods, durations, budgets, periodsNs, durationsNs);
        return PackEarliestFit(st, periods, durations).size();
    }
};

struct Inst
{
    std::vector<TwtStationInfo> st;
    std::vector<double> d;   // initial SP durations
    std::vector<double> a;   // age coefficients at initial k
    std::vector<double> tmin;
};

static Inst
Make(const std::string& regime, uint32_t n, uint32_t seed, uint32_t maxAttempts)
{
    std::mt19937 gen(seed);
    std::uniform_real_distribution<double> budget(0.05, 0.30);
    std::uniform_real_distribution<double> psucc(0.4, 1.0);
    Inst in;
    in.st.resize(n);
    for (uint32_t i = 0; i < n; ++i)
    {
        auto& s = in.st[i];
        s.id = i;
        s.weight = (i % 5 == 0) ? 8.0 : 1.0;
        s.attemptSuccessProb = (regime == "p1") ? 1.0 : psucc(gen);
        s.attemptAirtime = MilliSeconds(i % 2 ? 1 : 3);
        s.wakeOverhead = MicroSeconds(500);
        if (regime == "het" || regime == "p1")
        {
            s.dutyCycleBudget = budget(gen);
        }
        else // "unif": one common budget with sum rho = 1.2 (binding)
        {
            s.dutyCycleBudget = 1.2 / n;
        }
    }
    double dmax = 0;
    for (uint32_t i = 0; i < n; ++i)
    {
        const auto& s = in.st[i];
        double air = s.attemptAirtime.GetSeconds();
        double oh = s.wakeOverhead.GetSeconds();
        uint32_t k =
            TwtAoiModel::OptimalAttemptsPerSp(s.attemptSuccessProb, oh / air, maxAttempts);
        double d = k * air + oh;
        double ps = TwtAoiModel::SuccessProbPerSp(s.attemptSuccessProb, k);
        in.d.push_back(d);
        in.a.push_back(s.weight * (1.0 / ps - 0.5));
        in.tmin.push_back(d / s.dutyCycleBudget);
        dmax = std::max(dmax, d);
    }
    for (auto& t : in.tmin)
    {
        t = std::max(t, dmax);
    }
    return in;
}

// relaxation optimum at density 1 (water-filling, bisection) -> sum a_i T_i
static double
RelaxLb(const Inst& in)
{
    auto per = [&](double lam, std::vector<double>& T) {
        double dens = 0;
        for (size_t i = 0; i < in.d.size(); ++i)
        {
            T[i] = std::max(in.tmin[i], std::sqrt(lam * in.d[i] / in.a[i]));
            dens += in.d[i] / T[i];
        }
        return dens;
    };
    std::vector<double> T(in.d.size());
    if (per(0, T) <= 1.0)
    {
        double c = 0;
        for (size_t i = 0; i < T.size(); ++i)
        {
            c += in.a[i] * T[i];
        }
        return c;
    }
    double hi = 1;
    while (per(hi, T) > 1.0)
    {
        hi *= 2;
    }
    double lo = 0;
    for (int it = 0; it < 100; ++it)
    {
        double mid = (lo + hi) / 2;
        if (per(mid, T) > 1.0)
        {
            lo = mid;
        }
        else
        {
            hi = mid;
        }
    }
    per(hi, T);
    double c = 0;
    for (size_t i = 0; i < T.size(); ++i)
    {
        c += in.a[i] * T[i];
    }
    return c;
}

int
main(int argc, char* argv[])
{
    uint32_t seeds = 30;
    bool dump = false;
    bool certify = false;
    bool candidates = false;
    bool reinvest = true;
    double target = 0.9;
    uint32_t attempts = 0;
    CommandLine cmd(__FILE__);
    cmd.AddValue("seeds", "seeds per point", seeds);
    cmd.AddValue("dump", "schedule dump mode (see header)", dump);
    cmd.AddValue("certify", "certified-mode sweep at the default target", certify);
    cmd.AddValue("candidates", "practical-candidate dump at target 0.9", candidates);
    cmd.AddValue("reinvest", "with --candidates: apply step 3c (halvings)", reinvest);
    cmd.AddValue("target", "with --candidates: density target", target);
    cmd.AddValue("attempts", "with --candidates: MaxAttemptsPerSp (0 = default)", attempts);
    cmd.Parse(argc, argv);

    const std::vector<std::string> regimes{"het", "unif", "p1"};
    const std::vector<uint32_t> sizes{8, 16, 32, 64};

    if (dump)
    {
        const std::vector<double> targets{0.8, 0.9, 0.95, 1.0};
        for (const auto& reg : regimes)
        {
            for (uint32_t n : sizes)
            {
                for (uint32_t seed = 1; seed <= seeds; ++seed)
                {
                    Inst in = Make(reg, n, seed, 1);
                    for (double tgt : targets)
                    {
                        ObjectFactory f("ns3::HarmonicGreedyTwtScheduler");
                        f.Set("DensityTarget", DoubleValue(tgt));
                        f.Set("DyadicReservations", BooleanValue(false));
                        f.Set("MaxAttemptsPerSp", UintegerValue(1));
                        auto sched = f.Create<TwtScheduler>();
                        std::cerr << "RUN," << reg << "," << n << "," << seed << "," << tgt
                                  << std::endl;
                        auto e = sched->Recompute(in.st);
                        std::cerr << "PLACED," << e.size() << std::endl;
                        for (const auto& en : e)
                        {
                            std::cerr.precision(17);
                            std::cerr << "E," << en.stationId << "," << en.wakeInterval.GetSeconds()
                                      << "," << en.wakeDuration.GetSeconds() << ","
                                      << en.offset.GetSeconds() << std::endl;
                        }
                    }
                }
            }
        }
        return 0;
    }

    if (candidates)
    {
        std::printf("regime,n,seed,station,T_ns,d_ns,ef_placed\n");
        for (const auto& reg : regimes)
        {
            for (uint32_t n : sizes)
            {
                for (uint32_t seed = 1; seed <= seeds; ++seed)
                {
                    Inst in = Make(reg, n, seed, 8);
                    auto probe = CreateObject<CandidateProbe>();
                    if (attempts > 0)
                    {
                        probe->SetAttribute("MaxAttemptsPerSp", UintegerValue(attempts));
                    }
                    std::vector<int64_t> T;
                    std::vector<int64_t> d;
                    size_t placed = probe->Practical(in.st, target, T, d, reinvest);
                    for (size_t i = 0; i < T.size(); ++i)
                    {
                        std::printf("%s,%u,%u,%zu,%lld,%lld,%zu\n",
                                    reg.c_str(),
                                    n,
                                    seed,
                                    i,
                                    static_cast<long long>(T[i]),
                                    static_cast<long long>(d[i]),
                                    placed);
                    }
                }
            }
        }
        return 0;
    }

    if (certify)
    {
        // Certified mode at the paper's target 0.9: which candidate is
        // returned, its certificate, and the cost relative to the LB and to
        // the uncertified practical schedule.
        std::printf("regime,n,seed,variant,gamma,U,bound,placed,cert_ratio,practical_ratio\n");
        for (const auto& reg : regimes)
        {
            for (uint32_t n : sizes)
            {
                for (uint32_t seed = 1; seed <= seeds; ++seed)
                {
                    Inst in = Make(reg, n, seed, 8);
                    double lb = RelaxLb(in);
                    auto costOf = [&](const std::vector<TwtScheduleEntry>& e) {
                        double cost = 0;
                        for (const auto& en : e)
                        {
                            const auto& s = in.st[en.stationId];
                            double air = s.attemptAirtime.GetSeconds();
                            double oh = s.wakeOverhead.GetSeconds();
                            auto k = static_cast<uint32_t>(
                                std::lround((en.wakeDuration.GetSeconds() - oh) / air));
                            double ps = TwtAoiModel::SuccessProbPerSp(s.attemptSuccessProb,
                                                                      std::max(1u, k));
                            cost += s.weight * (1.0 / ps - 0.5) * en.wakeInterval.GetSeconds();
                        }
                        return cost;
                    };
                    ObjectFactory f("ns3::HarmonicGreedyTwtScheduler");
                    f.Set("CertifyPacking", BooleanValue(true));
                    auto sched = f.Create<HarmonicGreedyTwtScheduler>();
                    auto e = sched->Recompute(in.st);
                    auto cert = sched->GetLastCertificate();
                    ObjectFactory g("ns3::HarmonicGreedyTwtScheduler");
                    auto plain = g.Create<TwtScheduler>();
                    auto ep = plain->Recompute(in.st);
                    std::printf("%s,%u,%u,%s,%.4f,%.4f,%.3f,%zu,%.4f,%.4f\n",
                                reg.c_str(),
                                n,
                                seed,
                                cert.variant.c_str(),
                                cert.gamma,
                                cert.density,
                                cert.approxBound,
                                e.size(),
                                costOf(e) / lb,
                                ep.size() == n ? costOf(ep) / lb : -1.0);
                }
            }
        }
        return 0;
    }

    const std::vector<double> targets{0.25, 0.5, 0.7, 0.8, 0.9, 0.95, 0.99, 1.0};
    std::printf("regime,n,seed,target,variant,placed,cost_ratio,uniform\n");
    for (const auto& reg : regimes)
    {
        for (uint32_t n : sizes)
        {
            for (uint32_t seed = 1; seed <= seeds; ++seed)
            {
                Inst in = Make(reg, n, seed, 8);
                double lb = RelaxLb(in);
                for (double tgt : targets)
                {
                    for (int variant = 0; variant < 2; ++variant)
                    {
                        ObjectFactory f("ns3::HarmonicGreedyTwtScheduler");
                        f.Set("DensityTarget", DoubleValue(tgt));
                        f.Set("DyadicReservations", BooleanValue(variant == 1));
                        auto sched = f.Create<TwtScheduler>();
                        auto e = sched->Recompute(in.st);
                        // cost with each station's own (possibly re-expanded) k
                        double cost = 0;
                        bool uniform = true;
                        double T0 = e.empty() ? 0 : e[0].wakeInterval.GetSeconds();
                        for (const auto& en : e)
                        {
                            const auto& s = in.st[en.stationId];
                            double air = s.attemptAirtime.GetSeconds();
                            double oh = s.wakeOverhead.GetSeconds();
                            auto k = static_cast<uint32_t>(
                                std::lround((en.wakeDuration.GetSeconds() - oh) / air));
                            double ps = TwtAoiModel::SuccessProbPerSp(s.attemptSuccessProb,
                                                                      std::max(1u, k));
                            cost += s.weight * (1.0 / ps - 0.5) * en.wakeInterval.GetSeconds();
                            if (std::abs(en.wakeInterval.GetSeconds() - T0) > 1e-9)
                            {
                                uniform = false;
                            }
                        }
                        std::printf("%s,%u,%u,%.2f,%s,%zu,%.4f,%d\n",
                                    reg.c_str(),
                                    n,
                                    seed,
                                    tgt,
                                    variant ? "certified" : "practical",
                                    e.size(),
                                    e.size() == n ? cost / lb : -1.0,
                                    uniform ? 1 : 0);
                    }
                }
            }
        }
    }
    return 0;
}
