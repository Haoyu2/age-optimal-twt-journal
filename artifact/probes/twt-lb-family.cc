// Probe: lower-bound families for HarmonicGreedy (journal extension).
//
// D1 (density-target loss, against OPT): four harmonic levels, tmin = 16 d,
//     station counts (8, 8, 8, 16), weights 4^-j, p = 1, rho_i = 1. The
//     relaxation optimum has periods tmin 2^j at density exactly 1 and is
//     realized by an explicit exact-fit schedule (which EF finds at density
//     target 1), so OPT = LB. At density target rho* the scheduler returns
//     periods tmin 2^j / rho*, rounding is lossless, so ALG = OPT / rho*.
// D2 (rounding loss, against the relaxation): N stations whose ideal
//     periods are spread over K octaves with number density proportional
//     to 2^x in log-period x, weights 4^-x (sqrt law), p = 1, rho_i = 1.
//     Every anchor then has weighted rounding factor -> 1/ln 2, so
//     ALG / LB -> 1 / (rho* ln 2).
//
// Output CSV: family,n,target,placed,alg,lb,ratio,bound,uniform,gamma,cert,unif_over_lb

#include "ns3/boolean.h"
#include "ns3/command-line.h"
#include "ns3/core-module.h"
#include "ns3/double.h"
#include "ns3/twt-scheduler.h"
#include "ns3/uinteger.h"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <vector>

using namespace ns3;

static const double D = 1e-3; // SP duration (airtime), zero wake overhead

struct Inst
{
    std::vector<TwtStationInfo> st;
    std::vector<double> a; // age coefficient w (1/p - 1/2) = w/2
};

static Inst
FamilyD1()
{
    Inst in;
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
            s.attemptAirtime = Seconds(D);
            s.wakeOverhead = Seconds(0);
            in.st.push_back(s);
            in.a.push_back(s.weight / 2.0);
        }
    }
    return in;
}

static Inst
FamilyD2(uint32_t n, uint32_t K)
{
    Inst in;
    double span = std::pow(2.0, K) - 1.0;
    for (uint32_t i = 0; i < n; ++i)
    {
        // quantiles of the density p(x) = 2^x ln2 / (2^K - 1) on [0, K]
        double x = std::log2(1.0 + (i + 0.5) / n * span);
        TwtStationInfo s;
        s.id = i;
        s.weight = std::pow(4.0, -x);
        s.dutyCycleBudget = 1.0;
        s.attemptSuccessProb = 1.0;
        s.attemptAirtime = Seconds(D);
        s.wakeOverhead = Seconds(0);
        in.st.push_back(s);
        in.a.push_back(s.weight / 2.0);
    }
    return in;
}

// D3 (rounding loss, against OPT): m + 1 floor-bound stations with
// Tmin_k = tmin (1 + k/m) (all multiples of g = tmin/m), weights 4^-x_k,
// d = g / (2 (m+1)). OPT = sum a_k Tmin_k is feasible (offsets k d inside
// one grid cell), and every anchor rounds with factor -> 1/ln 2.
static Inst
FamilyD3(uint32_t m)
{
    Inst in;
    const double tmin = 1.0;
    double g = tmin / m;
    uint32_t n = m + 1;
    double d = g / (2.0 * n);
    for (uint32_t k = 0; k < n; ++k)
    {
        double x = std::log2(1.0 + static_cast<double>(k) / m);
        TwtStationInfo s;
        s.id = k;
        s.weight = std::pow(4.0, -x);
        s.dutyCycleBudget = d / (tmin * (1.0 + static_cast<double>(k) / m));
        s.attemptSuccessProb = 1.0;
        s.attemptAirtime = Seconds(d);
        s.wakeOverhead = Seconds(0);
        in.st.push_back(s);
        in.a.push_back(s.weight / 2.0);
    }
    return in;
}

// relaxation optimum at density 1 with floors max(d/rho, dmax)
static double
RelaxLb(const Inst& in)
{
    size_t n = in.a.size();
    std::vector<double> d(n);
    std::vector<double> fl(n);
    double dmax = 0;
    for (size_t i = 0; i < n; ++i)
    {
        d[i] = in.st[i].attemptAirtime.GetSeconds();
        fl[i] = d[i] / in.st[i].dutyCycleBudget;
        dmax = std::max(dmax, d[i]);
    }
    for (auto& f : fl)
    {
        f = std::max(f, dmax);
    }
    auto per = [&](double lam, std::vector<double>& T) {
        double dens = 0;
        for (size_t i = 0; i < n; ++i)
        {
            T[i] = std::max(fl[i], std::sqrt(lam * d[i] / in.a[i]));
            dens += d[i] / T[i];
        }
        return dens;
    };
    std::vector<double> T(n);
    if (per(0, T) <= 1.0)
    {
        double c = 0;
        for (size_t i = 0; i < n; ++i)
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
    for (int it = 0; it < 200; ++it)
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
    for (size_t i = 0; i < n; ++i)
    {
        c += in.a[i] * T[i];
    }
    return c;
}

static bool g_reinvest = false; ///< apply step 3c (halving into the rounding slack)

static void
Run(const char* name, const Inst& in, double target)
{
    ObjectFactory f("ns3::HarmonicGreedyTwtScheduler");
    f.Set("DensityTarget", DoubleValue(target));
    f.Set("ReinvestSlack", BooleanValue(g_reinvest));
    f.Set("DyadicReservations", BooleanValue(false));
    f.Set("MaxAttemptsPerSp", UintegerValue(1));
    auto sched = f.Create<TwtScheduler>();
    auto e = sched->Recompute(in.st);
    double alg = 0;
    double tmin = 1e9;
    double dmax = 0;
    double U = 0;
    bool uniform = true;
    double T0 = e.empty() ? 0 : e[0].wakeInterval.GetSeconds();
    for (const auto& en : e)
    {
        double T = en.wakeInterval.GetSeconds();
        double d = en.wakeDuration.GetSeconds();
        alg += in.a[en.stationId] * T;
        tmin = std::min(tmin, T);
        dmax = std::max(dmax, d);
        U += d / T;
        if (std::abs(T - T0) > 1e-9)
        {
            uniform = false;
        }
    }
    double lb = RelaxLb(in);
    double gamma = dmax / tmin;
    bool cert = gamma <= 1.0 - U + 1e-12;
    // uniform schedule cost over LB (safeguard reference)
    double sumD = 0;
    double maxFloor = 0;
    for (const auto& s : in.st)
    {
        sumD += s.attemptAirtime.GetSeconds();
        maxFloor = std::max(maxFloor, s.attemptAirtime.GetSeconds() / s.dutyCycleBudget);
    }
    double Tu = std::max(sumD, maxFloor);
    double unif = 0;
    for (double a : in.a)
    {
        unif += a * Tu;
    }
    std::printf("%s,%zu,%.3f,%zu,%.6g,%.6g,%.4f,%.4f,%d,%.4f,%d,%.3f\n",
                name,
                in.a.size(),
                target,
                e.size(),
                alg,
                lb,
                alg / lb,
                1.0 / (target * std::log(2.0)),
                uniform ? 1 : 0,
                gamma,
                cert ? 1 : 0,
                unif / lb);
}

int
main(int argc, char* argv[])
{
    uint32_t maxN = 512;
    CommandLine cmd(__FILE__);
    cmd.AddValue("maxN", "largest D2 population", maxN);
    cmd.AddValue("reinvest", "apply step 3c (the theorems are stated for the rounded schedule before it)", g_reinvest);
    cmd.Parse(argc, argv);

    std::printf("family,n,target,placed,alg,lb,ratio,bound,uniform,gamma,cert,unif_over_lb\n");
    Inst d1 = FamilyD1();
    for (double t : {1.0, 0.95, 0.9, 0.8, 0.75, 0.6})
    {
        Run("D1", d1, t);
    }
    for (uint32_t K : {4u, 5u, 6u})
    {
        for (uint32_t n : {16u, 64u, 256u, 512u, 1024u})
        {
            if (n > maxN)
            {
                break;
            }
            Inst d2 = FamilyD2(n, K);
            char name[8];
            std::snprintf(name, sizeof(name), "D2K%u", K);
            for (double t : {1.0, 0.9, 0.75, 0.5})
            {
                Run(name, d2, t);
            }
        }
    }
    for (uint32_t m : {8u, 32u, 128u, 512u})
    {
        Inst d3 = FamilyD3(m);
        Run("D3", d3, 0.9);
    }
    return 0;
}
