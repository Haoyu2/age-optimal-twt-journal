// Probe (not part of the module): how do the gains of
// Harmonic-Greedy depend on the DIVERSITY of the population?
//
// Schedule-only (no packet simulation): for synthetic populations with a
// controlled spread of the energy floors (budget spread B), of the AoI
// weights (weight spread W) and a controlled load (density at the floors,
// L), it runs Equal-Interval, Energy-Greedy and Harmonic-Greedy (with and
// without line 4) and prints the model cost sum_i a_i T_i of each and the
// relaxation lower bound.
//
// Population: n stations, one attempt per SP, p = 1 (so a_i = w_i / 2),
// common SP duration d = 3 ms. Station i has budget quantile u_i and weight
// quantile v_i, both evenly spaced in [0, 1] and independently permuted per
// seed: floor T_i^min = T_base * B^{u_i}, weight w_i = W^{v_i}. T_base is
// set so that the density at the floors, sum_i d / T_i^min, equals L:
// L < 0.9 means the energy floors bind (energy-limited), L > 1 that the
// channel is overbooked at the floors (density-limited).
//
// Weight shapes: "geo" (w_i = W^{v_i}, a continuous geometric spread) and
// "two" (half the stations at weight W, half at 1: the paper's skew).
//
// Output CSV: shape,n,B,W,L,seed,ei,eg,hg,hg_noline4,lb,placed
//
// Usage: ./ns3 run "twt-diversity-probe --seeds=20"

#include "ns3/boolean.h"
#include "ns3/command-line.h"
#include "ns3/core-module.h"
#include "ns3/double.h"
#include "ns3/twt-scheduler.h"
#include "ns3/uinteger.h"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <numeric>
#include <random>
#include <vector>

using namespace ns3;

static const double D = 3e-3; // SP duration: 1 ms attempt + 2 ms overhead

struct Inst
{
    std::vector<TwtStationInfo> st;
    std::vector<double> a;
    std::vector<double> tmin;
};

static Inst
Make(uint32_t n, double B, double W, double L, uint32_t seed, bool twoLevel)
{
    std::mt19937 gen(seed);
    std::vector<uint32_t> pu(n);
    std::vector<uint32_t> pv(n);
    std::iota(pu.begin(), pu.end(), 0);
    std::iota(pv.begin(), pv.end(), 0);
    std::shuffle(pu.begin(), pu.end(), gen);
    std::shuffle(pv.begin(), pv.end(), gen);
    // floors T_base * B^{u}; choose T_base so that sum d / T_min = L
    double s = 0;
    for (uint32_t i = 0; i < n; ++i)
    {
        s += std::pow(B, -static_cast<double>(pu[i]) / (n - 1));
    }
    const double tBase = D * s / L;
    Inst in;
    in.st.resize(n);
    for (uint32_t i = 0; i < n; ++i)
    {
        auto& sta = in.st[i];
        sta.id = i;
        const double u = static_cast<double>(pu[i]) / (n - 1);
        const double v = static_cast<double>(pv[i]) / (n - 1);
        const double tmin = std::max(D, tBase * std::pow(B, u));
        sta.weight = twoLevel ? (pv[i] % 2 ? W : 1.0) : std::pow(W, v);
        sta.dutyCycleBudget = std::min(1.0, D / tmin);
        sta.attemptSuccessProb = 1.0;
        sta.attemptAirtime = MilliSeconds(1);
        sta.wakeOverhead = MilliSeconds(2);
        in.a.push_back(sta.weight * 0.5);
        in.tmin.push_back(D / sta.dutyCycleBudget);
    }
    return in;
}

static double
RelaxLb(const Inst& in)
{
    auto per = [&](double lam, std::vector<double>& T) {
        double dens = 0;
        for (size_t i = 0; i < in.a.size(); ++i)
        {
            T[i] = std::max(in.tmin[i], std::sqrt(lam * D / in.a[i]));
            dens += D / T[i];
        }
        return dens;
    };
    std::vector<double> T(in.a.size());
    auto cost = [&]() {
        double c = 0;
        for (size_t i = 0; i < T.size(); ++i)
        {
            c += in.a[i] * T[i];
        }
        return c;
    };
    if (per(0, T) <= 1.0)
    {
        return cost();
    }
    double hi = 1;
    while (per(hi, T) > 1.0)
    {
        hi *= 2;
    }
    double lo = 0;
    for (int it = 0; it < 200; ++it)
    {
        const double mid = (lo + hi) / 2;
        (per(mid, T) > 1.0 ? lo : hi) = mid;
    }
    per(hi, T);
    return cost();
}

static double
Run(const std::string& type, bool reinvest, const Inst& in, bool& placed)
{
    ObjectFactory f(type);
    if (type != "ns3::EqualIntervalTwtScheduler")
    {
        f.Set("MaxAttemptsPerSp", UintegerValue(1));
        f.Set("ReinvestSlack", BooleanValue(reinvest));
    }
    auto sched = f.Create<TwtScheduler>();
    auto e = sched->Recompute(in.st);
    placed = placed && e.size() == in.st.size();
    double c = 0;
    for (const auto& en : e)
    {
        c += in.a[en.stationId] * en.wakeInterval.GetSeconds();
    }
    return c;
}

int
main(int argc, char* argv[])
{
    uint32_t seeds = 20;
    CommandLine cmd(__FILE__);
    cmd.AddValue("seeds", "random alignments per point", seeds);
    cmd.Parse(argc, argv);

    const std::vector<uint32_t> sizes{10, 30};
    const std::vector<double> bs{1, 1.75, 2, 4, 8, 16, 32};
    const std::vector<double> ws{1, 2, 4, 8, 16, 64};
    const std::vector<double> ls{0.6, 0.9, 1.2, 1.8, 2.5};
    std::printf("shape,n,B,W,L,seed,ei,eg,hg,hg_noline4,lb,placed\n");
    for (uint32_t n : sizes)
    {
        for (double B : bs)
        {
            for (double W : ws)
            {
                for (double L : ls)
                {
                    for (uint32_t run = 0; run < 2 * seeds; ++run)
                    {
                        const bool twoLevel = run >= seeds;
                        const uint32_t seed = run % seeds + 1;
                        const Inst in = Make(n, B, W, L, seed, twoLevel);
                        bool placed = true;
                        const double ei = Run("ns3::EqualIntervalTwtScheduler", false, in, placed);
                        const double eg = Run("ns3::EnergyGreedyTwtScheduler", false, in, placed);
                        const double hg = Run("ns3::HarmonicGreedyTwtScheduler", true, in, placed);
                        const double h0 = Run("ns3::HarmonicGreedyTwtScheduler", false, in, placed);
                        std::printf("%s,%u,%g,%g,%g,%u,%.6f,%.6f,%.6f,%.6f,%.6f,%d\n",
                                    twoLevel ? "two" : "geo",
                                    n, B, W, L, seed, ei, eg, hg, h0, RelaxLb(in), placed ? 1 : 0);
                    }
                }
            }
        }
    }
    return 0;
}
