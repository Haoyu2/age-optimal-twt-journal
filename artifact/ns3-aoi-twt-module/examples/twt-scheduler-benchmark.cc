/*
 * Copyright (c) 2026
 *
 * SPDX-License-Identifier: GPL-2.0-only
 */

// Scheduler runtime micro-benchmark: measures wall-clock time of
// TwtScheduler::Recompute for synthetic station sets of increasing size.
// No simulation events are scheduled; this times the AP-side schedule
// computation alone (relaxation, anchor selection, rounding, packing).
//
// Output: CSV on stdout with columns scheduler,n,rep,ms,placed.
//
// Usage:
//   ./ns3 run "twt-scheduler-benchmark --reps=20"

#include "ns3/command-line.h"
#include "ns3/core-module.h"
#include "ns3/twt-scheduler.h"

#include <chrono>
#include <cstdio>
#include <random>
#include <vector>

using namespace ns3;

/**
 * Build a synthetic station set mirroring the evaluation regimes:
 * 8x AoI-weight skew on one station in five, heterogeneous duty budgets,
 * per-SP fading, and mixed per-attempt airtimes (mixed modulation rates).
 *
 * @param n Number of stations.
 * @param seed Deterministic generator seed.
 * @return Station inputs for the scheduler.
 */
static std::vector<TwtStationInfo>
MakeStations(uint32_t n, uint32_t seed)
{
    std::mt19937 gen(seed);
    std::uniform_real_distribution<double> budget(0.05, 0.30);
    std::uniform_real_distribution<double> psucc(0.4, 1.0);
    std::vector<TwtStationInfo> stations(n);
    for (uint32_t i = 0; i < n; ++i)
    {
        stations[i].id = i;
        stations[i].weight = (i % 5 == 0) ? 8.0 : 1.0;
        stations[i].dutyCycleBudget = budget(gen);
        stations[i].attemptSuccessProb = psucc(gen);
        // alternate slow/fast modulation: ~3x airtime spread
        stations[i].attemptAirtime = MilliSeconds(i % 2 ? 1 : 3);
        stations[i].wakeOverhead = MicroSeconds(500);
    }
    return stations;
}

int
main(int argc, char* argv[])
{
    uint32_t reps = 20;
    CommandLine cmd(__FILE__);
    cmd.AddValue("reps", "Timing repetitions per (scheduler, n) point", reps);
    cmd.Parse(argc, argv);

    struct Config
    {
        const char* name;   ///< CSV label
        const char* type;   ///< ns-3 TypeId to instantiate
        bool certified;     ///< analysis variant (dyadic SF-BF, density 1/4)
    };

    const std::vector<Config> configs{
        {"EqualInterval", "ns3::EqualIntervalTwtScheduler", false},
        {"EnergyGreedy", "ns3::EnergyGreedyTwtScheduler", false},
        {"HarmonicGreedy", "ns3::HarmonicGreedyTwtScheduler", false},
        {"HarmonicGreedyCertified", "ns3::HarmonicGreedyTwtScheduler", true},
    };
    const std::vector<uint32_t> sizes{8, 16, 32, 64, 128, 256, 512};

    std::printf("scheduler,n,rep,ms,placed\n");
    for (const auto& cfg : configs)
    {
        for (uint32_t n : sizes)
        {
            for (uint32_t rep = 0; rep < reps; ++rep)
            {
                ObjectFactory factory(cfg.type);
                if (cfg.certified)
                {
                    factory.Set("DyadicReservations", BooleanValue(true));
                    factory.Set("DensityTarget", DoubleValue(0.25));
                }
                Ptr<TwtScheduler> sched = factory.Create<TwtScheduler>();
                auto stations = MakeStations(n, /*seed=*/rep + 1);

                auto t0 = std::chrono::steady_clock::now();
                auto entries = sched->Recompute(stations);
                auto t1 = std::chrono::steady_clock::now();
                double ms = std::chrono::duration<double, std::milli>(t1 - t0).count();
                std::printf("%s,%u,%u,%.4f,%zu\n", cfg.name, n, rep, ms, entries.size());
            }
        }
    }
    return 0;
}
