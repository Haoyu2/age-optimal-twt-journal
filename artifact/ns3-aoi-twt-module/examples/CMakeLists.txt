build_lib_example(
    NAME aoi-twt-example
    SOURCE_FILES aoi-twt-example.cc
    LIBRARIES_TO_LINK ${libaoi-twt}
)

# Scheduler runtime micro-benchmark (no simulation events): times
# TwtScheduler::Recompute across station counts for the paper's
# computational-cost discussion.
build_lib_example(
    NAME twt-scheduler-benchmark
    SOURCE_FILES twt-scheduler-benchmark.cc
    LIBRARIES_TO_LINK ${libaoi-twt}
                      ${libcore}
)

# Single-station AoI model validation against packet-level 802.11ax simulation.
build_lib_example(
    NAME twt-aoi-validation
    SOURCE_FILES twt-aoi-validation.cc
    LIBRARIES_TO_LINK ${libaoi-twt}
                      ${libwifi}
                      ${libinternet}
                      ${libapplications}
                      ${libmobility}
                      ${libnetwork}
                      ${libcore}
)

# Multi-station experiment: scheduler comparison (equal-interval, energy-greedy,
# harmonic-greedy) under heterogeneous weights, budgets, fading, and MCS.
build_lib_example(
    NAME twt-aoi-multista
    SOURCE_FILES twt-aoi-multista.cc
    LIBRARIES_TO_LINK ${libaoi-twt}
                      ${libwifi}
                      ${libenergy}
                      ${libinternet}
                      ${libapplications}
                      ${libmobility}
                      ${libnetwork}
                      ${libcore}
)

# Single-station validation of the random-arrival (Poisson source) AoI
# closed forms, for the always-transmit and transmit-when-new policies.
build_lib_example(
    NAME twt-aoi-random-arrivals
    SOURCE_FILES twt-aoi-random-arrivals.cc
    LIBRARIES_TO_LINK ${libaoi-twt}
                      ${libwifi}
                      ${libinternet}
                      ${libapplications}
                      ${libmobility}
                      ${libnetwork}
                      ${libcore}
)

# Multi-link (EHT AP MLD, one link per band) experiment: MultiLinkTwtScheduler
# assignment + per-link scheduling vs link-blind baselines.
build_lib_example(
    NAME twt-aoi-multilink
    SOURCE_FILES twt-aoi-multilink.cc
    LIBRARIES_TO_LINK ${libaoi-twt}
                      ${libwifi}
                      ${libspectrum}
                      ${libinternet}
                      ${libapplications}
                      ${libmobility}
                      ${libnetwork}
                      ${libcore}
)
