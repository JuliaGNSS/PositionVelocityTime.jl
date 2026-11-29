# Real-world satellite states used as inputs to `calc_pvt` benchmarks so that
# timings reflect realistic decoder data and a converging least-squares geometry.
# The fixture functions live in test/fixtures.jl, shared with the test suite, so
# the benchmark inputs cannot drift from the test fixtures.

using Dictionaries
using GNSSDecoder
using GNSSSignals
using PositionVelocityTime
using Unitful: Hz

# AirspeedVelocity runs *this* script against both the PR and the base revision. The
# 7.x base resolves GNSSDecoder 5, takes `SignalGroup`s, returns a bare `PVTSolution`
# and calls the preparation pass `collect_measurements`. So the fixtures come from the
# benchmarked revision's own test/fixtures.jl, which builds its decoder data for the
# GNSSDecoder it resolves, and the helpers below hide the remaining API differences.
# Drop them once the base revision of the comparison is 8.0.
include(joinpath(pkgdir(PositionVelocityTime), "test", "fixtures.jl"))

# `getfield` rather than `PositionVelocityTime.SignalGroup`: on 8.0 that binding does
# not exist, and naming it makes the module's import of it undeclared at load time.
const HAS_SIGNAL_GROUPS = isdefined(PositionVelocityTime, :SignalGroup)

signal_group(signal, satellites) =
    getfield(PositionVelocityTime, :SignalGroup)(signal, satellites)

"""
    pvt_input(signal, states)

The observations of one ranging signal as the concrete collection `calc_pvt` takes, keyed by
PRN — the shape a receiver carries, and what Tracking.jl builds. On the 7.x base it is
wrapped in a `SignalGroup`.
"""
function pvt_input(signal, states)
    observations = Dictionary([state.decoder.prn for state in states], states)
    HAS_SIGNAL_GROUPS ? signal_group(signal, observations) : observations
end

observations(input) = HAS_SIGNAL_GROUPS ? input.satellites : input

"Number of satellites in one per-signal input."
num_satellites(input) = length(observations(input))

"The first `n` satellites of one per-signal input, in the same shape."
function take_satellites(input, n)
    subset = Dictionary(collect(keys(observations(input)))[1:n],
        collect(observations(input))[1:n])
    HAS_SIGNAL_GROUPS ? signal_group(input.signal, subset) : subset
end

"The fix of a `calc_pvt` result; the 7.x base returns it bare, without a status."
function solved_fix(result)
    HAS_SIGNAL_GROUPS && return result
    result.status === PositionVelocityTime.solved || error("benchmark input did not solve")
    result.solution
end

"The preparation pass, named `collect_measurements` on the 7.x base."
prepare(input; kwargs...) =
    HAS_SIGNAL_GROUPS ?
    getfield(PositionVelocityTime, :collect_measurements)(input; kwargs...) :
    getfield(PositionVelocityTime, :prepare_observations)(input; kwargs...)

"5 Galileo E1B satellites over Aachen, 2021-05-31 (from test/fixtures.jl)."
make_galileo_input() = pvt_input(GalileoE1B(), galileo_e1b_states(0.0Hz))

"9 GPS L1 C/A satellites over Aachen, 2021-05-31 (from test/fixtures.jl)."
make_gps_input() = pvt_input(GPSL1CA(), gps_l1_states(0.0Hz))
