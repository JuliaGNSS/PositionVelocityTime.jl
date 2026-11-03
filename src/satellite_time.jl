"""
    calc_uncorrected_transmit_time(observation::SignalObservation) -> Float64

The satellite's *raw* transmit time, a seconds-of-week count on its own system's scale:
the decoder's time of week plus the bit and code-phase fractions, before
the clock polynomial, relativistic and group-delay corrections that
[`calc_transmit_time`](@ref) applies. It is the time a RINEX pseudorange is measured
against, as a RINEX reader applies the broadcast clock correction itself.
The decoded time retains its carry past the end of the broadcast week.
"""
function calc_uncorrected_transmit_time(observation::SignalObservation)
    signal = observation.signal
    # GNSSDecoder advances the validated navigation stamp to the latest decoded bit.
    # Preserve its week carry; the broadcast week still belongs to the stamp. A decoder
    # that `has_positioning_data` always has this time.
    t_decoded = something(get_decoded_time_of_week(observation.decoder))
    # With joint same-band tracking the code phase can run up to a whole bit,
    # which `t_decoded` already counts; keep only the residual within one bit.
    # Use the decoder's bit rate: the range may be on a dataless pilot (L1C-P, E1C).
    chips_per_bit =
        ustrip(Hz, get_chip_rate(signal)) / ustrip(Hz, get_bit_rate(observation.decoder))
    t_code_phase = mod(observation.code_phase, chips_per_bit) / get_chip_rate(signal) * Hz

    t_decoded + t_code_phase
end

# The relativistic clock term `F · e · √A · sin E` at `t`.
function calc_relativistic_correction(ephemeris::BroadcastEphemeris, t)
    E = calc_eccentric_anomaly(ephemeris, t)
    ephemeris.F * ephemeris.e * sqrt(ephemeris.A) * sin(E)
end

# The group delay of `signal`'s range, taken as zero until GNSSDecoder has every term of
# it: GPS CNAV/CNAV-2 and BeiDou B2a broadcast theirs apart from the clock, on their own
# cadence, and a single-frequency fix without one is off by about a metre rather than
# waiting on an interval the ICDs do not bound.
group_delay(decoder, signal) = something(get_group_delay(decoder, signal), 0.0)

# The time `t` corrected by the satellite clock: the polynomial, the relativistic term
# and the ranging signal's `group_delay`.
function correct_clock(ephemeris::BroadcastEphemeris, group_delay, t)
    # Unfolded, a week crossover puts ~a_f1·604800 s (kilometres) into the polynomial.
    Δt_from_reference = fold_week_crossover(t - ephemeris.t_0c)
    Δt =
        ephemeris.a_f0 + ephemeris.a_f1 * Δt_from_reference +
        ephemeris.a_f2 * Δt_from_reference^2 + calc_relativistic_correction(ephemeris, t)
    t - (Δt - group_delay)
end

"""
    calc_satellite_clock_drift(ephemeris::BroadcastEphemeris, t) -> Float64

Rate of the satellite clock correction (s/s) of GNSSDecoder's `BroadcastEphemeris` at
`t`: the derivative `a_f1 + 2·a_f2·(t − t_0c)` of the clock polynomial. The `a_f2` term
reaches ~4e-9 s/s (≈ 1.3 m/s) at the largest `a_f2` the ICDs allow. The rate of the
relativistic term, at most ~1 mm/s, is not modelled.
"""
calc_satellite_clock_drift(ephemeris::BroadcastEphemeris, t) =
    ephemeris.a_f1 + 2 * ephemeris.a_f2 * fold_week_crossover(t - ephemeris.t_0c)

"""
    calc_transmit_time(observation::SignalObservation) -> Float64

The satellite's transmit time as a seconds-of-week count on its own system's scale: the
decoder's time of week plus the bit and code-phase fractions, corrected
by the clock polynomial, the relativistic term and the ranging signal's group delay
(GNSSDecoder's `get_broadcast_ephemeris` and `get_group_delay`; a group delay not yet
decoded in full counts as zero, a metre or so on one signal). Every ephemeris and clock
evaluation takes it unconverted (see [`calc_pseudorange`](@ref)). The decoder must be
complete for positioning.
"""
calc_transmit_time(observation::SignalObservation) = correct_clock(
    something(get_broadcast_ephemeris(observation.decoder)),
    group_delay(observation.decoder, observation.signal),
    calc_uncorrected_transmit_time(observation),
)

"""
    calc_pseudorange(reference_time, transmit_time, correction = 0.0) -> Float64

The pseudorange (m) of a satellite that sent `transmit_time` (s, a time of week on its own
count) against `reference_time` (s, a time of week on the reference count): how far the
transmit time, moved onto the reference count by `correction`, trails the reference time,
folded across a week crossover (GNSSSignals' `fold_week_crossover`) and scaled by
[`SPEED_OF_LIGHT`](@ref).

`correction` is the seconds between the two counts, GNSSSignals'
`get_time_system_offset(own_system, reference_system)`: `14` from BeiDou Time onto GPS
Time, `0` between systems that count alike. It moves the pseudorange,
not the transmit time: the satellite is propagated from its transmit time against the
message's own `t_0e`, on the broadcasting system's scale, so shifting the transmit time
would move the 14 s into the ephemeris, about 55 km of along-track error at BeiDou MEO
velocities. A solve corrects toward its own reference system, whose count also dates its
epoch (`calc_pvt` toward the one of [`select_reference_system`](@ref)).

A crossover can fall between the two times: within the spread of transmit times, or, in a
mixed solve, between BeiDou times on the GPS count (`SOW + 14`, past 604800 for the first
14 s of a GPS week) and GPS times already wrapped. `reference_time` need not be a receive
time: a common one cancels into the receiver clock biases.
"""
calc_pseudorange(reference_time, transmit_time, correction = 0.0) =
    fold_week_crossover(reference_time - (correction + transmit_time)) * SPEED_OF_LIGHT
