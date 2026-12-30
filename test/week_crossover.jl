# The fix across a week crossover. The time of week restarts with the first message of the
# new week, but the week number only arrives with the next message that carries it, so a
# decoder can hold the time of the new week next to the number of the old one. The reported
# time must run on through that, whichever of the two each satellite has decoded.
#
# BeiDou's week starts 14 s after the GPS and Galileo ones, so in a mixed solve the systems
# are in different weeks in between.

# `state`, moved in time by `shift` seconds (from the week `WN` counts, so a shift may reach
# into the next one). The orbit is moved along: the reference epochs shift with the time,
# and the node, whose longitude is given at the start of the week, follows the Earth's
# rotation (at the rate the satellite's system fixes), so the satellite stands where the
# recorded one does.
#
# The week number was decoded `WN_age` seconds before the message that gave the time of
# week, and is the one that was broadcast then.
function shifted_state(state, shift, WN_age)
    decoder = state.decoder
    data = shifted_data(decoder.data, ephemeris(decoder).Ω_dot_e, shift, WN_age)
    SignalObservation(;
        decoder = GNSSDecoder.GNSSDecoderState(decoder; raw_data = data, data),
        signal = state.signal,
        code_phase = state.code_phase,
        carrier_doppler = state.carrier_doppler,
    )
end

in_week(t) = mod(t, GNSSSignals.SECONDS_PER_WEEK)
shifted_node(Ω_0, Ω_dot_e, t_0e, shift) =
    Ω_0 + Ω_dot_e * (in_week(t_0e + shift) - t_0e)

# The time of week and the week number with the time of week it belongs to, for a week
# number broadcast at `WN_time`, both counted from the start of the recorded week.
shifted_time(data, TOW, WN_time) = (;
    TOW = in_week(TOW),
    WN = data.WN + fld(WN_time, GNSSSignals.SECONDS_PER_WEEK),
    time_of_week_at_last_WN = in_week(WN_time),
)

# An LNAV `TOW` is the start of the *next* subframe, 6 s after the one that broadcast it.
shifted_data(data::GNSSDecoder.GPSLNAVData, Ω_dot_e, shift, WN_age) = GNSSDecoder.GPSLNAVData(
    data;
    shifted_time(data, data.TOW + shift, data.TOW + shift - 6 - WN_age)...,
    t_oe = in_week(data.t_oe + shift),
    t_oc = in_week(data.t_oc + shift),
    Ω_0 = shifted_node(data.Ω_0, Ω_dot_e, data.t_oe, shift),
)

shifted_data(data::GNSSDecoder.GalileoINAVData, Ω_dot_e, shift, WN_age) =
    GNSSDecoder.GalileoINAVData(
        data;
        shifted_time(data, data.TOW + shift, data.TOW + shift - WN_age)...,
        t_0e = in_week(data.t_0e + shift),
        t_0c = in_week(data.t_0c + shift),
        Ω_0 = shifted_node(data.Ω_0, Ω_dot_e, data.t_0e, shift),
    )

shifted_data(data::GNSSDecoder.BeiDouDNAVData, Ω_dot_e, shift, WN_age) =
    GNSSDecoder.BeiDouDNAVData(
        data;
        SOW = in_week(data.SOW + shift),
        WN = data.WN + fld(data.SOW + shift - WN_age, GNSSSignals.SECONDS_PER_WEEK),
        time_of_week_at_last_WN = in_week(data.SOW + shift - WN_age),
        t_oe = in_week(data.t_oe + shift),
        t_oc = in_week(data.t_oc + shift),
        Ω_0 = shifted_node(data.Ω_0, Ω_dot_e, data.t_oe, shift),
    )

# BeiDou B1I satellites as the receiver of the recorded GPS epoch would have seen them: at
# the position and time of `gps_pvt`. Their `SOW`, 132756, is 12 s behind the GPS `TOW`.
function beidou_b1i_states(gps_pvt)
    t_rx = get_time_of_week(BDT(), gps_pvt.time)
    map(enumerate(galileo_e1b_states(0.0Hz))) do (i, state)
        decoder = dnav_decoder(state; prn = 20 + i, WN = 2160 - 1356, SOW = 132756)
        ranging_state(decoder, BeiDouB1I(), gps_pvt.position, t_rx)
    end
end

@testset "PVT across a week crossover" begin
    # Without the ionosphere, whose delay follows the time of day the shift changes.
    kwargs = (; approximate_year = 2021, enable_ionospheric_correction = false,
        enable_tropospheric_correction = false)
    gps = gps_l1_states(0.0Hz)
    galileo = galileo_e1b_states(0.0Hz)
    beidou = beidou_b1i_states(solved_pvt(collection_of(gps); kwargs...))

    # The GPS `TOW`, 132768, is put from 18 s before the GPS crossover to 30 s after it, in
    # whole LNAV subframes. The satellites transmitted ~7 s after it, so at -6 s the stamp is
    # the old week's and the time counted from it runs past the week's end. From there to
    # 6 s, GPS is in the new week and BeiDou still in the old one.
    to_crossover = GNSSSignals.SECONDS_PER_WEEK - 132768
    # The age of each satellite's week number, by its place in the collection: just
    # decoded, 24 s old (GPS and D1 repeat it every 30 s), and satellites that disagree,
    # with either kind first and so dating the solution.
    WN_ages = (
        fresh = i -> 0,
        lagging = i -> 24,
        fresh_first = i -> isodd(i) ? 0 : 24,
        lagging_first = i -> isodd(i) ? 24 : 0,
    )

    # The system with the most satellites dates the solution, the first one if they tie: of
    # five GPS and five BeiDou satellites, the order decides.
    @testset "$name" for (name, recorded, reference_system) in (
        ("GPS L1 C/A", (gps,), GPST()),
        ("Galileo E1B", (galileo,), GST()),
        ("BeiDou B1I", (beidou,), BDT()),
        ("GPS L1 C/A + Galileo E1B", (gps, galileo), GPST()),
        ("GPS L1 C/A + BeiDou B1I", (gps[1:5], beidou), GPST()),
        ("BeiDou B1I + GPS L1 C/A", (beidou, gps[1:5]), BDT()),
    )
        reference = solved_pvt(map(collection_of, recorded); kwargs...)
        @test reference.reference_system == reference_system

        @testset "TOW $TOW s from the crossover, week number $age" for TOW in -18:6:30,
            (age, WN_age) in pairs(WN_ages)

            shift = to_crossover + TOW
            observations = map(recorded) do states
                collection_of([
                    shifted_state(state, shift, WN_age(i)) for
                    (i, state) in enumerate(states)
                ])
            end
            pvt = solved_pvt(observations; kwargs...)
            # One instant, whichever week number the reference satellite holds.
            @test pvt.time - reference.time ≈ shift atol = 1e-8
            # The geometry is the recorded one, up to the resolution of the shifted seconds
            # of week in Float64 (~1e-10 s, ~3 cm of range).
            @test norm(pvt.position - reference.position) < 0.2
            @test norm(pvt.velocity - reference.velocity) < 1e-3
        end
    end
end
