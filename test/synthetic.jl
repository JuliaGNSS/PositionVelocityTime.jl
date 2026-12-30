# Synthetic observations, for the constellations and epochs `fixtures.jl` has no recording
# of: a BeiDou decoder built from a recorded Galileo ephemeris, and the observables a
# receiver at a known position would have of a decoder's satellite.

"A BeiDou D1 (B1I/B3I) decoder carrying `state`'s Galileo Keplerian ephemeris."
function dnav_decoder(state; prn = state.decoder.prn, T_GD1 = -2.9e-9, extra...)
    d = state.decoder.data
    data = GNSSDecoder.BeiDouDNAVData(;
        SOW = Int64(d.TOW),
        WN = 800,
        SatH1 = false,
        AODC = Int64(1),
        URAI = Int64(2),
        AODE = Int64(3),
        t_oc = Int64(d.t_0c),
        a_0 = d.a_f0,
        a_1 = d.a_f1,
        a_2 = d.a_f2,
        T_GD1 = T_GD1,
        T_GD2 = 3.7e-9,
        t_oe = Int64(d.t_0e),
        sqrt_A = d.sqrt_A,
        e = d.e,
        ω = d.ω,
        Δn = d.Δn,
        M_0 = d.M_0,
        Ω_0 = d.Ω_0,
        Ω_dot = d.Ω_dot,
        i_0 = d.i_0,
        IDOT = d.i_dot,
        C_uc = d.C_uc,
        C_us = d.C_us,
        C_rc = d.C_rc,
        C_rs = d.C_rs,
        C_ic = d.C_ic,
        C_is = d.C_is,
        extra...,
    )
    GNSSDecoder.GNSSDecoderState(
        GNSSDecoder.BeiDouB1IDecoderState(prn);
        data = data,
        raw_data = data,
    )
end

"Set a decoder's bit count and code phase so its corrected transmit time is `t_tx`."
function observables_for(decoder, system, t_tx)
    # Undo the clock correction to recover the uncorrected time the decoder must
    # report. The correction changes by ~1e-12 s over its own size, so a couple of
    # fixed-point steps converge to well below numerical noise.
    t_uncorrected = t_tx
    for _ = 1:4
        t_uncorrected +=
            t_tx - PositionVelocityTime.correct_clock(ephemeris(decoder), GNSSDecoder.get_group_delay(decoder, system), t_uncorrected)
    end
    bit_rate = Float64(GNSSSignals.get_bit_rate(decoder) / Hz)
    chip_rate = Float64(GNSSSignals.get_chip_rate(system) / Hz)
    elapsed = t_uncorrected - GNSSDecoder.get_broadcast_time_of_week(decoder)
    num_bits = floor(Int, elapsed * bit_rate)
    code_phase = (elapsed - num_bits / bit_rate) * chip_rate
    (num_bits, code_phase)
end

"A `SignalObservation` whose observables place the receiver at `user` at time `t_rx`."
function ranging_state(decoder, system, user, t_rx)
    # Solve the light-time equation against the *same* range model the solver
    # uses, which rotates the satellite into the ECEF frame of the reception
    # instant (`predict_pseudoranges!`). Omitting that Sagnac term would leave a ±30 m
    # per-satellite inconsistency and the recovered position tens of metres out —
    # a synthesis error that looks exactly like a decoder bug.
    t_tx = t_rx - 0.075                      # ~one light-time as a seed
    for _ = 1:6
        position = PositionVelocityTime.calc_satellite_position_and_velocity(ephemeris(decoder), t_tx).position
        rotated = PositionVelocityTime.satellite_position_at_reception(user, position)
        t_tx = t_rx - norm(rotated - user) / PositionVelocityTime.SPEED_OF_LIGHT
    end
    num_bits, code_phase = observables_for(decoder, system, t_tx)
    SignalObservation(;
        decoder = GNSSDecoder.GNSSDecoderState(
            decoder; num_bits_since_time_reference = num_bits),
        signal = system,
        code_phase = code_phase,
        carrier_doppler = 0.0Hz,
    )
end
