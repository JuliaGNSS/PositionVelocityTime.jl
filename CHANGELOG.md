# Changelog

# [8.0.0](https://github.com/JuliaGNSS/PositionVelocityTime.jl/compare/v7.1.0...v8.0.0) (2026-11-30)


* feat!: build on GNSSDecoder 6 and GNSSSignals 5 ([2b8bbaf](https://github.com/JuliaGNSS/PositionVelocityTime.jl/commit/2b8bbaf3009206ee762b5a8db83828b60ed89463))
* feat!: export DOP and SupportedTimeSystem, and keep the API to what is used ([8816aa0](https://github.com/JuliaGNSS/PositionVelocityTime.jl/commit/8816aa0b32344691433cf9a58f25b1bb3f5cd2c4))
* feat!: expose observation preparation and the measurement model to external estimators ([12d5938](https://github.com/JuliaGNSS/PositionVelocityTime.jl/commit/12d59385c82d9f07fc15caa89b58de6748e69ec5))
* feat!: replace get_sat_enu with calc_elevation_and_azimuth ([aef69b0](https://github.com/JuliaGNSS/PositionVelocityTime.jl/commit/aef69b0f1ff1ddf9d0424038da2fb5b0164b65a8))
* feat!: report the inter-system biases a solution took from a broadcast offset ([387a622](https://github.com/JuliaGNSS/PositionVelocityTime.jl/commit/387a622d248546d3ff813549b345cbddcf44fe2e))
* feat!: return explicit positioning outcomes ([03780fe](https://github.com/JuliaGNSS/PositionVelocityTime.jl/commit/03780fecd10e261f44e0b07d61d88a1af5e7510a))
* feat!: tie clocks with broadcast-offset constraints instead of a hub collapse ([2415815](https://github.com/JuliaGNSS/PositionVelocityTime.jl/commit/24158159111d9bb3bd18cac66e87804a357c4e5f))
* fix!: report GDOP as √(PDOP² + TDOP²) ([e85b6d7](https://github.com/JuliaGNSS/PositionVelocityTime.jl/commit/e85b6d76cd8bba4bf4996de7265e583c0468ce75))
* fix!: time the transmission by the code phase alone ([e79b8de](https://github.com/JuliaGNSS/PositionVelocityTime.jl/commit/e79b8deb39a59c592fadbcb348cd081a5745bde3))
* refactor!: accept concrete observation collections without group wrappers ([a6c29e7](https://github.com/JuliaGNSS/PositionVelocityTime.jl/commit/a6c29e79be324f7c8ed1415cb4f0bf0cdd2b956c))
* refactor!: drop PVTSolution.time_correction ([e6c0fc3](https://github.com/JuliaGNSS/PositionVelocityTime.jl/commit/e6c0fc3608fca3e488d0a7828cbbfce1ecdeeea4))
* refactor!: drop the field accessors and DocStringExtensions ([e0a58dc](https://github.com/JuliaGNSS/PositionVelocityTime.jl/commit/e0a58dc61fd0c2f93166c1efc31e22348d2b7bf3))
* refactor!: rename the functions ([8a13412](https://github.com/JuliaGNSS/PositionVelocityTime.jl/commit/8a13412fa8719dbf4c0a373387c8593b28dad547))
* refactor!: rename the types, their fields and the arguments ([f5322d6](https://github.com/JuliaGNSS/PositionVelocityTime.jl/commit/f5322d6f574a50a3873b7e216ce522f7024dca0a))
* refactor!: settle PVTSolution's and DOP's containers, units and field order ([c79db61](https://github.com/JuliaGNSS/PositionVelocityTime.jl/commit/c79db613f3183c7da29f657bc9c6964573c211bf))


### Bug Fixes

* date a fix across a week crossover in its reference observation's week ([3d32fb5](https://github.com/JuliaGNSS/PositionVelocityTime.jl/commit/3d32fb58083bc7efee4bd144b81a971617fda488))
* evaluate the harmonic-correction rates at the uncorrected argument of latitude ([74d66e1](https://github.com/JuliaGNSS/PositionVelocityTime.jl/commit/74d66e1b2eb1f269bac4e5b9e580ed6e63015e67))


### Features

* let select_reference_system keep the previous reference ([0de706a](https://github.com/JuliaGNSS/PositionVelocityTime.jl/commit/0de706a06726637387194db04cf52f5f2611c06f))


### Performance Improvements

* stop the position fit at a ~0.1 mm step ([a9187cd](https://github.com/JuliaGNSS/PositionVelocityTime.jl/commit/a9187cd4d911e5c23bef1955f52663261dceb731))


### BREAKING CHANGES

* DOP.GDOP no longer includes the clock columns of the other
systems or the inter-frequency biases; it equals hypot(PDOP, TDOP).

Co-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>
* prepare_observations(!) return the NamedTuples
(; prepared, ionospheric_model, inter_system_time_offsets) and
(; ionospheric_model, inter_system_time_offsets), and
prepare_observation_rows! is removed: prepare_observations! is the
allocation-free pass. select_ionospheric_correction is removed;
use prepare_observations(observations).ionospheric_model.parameters.
A duplicate (signal_id, PRN) pair throws an ArgumentError from the preparation,
in place of the solve's Dictionaries.IndexError.

Co-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>
Co-authored-by: Codex <noreply@openai.com>
* calc_pvt and calc_pvt! return (; status, solution). Use
result.solution as a new epoch fix only when result.status is
PositionVelocityTime.solved; on failure result.solution is the prev_pvt
passed in.

Co-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>
Co-authored-by: Codex <noreply@openai.com>
* SignalGroup and signal_groups are removed. Pass
a concrete-typed observation vector or Dictionary directly, or a tuple or
NamedTuple of those collections. Empty collections must retain their concrete
element type.

Co-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>
Co-authored-by: Codex <noreply@openai.com>
* SignalObservation has no carrier_phase field or keyword any
more; drop the argument. Transmit times and fixes move by up to half a
carrier wavelength of range per satellite.

Co-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>
* time_system_index(systems, system), unique_time_systems and
SignalGroups are removed; use findfirst(==(system), systems), a decided
BiasLayout's clock_systems, and a NamedTuple of SignalGroups.
EARTH_ROTATION_RATE, saastamoinen_zenith_delays, niell_mapping_functions,
klobuchar_group_delay, beidou_klobuchar_group_delay and estimate_velocity(!) are
no longer part of the API.

Co-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>
* PVTSolution gains the field
applied_broadcast_inter_system_biases after inter_system_biases, so its
positional constructor takes one more argument there; the keyword constructor
defaults it to empty.

Co-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>
* PVTSolution and DOP change shape.
- PVTSolution.inter_system_biases is a Dictionary{SupportedTimeSystem,typeof(1.0m)}
  and inter_frequency_biases a Dictionary{Symbol,InterFrequencyBias}, instead of
  Dicts. Indexing, get and haskey are unchanged; iterating yields the values
  (use pairs for key–value pairs), and an entry is added with set! or insert!.
- PVTSolution.relative_clock_drift (s/s, Float64) is replaced by clock_drift
  (typeof(1.0m/s)); the old value is ustrip(m / s, pvt.clock_drift) /
  SPEED_OF_LIGHT.
- ObservationResiduals.transmit_time is a typeof(1.0s); ustrip(s, …) gives the old
  value.
- calc_dop(!) returns NaN in every field for a rank-deficient geometry, instead
  of -1; test it with isnan.
- The positional constructors take their fields in the new order:
  DOP(GDOP, PDOP, HDOP, VDOP, TDOP) and PVTSolution(position, velocity,
  course_over_ground, time, clock_drift, reference_system,
  inter_system_biases, inter_frequency_biases, dop, observations). Keyword
  construction and field access are unchanged.

Co-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>
* PVTSolution has no time_correction field or keyword; use
`time` for the epoch.

Co-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>
* the measurement-model surface changes.
- BiasLayout is a mutable struct that decide_bias_layout! fills in place;
  BiasLayoutWorkspace and bias_layout are removed. It has no hub_system or
  hub_rows, and gains the clock constraints, a clock group per satellite and
  num_clock_groups. Its bias_columns field is removed: fit_bias_columns(layout)
  and dop_bias_columns(layout) give its BiasColumns.
- BiasColumns gains a constraints field: ClockConstraint rows, each a known
  difference between two clock columns, appended after the satellites in
  predict_pseudoranges!, calc_design_matrix! and estimate_position.
  estimate_position throws an ArgumentError when the pseudoranges lack them.
- calc_hub_range_offsets is removed, and CANDIDATE_HUB_SYSTEMS is renamed
  SUPPORTED_TIME_SYSTEMS.
- ifb_layout! is no longer part of the API; use decide_bias_layout!.
- select_reference_system takes the decided BiasLayout instead of the
  observations, and reads the satellite counts the decision already made.
- PVTSolution.reference_system is the system with the most distinct
  satellites, also in epochs that use a broadcast offset.

Co-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>
* PositionVelocityTime requires GNSSDecoder 6 and GNSSSignals 5.
- get_week is removed; use GNSSDecoder's get_broadcast_week, which returns
  nothing for a decoder without a week.
- KlobucharParams, BeiDouKlobucharParams, NTCMGParams and BDGIMParams are
  replaced by GNSSDecoder's KlobucharParameters, BeiDouKlobucharParameters,
  NeQuickGParameters and BDGIMParameters, and klobuchar_params, ntcm_g_params
  and bdgim_params by its get_klobuchar_parameters, get_nequick_g_parameters
  and get_bdgim_parameters.
- ionospheric_delay takes the TAI epoch in place of the time of week, and
  predict_atmospheric_delays(!) the epoch in place of the time of week and the
  day of year; predict_atmospheric_delays takes an IonosphericModel.
- calc_satellite_position_and_velocity(decoder, t) and
  calc_satellite_clock_drift(decoder, t) take GNSSDecoder's BroadcastEphemeris,
  get_broadcast_ephemeris(decoder), in place of the decoder.
- BroadcastTimeOffset, calc_steering_offset and time_offset_available are
  removed, and with them PreparedObservation's time_offsets: the epoch's
  offsets are a BroadcastInterSystemTimeOffsets, read with
  broadcast_inter_system_time_offset(offsets, own, target), which returns
  nothing where none is broadcast. broadcast_inter_system_bias takes
  (offsets, system, target).
- prepare_observations(!) returns (prepared, ionospheric_parameters,
  inter_system_time_offsets), and prepare_observation_rows! the NamedTuple
  (; ionospheric_model, inter_system_time_offsets). decide_bias_layout(!) and
  calc_hub_range_offsets take the BroadcastInterSystemTimeOffsets as a further
  argument.
- time_scale_offset_to_gpst and calc_time_scale_offsets are removed; GNSSSignals'
  get_time_system_offset(from, to) relates two systems' counts.
- system_start_epoch is removed; use get_week_start_epoch(system, 0).
  PreparedObservation loses count_offset_to_gpst, system_start_time and
  system_start_epoch.
- fold_week_crossover is removed; use GNSSSignals.fold_week_crossover.
- day_of_year is removed; the tropospheric day of year of a TAI epoch is
  dayofyear(DateTime(epoch)).
- TAITime is GNSSSignals', which exports it: PositionVelocityTime no longer
  does, and TAITimes and the package's AstroTime extension are removed.

Co-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>
Co-authored-by: Codex <noreply@openai.com>
* the accessors are removed.
- get_sat_info is removed; use get(pvt.observations, (signal, prn), nothing).
- get_sat_position and get_sat_velocity are removed; read .position and
  .velocity.
- calc_satellite_position is removed; use
  calc_satellite_position_and_velocity(…).position.

Co-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>
Co-authored-by: Codex <noreply@openai.com>
* get_sat_enu is replaced by calc_elevation_and_azimuth, which
returns (elevation, azimuth) in radians, the azimuth clockwise from North and
wrapped to [0, 2π), instead of a Spherical.

Co-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>
Co-authored-by: Codex <noreply@openai.com>
* functions and the bias layout's fields are renamed.
- get_LLA is renamed get_lla.
- user_position(!) is renamed estimate_position(!), and
  calc_user_velocity_and_clock_drift(!) estimate_velocity(!).
- calc_corrected_time is renamed calc_transmit_time, and calc_uncorrected_time
  calc_uncorrected_transmit_time.
- calc_ρ_hat! is renamed predict_pseudoranges!, calc_H(!)
  calc_design_matrix(!), calc_DOP(!) calc_dop(!), and calc_Avv!
  calc_pseudorange_curvature!.
- select_primary_system is renamed select_reference_system, and
  inter_system_bias broadcast_inter_system_bias.
- num_lsq_params is renamed num_parameters, and band_ifb_layout(!)
  ifb_layout(!).
- collect_measurements(!) is renamed prepare_observations(!), and
  collect_measurement_rows! prepare_observation_rows!.
- BiasColumns.ifb_indices and the bias layout's ifb_indices are renamed
  ifb_columns, as is the first value ifb_layout returns, BiasColumns.num_ifb num_ifbs, and clock_bias_indices
  clock_columns.

Co-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>
Co-authored-by: Codex <noreply@openai.com>
* types, their fields and a keyword are renamed.
- SatelliteState is renamed SignalObservation, and its field and keyword
  system signal.
- SatelliteMeasurement is renamed PreparedObservation, its time
  transmit_time and its clock_drift satellite_clock_drift.
- SatInfo is renamed ObservationResiduals, and its time transmit_time;
  PVTSolution.sats is renamed observations.
- InterFrequencyBias.reference is renamed reference_band.
- IonosphericModel's field correction is renamed parameters.
- tropospheric_delay's keyword humidity is renamed relative_humidity.

Co-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>
Co-authored-by: Codex <noreply@openai.com>

# [7.1.0](https://github.com/JuliaGNSS/PositionVelocityTime.jl/compare/v7.0.0...v7.1.0) (2026-10-22)


### Bug Fixes

* seed each clock column from its own system on a warm start ([717ec41](https://github.com/JuliaGNSS/PositionVelocityTime.jl/commit/717ec411e7631942adc436d6e684fbf45703a629))


### Features

* share the primary-system rule and inter_system_bias ([9741c76](https://github.com/JuliaGNSS/PositionVelocityTime.jl/commit/9741c76f0e2ee65cdda2fa4ac7d9150734720da4))

# [7.0.0](https://github.com/JuliaGNSS/PositionVelocityTime.jl/compare/v6.2.0...v7.0.0) (2026-10-16)


* feat(velocity)!: share the pseudorange-rate model as calc_pseudorange_rate and fit it in one step ([f88accd](https://github.com/JuliaGNSS/PositionVelocityTime.jl/commit/f88accdb237dffe170ca42163b2f1b4937da83cc))
* fix(velocity)!: model the range rate as the derivative of the Earth-rotation-corrected pseudorange ([72524e9](https://github.com/JuliaGNSS/PositionVelocityTime.jl/commit/72524e9aebd01c2cb1128093062a1cef28228eab))
* refactor!: share the Earth-rotation correction, rank-check the velocity solve, spell pseudoranges ([8fee0a4](https://github.com/JuliaGNSS/PositionVelocityTime.jl/commit/8fee0a4e6bfbf6f9113ea7590210f99a62d7008f))


### BREAKING CHANGES

* `calc_line_of_sight` is no longer part of the documented API; use `calc_range_rate` for the range-rate model, or the negated position columns of `calc_H`/`calc_H!` for the line of sight. The undocumented `rotate_by_earth_rotation` is removed. `calc_user_velocity_and_clock_drift[!]` return `NaN` for the state and every residual, instead of throwing, when the velocity design is not of full rank to within the tolerance `calc_DOP` applies.

Co-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>
* `calc_user_velocity_and_clock_drift!` takes a design-row scratch vector (`Vector{SVector{4,Float64}}`) and the solved user position in place of the position design `H`, and an optional start state, `calc_user_velocity_and_clock_drift!(rate_residuals, design, measurements, user_pos, start = zero(SVector{4,Float64}))`. `calc_user_velocity_and_clock_drift(measurements, user_pos, start = zero(SVector{4,Float64}))` likewise takes the user position in place of `H`. The design comes from the pseudorange-rate model, `calc_pseudorange_rate`, which the solve fits in one Gauss-Newton step.

Co-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>
* `calc_user_velocity_and_clock_drift[!]` take the solved user position (ECEF, m) as a last argument, after `H`: `calc_user_velocity_and_clock_drift!(rate_residuals, measurements, H, user_pos)`. The range-rate model needs it for the travel time, its rate and the Earth-rotation-corrected satellite.

Co-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>

# [6.2.0](https://github.com/JuliaGNSS/PositionVelocityTime.jl/compare/v6.1.1...v6.2.0) (2026-10-16)


### Features

* copy a PVTSolution with Base.copy ([3147386](https://github.com/JuliaGNSS/PositionVelocityTime.jl/commit/3147386e3048ebd1f3e766cb8d88cf4be5c68659))

## [6.1.1](https://github.com/JuliaGNSS/PositionVelocityTime.jl/compare/v6.1.0...v6.1.1) (2026-10-06)


### Bug Fixes

* hand the Tracking glue to Tracking.jl, ending the dependency cycle ([f910173](https://github.com/JuliaGNSS/PositionVelocityTime.jl/commit/f9101731e86cbd815c0beb03e06406a690937995))
* support Tracking 9 ([6825698](https://github.com/JuliaGNSS/PositionVelocityTime.jl/commit/68256987c42b5c473b81b6b2ffe7d647095afa5f))

# [6.1.0](https://github.com/JuliaGNSS/PositionVelocityTime.jl/compare/v6.0.2...v6.1.0) (2026-09-30)


### Features

* collect the rows and empty a solution without allocating ([60ee59b](https://github.com/JuliaGNSS/PositionVelocityTime.jl/commit/60ee59b40d363fbee57ae36eb4c1d6c66a4de78a))

## [6.0.2](https://github.com/JuliaGNSS/PositionVelocityTime.jl/compare/v6.0.1...v6.0.2) (2026-09-30)


### Bug Fixes

* share the solver's time-scale offsets and NaN the missing broadcast offset ([3a0dc50](https://github.com/JuliaGNSS/PositionVelocityTime.jl/commit/3a0dc5054225aeeabe266957e11d70a81f8ebb05))

## [6.0.1](https://github.com/JuliaGNSS/PositionVelocityTime.jl/compare/v6.0.0...v6.0.1) (2026-09-29)


### Bug Fixes

* accept GNSSDecoder 5 ([a0f37f9](https://github.com/JuliaGNSS/PositionVelocityTime.jl/commit/a0f37f9247e1edf8a50eb0940cc09c49e1c66416))

# [6.0.0](https://github.com/JuliaGNSS/PositionVelocityTime.jl/compare/v5.4.0...v6.0.0) (2026-09-28)


* feat!: compile the PVT solve into a trimmed juliac executable ([6b820d6](https://github.com/JuliaGNSS/PositionVelocityTime.jl/commit/6b820d669dfd053e080f65e0af3756cee199e0eb))
* feat!: solve the PVT without allocating, into an explicit output ([f1dd2ab](https://github.com/JuliaGNSS/PositionVelocityTime.jl/commit/f1dd2ab9b7b21bcda0f6d3ae5576b1da8a2ea80d))
* feat!: take signal groups, and solve behind a flat-row barrier ([c06b5d7](https://github.com/JuliaGNSS/PositionVelocityTime.jl/commit/c06b5d77957acdb111c1841fd715e75fa9b08b2e))


### Bug Fixes

* refuse a duplicate (signal, PRN) pair before writing the solution ([506857d](https://github.com/JuliaGNSS/PositionVelocityTime.jl/commit/506857deab1041116864f12cf3031eb33cd2971d))
* refuse groups of bare state vectors with the migration directions ([7cc0811](https://github.com/JuliaGNSS/PositionVelocityTime.jl/commit/7cc0811c9a35e0c81284b29edaacad90db3bb0f5))


### Performance Improvements

* count distinct satellites without boxing a key per satellite ([49fb434](https://github.com/JuliaGNSS/PositionVelocityTime.jl/commit/49fb4347ad1eac2fcee00902fbe61b654e4a919a))


### BREAKING CHANGES

* `PVTSolution` is a mutable struct.

Co-Authored-By: Claude Opus 5.5 (1M context) <noreply@anthropic.com>
* `PVTSolution.time` is a `TAITime` rather than an AstroTime
`TAIEpoch`, and AstroTime is no longer loaded with the package —
`using AstroTime` and `TAIEpoch(pvt.time)` converts it. `PVTSolution`'s
`position` and `velocity` and `SatInfo.position` are `ECEF{Float64}`, and
`inter_system_biases` is keyed (and `reference_system` typed) by
`SupportedTimeSystem` rather than `GNSSSignals.TimeSystem`.

Co-Authored-By: Claude Opus 5.5 (1M context) <noreply@anthropic.com>
* `calc_pvt` takes signal groups, not a vector of
`SatelliteState`s. `calc_pvt(PositionVelocityTime.signal_groups(states))` is
the mechanical translation and the documented bridge, though it is
inference-blind by construction; a receiver that already keeps its satellites
per signal should name its groups instead. With Tracking loaded,
`signal_groups(track_state, decoders)` converts a whole `TrackState`.

The documented Measurement-Model Surface is re-specified on the flat row:
`decide_bias_layout`, `predict_atmospheric_delays`, `calc_hub_range_offsets`,
`calc_user_velocity_and_clock_drift`, `calc_time_scale_offsets` and
`select_ionospheric_correction` take measurements (or groups) rather than
satellite states plus parallel classification vectors; `ionospheric_delay`
takes a carrier frequency rather than a signal; `day_of_year` takes a system
start date; and `calc_steering_offset` takes a `BroadcastTimeOffset`
(`broadcast_time_offset(decoder, target)` builds one).

Co-Authored-By: Claude Opus 5 (1M context) <noreply@anthropic.com>

# [5.4.0](https://github.com/JuliaGNSS/PositionVelocityTime.jl/compare/v5.3.0...v5.4.0) (2026-09-05)


### Bug Fixes

* fold the week wrap out of the pseudorange differencing ([dac3b5f](https://github.com/JuliaGNSS/PositionVelocityTime.jl/commit/dac3b5f88d72978823bd33215a264647c56e1cdc)), closes [GNSSDecoder.jl#89](https://github.com/GNSSDecoder.jl/issues/89)
* survive week rollovers, spurious warm-start roots, and iono order ([9e48961](https://github.com/JuliaGNSS/PositionVelocityTime.jl/commit/9e489611b3631724402bc8c18089efa236790ceb))


### Features

* collapse scarce epochs onto any hub system, not just GPS Time ([edc8464](https://github.com/JuliaGNSS/PositionVelocityTime.jl/commit/edc8464b4ea9a1ee437d96657fcad5ad071b8ebd))
* implement BDGIM, the BDS-3 broadcast ionospheric model ([a77ec0b](https://github.com/JuliaGNSS/PositionVelocityTime.jl/commit/a77ec0bf991f46b8d9d71b3b9916b26bfba0023c))
* support the Galileo E5b/E6-B and BeiDou signals ([022b051](https://github.com/JuliaGNSS/PositionVelocityTime.jl/commit/022b0511c0be4748046fc88a4fce76e2dd99af18))

# [5.3.0](https://github.com/JuliaGNSS/PositionVelocityTime.jl/compare/v5.2.0...v5.3.0) (2026-09-03)


### Features

* precompile every navigation-data type the solver dispatches on ([d44c8f1](https://github.com/JuliaGNSS/PositionVelocityTime.jl/commit/d44c8f18f6ab11492f389cd829f466f7f21aa625))
* precompile the Galileo and mixed-constellation solves as well ([851a0b2](https://github.com/JuliaGNSS/PositionVelocityTime.jl/commit/851a0b21ac404427471731adef98cbe7649d6ada))
* precompile the PVT solve ([5d06f1c](https://github.com/JuliaGNSS/PositionVelocityTime.jl/commit/5d06f1c1e223e02834cf98bc7c6125a448ff9308)), closes [GNSSReceiver.jl#107](https://github.com/GNSSReceiver.jl/issues/107)

# [5.2.0](https://github.com/JuliaGNSS/PositionVelocityTime.jl/compare/v5.1.0...v5.2.0) (2026-08-20)


### Features

* support Tracking 8 ([9fc9e4f](https://github.com/JuliaGNSS/PositionVelocityTime.jl/commit/9fc9e4f1623fcb3f5258835dee78d20eb7492683)), closes [JuliaGNSS/Tracking.jl#229](https://github.com/JuliaGNSS/Tracking.jl/issues/229)

# [5.1.0](https://github.com/JuliaGNSS/PositionVelocityTime.jl/compare/v5.0.3...v5.1.0) (2026-08-18)


### Features

* support Tracking 7 ([91069f6](https://github.com/JuliaGNSS/PositionVelocityTime.jl/commit/91069f68fbe5e3f5b16216c1f3adce32c685641c)), closes [JuliaGNSS/Tracking.jl#223](https://github.com/JuliaGNSS/Tracking.jl/issues/223)

## [5.0.3](https://github.com/JuliaGNSS/PositionVelocityTime.jl/compare/v5.0.2...v5.0.3) (2026-08-06)


### Bug Fixes

* map the tropospheric delay with the Niell mapping functions ([4153e1c](https://github.com/JuliaGNSS/PositionVelocityTime.jl/commit/4153e1cddbeba9d8439ff5d638d6a862c59d787c)), closes [#62](https://github.com/JuliaGNSS/PositionVelocityTime.jl/issues/62)

## [5.0.2](https://github.com/JuliaGNSS/PositionVelocityTime.jl/compare/v5.0.1...v5.0.2) (2026-08-05)


### Bug Fixes

* report residuals as observed minus computed ([1bb2fe8](https://github.com/JuliaGNSS/PositionVelocityTime.jl/commit/1bb2fe8fe13e478f82f094abe6cd6b00cfb69646))

## [5.0.1](https://github.com/JuliaGNSS/PositionVelocityTime.jl/compare/v5.0.0...v5.0.1) (2026-08-05)


### Bug Fixes

* run the position solve to its optimum ([cc487ce](https://github.com/JuliaGNSS/PositionVelocityTime.jl/commit/cc487ce57641703e01f57faef428bebb02d7f3f1))

# [5.0.0](https://github.com/JuliaGNSS/PositionVelocityTime.jl/compare/v4.3.0...v5.0.0) (2026-08-05)


* feat!: report post-fit range-rate residuals per satellite ([65aba95](https://github.com/JuliaGNSS/PositionVelocityTime.jl/commit/65aba951deb6269289046f73c8e921f0bd5a25ab))


### BREAKING CHANGES

* `SatInfo` gains a `rate_residual` field, so the exported struct's
positional-constructor arity/order and field layout change. Keyword construction
and field access are unaffected; positional construction and reflection-based code
must be updated.

Co-Authored-By: Claude Opus 5 (1M context) <noreply@anthropic.com>

# [4.3.0](https://github.com/JuliaGNSS/PositionVelocityTime.jl/compare/v4.2.2...v4.3.0) (2026-08-05)


### Features

* support Tracking.jl v6 ([79f8a2a](https://github.com/JuliaGNSS/PositionVelocityTime.jl/commit/79f8a2ab52f5a5655d62bed3752a71920c96656c))

## [4.2.2](https://github.com/JuliaGNSS/PositionVelocityTime.jl/compare/v4.2.1...v4.2.2) (2026-08-04)


### Bug Fixes

* correct clock drift epoch, velocity singularity and carrier-phase unit ([81f785d](https://github.com/JuliaGNSS/PositionVelocityTime.jl/commit/81f785da09a99eb99514492515c7a78ba7748dd4)), closes [#41](https://github.com/JuliaGNSS/PositionVelocityTime.jl/issues/41) [#42](https://github.com/JuliaGNSS/PositionVelocityTime.jl/issues/42) [#59](https://github.com/JuliaGNSS/PositionVelocityTime.jl/issues/59) [#41](https://github.com/JuliaGNSS/PositionVelocityTime.jl/issues/41) [#42](https://github.com/JuliaGNSS/PositionVelocityTime.jl/issues/42) [#59](https://github.com/JuliaGNSS/PositionVelocityTime.jl/issues/59)

## [4.2.1](https://github.com/JuliaGNSS/PositionVelocityTime.jl/compare/v4.2.0...v4.2.1) (2026-08-04)


### Bug Fixes

* bound satellite elevation in tropospheric model ([678c429](https://github.com/JuliaGNSS/PositionVelocityTime.jl/commit/678c4294968eac2bf75498a652e907b78d6b52f2))

# [4.2.0](https://github.com/JuliaGNSS/PositionVelocityTime.jl/compare/v4.1.2...v4.2.0) (2026-08-03)


### Features

* support Tracking 5 ([010ffa3](https://github.com/JuliaGNSS/PositionVelocityTime.jl/commit/010ffa3cd097f1ec52d11dea6e82162008eae3a4))

## [4.1.2](https://github.com/JuliaGNSS/PositionVelocityTime.jl/compare/v4.1.1...v4.1.2) (2026-07-30)


### Bug Fixes

* skip unsolvable PVT epochs instead of throwing ([8af96c5](https://github.com/JuliaGNSS/PositionVelocityTime.jl/commit/8af96c516ff0bc4b339ec91a2c68d7b8e6c09626))

## [4.1.1](https://github.com/JuliaGNSS/PositionVelocityTime.jl/compare/v4.1.0...v4.1.1) (2026-07-29)


### Bug Fixes

* reject degenerate PVT geometries instead of throwing ([c83ff9a](https://github.com/JuliaGNSS/PositionVelocityTime.jl/commit/c83ff9a4a44af818d496127901123981533d29a8))

# [4.1.0](https://github.com/JuliaGNSS/PositionVelocityTime.jl/compare/v4.0.1...v4.1.0) (2026-07-26)


### Features

* support Tracking 4 ([d35afec](https://github.com/JuliaGNSS/PositionVelocityTime.jl/commit/d35afec))

## [4.0.1](https://github.com/JuliaGNSS/PositionVelocityTime.jl/compare/v4.0.0...v4.0.1) (2026-07-07)


### Bug Fixes

* gate PVT satellites on decoding completeness ([8fe32d4](https://github.com/JuliaGNSS/PositionVelocityTime.jl/commit/8fe32d4f29449896e916877be910901b212a659c))

# [4.0.0](https://github.com/JuliaGNSS/PositionVelocityTime.jl/compare/v3.1.0...v4.0.0) (2026-07-07)


* feat!: enrich PVT solution with IFB reference bands, units, and course over ground ([6a528ce](https://github.com/JuliaGNSS/PositionVelocityTime.jl/commit/6a528ce93978a5c6ab1b829ba3eec364188e1d70))


### BREAKING CHANGES

* `PVTSolution` gains a `course_over_ground` field, so the exported
struct's positional-constructor arity/order and field layout change. Several fields
are now Unitful quantities rather than bare `Float64` metres: `time_correction`, the
`inter_system_biases` values and `SatInfo.residual` are `typeof(1.0m)`. And
`inter_frequency_biases` is now `Dict{Symbol,InterFrequencyBias}` — read `.value`
(a `typeof(1.0m)`) and `.reference` (the anchor band) instead of a bare `Float64`.
Consumers doing arithmetic must handle the units (e.g. `ustrip(u"m", x)`), and
positional construction and reflection-based code must be updated. Reading via
keyword construction and the accessor fields is otherwise unaffected.

Co-Authored-By: Claude Opus 4.8 (1M context) <noreply@anthropic.com>

# [3.1.0](https://github.com/JuliaGNSS/PositionVelocityTime.jl/compare/v3.0.0...v3.1.0) (2026-07-06)


### Features

* support Tracking 3 ([984d893](https://github.com/JuliaGNSS/PositionVelocityTime.jl/commit/984d893))

# [3.0.0](https://github.com/JuliaGNSS/PositionVelocityTime.jl/compare/v2.2.0...v3.0.0) (2026-07-05)


* feat!: multi-GNSS PVT with GPS L2C/L5/L1C and Galileo E5a ([a968fff](https://github.com/JuliaGNSS/PositionVelocityTime.jl/commit/a968ffff38c41132bef208abbe50a7047d79204f))


### BREAKING CHANGES

* `PVTSolution.sats` is now a
`Dictionary{Tuple{Symbol,Int},SatInfo}` (was `Dict{Int,SatInfo}`); index it
with `get_sat_info(pvt, signal, prn)`. `SatInfo` gains a `residual` field and
`calc_DOP` takes the user position and primary clock index. The
`get_gdop`/`get_pdop`/`get_hdop`/`get_vdop`/`get_tdop` accessors are removed;
read DOP from the `dop` field instead (e.g. `pvt.dop.GDOP`).
`get_num_used_sats` is removed: with `sats` keyed by (signal, PRN),
`length(pvt.sats)` counts measurements, not satellites.
`get_frequency_offset` is removed: compute it inline as
`pvt.relative_clock_drift * base_frequency`.
`PVTSolution.reference_system` and the `inter_system_biases` keys are now
`GNSSSignals.TimeSystem` values (GPST()/GST()), not :GPS/:Galileo symbols.
Requires GNSSSignals 3.3 and GNSSDecoder 3.6.

Co-Authored-By: Claude Opus 4.8 (1M context) <noreply@anthropic.com>
Co-Authored-By: Claude Fable 5 <noreply@anthropic.com>

# [2.2.0](https://github.com/JuliaGNSS/PositionVelocityTime.jl/compare/v2.1.0...v2.2.0) (2026-06-23)


### Features

* support GNSSDecoder 2 ([da00512](https://github.com/JuliaGNSS/PositionVelocityTime.jl/commit/da00512909b0219e2575f94133b94924a786e6cf))

# [2.1.0](https://github.com/JuliaGNSS/PositionVelocityTime.jl/compare/v2.0.0...v2.1.0) (2026-06-22)


### Features

* ionospheric and tropospheric corrections in calc_pvt ([#38](https://github.com/JuliaGNSS/PositionVelocityTime.jl/issues/38)) ([c2a74e0](https://github.com/JuliaGNSS/PositionVelocityTime.jl/commit/c2a74e008d96fafedc247609cff8022119afd0eb))

# [2.0.0](https://github.com/JuliaGNSS/PositionVelocityTime.jl/compare/v1.0.6...v2.0.0) (2026-06-19)


* feat!: migrate to Tracking 2 (GNSSSignals 2, GNSSDecoder 1.3) ([b4bec52](https://github.com/JuliaGNSS/PositionVelocityTime.jl/commit/b4bec520b5680e57b91aaed737356f6322e215b1))


### Bug Fixes

* **benchmark:** pick GPS L1 type by GNSSSignals version ([57e5520](https://github.com/JuliaGNSS/PositionVelocityTime.jl/commit/57e552088bc572d8caca42728a043f3707b17738))
* **benchmark:** update fixtures for GNSSDecoder 1.3 / GNSSSignals 2 ([0387b36](https://github.com/JuliaGNSS/PositionVelocityTime.jl/commit/0387b3627a3f63f603cfdbdbaebc2e523d27a5fc))


### BREAKING CHANGES

* drops support for GNSSSignals 1 and Tracking 1; the core
API now requires the v2 ecosystem.

Co-Authored-By: Claude Opus 4.8 <noreply@anthropic.com>

## [1.0.6](https://github.com/JuliaGNSS/PositionVelocityTime.jl/compare/v1.0.5...v1.0.6) (2026-05-07)


### Bug Fixes

* resolve GPS L1 week-rollover ambiguity via approximate_year ([e7e2191](https://github.com/JuliaGNSS/PositionVelocityTime.jl/commit/e7e219128346626da70432b618ca4a86ef9914c6))

## [1.0.5](https://github.com/JuliaGNSS/PositionVelocityTime.jl/compare/v1.0.4...v1.0.5) (2026-05-07)


### Performance Improvements

* avoid materializing healthy_states via findall + view ([263801d](https://github.com/JuliaGNSS/PositionVelocityTime.jl/commit/263801d469c5f0e2207e46cdb989103899d53e00))

## [1.0.4](https://github.com/JuliaGNSS/PositionVelocityTime.jl/compare/v1.0.3...v1.0.4) (2026-05-07)


### Performance Improvements

* only apply geodesic acceleration on cold start (iszero prev_ξ) ([d73e3fa](https://github.com/JuliaGNSS/PositionVelocityTime.jl/commit/d73e3fad9f2eed486c34fb0797198b6931181793))
* use geodesic acceleration in LM solve for user_position ([ac14723](https://github.com/JuliaGNSS/PositionVelocityTime.jl/commit/ac14723e722a4ad66adcf5261bafc2c1fab94393))

## [1.0.3](https://github.com/JuliaGNSS/PositionVelocityTime.jl/compare/v1.0.2...v1.0.3) (2026-05-07)


### Performance Improvements

* use in-place LM model and Jacobian in user_position ([2c8fefe](https://github.com/JuliaGNSS/PositionVelocityTime.jl/commit/2c8fefe1c432314ae8c3e9481dfc553694fbc195))

## [1.0.2](https://github.com/JuliaGNSS/PositionVelocityTime.jl/compare/v1.0.1...v1.0.2) (2026-05-07)


### Performance Improvements

* stack-allocate calc_DOP and reuse times in velocity solve ([84d968c](https://github.com/JuliaGNSS/PositionVelocityTime.jl/commit/84d968c4d1060e96e85f4ceb6ecd62ca475023a5)), closes [#26](https://github.com/JuliaGNSS/PositionVelocityTime.jl/issues/26)

## [1.0.1](https://github.com/JuliaGNSS/PositionVelocityTime.jl/compare/v1.0.0...v1.0.1) (2026-05-07)


### Performance Improvements

* parameterize SatelliteState on decoder and system types ([1fc631f](https://github.com/JuliaGNSS/PositionVelocityTime.jl/commit/1fc631f3cbefe886a4893cff6b29961408f13a10))

# [0.3.0](https://github.com/JuliaGNSS/PositionVelocityTime.jl/compare/v0.2.2...v0.3.0) (2026-03-24)


### Features

* add docstrings, Documenter.jl docs, and Aqua.jl tests ([1c13f31](https://github.com/JuliaGNSS/PositionVelocityTime.jl/commit/1c13f31a8eae33db951bb8355a441867fb8451bf))
