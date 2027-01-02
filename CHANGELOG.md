<!--
SPDX-FileCopyrightText: © 2021 Michael Goerz <mail@michaelgoerz.net>

SPDX-License-Identifier: MIT OR CC0-1.0
-->

# Release Notes

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.0.0/),
and this project adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

Also see the [GitHub Releases](https://github.com/JuliaQuantumControl/QuantumPropagators.jl/releases).


## [Unreleased]

* Changed: `check_generator` now verifies the in-place evaluation of a generator: for an operator `op = evaluate(generator, …)` that supports in-place operations, `evaluate!(op, generator, …)` must return `op`, must update it to the value of `evaluate(generator, …)` with the same arguments, and must not change the value of `generator` or of another operator obtained from `evaluate(generator, …)`. Before, `check_generator` only verified that `evaluate!` did not throw an error. A custom generator that fails the new checks must be fixed, since propagators rely on these properties, e.g., when they propagate several states for the same generator. The documentation of `evaluate`, `evaluate!`, `supports_inplace`, `check_generator`, `check_amplitude`, and `check_control` now states these requirements, as well as the requirement (which cannot be verified) that evaluating an object has no side effects, so that several threads can evaluate the same generator at the same time
* Fixed: `check_generator` did not verify that `evaluate(generator, tlist, n; vals_dict)` returns a valid operator, and threw an error instead of returning `false` if `evaluate(generator, tlist, n)` or `evaluate(generator, t)` threw an error [[#147]]
* Fixed: `evaluate(generator::Generator, args...)` is type-stable when the amplitudes have a concrete type, which makes it more than 10 times faster, with no allocations beyond the resulting `Operator`. Real and complex coefficients are still promoted to a common type [[#152]]
* Fixed: The not-in-place time-continuous propagation with `method = OrdinaryDiffEq` (e.g., for states that are `SVector`s) evaluates the generator without type instabilities [[#152]]
* Fixed: `evaluate!(op, generator, tlist, n)`, which piecewise-constant propagators call at every time step, allocated on every call (80 bytes for a static matrix, about 300 bytes for a `Generator`). All built-in `evaluate` and `evaluate!` methods now specialize on their positional arguments, so the in-place evaluation of the built-in generator types does not allocate [[#153]]
* Fixed: Propagation with `method=Cheby` could silently lose precision for a control that changes strongly from one interval of the time grid to the next, e.g., a pulse with random values. The default `control_ranges` were the extrema of the control on the points of `tlist`, where the values of neighboring intervals are averaged, so the spectral range could be too small. They are now the extrema of the values that are actually propagated, including the values in `parameters`, if given [[#154], [#157]]
* Fixed: `init_prop` for the piecewise-constant propagators evaluates each control only once on the time grid, instead of two times, or three times for `method=Cheby` [[#154], [#157]]
* Fixed: The piecewise-constant propagators (`Cheby`, `Newton`, `ExpProp`, `ExponentialUtilities`) built a new dict with the values of the controls in every time step, which dominated the runtime for small systems. They now look up the values without allocating memory. For a three-level system with static operators and two controls, a time step with `method=Cheby` is about 9 times faster [[#154], [#158]]
* Fixed: Propagation with `method=OrdinaryDiffEq` and `pwc=true` missed the requested tolerance for solvers that reuse derivatives from the previous step (FSAL methods, like the default `Tsit5`, and multistep methods like `VCABM`). The first stage of every interval of the time grid used the control values of the previous interval. This also applied to the first step after `set_t!`, for `pwc=false`, and, with older versions of `OrdinaryDiffEq`, to the first step after `set_state!` if that is the first step of the propagation. The correct propagation takes one or two more evaluations of the right-hand side per interval, depending on the version of `OrdinaryDiffEq` [[#143], [#144], [#160]]
* Fixed: With `method=OrdinaryDiffEq`, mutating `propagator.state` and then calling `set_state!(propagator, propagator.state)` had no effect before the first step of the propagation [[#160]]


## [v0.10.0] — 2026-11-27

* Added: Documentation page "Time-Dependent Controls" that explains how controls are tuned as functions (Krotov, GRAPE) or through control parameters, and defines *parameter blocks* and the requirements on them [[#148], [#150]]
* Added: `QuantumPropagators.Controls.combine_parameters(parameters...)` (public, but not exported), which combines the parameters of several objects, dropping repeated blocks. A custom generator type that holds parameter blocks in its own fields should implement `get_parameters` with `combine_parameters`, see the new how-to "How to implement a generator with its own parameters" [[#148], [#150]]
* Added: `StaticParameter(parameters, i=1)`, a `ParameterizedFunction` that returns the element `i` of `parameters` for any time `t`, for tunable parameters of the drift or of a dissipator [[#148], [#150]]
* Changed: `get_parameters` now always returns a `RecursiveArrayTools.ArrayPartition` of the parameter blocks, also for an object with a single block or none. Previously, it returned the block itself if there was exactly one (e.g., for a `ParameterizedFunction`, the `parameters` field), and `Float64[]` if there was none. Repeated calls now return identical (`===`) results. This is a breaking change: code that relied on the block, e.g., on the named fields of a `ComponentVector`, must access the block through the control that holds it (`control.parameters`), or as an element of the tuple `get_parameters(object).x` [[#148], [#150]]
* Changed: `get_parameters` for an object with several parameter blocks now always returns a flat `ArrayPartition` of the blocks, also when a component (e.g., a generator in a list of generators) already had an `ArrayPartition` as its parameters [[#148], [#150]]
* Changed: RecursiveArrayTools is now a dependency of QuantumPropagators. Previously, `get_parameters` required it to be loaded to combine several parameter blocks, and otherwise logged an error and returned `nothing` [[#148], [#150]]
* Changed: `get_parameters` now throws an `ArgumentError` if two parameter blocks may share memory, e.g., for two overlapping views of the same array, or two `ComponentVector`s over the same data. Such parameters made gradient-based optimization silently wrong [[#148], [#150]]
* Changed: `check_parameterized` now verifies that `get_parameters` returns an `ArrayPartition`, identical (`===`) in repeated calls, and the requirements on parameter blocks: every block must be a vector of `Float64` with one-based indexing, the `parameters` field of a `ParameterizedFunction` (the object or any of its controls) must not be an `ArrayPartition`, and writing the values `1:N` into the parameters element by element must mutate the blocks, which detects blocks that share memory. Through `check_parameterized`, `check_parameterized_function` applies the same requirements to the `parameters` field [[#148], [#150]]
* Changed: `CRABFunction` and `VariedFrequencyCRABFunction` replace the offset properties `i_cos` and `i_sin` with the index ranges `cos_indices` and `sin_indices`, and `VariedFrequencyCRABFunction` adds `r_indices`. A range is empty if `parity` excludes the respective coefficients. This is a breaking change: to get the index in `f.parameters` of the coefficient for the `i`'th frequency, replace `f.i_cos + i` with the `i`'th element of `f.cos_indices`, `f.i_sin + i` with the `i`'th element of `f.sin_indices`, and, for a `VariedFrequencyCRABFunction`, `length(f.parameters) - N + i` with the `i`'th element of `f.r_indices` [[#151]]
* Changed: Evaluating a `CRABFunction` or `VariedFrequencyCRABFunction` with `parity=:evenodd` is faster, as it computes the sine and cosine of each frequency with a single call to `sincos` [[#151]]
* Fixed: `evaluate` for a control or an amplitude allocated memory on every call: without `vals_dict`, it created a new empty `IdDict`, and with an empty `vals_dict`, a lookup of an immutable control (e.g., a `ParameterizedFunction`) allocated. Both cases no longer allocate [[#150]]
* Fixed: `get_parameters` did not drop repeated parameter blocks when combining the parameters of components that had several blocks. For example, the parameters of two generators with the controls `(ϵ1, ϵ2)` and `(ϵ2, ϵ3)`, each with three parameters, had a length of 12 instead of 9. This also affects `get_parameters` for a `ControlProblem` or a list of trajectories in QuantumControl [[#148], [#150]]
* Fixed: `hamiltonian` (and `liouvillian`) combined time-dependent terms whose amplitudes were equal by value, not only terms sharing the same amplitude object. Separate controls with identical values, e.g., two guess pulses `zeros(N_T)`, were merged into a single control with the sum of their operators. Only terms with identical (`===`) amplitudes are now combined [[#141], [#142]]
* Fixed: With `QuantumPropagators.enable_timings()`, `specrange` with `method=:arnoldi` recorded the timing of its matrix-vector products in a global `TimerOutput` that was never read or reset, so it grew for the lifetime of the Julia session. Timing data is now only collected for propagators [[#131], [#145]]


## [v0.9.2] — 2026-11-23

* Changed: For states that support the vector interface, `check_state` now verifies that the norm is induced by the inner product also for a state that is not parallel to the given `state`. It checks `norm(ϕ) ≈ √(ϕ⋅ϕ)` and the polarization identity. Previously, a norm inconsistent with the inner product could go undetected if it was consistent for all states parallel to the given `state`, e.g., for a state with zero components. Custom state types whose `norm` is inconsistent with `dot` now fail `check_state`, and thus also `propagate` with the default `check=true`. This includes `GradVector` from QuantumGradientGenerators < 0.2, whose `norm` is incorrect for non-zero gradient states; QuantumGradientGenerators 0.2 fixes it [[#140]]
* Fixed: The Chebychev propagator now ignores `check_normalization=true` with a warning if the generator is not Hermitian, e.g., for a gradient generator. The check bounds the Rayleigh quotient of the normalized generator, which is valid only for Hermitian operators, so it failed for non-Hermitian generators even with a correct spectral range [[#138]]
* Fixed: In-place propagation with `method=ExponentialUtilities` now works for states that support the vector interface but are not an `AbstractVector`, e.g., a `GradVector` from QuantumGradientGenerators, at the cost of one extra copy per step [[#139]]
* Fixed: `init_prop` with `method=ExponentialUtilities` and `expv_kwargs=(; mode=:error_estimate)` for a non-Hermitian generator now throws an `ArgumentError` also for out-of-place propagation, instead of failing inside ExponentialUtilities [[#139]]
* Fixed: In-place propagation with `method=ExponentialUtilities` failed with a `MethodError` if `expv_kwargs` contained `mode` (e.g., `mode=:error_estimate`) or `rtol` [[#139]]


## [v0.9.1] — 2026-09-16

* Added: `QuantumPropagators.Interfaces.check_storage`, which verifies that a storage implementation fulfills the storage contract [[#119], [#120]]
* Changed: For states that support the vector interface, `check_state` now requires `eachindex(state)`. ExponentialUtilities ≥ 1.34 uses `eachindex` when propagating a state
* Changed: The minimum supported versions of dependencies are now ArrayInterface 7.7.1, ProgressMeter 1.5, StaticArrays 1.2.4, OrdinaryDiffEq 6.62, and ExponentialUtilities 1.17.1. The previously declared minimum versions did not work: `propagate` uses a keyword argument that ProgressMeter only supports since version 1.5, StaticArrays before version 1.2.4 has method ambiguities with `LinearAlgebra` on Julia 1.10, older versions of ArrayInterface restrict the OrdinaryDiffEq dependencies to versions that fail to precompile on Julia 1.10, and OrdinaryDiffEq 6.59 and ExponentialUtilities 1.11 could not be installed together with the other dependencies
* Changed: The minimum supported Julia version is now 1.10 (LTS)
* Fixed: `QuantumPropagators.enable_timings()` now also enables the collection of timing data for the `ExponentialUtilitiesPropagator`, and `QuantumPropagators.timings_enabled()` returns `false` if any loaded package extension does not collect timing data [[#121]]
* Fixed: `write_to_storage!` now stores a copy of any mutable data, so that the storage owns its data. Previously, storing the state of an in-place propagation at every time step could leave all slots aliasing a single buffer [[#119], [#120]]
* Fixed: `check_state` now reliably detects a `copyto!` that does not overwrite its destination, and `check_operator` a `mul!` that does not write its result. Both checks previously read uninitialized memory and could pass silently
* Fixed: Compatibility of the `OrdinaryDiffEq` propagator with OrdinaryDiffEq v7 [[#115]]


## [v0.9.0] — 2026-06-15

* Added: `ExponentialUtilitiesPropagator`, a propagator based on `expv` from [ExponentialUtilities.jl](https://github.com/SciML/ExponentialUtilities.jl), with Krylov-subspace caching for in-place propagation [[#97]]
* Added: `GuidedAmplitude`, a control amplitude defined relative to an existing reference amplitude [[#111]]
* Added: `size` and `eltype` to the operator interface [[#86], [#98]]
* Added: Trait-based interface introspection with the new `supports_matrix_interface` and `supports_vector_interface` traits for operators [[#99], [#100], [#101]]
* Changed: `supports_inplace` is now a type-based trait instead of acting on values [[#99]]
* Changed: `LockedAmplitude` and `ShapedAmplitude` were refactored so that the shape and the control may independently be vectors or functions, allowing optimized pulses to be substituted into existing amplitudes [[#110]]
* Changed: Discretized controls are now guaranteed to be `Vector{Float64}` [[#110]]
* Changed: The operator interface no longer requires `setindex!`, which is not implementable for a lazy sum [[#100]]
* Changed: `check_state` now requires that `convert(typeof(state), similar(state))` is defined [[#108]]
* Changed: Automatic spectral-range estimation now silently falls back to Arnoldi for operators that are not `Array`, instead of emitting a warning
* Fixed: The fallback for `supports_inplace` on `AbstractArray`/`AbstractVector` was obsolete and inconsistent [[#103]]
* Added: Per-file copyright and licensing information following the [REUSE specification](https://reuse.software). Source code remains under the MIT License; documentation is additionally available under `CC-BY-4.0`, and trivial files under `CC0-1.0`.


## [v0.8.5] — 2025-10-30

* Fixed: The Newton propagator no longer relies on broken Julia internals [[#91], [#93]]


## [v0.8.4] — 2025-10-07

* Added: `CRABFunction` and `VariedFrequencyCRABFunction` parameterized controls, implementing the Chopped Random Basis (CRAB) ansatz, in a new `ParameterizedFunctions` submodule [[#90]]
* Fixed: Removed a type instability in the Newton propagator


## [v0.8.3] — 2024-11-13

* Added: Timing benchmarks for `ExpProp` [[#84]]
* Fixed: Tests now pass on Julia 1.11


## [v0.8.2] — 2024-09-24

* Fixed: The callback is now called before observables, matching the documented behavior [[#83]]


## [v0.8.1] — 2024-09-03

* Removed: The dependency on `QuantumControlBase`; `QuantumPropagators` is now self-contained


## [v0.8.0] — 2024-07-27

* Added: `supports_inplace` to check whether a state or operator type is suitable for in-place operations
* Changed: The in-place versus not-in-place interface is now defined explicitly via the behavior guaranteed by `check_state`, `check_generator`, and `check_operator`, rather than relying on `ismutable`
* Added: Documentation for in-place propagation


## [v0.7.6] — 2024-05-19

* Fixed: Documentation links


## [v0.7.5] — 2024-04-21

* Added: The `t_mid` function is now exposed
* Changed: Improved support for immutable states and operators


## [v0.7.4] — 2024-04-17

* Added: `propagate_sequence` for sequential propagations with different parameters
* Changed: Generalized and extended `get_parameters`
* Changed: The `try`/`catch` in `_make_generator` is now hidden behind the `check` flag


## [v0.7.3] — 2024-01-22

* Changed: Revised `show` for generators and operators


## [v0.7.2] — 2024-01-08

* Changed: Documentation improvements


## [v0.7.1] — 2023-12-19

* Added: `QuantumPropagators.VERSION`
* Fixed: `Op * SVector`


## [v0.7.0] — 2023-12-13

* Added: Support for ODE propagation via OrdinaryDiffEq.jl, as an optional dependency
* Added: Parametrized controls, with a `get_parameters` routine and a `ParameterizedFunction` abstract type
* Added: The spectral range for the Cheby propagator can now be specified manually, via `E_min`/`E_max` and `specrange_method`
* Added: `preserve_start` and `preserve_end` options to `get_tlist_midpoints`
* Added: `check_tlist` interface routine
* Changed: The propagation `method` must now be specified explicitly as a `Module`; the brittle `:auto` heuristic was removed
* Changed: `propagate` was split into lower-level components; `propagate(propagator)` can be called as a low-overhead option to propagate over an entire time grid
* Changed: All propagators now store `timer_data`
* Changed: Interface-check routines now show a truncated backtrace to make problems easier to pinpoint


## [v0.6.1] — 2023-10-04

* Added: Internal profiling via [TimerOutputs.jl](https://github.com/KristofferC/TimerOutputs.jl), with a `timings_enabled` function
* Added: `check_propagator` routine
* Changed: The minimum supported Julia version is now 1.9
* Changed: Refactored `discretize_on_midpoints`


## [v0.6.0] — 2023-05-15

* Added: `Interfaces` submodule with interface-checking routines
* Added: `check` argument to `propagate`
* Changed: Relaxed the requirement of `similar` for states


## [v0.5.0] — 2023-04-04

* Added: Support for time-dependent observables
* Changed: Simplified the public `write_to_storage!` API to `write_to_storage!(storage, i, data)`


## [v0.4.2] — 2023-03-18

* Fixed: The discretization routines now ensure a copy of their input


## [v0.4.1] — 2023-03-15

* Fixed: `NaN` in `flattop` with `t_rise=0` [[#42]]


## [v0.4.0] — 2023-02-15

* Changed: `set_state!` is now private


## [v0.3.1] — 2023-01-25

* Added: `uniform_dt_tolerance` for the Cheby propagator
* Changed: Improved the error message for `evaluate`


## [v0.3.0] — 2022-12-01

* Added: Lazy `Generator` and `Operator` types that apply a time-dependent generator term-by-term to a state instead of summing into a single matrix; significantly faster, especially for sparse matrices
* Added: `hamiltonian` and `liouvillian` functions
* Added: Submodules `Amplitudes`, `Controls`, and `Shapes` (moved from `QuantumControlBase`)
* Added: The concept of "control amplitudes" within the new `Generator` type
* Changed: Renamed methods to use underscores: `initprop` → `init_prop`, `propstep!` → `prop_step!`, `reinitprop!` → `reinit_prop!`, `getcontrols` → `get_controls`, and `getcontrolderiv`/`getcontrolderivs` → `get_control_deriv`/`get_control_derivs`
* Changed: Renamed `eval_controls` → `evaluate` and generalized it to evaluate arbitrary time-dependent objects to static objects; the `vals_dict` for plugging in control values is now an optional keyword argument
* Changed: Renamed `substitute_controls` → `substitute` and generalized it to a wide range of objects
* Changed: `get_control_deriv` now returns a generator, which can be converted into an `Operator` via `evaluate`


## [v0.2.1] — 2022-09-25

* Changed: Refactored to support explicitly time-dependent generators
* Fixed: Dispatch ambiguity


## [v0.2.0] — 2022-09-08

* Added: Initial implementation of the Propagator interface [[#26]]
* Removed: `get_control_parameters` (temporarily)
* Fixed: `axpy!` incompatibility with Julia 1.9


## [v0.1.6] — 2022-03-30

* Fixed: `specrange` now returns `Float64`


## [v0.1.5] — 2022-03-29

* Added: Automatic choice of Cheby for generators with real eigenvalues
* Changed: Minor performance improvements


## [v0.1.4] — 2022-03-23

* Fixed: Spectral radius via diagonalization (`specrad`)


## [v0.1.3] — 2022-03-22

* Added: Option to print an info message in `initpropwrk`


## [v0.1.2] — 2022-02-27

* Fixed: Use of Cheby for backward propagation


## [v0.1.1] — 2022-02-24

* Fixed: Calculation of the spectral range for Cheby
* Fixed: Calculation of expectation values [[#13]]


## [v0.1.0] — 2022-02-06

Initial public release

[Unreleased]: https://github.com/JuliaQuantumControl/QuantumPropagators.jl/compare/v0.10.0..HEAD
[v0.10.0]: https://github.com/JuliaQuantumControl/QuantumPropagators.jl/releases/tag/v0.10.0
[v0.9.2]: https://github.com/JuliaQuantumControl/QuantumPropagators.jl/releases/tag/v0.9.2
[v0.9.1]: https://github.com/JuliaQuantumControl/QuantumPropagators.jl/releases/tag/v0.9.1
[v0.9.0]: https://github.com/JuliaQuantumControl/QuantumPropagators.jl/releases/tag/v0.9.0
[v0.8.5]: https://github.com/JuliaQuantumControl/QuantumPropagators.jl/releases/tag/v0.8.5
[v0.8.4]: https://github.com/JuliaQuantumControl/QuantumPropagators.jl/releases/tag/v0.8.4
[v0.8.3]: https://github.com/JuliaQuantumControl/QuantumPropagators.jl/releases/tag/v0.8.3
[v0.8.2]: https://github.com/JuliaQuantumControl/QuantumPropagators.jl/releases/tag/v0.8.2
[v0.8.1]: https://github.com/JuliaQuantumControl/QuantumPropagators.jl/releases/tag/v0.8.1
[v0.8.0]: https://github.com/JuliaQuantumControl/QuantumPropagators.jl/releases/tag/v0.8.0
[v0.7.6]: https://github.com/JuliaQuantumControl/QuantumPropagators.jl/releases/tag/v0.7.6
[v0.7.5]: https://github.com/JuliaQuantumControl/QuantumPropagators.jl/releases/tag/v0.7.5
[v0.7.4]: https://github.com/JuliaQuantumControl/QuantumPropagators.jl/releases/tag/v0.7.4
[v0.7.3]: https://github.com/JuliaQuantumControl/QuantumPropagators.jl/releases/tag/v0.7.3
[v0.7.2]: https://github.com/JuliaQuantumControl/QuantumPropagators.jl/releases/tag/v0.7.2
[v0.7.1]: https://github.com/JuliaQuantumControl/QuantumPropagators.jl/releases/tag/v0.7.1
[v0.7.0]: https://github.com/JuliaQuantumControl/QuantumPropagators.jl/releases/tag/v0.7.0
[v0.6.1]: https://github.com/JuliaQuantumControl/QuantumPropagators.jl/releases/tag/v0.6.1
[v0.6.0]: https://github.com/JuliaQuantumControl/QuantumPropagators.jl/releases/tag/v0.6.0
[v0.5.0]: https://github.com/JuliaQuantumControl/QuantumPropagators.jl/releases/tag/v0.5.0
[v0.4.2]: https://github.com/JuliaQuantumControl/QuantumPropagators.jl/releases/tag/v0.4.2
[v0.4.1]: https://github.com/JuliaQuantumControl/QuantumPropagators.jl/releases/tag/v0.4.1
[v0.4.0]: https://github.com/JuliaQuantumControl/QuantumPropagators.jl/releases/tag/v0.4.0
[v0.3.1]: https://github.com/JuliaQuantumControl/QuantumPropagators.jl/releases/tag/v0.3.1
[v0.3.0]: https://github.com/JuliaQuantumControl/QuantumPropagators.jl/releases/tag/v0.3.0
[v0.2.1]: https://github.com/JuliaQuantumControl/QuantumPropagators.jl/releases/tag/v0.2.1
[v0.2.0]: https://github.com/JuliaQuantumControl/QuantumPropagators.jl/releases/tag/v0.2.0
[v0.1.6]: https://github.com/JuliaQuantumControl/QuantumPropagators.jl/releases/tag/v0.1.6
[v0.1.5]: https://github.com/JuliaQuantumControl/QuantumPropagators.jl/releases/tag/v0.1.5
[v0.1.4]: https://github.com/JuliaQuantumControl/QuantumPropagators.jl/releases/tag/v0.1.4
[v0.1.3]: https://github.com/JuliaQuantumControl/QuantumPropagators.jl/releases/tag/v0.1.3
[v0.1.2]: https://github.com/JuliaQuantumControl/QuantumPropagators.jl/releases/tag/v0.1.2
[v0.1.1]: https://github.com/JuliaQuantumControl/QuantumPropagators.jl/releases/tag/v0.1.1
[v0.1.0]: https://github.com/JuliaQuantumControl/QuantumPropagators.jl/releases/tag/v0.1.0
[#13]: https://github.com/JuliaQuantumControl/QuantumPropagators.jl/pull/13
[#26]: https://github.com/JuliaQuantumControl/QuantumPropagators.jl/issues/26
[#42]: https://github.com/JuliaQuantumControl/QuantumPropagators.jl/issues/42
[#83]: https://github.com/JuliaQuantumControl/QuantumPropagators.jl/pull/83
[#84]: https://github.com/JuliaQuantumControl/QuantumPropagators.jl/pull/84
[#86]: https://github.com/JuliaQuantumControl/QuantumPropagators.jl/issues/86
[#90]: https://github.com/JuliaQuantumControl/QuantumPropagators.jl/pull/90
[#91]: https://github.com/JuliaQuantumControl/QuantumPropagators.jl/issues/91
[#93]: https://github.com/JuliaQuantumControl/QuantumPropagators.jl/pull/93
[#97]: https://github.com/JuliaQuantumControl/QuantumPropagators.jl/pull/97
[#98]: https://github.com/JuliaQuantumControl/QuantumPropagators.jl/pull/98
[#99]: https://github.com/JuliaQuantumControl/QuantumPropagators.jl/pull/99
[#100]: https://github.com/JuliaQuantumControl/QuantumPropagators.jl/pull/100
[#101]: https://github.com/JuliaQuantumControl/QuantumPropagators.jl/pull/101
[#103]: https://github.com/JuliaQuantumControl/QuantumPropagators.jl/pull/103
[#108]: https://github.com/JuliaQuantumControl/QuantumPropagators.jl/pull/108
[#110]: https://github.com/JuliaQuantumControl/QuantumPropagators.jl/pull/110
[#111]: https://github.com/JuliaQuantumControl/QuantumPropagators.jl/pull/111
[#115]: https://github.com/JuliaQuantumControl/QuantumPropagators.jl/pull/115
[#119]: https://github.com/JuliaQuantumControl/QuantumPropagators.jl/issues/119
[#120]: https://github.com/JuliaQuantumControl/QuantumPropagators.jl/pull/120
[#121]: https://github.com/JuliaQuantumControl/QuantumPropagators.jl/issues/121
[#131]: https://github.com/JuliaQuantumControl/QuantumPropagators.jl/issues/131
[#138]: https://github.com/JuliaQuantumControl/QuantumPropagators.jl/pull/138
[#139]: https://github.com/JuliaQuantumControl/QuantumPropagators.jl/pull/139
[#140]: https://github.com/JuliaQuantumControl/QuantumPropagators.jl/pull/140
[#141]: https://github.com/JuliaQuantumControl/QuantumPropagators.jl/issues/141
[#142]: https://github.com/JuliaQuantumControl/QuantumPropagators.jl/pull/142
[#143]: https://github.com/JuliaQuantumControl/QuantumPropagators.jl/issues/143
[#144]: https://github.com/JuliaQuantumControl/QuantumPropagators.jl/issues/144
[#145]: https://github.com/JuliaQuantumControl/QuantumPropagators.jl/pull/145
[#147]: https://github.com/JuliaQuantumControl/QuantumPropagators.jl/issues/147
[#148]: https://github.com/JuliaQuantumControl/QuantumPropagators.jl/issues/148
[#150]: https://github.com/JuliaQuantumControl/QuantumPropagators.jl/pull/150
[#151]: https://github.com/JuliaQuantumControl/QuantumPropagators.jl/pull/151
[#152]: https://github.com/JuliaQuantumControl/QuantumPropagators.jl/issues/152
[#153]: https://github.com/JuliaQuantumControl/QuantumPropagators.jl/pull/153
[#154]: https://github.com/JuliaQuantumControl/QuantumPropagators.jl/issues/154
[#157]: https://github.com/JuliaQuantumControl/QuantumPropagators.jl/pull/157
[#158]: https://github.com/JuliaQuantumControl/QuantumPropagators.jl/pull/158
[#160]: https://github.com/JuliaQuantumControl/QuantumPropagators.jl/pull/160
