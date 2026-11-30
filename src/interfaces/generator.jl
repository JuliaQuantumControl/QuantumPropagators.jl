# SPDX-FileCopyrightText: © 2021 Michael Goerz <mail@michaelgoerz.net>
#
# SPDX-License-Identifier: MIT

using ..Controls: get_controls, evaluate, evaluate!
using ..Generators: Generator
using LinearAlgebra: norm

"""Check the dynamical `generator` for propagating `state` over `tlist`.

```julia
@test check_generator(
    generator; state, tlist,
    for_pwc=true, for_time_continuous=false,
    for_expval=true, for_parameterization=false,
    atol=1e-14, quiet=false)
```

verifies the given `generator`:

* [`get_controls(generator)`](@ref get_controls) must be defined and return a
  tuple
* all controls returned by [`get_controls(generator)`](@ref get_controls) must
  pass [`check_control`](@ref)
* [`substitute(generator, replacements)`](@ref substitute) must be defined
* If `generator` is a [`Generator`](@ref) instance, all elements of
  `generator.amplitudes` must pass [`check_amplitude`](@ref) with
  `for_parameterization`.

If `for_pwc` (default):

* [`op = evaluate(generator, tlist, n)`](@ref evaluate) and
  `evaluate(generator, tlist, n; vals_dict)` must return a valid operator
  ([`check_operator`](@ref)), with forwarded keyword arguments (including
  `for_expval`)
* If `QuantumPropagators.Interfaces.supports_inplace(op)` is `true`,
  [`evaluate!(op, generator, tlist, n)`](@ref evaluate!) and
  `evaluate!(op, generator, tlist, n; vals_dict)` must fulfill the
  requirements for in-place evaluation below

If `for_time_continuous`:

* [`op = evaluate(generator, t)`](@ref evaluate) and
  `evaluate(generator, t; vals_dict)` must return a valid operator
  ([`check_operator`](@ref)), with forwarded keyword arguments (including
  `for_expval`)
* If `QuantumPropagators.Interfaces.supports_inplace(op)` is `true`,
  [`evaluate!(op, generator, t)`](@ref evaluate!) and
  `evaluate!(op, generator, t; vals_dict)` must fulfill the requirements for
  in-place evaluation below

The requirements for in-place evaluation, for `op = evaluate(generator, args…)`
at one point in time and `evaluate!(op, generator, args′…; kwargs…)` at
another point in time, are:

* `evaluate!` must return `op`
* `evaluate!` must update `op` to the value of
  `evaluate(generator, args′…; kwargs…)`
* `evaluate!` must not change the value of `generator`, nor of any other
  operator obtained from `evaluate(generator, …)`. Thus, the same `generator`
  can be evaluated into several operators, e.g., in the propagators for
  several states.

These are verified by applying the operators to `state`, up to a tolerance of
`atol` relative to the norm of the result.

In addition, the following requirement cannot be verified, but must be met by
every generator: `evaluate(generator, …)` and `evaluate!(op, generator, …)`
must not have side effects other than writing to `op`, see
[`evaluate`](@ref) and [`evaluate!`](@ref). Thus, several threads may
evaluate the same `generator` at the same time, each into its own `op`.

If `for_parameterization`:

* `generator` must pass [`check_parameterized`](@ref):
  [`get_parameters(generator)`](@ref get_parameters) must contain the
  [parameter blocks](@ref ParameterBlocks) that `generator` holds in its own
  fields or inherits from the controls inside it, and writing to it must
  mutate those blocks.

The function returns `true` for a valid generator and `false` for an invalid
generator. Unless `quiet=true`, it will log an error to indicate which of the
conditions failed.
"""
function check_generator(
    generator;
    state,
    tlist,
    for_expval = true,
    for_pwc = true,
    for_time_continuous = false,
    for_parameterization = false,
    atol = 1e-14,
    quiet = false,
    _message_prefix = "",  # for recursive calling
    _check_amplitudes = true  # undocumented (internal use)
)

    @assert check_state(state; atol, quiet = true)
    @assert tlist isa Vector{Float64}
    @assert length(tlist) >= 2

    px = _message_prefix
    success = true

    try
        controls = get_controls(generator)
        if !(controls isa Tuple)
            quiet ||
                @error "$(px)`get_controls(generator)` must return a tuple, not $(typeof(controls))"
            success = false
        end
    catch exc
        quiet || @error(
            "$(px)`get_controls(generator)` must be defined.",
            exception = (exc, catch_abbreviated_backtrace())
        )
        success = false
    end

    if for_parameterization
        success &= check_parameterized(generator; quiet, _message_prefix = px)
    end

    try
        controls = get_controls(generator)
        for (i, control) ∈ enumerate(controls)
            valid_control = check_control(
                control;
                tlist,
                for_parameterization = false,
                # We already check the parametrization for the entire
                # generator, so it would be redundant to do it again for
                # the controls
                quiet,
                _message_prefix = "On control $i ($(typeof(control))) in `generator`: "
            )
            if !valid_control
                quiet ||
                    @error "$(px)control $i ($(typeof(control))) in `generator` must pass check_control"
                success = false
            end
        end
    catch exc
        quiet || @error(
            "$(px)all controls in `generator` must pass `check_control`.",
            exception = (exc, catch_abbreviated_backtrace())
        )
        success = false
    end

    try
        controls = get_controls(generator)
        replacements = IdDict(ϵ => ϵ for ϵ ∈ controls)
        generator2 = substitute(generator, replacements)
        if get_controls(generator) ≠ get_controls(generator2)
            quiet ||
                @error "$(px)`substitute(generator, replacements)` must replace the controls in `generator`"
            success = false
        end
    catch exc
        quiet || @error(
            "$(px)`substitute(generator, replacements)` must be defined.",
            exception = (exc, catch_abbreviated_backtrace())
        )
        success = false
    end

    vals_dict = IdDict()
    try
        if success
            if for_pwc
                vals_dict = IdDict(
                    control => evaluate(control, tlist, 1) for
                    control in get_controls(generator)
                )
            elseif for_time_continuous
                vals_dict = IdDict(
                    control => evaluate(control, tlist[1]) for
                    control in get_controls(generator)
                )
            end
        end
    catch exc
        quiet || @error(
            "$(px)`evaluate(control, …)` must be defined for all controls in generator.",
            exception = (exc, catch_abbreviated_backtrace())
        )
        success = false
    end

    if for_pwc

        try
            op = evaluate(generator, tlist, 1)
            if !check_operator(
                op;
                state,
                tlist,
                for_expval,
                atol,
                quiet,
                _message_prefix = "On `op = evaluate(generator, tlist, 1)`: "
            )
                quiet ||
                    @error "$(px)`evaluate(generator, tlist, n)` must return an operator that passes `check_operator`"
                success = false
            end
        catch exc
            quiet || @error(
                "$(px)`evaluate(generator, tlist, n)` must return a valid operator.",
                exception = (exc, catch_abbreviated_backtrace())
            )
            success = false
        end

        try
            op = evaluate(generator, tlist, 1; vals_dict)
            if !check_operator(
                op;
                state,
                tlist,
                for_expval,
                atol,
                quiet,
                _message_prefix = "On `op = evaluate(generator, tlist, 1; vals_dict)`: "
            )
                quiet ||
                    @error "$(px)`evaluate(generator, tlist, n; vals_dict)` must return an operator that passes `check_operator`"
                success = false
            end
        catch exc
            quiet || @error(
                "$(px)`evaluate(generator, tlist, n; vals_dict)` must return a valid operator.",
                exception = (exc, catch_abbreviated_backtrace())
            )
            success = false
        end

        if success
            args = (tlist, 1)
            args′ = (tlist, length(tlist) - 1)
            success &= _check_evaluate_inplace(
                generator,
                args,
                args′;
                call = "evaluate!(op, generator, tlist, n)",
                state,
                atol,
                quiet,
                px
            )
            success &= _check_evaluate_inplace(
                generator,
                args,
                args′;
                call = "evaluate!(op, generator, tlist, n; vals_dict)",
                state,
                atol,
                quiet,
                px,
                vals_dict
            )
        end

    end

    if for_time_continuous

        try
            op = evaluate(generator, tlist[1])
            if !check_operator(
                op;
                state,
                tlist,
                for_expval,
                atol,
                quiet,
                _message_prefix = "On `op = evaluate(generator, tlist[1])`: "
            )
                quiet ||
                    @error "$(px)`evaluate(generator, t)` must return an operator that passes `check_operator`"
                success = false
            end
        catch exc
            quiet || @error(
                "$(px)`evaluate(generator, t)` must return a valid operator.",
                exception = (exc, catch_abbreviated_backtrace())
            )
            success = false
        end

        try
            op = evaluate(generator, tlist[1]; vals_dict)
            if !check_operator(
                op;
                state,
                tlist,
                for_expval,
                atol,
                quiet,
                _message_prefix = "On `op = evaluate(generator, tlist[1]; vals_dict)`: "
            )
                quiet ||
                    @error "$(px)`evaluate(generator, t; vals_dict)` must return an operator that passes `check_operator`"
                success = false
            end
        catch exc
            quiet || @error(
                "$(px)`evaluate(generator, t; vals_dict)` must return a valid operator.",
                exception = (exc, catch_abbreviated_backtrace())
            )
            success = false
        end

        if success
            args = (tlist[begin],)
            args′ = (tlist[end],)
            success &= _check_evaluate_inplace(
                generator,
                args,
                args′;
                call = "evaluate!(op, generator, t)",
                state,
                atol,
                quiet,
                px
            )
            success &= _check_evaluate_inplace(
                generator,
                args,
                args′;
                call = "evaluate!(op, generator, t; vals_dict)",
                state,
                atol,
                quiet,
                px,
                vals_dict
            )
        end
    end


    if (generator isa Generator) && _check_amplitudes
        try
            for (i, ampl) in enumerate(generator.amplitudes)
                valid_ampl = check_amplitude(
                    ampl;
                    tlist,
                    for_parameterization = false,
                    # We already check the parametrization for the entire
                    # generator, so it would be redundant to do it again for
                    # the amplitudes
                    quiet,
                    _message_prefix = "On ampl $i ($(typeof(ampl))) in `generator`: "
                )
                if !valid_ampl
                    quiet ||
                        @error "$(px)amplitude $i in `generator` does not pass `check_amplitude`"
                    success = false
                end
            end
        catch exc
            quiet || @error(
                "$(px)all elements of `generator.amplitudes` must be valid.",
                exception = (exc, catch_abbreviated_backtrace())
            )
            success = false
        end
    end

    return success

end


# Check the in-place evaluation of `generator`, if
# `op = evaluate(generator, args...)` supports it: `evaluate!(op, generator,
# args′...; kwargs...)` must return `op`, with the value of
# `evaluate(generator, args′...; kwargs...)`, and must not change the value of
# `generator` or of another operator from `evaluate(generator, args...)`. The
# values are compared by applying the operators to `state`. The description of
# the call in the error messages is `call`.
function _check_evaluate_inplace(
    generator,
    args,
    args′;
    call,
    state,
    atol,
    quiet,
    px,
    kwargs...
)

    local op, other, χ, χ′
    try
        op = evaluate(generator, args...)
        supports_inplace(op) || return true
        other = evaluate(generator, args...)
        χ = op * state
        χ′ = evaluate(generator, args′...; kwargs...) * state
    catch exc
        quiet || @error(
            "$(px)`evaluate(generator, …)` must return a valid operator.",
            exception = (exc, catch_abbreviated_backtrace())
        )
        return false
    end

    local result
    try
        result = evaluate!(op, generator, args′...; kwargs...)
    catch exc
        quiet || @error(
            "$(px)`$call` must be defined.",
            exception = (exc, catch_abbreviated_backtrace())
        )
        return false
    end

    success = true
    if result !== op
        quiet || @error "$(px)`$call` must return `op`"
        success = false
    end

    try
        tol = atol * max(1.0, norm(χ′))
        Δ = norm(op * state - χ′)
        if Δ > tol
            quiet ||
                @error "$(px)`$call` must update `op` to the value of `evaluate(generator, …)` with the same arguments" Δ tol
            success = false
        end
        tol = atol * max(1.0, norm(χ))
        Δ = norm(other * state - χ)
        if Δ > tol
            quiet ||
                @error "$(px)`$call` must not change the value of another operator obtained from `evaluate(generator, …)`" Δ tol
            success = false
        end
        Δ = norm(evaluate(generator, args...) * state - χ)
        if Δ > tol
            quiet || @error "$(px)`$call` must not change the value of `generator`" Δ tol
            success = false
        end
    catch exc
        quiet || @error(
            "$(px)`$call` must result in an operator that can be applied to `state`.",
            exception = (exc, catch_abbreviated_backtrace())
        )
        success = false
    end

    return success

end
