# SPDX-FileCopyrightText: © 2021 Michael Goerz <mail@michaelgoerz.net>
#
# SPDX-License-Identifier: MIT

# Internal utility functions for PiecewisePropagators
#
# These allow to eliminate code duplication between the various sub-types of
# PiecewisePropagators, e.g., ChebyPropagator, NewtonPropagator, ExpPropagator.
# All of these types share the following conventions:
#
# * There is a `parameters` field that is a mapping `control` => `amplitude`,
#   where `amplitude` is the values of the control at the midpoints of the time
#   interval
# * There is a field `n` that stores the index of the next interval to
#   propagate
# * There is a field `t` that stores the time at which the current state
#   is defined
# * There is a field `generator` that contains the time-dependent generator,
#   e.g. a nested tuple `(H0, (H1, eps))`
# * There is a field `controls` that contains a list of all the controls in the
#   `generator` (usually functions or amplitude vectors)
# * There is a field `genop` that is pre-allocated for a static operator that
#   is the `generator` evaluated for a specific interval
# * There is a field `vals_dict` of type `_PWCValsDict` (from
#   `_pwc_init_vals_dict`) for the values of the controls in a specific interval
#
# These conventions are not universally enforced. That is, a user may define a
# new PiecewisePropagator that does not follow these conventions. Thus, the
# functions defined in this file are always called explicitly, not implicitly
# via dispatch on PiecewisePropagator.

using .Controls: discretize_on_midpoints, evaluate, evaluate!


# The values of the controls in one interval of the time grid, to be passed as
# the `vals_dict` in `evaluate` and `evaluate!`
#
# Like an `IdDict`, this compares keys with `===`. Unlike for an `IdDict`, the
# lookup is type-stable and does not allocate: it compares with every control,
# without boxing an immutable control or a value. A propagator allocates this
# once and then overwrites the `values` in every time step. It is mutable so that
# passing it to a function that is not inferred does not allocate, either.
mutable struct _PWCValsDict{C<:Tuple} <: AbstractDict{Any,Float64}
    const controls::C
    # The same controls, but boxed, for a lookup in `propagator.parameters`
    const keys::Vector{Any}
    const values::Vector{Float64}
end

Base.length(::_PWCValsDict{C}) where {C} = fieldcount(C)
Base.isempty(::_PWCValsDict{C}) where {C} = (fieldcount(C) == 0)

function Base.iterate(d::_PWCValsDict, i = 1)
    return (i > length(d)) ? nothing : ((d.keys[i] => d.values[i]), i + 1)
end

# The index of `key` in `d.controls`, or 0. Since `controls` is a heterogeneous
# tuple, a loop over its elements would not be type-stable, so this generates one
# comparison for each control.
@generated function _control_index(d::_PWCValsDict{C}, key) where {C}
    checks = [:((key === controls[$i]) && return $i) for i = 1:fieldcount(C)]
    return quote
        controls = d.controls
        $(checks...)
        return 0
    end
end

Base.haskey(d::_PWCValsDict, key) = (_control_index(d, key) > 0)

@inline function Base.get(d::_PWCValsDict, key, default)
    i = _control_index(d, key)
    return (i > 0) ? d.values[i] : default
end

@inline function Base.getindex(d::_PWCValsDict, key)
    i = _control_index(d, key)
    (i > 0) || throw(KeyError(key))
    return d.values[i]
end


function _pwc_init_vals_dict(controls)
    controls = Tuple(controls)
    return _PWCValsDict(controls, collect(Any, controls), zeros(length(controls)))
end


# Set the values in `vals_dict` from the values in `parameters` for the `n`'th
# interval.
#
# This must look up the values in `parameters` in every time step, as the
# propagation must take into account a new `propagator.parameters`, a new vector
# for one of the controls, and a mutation of an existing vector. As the type of
# `propagator.parameters` is not inferred, this is also a function barrier.
function _pwc_set_vals!(vals_dict::_PWCValsDict, parameters, n)
    for (i, control) in enumerate(vals_dict.keys)
        vals_dict.values[i] = parameters[control][n]
    end
    return vals_dict
end


function _pwc_process_parameters(parameters, controls, tlist)
    if isnothing(parameters)
        parameters = IdDict(
            control => discretize_on_midpoints(control, tlist) for
            (i, control) in enumerate(controls)
        )
    else  # check that user-supplied parameters are for pulse parametrization
        for control ∈ controls
            amplitude = parameters[control]
            @assert amplitude isa AbstractVector
            @assert firstindex(amplitude) == 1
            @assert lastindex(amplitude) == length(amplitude)
            @assert length(amplitude) == length(tlist) - 1
        end
    end
    return parameters
end


function _pwc_set_t!(propagator::PiecewisePropagator, t)
    #
    #   | 1 | 2 | 3 |   ← intervals
    #   1   2   3   4   ← time grid points
    #
    # First, find `n` as the index on the time grid (not the intervals)
    tlist = getfield(propagator, :tlist)
    if t <= tlist[1]
        n = 1
    else
        N = length(tlist)
        if t >= tlist[end]
            n = N
        else
            n = min(searchsortedfirst(tlist, t), N)
        end
    end
    (t ≈ tlist[n]) || (@warn ("Snapping t=$t to time grid value $(tlist[n])"))
    # Set `propagator.n` as the index on the next interval to be propagated.
    # Note that we allow the invalid `propagator.n == N` if `t == tlist[end]`
    # (the end of the propagation).
    setfield!(propagator, :n, propagator.backward ? n - 1 : n)
    setfield!(propagator, :t, tlist[n])
end


# The ranges of the values in `parameters`, as returned by
# `_pwc_process_parameters`, i.e., the values that the propagation uses
function _pwc_get_control_ranges(controls, parameters)
    return IdDict(control => Float64.(extrema(parameters[control])) for control in controls)
end


function _pwc_get_max_genop(generator, controls, parameters, tlist)
    # TODO: this does not take into account explicit time dependencies (control
    # amplitude ≠ control function). For now, we just take any explicit time
    # dependency in the middle of the time grid.
    n = length(tlist) ÷ 2
    max_vals =
        IdDict(control => Float64(maximum(parameters[control])) for control in controls)
    return evaluate(generator, tlist, n; vals_dict = max_vals)
end


function _pwc_set_genop!(propagator::PiecewisePropagator, n)
    vals_dict = propagator.vals_dict
    _pwc_set_vals!(vals_dict, propagator.parameters, n)
    generator = getfield(propagator, :generator)
    tlist = propagator.tlist
    evaluate!(propagator.genop, generator, tlist, n; vals_dict = vals_dict)
    return propagator.genop
end

function _pwc_get_genop(propagator::PiecewisePropagator, n)
    vals_dict = propagator.vals_dict
    _pwc_set_vals!(vals_dict, propagator.parameters, n)
    generator = getfield(propagator, :generator)
    tlist = propagator.tlist
    return evaluate(generator, tlist, n; vals_dict = vals_dict)
end


function _pwc_advance_time!(propagator::PiecewisePropagator)
    n = getfield(propagator, :n)
    tlist = getfield(propagator, :tlist)
    if propagator.backward
        setfield!(propagator, :t, tlist[n])
        setfield!(propagator, :n, n - 1)
    else
        setfield!(propagator, :t, tlist[n+1])
        setfield!(propagator, :n, n + 1)
    end
end
