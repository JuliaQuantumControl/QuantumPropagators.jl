# SPDX-FileCopyrightText: © 2021 Michael Goerz <mail@michaelgoerz.net>
#
# SPDX-License-Identifier: MIT

using TimerOutputs: TimerOutput


"""Propagator for Krylov `expv` propagation (`method=ExponentialUtilities`).

This is a [`PWCPropagator`](@ref). Methods that depend on
`ExponentialUtilities` are loaded via Julia package extensions.
"""
mutable struct ExponentialUtilitiesPropagator{GT,OT,ST,KST,CT,BT,VT<:_PWCValsDict} <:
               PWCPropagator
    const generator::GT
    state::ST
    t::Float64  # time at which current `state` is defined
    n::Int64 # index of next interval to propagate
    const tlist::Vector{Float64}
    parameters::AbstractDict
    controls
    const vals_dict::VT  # values of the controls in the current interval
    genop::OT
    Ks::KST
    cache::CT
    # For in-place propagation of a state that is not an `AbstractVector`:
    # flat output vector for `ExponentialUtilities.expv!` (`nothing` otherwise)
    buffer::BT
    backward::Bool
    inplace::Bool
    expv_kwargs::NamedTuple
    const timing_data::TimerOutput
end


set_t!(propagator::ExponentialUtilitiesPropagator, t) = _pwc_set_t!(propagator, t)
