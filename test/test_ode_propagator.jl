# SPDX-FileCopyrightText: © 2027 Michael Goerz <mail@michaelgoerz.net>
#
# SPDX-License-Identifier: MIT

using Test
using LinearAlgebra
using OrdinaryDiffEq: OrdinaryDiffEq, DiscreteCallback, Tsit5, Vern9, add_tstop!
using StableRNGs: StableRNG
using QuantumControlTestUtils.RandomObjects: random_matrix, random_state_vector
using QuantumPropagators
using QuantumPropagators: ExpProp, init_prop, prop_step!, set_state!, set_t!


@testset "accuracy for piecewise-constant controls" begin

    # The control jumps between the intervals of the time grid, so a solver must
    # not reuse the derivative at the end of the previous interval

    rng = StableRNG(3141592)
    N = 10
    Ĥ₀ = random_matrix(N; hermitian = true, spectral_radius = 1.0, rng)
    Ĥ₁ = random_matrix(N; hermitian = true, spectral_radius = 1.0, rng)
    Ψ₀ = random_state_vector(N; rng)
    tlist = collect(range(0, 20, length = 41))
    pulse = 2 .* rand(rng, length(tlist) - 1) .- 1
    Ĥ = hamiltonian(Ĥ₀, (Ĥ₁, pulse))

    for backward in (false, true)
        Ψ_expected = propagate(Ψ₀, Ĥ, tlist; method = ExpProp, backward)
        for inplace in (true, false), alg in (Tsit5(), Vern9())
            Ψ = propagate(
                Ψ₀,
                Ĥ,
                tlist;
                method = OrdinaryDiffEq,
                pwc = true,
                backward,
                inplace,
                alg,
                abstol = 1e-10,
                reltol = 1e-10
            )
            @test norm(Ψ - Ψ_expected) < 1e-8
        end
    end

end


@testset "accuracy after set_t!" begin

    # The generator at the new time differs from the one at the old time, so a
    # solver must not reuse the derivative at the old time

    ϵ(t) = 2.0 * cos(1.3 * t) + 1.5 * sin(0.4 * t)
    Ĥ = hamiltonian(ComplexF64[0.5 0; 0 -0.5], (ComplexF64[0 1; 1 0], ϵ))
    Ψ₀ = ComplexF64[1, 0]
    tlist = collect(range(0, 10; length = 51))
    n₀ = 21

    for inplace in (true, false)
        kwargs = (; method = OrdinaryDiffEq, inplace, abstol = 1e-10, reltol = 1e-10)
        # Starting the time grid at `tlist[n₀]` does not require `set_t!`
        expected = init_prop(Ψ₀, Ĥ, tlist[n₀:end]; kwargs...)
        propagator = init_prop(Ψ₀, Ĥ, tlist; kwargs...)
        set_t!(propagator, tlist[n₀])
        for _ = 1:5
            prop_step!(expected)
            prop_step!(propagator)
        end
        @test propagator.t ≈ expected.t
        @test norm(propagator.state - expected.state) < 1e-10
    end

end


@testset "accuracy after changes before the first step" begin

    # The propagator evaluates the derivative when it is initialized, and must
    # not use that value after the state or the pulse have changed

    Ĥ₀ = ComplexF64[0.5 0; 0 -0.5]
    Ĥ₁ = ComplexF64[0 1; 1 0]
    Ψ₀ = ComplexF64[1, 0]
    Φ₀ = ComplexF64[0.6, 0.8im]
    tlist = collect(range(0, 10; length = 51))
    pulse = [2.0 * cos(1.3 * t) + 1.5 * sin(0.4 * t) for t in tlist[1:(end-1)]]
    Ĥ = hamiltonian(Ĥ₀, (Ĥ₁, pulse))
    Ĥ_new = hamiltonian(Ĥ₀, (Ĥ₁, -2 .* pulse))

    for inplace in (true, false), backward in (false, true)
        kwargs = (;
            method = OrdinaryDiffEq,
            pwc = true,
            inplace,
            backward,
            abstol = 1e-10,
            reltol = 1e-10
        )
        expected = init_prop(Φ₀, Ĥ_new, tlist; kwargs...)
        propagator = init_prop(Ψ₀, Ĥ, tlist; kwargs...)
        set_state!(propagator, Φ₀)
        only(values(propagator.parameters)) .*= -2
        for _ = 1:5
            prop_step!(expected)
            prop_step!(propagator)
        end
        @test norm(propagator.state - expected.state) < 1e-10
    end

end


@testset "mutated state" begin

    Ĥ = hamiltonian(ComplexF64[0.5 0; 0 -0.5], (ComplexF64[0 1; 1 0], t -> cos(t)))
    Ψ₀ = ComplexF64[1, 0]
    Φ₀ = ComplexF64[0.6, 0.8im]
    tlist = collect(range(0, 10; length = 51))

    for pwc in (true, false)
        kwargs = (; method = OrdinaryDiffEq, pwc, abstol = 1e-10, reltol = 1e-10)
        expected = init_prop(Φ₀, Ĥ, tlist; kwargs...)
        propagator = init_prop(Ψ₀, Ĥ, tlist; kwargs...)
        copyto!(propagator.state, Φ₀)
        set_state!(propagator, propagator.state)
        for _ = 1:5
            prop_step!(expected)
            prop_step!(propagator)
        end
        @test norm(propagator.state - expected.state) < 1e-10
    end

end


@testset "callbacks and tstops of the solver" begin

    # The changes before the first step must not initialize the callbacks of the
    # solver again, or remove any times added with `add_tstop!`

    Ĥ = hamiltonian(ComplexF64[0.5 0; 0 -0.5], (ComplexF64[0 1; 1 0], t -> cos(t)))
    tlist = collect(range(0, 1; length = 11))

    for inplace in (true, false), pwc in (true, false)
        initialized = Ref(0)
        times = Float64[]
        callback = DiscreteCallback(
            (u, t, integrator) -> (push!(times, t); false),
            integrator -> nothing;
            initialize = (c, u, t, integrator) -> (initialized[] += 1)
        )
        Ψ₀ = ComplexF64[1, 0]
        propagator =
            init_prop(Ψ₀, Ĥ, tlist; method = OrdinaryDiffEq, inplace, pwc, callback)
        add_tstop!(propagator.integrator, 0.05)
        set_state!(propagator, ComplexF64[0, 1])
        prop_step!(propagator)
        @test initialized[] == 1
        @test 0.05 ∈ times
    end

end
