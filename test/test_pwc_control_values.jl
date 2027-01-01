# SPDX-FileCopyrightText: © 2027 Michael Goerz <mail@michaelgoerz.net>
#
# SPDX-License-Identifier: MIT

using Test
using LinearAlgebra: norm
using ExponentialUtilities
using StableRNGs: StableRNG
using StaticArrays: SMatrix, MVector
using QuantumControlTestUtils.RandomObjects: random_matrix, random_state_vector
using QuantumPropagators
using QuantumPropagators: Cheby, Newton, ExpProp, _pwc_init_vals_dict, _pwc_set_vals!
using QuantumPropagators.Controls: StaticParameter

allocs_prop_step!(propagator) = @allocated prop_step!(propagator)


@testset "values of the controls in an interval" begin

    f(t) = 1.0
    p = [1.0]
    pulse = zeros(3)
    controls = (f, StaticParameter(p), StaticParameter(copy(p)), pulse)
    parameters = IdDict{Any,Any}(c => i .* [1, 10, 100] for (i, c) in enumerate(controls))

    vals_dict = _pwc_init_vals_dict(controls)
    @test _pwc_set_vals!(vals_dict, parameters, 2) === vals_dict
    @test length(vals_dict) == 4
    @test !isempty(vals_dict)
    # Keys are compared with `===`, like in an `IdDict`
    expected = IdDict{Any,Float64}(c => 10i for (i, c) in enumerate(controls))
    @test IdDict{Any,Float64}(pairs(vals_dict)...) == expected
    for c in controls
        @test haskey(vals_dict, c)
        @test vals_dict[c] == expected[c]
        @test get(vals_dict, c, nothing) == expected[c]
    end
    @test vals_dict[StaticParameter(p)] == 20  # a new, but identical (`===`) object
    for c in (zeros(3), StaticParameter([1.0]), sin)
        @test !haskey(vals_dict, c)
        @test get(vals_dict, c, nothing) === nothing
        @test_throws KeyError vals_dict[c]
    end

    _pwc_set_vals!(vals_dict, parameters, 3)
    @test [vals_dict[c] for c in controls] == [100, 200, 300, 400]

    @test isempty(_pwc_init_vals_dict(()))
    @test collect(_pwc_init_vals_dict(())) == []

end


@testset "prop_step! does not allocate" begin

    Ĥ₁ = SMatrix{3,3,ComplexF64}([0 1 0; 1 0 0; 0 0 0])
    Ĥ₂ = SMatrix{3,3,ComplexF64}([0 0 0; 0 0 1; 0 1 0])
    Ψ₀ = MVector{3,ComplexF64}(1, 0, 0)
    tlist = collect(range(0, 1; length = 11))
    for (ϵ₁, ϵ₂) in [
        (StaticParameter([1.0]), StaticParameter([2.0])),
        (collect(range(0, 1; length = 10)), collect(range(1, 2; length = 10)))
    ]
        Ĥ = hamiltonian((Ĥ₁, ϵ₁), (Ĥ₂, ϵ₂))
        propagator = init_prop(Ψ₀, Ĥ, tlist; method = Cheby)
        allocs_prop_step!(propagator)  # compile
        @test allocs_prop_step!(propagator) == 0
        # GRAPE uses views as the values
        pulsevals = rand(20)
        propagator.parameters = IdDict(
            c => view(pulsevals, (10*(l-1)+1):(10*l)) for
            (l, c) in enumerate(propagator.controls)
        )
        allocs_prop_step!(propagator)
        @test allocs_prop_step!(propagator) == 0
    end

end


@testset "changing propagator.parameters" begin

    # Every time step must use the current values in `propagator.parameters`,
    # no matter how they were changed

    rng = StableRNG(2873464638)
    N = 5
    tlist = collect(range(0, 1; length = 11))
    N_T = length(tlist) - 1
    Ĥ₀ = random_matrix(N; hermitian = true, spectral_radius = 1.0, rng)
    Ĥ₁ = random_matrix(N; hermitian = true, spectral_radius = 1.0, rng)
    Ĥ₂ = random_matrix(N; hermitian = true, spectral_radius = 1.0, rng)
    Ψ₀ = random_state_vector(N; rng)
    ϵ₁(t) = 0.0
    ϵ₂ = zeros(N_T)
    Ĥ = hamiltonian(Ĥ₀, (Ĥ₁, ϵ₁), (Ĥ₂, ϵ₂))
    pulse₁ = 2 .* rand(rng, N_T) .- 1
    pulse₂ = 2 .* rand(rng, N_T) .- 1
    Ψ_expected =
        propagate(Ψ₀, hamiltonian(Ĥ₀, (Ĥ₁, pulse₁), (Ĥ₂, pulse₂)), tlist; method = ExpProp)

    function propagate_steps!(propagator, before_step! = (n -> nothing))
        for n = 1:N_T
            before_step!(n)
            prop_step!(propagator)
        end
        return propagator.state
    end

    for (method, inplace) in [
        (Cheby, true),
        (Cheby, false),
        (Newton, true),
        (ExpProp, true),
        (ExpProp, false),
        (ExponentialUtilities, true),
        (ExponentialUtilities, false)
    ]

        kwargs = if (method ≡ Cheby)
            (; control_ranges = IdDict(ϵ₁ => (-1, 1), ϵ₂ => (-1, 1)))
        else
            (;)
        end
        new_propagator() = init_prop(Ψ₀, Ĥ, tlist; method, inplace, kwargs...)

        # New dict (as in Krotov)
        propagator = new_propagator()
        propagator.parameters = IdDict(ϵ₁ => pulse₁, ϵ₂ => pulse₂)
        @test norm(propagate_steps!(propagator) - Ψ_expected) < 1e-10

        # New vectors in the existing dict
        propagator = new_propagator()
        propagator.parameters[ϵ₁] = pulse₁
        propagator.parameters[ϵ₂] = pulse₂
        @test norm(propagate_steps!(propagator) - Ψ_expected) < 1e-10

        # Sequential update: mutate the value for an interval directly before
        # the propagation over that interval (as in Krotov)
        propagator = new_propagator()
        vals₁ = zeros(N_T)
        vals₂ = zeros(N_T)
        propagator.parameters = IdDict(ϵ₁ => vals₁, ϵ₂ => vals₂)
        Ψ = propagate_steps!(propagator, n -> begin
            vals₁[n] = pulse₁[n]
            vals₂[n] = pulse₂[n]
        end)
        @test norm(Ψ - Ψ_expected) < 1e-10

    end

end
