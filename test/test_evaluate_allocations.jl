# SPDX-FileCopyrightText: © 2026 Michael Goerz <mail@michaelgoerz.net>
#
# SPDX-License-Identifier: MIT

using Test
using LinearAlgebra: norm
using OrdinaryDiffEq: OrdinaryDiffEq
using StaticArrays: SMatrix, SVector
using StableRNGs: StableRNG
using QuantumControlTestUtils.RandomObjects: random_matrix, random_state_vector
using QuantumPropagators: hamiltonian, ode_function, init_prop, propagate
using QuantumPropagators.Generators: Operator
using QuantumPropagators.Controls: evaluate, evaluate!, StaticParameter, _NO_VALS
using QuantumPropagators.Amplitudes: ShapedAmplitude

# `C` type parameter: Julia does not specialize on a `::Function` argument that
# is only passed through, which would add a spurious allocation
allocs_tn(c::C, tlist, n; kw...) where {C} = @allocated evaluate(c, tlist, n; kw...)
allocs_t(c::C, t; kw...) where {C} = @allocated evaluate(c, t; kw...)

@testset "Non-allocating evaluate" begin
    tlist = collect(range(0, 1; length = 11))
    f = t -> 2.0 * t
    sp = StaticParameter([1.0])
    v = collect(range(0, 1; length = 10))
    ampl = ShapedAmplitude(sp; shape = t -> 1.0)
    empty_dict = IdDict{Function,Float64}()
    for c in (f, sp, v, ampl)
        allocs_tn(c, tlist, 2)  # compile
        @test allocs_tn(c, tlist, 2) == 0
    end
    for c in (f, sp, ampl)
        allocs_t(c, 0.5)
        @test allocs_t(c, 0.5) == 0
        allocs_t(c, 0.5; vals_dict = empty_dict)
        @test allocs_t(c, 0.5; vals_dict = empty_dict) == 0
    end
end


# Amplitudes of a concrete type (unlike closures, every instance of a callable
# struct has the same type)
struct CosAmpl <: Function
    ω::Float64
end
(a::CosAmpl)(t) = cos(a.ω * t)

struct CisAmpl <: Function
    ω::Float64
end
(a::CisAmpl)(t) = cis(a.ω * t)

# Allocations of the `Operator` that `evaluate(::Generator)` returns
allocs_operator(ops, coeffs) = @allocated Operator(ops, copy(coeffs))


@testset "Type-stable evaluate(::Generator)" begin
    rng = StableRNG(1386403456)
    N = 4
    tlist = collect(range(0, 1; length = 11))
    H₀ = random_matrix(N; hermitian = true, rng)
    H₁ = random_matrix(N; hermitian = true, rng)
    H₂ = random_matrix(N; hermitian = true, rng)
    ϵ₁ = rand(rng, length(tlist) - 1)
    ϵ₂ = rand(rng, length(tlist) - 1)
    S = rand(rng, length(tlist) - 1)

    H = hamiltonian(H₀, (H₁, CosAmpl(1.0)), (H₂, CosAmpl(2.0)))
    Op = @inferred evaluate(H, 0.5)
    @test Op isa Operator{Matrix{ComplexF64},Float64}
    @test Op.coeffs == [cos(0.5), cos(1.0)]
    @test (@inferred evaluate(H, tlist, 2)) isa Operator{Matrix{ComplexF64},Float64}
    vals_dict = IdDict{Any,Float64}(H.amplitudes[1] => 1.5)
    Op = @inferred evaluate(H, 0.5; vals_dict)
    @test Op.coeffs == [1.5, cos(1.0)]
    allocs_t(H, 0.5)  # compile
    allocs_operator(H.ops, Op.coeffs)
    @test allocs_t(H, 0.5) <= allocs_operator(H.ops, Op.coeffs)

    H = hamiltonian(H₀, (H₁, ϵ₁), (H₂, ϵ₂))
    Op = @inferred evaluate(H, tlist, 2)
    @test Op.coeffs == [ϵ₁[2], ϵ₂[2]]
    allocs_tn(H, tlist, 2)
    @test allocs_tn(H, tlist, 2) <= allocs_operator(H.ops, Op.coeffs)

    H = hamiltonian(
        H₀,
        (H₁, ShapedAmplitude(ϵ₁; shape = S)),
        (H₂, ShapedAmplitude(ϵ₂; shape = S))
    )
    Op = @inferred evaluate(H, tlist, 2)
    @test Op.coeffs == [ϵ₁[2] * S[2], ϵ₂[2] * S[2]]

    # Every evaluation has its own `coeffs`, which `evaluate!` may mutate
    H = hamiltonian(H₀, (H₁, CosAmpl(1.0)), (H₂, CosAmpl(2.0)))
    Op1 = evaluate(H, 0.5)
    Op2 = evaluate(H, 0.5)
    @test Op1.ops ≡ H.ops
    @test Op1.coeffs ≢ Op2.coeffs
    evaluate!(Op2, H, 0.0)
    @test Op1.coeffs == [cos(0.5), cos(1.0)]
    @test Op2.coeffs == [1.0, 1.0]
end


@testset "evaluate(::Generator) promotes coefficients" begin
    rng = StableRNG(1386403456)
    N = 4
    H₀ = random_matrix(N; hermitian = true, rng)
    H₁ = random_matrix(N; hermitian = true, rng)
    H₂ = random_matrix(N; hermitian = true, rng)
    H₃ = random_matrix(N; hermitian = true, rng)

    # Real and complex: `ComplexF64`, not `Number`
    H = hamiltonian(H₀, (H₁, CosAmpl(1.0)), (H₂, CisAmpl(2.0)))
    Op = evaluate(H, 0.5)
    @test Op isa Operator{Matrix{ComplexF64},ComplexF64}
    @test Op.coeffs == [cos(0.5), cis(1.0)]
    H = hamiltonian(H₀, (H₁, CisAmpl(2.0)), (H₂, CosAmpl(1.0)))
    @test evaluate(H, 0.5).coeffs isa Vector{ComplexF64}

    # Widening after the second coefficient
    H = hamiltonian(H₀, (H₁, CosAmpl(1.0)), (H₂, CosAmpl(2.0)), (H₃, CisAmpl(3.0)))
    Op = evaluate(H, 0.5)
    @test Op.coeffs isa Vector{ComplexF64}
    @test Op.coeffs == [cos(0.5), cos(1.0), cis(1.5)]

    # Integer and float: `Float64`, not `Real`
    H = hamiltonian(H₀, (H₁, t -> 1), (H₂, t -> 2.0 * t))
    Op = evaluate(H, 0.5)
    @test Op.coeffs isa Vector{Float64}
    @test Op.coeffs == [1.0, 1.0]

    # Closures (an abstract amplitude type) of the same return type
    H = hamiltonian(H₀, (H₁, t -> cos(t)), (H₂, t -> sin(t)))
    Op = evaluate(H, 0.5)
    @test Op.coeffs isa Vector{Float64}
    @test Op.coeffs == [cos(0.5), sin(0.5)]
end


@testset "Type-stable not-in-place ODE function" begin
    rng = StableRNG(1386403456)
    tlist = collect(range(0, 1; length = 11))
    σx = SMatrix{2,2,ComplexF64}([0 1; 1 0])
    σz = SMatrix{2,2,ComplexF64}([1 0; 0 -1])
    σy = SMatrix{2,2,ComplexF64}([0 -im; im 0])
    H = hamiltonian(σz, (σx, CosAmpl(1.0)), (σy, CosAmpl(2.0)))
    Ψ = SVector{2}(random_state_vector(2; rng))

    f = ode_function(H, tlist)
    @test (@inferred f(Ψ, _NO_VALS, 0.5)) isa SVector{2,ComplexF64}

    propagator = init_prop(Ψ, H, tlist; method = OrdinaryDiffEq, inplace = false)
    integrator = propagator.integrator
    @test (@inferred integrator.f.f(Ψ, integrator.p, 0.5)) isa SVector{2,ComplexF64}

    Ψ_out = propagate(Ψ, H, tlist; method = OrdinaryDiffEq, inplace = false)
    Ψ_out_inplace = propagate(
        Vector(Ψ),
        hamiltonian(Matrix(σz), (Matrix(σx), CosAmpl(1.0)), (Matrix(σy), CosAmpl(2.0))),
        tlist;
        method = OrdinaryDiffEq,
        inplace = true
    )
    @test Ψ_out isa SVector{2,ComplexF64}
    @test norm(Ψ_out - Ψ_out_inplace) < 1e-6
end


# `G` type parameter: see `allocs_tn` above
allocs_inplace_tn(op, G::GT, tlist, n) where {GT} = @allocated evaluate!(op, G, tlist, n)
allocs_inplace_t(op, G::GT, t) where {GT} = @allocated evaluate!(op, G, t)

@testset "Non-allocating evaluate!" begin
    rng = StableRNG(1386403456)
    N = 4
    tlist = collect(range(0, 1; length = 11))
    H₀ = random_matrix(N; hermitian = true, rng)
    H₁ = random_matrix(N; hermitian = true, rng)
    H₂ = random_matrix(N; hermitian = true, rng)
    ϵ = rand(rng, length(tlist) - 1)
    S = rand(rng, length(tlist) - 1)
    Op = Operator([H₀, H₁], [1.0, 2.0])
    # (generator, whether it can be evaluated for a time `t`)
    generators = [
        (hamiltonian(H₀, (H₁, ϵ), (H₂, copy(ϵ))), false),
        (hamiltonian(H₀, (H₁, CosAmpl(1.0)), (H₂, CosAmpl(2.0))), true),
        (hamiltonian(H₀, (H₁, ShapedAmplitude(ϵ; shape = S))), false),
        (hamiltonian(H₀, (H₁, StaticParameter([0.5]))), true),
        ((H₀, (H₁, ϵ)), false),
        ((H₀, (H₁, CosAmpl(1.0))), true),
        (H₀, true),
        (Op, true),
        (2.0 * Op, true),
    ]
    for (G, has_t) in generators
        op = evaluate(G, tlist, 1)
        allocs_inplace_tn(op, G, tlist, 2)  # compile
        @test allocs_inplace_tn(op, G, tlist, 2) == 0
        if has_t
            allocs_inplace_t(op, G, 0.5)
            @test allocs_inplace_t(op, G, 0.5) == 0
        end
    end
end
