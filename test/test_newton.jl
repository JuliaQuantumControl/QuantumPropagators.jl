# SPDX-FileCopyrightText: © 2021 Michael Goerz <mail@michaelgoerz.net>
#
# SPDX-License-Identifier: MIT

using Test
using LinearAlgebra
using QuantumPropagators
using QuantumPropagators.Newton
using QuantumPropagators: ExpProp
using StableRNGs: StableRNG
using QuantumControlTestUtils.RandomObjects: random_matrix, random_state_vector

@testset "random Hermitian" begin

    SERIALIZATION = 0
    SERIALIZE_NUMPY = true
    # A normal test run is with SERIALIZATION = 0. This uses a random
    # Hamiltonian and initial state
    # Set NORMALIZATION = 1 to write the random Hamiltonian and initial state
    # to disk, and then NORMALIZATION = 2 to load it from disk (ensuring a
    # reproducible test run.
    # In combination with NORMALIZATION = 1, if SERIALIZE_NUMPY is true, the
    # Hamiltonian and initial state will also be dumped into a numpy (.npy)
    # file, which then can be read into the test_newton.py script.

    precision = 1e-10

    # Input
    N = 1000
    ρ = 10  # approximate spectral radius

    dt = 0.5

    if SERIALIZATION < 2
        H = random_matrix(N; spectral_radius = ρ, hermitian = true)
        Ψ₀ = random_state_vector(N)
    end

    if SERIALIZATION == 1
        serialize("test/H.dump", H)
        serialize("test/psi0.dump", Ψ₀)
        if SERIALIZE_NUMPY
            using PyCall
            np = pyimport("numpy")
            # write numpy dump files psi0.npy, H.npy;
            # can be loaded with `np.load`
            np.save("test/psi0", Ψ₀)
            np.save("test/H", H)
        end
    end
    if SERIALIZATION == 2
        H = deserialize("test/H.dump")
        Ψ₀ = deserialize("test/psi0.dump")
    end

    @test norm(Ψ₀) ≈ 1

    # Expected
    U = exp(-im * H * dt)
    @test norm(U * U' - one(U)) < precision  # U is unitary
    Ψ_out_expected = U * Ψ₀
    @test norm(Ψ_out_expected) ≈ 1

    Ψ = copy(Ψ₀)
    wrk = NewtonWrk(Ψ₀; m_max = 5)
    newton!(Ψ, H, dt, wrk; max_restarts = 200)
    Ψ_out = copy(Ψ)
    @test norm(Ψ_out) ≈ 1

    # Comparison
    @test norm(Ψ_out - Ψ_out_expected) < precision

end


@testset "random non-Hermitian" begin

    SERIALIZATION = 0
    SERIALIZE_NUMPY = true
    # A normal test run is with SERIALIZATION = 0. This uses a random
    # Hamiltonian and initial state
    # Set NORMALIZATION = 1 to write the random Hamiltonian and initial state
    # to disk, and then NORMALIZATION = 2 to load it from disk (ensuring a
    # reproducible test run.
    # In combination with NORMALIZATION = 1, if SERIALIZE_NUMPY is true, the
    # Hamiltonian and initial state will also be dumped into a numpy (.npy)
    # file, which then can be read into the test_newton.py script.

    precision = 1e-10

    # Input
    N = 1000
    ρ = 10  # approximate spectral radius

    dt = 0.5

    if SERIALIZATION < 2
        H = random_matrix(N; spectral_radius = ρ)
        Ψ₀ = random_state_vector(N)
    end

    if SERIALIZATION == 1
        serialize("test/H.dump", H)
        serialize("test/psi0.dump", Ψ₀)
        if SERIALIZE_NUMPY
            using PyCall
            np = pyimport("numpy")
            # write numpy dump files psi0.npy, H.npy;
            # can be loaded with `np.load`
            np.save("test/psi0", Ψ₀)
            np.save("test/H", H)
        end
    end
    if SERIALIZATION == 2
        H = deserialize("test/H.dump")
        Ψ₀ = deserialize("test/psi0.dump")
    end

    @test norm(Ψ₀) ≈ 1

    # Expected
    U = exp(-im * H * dt)
    Ψ_out_expected = U * Ψ₀

    Ψ = copy(Ψ₀)
    wrk = NewtonWrk(Ψ₀; m_max = 50)
    newton!(Ψ, H, dt, wrk; max_restarts = 200)
    Ψ_out = copy(Ψ)

    # Comparison
    @test norm(Ψ_out - Ψ_out_expected) < precision

end


@testset "random sparse Liouvillian" begin

    SERIALIZATION = 0
    # A normal test run is with SERIALIZATION = 0. This uses a random
    # Hamiltonian and initial state
    # Set NORMALIZATION = 1 to write the random Hamiltonian and initial state
    # to disk, and then NORMALIZATION = 2 to load it from disk (ensuring a
    # reproducible test run.

    precision = 1e-10

    # Input
    N = 32
    ρ = 10  # approximate spectral radius
    density = 0.5

    dt = 0.5

    if SERIALIZATION < 2
        L = random_matrix(N^2; spectral_radius = ρ, density)
        Ψ₀ = random_state_vector(N)
        ρ₀ = reshape(Ψ₀ * Ψ₀', :)
    end

    if SERIALIZATION == 1
        serialize("test/H.dump", L)
        serialize("test/rho0.dump", ρ₀)
    end
    if SERIALIZATION == 2
        L = deserialize("test/H.dump")
        ρ₀ = deserialize("test/psi0.dump")
    end

    @test tr(reshape(ρ₀, (N, N))) ≈ 1

    # Expected
    U = exp(Array(L * dt))
    ρ_out_expected = U * ρ₀

    ρ = copy(ρ₀)
    wrk = NewtonWrk(ρ₀; m_max = 50)
    newton!(ρ, L, dt, wrk; max_restarts = 20, func = (L_dt -> exp(L_dt)))
    ρ_out = copy(ρ)

    # Comparison
    @test norm(ρ_out - ρ_out_expected) < precision

end


@testset "small systems" begin

    rng = StableRNG(2718281)

    for N in (2, 3, 4), hermitian in (true, false), ρ in (0.01, 1.0, 10.0)
        H = random_matrix(N; spectral_radius = ρ, hermitian, rng)
        Ψ₀ = random_state_vector(N; rng)
        Ψ = copy(Ψ₀)
        newton!(Ψ, H, 0.5, NewtonWrk(Ψ₀))
        @test norm(Ψ - exp(-im * H * 0.5) * Ψ₀) < 1e-10 * norm(Ψ)
    end

    # Degenerate levels, and an initial eigenstate: the Krylov space has fewer
    # dimensions than the state space
    Ψ₀ = ComplexF64[0.6, 0.0, 0.8im]
    for H in (diagm(ComplexF64[1, 1, 2]), diagm(ComplexF64[1, 2, 1]))
        Ψ = copy(Ψ₀)
        newton!(Ψ, H, 0.5, NewtonWrk(Ψ₀))
        @test norm(Ψ - exp(-im * H * 0.5) * Ψ₀) < 1e-12
    end

    for N in (2, 3)
        H = hamiltonian(
            random_matrix(N; spectral_radius = 1.0, hermitian = true, rng),
            (random_matrix(N; spectral_radius = 1.0, hermitian = true, rng), t -> cos(t))
        )
        Ψ₀ = random_state_vector(N; rng)
        tlist = collect(range(0, 10; length = 101))
        Ψ = propagate(Ψ₀, H, tlist; method = Newton)
        @test norm(Ψ - propagate(Ψ₀, H, tlist; method = ExpProp)) < 1e-10
    end

    # A custom `func` takes only scalars, and always uses the Newton series
    for N in (2, 3)
        H = random_matrix(N; spectral_radius = 1.0, rng)
        Ψ₀ = random_state_vector(N; rng)
        Ψ = copy(Ψ₀)
        newton!(Ψ, H, 0.5, NewtonWrk(Ψ₀); func = (z::Number -> exp(-1im * z)))
        @test norm(Ψ - exp(-im * H * 0.5) * Ψ₀) < 1e-10 * norm(Ψ)
    end

    msg = "Newton propagation requires state dimension > 1"
    @test_throws ErrorException(msg) NewtonWrk(ComplexF64[1])
    msg = "Newton propagation requires m_max > 2"
    @test_throws ErrorException(msg) NewtonWrk(ComplexF64[1, 0, 0]; m_max = 2)

end


@testset "coalescing eigenvalues" begin

    # Matrices that cannot be diagonalized, like the effective Hamiltonian of a
    # critically damped qubit

    H_damped = ComplexF64[0 1; 1 -2im]
    H_embedded = ComplexF64[0 1 0 0; 1 -2im 0 0; 0 0 1 0; 0 0 0 2]
    H_jordan = ComplexF64[1 1 0; 0 1 1; 0 0 1]
    for (H, Ψ₀) in (
        (H_damped, ComplexF64[1, 0]),
        (ComplexF64[0 1; 0 0], ComplexF64[0, 1]),
        (H_jordan, ComplexF64[0, 0, 1]),
        (H_embedded, ComplexF64[1, 0, 0, 0]),
        (H_embedded, ComplexF64[0.5, 0.5, 0.5, 0.5]),
    )
        for dt in (0.01, 0.5, 2.0)
            Ψ = copy(Ψ₀)
            newton!(Ψ, H, dt, NewtonWrk(Ψ₀))
            @test norm(Ψ - exp(-im * H * dt) * Ψ₀) < 1e-11
        end
    end

    # In a random basis, and with a large norm, the space that is spanned by the
    # Arnoldi vectors is invariant only up to rounding errors
    rng = StableRNG(5772156)
    for (H_block, N) in ((H_damped, 4), (H_damped, 20), (H_jordan, 20)), c in (1, 30, 1e6)
        n = size(H_block, 1)
        for _ = 1:20
            V = Matrix(qr(randn(rng, ComplexF64, N, N)).Q)
            H_diag = diagm(ComplexF64.(range(1, 3; length = N)))
            H_diag[1:n, 1:n] .= H_block
            H = c * (V * H_diag * V')
            Ψ₀ = V[:, n]
            Ψ = copy(Ψ₀)
            newton!(Ψ, H, 0.5 / c, NewtonWrk(Ψ₀))
            @test norm(Ψ - V * exp(-0.5im * H_diag)[:, n]) < 1e-11
        end
    end

    Ψ₀ = ComplexF64[1, 0]
    tlist = collect(range(0, 5; length = 101))
    Ψ = propagate(Ψ₀, H_damped, tlist; method = Newton)
    @test norm(Ψ - propagate(Ψ₀, H_damped, tlist; method = ExpProp)) < 1e-12

end
