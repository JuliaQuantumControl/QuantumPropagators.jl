# SPDX-FileCopyrightText: © 2021 Michael Goerz <mail@michaelgoerz.net>
#
# SPDX-License-Identifier: MIT

using Test
using LinearAlgebra
using QuantumPropagators
using QuantumPropagators.Newton
using QuantumControlTestUtils.RandomObjects: random_matrix, random_state_vector

@testset "eigenstates that are not normalized" begin

    dt = 0.5
    for λ in (2.0, 2.0 - 0.3im), c in (1.0, 3.0, 0.1im)
        H = diagm(ComplexF64[1, λ, 3, 4])
        Ψ₀ = ComplexF64[0, c, 0, 0]
        Ψ = copy(Ψ₀)
        newton!(Ψ, H, dt, NewtonWrk(Ψ₀))
        @test norm(Ψ - exp(-im * λ * dt) * Ψ₀) < 1e-13
    end

    # A decaying eigenstate is normalized only in the first time step
    λ = 2.0 - 0.3im
    H = diagm(ComplexF64[1, λ, 3, 4])
    Ψ₀ = ComplexF64[0, 1, 0, 0]
    tlist = collect(range(0, 5; length = 11))
    Ψ = propagate(Ψ₀, H, tlist; method = Newton)
    @test norm(Ψ - exp(-im * λ * tlist[end]) * Ψ₀) < 1e-12

end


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
