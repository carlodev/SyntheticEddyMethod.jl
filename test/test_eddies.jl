@testset "Eddies" begin
    σ = 0.1
    y = collect(0.0:0.1:2.0)
    z = collect(0.0:0.1:2.0)

    @testset "initialisation" begin
        Vb = VirtualBox(y, z, σ; rng = Xoshiro(1))
        Ed = initialize_eddies(Vb)
        @test Ed isa Vector{SemEddy}
        @test isbitstype(SemEddy)
        @test length(Ed) == Vb.N
        @test all(E -> Vb.X_start <= E.xᵢ[1] <= Vb.X_end, Ed)
        @test all(E -> Vb.Y_start <= E.xᵢ[2] <= Vb.Y_end, Ed)
        @test all(E -> Vb.Z_start <= E.xᵢ[3] <= Vb.Z_end, Ed)
        @test all(E -> all(abs.(E.ϵᵢ) .== 1), Ed)
        @test all(E -> E.σ == Vb.σ, Ed)
        @test [E.eddy_num for E in Ed] == 1:Vb.N
        @test occursin("SemEddy(#1", sprint(show, Ed[1]))
        # plain vectors are converted
        E = SemEddy(7, [0.1, 0.1, 0.1], [0.0, 1.0, 2.0], [1, -1, 1])
        @test E.xᵢ isa SVector{3,Float64} && E.ϵᵢ == [1.0, -1.0, 1.0]

        # reproducible with a seeded generator
        @test initialize_eddies(VirtualBox(y, z, σ; rng = Xoshiro(1))) ==
              initialize_eddies(VirtualBox(y, z, σ; rng = Xoshiro(1)))

        # overriding the number of eddies
        Vb.N = 10
        @test length(initialize_eddies(Vb)) == 10
    end

    @testset "homogeneous isotropic wrapper" begin
        Vb = VirtualBox(y, z, σ; rng = Xoshiro(2))
        U₀, TI = 2.0, 0.1
        Re, Ed = initialize_eddies(U₀, TI, Vb)
        @test Re isa Matrix{Float64}
        @test Re == (U₀ * TI)^2 * I(3)
        @test length(Ed) == Vb.N
        @test_throws ErrorException initialize_eddies(U₀, TI, Vb; turbulence_type = :other)
    end

    @testset "convection of one eddy" begin
        Vb = VirtualBox(y, z, σ; rng = Xoshiro(3))
        E = SemEddy(1, Vb.σ, SVector(0.0, 1.0, 1.0), SVector(1.0, -1.0, 1.0))
        E1 = convect_eddy(0.05, E, 1.0, Vb)
        @test E1.xᵢ ≈ SVector(0.05, 1.0, 1.0)
        @test E1.ϵᵢ == E.ϵᵢ && E1.eddy_num == 1 && E1.σ == E.σ
        # leaving through X_end = 0.1: re-enters at X_start with the same overshoot, new y, z, ϵ
        E2 = convect_eddy(0.13, E, 1.0, Vb)
        @test E2.xᵢ[1] ≈ Vb.X_start + 0.03
        @test Vb.Y_start <= E2.xᵢ[2] <= Vb.Y_end && Vb.Z_start <= E2.xᵢ[3] <= Vb.Z_end
        @test all(abs.(E2.ϵᵢ) .== 1)
        # a very large step still lands inside the box
        E3 = convect_eddy(12.34, E, 1.0, Vb)
        @test Vb.X_start <= E3.xᵢ[1] < Vb.X_end
    end

    @testset "uniform streamwise density" begin
        # the re-injection scheme must keep the eddy density uniform along x
        Vb = VirtualBox(y, z, σ; rng = Xoshiro(4))
        Vb.N = 20_000
        Ed = initialize_eddies(Vb)
        for _ in 1:3000
            convect_eddies!(Ed, 0.01, 1.0, Vb)
        end
        xs = [E.xᵢ[1] for E in Ed]
        @test all(x -> Vb.X_start <= x < Vb.X_end, xs)
        @test abs(mean(xs)) < 0.005                      # box centre is 0, half-width σ = 0.1
        edges = range(Vb.X_start, Vb.X_end; length = 6)
        counts = [count(x -> edges[j] <= x < edges[j + 1], xs) for j in 1:5]
        @test all(c -> abs(c - 4000) < 300, counts)
    end

    @testset "periodic x keeps the eddies" begin
        x = collect(0.0:0.1:1.0)
        Vb = VirtualBox(x, y, z, σ; periodic = :x, rng = Xoshiro(5))
        Ed = initialize_eddies(Vb)
        Ed0 = copy(Ed)
        convect_eddies!(Ed, 0.37, 1.0, Vb)
        @test all(i -> Ed[i].ϵᵢ == Ed0[i].ϵᵢ, eachindex(Ed))
        @test all(i -> (Ed[i].xᵢ[2], Ed[i].xᵢ[3]) == (Ed0[i].xᵢ[2], Ed0[i].xᵢ[3]), eachindex(Ed))
        @test all(i -> isapprox(Ed[i].xᵢ[1], Vb.X_start + mod(Ed0[i].xᵢ[1] + 0.37 - Vb.X_start, 1.0); atol = 1e-12), eachindex(Ed))
        # one full period brings every eddy back
        convect_eddies!(Ed, 1.0 - 0.37, 1.0, Vb)
        @test all(i -> isapprox(Ed[i].xᵢ[1], Ed0[i].xᵢ[1]; atol = 1e-12), eachindex(Ed))
    end

    @testset "time bookkeeping in compute_fluct" begin
        Vb = VirtualBox(y, z, σ; rng = Xoshiro(6))
        Re, Ed = initialize_eddies(1.0, 0.1, Vb)
        pts = create_vector_points(0.0, y, z)
        U1 = compute_fluct(pts, 0.0, Ed, 1.0, Vb, Re)
        @test Vb.T == 0.0
        @test compute_fluct(pts, 0.0, Ed, 1.0, Vb, Re) == U1        # same time, same field
        U2 = compute_fluct(pts, 0.01, Ed, 1.0, Vb, Re)
        @test Vb.T == 0.01
        @test U2 != U1                                               # eddies moved
        Ed_snapshot = copy(Ed)
        compute_fluct(pts, 0.005, Ed, 1.0, Vb, Re)                   # earlier time: no convection
        @test Vb.T == 0.01 && Ed == Ed_snapshot
    end
end
