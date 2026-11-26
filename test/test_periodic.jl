@testset "Periodic boundary conditions" begin
    σ = 0.1
    a, b = 0.0, 2.0
    L = b - a
    y = collect(a:0.1:b)
    z = collect(a:0.1:b)
    U₀ = 1.0

    @testset "exact periodicity of the field" begin
        cases = (
            (true, [(SVector(0.0, 0.3, a), SVector(0.0, 0.3, b)),
                    (SVector(0.0, 1.1, a + 0.05), SVector(0.0, 1.1, b + 0.05)),
                    (SVector(0.0, 1.1, a - 0.05), SVector(0.0, 1.1, b - 0.05))]),
            (:y, [(SVector(0.0, a, 0.7), SVector(0.0, b, 0.7))]),
            ((:y, :z), [(SVector(0.0, a, a), SVector(0.0, b, b)),
                        (SVector(0.0, a, 0.7), SVector(0.0, b, 0.7)),
                        (SVector(0.0, 0.7, a), SVector(0.0, 0.7, b))]),
        )
        for (per, pairs) in cases
            Vb = VirtualBox(y, z, σ; periodic = per, rng = Xoshiro(40))
            Re, Ed = initialize_eddies(U₀, 0.1, Vb)
            for DFSEM in (false, true), (p1, p2) in pairs
                u1 = compute_fluct(p1, 0.01, Ed, U₀, Vb, Re; DFSEM)
                u2 = compute_fluct(p2, 0.01, Ed, U₀, Vb, Re; DFSEM)
                @test u1 ≈ u2 atol = 1e-12
            end
            # the boundary is not a dead zone: fluctuations are present there
            p1 = first(pairs)[1]
            @test any(norm(compute_uSEM(p1, initialize_eddies(Vb), Vb, Re)) > 0 for _ in 1:20)
        end

        # without periodicity the two sides of the domain differ
        Vb = VirtualBox(y, z, σ; rng = Xoshiro(41))
        Re, Ed = initialize_eddies(U₀, 0.1, Vb)
        pts1 = [SVector(0.0, yy, a) for yy in 0.1:0.2:1.9]
        pts2 = [SVector(0.0, yy, b) for yy in 0.1:0.2:1.9]
        @test compute_fluct(pts1, 0.01, Ed, U₀, Vb, Re) != compute_fluct(pts2, 0.01, Ed, U₀, Vb, Re)
    end

    @testset "periodic images" begin
        # a point outside the domain sees the field of its image inside the domain
        Vb = VirtualBox(y, z, σ; periodic = (:y, :z), rng = Xoshiro(42))
        Re, Ed = initialize_eddies(U₀, 0.1, Vb)
        p = SVector(0.0, 0.37, 1.21)
        u = compute_fluct(p, 0.01, Ed, U₀, Vb, Re)
        for (m, n) in ((1, 0), (0, -1), (2, 3), (-1, 1))
            @test compute_fluct(p + SVector(0.0, m * L, n * L), 0.01, Ed, U₀, Vb, Re) ≈ u atol = 1e-12
        end
    end

    @testset "statistics on the periodic boundary" begin
        # thanks to the images the prescribed stress is recovered right on the boundary
        Vb = VirtualBox(y, z, σ; periodic = true, rng = Xoshiro(43))
        for (method, p) in ((:SEM, SVector(0.0, 1.0, a)), (:DFSEM, SVector(0.0, 1.0, b)))
            C = mc_cov(method, R_AN, 8000; Vb = Vb, point = p)
            @test norm(C - R_AN) < 0.1 * norm(R_AN)
        end
        # eddies are generated inside one period only
        Ed = initialize_eddies(Vb)
        @test all(E -> a <= E.xᵢ[3] <= b, Ed)
        @test all(E -> a - σ <= E.xᵢ[2] <= b + σ, Ed)
    end

    @testset "divergence-free across the periodic boundary" begin
        rng = Xoshiro(44)
        Vb = VirtualBox(y, z, σ; periodic = (:y, :z), rng = rng)
        n = 0
        for _ in 1:40
            Ed = initialize_eddies(Vb)
            # points on the boundary: the central differences straddle it
            p = rand(rng, Bool) ? SVector(0.0, a, a + L * rand(rng)) : SVector(0.0, a + L * rand(rng), b)
            d = normalized_divergence(q -> compute_uDFSEM(q, Ed, Vb, R_AN), p)
            isnan(d) && continue
            n += 1
            @test d < 1e-5
        end
        @test n > 20
    end

    @testset "periodic in x (frozen turbulence)" begin
        x = collect(0.0:0.1:1.0)
        Lx = 1.0
        Vb = VirtualBox(x, y, z, σ; periodic = :x, rng = Xoshiro(45))
        @test Vb.X_start == 0.0 && Vb.X_end == Lx
        Re, Ed = initialize_eddies(U₀, 0.1, Vb)
        p = SVector(0.3, 1.0, 1.0)
        u0 = compute_fluct(p, 0.0, Ed, U₀, Vb, Re)
        @test compute_fluct(p + SVector(Lx, 0.0, 0.0), 0.0, Ed, U₀, Vb, Re) ≈ u0 atol = 1e-12
        @test compute_fluct(p - SVector(2Lx, 0.0, 0.0), 0.0, Ed, U₀, Vb, Re) ≈ u0 atol = 1e-12
        # Taylor's hypothesis: u(x, t) = u(x - U₀ t, 0)
        Vb0 = VirtualBox(x, y, z, σ; periodic = :x, rng = Xoshiro(45))
        Re0, Ed0 = initialize_eddies(U₀, 0.1, Vb0)
        @test Ed0 == Ed
        t = 0.25
        ut = compute_fluct(p, t, Ed, U₀, Vb, Re)
        @test ut ≈ compute_fluct(p - SVector(U₀ * t, 0.0, 0.0), 0.0, Ed0, U₀, Vb0, Re0) atol = 1e-10
        # after one period in time the same field comes back
        @test compute_fluct(p, Lx / U₀, Ed, U₀, Vb, Re) ≈ u0 atol = 1e-10
    end

    @testset "argument checks" begin
        @test_throws ArgumentError VirtualBox(y, z, 1.5; periodic = true)        # period 2 < 2σ = 3
        @test_throws ArgumentError VirtualBox(y, z, σ; periodic = :t)
    end
end
