@testset "Fluctuations" begin
    σ = 0.1
    a, b = 0.0, 2.0
    y = collect(a:0.1:b)
    z = collect(a:0.1:b)
    U₀ = 1.0

    @testset "types, mean flow and consistency" begin
        Vb = VirtualBox(y, z, σ; rng = Xoshiro(10))
        Re, Ed = initialize_eddies(U₀, 0.1, Vb)
        p = [0.0, 1.0, 1.0]
        u = compute_fluct(p, 0.01, Ed, U₀, Vb, Re)
        @test u isa SVector{3,Float64}
        @test compute_fluct(SVector{3}(p), 0.01, Ed, U₀, Vb, Re) == u
        @test compute_uSEM(p, Ed, Vb, Re) + SVector(U₀, 0.0, 0.0) == u

        pts = create_vector_points(0.0, y, z)
        U = compute_fluct(pts, 0.02, Ed, U₀, Vb, Re)
        @test U isa Vector{SVector{3,Float64}} && length(U) == length(pts)
        # the vector version (threaded) equals the point-wise version
        @test U == [compute_fluct(q, 0.02, Ed, U₀, Vb, Re) for q in pts]
        Ud = compute_fluct(pts, 0.03, Ed, U₀, Vb, Re; DFSEM = true)
        @test Ud == [compute_fluct(q, 0.03, Ed, U₀, Vb, Re; DFSEM = true) for q in pts]
        @test compute_uDFSEM(pts, Ed, Vb, Re) == [compute_uDFSEM(q, Ed, Vb, Re) for q in pts]
        # plain Vector{Vector{Float64}} input is accepted too
        @test compute_fluct([[0.0, 1.0, 1.0], [0.0, 0.5, 0.5]], 0.03, Ed, U₀, Vb, Re) ==
              [compute_fluct(pts[findfirst(==(SVector(0.0, 1.0, 1.0)), pts)], 0.03, Ed, U₀, Vb, Re),
               compute_fluct(SVector(0.0, 0.5, 0.5), 0.03, Ed, U₀, Vb, Re)]

        # the mean flow is U₀ along x
        m = sum(U) / length(U)
        @test abs(m[1] - U₀) < 0.05 && abs(m[2]) < 0.05 && abs(m[3]) < 0.05
        # far from every eddy, or with zero stress, only the mean flow is left
        @test compute_fluct([5.0, 1.0, 1.0], 0.03, Ed, U₀, Vb, Re) == SVector(U₀, 0.0, 0.0)
        @test compute_fluct(p, 0.03, Ed, U₀, Vb, zeros(3, 3)) == SVector(U₀, 0.0, 0.0)
        @test compute_fluct(p, 0.03, Ed, U₀, Vb, zeros(3, 3); DFSEM = true) == SVector(U₀, 0.0, 0.0)

        # the kernels do not allocate
        ps = SVector(0.0, 1.0, 1.0)
        alloc_uSEM(ps, Ed, Vb, Re)
        alloc_uDFSEM(ps, Ed, Vb, Re)
        @test alloc_uSEM(ps, Ed, Vb, Re) == 0
        @test alloc_uDFSEM(ps, Ed, Vb, Re) == 0

        # helpers
        @test compute_rk([1.0, 2.0, 3.0], [0.5, 0.5, 0.5]) == SVector(0.5, 1.5, 2.5)
        @test compute_kp(R_AN) ≈ 0.5 * tr(R_AN)
        @test compute_kp([1.0, 2.0, 3.0]) == 3.0
    end

    @testset "second-order statistics (Monte Carlo)" begin
        Vb = VirtualBox(y, z, σ; rng = Xoshiro(11))
        p = SVector(0.0, 1.0, 1.0)
        M = 8000
        cases = (("SEM tent isotropic", :SEM, R_ISO, tent_fun),
                 ("SEM tent anisotropic", :SEM, R_AN, tent_fun),
                 ("SEM step anisotropic", :SEM, R_AN, step_fun),
                 ("SEM gauss anisotropic", :SEM, R_AN, trunc_gauss_fun),
                 ("DFSEM isotropic", :DFSEM, R_ISO, DFSEM_fun),
                 ("DFSEM anisotropic", :DFSEM, R_AN, DFSEM_fun))
        for (name, method, R, shape) in cases
            @testset "$name" begin
                Vbs = VirtualBox(y, z, σ; shape_fun = shape, rng = Vb.rng)
                C = mc_cov(method, R, M; Vb = Vbs, point = p)
                @test norm(C - R) < 0.1 * norm(R)
                for i in 1:3
                    @test C[i, i] ≈ R[i, i] rtol = 0.15
                end
                if R === R_AN
                    @test C[1, 2] ≈ R[1, 2] rtol = 0.3      # shear stress reproduced
                end
            end
        end
    end

    @testset "time series (turbulence intensity)" begin
        # the standard deviation of the signal in one point approaches U₀ TI
        Nt = 2000
        dt = 0.01
        for (TI, shape, DFSEM) in ((0.1, tent_fun, false), (0.01, tent_fun, false), (0.05, step_fun, false),
                                   (0.05, trunc_gauss_fun, false), (0.05, tent_fun, true))
            Vb = VirtualBox(collect(0.0:0.1:5.0), collect(0.0:0.1:5.0), σ; shape_fun = shape, rng = Xoshiro(12))
            Re, Ed = initialize_eddies(U₀, TI, Vb)
            p = SVector(0.0, 2.5, 2.5)
            U = zeros(Nt, 3)
            for i in 1:Nt
                U[i, :] = compute_fluct(p, (i - 1) * dt, Ed, U₀, Vb, Re; DFSEM)
            end
            @test abs(mean(U[:, 1]) - U₀) < 0.5 * TI
            @test mean(std(U; dims = 1)) ≈ U₀ * TI rtol = 0.2
        end
    end

    @testset "divergence-free DFSEM" begin
        rng = Xoshiro(13)
        for (per, R) in ((false, R_ISO), (false, R_AN), ((:y, :z), R_AN), (true, R_ISO))
            Vb = VirtualBox(y, z, σ; periodic = per, rng = rng)
            n = 0
            for _ in 1:40
                Ed = initialize_eddies(Vb)
                d = normalized_divergence(q -> compute_uDFSEM(q, Ed, Vb, R), rand_point(rng, a, b))
                isnan(d) && continue
                n += 1
                @test d < 1e-5
            end
            @test n > 20
        end
        # the SEM is not divergence-free (sanity check of the test itself)
        Vb = VirtualBox(y, z, σ; rng = rng)
        Ed = initialize_eddies(Vb)
        ds = filter(!isnan, [normalized_divergence(q -> compute_uSEM(q, Ed, Vb, R_ISO), rand_point(rng, a, b)) for _ in 1:40])
        @test maximum(ds) > 1e-2
        # spherical eddies are required
        Vba = VirtualBox([0.0], y, z, [0.1, 0.05, 0.2]; rng = rng)
        Eda = initialize_eddies(Vba)
        @test_throws ArgumentError compute_uDFSEM(SVector(0.0, 1.0, 1.0), Eda, Vba, R_ISO)
        @test_throws ArgumentError compute_fluct(create_vector_points(0.0, y, z), 0.01, Eda, U₀, Vba, R_ISO; DFSEM = true)
    end

    @testset "DFSEM principal axes" begin
        V, s = compute_RL(R_AN)
        λ = eigvals(Symmetric(R_AN))
        k = compute_kp(R_AN)
        @test V' * V ≈ I(3) atol = 1e-12
        @test V * Diagonal(λ) * V' ≈ R_AN
        @test sort(s) ≈ sort(sqrt.(2 .* (k .- λ)))
        ϵ = SVector(1.0, -1.0, 1.0)
        @test compute_α((V, s), ϵ) ≈ V * (ϵ .* s)
        # <α αᵀ> over the 8 sign combinations is V diag(s²) Vᵀ: the shear stresses are carried
        Σ = sum(compute_α((V, s), SVector(e1, e2, e3)) * compute_α((V, s), SVector(e1, e2, e3))'
                for e1 in (-1.0, 1.0), e2 in (-1.0, 1.0), e3 in (-1.0, 1.0)) / 8
        @test Σ ≈ V * Diagonal(s .^ 2) * V'
        # an eigenvalue larger than k cannot be reproduced: its scale is clipped (with a warning)
        Rbad = Diagonal([1.0, 0.1, 0.1])
        Vb_, sb = @test_logs (:warn, r"cannot reproduce") match_mode = :any compute_RL(Rbad)
        @test minimum(sb) == 0.0
        @test count(iszero, sb) == 1
    end

    @testset "interpolated Reynolds stress" begin
        Re2 = get_reynolds_stress_from_file(joinpath(@__DIR__, "Data", "Re_ch.xlsx"); dims = (:Z, :Y))
        Vb = VirtualBox(collect(0.2:0.1:1.8), collect(0.2:0.1:6.0), σ; rng = Xoshiro(14))
        Ed = initialize_eddies(Vb)
        pts = [[0.0, 0.2, 3.0], [0.0, 0.9, 4.0]]
        u = compute_fluct(pts, 0.01, Ed, U₀, Vb, Re2)
        @test u isa Vector{SVector{3,Float64}} && length(u) == 2
        ud = compute_fluct(pts, 0.02, Ed, U₀, Vb, Re2; DFSEM = true)
        @test ud isa Vector{SVector{3,Float64}} && length(ud) == 2
        # the local statistics follow the local tensor
        p = SVector(0.0, 0.9, 4.0)
        Rp = Reynolds_stress_point(p, Re2)
        for method in (:SEM, :DFSEM)
            C = mc_cov(method, Re2, 8000; Vb = Vb, point = p)
            @test norm(C - Rp) < 0.1 * norm(Rp)
        end
    end
end
