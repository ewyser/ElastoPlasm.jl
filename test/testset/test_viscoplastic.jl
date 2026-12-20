@testset "+ $(basename(@__FILE__))" verbose = true begin
    # viscoplastic regularization of the return maps (stab.eta_vp; Perzyna, Popov et al. 2025, Eqs 11-12, by
    # backward Euler): the returned stress stays Hv·Δλ outside the yield surface, Hv = η_vp/Δt
    EP = ElastoPlasm
    Hv = 5.0e3
    first_problem(c) = (D = discretize(c); S = sequence(c); EP.period_problem(D, S, 1, EP.period_kind(S.periods[1])))
    @testset "von Mises" begin
        c   = example("block", [16, 9]; plot=(; status=false))
        cmp = discretize(c).mpts.s.cmp[1]
        τ   = EP.KirchhoffStress(-1.0e4, EP.SVector(4.0e4, -1.0e4, -3.0e4, 0.0, 0.0, 2.0e4))   # beyond κ = √2·c₀
        n0  = EP._yield_normal(τ.dev)[1]
        Δλ, dev = EP._vonmises_return_map(τ, EP.MVector(0.0, 0.0), cmp, Hv, 1e-9, 20)
        @test EP._yield_normal(dev)[1] - √2 * cmp.c₀ ≈ Hv * Δλ                    # the overstress
        @test Δλ ≈ (n0 - √2 * cmp.c₀) / (2cmp.Gc + Hv)                            # perfect plasticity: closed form
        Δλ0, dev0 = EP._vonmises_return_map(τ, EP.MVector(0.0, 0.0), cmp, 0.0, 1e-9, 20)
        @test EP._yield_normal(dev0)[1] ≈ √2 * cmp.c₀ && Δλ0 > Δλ                 # rate-independent limit
    end
    @testset "Drucker–Prager" begin
        c   = example("collapse", [16, 8]; plot=(; status=false))
        cmp = discretize(c).mpts.s.cmp[1]
        τ   = EP.KirchhoffStress(1.0e4, EP.SVector(4.0e4, -1.0e4, -3.0e4, 0.0, 0.0, 2.0e4))
        η, ηB, ξ = EP.materialParam(cmp.ϕ₀, 0.0, cmp.c₀, 2)
        Δλ, p, dev = EP._druckerprager_return_map(τ, EP.MVector(0.0, 0.0), cmp, Hv)
        @test Δλ > 0
        @test EP.get_τII(EP.KirchhoffStress(p, dev)) ≈ ξ + η * p + Hv * Δλ  # on the cone plus the overstress (P = −p)
    end
    @testset "capped Drucker–Prager" begin
        c   = example("slump", [8, 2]; plot=(; status=false), material=(; plastic="DPC"))   # cohesive: c₀ 20, cᵣ 4 kPa
        cmp = discretize(c).mpts.s.cmp[1]
        @test cmp isa CappedDruckerPrager && cmp.pT == 0.0
        g   = EP.cap_geometry(cmp.ϕ₀, cmp.ψ₀, cmp.c₀, cmp.pT)
        for (τ, p) ∈ ((6.0e4, 2.0e4), (8.0e3, -3.0e3))                       # beyond the cone, beyond the cap
            r0, r = EP.capped_return(τ, p, cmp.Gc, cmp.Kc, 0.0, g), EP.capped_return(τ, p, cmp.Gc, cmp.Kc, Hv, g)
            @test 0 < r.it ≤ 50 && 0 < r0.it ≤ 50
            @test abs(first(EP.cap_yield(g, r0.τII, r0.p))) < 1e-6           # rate-independent: on the surface
            @test first(EP.cap_yield(g, r.τII, r.p)) ≈ Hv * r.Δλ             # the overstress
        end
        @test_throws ArgumentError CappedDruckerPrager{Float64,2}(1.0, 1.0, 0.0, 1.0e4, 1.0e4, 0.5, 0.0, 1.0)
    end
    @testset "dynamic relaxation" begin
        c   = example("block", [16, 9]; plot=(; status=false), stab=(; aggregate=true, eta_vp=Hv))
        p   = first_problem(c)                                               # the block's equilibrium
        its = EP.elastoquasistatic!(p.mpts, p.mesh, p.basis, p.time, p.solver; lstps=2, G=10.0, plastic=true)
        @test all(0 .< its .< 10_000) && all(e -> all(isfinite, e), p.mpts.x)
    end
end
