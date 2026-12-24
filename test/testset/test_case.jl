@testset "+ $(basename(@__FILE__))" verbose = true begin
    # a case written in code: the layout, then its settings in ElastoPlasm's terms, read at once (its errors here)
    function mkcase(; L, nel, ni=2, zones=Zone[], kwargs...)
        c = Case(Layout(; L, nel, ni, zones), case_settings(; kwargs...))
        case_physics(c)
        return c
    end
    # the zones' constants and the laws, as the points are built from them (the case's continuum)
    function consts(c)
        return ElastoPlasm.continuum_constants(case_continuum(c; catalog=ElastoPlasm.get_case_catalog()))
    end
    EP = ElastoPlasm
    @testset "specification and validation" begin
        s = mkcase(; L=[4, 2], nel=[4, 2], zones=[Zone("a", Block([0, 0], [4, 2]))], material=Dict("c0" => 1.0e3),
                   solver=(; basis=(; which="gimpm"), bcs=(; dirichlet=[:fixed :fixed; :fixed :free])))
        @test consts(s).byzone[:c0] == [1.0e3] && consts(s).byzone[:E] == [get_material().E] && case_physics(s).bcs == [:fixed :fixed; :fixed :free] && !haskey(s.settings.options, "bcs")
        @test (consts(s).laws, case_physics(s).grf) == (get_default().material, get_default().grf)                # the physics: defaults
        @test EP.period_kind.(sequence(s).periods) == [:dynamic, :dynamic]                  # the default run: two periods
        q = mkcase(; L=[4, 1, 2], nel=[4, 2, 2], periods=[static_period()])
        @test (q.layout.L, q.layout.nel) == ([4.0, 1.0, 2.0], [4, 2, 2]) && EP.period_kind.(sequence(q).periods) == [:static]
        @test case_physics(q).bcs == fill(:roller, 3, 2)
        @test_throws ArgumentError mkcase(; L=[1, 1], nel=[1, 1], material=(; Ee=1.0))
        @test_throws ArgumentError mkcase(; L=[1, 1], nel=[1, 1], solver=(; basis=(; whch="x")))
        @test_throws ArgumentError mkcase(; L=[1, 1], nel=[1, 1], run=(; workflow="x"))                     # older run settings: refused
        @test_throws ArgumentError dynamic_period(10.0; ramp=20.0)                                    # a ramp: at most its period
        @test_throws ArgumentError mkcase(; L=[1, 1], nel=[1, 1], bcs=[:fixed :glued; :free :free])
        @test_throws ArgumentError mkcase(; L=[1, 1, 1, 1], nel=[1, 1, 1, 1])                    # 2D or 3D
        z = [Zone("z", Block([0, 0], [1, 1]))]
        @test_throws ArgumentError mkcase(; L=[1, 1], nel=[1, 1], zones=z, properties=Dict("z" => (; EE=1.0)))   # get_zone_properties() only
        @test_throws ArgumentError mkcase(; L=[1, 1], nel=[1, 1], zones=z, properties=Dict("z" => (; E="stiff")))
        @test_throws ArgumentError mkcase(; L=[1, 1], nel=[1, 1], zones=z, properties=Dict("cliff" => (; E=1.0)))   # no such zone
        one = Layout(; L=[1, 1], nel=[1, 1])
        @test_throws ArgumentError case_physics(Case(one, Settings(; defaults=Dict("eta" => 1.0))))   # not a material constant
        @test_throws ArgumentError case_physics(Case(one, Settings(; sides=Dict("top" => "glued"))))
    end
    @testset "a case reads its layout and settings" begin
        s = mkcase(; L=[4, 2], nel=[4, 2], zones=[Zone("a", Block([0, 0], [4, 1]))], properties=Dict("a" => (; E=5e6)),
                   material=(; c0=1.0e3), thermal=true, bcs=[:roller :roller; :fixed :free], solver=(; basis=(; which="gimpm")),
                   periods=[dynamic_period(1.0; ramp=1.0), dynamic_period(5.0; plastic=true)])
        l, t = s.layout, s.settings
        @test fieldnames(typeof(l.zones[1])) == (:name, :shape) && consts(s).byzone[:E] == [5e6]   # geometry; values by name
        @test t.sides == Dict("bottom" => "fixed", "top" => "free")                         # a roller side: not written
        @test t.defaults == Dict("material.mechanical.c0" => 1.0e3) && t.options == Dict("solver" => Dict("method" => "elastoplasm", "basis" => Dict("which" => "gimpm")), "fields" => Dict("T" => "on"))   # shared keys; its own in [solver]
        @test case_physics(s).thermal && !haskey(t.run, "thermal")
        @test_throws ArgumentError case_physics(Case(l, Settings(; zones=Dict("a" => Dict("E" => 1.0)))))       # an older key: refused, named
        @test_throws ArgumentError case_physics(Case(l, Settings(; options=Dict("material" => Dict("plastic" => "VM")))))
        @test_throws ArgumentError case_physics(Case(l, Settings(; options=Dict("stab" => Dict("damping" => 0.1)))))   # not in [solver]
        other = Case(l, Settings(; options=Dict("solver" => Dict("method" => "pfemlasm", "sequence" => Dict("remesh" => "off")))))
        @test (@test_logs (:info, r"for pfemlasm") sequence(other)).options.stab == get_default().stab   # another's: its defaults
        z  = l.zones[1].name                                                                  # another's zone values: not read
        oz = Case(l, Settings(; zones=Dict(z => Dict("solver.discretization.elements" => 100.0)),
                                options=Dict("solver" => Dict("method" => "pfemlasm"))))
        @test (@test_logs (:info, r"for pfemlasm") case_physics(oz)).bcs == case_physics(Case(l, Settings())).bcs
        @test_throws ArgumentError case_physics(Case(l, Settings(; zones=Dict(z => Dict("solver.discretization.elements" => 100.0)))))   # untagged: its own, unknown
        @test_throws ArgumentError case_physics(Case(l, Settings(; options=Dict("fields" => Dict("pw" => "on")))))   # not ElastoPlasm's
        @test_throws ArgumentError case_physics(Case(l, Settings(; run=Dict("thermal" => true))))
        r = Case(l, t)                                                                       # the two alone: the same case
        @test case_physics(r) == case_physics(s)
        t.sides["bottom"] = "free"; push!(l.zones, Zone("b", Block([0, 0], [1, 1])))         # change what was given
        @test case_physics(r).bcs[2, 1] == :fixed && r.settings.sides["bottom"] == "fixed" && length(r.layout.zones) == 1   # the case: its own copy
        q = mkcase(; L=[1, 2, 3], nel=[1, 2, 3], bcs=[:free :fixed; :roller :fixed; :fixed :free])   # 3D: y is front and back
        @test q.settings.sides == Dict("left" => "free", "right" => "fixed", "back" => "fixed", "bottom" => "fixed", "top" => "free")
        @test case_physics(q).bcs == [:free :fixed; :roller :fixed; :fixed :free]
        @test EP.case_folder(Case(Layout(; L=[1, 1], nel=[1, 1], folder="/a/b"), Settings())) == "/a/b"   # a file's folder
        @test EP.case_folder(Case(Layout(; L=[1, 1], nel=[1, 1], folder="/a/b"), Settings(; run=Dict("folder" => "c")))) == "c"   # unless set
    end
    @testset "a solver solves a case" begin
        s = mkcase(; L=[8, 4], nel=[8, 4], zones=[Zone("a", Block([0, 0], [8, 2]))], properties=Dict("a" => (; E=5e6)),
                   solver=(; material=(; plastic="VM"), stab=(; damping=0.2), plot=(; status=false)), periods=[dynamic_period(1.0; ramp=1.0), dynamic_period(5.0; plastic=true)])
        @test consts(s).laws == (; plastic="VM", elastic=get_default().material.elastic)
        @test fieldnames(Case) == (:layout, :settings)                                     # EasyDraw's: the values read by case_continuum
        a = sequence(s)                                                                      # its numerics: from the settings
        @test a.options.stab.damping == 0.2 && a.periods[1].duration == 1.0
        b = sequence(s; basis=(; which="gimpm"), stab=(; locking=false))                     # overridden, field by field
        @test (b.options.basis.which, b.options.stab.locking, b.options.stab.damping) == ("gimpm", false, 0.2)
        @test !haskey(s.settings.options["solver"], "basis")                                 # the case: unchanged
        @test_throws ArgumentError sequence(s; material=(; plastic="DP"))                  # physics: the case's
        @test_throws ArgumentError sequence(s; grf=(; status=true))
        @test_throws ArgumentError sequence(s; bcs=(; dirichlet=fill(:fixed, 2, 2)))
        @test_throws ArgumentError sequence(s; basis=(; whch="x"))                         # an unknown option
        pa, pb = discretize(s), discretize(s; basis=(; which="gimpm"))                       # one case, two bases
        @test pa.mpts.x == pb.mpts.x && pa.basis.kind isa EP.BSplineBasis && pb.basis.kind isa EP.GimpBasis
        dp = Case(s.layout, (t = deepcopy(s.settings); t.options["material"] = Dict("mechanical" => Dict("model" => "DP", "behaviour" => "plastic")); t))
        pd = discretize(dp)                                                                  # each case's laws
        @test EP.laws(pd.mpts).plastic == "DP" && EP.laws(pa.mpts).plastic == "VM"
        @test eltype(pd.mpts.s.cmp) <: EP.DruckerPrager && eltype(pa.mpts.s.cmp) <: EP.VonMises
        @test_throws ArgumentError Solver(; material=(; plastic="DP"))                      # physics: a case's
        @test length(check_case(s).info) == 2                                                # the points, the time step
    end
    @testset "discretize: a continuum made discrete, a problem's parts" begin
        s = mkcase(; L=[8, 4], nel=[8, 4], zones=[Zone("a", Block([0, 0], [8, 2])), Zone("b", Ball([4, 2], 1.0))],
                   properties=Dict("b" => (; E=5e6, v=[1.0, 0.0])), bcs=[:roller :roller; :fixed :free], periods=[dynamic_period(1.0; ramp=1.0), dynamic_period(5.0; plastic=true)])
        C = case_continuum(s; catalog=EP.get_case_catalog())
        d = discretize(C; nel=[8, 4], ni=2, bcs=case_physics(s).bcs)
        p = discretize(s)                                                                    # read from the case
        @test d isa Discretum{Int64,Float64,2} && d.t == 0.0 && d.period == 0
        @test d.mpts.x == p.mpts.x && d.mpts.s.v == p.mpts.s.v && d.mesh.x == p.mesh.x && d.basis.e2n == p.basis.e2n
        @test getfield.(d.mpts.s.cmp, :Gc) == getfield.(p.mpts.s.cmp, :Gc)                  # the zones' models
        @test discretize(C; nel=[8, 4], dtype=(Int32, Float32)) isa Discretum{Int32,Float32,2}   # another precision
        @test discretize(C; nel=[8, 4], basis=(; which="gimpm")).basis.kind isa EP.GimpBasis
        @test_throws ArgumentError discretize(C; nel=[8, 4, 2])
        odd(k, v) = case_continuum(Case(s.layout, (t = deepcopy(s.settings); t.zones["a"] = Dict{String,Any}(k => v); t)); catalog=EP.get_case_catalog())
        @test_throws ArgumentError discretize(odd("material.mechanical.phi_drop", 0.1); nel=[8, 4])   # not ElastoPlasm's
        @test_throws ArgumentError discretize(odd("material.thermal.beta_s", 1.0e-5); nel=[8, 4])
    end
    @testset "solve!: a case's periods" begin
        arrays(p) = (p.mpts.x, p.mpts.s.v, p.mpts.s.ϵpII, getfield.(p.mpts.s.σᵢ, :dev), p.mesh.s.v)
        P = EP.EasyDraw.Period
        block(; kw...) = mkcase(; L=[8, 4], nel=[8, 4], zones=[Zone("a", Block([0, 0], [8, 2]))], kw...)
        mixed = block(; periods=[static_period(; load_steps=2), dynamic_period(0.1; plastic=true)],   # an equilibrium, then plastic flow
                      run=(; folder=joinpath(mktempdir(), "mixed")))
        for c ∈ (block(; periods=[dynamic_period(0.2; ramp=0.1), dynamic_period(0.1; plastic=true)], run=(; folder=joinpath(mktempdir(), "dyn"))),
                 block(; periods=[static_period(; load_steps=2)], run=(; folder=joinpath(mktempdir(), "eq"))), mixed)
            D, S = discretize(c), sequence(c)
            @test solve!(D, S) === D && D.period == length(S.periods)
            @test D.t == sum(something(p.duration, 0.0) for p ∈ S.periods)              # an equilibrium takes no time
            @test all(x -> all(isfinite, x), D.mpts.x)
            file = setup(c)                                                              # on its file, period by period
            @test solve!(file) == file && arrays(load_run(file).discretum) == arrays(D)   # bit for bit, in memory or not
            @test solve!(D, S).period == D.period                                        # nothing left to solve
        end
        @test EP.period_kind.(sequence(mixed).periods) == [:static, :dynamic] && sequence(mixed).load_steps[1] == 2
        # the gravity, evolution.G: 9.81 by default, any value ≥ 0 (> 0 under an equilibrium), the same in every period
        @test EP.gravity(sequence(mixed)) == 9.81 && EP.gravity(sequence([P(; duration=1.0, inertia=true)])) == 9.81
        @test EP.gravity(sequence(block(; G=3.7, periods=[dynamic_period(1.0)]))) == 3.7
        weightless = block(; G=0.0, periods=[dynamic_period(0.05)])
        D = solve!(discretize(weightless), sequence(weightless))
        @test all(v -> all(iszero, v), D.mpts.s.v)                                       # at rest, it stays at rest
        @test_throws ArgumentError sequence(block(; G=0.0, periods=[static_period()]))
        @test_throws ArgumentError sequence(block(; G=-1.0, periods=[dynamic_period(1.0)]))
        @test EP.period_kind.(sequence(example("slump_static")).periods) == [:static, :dynamic]          # the example of it
        @test EP.period_kind(P()) == :static && EP.period_kind(P(; duration=1.0, inertia=true)) == :dynamic
        @test EP.period_kind(P(; duration=1.0, evolves=(:T,))) == :thermal
        @test_throws ArgumentError EP.period_kind(P(; duration=1.0))                     # quasi-static in time
        @test_throws ArgumentError EP.period_kind(P(; duration=1.0, inertia=true, evolves=(:u, :pw)))
        @test_throws ArgumentError sequence([P(), P(; duration=1.0)])
        @test sequence([P(), P(; duration=1.0, inertia=true)]; load_steps=[4, 1], stab=(; damping=0.0)).options.stab.damping == 0.0
        @test_throws ArgumentError sequence([P()]; material=(; plastic="VM"))             # physics: the case's
        @test_throws ArgumentError solve!(discretize(mkcase(; L=[8, 4], nel=[8, 4], zones=[Zone("a", Block([0, 0], [8, 2]))]);
                                                     dtype=(; precision="32-bit precision (or single precision)")),
                                          sequence([P()]))                                # another precision
    end
    @testset "points: last zone wins, overrides, velocity" begin
        s = mkcase(; L=[4, 2], nel=[4, 2], ni=2,
                   zones=[Zone("all", Block([0, 0], [4, 2])), Zone("left", Block([0, 0], [1, 2])), Zone("none", Block([10, 10], [11, 11]))],
                   properties=Dict("left" => (; E=5e6, phi=0.1, v=[1.0, -2.0])))
        solver = Solver(; dim=2, plot=(; status=false))
        mesh   = EP.setup_mesh(s.layout.L, s.layout.nel, case_physics(s).bcs, solver)
        p      = case_points(s, mesh)
        left   = p.xp[1, :] .< 1
        @test size(p.xp, 2) == 32 && count(left) == 8 && all(p.zone[left] .== 2) && all(p.zone[.!left] .== 1)
        @test all(p.E[left] .== 5e6) && all(p.E[.!left] .== get_material().E) && all(p.phi[left] .== 0.1) && all(p.c0 .== get_material().c0)
        @test all(p.vp[:, left] .== [1.0, -2.0]) && all(p.vp[:, .!left] .== 0)
        x3 = case_points(mkcase(; L=[4, 1, 2], nel=[4, 1, 2], zones=s.layout.zones, properties=Dict("left" => (; v=[1.0, -2.0]))),
                         EP.setup_mesh([4.0, 1.0, 2.0], [4, 1, 2], fill(:roller, 3, 2), Solver(; dim=3, plot=(; status=false))))
        @test size(x3.xp, 2) == 64 && count(x3.zone .== 2) == 16 && all(x3.vp[:, x3.zone .== 2] .== [1.0, 0.0, -2.0])   # (x, z) velocity
    end
    @testset "TOML round trip" begin
        s = mkcase(; L=[20, 4, 10], nel=[20, 4, 10], ni=3, bcs=[:roller :roller; :roller :roller; :fixed :free], thermal=true,
                   zones=[Zone("soil", Polygon([[0, 0], [20, 0], [20, 6], [0, 6]])), Zone("rock", Block([0, 0], [20, 2])),
                          Zone("boulder", Ball([10, 4], 1.0)), Zone("lens", Polygon([[[2, 2], [8, 2], [8, 5], [2, 5]], [[4, 3], [5, 3], [5, 4]]]))],
                   properties=Dict("rock" => (; E=5e7, phi=30.0*π/180), "boulder" => (; rho0=3000.0, v=[0.0, 0.0, -1.0])),
                   material=(; c0=1.0e4, phi=25.0*π/180), solver=(; basis=(; which="gimpm", C_pf=0.37), stab=(; locking=false),
                   plot=(; what=["p"])), periods=[dynamic_period(1.0; ramp=1.0)], run=(; folder="x/y"))
        back = load_case(save_case(joinpath(mktempdir(), "p.toml"), s))
        @test (back.layout.L, back.layout.nel, back.layout.ni, case_physics(back).bcs, case_physics(back).thermal, back.settings.sequence, consts(back).byzone) ==
              (s.layout.L, s.layout.nel, s.layout.ni, case_physics(s).bcs, case_physics(s).thermal, s.settings.sequence, consts(s).byzone)
        z, z0 = back.layout.zones, s.layout.zones
        @test [z.name for z ∈ z] == ["soil", "rock", "boulder", "lens"] && z[3].shape.radius == 1.0 && back.settings.zones["boulder"]["fields.v0"] == [0.0, 0.0, -1.0]
        @test z[4].shape.sizes == [4, 3] && z[4].shape.vertices == z0[4].shape.vertices      # several outlines
        @test consts(back).byzone[:phi][2] == 30.0*π/180 && consts(back).byzone[:phi][1] == consts(s).byzone[:phi][1]   # radians: exact
        d = mktempdir()                                                                    # one geometry, two settings
        g = save_layout(joinpath(d, "slope.toml"), s.layout)
        dp, vm = (save_settings(joinpath(d, "$m.toml"), mkcase(; L=[20, 4, 10], nel=[20, 4, 10], ni=3, zones=s.layout.zones,
                                                           solver=(; material=(; plastic=m))).settings) for m ∈ ("DP", "VM"))
        a, b = load_case(g, dp), load_case(g, vm)
        @test (consts(a).laws.plastic, consts(b).laws.plastic) == ("DP", "VM") && points(a) == points(b)
        sb = sequence(back).options
        @test consts(back).byzone[:c0][1] == 1.0e4 && (sb.basis.which, sb.basis.C_pf, sb.stab.locking, sb.plot.what) == ("gimpm", 0.37, false, ["p"])
        @test_throws ArgumentError save_case(joinpath(mktempdir(), "r.toml"), mkcase(; L=[1, 1], nel=[1, 1], zones=[Zone("f", Region(x -> true))]))
        old = joinpath(mktempdir(), "old_case.toml")                                       # the older case format: refused
        write(old, "bcs = [[\"roller\", \"roller\"], [\"fixed\", \"free\"]]\n[domain]\nL = [1.0, 1.0]\nnel = [1, 1]\n[material]\nphi = 30.0\n")
        @test_throws ArgumentError load_case(old)
    end
    @testset "checks and time step" begin
        layered(; kw...) = mkcase(; L=[20, 10], nel=[20, 10], kw..., zones=[Zone("soil", Block([0, 0], [20, 6])), Zone("rock", Block([0, 0], [20, 2]))],
                                  properties=Dict("rock" => (; E=5e7, nu=0.2, rho0=2900.0)))
        s = layered(; solver=(; plot=(; status=false)), run=(; folder="test/spec_dt"))
        c = check_case(s)
        @test isempty(c.errors) && isempty(c.warnings) && startswith(c.info[1], "480 material points, 200 elements (2D)")
        rest(D) = EP.get_dt(D.mpts, D.mesh.prprt, EP.Time{Int64,Float64}([0.0, Inf], 0.0), Inf)   # the first step, at rest
        pb = load_run(setup(s)).discretum
        @test pb.mpts.nmp == 480
        @test estimate_dt(s)[1] ≈ rest(pb) rtol=1e-12                                           # = the solver's
        ex = layered(; L=[20, 4, 10], nel=[20, 4, 10], solver=(; plot=(; status=false)), run=(; folder="test/spec_dt3"))
        pb3 = load_run(setup(ex)).discretum
        @test startswith(check_case(ex).info[1], "$(pb3.mpts.nmp) material points, 800 elements (3D)") && pb3.mpts.nmp == 480*8
        @test estimate_dt(ex)[1] ≈ rest(pb3) rtol=1e-12
        el = layered(; nel=[40, 10], solver=(; plot=(; status=false)), run=(; folder="test/spec_dt_el"))   # cells 0.5 × 1 m
        pe = load_run(setup(el)).discretum; dt, c = estimate_dt(el)
        @test isapprox(dt, rest(pe); rtol=1e-12) && dt ≈ 0.5*0.5/c                              # the smallest cell sets it
        none = mkcase(; L=[20, 10], nel=[20, 10], zones=[Zone("away", Polygon([[30, 0], [40, 0], [40, 5]]))])
        @test length(check_case(none).errors) == 1 && length(check_case(none).warnings) == 2   # no points; outside; empty zone
        hidden = mkcase(; L=[20, 10], nel=[20, 10], zones=reverse(s.layout.zones))
        @test length(check_case(hidden).warnings) == 1                                          # rock covered by soil
        checks = check_case                                                                 # how its periods are solved
        @test length(checks(layered(; solver=(; material=(; elastic="hypoelastic")), periods=[static_period()])).errors) == 1
        @test length(checks(layered(; solver=(; dtype=(; precision="32-bit precision (or single precision)"), basis=(; which="gimpm")))).warnings) == 1
        @test length(checks(mkcase(; L=[20, 10], nel=[10, 10], zones=s.layout.zones, periods=[static_period()])).warnings) == 1
        @test any(contains("load steps"), checks(layered(; periods=[static_period(; load_steps=3)])).info)
        @test length(check_case(layered(); basis=(; which="gimpm"), dtype=(; precision="32-bit precision (or single precision)")).warnings) == 1   # overrides
    end
    @testset "zone constants, boundaries and options reach the problem" begin
        s = mkcase(; L=[20, 10], nel=[20, 10], bcs=[:roller :roller; :fixed :free],
                   zones=[Zone("soil", Block([0, 0], [20, 6])), Zone("rock", Block([0, 0], [20, 2]))],
                   properties=Dict("rock" => (; E=5e7, nu=0.2, rho0=2900.0)),
                   solver=(; basis=(; which="gimpm", C_pf=0.37, domain="undeformed"), stab=(; locking=false), material=(; plastic="VM"), plot=(; status=false)),
                   run=(; folder="test/case_zones"))
        run = load_run(setup(s)); pb, solver = run.discretum, run.sequence.options
        m = pb.mpts
        @test solver.basis == (; which="gimpm", trsfr=get_default().basis.trsfr, C_pf=0.37, domain="undeformed") && !solver.stab.locking &&
              solver.stab.damping == get_default().stab.damping && EP.laws(m).plastic == "VM"
        rock = getindex.(m.x, 2) .< 2.0
        K, G = EP.get_elastic_moduli(5e7, 0.2); K0, G0 = EP.get_elastic_moduli(get_material().E, get_material().nu)
        @test all(c -> (c.Kc, c.Gc) == (K, G), m.s.cmp[rock]) && all(m.s.ρ₀[rock] .== 2900.0)
        @test all(c -> (c.Kc, c.Gc) == (K0, G0), m.s.cmp[.!rock]) && all(m.s.ρ₀[.!rock] .== get_material().rho0)
        base = [i for i ∈ eachindex(pb.mesh.x) if pb.mesh.x[i][2] == 0]
        @test all(pb.mesh.s.bcs.status[:, base])
        F, ℓ₀, ℓ = EP.SMatrix{2,2}(2.0, 0.0, 0.0, 0.5), EP.SVector(0.25, 0.25), EP.SVector(0.3, 0.2)   # GIMP's domain updates
        @test pb.basis.kind.domain isa EP.UndeformedDomain && EP.particle_domain(pb.basis.kind, F, ℓ₀, ℓ) == ℓ₀
        @test EP.particle_domain(EP.GimpBasis{Int,2}(EP.StretchDomain()), F, ℓ₀, ℓ) ≈ [0.5, 0.125]          # ℓ₀ ∘ diag(U)
        @test EP.particle_domain(EP.LinearBasis{Int,2}(), F, ℓ₀, ℓ) === ℓ                                  # other kinds: kept
        @test_throws ArgumentError EP.get_domain("cpdi")
    end
    @testset "free option values" begin
        @test EP.option_value(["basis", "C_pf"], 0.37) == 0.37 && EP.option_value(["grf", "param", "Nₕ"], "2000") === 2000
        @test EP.option_value(["grf", "param", "Iₓ"], "3, 4, 5") == [3.0, 4.0, 5.0] && EP.option_value(["stab", "locking"], "false") === false
        @test_throws ArgumentError EP.option_value(["grf", "param", "Nₕ"], 2.5)                    # an integer option
        @test_throws ArgumentError EP.option_value(["basis", "which"], "foo")                      # not a numeric option
        @test EP.option_value(["plot", "what"], ["p", "plastic strain"]) == ["p", "epII"]          # a key, or an older case's name
    end
    @testset "run: set up, saved, loaded, solved" begin
        dir = joinpath(mktempdir(), "mycase")
        c = mkcase(; L=[4, 2], nel=[4, 2], zones=[Zone("a", Block([0, 0], [4, 1]))], solver=(; plot=(; status=false)),
                   periods=[dynamic_period(0.2; ramp=0.1)], run=(; folder=dir * "/"))
        r = Run(discretize(c), sequence(c); folder=EP.case_folder(c))
        @test r.folder == dir && !isdir(dir) && fieldnames(Run) == (:discretum, :sequence, :folder)   # built, nothing written
        @test Run(r.discretum, r.sequence; folder="a/b").folder == joinpath(EP.self.sys.dump, "a", "b")   # a name: under dump/
        file = setup(c)
        @test file == joinpath(dir, "mycase_run.jld2") && isfile(joinpath(dir, "mycase_case.toml"))
        l = load_run(file)
        @test (l.folder, l.discretum.period, string(l.sequence.periods), l.sequence.options) == (dir, 0, string(r.sequence.periods), r.sequence.options)
        state(D) = (D.mpts.x, getfield.(D.mpts.s.σᵢ, :p), D.mpts.s.v)
        s0 = state(l.discretum)
        @test solve!(file) == file && load_run(file).discretum.t == 0.2                     # to its end, though < plot.freq
        @test state(load_run(file).discretum) != s0 && state(solve!(l).discretum) == state(load_run(file).discretum)   # in memory: the same
        moved = joinpath(mktempdir(), "copied"); cp(dir, moved)
        @test load_run(joinpath(moved, "mycase_run.jld2")).folder == moved                  # its folder: the file's
        @test EP.case_run((; fid="x")).folder == "x" && EP.case_run(Dict("fid" => "x", "dir" => "/a")).folder == "/a"   # older cases
        old = joinpath(mktempdir(), "old.jld2"); jldsave(old; simulation=1)
        @test_throws ArgumentError load_run(old)                                            # a Simulation's file
        g = setup(c; basis=(; which="gimpm"))                                               # overrides: written as solved
        @test sequence(load_case(joinpath(dir, "mycase_case.toml"))).options == load_run(g).sequence.options
        @test load_run(g).discretum.basis.kind isa EP.GimpBasis
        other = Case(c.layout, (t = deepcopy(c.settings); t.run["folder"] = dir * "_other"; t))
        @test dirname(setup(other)) == dir * "_other"                                       # each case in its own folder
    end
    @testset "containers adapt: host arrays and back, unchanged" begin
        c = example("slump", [16, 4]; plot=(; status=false), basis=(; which="gimpm", trsfr="apic"))
        p = discretize(c)
        for x ∈ (p.mpts, p.mesh, p.basis)                                                  # the array types are parameters
            y = EP.Adapt.adapt(Array, x)
            @test typeof(y) == typeof(x)
            @test all(f -> getfield(x, f) isa EP.AbstractTransfer || getfield(y, f) == getfield(x, f), fieldnames(typeof(x)))
        end
        @test EP.Adapt.adapt(Array, p.basis).transfer.Bᵢⱼ == p.basis.transfer.Bᵢⱼ
        @test isbits(p.mesh.prprt)                                                          # a plain value
    end
    @testset "a short 3D run" begin
        s = mkcase(; L=[20, 4, 10], nel=[20, 4, 10], zones=[Zone("soil", Block([0, 0], [20, 6]))],
                   solver=(; plot=(; status=false)), periods=[dynamic_period(0.2; ramp=0.1)], run=(; folder="test/case_run"))
        @test isfile(solve!(setup(s)))                                                      # 3D, its own times
    end
end
