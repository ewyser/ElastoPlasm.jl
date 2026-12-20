export check_case, estimate_dt

# the zone of each candidate point (sub-cell centres, those of `mpts_populate` and of the drawing window,
# `EasyDraw.subcell_centres`; vertical axis fastest; 0 = none), without building a solver or mesh
function case_zones(s::Case)
    l   = s.layout
    axs = EasyDraw.subcell_centres(l.L, l.nel, l.ni)
    pts = Iterators.product(axs[end], axs[1:end-1]...)
    return [zone_at(l.zones, (t[2:end]..., t[1])) for t ∈ pts][:]
end

"""
    estimate_dt(case) -> (dt, c)

The explicit solver's first time step for a case, as `get_dt` computes it at rest: `0.5 h / c`,
with `c` the largest elastic P-wave speed `√((K + 4G/3)/ρ)` over the zones holding points
(`ρ = (1 − n₀)ρ₀`, from the case's continuum, `continuum_constants`; improved Hencky's tangent bulk modulus `K/n₀` at zero strain) and `h` the smallest
cell size over the axes.
`(Inf, 0.0)` without points.
"""
function estimate_dt(s::Case; zone=case_zones(s))
    used = filter(>(0), unique(zone))
    isempty(used) && return (Inf, 0.0)
    law, z = continuum_constants(EasyDraw.case_continuum(s; catalog=get_case_catalog()))
    function speed(k)
        K, G = get_elastic_moduli(z[:E][k], z[:nu][k])
        Kt   = law.elastic == "improved_hencky" ? K/z[:n0][k] : K
        return sqrt((Kt + 4G/3)/((1 - z[:n0][k])*z[:rho0][k]))
    end
    c = maximum(speed, used)
    L, nel = s.layout.L, s.layout.nel
    return 0.5*minimum(L ./ nel)/c, c
end

"""
    check_case(case; overrides…) -> (; errors, warnings, info)

What to know before solving a case. Its geometry and physics: an error when no zone covers a sub-cell centre (no
material points); warnings for a zone reaching outside the domain or without points (covered by later zones, or
thinner than a sub-cell); the points and elements. Then how its periods are solved (`sequence(case)`, the numerical
`overrides` merged over its options): an error for a period ElastoPlasm does not run (`period_kind`), and for an
equilibrium with `material.elastic = "hypoelastic"` (dynamic relaxation is finite strain only) or with
`stab.aggregate` on a basis other than `gimpm`/`smpm`; warnings for non-square cells under dynamic relaxation (slow
convergence), a gravity ramp longer than its period (cut at its end), 32-bit precision with GIMP (fails at the first
step, see `.claude/bug/known/gimpm-32bit-nan-first-step.md`); each equilibrium's load steps, and the estimated first
time step and step count of the dynamic periods (`estimate_dt`). The drawing window shows them (`draw_case`).
"""
function check_case(s::Case; overrides...)
    case_physics(s)                                          # its values read, checked
    errors, warnings, info = String[], String[], String[]
    zone = case_zones(s)
    L, nel = s.layout.L, s.layout.nel
    nmp  = count(>(0), zone)
    nmp == 0 && push!(errors, "No material points: no zone covers a sub-cell centre of the domain.")
    for (k, z) ∈ enumerate(s.layout.zones)
        outside(z.shape, L) && push!(warnings, "Zone \"$(z.name)\" reaches outside the domain: only the part inside gets material points.")
        any(==(k), zone) || push!(warnings, "Zone \"$(z.name)\" has no material points (covered by later zones, or thinner than a sub-cell).")
    end
    push!(info, "$nmp material points, $(prod(nel)) elements ($(length(L))D)")
    S = try
        sequence(s; overrides...)
    catch e
        e isa ArgumentError || rethrow()
        push!(errors, sprint(showerror, e))
        return (; errors, warnings, info)
    end
    o, h  = S.options, L ./ nel
    kinds = period_kind.(S.periods)
    if :static ∈ kinds
        continuum_constants(EasyDraw.case_continuum(s; catalog=get_case_catalog())).laws.elastic == "hypoelastic" &&
            push!(errors, "An equilibrium (dynamic relaxation) is finite strain only: material.elastic = hypoelastic is not supported.")
        o.stab.aggregate && o.basis.which ∉ ("gimpm", "smpm") &&
            push!(errors, "stab.aggregate needs a basis on a linear grid (gimpm, smpm), not $(o.basis.which).")
        maximum(h) > 1.01*minimum(h) && push!(warnings, "Cells are not square: dynamic relaxation converges slowly on elongated cells.")
    end
    startswith(o.dtype.precision, "32") && o.basis.which == "gimpm" &&
        push!(warnings, "32-bit precision with GIMP fails at the first step (known bug).")
    for (k, p) ∈ enumerate(S.periods)
        p.loading isa EasyDraw.Ramp && p.loading.duration > p.duration &&
            push!(warnings, "Period $k: its gravity ramp ($(p.loading.duration) s) is longer than the period, cut at its end.")
        kinds[k] == :static && push!(info, "Period $k: $(S.load_steps[k]) load steps, each relaxed to equilibrium.")
    end
    T = sum(p.duration for (p, kind) ∈ zip(S.periods, kinds) if kind != :static; init=0.0)
    if T > 0 && nmp > 0
        dt, c = estimate_dt(s; zone)
        push!(info, "Time step ≈ $(round(dt; sigdigits=3)) s (wave speed $(round(c; sigdigits=3)) m/s): ≈ $(ceil(Int, T/dt)) steps for $(T) s.")
    end
    return (; errors, warnings, info)
end
