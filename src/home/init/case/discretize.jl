export discretize, Continuum, case_continuum, Evolution, case_evolution   # all but the first EasyDraw's, re-exported

"""
    get_case_catalog() -> EasyDraw.Catalog

The catalog a case is read with: EasyDraw's shared description (`description_catalog()`) with ElastoPlasm's own
(`get_catalog()`) over it, so that every shared key reads, with ElastoPlasm's defaults where it gives them.
"""
function get_case_catalog()
    return EasyDraw.Catalog(EasyDraw.merge_catalogs(EasyDraw.description_catalog(), get_catalog()))
end

"""
    discretize(C; nel, ni=2, bcs=nothing, basis=(;), dtype=get_default().dtype.T0, grf=(;)) -> Discretum

The continuum `C` (EasyDraw's `Continuum`, `case_continuum(case; catalog=get_case_catalog())`) made discrete for the
material point method: the background mesh over its space (`nel` elements per axis, the boundary conditions `bcs`, one
`[lower upper]` row per axis, `:free`, `:roller` or `:fixed`; all roller when not given), the material points
(`ni`×`ni` per element, those in a zone, each taking the last zone containing it; `continuum_points`) and the basis
linking them (`basis`, over `get_default().basis`), in the precision `dtype`, `(T1, T2)`. The cohesion is perturbed by
the random field `grf` (over `get_default().grf`) when it is on. The thermal phase is built when the continuum's
temperature is a field (`fields.T`).

# Throws
- `ArgumentError`: `nel` not one entry per axis; what ElastoPlasm does not implement (`continuum_points`).

See also `Discretum`.
"""
function discretize(C::EasyDraw.Continuum; nel, ni::Integer=2, bcs=nothing, basis=(;), dtype=get_default().dtype.T0, grf=(;))
    L = C.space.L
    D = length(L)
    length(nel) == D || throw(ArgumentError("nel has $(length(nel)) entries; the space $D"))
    walls   = isnothing(bcs) ? fill(:roller, D, 2) : bcs
    T1, T2  = dtype
    options = merge_config(get_default().basis, named_tuple(basis); path="basis.")
    field   = merge_config(get_default().grf, named_tuple(grf); path="grf.")
    thermal = !isnothing(C.fields.T)
    mesh    = setup_mesh(L, nel, walls, T1, T2; thermal)
    pts, laws = continuum_points(C, mesh, ni, field)
    mpts    = setup_mpts(mesh, pts, laws; thermal)
    return Discretum(mpts, mesh, setup_basis(mesh, mpts, options))
end

"""
    continuum_constants(C) -> (; laws, byzone)

What ElastoPlasm reads of the continuum `C`'s material, checked: the constitutive laws, `(; plastic, elastic)` (the
model's name and the elastic law), and each zone's constants by ElastoPlasm's names, `byzone[k][i]` for zone `i`: the
model's parameters (`E`, `nu`, `c0`, `cr`, `Hp`, `phi`, `sigma_t` as `sigt`; one the model does not have
`get_material()`'s), the grains' density `ρs` (`rho0`) and porosity `n` (`n0`), the solid's heat capacity `cs` (`cp`)
and conductivity `κs` (`k`), the temperature (`T`). Read by `continuum_points` and `estimate_dt`.

# Throws
See `continuum_points`.
"""
function continuum_constants(C::EasyDraw.Continuum)
    zones = C.space.zones
    sk    = C.material.skeleton
    (isnothing(sk) || !sk.deforming || isnothing(sk.mechanical)) &&
        throw(ArgumentError("ElastoPlasm solves a deforming skeleton with a mechanical part"))
    mech   = sk.mechanical
    models = EasyDraw.zone_models(mech.model, zones)
    kinds  = unique(m.name for m ∈ models)
    length(kinds) == 1 || throw(ArgumentError("zones of different models $(kinds): ElastoPlasm takes one model"))
    laws = (; plastic=only(kinds), elastic=mech.law)
    for (name, value) ∈ pairs(laws)
        known = keys(getfield(get_constitutive_laws(), name))
        Symbol(value) ∈ known || throw(ArgumentError("$name law \"$value\" is not one of ElastoPlasm's, $(known)"))
    end
    for (m, z) ∈ zip(models, zones), key ∈ ("phi_drop", "soft_start", "soft_end", "psi")
        iszero(get(m.values, key, 0.0)) ||
            throw(ArgumentError("zone \"$(z.name)\": material.mechanical.$key is not implemented by ElastoPlasm (0)"))
    end
    th = sk.thermal
    if !isnothing(th)
        all(iszero, EasyDraw.zone_values(th.β, zones, "β")) && iszero(th.χ) ||
            throw(ArgumentError("material.thermal.beta_s and chi are not implemented by ElastoPlasm (0)"))
    end
    sk.freezing isa Union{Nothing,EasyDraw.Freezing{EasyDraw.NoFreezing}} ||
        throw(ArgumentError("material.freezing: ElastoPlasm has no freezing"))
    m = get_material()
    names = (E="E", nu="nu", c0="c0", cr="cr", Hp="Hp", phi="phi", sigt="sigma_t")
    byzone = Dict{Symbol,Vector{Float64}}(k => [get(md.values, key, getfield(m, k)) for md ∈ models] for (k, key) ∈ pairs(names))
    byzone[:rho0] = EasyDraw.zone_values(sk.ρs, zones, "ρs")
    byzone[:n0]   = EasyDraw.zone_values(sk.n, zones, "n")
    byzone[:cp]   = isnothing(th) ? fill(m.cp, length(zones)) : EasyDraw.zone_values(th.cs, zones, "cs")
    byzone[:k]    = isnothing(th) ? fill(m.k, length(zones)) : EasyDraw.zone_values(th.κs, zones, "κs")
    T = C.fields.T
    isnothing(T) || T isa EasyDraw.ByZone || throw(ArgumentError("fields.T0: ElastoPlasm takes a temperature by zone"))
    byzone[:T]    = isnothing(T) ? fill(m.T, length(zones)) : EasyDraw.zone_values(T, zones, "T0")
    return (; laws, byzone)
end

"""
    continuum_points(C, mesh, ni, grf) -> (PointData, laws)

The material points of the continuum `C` on `mesh`: the candidate points of `mpts_populate` (`ni`×`ni` per element, at
sub-cell centres) that lie in a zone, each taking the last zone containing it (EasyDraw's `zone_at`), with its zone's
values (`continuum_constants`) and the velocity `v0`, and the constitutive laws, `(; plastic, elastic)`. When `grf.status`, the cohesion is the random field about each point's zone value, bounded below
by its residual cohesion (`property_field`, evaluated over all points at once). A zone's velocity has `D` components,
or two (x, z) in 3D.

# Throws
- `ArgumentError`: zones of different models; a model or law ElastoPlasm does not have (`get_constitutive_laws()`); a
  parameter it does not implement set (`phi_drop`, `soft_start`, `soft_end`, `psi`, the solid's thermal expansion
  `β`, plastic work to heat `χ`, a freezing curve); a temperature not by zone; a body that does not deform.
"""
function continuum_points(C::EasyDraw.Continuum, mesh::Mesh{T1,T2,D}, ni::Integer, grf::NamedTuple) where {T1,T2,D}
    zones = C.space.zones
    laws, byzone = continuum_constants(C)
    cand = mpts_populate(mesh.prprt; ni)
    zone = [zone_at(zones, view(cand, :, p)) for p ∈ axes(cand, 2)]          # EasyDraw's rule, as the window's
    keep = zone .> 0
    xp, zone = cand[:, keep], zone[keep]
    f = Dict{Symbol,Vector{Float64}}(k => v[zone] for (k, v) ∈ byzone)
    grf.status && (f[:c0] = property_field(xp, f[:c0], grf; floor=f[:cr]))
    vp = zeros(D, size(xp, 2))
    v0 = C.fields.v0
    if !isnothing(v0)
        for (i, (z, v)) ∈ enumerate(zip(zones, EasyDraw.zone_values(v0, zones, "v0", Vector{Float64})))
            w = length(v) == D ? v : D == 3 && length(v) == 2 ? [v[1], 0.0, v[2]] :   # (x, z) in 3D: no velocity along y
                throw(ArgumentError("zone \"$(z.name)\": v0 needs $D (or, in 3D, 2: x, z) components"))
            vp[:, zone .== i] .= w
        end
    end
    pts = PointData(xp, vp, ni, zone, f[:c0], f[:cr], f[:phi], f[:Hp], f[:sigt], f[:E], f[:nu], f[:rho0], f[:n0], f[:T], f[:cp], f[:k])
    return pts, laws
end

"""
    discretize(case; overrides…) -> Discretum

A case's continuum (`case_continuum`) made discrete as its settings say: its grid (`nel`, `ni`), its sides
(`case_physics`), its random field and its numerical options' basis and precision (`case_numerics`, `overrides`
merged over them field by field, as for `sequence(case)`).
"""
function discretize(case::Case; overrides...)
    D     = length(case.layout.L)
    instr = solver_instr(; dim=D, case_numerics(case; overrides...)...)
    ph    = case_physics(case)
    C     = EasyDraw.case_continuum(case; catalog=get_case_catalog())
    return discretize(C; nel=case.layout.nel, ni=case.layout.ni, bcs=ph.bcs, basis=instr.basis, dtype=instr.dtype.T0, grf=ph.grf)
end
