# ---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------
# What ElastoPlasm reads from a case (EasyDraw's `Case`: a layout with its settings): its tables (the material, the zone
# properties, the run settings, the boundary kinds, the workflows), its physics (`case_physics`), its settings written
# in ElastoPlasm's terms (`case_settings`), and the material points a problem starts from (`PointData`)
# ---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------

export AbstractShape, Polygon, Block, Ball, Region, Zone, Layout, Settings, load_layout, load_settings, save_settings,
       Case, save_case, load_case, case_settings, case_physics, PointData, get_material, inpolygon

"""
    get_material() -> NamedTuple

The default material of a case, in SI units with angles in radians: Young's modulus `E` [Pa], Poisson's ratio `nu`,
grain density `rho0` [kg/m³], cohesion `c0` and residual cohesion `cr` [Pa], friction angle `phi` [rad], softening
modulus `Hp` [Pa], tensile strength `sigt` [Pa] (≥ 0, read by the capped Drucker–Prager only, `"DPC"`), initial porosity `n0`, temperature `T` [K], specific heat capacity `cp` [J/(kg·K)], thermal
conductivity `k` [W/(m·K)]. A case's settings override it (`defaults`, then each zone's values).
"""
function get_material()
    return (; E=1.0e6, nu=0.3, rho0=2700.0, c0=20.0e3, cr=4.0e3, phi=20.0*π/180, Hp=-30.0e3, sigt=0.0, n0=0.1,
              T=293.15, cp=10.0, k=3000.0)
end
# what a zone may set: any material constant, and an initial velocity `v` [m/s]
function get_zone_properties()
    return (keys(get_material())..., :v)
end

"""
    get_shared_keys() -> NamedTuple

The keys of EasyDraw's shared description (`description_catalog()`) that a case's zones and defaults set, by
ElastoPlasm's name (`get_zone_properties()`): a case file writes the shared key, ElastoPlasm reads it under its own
name (`case_physics`). `rho0` is the grain density, the description's `rho_s`; `sigt`, the tensile strength, its
`sigma_t`; `T`, `cp`, `k` its initial temperature `T0`, solid heat capacity `cs` and conductivity `kappa_s`; `v`, the
initial velocity, its `v0`.
"""
function get_shared_keys()
    return (; E="material.mechanical.E", nu="material.mechanical.nu", rho0="material.rho_s", c0="material.mechanical.c0",
              cr="material.mechanical.cr", phi="material.mechanical.phi", Hp="material.mechanical.Hp",
              sigt="material.mechanical.sigma_t", n0="material.n0", T="fields.T0", cp="material.thermal.cs",
              k="material.thermal.kappa_s", v="fields.v0")
end
# ElastoPlasm's name of the shared key `key`, set by `what` (a zone, the defaults); a key it does not read is refused,
# and one of its older keys (`E`, `rho0`, …) named with the shared key to write instead
function shared_name(key::AbstractString, what::AbstractString)
    table = get_shared_keys()
    for (name, shared) ∈ pairs(table)
        shared == key && return name
    end
    old = Symbol(key)
    hint = haskey(table, old) ? " (ElastoPlasm's older key: write $(getfield(table, old)))" : ""
    throw(ArgumentError("$what: $key is not read by ElastoPlasm$hint; it reads $(collect(values(table)))"))
end
# the parts of a case's options that are EasyDraw's shared description; the others are ElastoPlasm's own sections
function get_shared_parts()
    return ("material", "fields", "evolution")
end

"""
    shared_options(options) -> NamedTuple

What ElastoPlasm reads of the shared description's options in a case's `options`: `laws`, `(; plastic, elastic)` as
far as set (`material.mechanical.model`, `material.mechanical.law`), and `thermal`, whether `fields.T` is `"on"`.
`material.mechanical.behaviour` is read but not used yet (the workflow says which stages are plastic).

# Throws
- `ArgumentError`: an option of the shared parts it does not read (water, ice, freezing, …; ElastoPlasm's older
  `material.elastic`/`material.plastic`), `fields.u` off, `fields.pw` on, or a gravity `evolution.G` other than 9.81.
"""
function shared_options(options)
    flat = Dict{String,Any}()
    for part ∈ get_shared_parts()
        haskey(options, part) && merge!(flat, EasyDraw.leaves(options[part], part))
    end
    known = ("material.mechanical.law", "material.mechanical.model", "material.mechanical.behaviour", "fields.u",
             "fields.T", "fields.pw", "evolution.G")
    bad = setdiff(keys(flat), known)
    isempty(bad) || throw(ArgumentError("options $(sort(collect(bad))): not read by ElastoPlasm; it reads $(known)"))
    get(flat, "fields.u", "on") == "on" || throw(ArgumentError("fields.u = \"off\": ElastoPlasm always solves the displacement"))
    get(flat, "fields.pw", "off") == "off" || throw(ArgumentError("fields.pw = \"on\": ElastoPlasm has no pore pressure"))
    Float64(get(flat, "evolution.G", 9.81)) == 9.81 || throw(ArgumentError("evolution.G: ElastoPlasm's gravity is 9.81 m/s²"))
    T = get(flat, "fields.T", "off")
    T ∈ ("on", "off") || throw(ArgumentError("fields.T = \"$T\" is not \"on\" or \"off\""))
    get(flat, "material.mechanical.behaviour", "elastic") ∈ ("elastic", "plastic") ||
        throw(ArgumentError("material.mechanical.behaviour is \"elastic\" or \"plastic\""))
    laws = (; (name => flat[key] for (name, key) ∈ ((:plastic, "material.mechanical.model"), (:elastic, "material.mechanical.law"))
                if haskey(flat, key))...)
    return (; laws, thermal=T == "on")
end
# a solver's `material` section, `(; elastic, plastic)`, written in the shared keys: the law, and the model of a
# plastic material
function law_options(material)
    m = named_tuple(material)
    mechanical = Dict{String,Any}()
    haskey(m, :elastic) && (mechanical["law"] = m.elastic)
    if haskey(m, :plastic)
        mechanical["model"] = m.plastic
        mechanical["behaviour"] = "plastic"
    end
    return Dict{String,Any}("material" => Dict{String,Any}("mechanical" => mechanical))
end
# constants by ElastoPlasm's name written under the shared keys; a name ElastoPlasm does not know is refused
function shared_values(values)
    table = get_shared_keys()
    unknown = [k for k ∈ keys(values) if !haskey(table, Symbol(k))]
    isempty(unknown) || throw(ArgumentError("unknown material constants $(unknown); known: $(keys(table))"))
    return Dict{String,Any}(getfield(table, Symbol(k)) => v for (k, v) ∈ pairs(values))
end
# the default run settings of a case: output folder under dump/, and the periods' vocabulary in code (`run_periods`):
# times [s] (elastic stage, gravity ramp, plastic stage), workflow (`get_workflows()`), load steps of an equilibrium
function get_run()
    return (; folder="problem", te=10.0, tg=10.0, tep=5.0, workflow="elastodynamic! + elastoplastic!", lstps=10)
end
# the boundary condition a side may have
function get_boundary_kinds()
    return (:free, :roller, :fixed)
end
# the shapes (`Polygon`, `Block`, `Ball`, `Region`, their `inside` rule), `Zone`, `Layout`, `Settings` and `Case` are
# EasyDraw's (lib/EasyDraw), imported in boot.jl; a case's zones may set only `get_zone_properties()`, checked by
# `case_physics`

"""
    case_settings(; properties=Dict(), material=(;), bcs=nothing, solver=(;), thermal=false, run=(;)) -> Settings

A case's settings written in ElastoPlasm's terms, for `Case(layout, case_settings(; …))` (EasyDraw's `Case`: the
layout is the geometry, these are its values):
- `properties`: each zone's constants, by zone name: `Dict("rock" => (; E=5e7, phi=30π/180))`, any `get_material()`
  key or an initial velocity `v`, written under the shared keys (`get_shared_keys()`);
- `material`: overrides of `get_material()` (SI, angles in radians), the settings' `defaults`, likewise;
- `bcs`: the boundary conditions, one `[lower upper]` row per axis (x, z; or x, y, z), each `:free`, `:roller` or
  `:fixed`, or `solver.bcs.dirichlet` as the solver options give them; the settings' `sides`, a roller side left out
  (a side not set is roller);
- `solver`: overrides of `get_default()`, the physics (`material`, `grf`) and the numerics alike, written in their
  file form (`option_labels`); the laws `material = (; elastic, plastic)` in the shared keys (`law_options`:
  `material.mechanical.law`, `.model`, with `behaviour = "plastic"`);
- `thermal`: the thermal phase, the shared option `fields.T = "on"`;
- `run`: the run settings, every `get_run()` one (`case_run`): the `folder` the settings' `run`, the others the
  periods they amount to (the settings' `sequence`, `run_periods`).

# Throws
- `ArgumentError`: for an unknown or invalid option or run setting, or a `bcs` that is not 2×2 or 3×2.
"""
function case_settings(; properties=Dict(), material=(;), bcs=nothing, solver=(;), thermal::Bool=false, run=(;))
    s = named_tuple(solver)
    if haskey(s, :bcs)                                       # boundary conditions passed with the solver options
        isnothing(bcs) && (bcs = s.bcs.dirichlet)
        s = Base.structdiff(s, NamedTuple{(:bcs,)})
    end
    sides    = isnothing(bcs) ? Dict{String,String}() : case_sides(Symbol.(bcs))
    zones    = Dict{String,Dict{String,Any}}(name => shared_values(named_tuple(p)) for (name, p) ∈ properties)
    defaults = shared_values(named_tuple(material))
    laws     = haskey(s, :material) ? law_options(s.material) : Dict{String,Any}()
    s        = Base.structdiff(s, NamedTuple{(:material,)})
    options  = merge_options(option_labels(config_dict(s)), laws)
    thermal && (options = merge_options(options, Dict{String,Any}("fields" => Dict{String,Any}("T" => "on"))))
    case_options(options)                                    # checked: an unknown option errors here, not at setup
    r = case_run(run)
    return EasyDraw.Settings(; zones, defaults, sides, options, run=Dict{String,Any}("folder" => r.folder),
                               sequence=run_periods(r))
end
# the sides of a `bcs` matrix, one [lower upper] row per axis (its rows give the dimension), a roller side left out:
# what a side not set is (`case_bcs`)
function case_sides(bcs::AbstractMatrix)
    size(bcs, 1) ∈ (2, 3) && size(bcs, 2) == 2 || throw(ArgumentError("bcs is one [lower upper] row per axis (2×2 or 3×2)"))
    return Dict(side => string(bcs[axis, k]) for (side, (axis, k)) ∈ side_axes(size(bcs, 1)) if bcs[axis, k] != :roller)
end

"""
    case_physics(case) -> NamedTuple

What ElastoPlasm reads from a case's settings as its physics, checked: what `discretize(case)` builds the points and
the mesh from. A case (EasyDraw's `Case`: a layout with its settings) gives its values no meaning; this does.

# Fields
- `material::NamedTuple`: the material constants: `get_material()`, with the settings' `defaults`.
- `properties::Dict{String,NamedTuple}`: each zone's own constants, by zone name: `get_material()` keys, or an
  initial velocity `v`; where a zone does not set one, the material's.
- `bcs::Matrix{Symbol}`: the boundary condition of each side, one `[lower upper]` row per axis (x, then y in 3D,
  then z): the settings' `sides`, `"left"`/`"right"`, `"front"`/`"back"`, `"bottom"`/`"top"`, each `:free`,
  `:roller` (a side not set) or `:fixed`.
- `laws::NamedTuple`: the constitutive laws, `(; elastic, plastic)`: the options `material.elastic` (`"hencky"`,
  `"improved_hencky"` or `"hypoelastic"`) and `material.plastic` (`"DP"`, `"VM"` or `"DPC"`), `get_default()`'s where not set.
- `grf::NamedTuple`: the random field of the cohesion, `(; status, covariance, param)`: the options `grf`,
  `get_default()`'s where not set.
- `thermal::Bool`: whether to build the thermal phase: the shared option `fields.T`, `"on"`.

A case's values are written in the keys of EasyDraw's shared description (`get_shared_keys()`, `shared_options`):
this reads them under ElastoPlasm's names.

# Throws
- `ArgumentError`: when a zone sets something other than a material constant or a velocity `v` (by their shared
  keys; an older key is named with the one to write), a default is not a material constant, a side's kind is not one of `get_boundary_kinds()`, or an option or a run setting is unknown or
  invalid (all are checked, the numerical ones too, which `sequence(case)` reads).
"""
function case_physics(case::Case)
    l, s = case.layout, case.settings
    options = case_options(s.options)                        # every option, checked
    case_run(case)                                           # its run settings, checked
    d = get_default()
    laws = haskey(options, :material) ? merge_config(d.material, options.material; path="material.") : d.material
    grf  = haskey(options, :grf) ? merge_config(d.grf, options.grf; path="grf.") : d.grf
    return (; material=case_material(s.defaults), properties=case_properties(s.zones), bcs=case_bcs(s.sides, length(l.L)),
              laws, grf, thermal=shared_options(s.options).thermal)
end

# the sides of a D-dimensional domain, each as its axis and end (1: lower, 2: upper) in `bcs`
function side_axes(D::Integer)
    if D == 2
        return ("left" => (1, 1), "right" => (1, 2), "bottom" => (2, 1), "top" => (2, 2))
    end
    return ("left" => (1, 1), "right" => (1, 2), "front" => (2, 1), "back" => (2, 2), "bottom" => (3, 1), "top" => (3, 2))
end
# a Dict of sections (from a file or the window) as a NamedTuple, and a NamedTuple as it is
function named_tuple(x)
    return x isa AbstractDict ? (; (Symbol(k) => named_tuple(v) for (k, v) ∈ x)...) : x
end
# each zone's constants, by zone name: material constants (numbers) and a velocity (numbers)
function case_properties(zones)
    out, known = Dict{String,NamedTuple}(), get_zone_properties()
    for (name, values) ∈ zones
        p   = Dict{Symbol,Any}(shared_name(k, "zone \"$name\"") => v for (k, v) ∈ values)
        bad = setdiff(keys(p), known)
        isempty(bad) || throw(ArgumentError("zone \"$name\": unknown properties $(collect(bad)); known: $(known)"))
        all(((k, v),) -> k == :v ? v isa Vector{Float64} : v isa Float64, p) ||
            throw(ArgumentError("zone \"$name\": its material constants are numbers, its velocity v a list of numbers"))
        out[name] = (; p...)
    end
    return out
end
# the material: `get_material()` with the layout's defaults; a velocity among them (the window writes every zone value's
# default) only at rest, a zone's own velocity being its `v`
function case_material(defaults)
    m, d = Dict{Symbol,Any}(shared_name(k, "the defaults") => v for (k, v) ∈ defaults), get_material()
    v = pop!(m, :v, Float64[])
    all(iszero, v) || throw(ArgumentError("the defaults: an initial velocity $(getfield(get_shared_keys(), :v)) is a zone's"))
    bad  = setdiff(keys(m), keys(d))
    isempty(bad) || throw(ArgumentError("unknown material constants $(collect(bad)); known: $(keys(d))"))
    return (; (k => Float64(get(m, k, getfield(d, k))) for k ∈ keys(d))...)
end
# the boundary conditions: the layout's sides, roller where a side is not set
function case_bcs(sides, D)
    bcs, kinds = fill(:roller, D, 2), get_boundary_kinds()
    for (side, (axis, k)) ∈ side_axes(D)
        kind = Symbol(get(sides, side, "roller"))
        kind ∈ kinds || throw(ArgumentError("side $side: $kind is not one of $(kinds)"))
        bcs[axis, k] = kind
    end
    return bcs
end
# the option sections that are physics, read by the case; the others are numerics, read by `sequence(case)`
function get_physics_sections()
    return (:material, :grf)
end
# a case's options as values: ElastoPlasm's own sections, and the laws the shared description sets as the section
# `material` (`shared_options`), checked against get_default() (an unknown field errors)
function case_options(options)
    own  = Dict{String,Any}(k => v for (k, v) ∈ options if k ∉ get_shared_parts())
    s    = named_tuple(option_values(own))
    laws = shared_options(options).laws
    isempty(laws) || (s = merge(s, (; material=laws)))
    merge_config(get_default(), s)
    return s
end

# the run settings of a case: its folder (the settings' `run`; when they set none, the layout's own, a file's), the
# others `get_run()`'s (its periods are read by `sequence`); a time, workflow or load steps among its run settings is
# refused
function case_run(case::Case)
    run = Dict{String,Any}(case.settings.run)
    old = [k for k ∈ ("te", "tg", "tep", "workflow", "lstps", "thermal") if haskey(run, k)]
    isempty(old) || throw(ArgumentError("run settings $(old): ElastoPlasm's older ones; a case's times, workflow and load " *
                                        "steps are its periods ([[evolution.period]], `run_periods`; fields.T for thermal)"))
    haskey(run, "folder") || isempty(case.layout.folder) || (run["folder"] = case.layout.folder)
    return case_run(run)
end
# where a case's simulation is written: its run folder, else its layout's file's folder, else `get_run().folder`
function case_folder(case::Case)
    return case_run(case).folder
end

"""
    run_periods(run) -> Vector{Dict}

The periods (the settings' `sequence`, entries of EasyDraw's shared description) that run settings (`case_run`'s:
`te`, `tg`, `tep`, `workflow`, `lstps`) amount to: an elastic dynamic period of `te` with the gravity ramped over `tg`
(`evolution.ramp`, at most `te`) then a plastic one of `tep` (`"elastodynamic! + elastoplastic!"`; none when `tep = 0`);
the first alone (`"elastodynamic!"`); a plastic dynamic period of `te + tep` (`"elastoplastic!"`, gravity in full); an
equilibrium in `lstps` load steps (`sequence.load_steps`), elastic or plastic (`"elastoquasistatic!"`, `"… (plastic)"`).
`period_run` reads them back.
"""
function run_periods(r)
    dynamic(duration; elastic, ramp=0.0) = Dict{String,Any}("evolution" => Dict{String,Any}("analysis" => "dynamic",
        "duration" => Float64(duration), "elastic" => elastic, (ramp > 0 ? ("ramp" => Float64(ramp),) : ())...))
    w = r.workflow
    if quasistatic(w)
        return [Dict{String,Any}("evolution" => Dict{String,Any}("analysis" => "static", "elastic" => w == "elastoquasistatic!"),
                                 "sequence" => Dict{String,Any}("load_steps" => r.lstps))]
    elseif w == "elastoplastic!"
        return [dynamic(r.te + r.tep; elastic=false)]
    end
    first = dynamic(r.te; elastic=true, ramp=min(r.tg, r.te))
    return w == "elastodynamic!" || r.tep == 0 ? [first] : [first, dynamic(r.tep; elastic=false)]
end

"""
    period_run(case) -> NamedTuple

The run settings (`te`, `tg`, `tep`, `workflow`, `lstps`) a case's periods amount to (EasyDraw's `case_evolution`, read
with `get_case_catalog()`; no period: one elastic equilibrium): the forms `run_periods` writes, the others' run
settings `get_run()`'s. A plastic period needs `material.mechanical.behaviour = "plastic"` (ElastoPlasm's default).

# Throws
- `ArgumentError`: periods that are none of these forms (quasi-static, two equilibria, …), which ElastoPlasm does not
  run yet.
"""
function period_run(case::Case)
    catalog = get_case_catalog()
    ps, flow, d = EasyDraw.case_evolution(case; catalog).periods, EasyDraw.case_periods(case), get_run()
    dynamic(p) = p.inertia && !isnothing(p.duration)
    ramp(p) = p.loading isa EasyDraw.Ramp ? p.loading.duration : 0.0
    if length(ps) == 1 && isnothing(ps[1].duration)
        lstps = Int(EasyDraw.period_option(flow[1], "sequence.load_steps"; catalog))
        return (; te=d.te, tg=d.tg, tep=d.tep, workflow=ps[1].plastic ? "elastoquasistatic! (plastic)" : "elastoquasistatic!", lstps)
    elseif length(ps) == 1 && dynamic(ps[1]) && !ps[1].plastic
        return (; te=ps[1].duration, tg=ramp(ps[1]), tep=0.0, workflow="elastodynamic!", lstps=d.lstps)
    elseif length(ps) == 1 && dynamic(ps[1]) && isnothing(ps[1].loading)
        return (; te=0.0, tg=0.0, tep=ps[1].duration, workflow="elastoplastic!", lstps=d.lstps)
    elseif length(ps) == 2 && all(dynamic, ps) && !ps[1].plastic && ps[2].plastic && isnothing(ps[2].loading)
        return (; te=ps[1].duration, tg=ramp(ps[1]), tep=ps[2].duration, workflow="elastodynamic! + elastoplastic!", lstps=d.lstps)
    end
    throw(ArgumentError("these periods are not run by ElastoPlasm yet: an equilibrium (static), or a dynamic elastic " *
                        "period (the gravity ramped) then a dynamic plastic one"))
end
# the run settings a solver holds: `case_run`'s without the folder, which is the case's (`case_folder`)
function solver_run(run)
    r = case_run(run)
    return (; te=r.te, tg=r.tg, tep=r.tep, workflow=r.workflow, lstps=r.lstps)
end

"""
    case_run(run) -> NamedTuple

Run settings (`get_run()`: `folder`, where the simulation is written, a name under `dump/` or a path;
`te`, `tg`, `tep`, `workflow`, `lstps`), given as a `Dict` or `NamedTuple`, missing ones from the
defaults; `workflow` is one of `get_workflows()`. The `fid`/`dir` of older cases are read as `folder`.
"""
function case_run(run)
    default, workflows = get_run(), get_workflows()
    any(k -> string(k) == "thermal", keys(run)) &&
        throw(ArgumentError("run.thermal: ElastoPlasm's older setting; set the shared option fields.T = \"on\""))
    unknown = setdiff(string.(keys(run)), [string.(keys(default))..., "fid", "dir"])
    isempty(unknown) || throw(ArgumentError("unknown run settings $(unknown); known: $(string.(keys(default)))"))
    val(k, d=getfield(default, k)) = run isa AbstractDict ? get(run, string(k), get(run, k, d)) : get(run, k, d)
    old = (d = val(:dir, ""); isempty(d) ? val(:fid, default.folder) : d)  # older cases
    r = (; folder=String(val(:folder, old)), te=Float64(val(:te)), tg=Float64(val(:tg)), tep=Float64(val(:tep)),
           workflow=String(val(:workflow)), lstps=Int(val(:lstps)))
    r.workflow ∈ workflows || throw(ArgumentError("run.workflow = \"$(r.workflow)\" is not one of $(workflows)"))
    (r.te ≥ 0 && r.tg ≥ 0 && r.tep ≥ 0 && r.lstps ≥ 1) || throw(ArgumentError("run times must be ≥ 0 and lstps ≥ 1"))
    return r
end
# the run settings' workflow names, the forms of periods `run_periods` writes: a dynamic elastic period then a plastic
# one, either alone, an equilibrium (elastic or plastic)
function get_workflows()
    return ("elastodynamic! + elastoplastic!", "elastodynamic!", "elastoplastic!", "elastoquasistatic!",
            "elastoquasistatic! (plastic)")
end
quasistatic(workflow) = startswith(workflow, "elastoquasistatic!")


"""
    PointData

The material points a problem starts from, one column or entry per point: the explicit contract between a case
(`case_points`) and the points built from it (`setup_mpts`, `build_solid_phase`, `build_thermal_phase`, `setup_cmp`).

# Fields
- `xp::Matrix{Float64}`: the positions, `D × nmp` [m].
- `vp::Matrix{Float64}`: the initial velocities, `D × nmp` [m/s].
- `ni::Int`: the points per element and axis.
- `zone::Vector{Int}`: the zone each point belongs to, its index in the layout (0 for uniform points).
- `c0`, `cr::Vector{Float64}`: the initial and residual cohesion [Pa].
- `phi::Vector{Float64}`: the friction angle [rad].
- `Hp::Vector{Float64}`: the softening modulus [Pa].
- `sigt::Vector{Float64}`: the tensile strength [Pa], ≥ 0 (the capped Drucker–Prager's).
- `E::Vector{Float64}`: Young's modulus [Pa]; `nu`: Poisson's ratio.
- `rho0::Vector{Float64}`: the grain density [kg/m³]; `n0`: the initial porosity.
- `T::Vector{Float64}`: the temperature [K]; `cp`: the specific heat capacity [J/(kg·K)]; `k`: the thermal
  conductivity [W/(m·K)].

# Constructors
    PointData(xp, vp, ni, zone, c0, cr, phi, Hp, sigt, E, nu, rho0, n0, T, cp, k)
    PointData(xp, ni; material=get_material())

The second, points at rest of one material (`sfrac.jl`'s quadrature points).
"""
struct PointData
    xp   ::Matrix{Float64}
    vp   ::Matrix{Float64}
    ni   ::Int
    zone ::Vector{Int}
    c0   ::Vector{Float64}
    cr   ::Vector{Float64}
    phi  ::Vector{Float64}
    Hp   ::Vector{Float64}
    sigt ::Vector{Float64}
    E    ::Vector{Float64}
    nu   ::Vector{Float64}
    rho0 ::Vector{Float64}
    n0   ::Vector{Float64}
    T    ::Vector{Float64}
    cp   ::Vector{Float64}
    k    ::Vector{Float64}
end

"""
    PointData(xp, ni; material=get_material()) -> PointData

Points at `xp` (D×nmp, `ni` per element and axis), at rest, all of one `material`.
"""
function PointData(xp::AbstractMatrix, ni::Integer; material=get_material())
    n = size(xp, 2)
    f(k) = fill(Float64(getfield(material, k)), n)
    return PointData(Float64.(xp), zeros(size(xp)), Int(ni), zeros(Int, n), f(:c0), f(:cr), f(:phi), f(:Hp), f(:sigt), f(:E), f(:nu),
                     f(:rho0), f(:n0), f(:T), f(:cp), f(:k))
end
