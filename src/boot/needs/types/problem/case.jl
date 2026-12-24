# ---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------
# What ElastoPlasm reads from a case (EasyDraw's `Case`: a layout with its settings): its tables (the material, the zone
# properties, the run settings, the boundary kinds, the periods), its sides and random field (`case_physics`), its settings
# written in ElastoPlasm's terms (`case_settings`, `static_period`, `dynamic_period`), and the material points a problem starts from (`PointData`)
# ---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------

export AbstractShape, Polygon, Block, Ball, Region, Zone, Layout, Settings, load_layout, load_settings, save_settings,
       Case, save_case, load_case, case_settings, case_physics, static_period, dynamic_period, PointData, get_material, inpolygon

"""
    get_material() -> NamedTuple

The default material of a case, in SI units with angles in radians: Young's modulus `E` [Pa], Poisson's ratio `nu`,
grain density `rho0` [kg/m³], cohesion `c0` and residual cohesion `cr` [Pa], friction angle `phi` [rad], softening
modulus `Hp` [Pa], tensile strength `sigt` [Pa], ≥ 0 (read by the capped Drucker–Prager only, `"DPC"`), initial porosity `n0`, temperature `T` [K], specific heat capacity `cp` [J/(kg·K)], thermal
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
name (`case_settings` writes them, `check_zones` checks them, `continuum_constants` reads them). `rho0` is the grain density, the description's `rho_s`; `sigt`, the tensile strength, its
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
# the parts of a case's options that are EasyDraw's shared description; ElastoPlasm's own sections are in the method
# container, `[solver]` tagged `method = "elastoplasm"` (`solver_options`)
function get_shared_parts()
    return ("material", "fields", "evolution")
end
# ElastoPlasm's name, the tag of its options in a case (EasyDraw's `case_solver`)
function method_name()
    return "elastoplasm"
end
# ElastoPlasm's own option sections in a case's options: its container's, without the tag; none when the container is
# another method's (EasyDraw says so); any other part than the shared ones and the container is refused
function solver_options(options::AbstractDict)
    part = EasyDraw.solver_part()
    other = [k for k ∈ keys(options) if k ∉ get_shared_parts() && k != part]
    isempty(other) || throw(ArgumentError("options $(sort(collect(other))): not a part of a case; a method's own options go " *
                                          "under [$part] (method = \"$(method_name())\")"))
    d = get(options, part, Dict{String,Any}())
    if !own_solver(options)
        tag = d["method"]
        @info "The case's solver options are for $tag, not $(method_name()): $(method_name())'s defaults are used."
        return Dict{String,Any}()
    end
    return Dict{String,Any}(k => v for (k, v) ∈ d if k != "method")
end
# whether a case's `[solver]` container is ElastoPlasm's: untagged (or absent) or tagged `elastoplasm`
function own_solver(options::AbstractDict)
    tag = EasyDraw.getoption(options, EasyDraw.solver_part(), ["method"])
    return isnothing(tag) || tag == method_name()
end
# ElastoPlasm's own option sections as a case's options: its tagged container, or nothing when there are none
function solver_container(own::AbstractDict)
    isempty(own) && return Dict{String,Any}()
    return Dict{String,Any}(EasyDraw.solver_part() => merge(Dict{String,Any}("method" => method_name()), own))
end

"""
    shared_options(options) -> NamedTuple

What ElastoPlasm reads of the shared description's options in a case's `options`: `laws`, `(; plastic, elastic)` as
far as set (`material.mechanical.model`, `material.mechanical.law`), and `thermal`, whether `fields.T` is `"on"`.
`material.mechanical.behaviour` is read but not used yet (each period says whether it is plastic).

# Throws
- `ArgumentError`: an option of the shared parts it does not read (water, ice, freezing, …; ElastoPlasm's older
  `material.elastic`/`material.plastic`), `fields.u` off, `fields.pw` on, or a negative gravity `evolution.G`.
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
    Float64(get(flat, "evolution.G", 9.81)) ≥ 0 || throw(ArgumentError("evolution.G: a gravity is ≥ 0 m/s²"))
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
# the default run settings of a case: the folder of its output, under dump/
function get_run()
    return (; folder="problem")
end
# the load steps of an equilibrium, when a period does not give them
function get_load_steps()
    return 10
end

"""
    static_period(; load_steps=get_load_steps(), plastic=false) -> Dict
    dynamic_period(duration; plastic=false, ramp=0.0) -> Dict

A period of a case written in code (`case_settings(; periods=[…])`), as the settings' `sequence` holds it (an entry of
EasyDraw's shared description, `[[evolution.period]]` in a file): an equilibrium, solved by dynamic relaxation in
`load_steps` load steps (the shared `evolution.load_steps`); or `duration` [s] of dynamic motion (explicit), the gravity ramped over
its first `ramp` seconds (none when 0; a ramp only on the first period). Each is elastic unless `plastic`.

```julia
case_settings(; periods=[static_period(), dynamic_period(5.0; plastic=true)])   # loaded, then flowing
```
"""
function static_period(; load_steps::Integer=get_load_steps(), plastic::Bool=false)
    load_steps ≥ 1 || throw(ArgumentError("load_steps must be ≥ 1"))
    return Dict{String,Any}("evolution" => Dict{String,Any}("analysis" => "static", "elastic" => !plastic,
                                                           "load_steps" => Int(load_steps)))
end
function dynamic_period(duration::Real; plastic::Bool=false, ramp::Real=0.0)
    duration > 0 && 0 ≤ ramp ≤ duration || throw(ArgumentError("a period's duration must be > 0, its ramp in [0, duration]"))
    e = Dict{String,Any}("analysis" => "dynamic", "duration" => Float64(duration), "elastic" => !plastic)
    ramp > 0 && (e["ramp"] = Float64(ramp))
    return Dict{String,Any}("evolution" => e)
end
# the periods of a case written in code that sets none: 10 s elastic, the gravity ramped over them, then 5 s plastic
function get_periods()
    return [dynamic_period(10.0; ramp=10.0), dynamic_period(5.0; plastic=true)]
end
# the boundary condition a side may have
function get_boundary_kinds()
    return (:free, :roller, :fixed)
end
# the shapes (`Polygon`, `Block`, `Ball`, `Region`, their `inside` rule), `Zone`, `Layout`, `Settings` and `Case` are
# EasyDraw's (lib/EasyDraw), imported in boot.jl; a case's zones may set only `get_zone_properties()`, checked by
# `check_zones`

"""
    case_settings(; properties=Dict(), material=(;), bcs=nothing, solver=(;), thermal=false, G=9.81, periods=get_periods(), run=(;)) -> Settings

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
- `G`: the gravity [m/s²], the shared option `evolution.G` (written when not 9.81);
- `periods`: the periods (`static_period`, `dynamic_period`), the settings' `sequence`; by default 10 s elastic, the
  gravity ramped over them, then 5 s plastic (`get_periods()`);
- `run`: the run settings, `(; folder)` (`case_run`).

# Throws
- `ArgumentError`: for an unknown or invalid option or run setting, or a `bcs` that is not 2×2 or 3×2.
"""
function case_settings(; properties=Dict(), material=(;), bcs=nothing, solver=(;), thermal::Bool=false, G::Real=9.81,
                       periods::AbstractVector=get_periods(), run=(;))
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
    options  = merge_options(solver_container(option_labels(config_dict(s))), laws)
    thermal && (options = merge_options(options, Dict{String,Any}("fields" => Dict{String,Any}("T" => "on"))))
    G == 9.81 || (options = merge_options(options, Dict{String,Any}("evolution" => Dict{String,Any}("G" => Float64(G)))))
    case_options(options)                                    # checked: an unknown option errors here, not at setup
    r = case_run(run)
    return EasyDraw.Settings(; zones, defaults, sides, options, run=Dict{String,Any}("folder" => r.folder),
                               sequence=[Dict{String,Any}(p) for p ∈ periods])
end
# the sides of a `bcs` matrix, one [lower upper] row per axis (its rows give the dimension), a roller side left out:
# what a side not set is (`case_bcs`)
function case_sides(bcs::AbstractMatrix)
    size(bcs, 1) ∈ (2, 3) && size(bcs, 2) == 2 || throw(ArgumentError("bcs is one [lower upper] row per axis (2×2 or 3×2)"))
    return Dict(side => string(bcs[axis, k]) for (side, (axis, k)) ∈ side_axes(size(bcs, 1)) if bcs[axis, k] != :roller)
end

"""
    case_physics(case) -> NamedTuple

What ElastoPlasm reads from a case's settings besides its continuum, checked: the sides, the random field and the
thermal switch, which `discretize(case)` takes with the continuum (`case_continuum`, which holds the zones' constants
and the laws, `continuum_constants`). It checks every value of the settings: the zones' and defaults' keys (which the
continuum's reading does not), the options and the run settings.

# Fields
- `bcs::Matrix{Symbol}`: the boundary condition of each side, one `[lower upper]` row per axis (x, then y in 3D,
  then z): the settings' `sides`, `"left"`/`"right"`, `"front"`/`"back"`, `"bottom"`/`"top"`, each `:free`,
  `:roller` (a side not set) or `:fixed`.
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
    own = own_solver(s.options)                              # another method's zone values (`solver.…`) are not read
    mine(vals) = own ? vals : Dict{String,Any}(k => v for (k, v) ∈ vals if !startswith(k, EasyDraw.solver_part() * "."))
    check_zones(Dict(name => mine(v) for (name, v) ∈ s.zones))   # the zones' and defaults' keys, checked
    check_defaults(mine(s.defaults))
    d   = get_default()
    grf = haskey(options, :grf) ? merge_config(d.grf, options.grf; path="grf.") : d.grf
    return (; bcs=case_bcs(s.sides, length(l.L)), grf, thermal=shared_options(s.options).thermal)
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
# each zone's values, by zone name, checked: material constants (numbers) and a velocity (numbers)
function check_zones(zones)
    known = get_zone_properties()
    for (name, values) ∈ zones
        p   = Dict{Symbol,Any}(shared_name(k, "zone \"$name\"") => v for (k, v) ∈ values)
        bad = setdiff(keys(p), known)
        isempty(bad) || throw(ArgumentError("zone \"$name\": unknown properties $(collect(bad)); known: $(known)"))
        all(((k, v),) -> k == :v ? v isa Vector{Float64} : v isa Float64, p) ||
            throw(ArgumentError("zone \"$name\": its material constants are numbers, its velocity v a list of numbers"))
    end
    return nothing
end
# the defaults, checked: material constants; a velocity among them (the window writes every zone value's default) only
# at rest, a zone's own velocity being its `v`
function check_defaults(defaults)
    m, d = Dict{Symbol,Any}(shared_name(k, "the defaults") => v for (k, v) ∈ defaults), get_material()
    v = pop!(m, :v, Float64[])
    all(iszero, v) || throw(ArgumentError("the defaults: an initial velocity $(getfield(get_shared_keys(), :v)) is a zone's"))
    bad  = setdiff(keys(m), keys(d))
    isempty(bad) || throw(ArgumentError("unknown material constants $(collect(bad)); known: $(keys(d))"))
    return nothing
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
# a case's options as values: ElastoPlasm's own sections (its container, `solver_options`), and the laws the shared
# description sets as the section `material` (`shared_options`), checked against get_default() (an unknown field errors)
function case_options(options)
    own  = solver_options(options)
    s    = named_tuple(option_values(own))
    laws = shared_options(options).laws
    isempty(laws) || (s = merge(s, (; material=laws)))
    merge_config(get_default(), s)
    return s
end

# the run settings of a case: its folder (the settings' `run`; when they set none, the layout's own, a file's); its
# periods are read by `sequence`
function case_run(case::Case)
    run = Dict{String,Any}(case.settings.run)
    haskey(run, "folder") || isempty(case.layout.folder) || (run["folder"] = case.layout.folder)
    return case_run(run)
end
# where a case's simulation is written: its run folder, else its layout's file's folder, else `get_run().folder`
function case_folder(case::Case)
    return case_run(case).folder
end

"""
    case_run(run) -> NamedTuple

Run settings (`get_run()`: `folder`, where the simulation is written, a name under `dump/` or a path), given as a
`Dict` or `NamedTuple`, missing ones from the defaults. The `fid`/`dir` of older cases are read as `folder`. ElastoPlasm's
older settings (`te`, `tg`, `tep`, `workflow`, `lstps`, `thermal`) are refused, naming what replaced them.
"""
function case_run(run)
    default = get_run()
    old = [string(k) for k ∈ keys(run) if string(k) ∈ ("te", "tg", "tep", "workflow", "lstps")]
    isempty(old) || throw(ArgumentError("run settings $(old): ElastoPlasm's older ones; a case's times and load steps are its " *
                                        "periods ([[evolution.period]] in a file; `periods` with `static_period`, `dynamic_period` in code)"))
    any(k -> string(k) == "thermal", keys(run)) &&
        throw(ArgumentError("run.thermal: ElastoPlasm's older setting; set the shared option fields.T = \"on\""))
    unknown = setdiff(string.(keys(run)), [string.(keys(default))..., "fid", "dir"])
    isempty(unknown) || throw(ArgumentError("unknown run settings $(unknown); known: $(string.(keys(default)))"))
    val(k, d=getfield(default, k)) = run isa AbstractDict ? get(run, string(k), get(run, k, d)) : get(run, k, d)
    old = (d = val(:dir, ""); isempty(d) ? val(:fid, default.folder) : d)  # older cases
    return (; folder=String(val(:folder, old)))
end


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
