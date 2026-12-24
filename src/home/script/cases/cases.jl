export example, example_file

"""
    example_file(name) -> String

The case file of the example `name`: `src/home/script/cases/<name>/<name>_case.toml` in the package. The file is the
example, its description in its header; [`example`](@ref) loads it.
"""
function example_file(name::AbstractString)
    return joinpath(@__DIR__, name, "$(name)_case.toml")
end

"""
    example() -> Vector{String}
    example(name, nel=nothing; width=nothing, folder=nothing, periods=nothing, kwargs...) -> Case

The examples' names (each a folder beside this file with its case file: `"slump"`, `"slump_static"`, `"block"`,
`"collapse"`, `"thermal"`, `"collision"`); or the example `name` read from its case file ([`example_file`](@ref), whose
header describes it), with changes:

- `nel`: another grid (cells per axis); the geometry stays the file's. Three entries make a 2D example 3D,
  extruded along y over `width` [m]: its x–z shapes extend along y.
- `folder`: the run's folder; `periods`: other periods (`static_period`, `dynamic_period`).
- `kwargs`: solver options (`get_default()`'s sections, e.g. `cli()...`), merged over the file's field by field (a
  value that is not a section, such as a list, replaces it); `bcs` sets the sides.

```julia
example()                                      # the examples
file = setup(example("slump"; cli()...))       # the slump, options from the command line
file = setup(example("slump", [80, 20]))       # on a finer grid
```

# Throws
- `ArgumentError`: an example that does not exist; `nel` with three entries for a 2D example and no `width`, or
  another number of entries than the domain has.
"""
function example()
    return sort([d for d ∈ readdir(@__DIR__) if isfile(example_file(d))])
end
function example(name::AbstractString, nel=nothing; width=nothing, folder=nothing, periods=nothing, kwargs...)
    isfile(example_file(name)) || throw(ArgumentError("no example \"$name\"; the examples: $(example())"))
    case = load_case(example_file(name))
    l, s = case.layout, case.settings
    L = l.L
    if !isnothing(nel)
        if length(nel) == 3 && length(L) == 2
            isnothing(width) && throw(ArgumentError("a 3D $name needs a width along y (width=…)"))
            L = [L[1], Float64(width), L[2]]
        end
        length(nel) == length(L) || throw(ArgumentError("nel has $(length(nel)) entries; the domain $(length(L))"))
    end
    layout = Layout(; L, nel=isnothing(nel) ? l.nel : nel, ni=l.ni, zones=l.zones, groups=l.groups)
    solver = (; kwargs...)
    sides = copy(s.sides)
    if haskey(solver, :bcs)                                  # the boundary conditions among the solver options
        sides = case_sides(Symbol.(solver.bcs.dirichlet))
        solver = Base.structdiff(solver, NamedTuple{(:bcs,)})
    end
    laws = haskey(solver, :material) ? law_options(solver.material) : Dict{String,Any}()
    solver = Base.structdiff(solver, NamedTuple{(:material,)})
    own = merge_options(solver_options(s.options), option_labels(config_dict(solver)))   # the example's own, then kwargs'
    options = merge_options(merge(Dict{String,Any}(k => v for (k, v) ∈ s.options if k ∈ get_shared_parts()), solver_container(own)), laws)
    case_options(options)                                    # checked: an unknown option errors here
    run = copy(s.run)
    isnothing(folder) || (run["folder"] = folder)
    sequence = isnothing(periods) ? s.sequence : [Dict{String,Any}(p) for p ∈ periods]
    settings = EasyDraw.Settings(; zones=s.zones, defaults=s.defaults, sides, options, run, groups=s.groups,
                                   group_values=s.group_values, sequence)
    return Case(layout, settings)
end

# `over` merged into `base`, both options nested by their keys' parts: tables field by field, other values replaced
function merge_options(base::AbstractDict, over::AbstractDict)
    out = Dict{String,Any}(base)
    for (k, v) ∈ over
        out[k] = v isa AbstractDict && get(base, k, nothing) isa AbstractDict ? merge_options(base[k], v) : v
    end
    return out
end
