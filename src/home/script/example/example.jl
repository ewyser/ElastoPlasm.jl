export example_file

"""
    example_file(name) -> String

The case file of the example `name` (`"slump"`, `"collapse"`, `"block"`, `"thermal"`, `"collision"`):
`cases/<name>/<name>_case.toml` in the package. The file is the example; its function (`slump()`, …) loads it.
`cases/make_cases.jl` records how each was first written.
"""
function example_file(name::AbstractString)
    return joinpath(dirname(SRC), "cases", name, "$(name)_case.toml")
end

"""
    load_example(name, nel=nothing; width=nothing, folder=nothing, workflow=nothing, kwargs...) -> Case

The example `name` read from its case file ([`example_file`](@ref)), with changes:

- `nel`: another grid (cells per axis); the geometry stays the file's. Three entries make a 2D example 3D,
  extruded along y over `width` [m] (its x–z shapes extend along y).
- `folder`, `workflow`: the run settings of these names.
- `kwargs`: solver options (`get_default()`'s sections, e.g. `cli()...`), merged over the file's field by field (a
  value that is not a section, such as a list, replaces it); `bcs` sets the sides.

# Throws
- `ArgumentError`: when `nel` has three entries for a 2D example and no `width` is given, or another number of
  entries than the domain has.
"""
function load_example(name::AbstractString, nel=nothing; width=nothing, folder=nothing, workflow=nothing, kwargs...)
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
    options = merge_options(merge_options(s.options, option_labels(config_dict(solver))), laws)
    case_options(options)                                    # checked: an unknown option errors here
    run = copy(s.run)
    isnothing(folder) || (run["folder"] = folder)
    sequence = isnothing(workflow) ? s.sequence : run_periods(merge(period_run(case), (; workflow)))   # another workflow's periods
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
