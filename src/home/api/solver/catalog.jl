export get_catalog, write_catalog                            # EasyDraw's write_catalog: get_catalog() as a TOML file

"""
    get_catalog() -> Dict

What the drawing window offers for a case (`draw_case`), as plain data shaped like a catalog's TOML (EasyDraw reads it:
`EasyDraw.Catalog`, `write_catalog`), built from the tables that define it: EasyDraw's shared description
(`description_catalog()`) as far as ElastoPlasm reads it, the zone constants of `get_shared_keys()` with
`get_material()`'s defaults, the laws (`material.mechanical.law`, `.model`, `.behaviour`; `get_default()`'s laws) and the
thermal switch `fields.T`; the boundary kinds (`get_boundary_kinds()`, roller by default); every solver option of
`get_option()` but the laws with its `get_default()` value (but `dtype.T0`/`dtype.bits`, set from `dtype.precision` by
`solver_instr`, and `solution`, set per period), quantities by their readable names (`shown_name`), each in the method
container (`solver.basis.which`, …; `"method" => "elastoplasm"`, so the window tags them); and the periods (the
Workflow page, `"entry" => "period"`): the shared `evolution.analysis` (`static`, an equilibrium by dynamic relaxation,
or `dynamic`, explicit), `elastic`, `duration`, `ramp`, and an equilibrium's `load_steps` (`get_load_steps()`). One `Dict` per field: `key`, `kind` (`"menu"`, `"numeric"`, `"integer"`,
`"list"`), `label`, `values`, `default`, `scale` (shown = SI × scale), `min`, `show_if`, `names`.
"""
function get_catalog()
    m, def = get_material(), get_default()
    shared, keys_ = EasyDraw.description_catalog(), get_shared_keys()
    zone = Dict{String,Any}[]                                # the shared zone fields ElastoPlasm reads, its defaults
    for f ∈ shared["zone"]
        name = findfirst(==(f["key"]), keys_)
        isnothing(name) && continue
        f = copy(f)
        name == :v || (f["default"] = getfield(m, name))
        push!(zone, f)
    end
    own = Dict("material.mechanical.law" => def.material.elastic, "material.mechanical.model" => def.material.plastic,
               "material.mechanical.behaviour" => "plastic", "fields.u" => "on", "fields.T" => "off")
    options = Dict{String,Any}[]                              # the shared options ElastoPlasm reads, its defaults
    for f ∈ shared["options"]
        haskey(own, f["key"]) || continue
        f = copy(f)
        f["default"] = own[f["key"]]
        f["key"] == "fields.u" && (f["values"] = ["on"])       # the displacement is always solved
        push!(options, f)
    end
    sections = [x for x ∈ shared["sections"] if x["switch"] ∈ ("fields.u", "fields.T")]
    function walk(o, d, sec, path)
        if o isa Tuple && length(o) == 2 && o[1] isa AbstractString
            skip = (sec == "dtype" && path ∈ (["T0"], ["bits"])) || sec == "solution" || isempty(o[2])
            skip || push!(options, option_field(sec, path, o[2], d))
        elseif o isa NamedTuple
            foreach(k -> walk(getfield(o, k), getfield(d, k), sec, [path; string(k)]), keys(o))
        end
    end
    opt = get_option()
    foreach(k -> k == :material || walk(getfield(opt, k), getfield(def, k), string(k), String[]), keys(opt))   # laws: shared
    pages = ["material", "fields", "basis", "stab", "grf", "plot", "output", "dtype", "backend"]   # the window's order
    section(key) = (p = split(key, "."); p[1] == EasyDraw.solver_part() ? p[2] : p[1])                 # as the window
    page(f) = something(findfirst(==(section(f["key"])), pages), length(pages) + 1)                     # others last
    sequence = Dict{String,Any}[]                             # a period: the shared keys ElastoPlasm runs, its load steps
    for f ∈ shared["sequence"]
        f["key"] ∈ ("evolution.analysis", "evolution.elastic", "evolution.duration", "evolution.ramp", "evolution.load_steps") || continue
        f = copy(f)
        f["key"] == "evolution.analysis" && (f["values"] = ["static", "dynamic"])
        f["key"] == "evolution.load_steps" && (f["default"] = get_load_steps())
        push!(sequence, f)
    end
    return Dict{String,Any}("zone" => zone, "options" => sort(options; by=page), "sequence" => sequence, "entry" => "period",
                            "method" => method_name(),
                            "sections" => sections,
                            "boundary" => Dict{String,Any}("kinds" => string.(collect(get_boundary_kinds())),
                                                           "colors" => ["#cccccc", "#4682b4", "#b22222"], "default" => "roller"))
end
# one field of the catalog: its key and the entries given (an entry left `nothing` is left out)
function catalog_field(key; kwargs...)
    return Dict{String,Any}("key" => key, (string(k) => v for (k, v) ∈ kwargs if !isnothing(v))...)
end
# the option at `path` below section `sec`: a list (`multi_select`, labelled by its group, "point · solid", its values by
# their readable names), a number (any value, `free_numeric`), or a drop-down
function option_field(sec, path, vals, d)
    key = join([EasyDraw.solver_part(); sec; path], ".")                   # in the method container
    if multi_select([sec; path])
        return catalog_field(key; kind="list", label=length(path) > 1 ? join(path[2:end], " · ") : join(path, "."), values=vals,
                             default=d, names=[shown_name([sec; path], v) for v ∈ vals])
    end
    kind = free_numeric(d) ? (d isa Integer ? "integer" : "numeric") : "menu"
    return catalog_field(key; kind, label=join(path, "."), values=vals, default=d)
end
