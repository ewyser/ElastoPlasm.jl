"""
    case_numerics(case; overrides…) -> NamedTuple

A case's numerical options (its option sections that are not physics, `get_physics_sections()`), with `overrides`
merged over them field by field: what `sequence(case)`, `discretize(case)` and `check_case` read.

# Throws
- `ArgumentError`: an override that is physics (set it in the case), or an unknown or invalid option.
"""
function case_numerics(case::Case; overrides...)
    o = named_tuple((; overrides...))
    refuse_physics(o)
    s = case.settings
    own     = merge_dicts(solver_options(s.options), option_labels(config_dict(o)))   # the overrides over its own options
    options = merge(Dict{String,Any}(k => v for (k, v) ∈ s.options if k ∈ get_shared_parts()), solver_container(own))
    return (; (k => v for (k, v) ∈ pairs(case_options(options)) if k ∉ get_physics_sections())...)
end
# solver options that are a case's physics are refused: set them in the case
function refuse_physics(options)
    physics = [k for k ∈ keys(options) if k ∈ (get_physics_sections()..., :bcs)]
    isempty(physics) || throw(ArgumentError("$(join(physics, ", ")): the case's physics; set it in the case (its settings)"))
    return nothing
end
# `b`'s entries over `a`'s, nested tables merged entry by entry
function merge_dicts(a::AbstractDict, b::AbstractDict)
    out = Dict{String,Any}(a)
    for (k, v) ∈ b
        out[k] = haskey(out, k) && out[k] isa AbstractDict && v isa AbstractDict ? merge_dicts(out[k], v) : v
    end
    return out
end
# the fields of a configuration that differ from `ref`'s, sections recursively (unchanged sections left out)
function config_changes(c::NamedTuple, ref::NamedTuple)
    out = Pair{Symbol,Any}[]
    for k ∈ keys(c)
        v, r = getfield(c, k), get(ref, k, nothing)
        if v isa NamedTuple && r isa NamedTuple
            d = config_changes(v, r)
            isempty(d) || push!(out, k => d)
        elseif !isequal(v, r)
            push!(out, k => v)
        end
    end
    return (; out...)
end
