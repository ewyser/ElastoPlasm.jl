# Writes the examples' case files, cases/<name>/<name>_case.toml, once: from the functions that built the examples
# until they became loaders of these files (ElastoPlasm before `feat-continuum`). Kept as the record of how each file
# was made; edit the files themselves (by hand, or in the window: draw_case(load_case(file))), not this script, which
# needs that older ElastoPlasm to run. From the repository's root: julia --project=. cases/make_cases.jl
using ElastoPlasm
const EP = ElastoPlasm

L = [64.1584, 64.1584/4.0]
examples = [
    "slump"     => slump(L, [40, 10]),                       # the slope's top on the sub-cell lattice of 40 × 10 cells
    "collapse"  => EP.collapse([40, 20]),
    "block"     => EP.block(),
    "thermal"   => EP.thermal(L, [40, 10]),
    "collision" => EP.collision([1.0, 1.0], [20, 20]),
]
for (name, case) ∈ examples
    file = joinpath(@__DIR__, name, "$(name)_case.toml")
    save_case(file, case)
    println(file)
end
