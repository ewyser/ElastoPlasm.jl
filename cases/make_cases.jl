# Writes the examples' case files, cases/<name>/<name>_case.toml, once: from the functions that built the examples
# until they became loaders of these files (ElastoPlasm before `feat-continuum`). Kept as the record of how each file
# was made; edit the files themselves (by hand, or in the window: draw_case(load_case(file))), not this script, which
# needs that older ElastoPlasm to run. From the repository's root: julia --project=. cases/make_cases.jl
# The files it wrote held ElastoPlasm's own keys (`[case.zone.<name>]`, `[case.defaults]`, `[material]` with
# `elastic`/`plastic`, `run.thermal`); on 2026-12-17 (`feat-continuum`, Phase 4 step 2) they were rewritten in the keys of
# EasyDraw's shared description (`get_shared_keys()`: `[material.zone.<name>]`, `[fields.zone.<name>]`,
# `[material.mechanical]` with `law`/`model`/`behaviour`, `fields.T = "on"`) with every side written, each example's
# setup bit-identical (`test_setup`). Later, by hand: the block's `c0`/`cr` written as 20/√2 kPa (Phase 4 step 5, von
# Mises `c0` a √J₂ strength, its run bit-identical), and `slump_static/` added (step 6), the slump's file with other
# periods.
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
