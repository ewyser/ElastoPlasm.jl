export slump

"""
    slump(nel=nothing; width=nothing, folder=nothing, kwargs...) -> Case

The slump, read from its case file (`example_file("slump")`, see [`load_example`](@ref)): a 64.16 × 16.04 m domain, a
slope `z = 0.625 Lx − 1.25 x` up to 12.03 m (the highest sub-cell boundary below 12.8 m on 40 × 10 cells) on a base
layer `z < 1.92 m`; below 3.84 m the material is weaker (friction angle 7.5°) and three times warmer. `nel` changes
the grid (40 × 10 cells in the file), not the geometry; three entries and a `width` extrude it along y. `kwargs` are
solver options merged over the file's, e.g. `cli()...`; the random field `grf` perturbs the cohesion. The plasticity is
regularized, `stab.eta_vp = 1.0e4` Pa·s (Popov et al. 2025): on this slump it keeps the peak plastic strain within 4%
from 40×10 to 80×20 elements, where rate-independent plasticity grows by 45%; `stab=(; eta_vp=0.0)` runs
rate-independent. `setup(slump(…))` builds it and returns the `.jld2` path.

```julia
jld2 = setup(slump(; cli()...))
execute!(jld2)
```
"""
function slump(nel=nothing; kwargs...)
    return load_example("slump", nel; kwargs...)
end
