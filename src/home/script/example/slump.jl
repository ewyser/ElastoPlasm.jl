export slump

"""
    slump(L, nel; lz=12.8, ni=2, folder="slump", kwargs...) -> Case

The slump: a slope `z = 0.625 Lx − 1.25 x` cut into a layer of height `lz` on a base layer
`z < 0.15 lz` that spans the domain; below `z = 0.3 lz` the material is weaker (friction angle 7.5°)
and three times warmer. `L`, `nel` are 2D (x, z) or 3D (x, y, z, extruded along y); the material
fills the sub-cells wholly below `lz` (the slope polygon's top is on the sub-cell lattice). `kwargs`
are solver options (`get_default()`'s sections), e.g. `cli()...`; the random field `grf` perturbs the cohesion. The
plasticity is regularized by default, `stab.eta_vp = 1.0e4` Pa·s (Popov et al. 2025): on this slump it keeps the peak
plastic strain within 4% from 40×10 to 80×20 elements, where rate-independent plasticity grows by 45%. A `stab` given
merges over it field by field, so `stab=(; eta_vp=0.0)` runs rate-independent (as does `cli()...`, whose `stab` carries
`get_default()`'s `eta_vp = 0`).
`setup(slump(…))` builds it and returns the `.jld2` path.

```julia
jld2 = setup(slump([64.1584, 16.0396], [40, 10]; cli()...))
execute!(jld2; workflows=[elastodynamic!, elastoplastic!])
```
"""
function slump(L, nel; lz=12.80, ni::Integer=2, folder::String="slump", kwargs...)
    Lx, sub = L[1], L[end]/(nel[end]*ni)                      # sub-cell height
    wl   = 0.15*lz
    top  = min(sub*floor(lz/sub), 0.625*Lx)                    # top of the whole sub-cells below lz (or of the slope)
    xs(z) = (0.625*Lx - z)/1.25                                # the slope line
    slope = Polygon([[0.0, 0.0], [Lx, 0.0], [Lx, wl], [xs(wl), wl], [xs(top), top], [0.0, top]])
    base  = Polygon([[0.0, 0.0], [Lx, 0.0], [Lx, wl], [xs(wl), wl], [xs(2wl), 2wl], [0.0, 2wl]])
    zones = [Zone("slope", slope), Zone("base", base)]
    properties = Dict("base" => (; phi=7.5*π/180, T=3.0*get_material().T))
    solver = merge((; kwargs...), (; stab=merge((; eta_vp=1.0e4), get(kwargs, :stab, (;)))))   # regularized by default
    return Case(Layout(; L, nel, ni, zones), case_settings(; properties, solver, run=(; folder, te=10.0, tg=10.0, tep=5.0)))
end
