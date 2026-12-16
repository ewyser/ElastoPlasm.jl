export collapse

"""
    collapse(nel=nothing; folder=nothing, workflow=nothing, kwargs...) -> Case

A dry granular Drucker–Prager block `[0, 0.2] × [0, 0.1]` m released under gravity in a 0.92 × 0.22 m domain, as
MaterialPointSolver.jl's `2d_collapse.jl` reference (LandslideSIM): its domain, block and material (`ρ0 = 2650`,
`E = 8.4e5`, `ν = 0.3`, `ϕ = 19.8°`, no cohesion), read from its case file (`example_file("collapse")`, see
[`load_example`](@ref)). A fixed (no-slip) base, so that the material piles up. `nel` changes the grid (40 × 20 cells
in the file); `kwargs` are solver options merged over the file's.
"""
function collapse(nel=nothing; kwargs...)
    return load_example("collapse", nel; kwargs...)
end
