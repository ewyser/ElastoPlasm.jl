export collision

"""
    collision(nel=nothing; folder=nothing, kwargs...) -> Case

Two elastic disks of radius 0.1 m in a 1 × 1 m domain, centred at (0.25, 0.25) and (0.75, 0.75) m, moving towards
each other at 10.5 m/s, read from its case file (`example_file("collision")`, see [`load_example`](@ref)). `nel`
changes the grid (20 × 20 cells in the file); `kwargs` are solver options merged over the file's.
"""
function collision(nel=nothing; kwargs...)
    return load_example("collision", nel; kwargs...)
end
