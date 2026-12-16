export thermal

"""
    thermal(nel=nothing; folder=nothing, kwargs...) -> Case

Heat diffusing out of a 64.16 × 16.04 m block of material filling the domain, its sides held at their temperature,
read from its case file (`example_file("thermal")`, see [`load_example`](@ref)); run by `thermodynamic!`. `nel`
changes the grid (40 × 10 cells in the file); `kwargs` are solver options merged over the file's.
"""
function thermal(nel=nothing; kwargs...)
    return load_example("thermal", nel; kwargs...)
end
