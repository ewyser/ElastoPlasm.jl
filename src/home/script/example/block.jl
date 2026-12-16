export block

"""
    block(nel=nothing; folder=nothing, workflow=nothing, kwargs...) -> Case

The 8 × 8 m self-weight block of Sutcliffe et al. (2026, IJNME 127:e70384) §4.3, in a 16 × 9 m domain: von Mises
(`c0 = 20 kPa`, read as a Lode radius), Hencky, `ρ0 = 1111 kg/m³`, `E = 1 MPa`, `ν = 0.3`, a smooth base, GIMP, solved
quasi-statically (`elastoquasistatic!`, an implicit solver), read from its case file (`example_file("block")`, see
[`load_example`](@ref)). `nel` changes the grid (64 × 36 cells, h = 0.25 m, in the file); `kwargs` are solver options
merged over the file's.

```julia
jld2 = setup(block([16, 9]))                                      # h = 1 m, the paper's grid
execute!(jld2; workflows=[(a...) -> elastoquasistatic!(a...; lstps=10, G=10.0, plastic=true)])
```
"""
function block(nel=nothing; kwargs...)
    return load_example("block", nel; kwargs...)
end
