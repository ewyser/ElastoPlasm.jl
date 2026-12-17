export block

"""
    block(nel=nothing; folder=nothing, workflow=nothing, kwargs...) -> Case

The 8 × 8 m self-weight block of Sutcliffe et al. (2026, IJNME 127:e70384) §4.3, in a 16 × 9 m domain: von Mises
(the paper's `ρ_y = 20 kPa` read as a Lode radius, `√(2J₂) ≤ 20 kPa`: `c0 = 20/√2 kPa`, `c0` being a √J₂ strength), Hencky, `ρ0 = 1111 kg/m³`, `E = 1 MPa`, `ν = 0.3`, a smooth base, GIMP, solved
quasi-statically (an equilibrium, by dynamic relaxation), read from its case file (`example_file("block")`, see
[`load_example`](@ref)). `nel` changes the grid (64 × 36 cells, h = 0.25 m, in the file); `kwargs` are solver options
merged over the file's.

```julia
file = setup(block([16, 9]; workflow="elastoquasistatic! (plastic)"))   # h = 1 m, the paper's grid, plastic
solve!(file)
```
"""
function block(nel=nothing; kwargs...)
    return load_example("block", nel; kwargs...)
end
