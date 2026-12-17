"""
    Time{T1,T2}

The clock of a period being solved: an explicit period runs from `t[1]` to `t[2]` (its end), the gravity ramped up
over its first `ramp` seconds; an equilibrium counts its load steps in `t[1]`, from 0.

# Fields
- `t ::Vector{T2}`: the current time, then the period's end [s] (load steps in an equilibrium).
- `ramp ::T2`: how long the gravity is ramped up from the period's start [s]; 0: in full.

`T1` and `T2` are the index and float types (`T1` names the problem's, no field holds it).

# Constructors
    Time{T1,T2}(t, ramp)

`solve!` builds one for each period (`period_problem`).
"""
struct Time{T1,T2}
    t    ::Vector{T2}
    ramp ::T2
end
