# Dynamic relaxation with aggregation diverges on the §4.3 block at h = 0.25 m

**Status: open** (branch `feat-dr-aggregation`, 2026-12-16). Cause not found; one hypothesis refuted.

## Symptom

`block([64, 36]; stab=(; sfrac=0.0, aggregate=true))`, `elastoquasistatic!(…; lstps=10, G=10.0, plastic=true)`, `-t 1`:
load steps 1–8 converge in 1,829, 1,780, 1,747, 2,034, 6,115, 10,446, 11,005, 12,477 iterations (as `sfrac`: 1,826 …
12,135), then step 9 diverges to NaN. Before `relax!` stopped on a non-finite residual it iterated on NaN up to its
1e6 cap. With `lstps=20`, a later step converges (16,416 iterations) to a state in which a point has left the mesh
(`BoundsError`, element −41, below the base) at the next `ignite`. `sfrac` finishes both (82,905 and 127,019
iterations). At h = 1 m (`block([16, 9])`, the paper's grid) aggregation completes (16,989 iterations, run-out 5.81 m).

## What is known

- **From one saved state (after step 8, `dump/aggregation/after_step8.jld2`), only aggregation diverges:** step 9 with
  no treatment and with `sfrac` stays finite (neither converges within 40,000 iterations); aggregation goes NaN at
  iteration ~5,400 (ζ_M = 2) or stalls inverted (det ΔF = −1.56, residual 11, ζ_M = 4).
- **Before the blow-up the iteration is sensible:** residual 4e-1 → 8e-3 over 5,200 iterations, the toe's base
  nodes moving 2.2 m within the step, min det ΔF ≥ 0.9; then within ~400 iterations the residual jumps to 1e2 with the
  largest increment deep in the block (node at [3.25, 0.75] m, neither aggregated nor a connected corner).
- **Refuted: long extrapolation.** At every load step every aggregated node lies within 1.5 h of its connected
  element's centre (the standard one-element extension), largest weight 4 (Coombs et al.'s corner case).

## Candidates, not checked

- The fictitious mass' geometric estimator: Eq 36's `est = max([1 1 1]ΔF⁻¹)` is taken as 1 (ΔF = I at the step's
  start, `fictitious_mass`); with 2 m increments within a step the stiffness outgrows the estimate, and the aggregated
  system (weights up to 4) may lose the margin the unaggregated one keeps.
- Coombs et al. aggregate every boundary element (no threshold), so a full boundary element's nodes follow an
  extrapolation; on a thinning toe this constrains the flow (a stiffer, different system), which may drive it into the
  inverted configurations.
- Interaction with `relax!`'s damping cap (α at its 1.9 cap throughout the blow-up).
