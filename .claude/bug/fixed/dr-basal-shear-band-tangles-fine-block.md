# Dynamic relaxation fails on the §4.3 block at h = 0.25 m once a basal shear band localizes (aggregation first)

**Status: fixed, by an option** (branch `feat-dr-aggregation`, 2026-12-16): viscoplastic regularization,
`stab.eta_vp` (default 0, so the default still fails as below). Cause: Not an aggregation defect: the plastic
collapse localizes into shear bands reaching the smooth base at x ≈ 4–7 m; once their mean plastic strain there passes
~1.5, the points in the band (GIMP domains flattened to ℓ_z ≈ 0.01 m) tangle within a load step and the solve fails,
with `sfrac` as with aggregation. Aggregation gets there at a lower load (G = 9.5 instead of 10.5) because it does not
hold the free surface back. See "Third investigation" below; figure `dump/aggregation/cause.png`.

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

## Second investigation (2026-12-16)

Scratch scripts in the session scratchpad (`agg_step9c.jl`, `agg_sub.jl`, `agg_ls.jl`, `outlier.jl`); figure
`dump/aggregation/divergence.png`; states `dump/aggregation/after_step8.jld2`, `after_G975.jld2`.

- **The blow-up is a damping-free drift, not a mass-estimate violation at aggregated nodes.** Logged every 10
  iterations of step 9: α stays at 0.000–0.002 (the Rayleigh quotient sees no stiffness) for hundreds of iterations
  while the residual creeps up; at iteration ~5,390 it jumps ×10 per 10 iterations at node [4.75, 0.25] (standard). By
  then particles have deformed absurdly within the one step: at the left wall's top ΔF = [3.3 0; 0.4 0.3], at the base
  [4.5 0; 0.1 0.2]; the required P-wave mass with Eq 36's estimator is 13× the assembled one (at [0, 6]).
- **Smaller steps pass step 9 but the flaw builds anyway.** From `after_step8`, G 8 → 9 in four substeps converges
  (~11,700 iterations each, max |ΔF − I| ≤ 0.21), and on to G = 10 in eight; but the last substep (9.75 → 10) converges
  to a state with run-out jumping 5.72 → 6.79 m and max |ΔF − I| = 2.5. With `lstps=20` from the start, max |ΔF − I| per
  converged step is 0.13, 0.67, 1.5, 6.1 over steps 16–19 (G = 8 … 9.5), then a point is below the base; `sfrac` with
  the same 20 steps stays ≤ 0.57 and finishes (run-out 5.85 m), its worst points at the toe or the wall's top.
- **Where: a basal layer at x ≈ 4–6 m, at standard nodes.** In the G 9.75 → 10 substep, 213 of 4,096 points have
  |ΔF − I| > 0.4, all with z < 0.5 m, x ≈ 4–6 m, every node of their stencils standard (none aggregated); their ΔF are
  near-90° rotations with 2–3.5× stretch (e.g. [3.5 −0.5; 1.1 0.13]), which Hencky stress does not see, and their GIMP
  domains are flattened (ℓ_z ≈ 0.03 m, ℓ₀ = 0.0625 m). The point columns there kink at the base (figure).
- **The state carries it, not the aggregated iteration.** The same substep from the same aggregated state with `sfrac`
  instead converges (14,893 iterations) to the same distortion (177 points, the same ΔF to ±10%). So aggregation's
  trajectory has built the basal flaw by G ≈ 8.5, where the two runs' max |ΔF − I| part (0.67 vs 0.27).

## Third investigation: per-step comparison (2026-12-16)

Both 20-step runs saved from step 12 on (`dump/aggregation/ls20_{agg,sfrac}_NN.jld2`); figures
`dump/aggregation/steps_epII.png` (plastic strain, steps 12–19, both runs) and `cause.png`.

- **Both runs form the same mechanism:** a band from the left wall's top down to the base at x ≈ 4–5 m, and a wedge
  at x ≈ 7–8 m; the plastic strain concentrates at the base between them (mean ϵpII over x 3–7 m, z < 0.6 m, against
  0.4–0.6 over all points).
- **Aggregation runs ahead.** Equal up to G = 8 (mean basal ϵpII 0.583 vs 0.567, run-out 3.58 vs 3.49 m), then
  0.79 / 1.01 / 1.52 against `sfrac`'s 0.70 / 0.86 / 1.00 at G = 8.5 / 9 / 9.5 (run-outs 4.33 / 5.07 / 6.16 m against
  4.14 / 4.81 / 5.32 m): aggregation at G is about `sfrac` at G + 0.5.
- **`sfrac` fails the same way, later.** Continued from its converged G = 10 (basal ϵpII 1.15, run-out 5.85 m),
  G = 10.5 does not converge in 200,000 iterations, with max |ΔF − I| = 7.0 at the base (x = 4.67 m, z = 0.19 m), basal
  ϵpII 1.7, and the next `ignite` finds a point below the base (element −43), as aggregation after G = 9.5 (element
  −41). The basal layers of the two failed states look alike (tangled point columns, `cause.png`).
- So the failure is the localization itself: perfect von Mises plasticity, no regularization in dynamic relaxation
  (`nonloc` is not applied there), a band one element thick, so at h = 0.25 m the slip of one load step is a ΔF four
  times that at h = 1 m; the band's GIMP domains flatten (stretch update) until the points cross within a step. The
  Hencky stress does not see the rotations, so damping finds no stiffness (α ≈ 0) and the iteration drifts.
- The paper's figure (run-out 5.6–5.8 m at G = 10) is on h = 1 m, where neither treatment fails.

## Fix: viscoplastic regularization (2026-12-16)

Asked for by the user ("try viscoplastic regularization"), after Popov et al. (2025, *GMD* 18:7035, Eqs 11-12: Perzyna,
λ̇ = ⟨F⟩/η_vp, backward Euler) and the sibling codes (MechanicsSBP's `hencky_dp`, consistent viscoplasticity,
`Δλ = f/(G + η_vp/Δt)`). `stab.eta_vp` adds the overstress `Hv·Δλ`, `Hv = η_vp/Δt`, to both return maps (`J2.jl`,
`DP.jl`; Δt one load step in DR). The band now has a stiffness (`≈ Hv`), so the damping finds one and the drift stops.
Default (0) bit-identical to before (explicit DP and VM slumps, DR VM block, `-t 1`).

Aggregation, 20 load steps, G = 10 (`dump/aggregation/viscoplastic.png`):

| h | rate-independent | `Hv = 5 kPa` |
|---|---|---|
| 1 m | 5.802 m, 31,175 it | 5.572 m, 28,303 it |
| 0.5 m | 5.879 m, 65,830 it | 5.697 m, 58,480 it |
| 0.25 m | fails after G = 9.5 | 5.728 m, 118,674 it, max \|ΔF − I\| ≤ 0.16 per step |

`Hv = 20 kPa` at h = 0.25 m: 5.150 m, ~8k iterations per late step. Regularized, the run-out converges with h (5.57,
5.70, 5.73 m); the overstress lowers it (0.23 m at h = 1 m), as Popov et al. note for the trade-off.

## Remedies considered before

- Regularize the band in dynamic relaxation (the explicit path's nonlocal ϵpII, `nonloc`), which bounds its width
  independently of h.
- Load-step cutback when a converged step's max |ΔF − I| exceeds a bound: smaller steps delay the tangling (four
  substeps passed G 8 → 9 with max |ΔF − I| ≤ 0.21) but do not remove the band.

## Earlier candidates (superseded by the above)

- (First investigation) The fictitious mass' geometric estimator: Eq 36's `est = max([1 1 1]ΔF⁻¹)` is taken as 1 (ΔF = I at the step's
  start, `fictitious_mass`); with 2 m increments within a step the stiffness outgrows the estimate, and the aggregated
  system (weights up to 4) may lose the margin the unaggregated one keeps.
- Coombs et al. aggregate every boundary element (no threshold), so a full boundary element's nodes follow an
  extrapolation; on a thinning toe this constrains the flow (a stiffer, different system), which may drive it into the
  inverted configurations.
- Interaction with `relax!`'s damping cap (α at its 1.9 cap throughout the blow-up).
