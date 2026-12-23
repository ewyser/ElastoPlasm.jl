# The one-element-wide column with B-splines and the explicit solver goes NaN within 8 steps

**Status: open, not investigated** (may be inherent rather than a bug).

`column_problem([1, 20], 0.0, 1.0e4, 80.0, 50.0)` with the default solver options (`bsmpm`,
`locking = true`, `musl = true`, damping 0.1, DP, Hencky) run by `elastoplasm!(j;
workflows=[elastodynamic!])` throws `InexactError: trunc(Int64, NaN)` in `element_to_nodes_topology`
(`p2e2n`, `ignite`) at about the 8th step: a particle position became NaN. Found while making the 3D
column smoke test of `refactor-init-problem-spec`; not checked against an older commit.

The supported configuration is the one `test_column.jl` uses (GIMP, no locking/MUSL/damping,
`elastoquasistatic!`), which passes 4/4 and gives the same stress profile in 2D and 3D (error 4.58e-3
at `nel = [1, 20]` and `[1, 1, 20]`, `dump/column3d/column_2d_3d.png` at the time). A column one
element wide gives a cubic B-spline basis almost no support across the width, so the failure may be
the basis's limit rather than a defect; deciding needs a run with GIMP + explicit and with B-splines on
a wider column.

Rechecked on `feat-qml-window` after the `get_dt` fix (`.claude/bug/fixed/get-dt-maximum-over-axes.md`),
in the current API: `execute!(Simulation(Problem(column([1, 20], 0.0, 1.0e4, 80.0, 50.0));
workflow="elastodynamic!"))` still throws `InexactError: trunc(Int64, NaN)`. Its cells are square
(3.125 × 3.125 m), so the time-step fix could not have changed it: not a CFL issue of that kind.

**Narrowed on 2026-11-08** (PFEMlasm's implicit-dynamics comparison, `PFEMlasm.jl/dump/dynamics/ep_column.jl`, column
`[1, 16]`, H = 8 m, E = 100 MPa, ν = 0.3, ρ₀ = 1000, damping 0, `elastodynamic!`, `dev` at `f877c7bd`): **F-bar is
the trigger.** `bsmpm` with `stab.locking = true` (the default) blows up (particles pushed to the domain's top, then
NaN) for every gravity ramp tried (`tg` → 0, T₁, 4T₁, and `column`'s own 1 s); `bsmpm` without F-bar, and `gimpm` with
or without it, stay stable. Without F-bar, `bsmpm` is still wrong on this column: released under gravity, its top
oscillates with an amplitude of 3 mm instead of 4.7 mm and a period ~13% short (L2 error 0.70 against the exact
solution), while `gimpm` (std or APIC) matches it to 3.2% at nz = 16 and 1.1% at nz = 32 (each against the exact
solution for the MPM material's own height, 8.125 / 7.969 m). Figure: `PFEMlasm.jl/dump/dynamics/compare_column.png`.
So the open question left is whether B-splines fail on any domain one element wide (the basis's limit) or F-bar with
B-splines has a defect of its own; a B-spline column several elements wide would decide it.
