# Marine fine fraction that follows the carried sediment (design, December 2026)

Status: phase 1 implemented (2026-12-10) as the opt-in `strata: fine_fraction:
carried` with `depth_bias` per fine lithology (maintainer's choice: a switch, the
default `depth` keeps dual runs bitwise identical). Branch `feat/gravity-carbonates-karst`.
Fixes the known limitation "platform carbonate mud placed in distant deep
sinks" (root `AGENTS.md`, `docs/tech_guide/carb.rst`).

## 1. The problem

Under dual lithology the marine deposit of a step is split into fine and
coarse volumes by `SEAMesh._marineFineFraction`:

- the domain fine fraction `ff_mar = sum(fine input) / sum(input)` is fixed by
  what reached the sea;
- each cell's fine fraction is `clip(s * depth / depth_bar, 0, 1)`, with `s`
  chosen by bisection so the fine volume is exact
  (`_conservingFineFraction`).

The rule only looks at the water depth. It does not look at what fine
sediment the cell receives. With several lithologies, `_marineLitShare` then
splits each cell's fine volume among the fine lithologies (river mud,
`carb_mud`, ...) starting from the carried columns (since 2026-12-10 they
follow the deposit, `hillSLP._carryColumns`) and balances them so each
lithology's total is its share of the input.

Shallow carbonate platforms receive most of the `carb_mud` but get little
fine room from the depth rule. The balancing has to put that mud where there
is fine room, which is mostly in deep basins fed by rivers. Measured on one
step of the 10 km Earth mesh (6.1 M nodes, `carbwave3` input):

| site | deposit | carried `carb_mud` / fine group | labelled `carb_mud` |
|---|---|---|---|
| Middle America trench | 101 m | 5 % | 34 % |
| Hokitika | 58 m | 0.7 % | 7 % |
| Sepik | 22 m | 2 % | 18 % |

Each fine lithology deposits the right volume overall; about 90 % of the
`carb_mud` is placed away from where it was carried (the balancing factor of
`carb_mud` against river mud is about 7 to 9).

## 2. What was tried

Spreading what a cell carries beyond its fine room over the surrounding sea
before the balancing (`strata: winnow_length`, screened Poisson with a no-flux
coast). One round of 50 km: 34 -> 33 %, 7 -> 6.5 %, 18 -> 17 %, 14 s a step on
4 ranks. Rounds of 50, 100, 200 and 400 km, each filling the room of the
cells it reaches: 28 %, 5 %, 14 %, 79 s a step (a third of the step).
Rejected (patch kept in the calibration repository,
`docs/notes/winnow_rounds_2026-12-10.patch`): there is little fine room near
platforms, because the depth rule put it elsewhere.

## 3. Proposed rule

Give each fine-like lithology `l` its own fine room, set by where it is
carried and biased by depth with its own strength:

    room_{l,i} = s_l * C_{l,i} * (depth_i / depth_bar)^beta_l

- `C_{l,i}` is the carried volume of lithology `l` at cell `i` (the columns
  of `_carryColumns`, after the gravity split);
- `beta_l` is the depth bias of the lithology (new lithology key
  `depth_bias`): river mud keeps a bias towards deep water (`beta = 1`, as
  now), lime mud made on platforms settles in their lagoons and around them
  (small `beta`, e.g. 0.2);
- `s_l` is set per lithology by the same bisection as now so the lithology's
  deposited volume is exactly its input share (`_conservingFineFraction`
  applied per lithology, one bisection each);
- the cell's fine volume is `min(sum_l room_{l,i}, deposit_i)` and its fine
  mix is `room_{l,i} / sum_l room_{l,i}`. Where the rooms exceed the deposit
  (a thin deposit receiving a lot of mud), the surplus goes to the next
  bisection pass, as the clipped part does now.

The balancing of `_marineLitShare` then has almost nothing to move: its
factors should stay close to 1, which is the check of the design.

The coarse group keeps the present rule (its volume is the deposit minus the
fine volume); its lithologies are split by their carried columns as now.

## 4. Compatibility

- **Dual lithology without extra lithologies** (every existing dual run): the
  rule changes the fine fraction from `depth` alone to `carried fine * depth`.
  Results change. To keep them, the new rule could be used only when
  `litNb > 1`, with `strata: fine_fraction: depth | carried` (default `depth`
  for dual-only runs, `carried` with several lithologies). Decision for the
  maintainer: one rule for all (simpler, changes all dual results) or the
  switch (keeps dual runs bitwise identical).
- Pits and lakes (`sedplex._pitFineFraction`) have the same depth rule and the
  same issue for lacustrine carbonates; out of scope here, same approach
  later.
- Gravity currents (`_gravFineFraction`) blend their own fine deposit with the
  cascade fraction; unchanged, the cascade part uses the new rule.

## 5. Tests and measurements

- Guard: a platform cluster carrying only `carb_mud` next to a deep basin
  carrying only river mud; with the new rule the cluster keeps its mud (or its
  neighbours do, with `beta > 0`) and the basin gets none; with the old rule
  the basin gets most of it. Must fail without the change.
- Conservation: each fine lithology's deposited volume equals its input
  share (to 1e-9), dual and several lithologies.
- Partition: `test_carbonate_partition_invariant` (np=1 vs np=3) and a new
  np=3 case of the guard.
- Dual runs: if the switch is chosen, bitwise identity of a dual-only run with
  `fine_fraction: depth`.
- Globe: the lithology probe (`gospl-global-calibration/scripts/probes/lith_probe`)
  at the four sites above; the balancing factors (target: within 1.5 of 1);
  cost (target: below 5 s a step on 4 ranks; it is one bisection per fine
  lithology, a few reductions each, no solve).
- Docs: `tech_guide/carb.rst` and `strat.rst` (the fine fraction), user guide
  (`depth_bias`, `fine_fraction`), `reference/inputs.json`, FIXED_BUGS,
  changelog; rerun the carbonate examples of goSPL-examples.

## 6. Phases

1. Per-lithology rooms and bisection behind `strata: fine_fraction: carried`
   (off by default), guard and conservation tests.
2. Globe probe and cost; choose `depth_bias` defaults (`fine` 1, `carb_mud`
   from the probe against mapped periplatform and lagoon muds).
3. Decide the default (switch or one rule) with the maintainer; docs, examples.

## 7. Phase 1 results (2026-12-10)

One step of the 10 km Earth mesh (`carbwave3` input, 4 ranks, lithology
probe of the calibration repository), `depth_bias: {carb_mud: 0.2}`, river
mud 1. `carb_mud` share of the fine group:

| site | carried | depth rule | carried rule |
|---|---|---|---|
| Middle America trench | 5 % | 34 % | 1.7 % |
| Hokitika | 0.7 % | 7 % | 0.6 % |
| Sepik | 2 % | 18 % | 1.4 % |

Elevations are the same (the rule moves only the composition). The fine
fraction costs 3.9 s instead of 0.4 s (slowest rank), within the target of
5 s, for a step of about 240 s. Phase 2 (default `depth_bias` of `carb_mud`
against mapped periplatform and lagoon muds) and phase 3 (default rule) are
open.

