# pkg/bbl: an embedded bottom boundary layer for MITgcm and ECCO-Darwin

A thin sub-layer of the bottom grid cell lets dense shelf water flow downslope while
keeping its properties, so it can become Antarctic Bottom Water. The bottom boundary
layer (BBL) carries T, S and every passive tracer (Darwin fields included), conserves
all of them to round-off, gives bit-identical results on any tiling, MPI/OpenMP
decomposition and restart, and has a verified TAF adjoint. Optional plume physics:
Nof (1983) speed, Turner (1986) entrainment, a fade-out near neutral density, and
plume-like detrainment.

This package replaces the earlier, undocumented MITgcm pkg/bbl of the same name; copy
`src/` over `pkg/bbl` in your MITgcm or darwin3 tree.

Author: Dustin Carroll (SJSU / JPL), 2026. Method, parameters, diagnostics and the
full list of tests: `src/README_pkg_bbl.md`. `src/` is MITgcm branch `bbl-c68g`, commit
`d6c17fd35` (2026-12-03).

## New in this version (2026-12-03)

- Drag-based downslope speed (`bbl_nofDragCd`, default 0 = off; needs `bbl_useNofSpeed`): the
  downslope part of the Nof speed comes from the steady streamtube balance with quadratic bottom
  drag (Smith 1975, Killworth 1977), using the BBL thickness, instead of the constant
  `bbl_nofCoeff`. Off is bit-identical; on, it conserves heat, salt and all 36 Darwin tracers to
  round-off (ECCO-Darwin v06 3°) and the TAF adjoint matches finite differences to ≤ 1.1e-5.
  It is meant for steep or well-resolved slopes: at 1° (ECCO LLC90) the Nof speed is small, so the
  drag keeps little of it and the Southern Ocean BBL exchange drops from 5.5 to 0.9 Sv.
- Entrainment relative to the resolved flow (`bbl_entRelVel = .TRUE.`; default `.FALSE.`): the speed
  in the Turner entrainment is the BBL velocity relative to the model's own bottom velocity across each
  face, instead of relative to water at rest. Off is bit-identical to the previous version; on, it
  conserves heat, salt and all 36 Darwin tracers to round-off (ECCO-Darwin v06 3°) and the TAF
  adjoint matches finite differences to ≤ 1.9e-4.
- Resolution taper (`bbl_resolvedThk`, `bbl_unresolvedThk`, m; default 0 = off): where the model
  levels are thin enough to resolve a dense plume, the BBL fades out. Each column gets a fixed factor
  from its bottom-level thickness: 0 where it is at most `bbl_resolvedThk`, 1 where it is at least
  `bbl_unresolvedThk`, linear in between. The factor scales the BBL face transport and the speeds used
  for entrainment and plume-like detrainment.
- Tests: off is bit-identical to the previous version (idealized slope and ECCO-Darwin v06 3°); on,
  heat, salt and all 36 Darwin tracers are conserved to ≤ 2.1e-16 per step; TAF adjoint vs finite
  differences ≤ 1.1e-4 (≤ 1.3e-5 with the two-cell host). On a stretched-grid slope test, factor 0
  stops all BBL export from the thin levels and the early export rate scales with the factor.
  Not yet tested with dynamics at two vertical resolutions.

## Two-cell host (2026-12-02)

- Two-cell BBL host (`bbl_hostMinThk`, m; default 0 = off): where the bottom cell is
  thinner than this (shaved partial cells on slopes), the BBL may also fill the cell
  above. The BBL fills the bottom cell first and each cell keeps its own residual water.
  Needs `forcing_In_AB = .FALSE.` and the same tracer time step at all levels (checked
  at start-up). Works with passive tracers and with r* (z*).
- New 3-D diagnostics: `BBLh3D` (BBL thickness in each level), `BBLhT3D`/`BBLhS3D`
  (thickness x BBL T/S), `BBLtT3D`/`BBLtS3D` (BBL tendency at all host levels).
- Face sums are now mirror-exact ((west + east) + (south + north)); results differ from
  the previous version at round-off level (more after long runs with sea ice).
- The hooks in `darwin3_changes/` and `mitgcm_changes/` are unchanged.

## Contents

```
bbl/
  README.md                this file
  src/                     the package: 11 .F files, BBL.h, BBL_PTR.h, BBL_OPTIONS.h,
                           adjoint files (bbl_ad_*), README_pkg_bbl.md
  darwin3_changes/         the 2 darwin3 routines that call the package (forward runs)
    bbl_darwin3_hooks.patch    both changes as one patch
    model/src/packages_init_variables.F   complete, at darwin3 0078141 (2025-03-06)
    pkg/ptracers/ptracers_apply_forcing.F complete, at darwin3 0078141
    older_darwin3/         the same two routines for the older darwin3 of the
                           ECCO v4r5 LLC90 (v05) set-up
  mitgcm_changes/          the same hooks plus the TAF adjoint hooks for MITgcm
    bbl_hooks.patch        against MITgcm master 38a538975 (2026-10-13)
    model/ pkg/            the 8 changed files, complete, at that commit
    checkpoint68g/bbl_hooks_c68g.patch   the same against checkpoint68g
                           (ECCO v4r5–r7 physics)
  verification/global_oce_latlon/        test input.bblphys (Nof speed + entrainment)
                           and its reference output, for MITgcm testreport
```

## What the hooks do

1. `pkg/ptracers/ptracers_apply_forcing.F`: call `BBL_TENDENCY_APPLY_PTR`, so the BBL
   moves passive tracers (otherwise dense water moved by the BBL would leave its DIC,
   O2, nutrients and plankton behind).
2. `model/src/packages_init_variables.F`: call `BBL_INIT_VARIA` after
   `PTRACERS_INIT_VARIA` and `CTRL_INIT_VARIABLES`, so the BBL starts from the
   bottom-cell tracers, including initial-condition controls in an optimization.
3. Adjoint only (`mitgcm_changes/`): `BBL.h` and `BBL_PTR.h` in `the_main_loop.F` and
   `forward_step.F`, and the BBL state in the `pkg/autodiff` checkpoint directives.

## Install in darwin3 (ECCO-Darwin)

From the top of a darwin3 checkout:

```sh
rm -r pkg/bbl && cp -r <path>/bbl/src pkg/bbl
git apply <path>/bbl/darwin3_changes/bbl_darwin3_hooks.patch
```

The patch applies to darwin3 `0078141` (2025-03-06) and `28ac947a3` (2024-09-24). For
the older darwin3 of the v05 LLC90 set-up use the files in
`darwin3_changes/older_darwin3/`, or make the two edits by hand (see the patch). You
can also put the package files and the two routines in your experiment's `code/`
directory instead of editing darwin3. Rebuild from scratch (`make CLEAN`) after
changing headers or adding files to `code/`.

## Install in MITgcm

From the top of an MITgcm checkout:

```sh
rm -r pkg/bbl && cp -r <path>/bbl/src pkg/bbl
git apply <path>/bbl/mitgcm_changes/bbl_hooks.patch          # master
# or: git apply <path>/bbl/mitgcm_changes/checkpoint68g/bbl_hooks_c68g.patch
cp -r <path>/bbl/verification/global_oce_latlon/* verification/global_oce_latlon/
cd verification && ./testreport -t global_oce_latlon
```

`global_oce_latlon` compiles pkg/bbl; `input.bblphys` runs it with the Nof speed and
entrainment.

## Using it

Add `bbl` to `code/packages.conf`, `useBBL = .TRUE.` to `data.pkg`, and a `data.bbl`.
Recommended settings (used in the ECCO v4r5 LLC90 + darwin3 runs):

```
 &BBL_PARM01
 bbl_useNofSpeed   = .TRUE.,
 bbl_nofCoeff      = 1.,
 bbl_selectEntrain = 1,
 bbl_hvel          = 1.,
 bbl_wvel          = 1.E-5,
 bbl_initEta       = 20.,
 bbl_coldStart     = .TRUE.,
 &
```

`bbl_coldStart = .TRUE.` is needed when starting from pickups without `pickup_bbl`
(e.g. switching the BBL on in a spun-up ECCO-Darwin run). Passive tracers are carried
by default when `usePTRACERS = .TRUE.` (`bbl_doPtracers`), and their BBL values are
saved in `pickup_bbl`. For adjoint runs also set the fade-out (`bbl_gpTaper = 1.E-5`,
`bbl_tauMix = 86400.`). Diagnostics: `BBLeta`, `BBLtheta`, `BBLsalt`, `BBLuTrp`,
`BBLvTrp`, `BBLwEnt`, ... `#define BBL_CHECK_BUDGET` in `BBL_OPTIONS.h` prints a
conservation check for T, S and every tracer each step (testing only).

For adjoint runs longer than a few days, also `#define BBL_WITH_STABLE_ADJOINT` in
`BBL_OPTIONS.h`. It makes the whole BBL flow passive in the adjoint (speeds, entrainment
speed, face volumes incl. the limiter, fade-out ramp), like `GMREDI_WITH_STABLE_ADJOINT`,
so the adjoint only carries tracers along the BBL flow of the forward run. The forward
run does not change. Without it, the ECCO v4r6 LLC90 adjoint grew to 1e41 in 1 month on
steep slopes (East Greenland shelf). Also set `bbl_skipIceCavity = .TRUE.` in
`data.bbl` for adjoint runs with ice-shelf cavities: it turns the BBL off in cavity
columns, where 2–3 wet cells made the adjoint grow (Getz Ice Shelf). With both, the
1-year LLC90 adjoint stayed at the size of the BBL-off adjoint (adtheta max 4.3e-6 vs
about 4e-6).

## Tests

- MITgcm: bit-identical across tilings (1x1, 3x2, 6x4), MPI, OpenMP and restarts;
  heat, salt and passive tracers conserved to ≤ 2.5e-16 per step with all options on;
  TAF adjoint vs finite differences 1e-9 to 1e-7 (4° `global_oce_latlon`), adjoint =
  tangent linear to 12 digits; ECCO v4r6 LLC90 adjoint within 0.3% with GM/Redi off
  (3–11% with GM/Redi on, from ECCO's stabilized GM/Redi adjoint).
- darwin3: ECCO-Darwin v06 3° (36 tracers), 24 steps, darwin3 `0078141`: BBL budget per
  step T 1.9e-16, S 8.7e-17, all 36 tracers ≤ 2.0e-16; with the fade-out and plume-like
  detrainment also on, T 1.8e-16, S 1.1e-16, tracers ≤ 2.0e-16. Every tracer changes
  with the BBL on; the BBL adds ~3% to the run time.
- ECCO v4r5 LLC90 + darwin3 (`older_darwin3/` files), 1992–2001: budgets ≤ 5e-16 per
  step over 10 years. With denser shelf water (shelf GM/Redi off + salt-plume brine to
  the bottom) the BBL moves 5.0 Sv south of 60°S (1997–2001) and makes the deep
  Southern Ocean (below 2000 m, south of 60°S) denser by 3.3e-4 kg m⁻³ after 10 years,
  with DIC −0.11 and O2 +0.08 mmol m⁻³.

Tests of this version (2026-12-02/03):

- Host off: `global_oce_latlon` testreport passes (all 4 variants; `bblphys` matches the
  reference in `verification/` to 16 digits). On ECCO-Darwin v06 3° (24 steps), T, S and
  all 36 tracers are identical to the previous version (float32 output).
- Host on (`bbl_hostMinThk`): T, S and passive tracers conserved to round-off (budget
  ≤ 2e-12 in an idealized slope test, 3e-12 in cs32x15 with sea ice over 1 year); same
  result on any tiling and after a restart; a dye tracer started as S − 35 stays equal
  to S − 35 to 8e-14. TAF adjoint and tangent linear vs finite differences ≤ 7e-6
  (4° `global_oce_latlon`, adjoint = tangent linear to 12 digits). The stable adjoint
  (`BBL_WITH_STABLE_ADJOINT`) is approximate by design: within 0.06% with the host on,
  up to 14% with it off, same sign as finite differences.
- Host on, ECCO-Darwin v06 3° (36 tracers, 24 steps; `bbl_hostMinThk = 200`, since this
  grid has no bottom cell thinner than 64 m): ends normally, the BBL fills the upper
  cell in 136 of 909 two-cell columns, budget T ≤ 4e-13, S ≤ 6e-11, tracers ≤ 1.4e-10,
  with no growth over the run.
- Host on, ECCO v4r5 LLC90 (`bbl_hostMinThk = 20`, 617 two-cell columns south of
  60°S), 1992–1994: BBL budget ≤ 1e-11; the BBL reaches the upper cell in 6–7% of
  these columns; Southern Ocean BBL exchange changes by −0.2% to +5% and September shelf
  dense water by less than 1% each year; no extra run time.

## Notes

- `mitgcm_changes/bbl_hooks.patch` was regenerated for MITgcm master 38a538975; the
  package was developed and tested on master 63cdc0b96 and on checkpoint68g. pkg/bbl
  itself has no upstream changes in between, but the master build has not been rerun.
- The darwin3 adjoint with the BBL has not been tested.
- Regional set-ups with pkg/obcs: BBL exchange is skipped on faces where `maskInW`/`maskInS`
  is zero (beyond an open boundary), so halo cells past the boundary are never treated as
  neighbors. Found in WestAO (single-facet exch2), where the fix closed `BBL_CHECK_BUDGET` from
  0.4–18% to round-off (≤ 3e-16) over a 30-day run. Global set-ups are unchanged
  (global_oce_latlon testreport identical).
- The shelf changes used in the LLC90 runs (GM/Redi off on the shelf, brine to the
  bottom) are experiments, not part of this package.
