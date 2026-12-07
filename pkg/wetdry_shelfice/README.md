# pkg/wetdry_shelfice — wetting and drying under ice shelves (test version)

This folder holds a **test version** of `pkg/wetdry` that wets and dries
water columns under `pkg/shelfice`. A grounded ice sheet sits on the
pkg/wetdry film (`wdMinDepth`). When the ice thins below flotation, the
ocean floods the cavity under it. When the ice thickens, the column drains
back to the film. The grounding line then moves with the ice, in r\*
(z\*), with no shelfice remeshing, and volume and tracers are conserved to
round-off.

Author: Dustin Carroll (SJSU / JPL), 2026.

**Status: test version.** Use it for tests, not for production runs. It
is a separate copy of the package, not an update of `pkg/wetdry`:

- It starts from the upstream pkg/wetdry PR
  ([MITgcm/MITgcm#1048](https://github.com/MITgcm/MITgcm/pull/1048)), which
  has **no sea-ice code**. `pkg/wetdry` in this repository is the
  development version **with** sea ice (landfast and grounded sea ice).
  Do not copy both folders into one MITgcm tree: both are `pkg/wetdry`.
- The hooks were made against MITgcm `master` at commit `d8d9ba887`
  ("More flexible read mflds", #1034) and work with checkpoint69t
  (see "MITgcm version").
- Source: local branch `wetdry-shelfice` at `0596fbbd4` (fix 2,
  `wdFillFrac` and fix 3 included).

## MITgcm version

This package works with MITgcm **checkpoint69t** (tag of 2026-11-30): the
hooks in `mitgcm_changes/` are complete files at checkpoint69t, and
`wetdry_shelfice_hooks.patch` applies to it. MITgcm changes with time, so the hooks will need
updates for later checkpoints. If the patch does not apply to your MITgcm,
merge the files in `mitgcm_changes/` by hand (see "Install").

Port from `d8d9ba887` to checkpoint69t (2026-12-06): the hook files and
the patch did not change. `wetdry_shelfice` (3 runs) gives the same
monitor output on both. `wetdry_streamice` changes, because MITgcm #1009
(STREAMICE strain rates, 2026-11-13) changes the ice flow: with #1009
removed, checkpoint69t gives the same output as `d8d9ba887`. The `gl` run
now has 0 face flips instead of 3.

## Upwind vertical shear in thin water only (2026-12-07)

The same option as in `pkg/wetdry` (ecco_darwin `f0293a0`): `wdShearDepth` (m, default 0 =
off). With `upwindShear=.FALSE.` and `wdShearDepth > 0`, the vertical shear is upwind where
the face flow depth (the `wdAdvDepth` ramp depth, under ice included) is below
`wdShearDepth`, centred above 2×`wdShearDepth`, linear in between. 4 new hooks:
`pkg/mom_vecinv/mom_vi_[uv]_vertshear.F` and `pkg/mom_common/mom_[uv]_implicit_r.F` (the same
files at `d8d9ba887` and checkpoint69t; the patch applies to both). Off, all 7
`wetdry_shelfice`/`wetdry_streamice` runs are bit-identical (arm64, checkpoint69t).
`wetdry_shelfice.strat` with `wdShearDepth=2` runs to the end (static case, smoke test only).
Not yet tested in MISOMIP.

## What is in this folder

| Path | Content |
|---|---|
| `src/` | the package: copy it to `pkg/wetdry` in your MITgcm tree |
| `mitgcm_changes/` | 21 changed MITgcm files (complete files at checkpoint69t) and `wetdry_shelfice_hooks.patch` |
| `verification/wetdry_shelfice` | 2-D grounding line that retreats as the ice thins (plus a 3-D set-up) |
| `verification/wetdry_streamice` | pkg/streamice + pkg/shelfice + pkg/wetdry channel in r\* (`input`: floating ice; `input.gl`: grounding line) |

16 of the 21 hook files are the same as in PR #1048. 4 are the
`wdShearDepth` hooks (see below), the same as in `pkg/wetdry`. The 21st is
`pkg/shelfice/shelfice_thermodynamics.F`: it calls `WETDRY_SHELFICE_DRY`
(no ice-ocean fluxes on dry columns) and guards the u\* top-layer average
against a zero thickness (a 0/0 at faces that wetdry closes; gfortran hid
the NaN, ifort stopped at step 1).

## Install

From the top of an MITgcm tree at checkpoint69t:

```sh
git apply <path>/wetdry_shelfice/mitgcm_changes/wetdry_shelfice_hooks.patch
mkdir pkg/wetdry && cp <path>/wetdry_shelfice/src/* pkg/wetdry/
cp -r <path>/wetdry_shelfice/verification/wetdry_* verification/
```

If the patch does not apply to your MITgcm, copy the files from
`mitgcm_changes/model` and `mitgcm_changes/pkg` and merge them by hand.
Then add `wetdry` to `code/packages.conf`, `useWETDRY=.TRUE.` to
`data.pkg`, and a `data.wetdry` (namelist `WETDRY_PARM01`).

Checked on 2026-12-06: the patch applies to a clean checkpoint69t tree, and
both tests build and run with gfortran on arm64 (see "Tests").

## What changes under ice

All of this is active only with `useShelfIce`. Without ice the face rule
is the same as in PR #1048.

- **Face rule on the pressure head.** A face between two columns opens on
  the head `Ro_surf + eta + shelficeMass/rhoConst`, not on the surface
  height: under ice, water moves along the pressure.
- **Hysteresis (`wdHeadOpen`, default `wdCritDepth`).** A closed face into
  a film column opens only when the other head is higher by more than
  `wdHeadOpen`. An open face stays open while either column is wet, and
  shuts when the film column's head is higher by more than `wdHeadOpen`.
  Without this, faces at a grounding line flip open and shut every step
  when the heads differ by centimeters.
- **Ice lift at the grounding line (`wdIceLift`, default on; `wdLiftFac`,
  default 1).** An opening face gets the water depth of the higher-head
  column, at most the depth of the other column plus `wdLiftFac` times the
  head difference: the water lifts the ice only as far as the pressure
  pushes it.
- **No ice-ocean fluxes on dry columns** (`WETDRY_SHELFICE_DRY`, called
  from `SHELFICE_THERMODYNAMICS`): grounded ice does not melt.
- **Face masks in the pickup** (`pickup_wetdrymask`, only with shelfice):
  a restart inside the hysteresis band then gives the same result. The
  volume budget pickup (`pickup_wetdry`) is always 64 bit.
- **Thin-water damping in the 2-D solve (`wdRelaxSolve`, default off).**
  The long runs below use it with `wdDragDepth=2.`.

### Fix 2 (in `src/wetdry_update_masks.F`)

In a 40-yr run, film columns under grounded ice stayed shut after the ice
thinned past flotation (up to 3.7 m of head), then opened all at once,
and the run failed at year 13.8 (34.7 m/s). Fix 2 changes the thin-water
relaxation of a face that fills a film column under ice:

- the relaxation depth counts the depth that the head difference can lift
  the lower column to (else the factor is 0 and the column never fills);
- a fill-rate cap keeps the depth gain per step below `wdFillFrac`
  (`data.wetdry`, default 0.2 since fix 3; the 40-yr runs used 0.05) of
  the column depth. **The cap is active only with `wdRelaxSolve=.TRUE.`**

The first part is active only with `wdDragDepth > wdMinDepth` (the
thin-water ramp).

Why the cap needs `wdRelaxSolve`: the cap scales u\* (`gU`, `gV`), which
holds the ice-load pressure force. Without `wdRelaxSolve` the 2-D
surface-pressure solve is not scaled, so the cap weakens only the force
that keeps water out of grounded columns. In `wetdry_shelfice` the first
version of fix 2 (cap always on) flooded 27 columns in 9 h, far ahead of
the flotation line (dry columns 49 → 22, peak speed 1.48 m/s). With
`wdRelaxSolve=.TRUE.` the same code gives 49 → 35 dry columns and
0.51 m/s, as without fix 2 (49 → 35, 0.45 m/s).

The 40-yr MISOMIP runs used `wdDragDepth=2.` and `wdRelaxSolve=.TRUE.`,
so they ran the same code path as this folder. With the defaults
(`wdDragDepth=0`, `wdRelaxSolve=.FALSE.`), fix 2 does nothing:
`wetdry_shelfice` gives the same monitor output as without fix 2.

### Fix 3 (2026-12-06, in `src/wetdry_update_masks.F` and `wdFillFrac`)

With the thin-water ramp on (`wdDragDepth=2.`, `wdRelaxSolve=.TRUE.`), the
grounding line lagged the flotation line: in the 3-D set-up, 291 columns
were afloat but still dry at 23 h, vs. 25 without the ramp. The relax
depth of a grounding-line face took the ice base of the higher-head
column above the crest as a limit. Where that ice base is below the next
bed, the depth was negative, the relax factor 0, and the face carried no
flow (all 38 lagging faces, head difference about 4.8 m). Fix 3:

- leaves that limit out, as the `wdIceLift` face depth already does (the
  water lifts the ice);
- sets the `wdFillFrac` default to 0.2: at 0.05 the fill cap then held
  the grounding line back (344 columns).

| Ramp on, at 23 h | Afloat but dry, 3-D | Afloat but dry, 2-D | Peak speed, 3-D |
|---|---|---|---|
| no ramp (defaults) | 25 | 1 | 0.49 m/s |
| fix 2 | 291 | 10 | 0.61 m/s |
| fix 3 | 52 | 1 | 0.49 m/s |

No run wets grounded ice. With the defaults the output does not change
(all 5 reference outputs and the 3-D set-up: identical monitor output).

## Long-run test: MISOMIP with STREAMICE (not in this folder)

Set-up from Dan Goldberg (Edinburgh): coupled STREAMICE + shelfice,
408 x 42 at 2 km, `deltaT` = 200 s, run in z\* with pkg/wetdry instead of
z levels + shelfice remeshing. Results, 40 yrs, 2 nodes on Pleiades:

- With 36 x 20 m levels and 72 x 10 m levels, both runs finish 40 yrs.
  The 36-level run needed no face flip and no outflow limiter. The
  72-level run needed the outflow limiter on 1 column for about 3 weeks
  (yr 16.8) and 1 face flip (yr 30.4).
- 72 x 10 m z\* melt is close to the z-level runs: 40.1 Gt/yr at yr 40,
  vs. 38.6 (z, no remeshing) and 32.7 (z + remeshing). With 36 x 20 m,
  z\* melt rises to 52.0 Gt/yr by yr 40: a coarse-level effect at the
  grounding line.
- Film columns still held up to 1.7 m of head for a few years
  (yr 3–10) before they opened.

These 40-yr runs used fix 2 (`wdFillFrac=0.05`). **Fix 3 check**
(36 x 20 m, t = 0 to yr 15, 2026-12-06): the run passes yr 13.8, with
1 face flip, no outflow limiter, peak daily u 0.25 m/s (fix 2: 0.24) and
a budget error of 2.9e-13 of the volume. Melt stays within 7% of fix 2
in every year (yr 10: 18.9 vs. 20.3 Gt/yr; yr 15: 46.8 vs. 45.6). The
largest head stored under film falls from 1.66 m to 0.22 m (yr 10).

**z\* with OBCS needs a sea-level restore.** Without it, open-ocean sea
level drifted by 8.3 m in 40 yrs. The MISOMIP runs used the KS16 restore
(`shelfice_conserve_ssh`, `obcs_balance_flow.F` +
`shelfice_sea_level_avg.F`) from Dan Goldberg's MITgcm branch. That code is
his and is **not** in this folder.

## Tests

From MITgcm's `verification/` directory, after the install above:

```sh
./testreport -t "wetdry_shelfice wetdry_streamice"   # add -of <optfile> as usual
```

| Experiment | Runs | What it shows (end of run) |
|---|---|---|
| `wetdry_shelfice` | main, `melt`, `strat` (288 steps, 24 h) | grounded ice thins: dry columns 49 → 35, peak speed 0.45 m/s, volume budget error ≤ 2e-16 of the volume |
| `wetdry_streamice` | main (floating ice only), `gl` (grounding line), 2880 steps each | `gl`: dry columns 87 → 0 as the ice goes afloat, 0 face flips (3 before MITgcm #1009); budget error ≤ 2.1e-15 of the volume |

`wetdry_shelfice/input.pool` and `code_3d` + `input_3d` are not testreport
runs: see that experiment's README to make and run them.

Reference outputs (`results/`): `wetdry_streamice` made on 2026-12-06 from
checkpoint69t, `wetdry_shelfice` on 2026-12-05 from `d8d9ba887` (same
output on checkpoint69t); all on arm64 (Apple
silicon) with conda-forge gfortran and the optfile
`darwin_arm64_gfortran_conda`, from a clean MITgcm tree plus this
folder. Other compilers and machines will not match to all digits.

The tables in `verification/wetdry_shelfice/README.md` come from the
branch code before fix 2. For the 2-D runs that README lists, the code
here gives the same results (fix 2 and fix 3 are off with the default
parameters). Its "lag behind flotation" assumes a sea level of 0: the
closed domain loses up to 1.2 m of sea level as the cavity fills, and
against the model's own sea level the 2-D lag is 0–1 rows.

## Known problems and open items

The 3-D set-up with the grounding line at an angle to the grid
(`code_3d` + `input_3d`, `TILT=1`, stair-step grounding line) failed in
October 2026 after 22–54 steps. With this code it runs all 288 steps
(checked 2026-12-05 and, with fix 3, 2026-12-06): with the defaults
and with `wdDragDepth=2.`, `wdRelaxSolve=.TRUE.`, peak speed 0.49 m/s,
budget error at most 1.2e-15 of the volume.

The grounding-line lag is fixed (fix 3, above).

The fill cap acts on every face under ice where the heads differ, not
only on faces that fill a film column. At `wdFillFrac=0.05` this slowed
the flow under the floating shelf in `wetdry_streamice` (peak 0.098 vs.
0.172 m/s without the cap, with `wdRelaxSolve=.TRUE.`). At the default
0.2 the cap has no effect there (checked 2026-12-06: the floating-only
run gives the same monitor output as without the cap; the `gl` run has
the same dry columns and peak speed).

- Fix 2 ran 40 yrs from t = 0, but a restart from the pre-fix year-13
  state failed at step 48.
