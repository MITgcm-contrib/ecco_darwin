# wetdry_shelfice: a grounding line that retreats as the ice thins

A marine ice sheet sits on a bed that rises inland. An imposed mass loss
thins the grounded ice until it falls below flotation. The ocean must then
flood the cavity under the newly floating ice. The test checks wetting and
drying under pkg/shelfice in r*: the grounding line follows the flotation
line, no column floods while its ice is above flotation, grounded ice does
not melt, and volume is conserved to round-off.

Status: prototype (branch `wetdry-shelfice`). There is no `results/`
reference output yet.

## Set-up (`code`, `input`)

- 2-D (y-z), 1 x 100 x 40, dy = 1 km, dz = 20 m (800 m), r*
  (`select_rStar=2`, `nonlinFreeSurf=4`), no shelfice remeshing.
- Bed from -787 m (south) to -193 m (north), 6 m per km. Open ocean at
  0-10 km, floating ice shelf at 10-50 km, grounded ice at 50-99 km, land
  in the north row. The domain is closed (periodic in y, with the land
  row).
- Grounded ice is above flotation by 0.2 % per km inland of the grounding
  line. It sits on the pkg/wetdry film (`wdMinDepth` = 5 cm), in the same
  way as a dry column on a tidal flat.
- The resting top `Ro_surf` (`R_shelfIce`) is not the ice base: it is at
  least `GAP` = 10 m above the higher of the neighboring beds, and the
  initial eta puts the ice base where it belongs (ice base =
  `Ro_surf + eta`). Without this, a bed step under the ice that is larger
  than the resting column leaves a face with no overlap at rest, and that
  face can never open (`WETDRY_CHECK` warns about such faces).
- `SHELFICEMassDynTendFile` thins the grounded ice at 50-80 km by 15 m per
  day. The flotation line moves from 50 to 66 km in 24 h.
- Uniform water (`tAlpha = sBeta = 0`, `rhoNil = rhoConst = 1030`), no
  melt, no rotation. Salinity is a passive tracer that must stay uniform.
- Time step 300 s; 288 steps (24 h). Implicit bottom drag
  (`selectImplicitDrag=2`, `ALLOW_SOLVE4_PS_AND_DRAG`).
- Implicit vertical advection (`momImplVertAdv`, `saltImplVertAdv`):
  an opening grounding-line face pours water into r* cells that are only a
  film thick, and the vertical CFL there is far above 1. Tracers use the
  first-order upwind scheme in the vertical (`saltVertAdvScheme=1`, and
  `tempVertAdvScheme=1` in the variants): the implicit form of the
  flux-limited DST3 scheme (33) is not monotone in these cells and gave
  temperature overshoots of +1 C with melt.
- Packages: `gfd shelfice diagnostics wetdry`.

## What pkg/wetdry does under ice

- Face rule on the pressure head, `Ro_surf + eta + shelficeMass/rhoConst`,
  not the surface height. Without ice the two are the same.
- Grounding-line face depth (`wdIceLift`, default on): an opening face
  gets the water depth of the higher-head column, at most the depth of the
  other column plus `wdLiftFac` times the head difference (the water lifts
  the ice, but only as far as the pressure pushes it).
- No ice-ocean fluxes on dry columns (`WETDRY_SHELFICE_DRY`, called from
  `SHELFICE_THERMODYNAMICS`).

## Variants

| Folder | Change | How to make the inputs |
|---|---|---|
| `input.melt` | uniform +1 C, 34.5; melt on | uses `input/*.bin` |
| `input.strat` | stratified (-1.9 C, 34.4 above 200 m; +1 C, 34.7 at 700 m), linear EOS with `tAlpha=3e-5` | `STRAT=1 python3 gendata.py` |
| `input.pool` | pool trapped behind a grounded ridge at head DP; thinning the ridge opens the connection | `DP=10 python3 gendata_pool.py OUTDIR`, in a copy of `input` with `nTimeSteps=1152` |
| `code_3d` + `input_3d` | 3-D, 40 x 100 x 40, grounding line at an angle to the grid (stair step) | `python3 gendata.py` in `input_3d` (options `GAP`, `REST`, `TILT`, `STRAT`) |

`code_3d` needs its own build (different `SIZE.h`), so testreport does not
run it as an input variant.

## What happens (24 h)

| Run | Dry columns | Lag behind flotation | Peak speed | Budget error |
|---|---|---|---|---|
| `input` (2-D) | 49 to 35 | at most 3 rows | 0.45 m/s | 8e-16 |
| `input.melt` | 49 to 35 | at most 2 rows | 0.45 m/s | 1.0e-15 |
| `input.strat` | 49 to 35 | at most 3 rows | 0.45 m/s | 8e-16 |
| 3-D + stratified + melt + JMD95Z + rotation | 1862 to 1327 | 126 columns (about 3 rows) | 0.60 m/s | 1.8e-15 |

In all runs, no column floods while its ice is above flotation, melt under
grounded ice is zero, and T and S stay within their initial range (or
colder and fresher where the ice melts).

## Trapped pool (`input.pool`, 96 h, dy = 1 km, deltaT = 300 s)

| DP (m) | Result | Peak speed, drag off / on (m/s) | Flips, drag off / on |
|---|---|---|---|
| +10 | closed by 96 h | 0.15 / 0.15 | 5 / 1 |
| +50 | head gap 30 m at 96 h | 0.48 / 0.36 | 8 / 34 |
| -10 | closed by 96 h | 2.86 / 3.29 | 4 / 4 |
| -50 | head gap 4-5 m at 96 h | 3.20 / 3.29 | 2 / 28 |

"Drag on" is `wdDragDepth=2.`, `wdRelaxSolve=.TRUE.`. It delays the start of
exchange by 8-12 h. Budget error at most 4.5e-16; salinity unchanged.
A pool above the ridge head drains only as the ridge ice thins: at 48 h the head gap is
2.2 m (DP=+10) and 42.1 m (DP=+50), against ridge heads of 2.1 and 42.1 m.

## Build and run

With testreport, from MITgcm's `verification/` directory:

```sh
./testreport -t wetdry_shelfice            # add -of <optfile>, -mpi as usual
```

By hand (3-D: use `code_3d` and `input_3d`):

```sh
cd verification/wetdry_shelfice
mkdir -p build run
cd build
../../../tools/genmake2 -mods ../code -of <optfile>
make depend && make
cd ../run
ln -s ../input/* .
../build/mitgcmuv > output.txt
```

## Checks

- `PROGRAM MAIN: Execution ended Normally` after 288 steps.
- `%WETDRY_MON: ... budgetErr/vol0` at most about 1e-15 (3-D: 2e-15).
- `nDry` falls from 49 to 35 (2-D).
- Salinity stays 34.4 to round-off in `input` (`%MON dynstat_salt_min/max`).
- Temperature never exceeds its initial maximum (`dynstat_theta_max`).
- No `WETDRY_CHECK` warning about faces with no overlap at rest, or about
  explicit vertical advection under ice.
