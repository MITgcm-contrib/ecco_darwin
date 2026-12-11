# pkg/wetdry — wetting and drying for MITgcm

`pkg/wetdry` lets MITgcm water columns dry to a thin film and re-wet: tidal
flats, river deltas, marshes and beaches can be modelled with the
non-linear free surface (r\* or the surface-level variant), with volume and
tracers conserved to round-off. It works with KPP, GM/Redi, pTracers,
OBCS, river sources (`addMass`), the real fresh-water flux, sea ice
(pkg/seaice: grounded and landfast ice on drying flats, ice loading) and
brine rejection (pkg/salt_plume).

Author: Dustin Carroll (SJSU / JPL), 2026. Developed against MITgcm
`master` at commit `d861cd501` ("Fix pkg/cheapaml flux option LANL",
#1001). This version: development branch `wetdry` at `2f7cf4e7b` (with the
64-bit budget pickup, branch `wetdry-budget64`), plus the 2026-11-23 fix in
`wetdry_dry_forcing.F` (see below).

## MITgcm version

This package works with MITgcm **checkpoint69t** (tag of 2026-11-30): the
hooks in `mitgcm_changes/` are complete files at checkpoint69t, and
`wetdry_hooks.patch` applies to it. MITgcm changes with time, so the hooks will need
updates for later checkpoints. If the patch does not apply to your MITgcm,
merge the files in `mitgcm_changes/` by hand (see "Install").

Port from `d861cd501` to checkpoint69t (2026-12-06): one hook in
`model/src/packages_boot.F` moved next to the new `useATM2d` switch for
retired packages; the source in `src/` did not change. All 19 test runs (7
experiments) give the same monitor output on checkpoint69t as on
`d861cd501` (arm64, gfortran), also with the 64-bit budget pickup merged
(these tests do not restart from a pickup).

## Update 2026-12-10: free slip also at dry faces with `SEAICE_no_slip`

- **Bug fix to the 2026-12-09 update.** `WETDRY_UPDATE_MASKS` sets
  `SIMaskU/V` = static mask × `wdMaskW/S` every step, so `SIMaskU/V` is
  not static: it is also 0 at dry faces. `WETDRY_SEAICE_FREESLIP` used
  `SIMaskU/V` to find the Z points next to land, so with
  `SEAICE_no_slip=.TRUE.` it treated every dry face as land and left it
  a no-slip wall. Only grounded-ice and ice-free faces became free slip.
- Now `openZ` uses the static masks `wdSIMaskU0/V0`. Z points next to
  land keep the no-slip boundary condition; dry faces become free slip.
  Free-slip runs do not change.
- Checked (arm64, gfortran) with `wetdry_iceground.dyn`, scaled to
  llc1080-like settings: 2 km cells, Δt = 12 s, 2–3 m ice,
  `wdLoadDepth=0`, `wdMaxFroude=1`, no basal drag,
  `SEAICE_strength=2.264E4`, a shelf with random shoals (0–1 m),
  `SEAICE_no_slip=.TRUE.`, 10 days. Peak speed of ice thicker than 0.2 m
  with AREA > 0.15, on the shelf:
  - 12-09 code: 5.4–15.7 m/s (6 of 6 cases), as in llc1080 run C;
  - this fix: 1.3–1.5 m/s, the same as free slip (1.3–1.6 m/s).
  The fix also removes the runaway with `wdLoadDepth=0.3` (2 km, 3 m ice:
  14.3 m/s and a crash before, 1.4 m/s now) and with basal drag
  (5.4–7.1 → 1.6–1.8 m/s). `wdIceMaxSlip=1` does not remove it (3.3 m/s).

## Update 2026-12-09: ice free slip at wetdry-closed faces also with `SEAICE_no_slip`

- **Bug fix, runaway sea ice with `SEAICE_no_slip=.TRUE.`.** Until now
  `WETDRY_SEAICE_FREESLIP` ran only with free slip. With no slip, a face
  that wetdry closes (grounded ice, dry cells) acted as a no-slip wall
  with the viscosity of the stiff grounded ice. Ice next to it then
  ran away and could blow up the run, as in the Colville freshet. In
  llc1080 run C (no slip, as in most ECCO set-ups) the ice reached
  5–13 m/s before the ocean reached 40 m/s at k=2 over 195 m of water
  on day 3.8.
- Now the routine also runs with no slip. It zeroes the ice viscosity only
  at Z points whose four faces are open in the static mask
  (`SIMaskU/V`), so the closure comes from wetdry alone. Z points next
  to land keep the no-slip boundary condition. The call in
  `seaice_calc_viscosities.F` no longer checks `SEAICE_no_slip`.
- Checked (arm64, gfortran), `wetdry_iceground.dyn`:
  - With free slip (the default), the old and new code give
    bit-identical output: all 40 snapshots and all monitor lines.
  - With `SEAICE_no_slip=.TRUE.`, the old code reaches NaN at iteration
    12710 (day 2.9); the peak ice speed is 1.45 m/s at day 2.75. The new
    code ends normally, with a peak ice speed of 0.99 m/s, the same as
    with free slip (0.99 m/s).

## Update 2026-12-07: upwind vertical shear in thin water only (`wdShearDepth`)

- `upwindShear=.TRUE.` makes the vertical advection of momentum first-order upwind
  everywhere. That keeps thin columns at the drying front stable, but it also adds a vertical
  viscosity of about |w|Δz/2 in deep water and damps real vertical shear there.
- New parameter `wdShearDepth` (m, default 0 = off). With `upwindShear=.FALSE.` and
  `wdShearDepth > 0`, each U/V face gets an upwind weight from its flow depth hf: 1 where
  hf ≤ `wdShearDepth`, 0 where hf ≥ 2×`wdShearDepth`, linear in between, and never less than
  1 − the `wdAdvDepth` advection ramp. Deep water keeps the centred scheme.
- 4 new hooks (30 files in `mitgcm_changes/`): `pkg/mom_vecinv/mom_vi_[uv]_vertshear.F`
  (explicit) and `pkg/mom_common/mom_[uv]_implicit_r.F` (`momImplVertAdv`).
- Off (default) and with `upwindShear=.TRUE.` the code is bit-identical: all 21 earlier runs
  give the same monitor output as before (arm64, conda gfortran, checkpoint69t).
- New variant `wetdry_estuary_3d.shear` (`wdShearDepth=2`): runs to the end, budget error
  1.2e-15 of the volume, peak |u| 0.58 m/s (0.56 with `upwindShear`, 0.81 with centred shear
  everywhere). The centred-everywhere runs of `wetdry_estuary_3d`, `wetdry_mudflat` and
  `wetdry_flat_xz` also run to the end now; the Phase-2 blow-up with centred shear came before
  the `wdAdvDepth` ramp.
- Not yet tested in a deep domain (the tests are 12–25 m deep). Only in `pkg/wetdry` so far.

## Update 2026-12-06: grounded-ice top melt, `wdCarryVel` speed cap

Found while the test runs were repeated on checkpoint69t (arm64, gfortran) for a paper.

- **`wdIceTopMelt` now melts ice on dry columns** (`wetdry_seaice_dry.F`, new array `wdMeltIce` in
  `WETDRY.h`, hook in `pkg/seaice/seaice_growth.F`). Before, the option kept the net change of
  `HEFF` only where the ice thinned. Under grounded ice, `SEAICE_GROWTH` soon returned net growth,
  the dry-column ramp set that change to zero, and the top melt was lost: in `wetdry_iceground`
  the grounded ice stayed at 0.799 m for 10 days. Now the atmospheric melt of ice and snow from
  `SEAICE_GROWTH` is applied on dry columns and its meltwater goes to `EmPmR`. In
  `wetdry_iceground` all 224 grounded columns are afloat by day 9. With `wdTopMeltSheet` the old
  code path is kept.
- **`wdCarryVel`: the carried velocity is capped** at sqrt(g hf), hf = flow depth over the opened
  face (`wetdry_update_masks.F`). Before, transient speeds reached 37.5 m/s in
  `wetdry_thacker_1d.carry`. Now the peak is 5.0 m/s, and `input.carry` no longer sets
  `wdMaxSpeed=100`. With the cap, the Thacker error against the time-discrete solution
  converges: 5.4 / 3.8 / 2.9 % at dx = 40 / 20 / 10 m (without `wdCarryVel`: 7.0 / 6.3 / 6.3 %).
- Reference outputs changed and were replaced (arm64, conda gfortran): `wetdry_iceground` (main
  and `dyn`), `wetdry_iceground_sp`, `wetdry_thacker_1d.carry`. The other 16 runs give the same
  monitor output as before.
- Known and not fixed: (1) when the outflow limiter reduces a positive `EmPmR` (evaporation or
  ice growth), the surface tracer term was already computed with the full flux, which gives a
  small tracer error (1.2e-8 of the total salt, once, in `wetdry_iceground`). (2) In
  `wetdry_estuary_3d` and `wetdry_mudflat`, a restart is not bit-identical (salt differs by up to
  2e-6 and 4e-4 after 1000 steps): `OBWeta` is not in the pickup and is zero in the first step
  after a restart. The other experiments restart bit-identically or to 1e-21. (3) Results depend
  on the tile layout once columns dry (`wetdry_mudflat`, 8 tiles vs 1 tile: round-off for 1000
  steps, 6e-3 in salt after one tide), because round-off changes the step at which a face flips.

## Update 2026-12-06: implicDiv2DFlow < 1 and pkg/shelfice fluxes

- **`implicDiv2DFlow` below 1 is allowed** (`wetdry_check.F`), e.g. the
  Crank-Nicolson set-up `implicSurfPress=implicDiv2DFlow=0.6` used for tides.
  The old check (stop unless 1) said the etaH halos are not updated, but
  stock `UPDATE_ETAH` exchanges etaH when `implicDiv2DFlow` is not 1, and
  etaH(n+1) = etaH(n) + dt*dEtaHdt for any value, as the outflow limiter and
  the floor assume. The check now stops only for `implicDiv2DFlow <= 0`
  (0 is not tested).
- New variants `wetdry_thacker_1d.cn` and `wetdry_estuary_3d.cn` (0.6). Both
  run to the end with the volume budget error at most 1.4e-15 of the volume
  (1.0: 7.8e-16). In Thacker the oscillation is less damped (max |u| 5.05 vs.
  4.62 m/s; 48 vs. 44 face flips). In the estuary the dry-column count and
  peak speed do not change (0 to 495 dry columns, 0.56 m/s).
- **pkg/shelfice with fixed ice:** two parts of `pkg/wetdry_shelfice` are
  added, for thin cavity columns that can dry.
  - `wetdry_shelfice_dry.F` (new): no ice-ocean heat or fresh-water fluxes on
    dry columns (same ramp as `WETDRY_DRY_FORCING`; only with `wdDryForcing`).
  - `pkg/shelfice/shelfice_thermodynamics.F` (new hook, 26 files in
    `mitgcm_changes/`): calls `WETDRY_SHELFICE_DRY`, and guards the u\*
    top-layer average against a zero thickness at faces that wetdry closes
    (ifort stopped at step 1 without it).
  - Not added: the pressure-head face rule, hysteresis and ice lift. So this
    package is **not** for moving grounding lines. Check: the
    `wetdry_shelfice` test (grounded ice that thins, 288 steps) runs to the
    end with this package, budget error at most 1.0e-15, but the peak speed is
    3.4 m/s (shelfice version: 0.45 m/s) and 46 columns are still dry at 24 h
    (shelfice version: 35). Use `pkg/wetdry_shelfice` for moving ice.
- Checked on checkpoint69t, x86_64 gfortran (Homebrew, under Rosetta), from a
  clean tree: `wetdry_thacker_1d`, `wetdry_balzano`, `wetdry_flat_xz` and
  `wetdry_estuary_3d` (13 runs) match their x86 references to 16 or more
  digits. `wetdry_mudflat` main and `rfwf0` match to 16 digits; `rain`,
  `wetdry_iceground.dyn` and `wetdry_iceground_sp` do not match their arm64
  references on this x86 build (the code path is the same as before: the
  check change does not act at 1.0, and the shelfice routine needs
  pkg/shelfice).

## Update 2026-11-23: evaporation on dry columns

- `wetdry_dry_forcing.F`: with `useRealFreshWaterFlux` and `staggerTimeStep`, `PmEpR` holds the
  full evaporation while `WETDRY_LIMIT_OUTFLOW` removes it from dry columns later in the step, so
  the tracer term `PmEpR*(EvPrRn - tracer)` concentrated salt in a film that lost no water. That
  term now uses the same factor `fD` where `PmEpR < 0`. Runs without real fresh-water flux, or
  without dry cells, do not change. With synchronous time stepping the code is unchanged.
- The reference outputs `wetdry_mudflat.rain` and `wetdry_iceground.dyn` change with this fix
  (development branch: maximum S in mudflat.rain falls from 55.84 to 38.36). The files in
  `verification/` are NOT refreshed here: they need a run on x86.
- Since the 2026-11-12 update below, this folder also writes `pickup_wetdry` at 64 bit. Old
  32-bit `pickup_wetdry` files cannot be read.

## What changed in this update (2026-11-12)

- **Budget pickup always 64 bit** (`wetdry_read_pickup.F`,
  `wetdry_write_pickup.F`): `pickup_wetdry` used to be written at
  `writeBinaryPrec` and read at `readBinaryPrec`, so `readBinaryPrec=64`
  with `writeBinaryPrec=32` gave a garbage volume budget after a restart.
  Pickups written before this change with `writeBinaryPrec=32` cannot be read.
- **Evaporation tracer term ramped on dry columns with `staggerTimeStep`**
  (`wetdry_dry_forcing.F`).
- **`WETDRY_SEAICE_FREESLIP` arguments renamed** to `wdEtaZ`, `wdZetaZ`, which
  clashed with the `SEAICE.h` common block in trees that include it (darwin3
  ckpt69k).
- Checked: LR17 `80m_wetdry`, 1 day on 84 ranks (Pleiades job 25385137):
  monitor output identical to the 2026-10-30 check-in.

## Earlier update (2026-10-30)

- **More sea-ice options for landfast and bottom-fast ice** (all off by
  default; developed for the Colville River delta freshet):
  `wdIceMaxSlip` (ice speed kept within a limit of the surface current),
  `wdIceBondH`, `wdBondHead`, `wdBondTau`, `wdBondLag`, `wdBondFormEnd`
  (ice frozen to the bed and its release), `wdTopMeltSheet`,
  `wdTopMeltFloat`, `wdPondMax` (top melt kept on the ice as ponds; needs
  pkg/overflood, which is not part of this folder). See the table below.
- **Free slip at ice faces that wetdry closes** (new
  `wetdry_seaice_freeslip.F`; since 2026-12-09 also with
  `SEAICE_no_slip=.TRUE.`, away from land): the shear
  viscosity is zeroed there as at land. This changes results only with
  sea-ice dynamics (`wetdry_iceground.dyn`).
- Two more pkg/seaice files gain hooks (`seaice_calc_viscosities.F`,
  `seaice_growth.F`): 25 files in `mitgcm_changes/`.
- pkg/wetdry now builds without pkg/overflood (fix in `WETDRY_CHECK`).
- Reference outputs refreshed for `wetdry_mudflat` (3 runs),
  `wetdry_iceground` (2) and `wetdry_iceground_sp` (1): the old ones no
  longer matched the old code either (gfortran x86). Apart from
  `wetdry_iceground.dyn` (free slip), the new code gives the same output as
  the previous version in all 19 runs; 12 runs match the old references to
  16 digits.
- Checked: `wetdry_hooks.patch` applies to `d861cd501`, and
  `pkg/sediment/mitgcm_changes/sediment_hooks_with_wetdry.patch` applies on
  top of it.

## Earlier update (2026-10-06)

- **Bug fix, real fresh-water flux on drying columns.** With
  `nonlinFreeSurf > 0` and `useRealFreshWaterFlux`, `EXTERNAL_FORCING_SURF`
  adds the fresh-water content term `PmEpR*(salt_EvPrRn - S_surf)` to the
  surface salt forcing (likewise for T and pTracers). `WETDRY_DRY_FORCING`
  scaled that term by the dry-column factor but not `PmEpR` itself, so
  fresh water reaching a partly dry column carried surface salinity: closed
  basins gained salt (+51 % in 10 days in `wetdry_iceground`, before the fix;
  0.000 % after). The term is now kept unscaled and only the remainder is
  ramped. Any earlier run with drying cells, real fresh-water flux and the
  non-linear free surface is affected.
- **Sea-ice coupling** (pkg/seaice): no ice growth on dry columns, grounded
  ice, ice loading passed through a depth ramp, bottom-fast ice, ice-free
  faces near open boundaries (new `wdIce*`/`wdLoad*` parameters below);
  seven pkg/seaice files gain hooks (see `mitgcm_changes/`).
- **pkg/salt_plume** now works with wetdry: the plume flux is scaled with the
  surface salt flux on drying columns, so brine removed at the surface and
  re-injected at depth vanish together (salt conserved). Only
  `SALT_PLUME_VOLUME` is still rejected.
- Two new tests: `wetdry_iceground` (grounded ice melting and floating) and
  `wetdry_iceground_sp` (cold atmosphere, ice growth, salt_plume).

## Contents

```
wetdry/
  README.md            this file
  src/                 the package itself (pkg/wetdry): 19 .F files, WETDRY.h,
                       WETDRY_OPTIONS.h
  mitgcm_changes/      MITgcm files changed to call the package
    wetdry_hooks.patch    the changes as one patch against checkpoint69t
    model/ pkg/        the same 30 files, complete, at their MITgcm paths
                       (16 core/gmredi/kpp/mom_vecinv + 4 mom_vecinv/
                       mom_common shear + 9 pkg/seaice + 1 pkg/shelfice)
  verification/        7 test experiments, 22 runs with their variants
                       (code/, input*/, results/)
  doc/
    wetdry_formulation.md the method, step by step, with code excerpts
    figures/           figures used there
```

## Install

From the top of an MITgcm checkout (tested with checkpoint69t; the patch
touches 30 files and may not apply to older versions):

```sh
cp -r <path>/wetdry/src  pkg/wetdry
git apply <path>/wetdry/mitgcm_changes/wetdry_hooks.patch      # or: patch -p1 < ...
cp -r <path>/wetdry/verification/wetdry_* verification/
```

If the patch does not apply, copy the files from `mitgcm_changes/model` and
`mitgcm_changes/pkg` instead (they are complete files at checkpoint69t) and
merge by hand. Then add `wetdry` to your experiment's `code/packages.conf`,
`useWETDRY=.TRUE.` to `data.pkg`, and a `data.wetdry` (namelist `WETDRY_PARM01`).

Run the tests with testreport, e.g.

```sh
cd verification
./testreport -t "wetdry_thacker_1d wetdry_balzano wetdry_flat_xz wetdry_estuary_3d wetdry_mudflat"
```

With `pkg/wetdry` compiled in and `useWETDRY=.FALSE.`, model results are
unchanged: advect_xz, internal_wave, global_ocean.cs32x15 and seaice_obcs
give the same testreport results as stock MITgcm (on the test machine,
internal_wave and global_ocean.cs32x15.in_p/.seaice fail in the stock build
too).

## Required model settings

`wetdry_check` stops the run unless:

- `#define NONLIN_FRSURF` (CPP_OPTIONS.h), `nonlinFreeSurf >= 3`,
  `select_rStar >= 0` (r\* or surface-level NLFS), no sigma coordinates,
  height (z) coordinates
- `exactConserv=.TRUE.`, `implicitDiffusion=.TRUE.`, `implicDiv2DFlow > 0`
- `wdCritDepth > wdMinDepth > 0`
- not used with: pkg/thsice, `SALT_PLUME_VOLUME`, shelfice remeshing,
  pkg/seaice with `SEAICE_ITD` or `SEAICE_USE_GROWTH_ADX`,
  `SEAICE_maskRHS=.TRUE.`; `applyExchUV_early=.FALSE.`

and warns about: `PTRACERS_addSrelax2EmP` (its add-to-EmP part stays
scaled on dry columns), salt_plume without `wdDryForcing`, flux-form momentum (use `vectorInvariantMomentum`), no
`upwindShear` (or `wdShearDepth > 0`) with Nr > 1, explicit quadratic bottom drag with Nr > 1 (use
`selectImplicitDrag=2` with `#define ALLOW_SOLVE4_PS_AND_DRAG`), and
Adams-Bashforth tracer stepping (use a two-level scheme, e.g. 33 or 77).

A working set (verification/wetdry_mudflat):

```
 nonlinFreeSurf=4, select_rStar=2, exactConserv=.TRUE.,
 implicitFreeSurface=.TRUE., hFacMin=0.01, hFacMinDr=0.01, hFacInf=0.001,
 vectorInvariantMomentum=.TRUE., upwindShear=.TRUE.,
 bottomDragQuadratic=2.5E-3, selectImplicitDrag=2,
 implicitDiffusion=.TRUE., implicitViscosity=.TRUE.,
 saltAdvScheme=33, staggerTimeStep=.TRUE.,
```

## Parameters (`data.wetdry`, namelist `WETDRY_PARM01`)

| Parameter | Default | Meaning |
|---|---|---|
| `wdMinDepth` | 0.05 m | water film kept in a dry column |
| `wdCritDepth` | 0.10 m | a face is open while the water over its crest (higher surface minus higher bed) exceeds this |
| `wdAdvDepth` | 0.5 m | momentum advection ramped off below this face flow depth |
| `wdShearDepth` | 0 (off) | with `upwindShear=.FALSE.`: upwind vertical shear (momentum vertical advection) where the face flow depth is below this, centred above 2×this, linear in between (and at least where `wdAdvDepth` ramps advection off); keeps the centred scheme, and the real vertical shear, in deep water |
| `wdGMDepth` | 2 m | GM/Redi tensor tapered off below this column depth |
| `wdKPPCapDepth` | 20 m | KPP non-local flux fraction capped at 1 in shallower columns |
| `wdKPPDepth` | 0 (off) | optional ramp of the KPP non-local flux |
| `wdDryForcing` | T | no surface heat, salt, short-wave or tracer forcing on dry columns (the real fresh-water content term is kept; salt_plume flux scaled with it) |
| `wdIceDepth` | 2 m | sea-ice surface-tilt force ramped off below this face flow depth |
| `wdIceGround` | T | ice does not move across a face where its draft exceeds the flow depth |
| `wdIceTopMelt` | F | the atmosphere still melts ice and snow on a dry column (growth stays off; meltwater goes to `EmPmR`) |
| `wdLoadDepth` | 0 (off) | with ice loading, the load a column passes to the ocean ramps from 0 at `wdCritDepth` to full at this depth (the bed carries grounded ice) |
| `wdLoadTau` | 3600 s | relaxation time of that load factor |
| `wdIceSeal` | F | bottom-fast ice seals the column's faces until it melts |
| `wdIceMinHeff` | 0 | faces with less ice than this (m) are left out of the ice solver |
| `wdIceOBpack` | T | keep ice-free faces within 2 cells of an open boundary in the ice solver |
| `wdIceMaxSlip` | 0 (off) | after the ice solve, each ice velocity component is kept within this (m/s) of the surface current |
| `wdIceBondH` | 0 (off) | with `wdIceSeal`: ice sealed to the bed stays frozen to it until its thickness falls below this (m) |
| `wdBondHead` | 0 (off) | with `wdIceBondH`: a bonded column lets go when the water on an open wet neighbor stands more than this (m) above its ice top |
| `wdBondTau` | 0 (at once) | a released bond ramps off over this time (s) |
| `wdBondLag` | 0 (off) | with `wdBondHead`: the head condition must hold this long in total (s) before release |
| `wdBondFormEnd` | 1e30 s | no new bond forms after this model time |
| `wdTopMeltSheet` | F | with `wdIceTopMelt`, `wdIceBondH` and pkg/overflood: the top melt of bonded ice stays on the ice |
| `wdTopMeltFloat` | F | with `wdTopMeltSheet`: floating ice keeps its top melt too |
| `wdPondMax` | 0 (no cap) | with `wdTopMeltSheet`: the kept melt fills the sheet only to this depth (m) |
| `wdUpwindFace` | T | open-face thickness from the upwind surface |
| `wdCarryVel` | F | a face that opens takes the upstream depth-mean u\*, capped at sqrt(g hf) (needs `momImplVertAdv` if Nr > 1) |
| `wdDragDepth` | 0 (off) | velocity relaxation in the last centimetres (Oey 2005) |
| `wdManningN` | 0 (off) | depth-dependent drag Cd = g n² / D^(1/3) (needs `ALLOW_BOTTOMDRAG_ROUGHNESS`) |
| `wdDragMax` | 0.05 | upper limit of that drag coefficient |
| `wdManningFile`, `wdManningT1/T2` | none | extra 2-D roughness, decaying linearly between two times |
| `wdMaxFroude` | 0 (off) | cap \|u\| ≤ Fr·√(gD) on open faces (thin sheets off banks) |
| `wdMaxSpeed` | 30 m/s | stop, and report where, above this speed |
| `wdConserveVol` | T | take the floor's added volume from neighbours |
| `wdMonFreq` | monitorFreq | `%WETDRY_MON` interval |
| `wdSmoothWidth` | 0 | reserved (smooth mask for the adjoint; not implemented) |

## Diagnostics and monitor

`WDdepth` (water depth), `WDdryC` (1 at the film), `WDmaskW/S` (face
masks), `WDEVLIM` (evaporation removed on dry columns). `%WETDRY_MON` prints
the dry-column count, face flips, limited columns, minimum depth, volume and
the volume budget error (`budgetErr/vol0`, at most 4e-15 in the open-water tests and 8e-13 with sea ice). Pickup
files `pickup_wetdry` and `pickup_wetdryface` give
bit-identical restarts.

## Verification experiments

Each experiment folder has its own `README.md`: what it tests, its set-up
and variants, how to build and run it (testreport or by hand), how to
regenerate its inputs, and what to check in the output.

| Experiment | Variants | What it tests |
|---|---|---|
| `wetdry_thacker_1d` | carry, zstar, cn | Thacker (1981) oscillating basin with an exact moving shoreline |
| `wetdry_balzano` | pool, step, zstar | Balzano (1998) slope, bed step and trapped pool |
| `wetdry_flat_xz` | tide | stratified beach at rest (spurious currents) and under an M2 tide |
| `wetdry_estuary_3d` | carry, ptr, seiche, cn | 3-D tidal estuary with drying flats, KPP, GM/Redi; passive tracers; a cross-estuary seiche over the flats |
| `wetdry_mudflat` | rain, rfwf0 | macrotidal mudflat with creeks and a river; real fresh-water flux |
| `wetdry_iceground` | dyn | grounded sea ice that melts and floats (pkg/seaice, ice loading, real fresh-water flux) |
| `wetdry_iceground_sp` | – | the same flat under a cold atmosphere: ice grows, pkg/salt_plume on; salt conserved to 6e-13 in 10 days |

All conserve volume to 1e-16–1e-12 of the total (see above) and keep uniform tracers
uniform to round-off.

Reference outputs: `wetdry_thacker_1d`, `wetdry_balzano`, `wetdry_flat_xz` and
`wetdry_estuary_3d` are the original x86 references (Homebrew gfortran, -O3).
`wetdry_mudflat` (all three runs), `wetdry_iceground` (main and `dyn`) and
`wetdry_iceground_sp` were regenerated with `testreport` (default `-ieee`) on
arm64 with the optfile `darwin_arm64_gfortran_conda` (conda-forge gfortran).
arm64 does not reproduce the longer x86 `wetdry_mudflat` runs, and `dyn` (43200
steps of ice dynamics with grounding) is sensitive to compiler and
optimization, so compare like with like. Old and new pkg/wetdry give
bit-identical `wetdry_mudflat` results on the same build (checked).

## Cost and time step

With nothing drying, `useWETDRY=.TRUE.` adds ~9 % per time step (outflow
limiter 3 %, masks 2 %, the rest small) and does not lower the stable time
step. Drying itself can: in the 100 m estuary test the stable step fell
from 10 s to 6 s (limited at a 6 m bed step in thin bottom cells).

## Limitations

- No adjoint (the face mask is a step); `wdSmoothWidth` is reserved.
- With the defaults, the error against the time-discrete Thacker solution (~7 % after 5 periods)
  does not fall with grid size. It is NOT set by the film and the face threshold: it stays at
  7.0 % when `wdMinDepth`/`wdCritDepth` go from 0.05/0.10 m to 0.005/0.01 m. It comes from faces
  that open from rest; with `wdCarryVel` the error converges (see the 2026-12-06 update). Against
  the exact solution the error is larger (21.6 / 14.7 / 10.8 % at dx = 40 / 20 / 10 m) because of
  the damping of the backward-Euler free surface.
- Opening faces launch small waves at the shoreline (up to ~0.3 m of
  step-to-step ripple within 2–3 cells of the shoreline in the frictionless
  Thacker test; halved by bottom drag).
- The surface-level NLFS variant (`select_rStar=0`) only dries columns one
  level deep.

## References

- Adcroft, A., & Campin, J.-M. (2004). Rescaled height coordinates for accurate representation of free-surface flows in ocean circulation models. Ocean Modelling, 7, 269–284.
- Balzano, A. (1998). Evaluation of methods for numerical simulation of wetting and drying in shallow water flow models. Coastal Engineering, 34, 83–107.
- Casulli, V. (2009). A high-resolution wetting and drying algorithm for free-surface hydrodynamics. Int. J. Numer. Meth. Fluids, 60, 391–408.
- Casulli, V., & Cheng, R. T. (1992). Semi-implicit finite difference methods for three-dimensional shallow water flow. Int. J. Numer. Meth. Fluids, 15, 629–648.
- Medeiros, S. C., & Hagen, S. C. (2013). Review of wetting and drying algorithms for numerical tidal flow models. Int. J. Numer. Meth. Fluids, 71, 473–487.
- Oey, L.-Y. (2005). A wetting and drying scheme for POM. Ocean Modelling, 9, 133–150.
- Stelling, G. S., & Duinmeijer, S. P. A. (2003). A staggered conservative scheme for every Froude number in rapidly varied shallow water flows. Int. J. Numer. Meth. Fluids, 43, 1329–1354.
- Thacker, W. C. (1981). Some exact solutions to the nonlinear shallow-water wave equations. J. Fluid Mech., 107, 499–508.
- Warner, J. C., Defne, Z., Haas, K., & Arango, H. G. (2013). A wetting and drying scheme for ROMS. Computers & Geosciences, 58, 54–61.
