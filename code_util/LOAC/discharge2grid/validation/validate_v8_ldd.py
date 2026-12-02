#!/usr/bin/env python3
"""V8 (2026-12-01): drainage-map (LDD) outlets on real data. GloFAS v4.0 static map ldd_repaired.nc
(JRC LISFLOOD static maps v1.1.1, CC BY 4.0) with the raw GloFAS v4.0 discharge of 2015.
A  LDD outlets at 40-90N by kind (mouth / near_sea / inland)
B  their 2015 discharge vs the coast rule (with/without duplicates) and the production runoff map
C  the small-cell question: water in outlets < 10 m3/s under each rule
D  named rivers: hand-triaged dead ends + the four the coast rule misses + the six great rivers
E  largest near-sea and inland pits
F  WestAO 2015 with LDD outlets vs production and vs coast rule + hand list
Run in a PBS job (run_validate_v8.pbs)."""
import csv
import os
import sys
import time

import numpy as np

PKG = "$DATA/LOAC/discharge2grid_pkg"
sys.path.insert(0, PKG)
from discharge2grid import ModelGrid, Mapper  # noqa
from discharge2grid.geometry import gc_km  # noqa
from discharge2grid.readers import glofas  # noqa

OUT = os.environ.get("OUT", "$DATA/LOAC/d2g_validation")
LDD = "$DATA/GloFas/ldd_repaired.nc"
RAW = "$DATA/GloFas/raw/glofas_original_{year}.nc"
MAP = "$DATA/LOAC/glofas/river_runoff/GloFas_{year}"
PIX = "$DATA/GloFas/GLOFAS_pixarea_Global_03min.nc"
GRID = "$DATA/LOAC/westAO/WestAO_grid.nc"
PROD = "$DATA/LOAC/westAO/runoff/GloFas_WestAO_2015"
HAND = os.path.join(PKG, "examples/glofas_extra_rivers_arctic_alaska.csv")
Y = 2015
T0 = time.time()


def say(*a):
    print(f"[{time.time() - T0:6.0f} s]", *a, flush=True)


# ---------------------------------------------------------------- A
lo = glofas.outlets_from_ldd(LDD, lat_range=(40.0, 90.0), max_sea_km=250.0)
kinds = {k: int((lo["kind"] == k).sum()) for k in ("mouth", "near_sea", "inland")}
say(f"A  LDD outlets 40-90N: {kinds}")

# ---------------------------------------------------------------- B
scan = glofas.scan_raw(RAW.format(year=Y), lat_range=(40.0, 90.0), verbose=False)
assert abs(scan.lat[0] - 89.975) < 1e-6 and abs(scan.lon[0] + 179.975) < 1e-6
r = lo["row"] - scan.rows[0]                               # LDD and raw rows both start at 89.975
q = scan.qmean[r, lo["col"]]
sea = scan.ocean[r, lo["col"]]
say(f"   LDD outlets on a raw-GloFAS sea cell (no discharge): {int(sea.sum())} "
    + "(" + ", ".join(f"{k} {int((sea & (lo['kind'] == k)).sum())}" for k in ("mouth", "near_sea", "inland")) + ")")
tot = {k: float(q[lo["kind"] == k].sum()) for k in ("mouth", "near_sea", "inland")}
use = lo["use"] == 1
q_ldd = float(q[use].sum())
co = glofas.coastal_outlets(scan, lat_range=(40.0, 90.0))
dup = glofas.flag_coastal_duplicates(co, scan)
q_coast, q_coast_dd = float(co["mean_q"].sum()), float(co["mean_q"][dup < 0].sum())
mm = np.memmap(MAP.format(year=Y), dtype=">f4", mode="r")
nd = mm.size // (3000 * 7200)
mm = mm.reshape(nd, 3000, 7200)
r0, r1 = int(scan.rows[0]), int(scan.rows[-1]) + 1
acc = np.zeros((r1 - r0, 7200))
for k in range(nd):
    acc += np.nan_to_num(np.asarray(mm[k, r0:r1, :], dtype=np.float64))
pix = glofas.cell_area_from_file(PIX, scan.lat, np.zeros(scan.lat.size))
qmap = acc / nd * pix[:, None]
qmap[~((scan.lat >= 40) & (scan.lat <= 90)), :] = 0.0
q_map = float(qmap.sum())
say(f"B  2015 mean discharge at 40-90N (m3/s): LDD mouths {tot['mouth']:,.0f} + near-sea pits {tot['near_sea']:,.0f} "
    f"= {q_ldd:,.0f} (inland pits, dropped: {tot['inland']:,.0f})")
say(f"   coast rule {q_coast:,.0f} ({100 * (q_coast / q_ldd - 1):+.1f} % vs LDD); duplicates removed {q_coast_dd:,.0f} "
    f"({100 * (q_coast_dd / q_ldd - 1):+.1f} %); production map x pixarea {q_map:,.0f} ({100 * (q_map / q_ldd - 1):+.1f} %)")
# overlap of cells
kl = set(zip(lo["row"][use].tolist(), lo["col"][use].tolist()))
kc = set(zip(co["row"].tolist(), co["col"].tolist()))
km = set(zip((np.nonzero(qmap > 0)[0] + r0).tolist(), np.nonzero(qmap > 0)[1].tolist()))
say(f"   cells: LDD {len(kl):,}, coast rule {len(kc):,}, map {len(km):,}; LDD & coast {len(kl & kc):,}, "
    f"LDD & map {len(kl & km):,}")
# coast-rule cells that are NOT LDD outlets: where does their water go? (drains into another land cell)
not_out = [(a, b) for (a, b) in kc - kl]
qn = float(sum(scan.qmean[a - r0, b] for a, b in not_out))
say(f"   coast-rule cells that are not LDD outlets: {len(not_out):,} carrying {qn:,.0f} m3/s "
    f"(their water flows on to another land cell: counted twice by the coast rule)")

# ---------------------------------------------------------------- C
small = use & (q < 10)
say(f"C  outlets < 10 m3/s: LDD {int(small.sum()):,} cells {float(q[small].sum()):,.0f} m3/s; coast rule "
    f"(dups removed) {int(((co['mean_q'] < 10) & (dup < 0)).sum()):,} cells "
    f"{float(co['mean_q'][(co['mean_q'] < 10) & (dup < 0)].sum()):,.0f}; map {int(((qmap > 0) & (qmap < 10)).sum()):,} "
    f"cells {float(qmap[(qmap > 0) & (qmap < 10)].sum()):,.0f}")
for lim in (1, 10, 100, 1000):
    s = use & (q >= lim)
    say(f"   LDD outlets >= {lim:>4} m3/s: {int(s.sum()):>7,} carrying {100 * float(q[s].sum()) / q_ldd:5.1f} %")

# ---------------------------------------------------------------- D
named = [(h["name"], float(h["lon"]), float(h["lat"])) for h in csv.DictReader(open(HAND))]
named += [("Indigirka", 150.675, 71.425), ("James Bay river", -78.925, 51.225), ("Alsek", -138.575, 59.175),
          ("Lule (Lulealven)", 22.025, 65.575), ("Yenisei", 83.325, 70.975), ("Lena delta", 129.075, 72.025),
          ("Kolyma", 161.725, 69.475), ("Yukon", -164.625, 63.025), ("Mackenzie", -136.125, 68.875),
          ("Olfusa", -21.225, 63.875), ("Pur", 77.725, 67.575)]
ul, ut = lo["lon"][use], lo["lat"][use]
uq, uk, us = q[use], lo["kind"][use], lo["sea_km"][use]
say("D  named rivers: nearest LDD outlet (use=1) and its 2015 mean discharge")
for name, x, y in named:
    d = gc_km(x, y, ul, ut)
    near = np.flatnonzero(d <= 15)
    if near.size == 0:
        say(f"   {name:<18} NO LDD outlet within 15 km (nearest {d.min():.1f} km)")
        continue
    k = near[np.argmax(uq[near])]
    say(f"   {name:<18} {uk[k]:<8} at {ul[k]:9.3f} {ut[k]:7.3f} ({d[k]:4.1f} km), Q {uq[k]:9,.1f} m3/s, "
        f"{us[k]:5.1f} km from sea")

# ---------------------------------------------------------------- E
for kind, n in (("near_sea", 25), ("inland", 12)):
    s = np.flatnonzero(lo["kind"] == kind)
    s = s[np.argsort(-q[s])][:n]
    say(f"E  largest {kind} pits:")
    for k in s:
        say(f"   {lo['lon'][k]:9.3f} {lo['lat'][k]:7.3f} Q {q[k]:9,.1f} m3/s, {lo['sea_km'][k]:6.1f} km from sea")
with open(os.path.join(OUT, "v8_ldd_outlets_2015_40N.csv"), "w", newline="") as fh:
    w = csv.writer(fh)
    w.writerow(["lon", "lat", "row", "col", "kind", "sea_km", "use", "mean_q_2015"])
    for k in range(lo["lon"].size):
        w.writerow([f"{lo['lon'][k]:.3f}", f"{lo['lat'][k]:.3f}", int(lo["row"][k]), int(lo["col"][k]),
                    lo["kind"][k], f"{lo['sea_km'][k]:.1f}", int(lo["use"][k]), f"{q[k]:.4g}"])

# ---------------------------------------------------------------- F
grid = ModelGrid.from_netcdf(GRID, mask="mask", verbose=False)
mapper = Mapper(grid, sigma_km=18, max_snap_km=95, exclude_outside=True)
sn = mapper.snap(ul, ut)
sel = np.flatnonzero((sn.status == 0) | (sn.snap_km <= 3 * mapper.max_snap_km))
s = glofas.sources_from_raw(RAW, Y, ul[sel], ut[sel], kind=uk[sel])
d = mapper.map_sources(s)
d.report(max_list=6)
tl = np.array([float((d.runoff_points(k) * d.point_area).sum()) for k in range(s.nt)])
P = np.memmap(PROD, dtype=">f4", mode="r").reshape(-1, *grid.shape)
tp = np.array([float((np.asarray(P[k], float) * grid.area).sum()) for k in range(P.shape[0])])
say(f"F  WestAO 2015: LDD outlets {tl.mean():,.0f} m3/s vs production {tp.mean():,.0f} "
    f"({100 * (tl.mean() / tp.mean() - 1):+.1f} %; coast rule + hand list was 54,393 = +10.6 %); "
    f"daily corr {np.corrcoef(tl, tp)[0, 1]:.5f}")
mean_new = np.zeros(grid.size)
for k in range(s.nt):
    mean_new[d.points] += d.runoff_points(k)
mean_new = (mean_new / s.nt).reshape(grid.shape)
mean_prod = np.zeros(grid.shape)
for k in range(P.shape[0]):
    mean_prod += np.asarray(P[k], float)
mean_prod /= P.shape[0]
dq = (mean_new - mean_prod) * grid.area
lon180 = np.where(grid.lon > 180, grid.lon - 360, grid.lon)
keys = np.stack([np.floor(lon180).ravel(), np.floor(grid.lat).ravel()], axis=1)
ub, inv = np.unique(keys, axis=0, return_inverse=True)
sd = np.bincount(inv.ravel(), weights=dq.ravel())
sp = np.bincount(inv.ravel(), weights=(mean_prod * grid.area).ravel())
for t in np.argsort(-np.abs(sd))[:12]:
    say(f"   1-deg box lon {int(ub[t, 0]):5d} lat {int(ub[t, 1]):3d}: production {sp[t]:9,.1f}  LDD - production "
        f"{sd[t]:+9,.1f} m3/s")
say(f"   sum of positive box differences {sd[sd > 0].sum():,.0f}, negative {sd[sd < 0].sum():,.0f} m3/s")
say("done")
