#!/usr/bin/env python3
"""V9 (2026-12-01, run locally while Pleiades was down): pan_AO 2015 production freshwater vs the water that
GloFAS's own drainage map (ldd_repaired.nc) routes to outlets that reach the pan_AO grid, with the production
snap settings (sigma 18 km, snap 95 km, outside-domain test). The mapping conserves water exactly, so the
domain total is the sum of the kept sources; no spreading operator is built. Regional differences are
compared in 10 x 5 degree boxes: production by model-cell position, drainage-map sources by the model cell
they are snapped to."""
import csv
import os
import sys
import time

import numpy as np

WORK = os.environ.get("WORK", "$WORK")
PKG = f"{WORK}/pkg_src/discharge2grid"
sys.path.insert(0, PKG)
from discharge2grid import ModelGrid, Mapper  # noqa
from discharge2grid.geometry import gc_km  # noqa
from discharge2grid.readers import glofas  # noqa

PROJECT = "$PROJECT"
LDD = f"{PROJECT}/data/glofas_static/ldd_repaired.nc"
RAW = f"{WORK}/v9_data/glofas_original_2015.nc"
GRID = f"{WORK}/v9_data/pan_AO_grid.nc"
PROD = f"{WORK}/v9_data/GloFas_pan_AO_2015"
HAND = f"{PKG}/examples/glofas_extra_rivers_arctic_alaska.csv"
OUT = f"{PROJECT}/logs/d2g_validation"
T0 = time.time()


def say(*a):
    print(f"[{time.time() - T0:6.0f} s]", *a, flush=True)


grid = ModelGrid.from_netcdf(GRID, lon="XC", lat="YC", area="rA", mask="maskC", verbose=False)
say(grid.summary())
mapper = Mapper(grid, sigma_km=18, max_snap_km=95, exclude_outside=True)
say(f"domain tolerance {mapper.domain_tol_km:.5f} km (production 6.19765)")
lat_lo = float(grid.lat.min()) - 3.0

# ------------------------------------------------ drainage-map outlets and their 2015 discharge
lo = glofas.outlets_from_ldd(LDD, lat_range=(lat_lo, 90.0), max_sea_km=250.0)
scan = glofas.scan_raw(RAW, lat_range=(lat_lo, 90.0), verbose=False)
q = scan.qmean[lo["row"] - scan.rows[0], lo["col"]]
use = lo["use"] == 1
sn = mapper.snap(lo["lon"], lo["lat"])
kept = sn.kept & use
q_kept = float(q[kept].sum())
by_kind = {k: float(q[kept & (lo["kind"] == k)].sum()) for k in ("mouth", "near_sea")}
say(f"drainage-map outlets kept by the pan_AO snap: {int(kept.sum()):,} carrying {q_kept:,.0f} m3/s "
    f"(mouths {by_kind['mouth']:,.0f}, near-sea pits {by_kind['near_sea']:,.0f}); too far "
    f"{float(q[use & (sn.status == 1) & (sn.snap_km <= 285)].sum()):,.0f}, outside the domain "
    f"{float(q[use & (sn.status == 2)].sum()):,.0f} (within 285 km)")

# ------------------------------------------------ production 2015
ncell = grid.size
nrec = os.path.getsize(PROD) // (4 * ncell)
P = np.memmap(PROD, dtype=">f4", mode="r", shape=(nrec, *grid.shape))
mean_prod = np.zeros(grid.shape)
daily = np.zeros(nrec)
for k in range(nrec):
    r = np.asarray(P[k], dtype=np.float64)
    mean_prod += r
    daily[k] = float((r * grid.area).sum())
mean_prod /= nrec
q_prod = float(daily.mean())
say(f"production 2015 ({nrec} days): {q_prod:,.0f} m3/s; drainage map {q_kept:,.0f} "
    f"({100 * (q_kept / q_prod - 1):+.1f} % vs production; production is {100 * (1 - q_prod / q_kept):.1f} % below)")

# ------------------------------------------------ near-sea pits and our 14-river hand list
hand = [h for h in csv.DictReader(open(HAND)) if "pan_AO" in h["domains"]]
hl = np.array([float(h["lon"]) for h in hand])
ht = np.array([float(h["lat"]) for h in hand])
ns = kept & (lo["kind"] == "near_sea")
d_hand = np.array([np.min(gc_km(x, y, hl, ht)) for x, y in zip(lo["lon"][ns], lo["lat"][ns])])
nsi = np.flatnonzero(ns)
in_hand = nsi[d_hand <= 15]
not_hand = nsi[d_hand > 15]
say(f"near-sea pits kept: {nsi.size:,} carrying {float(q[nsi].sum()):,.0f} m3/s; at our {len(hand)} hand-list "
    f"rivers {float(q[in_hand].sum()):,.0f}; NOT in the hand list {float(q[not_hand].sum()):,.0f} "
    f"({int((q[not_hand] >= 100).sum())} pits >= 100 m3/s carrying {float(q[not_hand][q[not_hand] >= 100].sum()):,.0f})")
top = not_hand[np.argsort(-q[not_hand])][:20]
for k in top:
    say(f"   {lo['lon'][k]:9.3f} {lo['lat'][k]:7.3f} Q {q[k]:8,.1f} m3/s, {lo['sea_km'][k]:5.1f} km from the sea")

# ------------------------------------------------ regional boxes (10 x 5 degrees)
def box(lon, lat):
    lon = np.where(lon > 180, lon - 360, lon)
    return (np.floor(lon / 10) * 10).astype(int), (np.floor(lat / 5) * 5).astype(int)


bp = {}
bx, by = box(grid.lon.ravel(), grid.lat.ravel())
w = (mean_prod * grid.area).ravel()
nz = np.flatnonzero(w > 0)
for a, b, v in zip(bx[nz], by[nz], w[nz]):
    bp[(a, b)] = bp.get((a, b), 0.0) + v
dlon = grid.wet_lon()[sn.dest[kept]]
dlat = grid.wet_lat()[sn.dest[kept]]
ax, ay = box(dlon, dlat)
bl = {}
for a, b, v in zip(ax, ay, q[kept]):
    bl[(a, b)] = bl.get((a, b), 0.0) + v
keys = sorted(set(bp) | set(bl), key=lambda k: -abs(bl.get(k, 0.0) - bp.get(k, 0.0)))
rows = []
say("largest differences by 10 x 5 degree box (drainage map - production, m3/s):")
for k in keys[:20]:
    p_, l_ = bp.get(k, 0.0), bl.get(k, 0.0)
    rows.append(dict(lon0=k[0], lat0=k[1], production=f"{p_:.0f}", drainage_map=f"{l_:.0f}", diff=f"{l_ - p_:.0f}"))
    say(f"   lon {k[0]:5d}..{k[0] + 10:<5d} lat {k[1]:3d}..{k[1] + 5:<3d}: production {p_:9,.0f}  drainage map "
        f"{l_:9,.0f}  diff {l_ - p_:+9,.0f}")
pos = sum(max(bl.get(k, 0) - bp.get(k, 0), 0) for k in keys)
neg = sum(min(bl.get(k, 0) - bp.get(k, 0), 0) for k in keys)
say(f"sum of positive box differences {pos:,.0f}, negative {neg:,.0f} m3/s")
with open(os.path.join(OUT, "v9_panAO_boxes.csv"), "w", newline="") as fh:
    wr = csv.DictWriter(fh, fieldnames=list(rows[0]))
    wr.writeheader()
    wr.writerows(rows)
say("done")
