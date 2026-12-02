#!/usr/bin/env python3
"""V10 (discharge2grid validation, 2026-12-01). How much river water the plain drainage-map method misses (METHODS V10). Runs anywhere: python3 validate_v10_missed_water.py

Plain method = every drainage-map end cell north of 44 N + the production snap (95 km, outside-domain test),
NO delivery points. An end cell farther than 95 km from model water is dropped ('too far'). Some of those
drain into the grid's water through a fjord, bay or lake the grid does not resolve: that water is MISSED.
The rest drain into seas the grid does not have and are correctly dropped. The split is by hand-checked
region boxes (maps of 2026-12-01: Baker Lake, Portland Canal, Khroma, Bathurst Inlet, Sognefjord, Bute/Toba,
Koryak isthmus, the 180 E line). Input: v10_ldd_outlets_44N.csv.gz (2015 means from the real
raw file, V8; each grid's production snap: kept / too_far / outside / off_band). Output: validate_v10.log."""
import csv
import gzip
import os

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
R = list(csv.DictReader(gzip.open(os.path.join(HERE, "v10_ldd_outlets_44N.csv.gz"), "rt")))
lon = np.array([float(r["lon"]) for r in R])
lat = np.array([float(r["lat"]) for r in R])
q = np.array([float(r["q2015"]) for r in R])


def box(x0, x1, y0, y1):
    return (lon >= x0) & (lon <= x1) & (lat >= y0) & (lat <= y1)


dateline = box(178, 180, 66, 68) | box(-180, -178, 66, 68)    # channels cut by the map edge at 180 E
INSIDE = {   # too-far end cells that drain INTO the grid's water
    "panAO": [("Baker Lake (Thelon, Kazan) -> Chesterfield Inlet", box(-96, -92, 62, 66)),
              ("inner Sognefjord + 2 other fjord heads", box(6, 8, 60, 62)),
              ("Khroma (Khroma Bay)", box(144, 146, 70, 72)),
              ("Kangerlussuaq fjord, W Greenland", box(-52, -50, 66, 68)),
              ("head of Bathurst Inlet", box(-108, -106, 66, 68)),
              ("dateline pits, Chukotka (GloFAS artefact)", dateline),
              ("Kuskokwim Bay creek", box(-162, -160, 58, 60))],
    "westAO": [("Portland Canal + Observatory Inlet", box(-130.3, -129.3, 55.3, 56.2)),
               ("dateline pits, Chukotka (GloFAS artefact)", dateline)]}
ELSE = {     # too-far end cells that drain into seas the grid does not have
    "panAO": [("Oslofjord / Skagerrak", box(8, 12, 58, 60)), ("Bristol Bay", box(-160, -156, 56, 60)),
              ("Sea of Okhotsk, Kamchatka", box(156, 167, 56, 64)),
              ("Labrador south of the edge", box(-64, -60, 56, 58)),
              ("east Hudson Bay south of the edge", box(-78, -76, 56, 60))],
    "westAO": [("Strait of Georgia inlets (Bute, Toba, Jervis, Howe), Juan de Fuca", box(-126, -122, 48, 52)),
               ("East Siberian Sea west of the edge", box(170, 172, 68, 70))]}
SUB = {"panAO": ("Hudson Bay coast in pan_AO (lon -96..-76, lat 57..66)", box(-96, -76, 57, 66)),
       "westAO": ("SE Alaska / north BC coast (lon -136..-129, lat 54..59)", box(-136, -129, 54, 59))}
PROD = {"panAO": 144595.0, "westAO": 49200.0}          # production 2015 (V9, V8)
for g in ("panAO", "westAO"):
    st = np.array([r[g] for r in R])
    km = np.array([float(r[g + "_km"]) for r in R])
    kept, out = st == "kept", st == "outside"
    far = (st == "too_far") & (km <= 285)
    miss = [(n, q[far & m].sum(), int((far & m & (q > 0)).sum())) for n, m in INSIDE[g]]
    tot = sum(v for _, v, _ in miss)
    region = q[kept].sum() + tot
    print(f"=== {g} (2015 means, m3/s)")
    print(f"  kept by drainage map + snap {q[kept].sum():10,.0f}  ({100 * q[kept].sum() / region:6.2f} % of the region's river water)")
    for n, v, c in miss:
        print(f"  MISSED {n:<52} {v:8,.1f}  ({100 * v / region:5.2f} %)  {c} end cells")
    print(f"  MISSED total {tot:,.1f} ({100 * tot / region:.2f} %); region total {region:,.0f}; "
          f"production today {PROD[g]:,.0f} ({100 * PROD[g] / region:.1f} %)")
    used = np.zeros(len(R), bool)
    for _, m in INSIDE[g]:
        used |= m
    rest = far & ~used
    print(f"  dropped, drains into seas the grid does not have: too far {q[rest].sum():,.0f} + outside the grid {q[out].sum():,.0f}")
    acc = np.zeros(len(R), bool)
    for n, m in ELSE[g]:
        print(f"      {n:<62} {q[rest & m].sum():8,.1f}")
        acc |= m
    print(f"      {'other (small)':<62} {q[rest & ~acc].sum():8,.1f}")
    sn, sm = SUB[g]
    ms = sum(q[far & m & sm].sum() for _, m in INSIDE[g])
    print(f"  sub-region {sn}: kept {q[kept & sm].sum():,.0f}, missed {ms:,.1f} "
          f"({100 * ms / (q[kept & sm].sum() + ms):.1f} % of that coast's river water)")
