import csv, os, sys
import numpy as np
W = "$WORK"
sys.path.insert(0, f"{W}/pkg_src/discharge2grid")
from discharge2grid import ModelGrid, Mapper
from discharge2grid.geometry import gc_km
from discharge2grid.readers import glofas
grid = ModelGrid.from_netcdf(f"{W}/v9_data/pan_AO_grid.nc", lon="XC", lat="YC", area="rA", mask="maskC", verbose=False)
m = Mapper(grid, sigma_km=18, max_snap_km=95, exclude_outside=True)
lo = glofas.outlets_from_ldd("$PROJECT/data/glofas_static/ldd_repaired.nc", lat_range=(43.8, 90.0))
scan = glofas.scan_raw(f"{W}/v9_data/glofas_original_2015.nc", lat_range=(43.8, 90.0), verbose=False)
q = scan.qmean[lo["row"] - scan.rows[0], lo["col"]]
use = lo["use"] == 1
sn = m.snap(lo["lon"], lo["lat"])
far = np.flatnonzero(use & (sn.status == 1) & (sn.snap_km <= 285))
far = far[np.argsort(-q[far])][:10]
print("largest drainage-map outlets dropped as too far (> 95 km from pan_AO water):")
for k in far:
    print(f"   {lo['lon'][k]:9.3f} {lo['lat'][k]:7.3f} {lo['kind'][k]:<8} Q {q[k]:8,.1f} m3/s, {sn.snap_km[k]:6.1f} km from water")
# production vs drainage map around the Yana and the west Hudson Bay coast
P = np.memmap(f"{W}/v9_data/GloFas_pan_AO_2015", dtype=">f4", mode="r").reshape(-1, *grid.shape)
mean = np.zeros(grid.shape)
for k in range(P.shape[0]):
    mean += np.asarray(P[k], float)
mean /= P.shape[0]
kept = sn.kept & use
dl, dt = grid.wet_lon()[sn.dest[kept]], grid.wet_lat()[sn.dest[kept]]
for name, x, y, rad in (("Yana mouth", 135.0, 71.5, 120), ("Lena delta east", 129.5, 72.0, 120),
                        ("Chesterfield Inlet", -90.7, 63.3, 120)):
    near_cells = gc_km(x, y, grid.lon, grid.lat) <= rad
    p = float((mean * grid.area)[near_cells].sum())
    l = float(q[kept][gc_km(x, y, dl, dt) <= rad].sum())
    print(f"{name:<20} within {rad} km: production {p:8,.0f} m3/s, drainage-map sources landing there {l:8,.0f}")
# the Yana: raw discharge at the hand-list read point vs the drainage-map pit
for nm, x, y in (("hand-list Yana read point", 135.375, 71.375), ("drainage-map Yana pit", 135.025, 71.425)):
    j = int(np.argmin(np.abs(scan.lat - y))); i = int(np.argmin(np.abs(scan.lon - x)))
    print(f"{nm:<28} {x:8.3f} {y:7.3f}: raw 2015 mean {scan.qmean[j, i]:8,.1f} m3/s, sea cell {bool(scan.ocean[j, i])}")
