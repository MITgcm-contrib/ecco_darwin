#!/usr/bin/env python3
"""Inputs for wetdry_shelfice, 3-D variant (code_3d, input_3d): a marine
ice sheet whose grounding line lies at an angle to the grid and retreats
as the grounded ice thins.

Grid 40 x 100 x 40, dx = dy = 1 km, dz = 20 m (800 m). Land walls along
x = 0 and x = 39 km and along the north row. From south to north: open
ocean (y < 10 km), a floating ice shelf, and grounded ice on a bed that
rises inland (6 m per km in y) and across (2 m per km in x). The initial
grounding line runs from y = 45 km (west) to y = 55 km (east), so faces
open in both x and y as it retreats.

As in the 2-D case (see ../input/gendata.py): grounded ice sits on the
film; its margin above flotation grows 0.2 % per km inland of the
grounding line; the grounded ice within 30 km of the grounding line thins
by THIN m per day. The rest top Ro_surf is raised to at least GAP above
the higher of the neighboring beds (REST=lift), and the initial eta puts
the ice base where it belongs (ice base = Ro_surf + eta).

Usage:  python3 gendata.py [OUTDIR]     (default: this directory)
"""
import os
import sys

import numpy as np

NX, NY, NR = 40, 100, 40
RHO0, RHOI = 1030.0, 917.0
GAP = float(os.environ.get('GAP', 10.0))
REST = os.environ.get('REST', 'lift')
FILM = 0.05
Y_ICE = 10.0
THIN = 15.0
TILT = float(os.environ.get('TILT', 1.0))   # 0: grounding line along x

xc = np.arange(NX) + 0.5                       # km
yc = np.arange(NY) + 0.5
X, Y = np.meshgrid(xc, yc)                     # (NY, NX)
zb = -790.0 + 6.0 * Y + 2.0 * TILT * (X - 20.0)
land = (X < 1) | (X > NX - 1) | (Y > NY - 1)
zb[land] = 0.0
hf = -RHO0 * zb / RHOI

y_gl = 50.0 + 0.25 * TILT * (X - 20.0)                         # initial grounding line (km)
ice = (Y >= Y_ICE) & ~land
gnd = ice & (Y >= y_gl)
flt = ice & ~gnd

hi = np.zeros((NY, NX))
hi[gnd] = hf[gnd] * (1.0 + 0.002 * (Y[gnd] - y_gl[gnd]))
lin = 200.0 + (Y - Y_ICE) * 8.0                # thickens inland
hi[flt] = np.minimum(lin[flt], 0.95 * hf[flt])

mass = RHOI * hi
draft = -RHOI * hi / RHO0
base = np.where(gnd, zb + FILM, np.where(flt, draft, 0.0))
rshelf = np.where(flt, draft, 0.0)
rshelf[gnd] = zb[gnd] + GAP
if REST == 'lift':
    zbn = zb.copy()
    for sh, ax in ((1, 0), (-1, 0), (1, 1), (-1, 1)):
        zbn = np.maximum(zbn, np.where(np.roll(land, sh, ax), -1e9,
                                       np.roll(zb, sh, ax)))
    rshelf[ice] = np.maximum(rshelf[ice], zbn[ice] + GAP)
rshelf[land] = 0.0
eta = np.where(ice, base - rshelf, 0.0)

dmdt = np.where(gnd & (Y < y_gl + 30.0), -RHOI * THIN / 86400.0, 0.0)

wcol = np.where(flt, draft - zb, np.nan)
assert np.nanmin(wcol) > 15.0, np.nanmin(wcol)
assert (hi[gnd] * RHOI > -zb[gnd] * RHO0).all()

if __name__ == '__main__':
    out = sys.argv[1] if len(sys.argv) > 1 else \
        os.path.dirname(os.path.abspath(__file__))

    def w(name, a):                            # readBinaryPrec=64
        a.astype('>f8').tofile(os.path.join(out, name))

    w('bathy.bin', zb)
    w('shelficeTopo.bin', rshelf)
    w('shelficeMass.bin', mass)
    w('shelfice_dMdt.bin', dmdt)
    w('eta.bin', eta)
    if os.environ.get('STRAT', '0') == '1':
        # as in ../input/gendata.py: T/S from the actual depth of each
        # r* cell center (-1.9 C, 34.4 above 200 m; +1 C, 34.7 at 700 m)
        DZ = 20.0
        rF = -DZ * np.arange(NR + 1)
        rsurf = np.where(rshelf < 0, rshelf, 0.0)
        top = np.minimum(rF[:-1, None, None], rsurf)
        bot = np.maximum(rF[1:, None, None], zb)
        zr = 0.5 * (top + bot)
        H = np.maximum(rsurf - zb, 1e-6)
        z = zr + eta * (zr - zb) / H
        f = np.clip((-z - 200.0) / 500.0, 0.0, 1.0)
        w('theta.bin', -1.9 + 2.9 * f)
        w('salt.bin', 34.4 + 0.3 * f)
    after = gnd & ((hi - np.where(dmdt < 0, THIN, 0)) * RHOI < -zb * RHO0)
    print(f'floating water column {np.nanmin(wcol):.0f}-'
          f'{np.nanmax(wcol):.0f} m; {int(gnd.sum())} grounded columns; '
          f'{int(after.sum())} below flotation after 1 day')
