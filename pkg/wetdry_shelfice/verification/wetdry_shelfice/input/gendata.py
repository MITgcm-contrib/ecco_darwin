#!/usr/bin/env python3
"""Inputs for wetdry_shelfice: a 2-D (y-z) marine ice sheet whose grounding
line retreats as the ice thins, with pkg/wetdry and pkg/shelfice in r*.

Grid 1 x 100 x 40, dy = 1 km, dz = 20 m (800 m). From south to north:
open ocean (y < 10 km), a floating ice shelf (10-50 km), grounded ice on a
bed that rises inland (50-99 km), and a land row at the north edge.

Grounded columns keep a thin film (wdMinDepth) under the ice, the same as
dry columns on tidal flats. Their rest top Ro_surf = R_shelfIce is set GAP
above the bed, and the initial eta = -GAP + FILM puts the ice base on the
film (the same trick as DATUM in wetdry_kelvin).

The ice is grounded above flotation by a margin that grows inland (0.2 %
per km). An imposed mass loss (SHELFICEMassDynTendFile) thins the ice by
THIN m per day over the grounded ice in 50-80 km (thinning
the floating shelf would lower sea level in this closed basin), so the ice inland of the grounding line
falls below flotation and should go afloat.

Usage:  python3 gendata.py [OUTDIR]     (default: this directory)
"""
import os
import sys

import numpy as np

NY, NR = 100, 40
DY = 1.0e3
DZ = 20.0
RHO0, RHOI = 1030.0, 917.0
GAP = float(os.environ.get('GAP', 10.0))  # rest column under grounded ice (m)
# REST: 'ice' = rest top at the ice base (grounded: bed + GAP);
#       'lift' = rest top raised to at least GAP above the higher of the
#       neighboring beds, so that adjacent columns always overlap at rest
REST = os.environ.get('REST', 'lift')
FILM = 0.05                     # = wdMinDepth
Y_ICE, Y_GL = 10.0, 50.0        # ice front, grounding line (km)
THIN = 15.0                     # thinning rate (m/day) over 50-80 km

yc = (np.arange(NY) + 0.5) * DY / 1e3         # km
zb = -790.0 + 6.0 * yc                        # bed (m), -787 .. -193
zb[-1] = 0.0                                  # land row
hf = -RHO0 * zb / RHOI                        # flotation thickness

ice = yc >= Y_ICE
gnd = (yc >= Y_GL) & (yc < yc[-1])
flt = ice & ~gnd & (yc < Y_GL)

hi = np.zeros(NY)
hi[gnd] = hf[gnd] * (1.0 + 0.002 * (yc[gnd] - Y_GL))
j_gl = np.argmax(gnd)                         # first grounded row
h_front, h_gl = 200.0, 0.95 * hf[j_gl - 1]
hi[flt] = h_front + (h_gl - h_front) * (yc[flt] - Y_ICE) / (Y_GL - Y_ICE)
hi[-1] = 0.0

mass = RHOI * hi
draft = -RHOI * hi / RHO0                     # floating ice base
base = np.where(gnd, zb + FILM, draft)        # actual ice base
rshelf = np.zeros(NY)
rshelf[flt] = draft[flt]
rshelf[gnd] = zb[gnd] + GAP
if REST == 'lift':
    zbn = np.maximum(zb, np.maximum(np.roll(zb, 1), np.roll(zb, -1)))
    rshelf[ice] = np.maximum(rshelf[ice], zbn[ice] + GAP)
    rshelf[-1] = 0.0
eta = np.where(ice, base - rshelf, 0.0)       # ice base = Ro_surf + eta
eta[-1] = 0.0

dmdt = np.where(gnd & (yc < 80.0),
                -RHOI * THIN / 86400.0, 0.0)  # kg/m^2/s

wcol = np.where(flt, draft - zb, np.nan)
assert np.nanmin(wcol) > 20.0, np.nanmin(wcol)
assert (hi[gnd] * RHOI > -zb[gnd] * RHO0).all()

if __name__ == '__main__':
    out = sys.argv[1] if len(sys.argv) > 1 else \
        os.path.dirname(os.path.abspath(__file__))

    def w(name, a):                           # readBinaryPrec=64, (Ny, Nx=1)
        a.reshape(NY, 1).astype('>f8').tofile(os.path.join(out, name))

    w('bathy.bin', zb)
    w('shelficeTopo.bin', rshelf)
    w('shelficeMass.bin', mass)
    w('shelfice_dMdt.bin', dmdt)
    w('eta.bin', eta)
    if os.environ.get('STRAT', '0') == '1':
        # stratified T/S as a function of the actual depth of each cell
        # center in r* (rest center of the wet part, stretched by eta)
        rF = -DZ * np.arange(NR + 1)
        top = np.minimum(rF[:-1, None], np.where(rshelf < 0, rshelf, 0.0))
        bot = np.maximum(rF[1:, None], zb)
        zr = 0.5 * (top + bot)
        rlow, rsurf = zb, np.where(rshelf < 0, rshelf, 0.0)
        H = np.maximum(rsurf - rlow, 1e-6)
        z = zr + eta * (zr - rlow) / H
        f = np.clip((-z - 200.0) / 500.0, 0.0, 1.0)
        th = -1.9 + 2.9 * f                     # -1.9 C above 200 m, +1 at 700 m
        sa = 34.4 + 0.3 * f
        th.reshape(NR, NY, 1).astype('>f8').tofile(os.path.join(out, 'theta.bin'))
        sa.reshape(NR, NY, 1).astype('>f8').tofile(os.path.join(out, 'salt.bin'))
    after = gnd & ((hi - np.where(dmdt < 0, THIN, 0)) * RHOI < -zb * RHO0)
    print(f'grounding line at {Y_GL} km; floating water column '
          f'{np.nanmin(wcol):.0f}-{np.nanmax(wcol):.0f} m; '
          f'after 1 day of thinning, {int(after.sum())} grounded rows are '
          f'below flotation (to {yc[after].max() if after.any() else 0:.1f} km)')
