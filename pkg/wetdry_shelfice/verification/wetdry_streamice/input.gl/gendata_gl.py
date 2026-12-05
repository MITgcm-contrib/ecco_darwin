#!/usr/bin/env python3
"""Inputs for wetdry_streamice, variant input.gl: the Goldberg et al.
(2018) channel with a bed that grounds the ice in the south, so that
STREAMICE moves a grounding line (driven by an imposed surface thinning
of the grounded ice, THIN m/day, in adot_gl.bin) and pkg/wetdry floods and drains the
columns under it.

The ice thickness is the original h0.bin (600 m at the south wall to
390 m at the ice front, y = 100 km). The bed is set from it:
- south of J_GL (30 km), the ice is grounded with a height above
  flotation that grows by HAF_GRAD per km inland (0 at the grounding
  line), so a little thinning moves the grounding line;
- north of J_GL, the bed drops by DROP m per km to the original -900 m.
STREAMICE (STREAMICEtopogFile) and the ocean (bathyFile) read the same
bed file.

Ocean under grounded ice: the film of pkg/wetdry, with a rest top
(R_shelfIce) at least GAP above the higher neighboring bed and the
initial eta putting the ice base on the film. Under floating ice:
R_shelfIce = draft = -rhoI H / rho0 (rho0 = rhoConst = 1028, the same
density STREAMICE uses for flotation), eta = 0.

Usage:  python3 gendata_gl.py [INDIR] [OUTDIR]   (default: ../input, .)
"""
import os
import sys

import numpy as np

NY, NX, NR = 200, 3, 90
RHO0, RHOI = 1028.0, 917.0
J_GL = 30
HAF_GRAD = 0.05       # m per km (one row is ~0.87 km)
DROP = 40.0           # m per row north of the grounding line
GAP = 10.0
THIN = 0.2            # imposed surface thinning of grounded ice (m/day)
FILM = 0.05

src = sys.argv[1] if len(sys.argv) > 1 else os.path.join(
    os.path.dirname(os.path.abspath(__file__)), '..', 'input')
out = sys.argv[2] if len(sys.argv) > 2 else os.path.dirname(
    os.path.abspath(__file__))

rd = lambda f: np.fromfile(os.path.join(src, f), '>f8').reshape(NY, NX)
H = rd('h0.bin')
zb0 = rd('bathy.box')
wall = zb0 >= 0                         # south wall row (j = 0)
ice = (H > 0) & ~wall
j = np.arange(NY)[:, None] * np.ones((1, NX))

zb = zb0.copy()
haf = HAF_GRAD * 0.87 * np.maximum(J_GL - j, 0.0)
gnd = ice & (j < J_GL)
zb[gnd] = -(H[gnd] - haf[gnd]) * RHOI / RHO0          # grounded, HAF >= 0
zgl = -(H[J_GL] * RHOI / RHO0)[None, :] * np.ones((NY, 1))  # GL-row draft
north = ~wall & (j >= J_GL)
zb[north] = np.maximum(zb0[north],
                       zgl[north] - 5.0 - DROP * (j[north] - J_GL))
assert (zb[ice & (j >= J_GL)] < -H[ice & (j >= J_GL)] * RHOI / RHO0).all()

draft = np.where(ice, -RHOI * H / RHO0, 0.0)
gnd = ice & (H * RHOI >= -zb * RHO0)
flt = ice & ~gnd
base = np.where(gnd, zb + FILM, draft)

rshelf = np.where(ice, draft, 0.0)
rshelf[gnd] = zb[gnd] + GAP
zbn = zb.copy()
for sh in (1, -1):                       # neighbors in y (x is periodic)
    nb = np.roll(zb, sh, 0)
    nb[np.roll(wall, sh, 0)] = -1e9
    zbn = np.maximum(zbn, nb)
rshelf[ice] = np.maximum(rshelf[ice], zbn[ice] + GAP)
rshelf[ice] = np.minimum(rshelf[ice], -1.0)
eta = np.where(ice, base - rshelf, 0.0)

def w(name, a):
    a.astype('>f8').tofile(os.path.join(out, name))

w('bathy_gl.bin', zb)
w('shelftopo_gl.bin', rshelf)
w('shelficemass_gl.bin', np.where(ice, RHOI * H, 0.0))
w('eta_gl.bin', eta)
# STREAMICE surface mass balance (m/yr): thinning of the grounded ice
w('adot_gl.bin', np.where(gnd, -THIN * 365.0, 0.0))
i = 1
print(f'grounded rows {int(gnd[:, i].sum())} (j = 1..{J_GL - 1}); bed at the '
      f'GL {zb[J_GL - 1, i]:.0f} m, at j = 1 {zb[1, i]:.0f} m; floating water '
      f'column at j = {J_GL}: {draft[J_GL, i] - zb[J_GL, i]:.1f} m; HAF at '
      f'j = 1: {haf[1, i]:.2f} m')
