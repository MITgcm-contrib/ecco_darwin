#!/usr/bin/env python3
"""Inputs for wetdry_shelfice, variant input.pool: a pool of ocean trapped
under the ice behind a grounded ridge, at a head DP (m) different from the
open ocean. Thinning the ridge ice opens the connection (the "dam burst" of
Goldberg et al. 2018, Fig. 5).

Same grid as input (1 x 100 x 40, dy = 1 km, dz = 20 m). South to north:
  0-10 km   open ocean, bed -700 m
  10-50 km  floating shelf, draft -250 m, bed -700 m
  50-60 km  grounded ridge, bed -300 m, on the film, head DP+ + MARGIN
  60-80 km  trapped pool, ice base -150 m, bed -600 m, head DP
  80-99 km  grounded ice, bed -200 m, head 500 m (never opens)
  99-100 km land
The ridge ice thins by RATE m/day. Heads: Ro_surf + eta + M/rho0.

Usage:  DP=10 python3 gendata_pool.py [OUTDIR]
"""
import os
import sys

import numpy as np

NY = 100
RHO0, RHOI = 1030.0, 917.0
FILM, GAP = 0.05, 10.0
MARGIN = 1.0
RATE = 5.0
DP = float(os.environ.get('DP', 10.0))

yc = np.arange(NY) + 0.5
oc = yc < 10
sh = (yc >= 10) & (yc < 50)
rg = (yc >= 50) & (yc < 60)
pl = (yc >= 60) & (yc < 80)
ig = (yc >= 80) & (yc < 99)

zb = np.select([oc | sh, rg, pl, ig], [-700.0, -300.0, -600.0, -200.0], 0.0)
base = np.select([sh, rg, pl, ig], [-250.0, -300.0 + FILM, -150.0, -200.0 + FILM], 0.0)
head = np.select([sh, rg, pl, ig], [0.0, max(DP, 0.0) + MARGIN, DP, 500.0], 0.0)
mass = np.where(sh | rg | pl | ig, RHO0 * (head - base), 0.0)
rshelf = np.select([sh, rg, pl, ig], [-250.0, -290.0, -150.0, -190.0], 0.0)
eta = np.where(sh | rg | pl | ig, base - rshelf, 0.0)
dmdt = np.where(rg, -RHOI * RATE / 86400.0, 0.0)

out = sys.argv[1] if len(sys.argv) > 1 else '.'
for name, a in [('bathy.bin', zb), ('shelficeTopo.bin', rshelf),
                ('shelficeMass.bin', mass), ('shelfice_dMdt.bin', dmdt),
                ('eta.bin', eta)]:
    a.reshape(NY, 1).astype('>f8').tofile(os.path.join(out, name))
print(f'DP={DP:+.0f}: ridge head {head[rg][0]:.1f} m, pool ice {mass[pl][0]/RHOI:.0f} m, '
      f'ridge opens after about {MARGIN*RHO0/RHOI/RATE*RHOI/RHO0:.2f} d')
