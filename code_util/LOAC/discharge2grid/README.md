# discharge2grid

Put river discharge from any dataset onto any ocean-model grid. It works on regional MITgcm
grids, ECCO LLC grids and any curvilinear grid, and it conserves volume exactly. It can also
put river water temperature on the same cells (flux-weighted, conserving heat). It handles
freshwater and temperature only, not biogeochemistry.

This is the regridding we use to make the river forcing for two MITgcm/DARWIN set-ups
downscaled from ECCO-Darwin: pan_AO (pan-Arctic) and WestAO (Bering, Gulf of Alaska, Beaufort).
It is cleaned up so it can be shared, and split into two parts:

```
dataset reader  ->  SourceSet  ->  Mapper (snap + Gaussian footprint)  ->  writers
(GloFAS, tables,    n rivers,       grid-agnostic, volume-conserving       MITgcm binary
 gridded fields)    Q(t) in m3/s                                           sparse netCDF
```

Readers know about one dataset and nothing about the grid. The mapper knows about the grid
and nothing about the dataset. To support a new discharge product, write one function that
returns a `SourceSet` (see [docs/INSTRUCTIONS.md](docs/INSTRUCTIONS.md), step 4).

## Install and test

```bash
pip install -e .                 # numpy, scipy, netCDF4 (MITgcmutils only for MDS grids)
# or no install at all: export PYTHONPATH=/path/to/discharge2grid
python tests/test_mapping.py     # or: pytest tests/
python tests/test_glofas.py
python tests/test_readers_checks.py
python tests/test_ldd.py
python tests/test_temperature.py
python examples/demo_synthetic.py   # 10-second end-to-end demo on a toy grid
```

## Quick start

### Python

```python
from discharge2grid import ModelGrid, Mapper, write_mitgcm_runoff, write_sparse_netcdf
from discharge2grid.readers import glofas, points

grid = ModelGrid.from_netcdf("WestAO_grid.nc", mask="mask")       # any shape, incl. (tile, j, i)
src  = points.from_csv("rivers.csv", "discharge.csv")              # or a GloFAS / gridded reader
d    = Mapper(grid, sigma_km=18, max_snap_km=95, exclude_outside=True).map_sources(src)
d.report()                                   # what was kept, dropped, how far it was moved
write_mitgcm_runoff("runoff_WestAO_2015", d)       # dense >f4 records, m s-1
write_sparse_netcdf("WestAO_runoff_2015.nc", d)    # only the cells that receive water

# river temperature (optional): sample a gridded product at the sources, before mapping
from discharge2grid.readers import temperature
clim = temperature.TemperatureClimatology.load("wattmp_clim.npz")   # built once, see INSTRUCTIONS 3b
src  = temperature.add_temperature(src, clim)
# then map as above; d.temperature_points(k) / write_mitgcm_temperature(path, d)
```

### Command line (GloFAS)

```bash
# 1. find outlets once. Preferred: from the GloFAS drainage map (one exact outlet per river;
#    ldd_repaired.nc from the JRC LISFLOOD static maps, see INSTRUCTIONS step 2)
python -m discharge2grid outlets --ldd ldd_repaired.nc --lat-range 40 90 --out outlets.csv
#    without the drainage map: coast rule from several years of raw GloFAS (along-coast
#    duplicates are removed by default), plus dead-end candidates to check by hand
python -m discharge2grid outlets --raw 'glofas_original_{year}.nc' --years 1990,2005,2015 \
    --lat-range 40 90 --out outlets.csv --dead-ends dead_end_candidates.csv

# 2. map them, year by year (--extra: only with the coast rule, the dead ends you triaged;
#    examples/glofas_extra_rivers_arctic_alaska.csv is our list, not complete for this path)
python -m discharge2grid run --grid grid.nc --source glofas-raw \
    --raw 'glofas_original_{year}.nc' --outlets outlets.csv \
    --extra my_dead_ends.csv --years 1992-2025 \
    --sigma-km 18 --max-snap-km 95 --exclude-outside-domain \
    --tag MYGRID --mitgcm-dir out_bin --sparse-dir out_nc --tables-dir out_tables

#    + river temperature: build a climatology once, then add --temp-clim to `run`
python -m discharge2grid temp-clim --bin 'wattmp*.bin' --lat-range 35 90 --out wattmp_clim.npz

# 3. check that no river drops out in some years
python -m discharge2grid dropouts --tables 'out_tables/sources_MYGRID_*.csv'
```

## Outputs

- **MITgcm binary**: `<prefix><tag>_<year>`, big-endian float32 records of the grid's shape,
  runoff in m s⁻¹. For EXF, set `runoff_interpMethod = 0` and use yearly files. For an LLC
  model, read the grid from the model's own MDS output (`--grid-mds`). Records are written in
  the shape the grid was read in, so a binary built from a tiled `(tile, j, i)` netCDF is in
  tile order, which is not MITgcm's compact LLC layout.
- **Sparse netCDF**: `runoff(time, point)` (m s⁻¹) on the cells that ever receive water, plus
  `point_index` (flat index into the grid) and one 0-based index per grid dimension (for
  example `tile, j, i`). It also stores the sources and the sparse operator
  `runoff = W · discharge` (`link_*`), so any value can be traced back to its rivers.
  On WestAO 2015 it holds 14 % of the cells: 137 MB with sources and operator, against
  854 MB dense (METHODS V4).
- **Temperature** (when the sources carry it): `runoff_temp_<tag>_<year>` in the same binary
  layout (°C, 0 where no water), and `temperature(time, point)` in the sparse file (NaN where
  no water). It is flux-weighted per cell, so the heat the rivers carry is conserved.

## Documentation

- [docs/METHODS.md](docs/METHODS.md): what the code does and why, GloFAS pitfalls (dead-end
  rivers, outlets that drop out in some years, duplicates), parameter choices, and validation.
- [docs/INSTRUCTIONS.md](docs/INSTRUCTIONS.md): step-by-step for a new grid and a new
  dataset, with ECCO/LLC notes.

## Status

Version 0.3.2 (December 2026): raw GloFAS records dated by the start of their day whichever way
the file labels them (most files label the END of the daily mean: the package was one day late
before), copied days in raw files reported, and two more real-data checks (V10: what the
drainage map misses on two grids; V11: the drainage map in a production script). 0.3.1 checked
the drainage-map outlets on real data (WestAO and pan_AO); 0.2.0 added river temperature.

- The mapping core reproduces our production runoff files bit for bit, on synthetic input
  and on the real 2015 GloFAS input for WestAO (METHODS, V1).
- The GloFAS raw-file outlet path is new in this package; real-data checks are in METHODS
  (V2–V11).
  - **Use the GloFAS drainage map** (`ldd_repaired.nc`, free from the JRC; INSTRUCTIONS
    step 2).
    - On real data it gives one outlet per river and finds every river we had checked by
      hand.
    - It shows that 31 % of the water at 40–90 N comes from rivers that stop a cell or two
      short of the sea.
  - Without it, the coast rule counts some rivers twice and misses those short rivers. With
    duplicates removed it is 24 % low at 40–90 N.
  - Our production input is 28 % below the drainage map at 40–90 N. In 2015 our forcing is
    below it by 19 % on WestAO (mostly small fjord-head rivers in BC / SE Alaska) and by
    9.4 % on pan_AO (Norway, Greenland, Baffin/Labrador).
  - The fixed outlet list keeps rivers that our production input dropped in some years.
  - Logs, tables and scripts of the real-data checks are in `validation/`.
- River temperature: the legacy path reproduces our production temperature files bit for
  bit (METHODS V7). The climatology builder repeats our production recipe.
- Biogeochemistry is part of our production pipeline but not of this package.
