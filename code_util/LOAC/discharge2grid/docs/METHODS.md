# Methods

discharge2grid turns river discharge (m³ s⁻¹ at points) into model runoff (m s⁻¹ on wet
cells), and optionally river water temperature into a flux-weighted temperature on the same
cells. Volume and heat are conserved exactly. The method grew out of the river forcing of two
MITgcm/DARWIN regional set-ups downscaled from ECCO-Darwin:
- **pan_AO**: pan-Arctic, curvilinear, 1–4 km cells.
- **WestAO**: Bering Sea, Gulf of Alaska and Beaufort; 860 × 680 cells of ~4 km, with wetting-drying.

Both use GloFAS v4 daily discharge for 1990–2026. This document explains each step, the
problems we hit with GloFAS, and how the package was checked.

## 1. Overview

```
dataset ──reader──> SourceSet ──Mapper.snap──> nearest wet cell ──Mapper.template──> footprint
 (GloFAS,           n points,                  (KD-tree on the       (Gaussian in km,
  tables,           Q(t) m3/s                   sphere; drop too      sum t·area = 1)
  fields)                                       far / outside)
                                   W (n_wet × n_source, sparse, m⁻²)
                                   runoff(t) = W · Q(t)   [m s⁻¹]
                                   temperature(t) = W · (Q T)(t) / W · Q(t)   [°C]
                                   └── writers: MITgcm binary (dense) | netCDF (receiving cells only)
```

The grid enters only through cell-centre coordinates, areas and the wet mask. The dataset
enters only through the SourceSet. W is built once per grid and source list, and reused
for every record and every year.

## 2. Sources: GloFAS, other products, temperature

### 2.1 What GloFAS provides

GloFAS v4 (`avg_dis`, m³ s⁻¹) is a daily field on a 0.05° grid from 89.975 N to 59.975 S.
It has a value on every land cell and NaN over the sea.
- The value of a cell is the flow leaving it, so along a river every cell carries roughly
  the river's discharge.
- Summing land cells therefore counts each river once per cell of its course. **Only
  outlets may be used**: the cells where a channel meets the sea.

**Dates.** Each record is the mean over one day, and record k is day k of the year. The files
label it in two ways (found on our 37 yearly files, V11):
- **End of the day** (most downloads): `valid_time` is 00 UTC of the NEXT day, so a 2015 file
  runs from 2015-01-02 to 2016-01-01 and a January–March 2026 file from 2026-01-02 to 2026-04-01.
- **Start of the day** (other downloads): 2015-01-01 to 2015-12-31.

`SourceSet.time` is the start of each record. Up to v0.3.1 `sources_from_raw` passed the file's
dates through, so for end-labelled files the package was one day late: the netCDF time axis and
the calendar day of the temperature climatology moved, the discharge did not, and
`--source glofas-runoff-map --extra` stopped on unequal time axes. Since v0.3.2 every record is
dated by the start of its day (`raw_days`, `--time-label auto`): day k or day k + 1 of the file's
year is accepted, anything else stops (`as_is` keeps the file's dates).

**Copied days.** Two of our raw files (2024, 2025) had been completed by hand. The download came
one record short, so its first record was copied, its time moved back a day, and prepended. Such a
file looks normal, but 1 January appears twice, every later record is the previous day's mean, and
31 December is missing. `sources_from_raw` now reports any record equal to the one before at every
outlet (`checks.repeated_records`, `attrs['repeated_records']`, printed). The remedy is to drop the
copy and fetch the missing day; we repeated 30 December for 31 December instead.

### 2.2 Outlets

Both rules below produce a **fixed** list of outlet cells that is then read for every year
(§2.3). **Use the drainage map.** On real data (V8) the coast rule, even with duplicates
removed and our hand list of rivers added, loses about a quarter of the water.

**(a) The drainage map (`outlets_from_ldd`, recommended).** GloFAS routes water with a local
drain direction map (LDD; PCRaster codes 1–9, 5 = pit), published with the model's static
maps:
- `ldd_repaired.nc` in the JRC "LISFLOOD static and parameter maps for GloFAS"
  (https://jeodpp.jrc.ec.europa.eu/ftp/jrc-opendata/CEMS-GLOFAS/LISFLOOD_static_and_parameter_maps_for_GloFAS/),
  folder `Catchments_morphology_and_river_network`.
- Version v1.1.1 goes with GloFAS v4.0, our data (26 MB); v2.1.1 goes with GloFAS v5.0.
- Licence CC BY 4.0: credit the European Union / Copernicus EMS.

Every land cell drains to exactly one end cell, so each river has exactly one outlet and
nothing is counted twice. The outlets come in three kinds:
- `mouth`: the outlet touches the sea.
- `near_sea`: a pit that does not touch the sea but lies within `max_sea_km` of it. The
  river stops short of the coast (§2.5); it is delivered at the pit, and the snap moves it
  to model water.
- `inland`: a pit farther away, an endorheic basin; dropped.

Checked on real data (V8, 2015, 40–90 N):
- **Known rivers.** Following the map downstream, each test river ends at its real mouth
  (Yukon, Mackenzie, Lena, Kolyma, Amazon, Ölfusá, Pur).
  - The rivers we had added by hand end in pits on exactly the cells we picked (Ob, Copper).
  - All 27 hand-triaged rivers, plus the Indigirka, Alsek, a James Bay river and the Lule,
    come out as `near_sea` pits without any triage.
- **Masks agree.** Every mouth is next to the GloFAS sea, and no outlet sits on a sea cell.
- **Water by kind.**
  - 69,226 mouths carry 233,776 m³ s⁻¹.
  - 18,197 near-sea pits carry 105,631 m³ s⁻¹, **31 % of the 339,405 total**.
  - Inland pits (Aral, Balkhash, Tarim) carry 7,672 and are dropped.
- **Near-sea pits are close to the sea.** 93 % of their water is within 25 km and 0.4 % is
  beyond 50 km. 111 of them carry ≥ 100 m³ s⁻¹ (71,005 in total); the other 18,086 carry
  34,626.
- **Outlet sizes:**

  | drainage-map outlets | count | share of the water |
  |---|---|---|
  | ≥ 1,000 m³ s⁻¹ | 40 | 47.0 % |
  | ≥ 100 m³ s⁻¹ | 315 | 69.9 % |
  | ≥ 10 m³ s⁻¹ | 2,263 | 85.3 % |
  | ≥ 1 m³ s⁻¹ | 14,756 | 95.6 % |

- **Inland seas.** Rivers into a water body the map treats as sea but the ocean model does
  not have (the Volga into the Caspian) come out as mouths. On such a grid they are dropped
  at the snap as too far; check the report's dropped list.
- **Rivers ending deep in an unresolved inlet.** Such a river can end farther from model
  water than `max_snap_km` and be dropped as too far. On pan_AO the Thelon ends at Baker
  Lake, 122 km from model water (V9). V10 lists every such river on two grids and what they
  carry: 1.2 % of pan_AO's river water, 0.34 % of WestAO's.
  - Give one that matters a delivery point in its own basin with `--extra`
    (`deliver_lon/deliver_lat`), or leave it out.
  - The nearest model water can belong to another fjord system: for Portland Canal (BC) it
    is Behm Canal (Alaska), while the canal drains to Portland Inlet.
- **The 180° line.** The drainage map stops at the map edge, so a channel that crosses 180°
  ends there: a column of end cells along 179.975 E (66.6–68.6 N, Chukotka) holds the water of
  rivers that carry on to the Chukchi Sea or Kresta Bay. The snap keeps most of them; 39
  m³ s⁻¹ is too far for both our grids (V10).

**(b) The coast rule (`coastal_outlets`).** It uses the discharge field alone: an outlet is a
land cell with at least one sea neighbour (8-connectivity), where sea means NaN on every
scanned day; the longitude axis wraps on a global grid. V8 shows exactly what it does
(2015, 40–90 N):
- **What it finds.** Every drainage-map mouth (233,776 m³ s⁻¹).
- **What it adds wrongly.** 37,239 coastal cells that are **not** outlets: they drain into
  another land cell, so their 102,191 m³ s⁻¹ is counted a second time. Duplicate removal
  (§2.4) takes out 79,417 of it; 22,774 remains, in chains of small coastal cells.
- **What it misses.** Every near-sea pit (105,631 m³ s⁻¹). Only the large ones can be
  recovered, from the dead-end candidate list (§2.5).
- **Net.** 335,965 m³ s⁻¹ as is: −1 %, because the two errors almost cancel. With
  duplicates removed, 256,549 (−24 %).

**Our production input** (V2, V6) was made outside this package, by a script described as
keeping "coastal cells only, duplicate coastal outlets removed". It carries 245,054 m³ s⁻¹
at 40–90 N, **28 % below the drainage map**.
- **Coastline.** Its coastline differs from the raw sea mask: 8,776 of its 35,005 cells are
  not coastal there. In deltas and lagoons (Neva, Rhône, Po) it puts the outlet 1–3 cells
  upstream. That catches some near-sea pits (Indigirka, Alsek, the James Bay river, Lule)
  but not most.
- **Small cells.** It drops most small coastal cells. Outlets < 10 m³ s⁻¹ carry 27,891
  m³ s⁻¹ in 33,323 cells, against 49,935 in 85,160 drainage-map outlets.
- **Our hand lists** added the largest missing rivers: 14 for pan_AO, 18 for WestAO.
- **WestAO.** In 2015 our production forcing delivers 49,200 m³ s⁻¹ against 60,552 with
  drainage-map outlets and the same snap and footprint: **19 % less**. The 1° boxes differ
  by +12,291 and −939 m³ s⁻¹, mostly small fjord-head rivers on the BC / SE Alaska coast
  that stop short of the sea, which neither the input nor our hand list includes (V8).
- **Values.** At the cells it shares with the raw files, the input is 0.7 % below raw
  `avg_dis` (median ratio 0.9928; 1st–99th percentile 0.991–0.999). This is a cell-area
  convention, not a routing difference (V6a). The input maps were made by dividing
  discharge by GloFAS's own pixel areas (`GLOFAS_pixarea_Global_03min.nc`), and
  `glofas_to_mitgcm.py` converts back with a spherical formula.
  - The formula is 0.1 % smaller than the GloFAS pixel areas at 42.5 N, 0.6 % at 60 N and
    0.9 % at 85 N, so the production freshwater is a further 0.6–0.8 % low.
  - For WestAO 2015 the runoff-map part is 36,148 m³ s⁻¹ with the formula against 36,372
    with the GloFAS areas (V6d).
  - The raw path reads m³ s⁻¹ directly and has no area step;
    `runoff_map_sources(..., area_file=)` uses the GloFAS areas.

### 2.3 A fixed outlet list, and why: dropouts

Our production input (the yearly "runoff maps") lost some river mouths in some years,
and the loss was intermittent:
- **Ölfusá, Iceland** (~260 m³ s⁻¹): absent in 11 of 36 years (1991–93, 2000, 2007–09,
  2012, 2021, 2024–25).
- **Pur, West Siberia** (~1,000 m³ s⁻¹): absent in 1999.
- **Thjórsá, Iceland**: absent in 2004 and 2006.
- 37 pan_AO rivers ≥ 20 m³ s⁻¹ were affected (~300 m³ s⁻¹ on average, ~0.2 % of the
  domain's water), and 21 WestAO rivers (~70 m³ s⁻¹ on average).

The water was not moved elsewhere; it was missing. We found it from a per-river atlas,
not from domain totals, which hide it.

**V5: mechanism.** We examined four cases: Ölfusá 1990/1991, Pur 1998/1999, a Chukotka
river 1991/1992 and a Gulf of Alaska river 2007/2008.
- In each, the outlet cell has an adjacent cell carrying 97–100 % of its discharge, e.g.
  Pur 1999 has 1,101.4 and 1,101 m³ s⁻¹ side by side. This is the configuration a
  duplicate-removal step has to resolve, and the same configuration exists in the years
  the river was kept.
- In every dropout year the raw discharge at the outlet cell is present: Ölfusá 292, Pur
  1,101, Chukotka 12 and Gulf of Alaska 51 m³ s⁻¹.
- So a fixed list read from the raw files keeps all four. The year-by-year conversion lost
  them.

The cure built into this package:
- Find the outlets **once**, from several years, and read the discharge at that **fixed**
  list for every year.
- A river whose last cell moves between years (the Mackenzie alternates between
  -136.075/68.925 and -136.125/68.875) then has all its cells in the list. In any year only
  one of them carries the river, so nothing is counted twice.
- `python -m discharge2grid dropouts` scans per-year source tables for rivers that vanish
  in some years. It tells a real loss (`lost_frac` ≈ 1) from a move to a nearby cell
  (≈ 0; e.g. the Gaula, Norway, which must not be filled).

For the production forcing we patched the existing input instead, with a "fill-if-missing"
step: raw discharge added at 36 listed pan_AO and 21 WestAO outlets in the years their
water was missing. A fixed list makes that patch unnecessary, and it is not part of this
package.

### 2.4 Along-coast duplicates

A channel that runs along the coast makes every cell of it coastal, and each of those
cells carries the river's discharge. `flag_coastal_duplicates` marks a coastal cell whose
8-neighbour coastal cell has a mean discharge within 10 % (both ≥ 10 m³ s⁻¹).
- The smaller twin points to the larger, which is downstream because discharge grows
  downstream. Ties are broken deterministically, so exactly one cell of a chain survives.
- **Flagged cells are removed by default** (`use=0`; `--keep-duplicates` keeps them).

V2 (2015, 40–90 N): 731 duplicate cells carrying 79,417 m³ s⁻¹; only 3 of them are in our
production input. Examples:
- the Mackenzie, two adjacent coastal cells of ~10,000 m³ s⁻¹ (-136.075/68.925 and
  -136.125/68.875);
- the Rhône, three coastal cells of 1,662 m³ s⁻¹;
- the Po, three cells of 1,488 m³ s⁻¹.

Kept, they made the WestAO total 43 % larger than production; removed, the excess is
10.6 % (V4). The drainage map shows that the flag catches most but not all of the double
counting: of the 102,191 m³ s⁻¹ in coastal cells that drain into another land cell, it
removes 79,417, and 22,774 remains in chains of small coastal cells (V8). With the drainage
map none of this arises.

### 2.5 Dead ends

Some GloFAS channels stop inland: the last cell of the river has no sea neighbour, so the
coast rule never sees it. In the drainage map these are the `near_sea` pits, found
automatically (§2.2a). They are not rare: at 40–90 N they carry 31 % of the water (V8).
This section is for the coast rule, which needs them added by hand.
- The **Ob** ends 9 km from the Gulf of Ob; others include the Anadyr, Kuskokwim, Yana, Thelon
  and Mezen, and a dozen Gulf of Alaska / BC rivers (Copper, Stikine, Skeena, Taku …).
- Without them the forcing loses large rivers: the Ob alone is ~12,000 m³ s⁻¹.

`dead_end_candidates` uses a channel test:
1. Seed on local discharge maxima ≥ `min_q`.
2. The channel is the connected set of land cells carrying ≥ 80 % of the seed's discharge.
3. If no cell of that set touches a sea-adjacent cell, the river ends inland. It is
   reported with the distance to the nearest sea, if within 250 km.

The test is deliberately permissive, and the list needs hand triage:
- Discharge in GloFAS can dip slightly downstream (evaporation, floodplains), so points
  inside deltas and along big rivers are flagged too. The Yukon at -159.975/62.275 is not a
  dead end.
- Our triaged list is `examples/glofas_extra_rivers_arctic_alaska.csv` (27 rivers).
  - Each river's discharge is read at its terminal cell and delivered there, or at a given
    point: the Thelon is read inland and delivered at Chesterfield Inlet.
  - Homathko was left out because it drains to the Strait of Georgia, outside WestAO.

**V3 (2015, 40–90 N).** 136 candidates ≥ 100 m³ s⁻¹ within 250 km of the sea. **All 27
hand-triaged rivers are among them**: 24 on the same cell, the others within 2.8–13.6 km
(Arnaud, Thelon, Yana). The other 109 include:
- rivers outside our two domains;
- false alarms rejected in triage;
- rivers that are dead ends only under the raw coast rule (Indigirka, Alsek, a James Bay
  river, Lule; §2.2), which our production input already had.

The list is therefore a complete starting point for the large rivers, but much of it is not
dead ends, and **it has to be triaged in full for the raw path**.

**What the candidate list cannot give** (V8): it starts at 100 m³ s⁻¹. The drainage map has
18,086 smaller near-sea pits carrying 34,626 m³ s⁻¹ at 40–90 N (10 % of all the water),
mostly fjord-head and coastal creeks. Only the drainage map recovers them.

### 2.6 Reading GloFAS fast

The raw yearly files are deflate-compressed in chunks of 29 days × 231 × 554 cells.
- Indexing `v[:, rows, cols]` at scattered points decompresses a chunk per point and per
  day: 903 s per year for 50 outlets.
- `readers.glofas.chunk_points` groups the points by chunk and reads one hyperslab per
  chunk: 9.6 s per year, with identical values.
- `scan_raw` reads whole chunks (all longitudes, one row-chunk and one time-chunk at a
  time) to build the mean field and sea mask.

### 2.7 The legacy runoff map

`readers.glofas.runoff_map_sources` reads our production input: one big-endian float32
file per year, (days, 3000, 7200), m s⁻¹ per 0.05° cell, north-to-south, non-zero only at
outlet cells.
- Every GloFAS cell in the grid's latitude band (± 1°) is a candidate source, as in the
  production code.
- The cells that can reach the grid and ever carry water become sources, in the same order.
- It exists so the production forcing can be reproduced (V1). New work should use §2.2–2.5.

### 2.8 Other products

`readers.points` reads river/station tables (CSV, or station netCDF such as Dai &
Trenberth). `readers.gridded` reads coastal runoff fields: every cell that ever carries
water becomes a source, and its discharge is the value times the cell area for flux units.

Three cautions:
- **Units.** On our system the JRA55-do river files were m s⁻¹, not the kg m⁻² s⁻¹ we expected.
- **Gauges are inland.** Move them to the mouth.
- **Routing fields.** Never feed a whole routing-model field (all land cells) to the
  gridded reader; see §2.1.

### 2.9 River temperature

Discharge products rarely carry water temperature (GloFAS has none). Temperature therefore
comes from a separate gridded product and is **sampled at the sources**
(`readers/temperature.py`):
- `TemperatureClimatology`: a daily calendar climatology, the method of our production
  forcing (below).
- `TemperatureSeries`: a dated, year-specific product, matched to the sources' dates.
- Tables: `points.from_csv(..., temp_csv=)`.
- The legacy temperature map: `runoff_map_sources(..., temp_path=)`, for exact reproduction.

**What our production forcing used.** A river-temperature product on the JRA55-do 0.25° grid
(`wattmp<year>.bin`, daily, 1991–2021, plus two climatology files).
- **Calendar slots.** Every record of every file goes to a calendar slot (Jan 1 = 0 …
  Dec 31 = 365, Feb 29 = 59 and Mar 1 = 60 in every year), so 365- and 366-day files line up.
- **Quality filter.** A value counts if it is finite, not a fill value and 0–45 °C after the
  Kelvin conversion.
- **Usable cells.** A cell is usable with ≥ 30 good values and a non-zero mean. Slots it
  lacks are filled with its own mean.
- **Lookup.** Each river outlet takes the value of the **nearest usable cell** on each day's
  slot. So the river temperature is a climatology: the same seasonal cycle every year.
- **Storage.** It was then stored on the GloFAS grid (one file per year) by giving each
  outlet cell and its 8 neighbours that value, averaging where neighbours overlap. That is
  the temperature map `glofas_to_mitgcm.py` read.

**Format traps** (each gave plausible-looking numbers when wrong):
- little-endian float32;
- rows run north to south;
- longitudes −179.875 … 179.875;
- Kelvin;
- 1e20 over the sea.

`readers.temperature.WATTMP` holds this layout. Check any new product the same way: map its
valid cells and compare known rivers.

**Unknown temperatures.** Some sources may have no temperature (rivers added by hand, sources
beyond `--temp-max-km` of a usable cell). `fill_missing` gives each one the daily temperature
of the **largest** source with known temperature within 150 km. This is the production rule
for the hand-added rivers, which took the largest real outlet within 1.5°.

## 3. Mapping (`mapping.py`)

### 3.1 Snap

All geometry uses 3-D unit vectors on the sphere, so the dateline, the poles and any grid
layout (lat-lon, curvilinear, LLC tiles) need no special handling.
- A KD-tree over the **wet** cells gives each source its nearest wet cell and the
  great-circle distance to it.
- Sources farther than `max_snap_km` are dropped. The report lists the water dropped
  within 3 × `max_snap_km`, so a too-small value is visible.

**Outside-domain test (`exclude_outside`).** A source is dropped when its nearest grid
cell, *wet or dry*, is more than `domain_tol_km` away (default 1.5 × mean cell size).
- Land cells count, so a river inside the domain whose estuary the wet mask does not
  resolve (a filled estuary, a fjord head, a smoothed delta) still counts as inside and can
  be snapped far to water.
- A river beyond the grid's edge is dropped however close it is to model water.
- This is what allows `max_snap_km` = 95 km on regional grids without importing
  neighbouring seas.

**Wet mask.** Use the mask the model treats as wet at the surface. On WestAO (wetting-drying)
the mask without floodable land keeps rivers off mudflats.

**Narrow fjords.** Where fjords are narrower than the cells, two rivers can cross land to the
same delivery cell (Kitlope and Dean, BC, at 4 km). Both are kept; the footprint shares them.

### 3.2 Footprint and conservation

Around the destination wet cell c, every wet cell k within `cutoff_sigma × sigma_km`
(3.5 σ) gets

    g_k = exp(-d_ck² / 2σ²),      t_k = g_k / Σ_j g_j A_j      so that  Σ_k t_k A_k = 1,

where d_ck is the great-circle distance (km) and A the cell area. A source of discharge Q
adds R_k = Q t_k (m s⁻¹) to cell k, and Σ_k R_k A_k = Q **exactly**.
- This holds whatever the geometry, including footprints clipped by land or the domain edge.
- Clipping does not lose water; it concentrates it.
- The participation-ratio area 1 / Σ t_k² A_k measures this. It equals 4πσ² for an
  unclipped Gaussian, and the report prints its median and minimum.
- σ is in **kilometres**, not cells, so footprints stay isotropic on curvilinear and polar
  grids.

All sources together form the sparse operator W (n_wet × n_source, m⁻²) with
`runoff = W · Q`. The rows of W that are not empty are the only cells that ever receive
water; they are the "points" of the sparse output.

### 3.3 Choosing σ

The surface cell of depth h is renewed at rate R/h, so the residence time is h/R. If it is
shorter than the advective time scale, the receiving cells simply become river water.
- Size σ on **peak** discharge, not the annual mean. Arctic rivers have peak/mean ≈ 10.
- A rough number of cells needed is N ≈ Q_peak Δt / (h A f) with f ~ 0.01 (1 % of the
  column per step).
- Too small: salinity collapses at the mouth. Too large: freshwater (and, in the full
  pipeline, nutrients and carbon) is spread onto the shelf where it does not belong.
- Our 1–4 km grids use σ = 18 km.
- On ≈ 1° (LLC90) or ⅓° (LLC270) grids, σ below the cell size reduces to "nearest wet
  cell". σ of about one cell spreads the largest rivers over a few cells.

Salinity going **negative** is a namelist problem, not a forcing one. With a fixed
`convertFW2Salt` = 35 and `useRealFreshWaterFlux` off, the salt sink does not depend on local
salinity, and a strong river mouth goes negative by construction. Use
`useRealFreshWaterFlux = .TRUE.` (with a nonlinear free surface) or `convertFW2Salt = -1`.

### 3.4 Report

`Delivery.report()` prints:
- the sources kept, too far and outside, with the water each group carries;
- the conservation ratio (must be 1 to 12 digits);
- footprint areas;
- the largest long snaps (check each lands in the right basin);
- the largest dropped sources.

`residence_days()` gives the smallest h/R on a record.

### 3.5 River temperature on the grid

Temperature is **intensive**: it is not spread like water. Each receiving cell c gets the
flux-weighted temperature of the water that reaches it:

    T_c = Σ_i q_i t_ic T_i / Σ_i q_i t_ic      so that  Σ_c R_c T_c A_c = Σ_i q_i T_i,

so the heat carried by the rivers is conserved exactly. Spreading T itself through the
Gaussian would pull it toward 0 °C at the plume edge.
- **Unknown temperature.** Water whose temperature is unknown (NaN) is left out of both
  sums. A cell whose water is all of unknown temperature gets the fill value. The report
  counts such cells and prints a heat out/in ratio, which is 1 to 12 digits only when every
  source has a temperature.
- **Fill values.** Where a cell gets no water, the MITgcm file holds 0 (as our production
  files do) and the sparse netCDF holds NaN.
- **Exactness.** The products are formed as (q t) T and summed in source order, exactly as in
  `glofas_to_mitgcm.py`, so the legacy path reproduces its temperature files bit for bit (V7).

**MITgcm.** The temperature file is the companion of the runoff file: EXF `runoftempfile`,
with `runoftemp_interpMethod = 0` and the same period as the runoff. It needs
`ALLOW_RUNOFTEMP` in `EXF_OPTIONS.h`; check how your MITgcm version uses it in the surface
heat flux.

## 4. Outputs (`writers.py`)

**MITgcm binary.** Big-endian float32, one record per time step, each record of the grid's
array shape, m s⁻¹, one file per year. With temperature, a second file
(`write_mitgcm_temperature`, °C, 0 where no water) has the same layout.
- EXF settings: `runoff_interpMethod = 0`, `useExfYearlyFields = .TRUE.`, `runoffperiod` set to
  the record length.
- With yearly files EXF reads the last record of the previous year and the first of the next
  around each new year, so write one extra year on each side of the run.
- **LLC**: build the grid from the model's own MDS output so records are in the model's
  compact layout.

**Sparse netCDF.** No zeros outside the river footprints.

| variable | dims | meaning |
|---|---|---|
| `runoff` | (time, point) | m s⁻¹, the forcing |
| `point_index` | (point) | flat C-order index into the grid array (`grid_shape` attribute) |
| `<dim>` e.g. `tile`, `j`, `i` | (point) | 0-based index along each grid dimension |
| `lon`, `lat`, `area` | (point) | cell centre and area (m²) |
| `source_lon/lat/name/kind/status/snap_km/dest_point` | (source) | what was read and what happened to it |
| `discharge` | (time, source) | m³ s⁻¹ as read (optional) |
| `link_point`, `link_source`, `link_weight` | (link) | the operator: runoff[p] = Σ w · discharge[s] |
| `temperature` | (time, point) | °C, flux-weighted; NaN where no water (only if the sources have temperature) |
| `source_temperature` | (time, source) | °C as assigned to each source (NaN = unknown) |

Global attributes record the mapping parameters. `read_sparse_netcdf(p).to_dense(k)`
rebuilds a dense record. The layout is a starting point; change it in `writers.py`.

## 5. Validation

**V0. Synthetic tests** (`tests/`):
- volume conserved to 1e-12;
- snapping, too-far and outside-domain decisions;
- unclipped footprint area within 3 % of 4πσ²;
- an LLC-like (tile, j, i) grid;
- the sparse netCDF reproduces the dense field, and the stored operator reproduces the runoff;
- on a synthetic GloFAS file: coastal outlets, along-coast duplicates, a dead end, and the
  chunk reader equal to direct slicing;
- table and gridded readers, unit conversion, and the dropout scan (real loss vs move);
- the LDD outlet finder on synthetic drainage maps, north-up and south-up: pit and non-pit
  mouths, a near-sea pit and an inland pit;
- temperature (`tests/test_temperature.py`):
  - flux-weighted mixing between two rivers, with heat conserved to 1e-12;
  - a cell reached by one river has its temperature exactly;
  - unknown temperatures, and filling from the largest neighbour within the distance;
  - the climatology builder on synthetic little-endian, north-first Kelvin files of 365 and
    366 records (calendar slots, Feb 29 from leap years only, usable cells, sampling and
    distance limit);
  - temperature tables;
  - the sparse and dense temperature outputs.

**V1. Bitwise reproduction of the production code.**
- **Synthetic input.** On the real WestAO grid with a synthetic 3-day runoff map, the package
  and `glofas_to_mitgcm.py` (σ 18 km, snap 95 km, outside-domain on) give **bitwise
  identical** files: 0 of 1,754,400 values differ.
- **Real input.** On the real input, the package's legacy reader on the
  2015 GloFAS runoff map gives **bitwise identical** runoff to `glofas_to_mitgcm.py` (same
  settings, no extra rivers): 0 of 213,452,000 values differ over 365 days. The package took
  17 s and the production script 68 s. So everything downstream of the SourceSet (snap,
  footprint, operator, output) is the method that made our forcing.

**V2. Outlet rule vs our production input** (2015, 40–90 N): §2.2 and §2.4.

**V3. Dead-end candidates vs the hand-triaged list:** §2.5. All 27 found.

**V4. Raw path on WestAO, 2015** (coast rule + the WestAO part of the hand list,
σ 18 km, snap 95 km).
- Production forcing (runoff map + 18 extra rivers; no fills that year): 49,200 m³ s⁻¹.
- Coast rule, duplicates **kept**: 70,369 m³ s⁻¹ (**+43 %**). The largest excess is the
  Mackenzie delta (+9,900 m³ s⁻¹ in three 1° boxes).
- Coast rule, duplicates **removed**: 54,393 m³ s⁻¹ (**+10.6 %**). Daily correlation with
  production 0.9988.
- Output size: 81,971 receiving cells out of 584,800 (14 %). The sparse netCDF is 137 MB
  (including the source discharge and the operator), against 854 MB for the dense binary.

**V5. Dropout mechanism:** §2.3. The raw discharge is present at the outlet cell in each
dropout year, so the fixed-list path keeps those rivers.

**V6. Where the remaining difference sits** (before the drainage map; V8 explains it).
- At 40–90 N: small coastal cells and short dead ends (§2.2).
- On WestAO the +10.6 % is mostly on the SE Alaska / BC fjord coast. The 1° boxes there sum
  to +6,600 m³ s⁻¹, against −1,400 elsewhere.
- The largest negative boxes are around the Alsek. The production input had it, but the
  raw run used only our 27-river hand list, which was triaged against that input and so
  does not contain it. Adding it from the candidate list gives about +12 %.
- The area convention explains −0.6 % of the production values (V6a/V6d).
- V8 changes how to read this: even this coast-rule path is still 10 % **below** the
  drainage map on WestAO, because it misses the small rivers that stop short of the sea.

**V7. River temperature** (WestAO, 2015; `validation/validate_v7.log`).
- **Legacy path: bitwise.** Reading the production runoff and temperature maps, the package
  writes temperature files identical to `glofas_to_mitgcm.py`'s: 0 of 213,452,000 values
  differ (synthetic input: 0 of 1,754,400). Heat out/in is 1.000000000000.
- **Climatology rebuilt from the raw files.** Built from the same 33 `wattmp` files as
  production (12,054 daily records), with 130,039 usable cells at 35–90 N.
  - Sampled at the 4,656 runoff-map outlets, it equals the production temperature map on
    79 % of the 1.45 million outlet-days with water. Median difference 0, 99th percentile
    2.1 °C, maximum 11.9 °C.
  - **V7d.** The cause is the production map's 3×3 averaging: each outlet passes its value
    to its 8 neighbours, and each cell takes the mean of what it receives. Adding that step
    to the package's climatology reproduces the production map on every outlet-day to
    within 0.00001 °C. 95.8 % match bitwise; the rest differ in the last float32 bit
    because the package stores the climatology in float32.
  - So **the climatology is the production one**. The package deliberately leaves out the
    averaging, which mixes the temperatures of neighbouring rivers (up to 12 °C apart at a
    few small Alaska rivers); each source keeps its own nearest-cell value.
- **Raw path.** Coast rule with duplicates removed, plus the hand list. Each outlet samples
  the climatology at the nearest usable cell (median 11 km away, at most 362 km).
  - WestAO's flux-weighted river temperature over 2015 is 7.24 °C, against 7.26 °C in
    production. The daily difference is 0.48 °C on average (at most 1.15); correlation 0.9989.
  - The raw path is warmer outside spring: Jan–Mar 1.23 vs 0.70 °C, Jul–Sep 10.87 vs 10.54,
    Oct–Dec 2.22 vs 1.79. Apr–Jun is 8.12 vs 8.07.
  - Two things differ between the paths: the extra small coastal cells (+10.6 % water, V4),
    and the dead-end rivers, which here take the temperature at their own location instead
    of borrowing a neighbour's.
  - Heat flux Σ Q T is +10.3 %, following the water.
  - A lookup of 362 km is far. `--temp-max-km` rejects such lookups, and those sources are
    then filled from a neighbouring river.

**V8. Drainage-map outlets on real data** (2015, 40–90 N; `ldd_repaired.nc` for GloFAS
v4.0; `validation/validate_v8.log`, `validation/v8_ldd_outlets_2015_40N.csv.gz`).
- **Run location.** It ran on a workstation while Pleiades was down for maintenance:
  - the inputs are the raw 2015 GloFAS file and the WestAO production forcing, copied from
    Pleiades (checksum checked);
  - the 40–90 N total of the production input is the V6b number, the same method, not
    re-read.
- **Orientation.** Rivers followed downstream end at their real mouths (Yukon, Mackenzie,
  Lena, Kolyma, Amazon, Ölfusá, Pur). The Ob, Copper and Columbia end in pits short of the
  sea, on the cells we had found by hand.
- **Water.** 69,226 mouths carry 233,776 m³ s⁻¹ and 18,197 near-sea pits carry 105,631
  m³ s⁻¹; inland pits (7,672) are dropped.
  - Every mouth sits next to the raw GloFAS sea; no near-sea pit does.
  - Against that total of 339,405: the coast rule −1 % as is, −24 % with duplicates
    removed; our production input −28 % (§2.2).
- **Rivers.** All 27 hand-triaged rivers and the four the coast rule misses are near-sea
  pits on the same cells, with the same discharge.
- **WestAO, same snap and footprint.** 60,552 m³ s⁻¹ with drainage-map outlets, against
  49,200 in production (+23 %) and 54,393 with the coast rule plus hand list.
  - The excess is on the BC / SE Alaska fjord coast: 1° boxes +12,291 and −939 m³ s⁻¹.
  - The near-sea pits not in our hand list carry 9,966 m³ s⁻¹ there; only 9 of them
    reach 100 m³ s⁻¹.
  - Daily correlation with production 0.9984.

**V9. pan_AO, 2015** (same snap and footprint as production; `validation/validate_v9*.log`).
- **Totals.** The drainage-map outlets reaching the grid carry 159,519 m³ s⁻¹: 114,495 at
  mouths and 45,024 at near-sea pits. Production delivers 144,595, **9.4 % below**.
  - Our 14 hand-added rivers cover 24,373 m³ s⁻¹ of the near-sea water.
  - 20,650 m³ s⁻¹ is not covered, in 12,679 pits; 21 of them carry ≥ 100 m³ s⁻¹.
- **Regions** (10° × 5° boxes, +19,467 / −4,544 m³ s⁻¹).
  - The excess is on fjord and rocky coasts: Norway, SW and E Greenland, Baffin, Labrador
    and Ungava, and the White Sea.
  - The largest negative box (−2,626, the Yana box) is the Lena's eastern delta water
    falling on different sides of 130° E in the two methods. Within 120 km, the Yana
    (1,410 vs 1,498 m³ s⁻¹) and the eastern Lena delta (15,487 vs 15,626) agree.
- **Thelon.** It is the only large river the drainage-map path drops that production
  keeps: its pit is 122 km from model water and production delivers it by hand (§2.2a).
  The other drops (Oslofjord, Bristol Bay, Kamchatka) lie outside pan_AO's water.

**V10. What the drainage map misses on two grids** (2015, north of 44 N; production snap;
`validation/validate_v10_missed_water.py`, `.log`, and the outlet table
`v10_ldd_outlets_44N.csv.gz` with each grid's snap result).
- **Dropped.** Of 83,795 mouth and near-sea end cells, those more than 95 km from model water
  (within 285 km) carry 9,016 m³ s⁻¹ on pan_AO and 934 on WestAO; those off the grid carry
  8,450 and 6,252.
- **Most of it belongs to other seas** (each region checked on a map):
  - pan_AO: Sea of Okhotsk and Kamchatka 2,298; Bristol Bay 2,266; Oslofjord / Skagerrak
    2,116; Labrador south of the grid edge 374.
  - WestAO: the Strait of Georgia inlets (Bute, Toba, Jervis, Howe Sound) 713.
- **Missed: water that drains into the grid's own sea** through a fjord, bay or lake the grid
  does not resolve.

  | | missed | of the region's river water | largest |
  |---|---|---|---|
  | pan_AO | 1,940 m³ s⁻¹ | 1.20 % | Baker Lake (Thelon, Kazan) 1,520; inner Sognefjord 201; Khroma 71; Kangerlussuaq 55; Bathurst Inlet head 54; the 180° line 39 |
  | WestAO | 209 m³ s⁻¹ | 0.34 % | Portland Canal + Observatory Inlet 169; the 180° line 39 |

- **Regionally** only Baker Lake matters: 29.5 % of the river water reaching pan_AO's Hudson
  Bay coast. Our rebuilt forcing leaves all of them out (a choice for simplicity, 2026-12-01).

**V11. The drainage map in a production script** (2015 dry runs, 2026-12-01/02). The pan_AO and
WestAO forcing was rebuilt with `glofas_to_mitgcm.py` (+ fill mode) unchanged. It read yearly
maps in the legacy format, written at the drainage-map end cells as Q divided by the script's own
cell area, so the water comes back exactly (the legacy maps lost 0.6–0.8 % in that round trip, V6d).
- **Water.** pan_AO 159,519 m³ s⁻¹ (the outlet table predicts 159,522), WestAO 60,552 (60,551),
  conserved; production had 144,595 and 49,200.
- **Great rivers** (mouth discharge on the same probe days of 37 years): Yenisei, Lena, Mackenzie,
  Yukon and Kolyma +0.6–0.8 %, the area round trip removed; the Ob is unchanged (it was read raw
  before too).
- **37 years.** Every map read back exactly. No end cell of ≥ 1 m³ s⁻¹ is dry in only some of
  the 36 full years. The two date labellings and the two copied first records of §2.1 were found
  here.

**What is and is not verified:**
- **Verified.**
  - The mapping is exact against production.
  - The raw reading, the fixed list and duplicate removal behave as described on real
    2015 data.
  - The drainage-map outlets match every river we had checked by hand, and they account
    for the coast rule's errors exactly (V8).
  - Drainage-map outlets in a production script, over 37 years, and what they miss on two
    grids (V10, V11).
- **Not verified.**
  - Rivers into inland seas (Caspian) on a global grid.
  - A full multi-year production run of the package itself (V11 used the legacy script).

## 6. Not included, and known limits

- **Biogeochemistry.** Our production pipeline also writes 15 BGC tracer fluxes on the same
  footprints. A tracer flux is Q × C mixed on the same W, the way temperature is (§3.5), and
  could be added the same way.
- **No vertical spreading.** Runoff enters the surface cell.
- **GloFAS limits.**
  - Glacier melt is probably missing in the Gulf of Alaska.
  - Small coastal catchments are only as good as the land model.
  - Dead ends need hand triage (§2.5).
- **Delivery point.** Water enters at the nearest wet cell to the mouth. Estuaries narrower
  than the grid are not represented; the snap distance in the report shows where that matters.

## 7. Provenance

The mapping core is the water part of `glofas_to_mitgcm.py` (versions used for the pan_AO
and WestAO forcing, Oct–Nov 2026), which in turn generalised a Gulf of Mexico script from
lat-lon boxes to any grid:
- the KD-tree replaced index lookups;
- σ in km replaced σ in cells;
- a latitude band replaced lon/lat boxes, removing the dateline problem.

The river-temperature climatology repackages `make_glofas_river_temp_forcing.py` (the
script that made our temperature maps): same calendar slots, filters and nearest-cell
lookup, now sampled directly at the sources.

New in this package: the SourceSet interface, the sparse operator, the sparse netCDF
writer, N-D grids, the raw-GloFAS fixed-outlet path, the generic readers, and the
temperature sampling and filling.

Versions:
- **0.3.2** (2026-12-02): raw records dated by the start of their day whichever way the file
  labels them (`raw_days`, `--time-label`; fixes a one-day shift of the time axis for most
  GloFAS files); copied records reported (`checks.repeated_records`); §2.1 dates and copied days,
  §2.2 the 180° line, V10, V11.
- **0.3.1** (2026-12-01): pan_AO check (V9).
- **0.3.0** (2026-12-01): drainage-map outlets (`outlets_from_ldd`, `outlets --ldd`), V8.
- **0.2.0** (2026-11-16): first shared version.
