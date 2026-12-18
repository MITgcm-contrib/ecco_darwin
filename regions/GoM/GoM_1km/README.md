# Gulf of Mexico downscaled regional set-up

---
## Preliminary information
This regional set-up is extracted from global LLC270 ECCO-Darwin solution following the method detailed in https://github.com/MITgcm-contrib/ecco_darwin/tree/master/regions/downscaling. The global solution is documented in:
Carroll, D., Menemenlis, D., Dutkiewicz, S., Lauderdale, J. M., Adkins, J. F., Bowman, K. W., et al. (2022). Attribution of space-time variability in global-ocean dissolved inorganic carbon. Global Biogeochemical Cycles, 36, e2021GB007162. https://doi.org/10.1029/2021GB007162

---
## 1. Get code

```
git clone --depth 1 https://github.com/MITgcm-contrib/ecco_darwin.git
git clone https://github.com/darwinproject/darwin3
cd darwin3
git checkout 24885b71
mkdir build run
cd build
```

---
## 2. Build executable

```
module purge
module load comp-intel mpi-hpe/mpt hdf4/4.2.12 hdf5/1.8.18_mpt netcdf/4.4.1.1_mpt python3/3.9.12
../tools/genmake2 -of ../../ecco_darwin/v05/llc270/code/linux_amd64_ifort+mpi_ice_nas \
  -mo '../../ecco_darwin/regions/GoM/GoM_1km/code_darwin ../../ecco_darwin/regions/GoM/GoM_1km/code' -mpi
make depend
make -j 16
```

---
## 3. Instructions for running simulation

Link the input directory and copy the namelists:
```
cd ../run
ln -sf ../build/mitgcmuv .
ln -sf /nobackup/rsavelli/GoM_1km/inputs inputs
cp ../../ecco_darwin/regions/GoM/GoM_1km/input/* .
cp ../../ecco_darwin/regions/GoM/GoM_1km/input_darwin/* .
```

All input files are in `/nobackup/rsavelli/GoM_1km/inputs`, and the namelists read them as `inputs/<folder>/<file>`:

| Folder | Content |
| --- | --- |
| `grid/` | bathymetry, `delYFile`, vertical diffusivity |
| `initial/ocean/` | THETA, SALT, U, V, ETAN and GGL90 TKE on 1 Jan 2016 |
| `initial/bgc/` | darwin tracers on 1 Jan 2016 |
| `initial/sediment/` | sediment pools and burial-rate map (current runs only) |
| `boundary/` | open-boundary files, physics and darwin tracers |
| `atmosphere/era5/` | ERA5 pressure, rain, shortwave and longwave |
| `atmosphere/era5_filled/` | ERA5 air temperature, humidity and winds with coastal land cells filled |
| `atmosphere/apco2/` | atmospheric pCO2 by year |
| `rivers/` | GloFAS runoff, river temperature and river BGC loads |
| `bgc/` | dust iron climatology, light-attenuation map (current runs only) |

`inputs/MANIFEST.tsv` lists every file with its size and original location.

Create diagnostic directory:
```
mkdir diags
mkdir diags/EtaN_day_snap
mkdir diags/EtaN_mon_mean
mkdir diags/SI_daily_snap
mkdir diags/TS_surf_daily_snap
mkdir diags/vel_surf_daily_snap
mkdir diags/TS_AW_daily_snap
mkdir diags/state_3D_mon_snap
mkdir diags/state_3D_mon_mean
mkdir diags/vel_3D_mon_snap
mkdir diags/vel_3D_mon_mean
mkdir diags/BGC_daily_consts
mkdir diags/BGC_daily_DO
mkdir diags/BGC_daily_PO
mkdir diags/BGC_daily_misc
mkdir diags/BGC_daily_cx
mkdir diags/BGC_daily_Chl
```

Submit batch file for running the model:
```
qsub job_gom1km
```
