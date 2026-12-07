# Meteorological input data

MPTRAC requires time-resolved meteorological fields to calculate
trajectories and drive its physical parameterizations. The usual input
is a series of netCDF files on a rectilinear horizontal grid, with
either pressure levels or native model levels.

## Input files and configuration

Specify the file prefix with `METBASE` and the interval between
meteorological snapshots in seconds with `DT_MET` (default 3600).
For example, hourly ERA5 input can be configured as

```text
METBASE = meteo/era5
DT_MET = 3600
MET_TYPE = 0
```

The corresponding files are named
`meteo/era5_YYYY_MM_DD_HH.nc`, with one snapshot per file in UTC.
The standard reader determines validity time from the file name.
The naming convention has hourly resolution. Supply consecutive
snapshots covering the simulation interval, including the surrounding
meteorological times needed for interpolation.

`MET_TYPE` selects the input format:

| Value | Format | Extension |
| --- | --- | --- |
| 0 (default) | netCDF | .nc |
| 1 | MPTRAC binary | .bin |
| 2 | Packed binary | .pck |
| 3 | ZFP | .zfp |
| 4 | Zstandard | .zstd |
| 5 | CMS | .cms |
| 6 | GRIB (ecCodes build; explicit file input) | varies |
| 7 | SZ3 | .sz3 |
| 8 | LZ4 | .lz4 |

The standard trajectory file-name generator does not implement a GRIB
suffix. Convert GRIB to netCDF or a supported MPTRAC cache format before
using the standard trajectory workflow. Compression formats may require
optional build dependencies. Binary and compressed caches store
pressure-level fields and derived diagnostics; retain original netCDF
files when native model-level advection is needed. The generic netCDF
writer also does not preserve the native-level fields.

## NetCDF grid and fields

For the default `MET_CONVENTION=0`, three-dimensional fields use
dimensions (level, lat, lon), optionally preceded by a singleton time
dimension. Surface fields use the corresponding horizontal dimensions.
The coordinate variables are `lon` and `lat`, in degrees. Use regularly
spaced, strictly increasing longitudes and monotonic latitudes within
−90° to 90°. For pressure-level netCDF input, the vertical coordinate is in Pa.
Pressure levels must be finite and strictly descending after input
conversion. The internal grid needs at least two points
in each direction. Consecutive snapshots must have matching grid
dimensions and coordinates, strictly increasing validity times, and
matching native-level counts when native-level interpolation is used.

The following table summarizes common input variable names (lowercase
aliases are also accepted) and expected units:

| Field | Variables | Input units |
| --- | --- | --- |
| Temperature | `T` | K |
| Horizontal wind | `U`, `V` | m/s |
| Pressure tendency | `W`, `OMEGA` | Pa/s |
| Surface pressure | `PS`, `SP` or `LNSP` | Pa or natural logarithm of pressure in Pa |
| Surface geopotential | `Z` | m²/s² |
| Surface height | `ZM` | m |
| Specific humidity | `Q` | kg/kg |
| Relative humidity | `RH` | % |
| Ozone | `O3` | kg/kg |
| Cloud condensate | `CLWC`, `CRWC`, `CIWC`, `CSWC` | kg/kg |
| Cloud cover | `CC` | fraction |
| Potential vorticity | `PV` | PVU |
| Near-surface temperature and wind | `T2M`, `U10M`, `V10M` | K, m/s |
| Land-sea mask and sea surface temperature | `LSM`, `SSTK` | fraction, K |
| Surface stress and sensible heat flux | `IEWS`, `INSS`, `ISHF` | N/m², W/m² |

Temperature and horizontal winds are mandatory in the netCDF reader.
Other fields are needed depending on the selected physics and
diagnostics. In particular, pressure-coordinate trajectories need a
valid pressure tendency; surface pressure is important for near-ground
transport and model-level conversion. If surface pressure is missing,
the reader warns and substitutes the lowest configured pressure level,
which is not a realistic terrain-following boundary.

MPTRAC converts pressure to hPa and pressure tendency to hPa/s
internally. Specific humidity and ozone mass mixing ratios are
converted using molar-mass ratios. Set `MET_RELHUM=1` to use relative
humidity instead of specific humidity. Surface geopotential is converted
to height in kilometres; set `MET_GP2Z=1` if `ZM` contains geopotential
rather than height in metres. Units are determined by the reader's
conventions, not by arbitrary netCDF unit attributes.

PBL and convection inputs depend on `MET_PBL` and `MET_CAPE`.
Cloud fields are needed for cloud diagnostics and wet deposition.
See [model physics](model-physics.md) for process-specific requirements.
Example netCDF files are available in the repository's
[tests/data](https://github.com/slcs-jsc/mptrac/tree/master/tests/data).

## UTM-grid input data

For special-purpose local applications, MPTRAC can also read meteo data on
a regular UTM grid. This mode is enabled with `MET_COORD_TYPE = 1`. In this
case, the horizontal coordinate variables in the netCDF files are expected
to be `x` and `y`, given as UTM easting and northing in metres, instead of
`lon` and `lat` in degrees. Air parcel input and output files then use the
same UTM coordinates in columns 3 and 4.

The UTM-grid mode is intended for particle dispersion on high-resolution CFD
model grids. The longitude/latitude grid remains the default recommendation,
and many diagnostics, chemistry options, climatological corrections, etc.
assume geographic longitude and latitude. For UTM runs, `MET_UTM_REF_LAT` and `MET_UTM_REF_LON` must be set in the control
file to provide representative geographic reference coordinates in degrees for
climatological and solar-geometry calculations.

MPTRAC uses a PV field supplied in netCDF or binary meteorological input on
either geographic or UTM grids. Internally derived PV is supported only on
geographic grids. If PV is absent from UTM input, the PV field is set to `NaN`
because UTM northing cannot be used as geographic latitude in the Coriolis
parameter. Supplied PV values are expected in PVU; existing missing values
remain missing.

## Pressure levels and native model levels

`MET_VERT_COORD` describes the vertical structure of the meteorological
input, independently of the advection coordinate:

| Value | Input vertical grid |
| --- | --- |
| 0 (default) | Pressure levels |
| 1 | Native levels with explicit three-dimensional pressure |
| 2 | Native levels with full-level hybrid coefficients |
| 3 | Native levels with full-level hybrid coefficients and eta-coordinate support |
| 4 | Native levels with half-level hybrid coefficients |

For mode 1, use `PL` (or `pressure`) in Pa, or `PRESS` in hPa.
Mode 2 reads full-level coefficients `hyam` and `hybm` from the netCDF
file. Modes 3 and 4 require `MET_NLEV`, `MET_LEV_HYAM[i]` and
`MET_LEV_HYBM[i]` in the control configuration, with one coefficient pair
per full or half level, respectively. Hybrid coefficients must yield
strictly ascending eta levels. The A coefficients
are in Pa and the B coefficients are dimensionless. Full-level
pressure is calculated as

$$
p = A + B p_s,
$$

with all pressures expressed in Pa. Mode 4 calculates the full-level
pressure as the logarithmic mean of adjacent half-level pressures.

For native model-level input, select target pressure levels with
`MET_PRESS_LEVEL_DEF` or provide
`MET_NP` and `MET_P[i]` in hPa, ordered from highest to lowest
pressure. The model-level reader interpolates fields onto these levels
for the pressure-based physics modules. Native-level winds are retained
for the supported native-coordinate advection schemes. See
[vertical transport coordinates](diabatic-transport.md) for selecting
the advection mode.

## Predefined pressure level sets

The `MET_PRESS_LEVEL_DEF` parameter allows selection from several
predefined vertical pressure level sets, based on [ECMWF model level
definitions](https://confluence.ecmwf.int/display/UDOC/Model+level+definitions). Additional
near-surface levels have been added (down to ~1045 hPa) to reduce
extrapolation errors.

By default, `MET_PRESS_LEVEL_DEF = -1`, meaning predefined sets are
ignored. Sets 0, 1, and 2 are disabled because their near-surface spacing can
require extrapolation where the local surface pressure exceeds 1013.25 hPa.
Set 6 is the recommended choice for ERA5-like model-level data. Set 7 keeps
the coarser ERA-Interim/L60 spacing near the surface and is intended for
ERA-Interim- and JRA-55-like data.

| MET_PRESS_LEVEL_DEF |  Name  | bottom      | top      | number of levels | notes |
| ------------------- | ------ | ----------- | -------- | ---------------- | ----- |
| 0                   |  L137  | disabled    | disabled | disabled         | replaced by set 3 |
| 1                   |   L91  | disabled    | disabled | disabled         | replaced by set 4 |
| 2                   |   L60  | disabled    | disabled | disabled         | replaced by set 5 |
| 3                   |  L137  | 1044.45 hPa | 0.02 hPa | 147              | extended L137 with fine near-surface spacing |
| 4                   |   L91  | 1044.45 hPa | 0.02 hPa | 101              | extended L91 with fine near-surface spacing |
| 5                   |   L60  | 1044.45 hPa | 0.01 hPa |  62              | extended L60 |
| 6                   |  L137  | 1044.45 hPa | 0.01 hPa | 137              | recommended choice for ERA5-like data |
| 7                   |   L60  | 1046.13 hPa | 0.1 hPa  |  59              | ERA-Interim/JRA-55-like L60 grid with extrapolated lower levels |

Recommended settings for common meteorological data sources:

| Data source | MET_PRESS_LEVEL_DEF | notes |
| ----------- | ------------------- | ----- |
| ERA5        | 6                   | recommended choice |
| ERA-Interim | 7                   | keeps the ERA-Interim/L60-like spacing and 0.1 hPa top |
| MERRA-2     | 6                   | uses a 0.01 hPa top, matching the native upper model domain |
| JRA-3Q      | 6                   | uses a 0.01 hPa top for the extended upper model domain |
| JRA-55      | 7                   | closer to the 60-level, 0.1 hPa-top setup |

## Interpolation and preprocessing

For ordinary pressure-level fields, MPTRAC uses linear interpolation
in pressure, longitude, latitude and time (bilinear in space for
surface fields). Latitude is clipped to the input extent, and
longitude is adjusted to the geographic grid convention. UTM
horizontal interpolation is clipped to the grid extent. Geographic
regional longitude coverage must be chosen carefully; adjusting
longitude does not ensure that a parcel is inside a regional grid.

Pressure and time interpolation can extrapolate when queried outside
the sampled interval. In contrast, the initial conversion from native
model levels to pressure levels clips the target pressure to the
column endpoints before interpolation. NetCDF and GRIB preprocessing
also fills below-surface fields and derives diagnostics where enabled.
Choose input coverage and timestep to minimize extrapolation.

For 2-D fields, if a spatial interpolation stencil contains a
nonfinite value, the nearest grid point is selected. If either of the
two time-interpolated values is nonfinite, the nearer time is selected.
This does not guarantee a finite result. The ordinary 3-D interpolator
does not replace missing values in its stencil. Native-level
interpolation first locates the vertical coordinate in the surrounding
columns and interpolates the native-level surfaces in space and time.

## Meteorological data sources

MPTRAC has been used with ERA5, ERA-Interim, MERRA-2, JRA-3Q, JRA-55,
NCEP/NCAR reanalyses and GFS forecasts. Data must be prepared in the
input conventions described above; dataset availability does not imply
that every native file layout is directly supported.

### The ECMWF reanalyses

[ERA5](https://www.ecmwf.int/en/forecasts/datasets/reanalysis-datasets/era5)
provides hourly global fields on 137 model levels. For trajectory
calculations, model-level data are preferable where fine vertical
sampling is important. Data can be obtained from the
[Climate Data Store](https://cds.climate.copernicus.eu/).
Choose horizontal resolution, temporal sampling and target pressure
levels for the scientific application.

### Interpolation to pressure levels

For ERA5 model-level input, use MPTRAC's internal conversion described
above (set 6 is a suitable target grid), or prepare pressure-level
files externally using [CDO](https://code.mpimet.mpg.de/projects/cdo).
For external conversion, merge the surface and model-level data and
use `ml2pl` with the desired target pressures in Pa. For example,
the following illustrates the conversion on a small pressure grid
(not a recommended grid for production trajectory calculations):

```bash
cdo -P 8 merge 2020010100_sf.grb 2020010100_ml.grb merge.grib
cdo -P 8 -a -f nc -t ecmwf ml2pl,104445,100000,85000,50000,10000,1000 \
    -selname,lnsp,z,t,u,v,w,q,o3 merge.grib era5_2020_01_01_00.nc
```

Include the additional fields required by the intended physics.
For production runs, select a sufficiently dense pressure grid
covering the full vertical domain, including near-surface pressures
above 1013.25 hPa where needed.

### Other meteorological data sets

- [MERRA-2](https://gmao.gsfc.nasa.gov/reanalysis/MERRA-2/)
- [JRA-3Q and JRA-55](https://jra.kishou.go.jp/)
- [NCEP/NCAR Reanalysis 1](https://psl.noaa.gov/data/gridded/data.ncep.reanalysis.html)
- GFS forecasts

## Scripts to assist data download and preparation

The repository's [projects/meteo](https://github.com/slcs-jsc/mptrac/tree/master/projects/meteo)
directory contains example download and preprocessing scripts. Access
to the data providers and external conversion tools such as CDO may
be required.

## MeteoCloud data archive in Jülich

For registered users and collaboration partners at the Jülich
Supercomputing Centre, Germany, a number of meteorological data sets
are readily available for MPTRAC in netCDF file format. The data sets
are stored in the
[MeteoCloud data archive](https://datapub.fz-juelich.de/slcs/meteocloud)
in Jülich. Please contact us in order to inquire about getting access
to the data.

## Interoperability with CLaMS data

CLaMS input uses a different file naming and field convention.
See [vertical transport coordinates](diabatic-transport.md#set-up-for-diabatic-transport-calculations)
for the configuration.
