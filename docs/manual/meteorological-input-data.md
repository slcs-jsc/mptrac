# Meteorological input data

MPTRAC requires time-resolved meteorological fields to calculate
trajectories and drive its physical parameterizations. The usual input
is a series of netCDF files on a rectilinear horizontal grid, with
either pressure levels or native model levels.

MPTRAC workflows distinguish source data from prepared input files and
from the internal meteorological fields used during trajectory integration.
The following sections describe these steps and optional storage optimizations.

## Meteorological data sources

MPTRAC has been used with ERA5, ERA-Interim, MERRA-2, JRA-3Q, JRA-55,
NCEP/NCAR and NCEP/DOE reanalyses, and GFS, IFS and AIFS forecasts.
Prepare the data according to the input conventions described below.

### ERA5

[ERA5](https://confluence.ecmwf.int/pages/viewpage.action?pageId=611555221)
provides hourly global fields on 137 model levels. For trajectory
calculations, model-level data are preferable where fine vertical
sampling is important. Data can be obtained from the
[Climate Data Store](https://cds.climate.copernicus.eu/).
Choose horizontal resolution, temporal sampling and target pressure
levels for the scientific application.

### Other meteorological data sets

- [ERA-Interim](https://confluence.ecmwf.int/spaces/CKB/pages/155337848/ERA-Interim+documentation)
- [MERRA-2](https://gmao.gsfc.nasa.gov/reanalysis/MERRA-2/)
- [JRA-3Q and JRA-55](https://www.data.jma.go.jp/jra/html/)
- [NCEP/NCAR Reanalysis 1](https://psl.noaa.gov/data/gridded/data.ncep.reanalysis.html)
- [NCEP/DOE Reanalysis 2](https://psl.noaa.gov/data/gridded/data.ncep.reanalysis2.html)
- [GFS forecasts](https://nomads.ncep.noaa.gov/)
- [IFS and AIFS forecasts (ECMWF Open Data)](https://www.ecmwf.int/en/forecasts/datasets/open-data)

### Access to prepared data

The repository's [projects/meteo](https://github.com/slcs-jsc/mptrac/tree/master/projects/meteo)
directory contains example download and preprocessing scripts. Access
to the data providers and external conversion tools such as CDO may
be required.

JSC users and collaboration partners can also access prepared MPTRAC
input data through the [MeteoCloud data archive](https://datapub.fz-juelich.de/slcs/meteocloud)
in Jülich, subject to access permissions.

CLaMS input uses a different file naming and field convention.
See [vertical transport coordinates](diabatic-transport.md#set-up-for-diabatic-transport-calculations)
for the configuration.

## Input files and configuration

### File naming and temporal coverage

Specify the file prefix with `METBASE` and the interval between
meteorological snapshots in seconds with `DT_MET` (default 3600 s).
For example, hourly ERA5 input can be configured as

```text
METBASE = meteo/era5
DT_MET = 3600
MET_TYPE = 0
```

The corresponding files are named
`meteo/era5_YYYY_MM_DD_HH.nc`, with one snapshot per file in UTC.
The standard netCDF reader determines validity time from the file name.
The naming convention has hourly resolution. Supply consecutive
snapshots covering the simulation interval, including the surrounding
meteorological times needed for interpolation.

### Supported file formats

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

### Dimensions and coordinate variables

For the default `MET_CONVENTION=0`, three-dimensional fields use
dimensions `(level, lat, lon)`, optionally preceded by a singleton time
dimension. Surface fields use the corresponding horizontal dimensions.
`MET_CONVENTION=1` supports the alternative dimension order
`(lon, lat, level)`, also with an optional leading time dimension.
The coordinate variables are `lon` and `lat`, in degrees. Use regularly
spaced, strictly increasing longitudes and monotonic latitudes within
−90° to 90°. For pressure-level netCDF input, the vertical coordinate is in Pa.
Pressure levels must be finite and strictly descending after input
conversion. The internal grid needs at least two points
in each direction. Consecutive snapshots must have matching grid
dimensions and coordinates, strictly increasing validity times, and
matching native-level counts when native-level interpolation is used.

### Horizontal grids

Both common longitude conventions are supported for global meteorological
input: −180° to 180° and 0° to 360°. Use a strictly increasing longitude
axis and preferably omit the duplicate cyclic endpoint (e.g., use
−180° to 179° or 0° to 359° on a 1° grid). For global netCDF input,
MPTRAC adds the periodic endpoint as needed. Particle longitudes are
normalized to the interval −180° inclusive to 180° exclusive during
trajectory integration and mapped to the meteorological longitude grid
for interpolation. Use the same input grid convention for all snapshots.

### UTM-grid input data

For special-purpose local applications, MPTRAC can also read meteo data on
a regular UTM grid. This mode is enabled with `MET_COORD_TYPE = 1`. In this
case, the horizontal coordinate variables in the netCDF files are expected
to be `x` and `y`, given as UTM easting and northing in metres, instead of
`lon` and `lat` in degrees. ASCII air parcel input and output files then use the
same UTM coordinates in columns 3 and 4.

The UTM-grid mode is intended for particle dispersion on high-resolution CFD
model grids. Many diagnostics and physical parameterizations assume geographic
coordinates. For UTM runs, `MET_UTM_REF_LAT` and `MET_UTM_REF_LON`
provide representative geographic reference coordinates in degrees for
climatological and solar-geometry calculations. MPI spatial domain
decomposition is currently restricted to geographic grids.

Supplied potential vorticity (PV) is retained on both geographic and UTM
grids. Internal PV calculation is restricted to geographic grids; absent
PV in UTM netCDF input is represented by `NaN`.

### Meteorological variables and units

The following table summarizes common input variable names (lowercase
aliases are also accepted) and expected units:

| Field | Variables | Input units |
| --- | --- | --- |
| Temperature | `T` | K |
| Horizontal wind | `U`, `V` | m/s |
| Pressure tendency | `W`, `OMEGA` | Pa/s |
| Surface pressure | `PS`, `SP` | Pa |
| Logarithm of surface pressure | `LNSP` | Natural logarithm of pressure in Pa |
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

### Required fields and input conventions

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

### Native-level pressure definitions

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

### Target pressure levels

For native model-level input, select target pressure levels with
`MET_PRESS_LEVEL_DEF` or provide
`MET_NP` and `MET_P[i]` in hPa, ordered from highest to lowest
pressure. The model-level reader interpolates fields onto these levels
for the pressure-based physics modules. Native-level winds are retained
for the supported native-coordinate advection schemes. See
[vertical transport coordinates](diabatic-transport.md) for selecting
the advection mode.

### Predefined pressure level sets

The `MET_PRESS_LEVEL_DEF` parameter allows selection from several
predefined vertical pressure level sets, based on [ECMWF model level
definitions](https://confluence.ecmwf.int/display/UDOC/Model+level+definitions). Additional
near-surface levels extend to approximately 1045 hPa to cover regions
with high surface pressure.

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

## Meteorological data preprocessing

### Data preparation and conversion

Use [met_conv](apps/met_conv.md) to convert meteorological files between supported formats. Retain the original native-level data if native-coordinate advection is required.

### ERA5 model-level conversion

For ERA5 model-level input, use MPTRAC's internal conversion described
in the preceding section (set 6 is a suitable target grid), or prepare pressure-level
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

### Derived meteorological fields

NetCDF and GRIB preprocessing fills below-surface fields and derives diagnostics where enabled.

## Interpolation and preprocessing

### Spatial and temporal interpolation

For ordinary pressure-level fields, MPTRAC uses linear interpolation
in pressure, longitude, latitude and time (bilinear in space for
surface fields). Latitude is clipped to the input extent, and
longitude is adjusted to the geographic grid convention. UTM
horizontal interpolation is clipped to the grid extent. Geographic
regional longitude coverage must be chosen carefully; adjusting
longitude does not ensure that a parcel is inside a regional grid.

### Boundary and missing-value handling

Pressure and time interpolation can extrapolate when queried outside
the sampled interval. In contrast, the initial conversion from native
model levels to pressure levels clips the target pressure to the
column endpoints before interpolation. Choose input coverage and timestep to minimize extrapolation.

For 2-D fields, if a spatial interpolation stencil contains a
nonfinite value, the nearest grid point is selected. If either of the
two time-interpolated values is nonfinite, the nearer time is selected.
This does not guarantee a finite result. The ordinary 3-D interpolator
does not replace missing values in its stencil. Native-level
interpolation first locates the vertical coordinate in the surrounding
columns and interpolates the native-level surfaces in space and time.

## Compression of meteorological data

### MPTRAC binary and compressed formats

The supported native formats are listed under [input files and configuration](#input-files-and-configuration). The packed format (PCK) uses lossy integer packing and can be combined with Zstandard using `MET_PCK_ZSTD=1` on both writes and reads. Standalone Zstandard and LZ4 provide lossless compression; ZFP and SZ3 offer configurable lossy compression. Validate lossy settings for the intended application. These prepared files do not retain native-level fields.

### NetCDF compression and quantization

When preparing meteorological netCDF files with [met_conv](apps/met_conv.md),
`MET_NC_LEVEL` selects compression for meteorological variables.
The default `0` disables compression. Levels `1` through `9`
use zlib with shuffle; levels `-1` through `-22` use netCDF Zstandard at
the corresponding positive level. Out-of-range levels are rejected while
reading the control settings. Zstandard and Granular BitRound quantization
require the default `NC4_FILTERS=1` build and a compatible netCDF library.
Build with `NC4_FILTERS=0` for older libraries and for `STATIC=1` builds:
the dynamically loaded Zstandard filter links shared HDF5, which is
incompatible with the statically linked HDF5 in these builds. Uncompressed
output and zlib with shuffle remain available. MPTRAC's `ZSTD=1` build option
controls a separate meteorological file format. `MET_NC_QUANT[i]` sets the number
of significant decimal digits for Granular BitRound quantization of each 3-D
meteorological field (0 disables it). Indices follow the ZFP/SZ3 `METVAR` order:
0=Z, 1=T, 2=U, 3=V, 4=W, 5=PV, 6=H2O, 7=O3, 8=LWC, 9=RWC, 10=IWC, 11=SWC,
12=CC. The netCDF writer does not output the 3-D Z or PV fields. Every index
defaults to 0. Use `MET_NC_QUANT[*]` to set all indices; list individual
`MET_NC_QUANT[i]` settings before `[*]` when combining them, because the first
matching setting is used. Quantization is independent of the compression
setting. All 2-D meteorological fields remain unquantized; zlib and Zstandard
still compress them losslessly.

Configuration compatibility: the former scalar `MET_NC_QUANT = N` setting is
no longer read. Replace it with `MET_NC_QUANT[*] = N`; omit the setting to
disable quantization for every field.

Requesting either optional feature without `NC4_FILTERS=1` stops with an
error.

### Compression benchmark

A local benchmark using one global 0.3-degree ERA5 model-level time step
(1200 x 601 horizontal points, 137 input model levels, converted to MPTRAC
pressure-level meteorology) gave the following results on an Intel
Core i7-1365U notebook with four OpenMP threads:

| netCDF setting | Size (GB) | Write (s) | Read (s) |
| --- | ---: | ---: | ---: |
| Uncompressed | 4.42 | 10.4 | 21.4 |
| zlib 1 | 1.79 | 112.5 | 45.1 |
| zlib 9 | 1.73 | 586.1 | 42.2 |
| Zstandard 1 | 2.15 | 39.2 | 25.3 |
| Zstandard 3 | 2.11 | 62.1 | 26.3 |
| Zstandard 9 | 2.10 | 121.7 | 26.4 |
| Zstandard 3 + quantization (5 digits) | 1.56 | 98.8 | 30.4 |

Times are medians of three end-to-end `met_conv` conversions per
direction with potentially warm filesystem caches, not isolated codec
throughputs. The uncompressed binary reference was 5.21 GB. All tested
lossless netCDF filter settings preserved stored fields exactly against
the uncompressed netCDF reference. Higher Zstandard levels provided
little additional size reduction in this case. Results depend on the
dataset, hardware, software stack, and access pattern; see
[issue #42](https://github.com/slcs-jsc/mptrac/issues/42) for details.

Quantization is lossy and does not substantially reduce file size without
a compression filter. Small changes in primary meteorological fields can
also cause much larger differences in recomputed threshold-based
diagnostics (e.g., tropopause and convection diagnostics), including
changes in validity masks. Validate the precision for the intended
scientific application before enabling quantization. The benchmark did
not validate trajectory or dispersion accuracy. Defaults remain unchanged.

### Choosing a compression setting

For meteorological data, `MET_NC_LEVEL=-1` is a useful
starting point for fast, lossless netCDF compression when the Zstandard
filter is available. If portability without an additional filter is more
important, use `MET_NC_LEVEL=1` (zlib with shuffle).
Every reader of Zstandard-filtered files, including external analysis
tools, must have access to a compatible HDF5 filter plugin. See
[installation](installation.md) for `NC4_FILTERS` and `HDF5_PLUGIN_PATH`.
The combination was tested with netCDF-C 4.9.2 and HDF5 1.10.10;
the actual requirement is a compatible library providing the optional
APIs and a working filter, not a version number alone.

In the same benchmark, PCK with Zstandard achieved a file-size ratio of
2.98 relative to the uncompressed MPTRAC binary, with substantially faster
readback than compressed netCDF. Standalone ZFP and SZ3 achieved higher
ratios (32.46 and 27.78) with the tested lossy precision settings; these
are not equal-accuracy comparisons. Choose native formats for efficient
MPTRAC workflows and netCDF where interoperability is important.
