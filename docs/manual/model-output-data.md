# Model output data

MPTRAC provides particle and gridded output, mass budgets, radionuclide
deposition inventories, verification scores (CSI), ensemble statistics,
profiles, samples, station records, and VTK output. The available file
formats depend on the output type: ASCII tables are convenient for
inspection, while binary and netCDF formats are available for selected
outputs and can reduce I/O costs. VTK supports visualization in ParaView.

## Output configuration and scheduling

Each output type is enabled by specifying a file basename in the control
file. All outputs are disabled by default (`-`). The basename normally
sets the file name without its extension or the prefix of a series of
files. For example, `ATM_BASENAME = atm` and `ATM_DT_OUT = 3600` request
hourly particle output. CLaMS trajectory output uses its own file names.

| Output type | Basename parameter |
| --- | --- |
| Particle | `ATM_BASENAME` |
| Gridded | `GRID_BASENAME` |
| Mass budget | `BUDGET_BASENAME` |
| Radionuclide deposition | `DEPO_BASENAME` |
| CSI | `CSI_BASENAME` |
| Ensemble | `ENS_BASENAME` |
| Profile | `PROF_BASENAME` |
| Sample | `SAMPLE_BASENAME` |
| Station | `STAT_BASENAME` |
| VTK | `VTK_BASENAME` |

For periodic output, the corresponding time interval (`ATM_DT_OUT`,
`GRID_DT_OUT`, `BUDGET_DT_OUT`, `DEPO_DT_OUT`, `CSI_DT_OUT`,
`ENS_DT_OUT`, or `VTK_DT_OUT`) must be finite and positive, in seconds.
Choose intervals that are integer multiples of `DT_MOD`; incompatible
intervals produce warnings. Disabled outputs do not require a valid
interval. Periodic outputs are scheduled at absolute model times that
are multiples of their output interval, not relative to the release time.
Enabled snapshot outputs also write at `T_STOP`, subject to
the availability of observations for CSI.

Profile and sample output instead follow the times in their observation
files. Station output records particle encounters within the configured
time range.

CSI, profile, sample, and station output assign observations or encounters
to model steps using half-open time windows. When the final step is shorter
than `DT_MOD`, adjacent windows meet at the midpoint between their model
times, avoiding duplicate assignment.

For domain-decomposed simulations, consult [output from domain-decomposed
runs](parallelization.md#output-from-domain-decomposed-runs) before combining
results from different ranks.

`MET_DT_OUT` controls sampling of meteorological quantities along particle
trajectories rather than file output. Nonpositive values disable sampling;
a nonfinite value is rejected when such quantities are configured.

For netCDF output, `MET_NC_LEVEL`, `ATM_NC_LEVEL`, and `GRID_NC_LEVEL`
select compression for meteorological, particle, and grid variables,
respectively. The default `0` disables compression. Levels `1` through `9`
use zlib with shuffle; levels `-1` through `-22` use netCDF Zstandard at
the corresponding positive level. Out-of-range levels are rejected while
reading the control settings. Zstandard and Granular BitRound quantization
require the default `NC4_FILTERS=1` build and a compatible netCDF library.
Build with `NC4_FILTERS=0` for older libraries and for `STATIC=1` builds:
the dynamically loaded Zstandard filter links shared HDF5, which is
incompatible with the statically linked HDF5 in these builds. Uncompressed
output and zlib with shuffle remain available. MPTRAC's `ZSTD=1` build option
controls a separate meteorological file format. Positive
`MET_NC_QUANT`, `ATM_NC_QUANT`, and `GRID_NC_QUANT` settings apply
Granular BitRound quantization independently of the compression setting.
Requesting either optional feature without `NC4_FILTERS=1` stops with an
error.


### Choosing a compression setting

For meteorological data, `MET_NC_LEVEL=-1 MET_NC_QUANT=0` is a useful
starting point for fast, lossless netCDF compression when the Zstandard
filter is available. If portability without an additional filter is more
important, use `MET_NC_LEVEL=1 MET_NC_QUANT=0` (zlib with shuffle).
Every reader of Zstandard-filtered files, including external analysis
tools, must have access to a compatible HDF5 filter plugin. See
[installation](installation.md) for `NC4_FILTERS` and `HDF5_PLUGIN_PATH`.
The combination was tested with netCDF-C 4.9.2 and HDF5 1.10.10;
the actual requirement is a compatible library providing the optional
APIs and a working filter, not a version number alone.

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

## Particle data

Particle output records the time, position, and configured quantities of
each air parcel. It is suitable for trajectory analysis and subsequent
particle-based processing, but can be large for simulations with many parcels.

The air parcel output is configured using the `ATM_*` control
parameters. `ATM_TYPE` selects the input format and `ATM_TYPE_OUT` selects the output
format. If `ATM_TYPE_OUT` is not specified, the output uses `ATM_TYPE`.
Except for CLaMS trajectory output (`ATM_TYPE_OUT=3`), particle files
follow the pattern `<ATM_BASENAME>_YYYY_MM_DD_HH_MM_SS.<ext>`.

Particle files include ensemble and particle IDs when configured. They are
particle-state output, not complete numerical checkpoints: persistent turbulent velocities, random
generator state, internal timestep and output scheduling state, ground
deposition inventories, and other diagnostic history are not all stored.
Continuing from a particle file therefore need not reproduce an uninterrupted
simulation exactly, especially with stochastic or history-dependent processes.

ASCII particle files contain particle time (seconds since 2000-01-01
00:00 UTC), log-pressure altitude, longitude and latitude (degrees),
followed by the configured quantities in `QNT_NAME` order. For UTM runs,
the horizontal coordinates are easting and northing in metres.

The second column contains the log-pressure altitude

$
z = H_0 \ln\left(\frac{P_0}{p}\right),
$

where $p$ is pressure, $H_0$ is the fixed scale height of 7 km,
and $P_0$ is the reference pressure of 1013.25 hPa. Conversely,
ASCII input is converted to pressure using $p = P_0 \exp(-z / H_0)$. This log-pressure altitude
is derived from pressure and is not a geometric or geopotential height. Binary
and netCDF particle files store pressure directly.

| ATM_TYPE_OUT | output format                                |
|----------|----------------------------------------------|
| 0        | ASCII (default)                              |
| 1        | binary                                       |
| 2        | netCDF                                       |
| 3        | netCDF (CLaMS: trajectory and position file) |
| 4        | netCDF (CLaMS: position file)                |

CLaMS position and trajectory output write the standard `ZETA` coordinate.
With `ADVECT_VERT_COORD=1`, configure `zeta`; the prognostic value is also
written to the final initialization file for restart. In other advection modes,
configure `zeta_d`; its diagnostic value is written as `ZETA`. MPTRAC reports
an error if the required quantity is absent. When either diagnostic coordinate
is configured, meteorological diagnostics are refreshed at atmospheric output
times even if `MET_DT_OUT` requests less frequent sampling.
The one-dimensional `time` coordinate in a CLaMS trajectory file and its
final initialization file gives the common output snapshot time. Particle
release times are not represented by that coordinate.

## Gridded data

Gridded output aggregates particles on a regular longitude × latitude ×
log-pressure altitude grid. Particle mass is used to calculate column density (mass divided by
horizontal cell area). With meteorological temperature and a positive
`MOLMASS`, MPTRAC also estimates implicit volume mixing ratio (VMR)
using air density at the cell centre and the layer thickness. This is
a layer-mean approximation, not an integral of air mass over the layer.
If the particle quantity `vmr` is configured, its cell mean is reported
separately.

A single vertical layer can represent a total column over the selected
altitude range. A single longitude cell spanning the full longitude range can be used
to calculate zonal statistics.
The `GRID_*` parameters define the grid and output settings. `GRID_TYPE`
selects ASCII or netCDF; files follow the pattern
`<GRID_BASENAME>_YYYY_MM_DD_HH_MM_SS.<ext>`.

Geographic rectangular output grids (`GRID_*`, `CSI_*`, and `PROF_*`) use
longitudes from -180° to 180°; a global grid may span the full range.
Regional grids crossing the dateline are not supported by these bounds.
This restriction does not change the longitude convention of meteorological
input grids or domain decomposition.

With `GRID_KERNEL`, reported quantity means and standard deviations use
kernel weights normalized by their sum in each cell. The particle count
remains unweighted, while column density uses the weighted mass sum.
Cells with no positive total kernel weight have undefined quantity statistics.
Kernels describe relative vertical sensitivity: input weights are scaled to
`max(K)=1`, linearly interpolated between tabulated heights, and held at the
nearest endpoint value outside that range. Uniform positive rescaling of the
input kernel cancels in the normalization. Rescaling the *internal* weights
would leave weighted means and population standard deviations unchanged, but
would scale weighted mass sums, column densities, and implicit VMR. Their
values therefore depend on the normalized kernel shape and amplitude, not
the absolute scale of the supplied weights. Such column densities do not by
themselves represent an absolutely calibrated instrument response. The same normalized
amplitude affects kernel-weighted Sample VMR and CSI forecasts.

`GRID_SPARSE=1` writes only ASCII cells with positive implicit mass-derived
VMR; it does not mean all cells containing particles. A populated cell with
zero mass, or with other quantities but no positive implicit VMR, is omitted.
Without meteorological data, implicit VMR may be unavailable, so standalone
`atm2grid` can omit populated cells in sparse ASCII output. NetCDF grid output
does not apply this sparse filter.

| GRID_TYPE | output format   |
|-----------|-----------------|
| 0         | ASCII (default) |
| 1         | netCDF          |

## Mass budget data

The mass budget output provides a compact time series of the tracer mass in
the active air parcels and the cumulative mass losses tracked by the chemistry,
deposition, and decay modules. It is enabled with `BUDGET_BASENAME`;
`BUDGET_DT_OUT` controls the output interval in seconds and defaults to 86400.
Records at the scheduled output times are appended to `<BUDGET_BASENAME>.tab`. The output requires the
particle quantity `m`.

Each row contains time, ensemble ID, number of active air parcels, total mass,
the six optional `mloss_*` sums, total tracked mass loss, and accounted mass.
Unavailable `mloss_*` quantities are written as `NaN`; total tracked mass loss
sums the loss quantities that are available. Accounted mass is the sum of the
current mass and total tracked mass loss. With `NENS > 0`, the file contains an
additional row for each ensemble; ensemble ID -999 denotes the total over all
active air parcels. Domain-decomposed runs write the local budget of each
subdomain. Global budgets can be obtained by summing the corresponding columns
across subdomain files.

## Radionuclide deposition data

The radionuclide deposition output contains cumulative ground inventories for
Pb-210, Be-7, Cs-137, and aerosol-bound I-131. Values are activity densities
in Bq m$^{-2}$ at the output validity time. When `RADIO_DECAY=1`, both airborne
and deposited activities use the same radionuclide half-lives. The horizontal
grid is defined by `GRID_LON0`, `GRID_LON1`, `GRID_NX`, `GRID_LAT0`,
`GRID_LAT1`, and `GRID_NY`; it has no vertical dimension. `GRID_BASENAME`
need not be enabled.

Output is enabled with `DEPO_BASENAME` (default `-`) and written every
`DEPO_DT_OUT` seconds (default 86400), following the common output scheduling
rules described above. Files follow the pattern
`<DEPO_BASENAME>_YYYY_MM_DD_HH_MM_SS.<ext>`.

| DEPO_TYPE | Output format | Extension |
|-----------|---------------|-----------|
| 0 (default) | ASCII | `.tab` |
| 1 | netCDF | `.nc` |

In ASCII output, blank lines separate longitude scans for plotting with
gnuplot `pm3d`.

| Column | Content | Unit |
|--------|---------|------|
| 1 | Time | s since 2000-01-01 00:00 UTC |
| 2 | Longitude | degree east |
| 3 | Latitude | degree north |
| 4 | Grid-cell area | m$^2$ |
| 5 | Deposited Pb-210 | Bq m$^{-2}$ |
| 6 | Deposited Be-7 | Bq m$^{-2}$ |
| 7 | Deposited Cs-137 | Bq m$^{-2}$ |
| 8 | Deposited aerosol-bound I-131 | Bq m$^{-2}$ |

NetCDF files use dimensions `time`, `lat`, and `lon`. The activity variables
are `depo_pb210`, `depo_be7`, `depo_cs137`, and `depo_i131`; `area` contains
the latitude-dependent cell area. `GRID_NC_LEVEL` selects netCDF compression.

Deposited inventories are not stored in atmospheric restart files. After a
restart, deposition output begins again from zero and represents only activity
deposited during the restarted segment.

For the physics and supported configurations, see
[radionuclide decay and deposition](model-physics.md#radionuclide-decay-and-deposition).

Example:

```text
NQ = 4
QNT_NAME[0] = Apb210
QNT_NAME[1] = Abe7
QNT_NAME[2] = Acs137
QNT_NAME[3] = Ai131

RADIO_DECAY = 1
RADIO_DEPO = 1
DEPO_BASENAME = depo
DEPO_DT_OUT = 43200
DEPO_TYPE = 1

GRID_LON0 = -90
GRID_LON1 = -50
GRID_NX = 80
GRID_LAT0 = -55
GRID_LAT1 = -25
GRID_NY = 60
```

## Observation input for CSI, profile and sample data

`CSI_OBSFILE`, `PROF_OBSFILE` and `SAMPLE_OBSFILE` specify observation
files in a common format. `OBS_TYPE=0` selects ASCII with five columns:

```text
time altitude longitude latitude observation
```

Time is in seconds since 2000-01-01 00:00 UTC, altitude in kilometres
(log-pressure altitude), and horizontal coordinates in degrees.
The last column contains the observed value (its meaning depends on
the application). `OBS_TYPE=1` selects netCDF with dimension `nobs`
and variables `time`, `alt`, `lon`, `lat`, and `obs`.
Records must be sorted by nondecreasing time.

## CSI data

CSI output compares modeled column densities with observations on a regular
grid (Hoffmann et al., 2016; Heng et al., 2016). User-defined thresholds
classify predictions and observations as events or non-events, producing a
2 × 2 contingency table. MPTRAC calculates the critical success index
(CSI), probability of detection (POD), false alarm ratio (FAR), and equitable
threat score (ETS), as well as linear and rank-order correlations, bias,
root mean square difference, and mean absolute error. See Wilks (2011) for
background on verification scores. The `CSI_*` parameters configure this
output.

`CSI_DT_OUT` selects independent verification snapshots. Each row compares
observations in the half-open window centered on that output time with the
particle state at that model time. CSI statistics do not accumulate between
outputs: observations assigned to non-output steps do not contribute to later
rows. The sampled observations therefore depend on both `DT_MOD` and
`CSI_DT_OUT`. The evaluation at `T_STOP` uses only its own window, not all
observations since the previous output; a window without retained verification
points produces no row. The time-window convention is described under
[output configuration and scheduling](#output-configuration-and-scheduling).

## Ensemble data

Ensemble output summarizes groups of particles sharing a configured ensemble
index. It reports mean positions and the means and standard deviations of
selected particle quantities. For example, separate ensemble indices can
represent releases from different point sources in one simulation.
The `ENS_*` parameters configure this output. Files follow the pattern
`<ENS_BASENAME>_YYYY_MM_DD_HH_MM_SS.tab`.

## Profile data

Profile output provides vertical profiles of tracer VMR on a regular
longitude × latitude grid, together with meteorological profiles of
pressure, temperature, water vapor, and ozone. These profiles can serve
as input to radiative transfer models for comparison with satellite
observations or radiance assimilation. The `PROF_*` parameters configure
this output; `PROF_OBSFILE` specifies the observation file.

## Sample data

Sample output calculates tracer column density and VMR at specified
observation locations and times, using a horizontal search radius and a
vertical range. Computational cost grows with both the particle count and
the number of sampling locations. This output was used to sample MPTRAC
simulations at TROPOMI observations by Cai et al. (2021). The `SAMPLE_*`
parameters configure sampling; `SAMPLE_OBSFILE` specifies the observation file.

For positive `SAMPLE_DZ`, this parameter is the **vertical half-width** in
kilometres around the observation's log-pressure altitude. The output file's
sixth column retains this half-width. Particle mass within the resulting
layer and the `SAMPLE_DX` horizontal radius gives column density in kg m⁻².
The VMR divides that column density by the atmospheric air-column mass between
the layer's pressure boundaries, clipped to local surface pressure and the
meteorological model top, and multiplies by the air-to-tracer molar-mass
ratio. This also handles layers intersecting the surface or model top.
`SAMPLE_KERNEL` weights tracer mass but does not change the air-column
normalization. For `SAMPLE_DZ <= 0`, vertical filtering is disabled and the
sample VMR is undefined (`NaN`).

## Station data

Station output records particles within a horizontal search radius of a
specified station location, regardless of altitude. `STAT_LON`, `STAT_LAT`,
and `STAT_R` define the location and search radius; `STAT_T0` and `STAT_T1`
define the time range. The
optional particle quantity `stat` tracks whether a particle has already
been recorded, preventing repeat records across model steps. Without
this quantity, repeat records are possible. This output has
been used in backward-trajectory estimates of volcanic emissions
(Hoffmann et al., 2016; Wu et al., 2017, 2018). The `STAT_*` parameters
configure station output.

## VTK data

VTK (Visualization Toolkit) output stores particle positions and properties
for three-dimensional visualization. Configure it using the `VTK_*`
parameters and the common output scheduling rules above. Files are named
`<VTK_BASENAME>_NNNNN.vtk` with a sequential five-digit index. See the
[ParaView examples](https://github.com/slcs-jsc/mptrac/blob/master/projects/paraview/README.md)
for visualization instructions.
