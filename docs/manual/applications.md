# Applications and workflows

## Applications

MPTRAC provides command-line applications for trajectory calculations,
particle initialization and analysis, meteorological preprocessing and
tropopause diagnostics. All applications accept `-h` and `--help`.

### Trajectory calculations

| App | Purpose |
| --- | --- |
| [trac](apps/trac.md) | Run forward or backward trajectory calculations. |

### Atmospheric particle data

| App | Purpose |
| --- | --- |
| [atm_init](apps/atm_init.md) | Create atmospheric particle files with initial trajectory seeds. |
| [atm_split](apps/atm_split.md) | Resample particle sets, optionally perturbing positions and assigning mass. |
| [atm_select](apps/atm_select.md) | Extract subsets of atmospheric particle data, such as individual trajectories. |
| [atm_stat](apps/atm_stat.md) | Calculate statistics for atmospheric particle data. |
| [atm_dist](apps/atm_dist.md) | Calculate transport deviations between trajectory sets. |
| [atm_conv](apps/atm_conv.md) | Convert atmospheric particle data between supported file formats. |
| [atm2grid](apps/atm2grid.md) | Convert atmospheric particle data to gridded output. |

### Meteorological data

| App | Purpose |
| --- | --- |
| [met_conv](apps/met_conv.md) | Convert meteorological data between supported file formats. |
| [met_check_dt](apps/met_check_dt.md) | Check model time-step constraints for meteorological data. |
| [met_lapse](apps/met_lapse.md) | Calculate lapse-rate statistics from meteorological data. |
| [met_map](apps/met_map.md) | Extract maps from meteorological data. |
| [met_prof](apps/met_prof.md) | Extract vertical profiles from meteorological data. |
| [met_sample](apps/met_sample.md) | Sample meteorological data at atmospheric particle locations. |
| [met_spec](apps/met_spec.md) | Perform spectral analysis of meteorological temperature fields. |
| [met_subgrid](apps/met_subgrid.md) | Calculate subgrid-scale wind and vertical velocity statistics. |
| [met_zm](apps/met_zm.md) | Extract zonal means from meteorological data. |
| [cape](apps/cape.md) | Add CAPE data to meteorological netCDF files. |
| [sedi](apps/sedi.md) | Calculate sedimentation velocities for aerosol or cloud particles. |
| [tnat](apps/tnat.md) | Calculate polar stratospheric cloud formation temperatures. |
| [wind](apps/wind.md) | Create synthetic meteorological wind fields for test cases. |

### Tropopause data

| App | Purpose |
| --- | --- |
| [tropo](apps/tropo.md) | Create tropopause data sets from meteorological data. |
| [tropo_clim](apps/tropo_clim.md) | Calculate climatological statistics from tropopause data. |
| [tropo_sample](apps/tropo_sample.md) | Sample tropopause data at atmospheric particle locations. |
| [tropo_zm](apps/tropo_zm.md) | Extract zonal means from tropopause data. |

### Time conversion

| App | Purpose |
| --- | --- |
| [day2doy](apps/day2doy.md) | Convert a calendar date to day of year. |
| [doy2day](apps/doy2day.md) | Convert day of year to a calendar date. |
| [jsec2time](apps/jsec2time.md) | Convert MPTRAC seconds since 2000-01-01, 00:00 UTC to UTC time. |
| [time2jsec](apps/time2jsec.md) | Convert UTC time to MPTRAC seconds since 2000-01-01, 00:00 UTC. |

Please see the
[list of files in the Doxygen manual](https://slcs-jsc.github.io/mptrac/doxygen/files.html)
for the source-code reference of all apps and tools.

## Workflows

The applications can be combined in shell scripts. A typical trajectory
workflow creates initial particles with [atm_init](apps/atm_init.md),
optionally resamples them with [atm_split](apps/atm_split.md), and runs
[trac](apps/trac.md). The control file specifies particle quantities,
meteorological input, physics and output.

The [Quickstart](quickstart.md) describes a complete example that creates
its own control file and uses the bundled meteorological test data.
Its [run.sh](https://github.com/slcs-jsc/mptrac/blob/master/projects/example/run.sh)
shows the commands and how the work directory list is passed to `trac`.
Use the linked application pages when adapting individual steps.

Additional example resources are available under
[projects](https://github.com/slcs-jsc/mptrac/tree/master/projects),
including Python analysis scripts and ParaView visualization examples.
See [meteorological input data](meteorological-input-data.md) for data
download and preparation.
