# atm_dist

This application calculates the transport deviations of trajectories.

```bash
./atm_dist <ctl> <dist.tab> <param> <atm1a> <atm1b> [<atm2a> <atm2b> ...]
```
The required arguments to run atm_dist are as follows:
* ctl: is the control (.ctl) file of the trajectory simulation  
* dist.tab: the output file where the deviations should be written into  
* param: the deviation parameters to be calculated, for example `absdev`.
* atm1a and atm1b: the trajectory files that should be compared

Particles are compared pairwise by record position; supply matching
particle sets in the same order and matching snapshot times. Horizontal
deviations are distances in kilometres, whereas vertical and quantity
deviations are signed differences. Supply file pairs in trajectory order
when calculating relative deviations based on cumulative path lengths.

The simulation time is inferred from the input atmospheric filenames.
For time-stamped particle files, the expected filename pattern is
`..._YYYY_MM_DD_HH_MM_SS.tab` or the corresponding binary/netCDF
variant.

Statistical parameters that can be calculated are:

* mean
* stddev
* min
* max
* skew
* kurt
* absdev
* median
* mad

The statistics are calculated with the GNU Scientific Library. More information on the [GNU Scientific Library statistics functions](https://www.gnu.org/software/gsl/doc/html/statistics.html) can be found on their webpage.

An example command line for running atm_dist looks like as follows:

```
./atm_dist trac.ctl dist_absdev.tab absdev traj_sim1_2017_01_01_00_00_00.tab traj_sim2_2017_01_01_00_00_00.tab
```

Set optional filters in the control file, not after the input file pairs:

| Parameter | Purpose | Default |
| --- | --- | --- |
| `DIST_LAT0`, `DIST_LAT1` | Latitude bounds [deg] | -1000, 1000 |
| `DIST_LON0`, `DIST_LON1` | Longitude bounds [deg] | -1000, 1000 |
| `DIST_Z0`, `DIST_Z1` | Log-pressure altitude bounds [km] | -1000, 1000 |
| `DIST_ENS` | Ensemble selection | -999 |
| `DIST_ZSCORE` | Positive threshold for filtering outliers in horizontal and vertical deviations | -999 |
| `DIST_REL_MIN[iq]` | Minimum sum of absolute quantity values for a valid relative difference | 0 |

Relative quantity differences are percentages, normalized by the mean
of the absolute values in the two files. Values with a denominator
at or below the configured threshold are excluded from relative statistics.
