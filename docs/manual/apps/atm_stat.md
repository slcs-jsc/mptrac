# atm_stat

Calculate air parcel statistics.

```bash
./atm_stat <ctl> <stat.tab> <param> <atm1> [<atm2> ...]
```

The simulation time is inferred from each input atmospheric filename.
For time-stamped particle files, the expected filename pattern is
`..._YYYY_MM_DD_HH_MM_SS.tab` or the corresponding binary/netCDF
variant.

Each input file produces one row. Set `STAT_Z0`, `STAT_Z1`,
`STAT_LON0`, `STAT_LON1`, `STAT_LAT0`, `STAT_LAT1` and `STAT_ENS`
in the control file to select a subset. The `param` argument selects
the statistic:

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
