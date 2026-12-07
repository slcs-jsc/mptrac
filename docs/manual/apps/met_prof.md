# met_prof

`met_prof` extracts vertical profiles of meteorological fields.
Samples over the configured horizontal grid and input snapshots
are combined into mean profiles.

```bash
./met_prof <ctl> <prof.tab> <met0> [<met1> ...]
```

Set optional parameters in the control file; trailing arguments are
meteorological input file names.

| Parameter | Purpose | Default |
| --- | --- | --- |
| `PROF_Z0`, `PROF_Z1` | Log-pressure altitude bounds [km] | -999, -999 |
| `PROF_DZ` | Vertical spacing [km] | -999 |
| `PROF_LON0`, `PROF_LON1` | Longitude bounds [deg] | 0, 0 |
| `PROF_DLON` | Longitude spacing [deg] | -999 |
| `PROF_LAT0`, `PROF_LAT1` | Latitude bounds [deg] | 0, 0 |
| `PROF_DLAT` | Latitude spacing [deg] | -999 |

For example, set the following parameters in `prof.ctl` to calculate
a profile from global data with 1 km vertical spacing and 1° horizontal
sampling:

```text
PROF_LON0 = -180
PROF_LON1 = 180
PROF_LAT0 = -90
PROF_LAT1 = 90
PROF_DLON = 1
PROF_DLAT = 1
PROF_Z0 = 0
PROF_Z1 = 25
PROF_DZ = 1
```

```bash
./met_prof prof.ctl prof.tab era5_2017_01_08_17.nc
```
