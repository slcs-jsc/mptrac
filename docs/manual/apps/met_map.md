# met_map

`met_map` extracts horizontal maps of meteorological fields at a
specified log-pressure altitude or potential temperature. Multiple
input snapshots are averaged in time.

```bash
./met_map <ctl> <map.tab> <met0> [<met1> ...]
```

Set optional parameters in the control file; trailing arguments are
meteorological input file names.

| Parameter | Purpose | Default |
| --- | --- | --- |
| `MAP_Z0` | Log-pressure altitude [km] | 10 |
| `MAP_LON0`, `MAP_LON1` | Longitude bounds [deg] | -180, 180 |
| `MAP_DLON` | Longitude spacing [deg] | -999 |
| `MAP_LAT0`, `MAP_LAT1` | Latitude bounds [deg] | -90, 90 |
| `MAP_DLAT` | Latitude spacing [deg] | -999 |
| `MAP_THETA` | Potential temperature [K]; positive values override altitude | -999 |

Nonpositive grid spacings use the input grid spacing.

For example, set the following parameters in `map.ctl` to extract
a map on a 1° × 1° grid:

```text
MAP_DLON = 1
MAP_DLAT = 1
```

```bash
./met_map map.ctl map.tab era5_2017_01_08_17.nc
```

For compressed input, select the appropriate `MET_TYPE` as described
under [meteorological input data](../meteorological-input-data.md).
