# met_zm

`met_zm` calculates zonal means of meteorological fields from one or
more snapshots.

```bash
./met_zm <ctl> <zm.tab> <met0> [<met1> ...]
```

Set optional parameters in the control file; trailing arguments are
meteorological input file names.

Example control-file settings for creating a global zonal mean with a
latitude band width of 10 degrees from ERA5 data:

```
ZM_DLAT = 10
```

Example call:

```
./met_zm zm.ctl zm.tab era5_2017_01_08_17.nc
```

Set the following optional parameters in the control file:

| parameter | purpose | default |
|:-----------|:---------|---------:|
| `ZM_Z0` | Altitude range start [km] | -999 |
| `ZM_Z1` | Altitude range end [km] | -999 |
| `ZM_DZ` | Altitude interval [km]| -999 |
| `ZM_LON0` | Longitude range start [deg] | -360 |
| `ZM_LON1` | Longitude range end [deg] | 360 |
| `ZM_LAT0` | Latitude range start | -90 |
| `ZM_LAT1` | Latitude range end | 90 |
| `ZM_DLAT` | Latitude interval | -999 |

If `ZM_DZ`, `ZM_Z0` and `ZM_Z1` are left at their defaults, the
vertical output grid follows the meteorological input.
