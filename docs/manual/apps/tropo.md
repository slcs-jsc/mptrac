# tropo

`tropo` creates a netCDF tropopause dataset from one or more
meteorological snapshots. It calculates the cold-point, dynamical,
first WMO and second WMO tropopause for each snapshot.

```bash
./tropo <ctl> <tropo.nc> <met0> [<met1> ...]
```

Set the following parameters in the control file:

| Parameter | Purpose | Default |
| --- | --- | --- |
| `MET_TROPO_PV` | Dynamical tropopause PV threshold [PVU] | 3.5 |
| `MET_TROPO_THETA` | Potential-temperature threshold for the dynamical tropopause [K] | 380 |
| `TROPO_LON0`, `TROPO_LON1` | Longitude bounds [deg] | -180, 180 |
| `TROPO_DLON` | Longitude spacing [deg] | -999 |
| `TROPO_LAT0`, `TROPO_LAT1` | Latitude bounds [deg] | -90, 90 |
| `TROPO_DLAT` | Latitude spacing [deg] | -999 |
| `TROPO_H2O` | Include water vapor VMR | 1 |
| `TROPO_O3` | Include ozone VMR | 1 |

Nonpositive grid spacings use the meteorological input spacing.
The tool calculates all four tropopause definitions regardless of
the configured `MET_TROPO` value. Specify input files in chronological order.

Example control file:

```text
TROPO_DLON = 6
TROPO_DLAT = 3
```

Example call:

```bash
./tropo tropo.ctl tropo.nc ei_2011_06_05_00.nc ei_2011_06_06_00.nc
```

See [Tropopause data](../tropopause-data.md) for the scientific
background and further processing.
