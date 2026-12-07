# met_subgrid

`met_subgrid` calculates grid-scale standard deviations of wind
components from pairs of meteorological snapshots, as used in the
[subgrid-scale wind parameterization](../model-physics.md#subgrid-scale-wind-fluctuations).

```bash
./met_subgrid <ctl> <subgrid.tab> <met0> <met1> [<met0b> <met1b> ...]
```

Specify the meteorological settings in the control file and supply
input snapshots in pairs. The ASCII output contains eight columns:

| Column | Content | Unit |
| --- | --- | --- |
| 1 | Time | s since 2000-01-01 00:00 UTC |
| 2 | Log-pressure altitude | km |
| 3 | Longitude | deg |
| 4 | Latitude | deg |
| 5 | Zonal wind standard deviation | m/s |
| 6 | Meridional wind standard deviation | m/s |
| 7 | Vertical velocity standard deviation | m/s |
| 8 | Number of data points | 1 |
