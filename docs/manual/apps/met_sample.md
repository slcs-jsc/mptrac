# met_sample

`met_sample` interpolates meteorological fields to the times and
positions in a particle input file and writes an ASCII table.

```bash
./met_sample <ctl> <sample.tab> <atm_in> [KEY VALUE ...]
```

Configure meteorological input with `METBASE`, `DT_MET` and
`MET_TYPE` as described under [meteorological input data](../meteorological-input-data.md).
The input locations use the [particle file format](../model-output-data.md#particle-data).

| Parameter | Purpose | Default |
| --- | --- | --- |
| `SAMPLE_GEOPOT` | Interpret input altitude as geopotential height rather than log-pressure altitude for interpolation | 0 |
| `SAMPLE_GRID_TIME` | Insert blank lines when time changes | 0 |
| `SAMPLE_GRID_Z` | Insert blank lines when altitude changes | 0 |
| `SAMPLE_GRID_LON` | Insert blank lines when longitude changes | 0 |
| `SAMPLE_GRID_LAT` | Insert blank lines when latitude changes | 0 |

The grid flags format the output for plotting; they do not resample the
input positions onto a new grid. This tool samples meteorological fields,
not the simulated tracer (see [Sample data](../model-output-data.md#sample-data)
for tracer sampling).

Example:

```bash
./met_sample sample.ctl sampled.tab locations.tab
```
