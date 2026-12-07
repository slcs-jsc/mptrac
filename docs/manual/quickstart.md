# Quickstart

The example simulation follows the dispersion of a volcanic tracer from
the June 2011 Puyehue-Cordón Caulle eruption in Chile. It uses
meteorological test data supplied with MPTRAC and does not require
downloading additional meteorological files.

## Run the example

First build MPTRAC as described in [Installation](installation.md).
The example uses Bash and gnuplot (with PNG output support). From the
repository root, run:

```bash
cd projects/example
./run.sh
```

The script recreates its local `data/` and `plots/` directories, so
save any previous results that you wish to keep before rerunning it.

## Understand the simulation

The example represents an idealized volcanic tracer release at
72.117° W, 40.59° S, at 00:00 UTC on 5 June 2011. The simulation
ends at 00:00 UTC on 8 June. The following steps explain the main
commands in the supplied script; the complete script also sets
the runtime environment, creates directories and generates plots.

### Configure the model

The script creates `data/trac.ctl` with the particle quantities,
meteorological input and output settings. Some of its key settings are:

```text
METBASE = ../../tests/data/ei
DT_MET = 86400.0
DIFFUSION = 1
ATM_BASENAME = atm
GRID_BASENAME = grid
```

The example uses daily meteorological test data, enables turbulent
diffusion, and requests particle and gridded output. The full control
file also defines the tracer mass quantity `m`, meteorological
quantities and the geographical output grid.

### Initialize the release

MPTRAC uses seconds since 2000-01-01 00:00 UTC for time.
The `time2jsec` tool converts the start and end dates:

```bash
trac=../../src
t0=$($trac/time2jsec 2011 6 5 0 0 0 0)
t1=$($trac/time2jsec 2011 6 8 0 0 0 0)
```

Create a single trajectory seed at 10 km log-pressure altitude:

```bash
$trac/atm_init data/trac.ctl data/atm_init.tab \
    INIT_T0 "$t0" INIT_T1 "$t0" \
    INIT_Z0 10.0 INIT_Z1 10.0 \
    INIT_LON0 -72.117 INIT_LON1 -72.117 \
    INIT_LAT0 -40.59 INIT_LAT1 -40.59
```

Generate 10,000 particles with a total tracer mass of 10⁹ kg and
Gaussian horizontal and vertical spreading with full widths at
half maximum of 30 km and 1 km, respectively:

```bash
$trac/atm_split data/trac.ctl data/atm_init.tab data/atm_split.tab \
    SPLIT_N 10000 SPLIT_M 1e9 SPLIT_DX 30.0 SPLIT_DZ 1.0
```

### Calculate trajectories

The main application `trac` takes a list of working directories,
followed by the names of the control and initial particle files
within each directory. In this example, the only working directory
is `data/`:

```bash
echo "data" > data/dirlist
$trac/trac data/dirlist trac.ctl atm_split.tab T_STOP "$t1"
```

The command-line setting `T_STOP` specifies the end of the simulation.

### Inspect the results

The script writes particle snapshots (`atm_*.tab`) and gridded
snapshots (`grid_*.tab`) to `data/`. Particle files contain time,
log-pressure altitude, longitude, latitude and the configured
quantities. Gridded files summarize the particle distribution,
including tracer column density.

The script uses gnuplot to create PNG maps of particle altitude
and tracer column density in `plots/`. It also compares the
generated data with the supplied reference files in `data.ref/`;
numerical differences can occur between build configurations.

The particle output for 6–8 June 2011 illustrates the transport of
the volcanic tracer:

![MPTRAC particle output for Puyehue simulation](img/puyehue.png)

## Adapt the example

Use [projects/example/run.sh](https://github.com/slcs-jsc/mptrac/blob/master/projects/example/run.sh)
as a starting point for your own simulation. To configure a different
release or meteorological dataset, see
[Applications and workflows](applications.md),
[Control parameters](control-parameters.md), and
[Meteorological input data](meteorological-input-data.md).
The available diagnostics and file formats are described in
[Model output data](model-output-data.md).

For scientific background and publications, see [References](references.md).
