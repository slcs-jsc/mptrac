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

The simulation starts on 5 June 2011 and ends on 8 June 2011.
The script creates a control file, initializes a release at 10 km
log-pressure altitude with `atm_init`, generates 10,000 particles
with `atm_split`, and calculates their trajectories with `trac`.
Particle and gridded output are written to `data/`, and gnuplot
creates figures in `plots/`. The script compares the generated
data with the supplied reference files in `data.ref/`; numerical
differences can occur between build configurations.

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
