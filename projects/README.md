# MPTRAC projects

This directory contains examples, data preparation and visualization tools,
optional model components, and web-based applications for MPTRAC.

## Project catalog

| Project | Purpose |
| --- | --- |
| [`containers`](containers/README.md) | Docker-based HTTP and HTTPS deployment of the MPTRAC Web Runner. |
| [`example`](example/README.md) | Quick-start simulation of volcanic ash dispersion from the June 2011 Puyehue-Cordón Caulle eruption. |
| [`kpp`](kpp/README.md) | Chemical mechanism configuration and solver code generation using the Kinetic PreProcessor (KPP). |
| [`meteo`](meteo/README.md) | Retrieval and preparation of meteorological reanalysis and forecast data. |
| [`paraview`](paraview/README.md) | Visualization of MPTRAC particle output in ParaView using VTK files. |
| [`python`](python/README.md) | Python examples for plotting particle trajectories, gridded output, and meteorological fields. |
| [`web_runner`](web_runner/README.md) | Browser-based configuration, execution, and visualization of air parcel trajectory simulations. |

## Getting started

For a first simulation, start with the [quick-start example](example/README.md).
The [meteorological data scripts](meteo/README.md) help prepare input for
other simulations, while the [Python examples](python/README.md) and
[ParaView project](paraview/README.md) demonstrate output visualization.
The [Web Runner](web_runner/README.md) provides an interactive alternative
to command-line workflows.

Each project has its own README with instructions, dependencies, and
configuration details. Projects may require a compiled MPTRAC installation,
additional software, or external data.

Users can create their own project directories under `projects/`;
new project directories are ignored by Git by default.

For general model documentation, see the
[MPTRAC user manual](https://slcs-jsc.github.io/mptrac/).
For library builds and regression testing, see the
[libraries](../libs/README.md) and [tests](../tests/README.md) documentation.
