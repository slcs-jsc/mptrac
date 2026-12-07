# Control parameters

The MPTRAC applications are controlled either through a control
parameter file or by specifying control parameters directly as
command-line arguments. A comprehensive
[list of control parameters](https://slcs-jsc.github.io/mptrac/doxygen/structctl__t.html)
is available in the Doxygen manual. The Doxygen page is the reference
for the `ctl_t` fields themselves, while this manual page explains the
file syntax, command-line overrides, and practical usage patterns.

By default, if no values are explicitly provided, the applications
will use predefined default values for most control
parameters. However, it's important to carefully review the log output
from the MPTRAC tools to ensure that the control parameters are indeed
set as intended.

## Control parameter file

Example of a control parameter file:

```
# Quantities...
NQ = 3
QNT_NAME[0] = t
QNT_NAME[1] = u
QNT_NAME[2] = v

# Meteo data...
METBASE = meteo/ei
DT_MET = 86400

# Grid output...
GRID_LON0 = -90
GRID_LON1 = 60
GRID_LAT0 = -60
GRID_LAT1 = -15
GRID_NX = 300
GRID_NY = 90
```

Note that the blanks before and after the equal sign are
mandatory. Array indices start counting from zero, i.e, `a[0]`, `a[1]`,
..., as in the C programming language.

## Command line arguments

Control parameters can also be specified via command line arguments:

```
./atm_init trac.ctl data/atm_init.tab \
               INIT_LON0 -72.117 INIT_LON1 -72.117 \
               INIT_LAT0 -40.59 INIT_LAT1 -40.59
```

Command line arguments take precedence over values provided in the
control parameter file.

To run an application without a control parameter file, pass `-` instead
of the control file name (`trac.ctl` in the example above). The application
then uses its default settings and any command-line overrides.

This mechanism is also useful for short sensitivity studies. For example, a release layer can be defined in relative PBL coordinates without editing the control file permanently:

```
./atm_init trac.ctl data/atm_init.tab \
               INIT_T0 360547200 INIT_T1 360547200 \
               INIT_RELZ0 0.0 INIT_RELZ1 1.2 INIT_DRELZ 0.2
```

## Finding process-specific parameters

For details on configuring individual processes and outputs, see the
following sections of the manual:

- [Meteorological input data](meteorological-input-data.md): input formats,
  required meteorological fields, geographic and UTM grids, pressure and
  model levels, and data preparation.
- [Model physics](model-physics.md): advection, isosurface transport,
  diffusion, convection, mixing, chemistry, deposition, and boundary
  conditions.
- [Diabatic and eta-coordinate transport](diabatic-transport.md):
  vertical advection coordinates, required quantities and meteorological
  fields, and predefined pressure-level sets.
- [Model output data](model-output-data.md): output scheduling,
  diagnostic quantities, and file formats.
- [Parallelization](parallelization.md): MPI, OpenMP, OpenACC, and
  random-number streams.
- [Applications and workflows](applications.md): program-specific usage.

For the complete parameter reference, consult the Doxygen manual linked above.
