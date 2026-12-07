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

The following sections point to the main descriptions of model processes,
input requirements, and output conventions. Consult Doxygen for the full
parameter reference and the relevant [application](applications.md) for
program-specific usage.

- [Meteorological input data](meteorological-input-data.md)
- [Advection and timestep selection](model-physics.md#advection)
- [Diabatic and eta-coordinate transport](diabatic-transport.md)
- [Isosurface transport and balloon forcing](model-physics.md#isosurface-transport-and-balloon-forcing)
- [Output configuration and scheduling](model-output-data.md#output-configuration-and-scheduling)
- [Sample output](model-output-data.md#sample-data)
- [Parallel execution and random-number streams](parallelization.md)

## PBL turbulence

See [turbulent diffusion](model-physics.md#turbulent-diffusion) for Hanna-PBL,
fixed-K diffusion, compatibility restrictions, and internal timesteps.

## Long-lived tracer chemistry and decay

See [long-lived tracer chemistry](model-physics.md#long-lived-tracer-chemistry)
and [exponential decay](model-physics.md#exponential-decay).

## Age-of-air reference clock

See [age-of-air reference clock](model-physics.md#age-of-air-reference-clock)
for the `aoa` quantity and boundary-reset criteria.

## OH and H2O2 chemistry

See [hydroxyl chemistry](model-physics.md#hydroxyl-chemistry) and
[aqueous SO2 oxidation](model-physics.md#aqueous-so2-oxidation-by-h2o2)
for activation, coefficients, climatologies, and plume corrections.

## Wet deposition

See [wet deposition](model-physics.md#wet-deposition) for scavenging
parameters and precipitation assumptions.

## Dry deposition

See [dry deposition](model-physics.md#dry-deposition) for the deposition
modes, velocity, and geometric surface layer.

## Radionuclide deposition

See [radionuclide decay and deposition](model-physics.md#radionuclide-decay-and-deposition)
for the physical processes and restrictions, and
[radionuclide deposition data](model-output-data.md#radionuclide-deposition-data)
for grid configuration, output formats, and a complete configuration example.
