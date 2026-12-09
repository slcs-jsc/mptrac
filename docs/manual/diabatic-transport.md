# Vertical transport coordinates

MPTRAC supports pressure-coordinate advection with winds on pressure or native
model levels, as well as diabatic zeta and eta-coordinate advection. The
meteorological input grid is configured separately from the advection mode;
see [pressure levels and native model levels](meteorological-input-data.md#pressure-levels-and-native-model-levels)
and [model physics](model-physics.md#vertical-coordinates) for the numerical
and physical background.

## Pressure-coordinate transport

Use `ADVECT_VERT_COORD=0` (default) for pressure-level winds or
`ADVECT_VERT_COORD=2` for winds on native model levels. The latter requires
native-level input and the corresponding `MET_VERT_COORD` setting. Both
modes integrate pressure using the meteorological pressure tendency.

## Set-up for diabatic transport calculations

For diabatic transport, MPTRAC loads the fields $\dot{\zeta}$,
$\zeta$, and $p$ in the original $\eta$ hybrid coordinate system from
the CLaMS dataset. This approach avoids additional interpolation from
$\zeta$ to $p$. However, other fields remain in pressure coordinates
since several MPTRAC modules require a pressure-based formulation.

To ensure compatibility, $\zeta$ and $p$ are converted back and forth
before and after advection. Consequently, vertical model pressure
levels must be explicitly defined. For CLaMS netCDF files named `<METBASE>_YYMMDDHH.nc`, an example
configuration is:

```
MET_CLAMS = 1
MET_VERT_COORD = 1
MET_PRESS_LEVEL_DEF = 3
```

To enable vertical advection in $\zeta$ coordinates with diabatic
transport, set the following parameters and include $\zeta$ as an
atmospheric quantity:

```
ADVECT_VERT_COORD = 1
NQ = 1
QNT_NAME[0] = zeta
```

All particles in the initial file must have the same initialization time in
this mode; staggered releases are rejected. Initial pressure is derived from
the supplied particle `zeta`. The netCDF reader accepts `ZETA` or `zeta` in K,
and `ZETA_DOT_TOT`, `ZETA_DOT_clr`, or `zeta_dot_clr` in K/day (converted to K/s).
The optional particle diagnostic `zeta_dot` is stored and output in K/s.
`zeta` and `zeta_dot` may only be requested in this advection mode.
The diagnostic `zeta_d` may be requested in any advection mode. At each
advection step, MPTRAC reconstructs the native coordinate from particle
pressure before integration and converts the result back to pressure.
Consequently, particle pressure is the state carried between steps, while
the coordinate quantity records the current advection result. CLaMS restart
files retain the prognostic `zeta` value in `ZETA`.
The pressure-level target grid is described under
[predefined pressure level sets](meteorological-input-data.md#predefined-pressure-level-sets).

## Eta-coordinate transport

MPTRAC can also advect parcels with the model-level eta tendency
$\dot{\eta}=d\eta/dt$. The eta coordinate is calculated from the full-level
hybrid coefficients as

$$
\eta = \frac{A}{p_0} + B.
$$

Here, $p_0$ is the reference pressure of 101325 Pa (1013.25 hPa).

Set `MET_VERT_COORD = 3`, provide the full-level A and B coefficients via
`MET_NLEV`, `MET_LEV_HYAM`, and `MET_LEV_HYBM`, and include an `etadot` or
`ETADOT` field in each meteorological netCDF file. Eta-coordinate advection
also requires the prognostic parcel quantity `eta`:

```
MET_VERT_COORD = 3
ADVECT_VERT_COORD = 3
NQ = 1
QNT_NAME[0] = eta
```

Here, `eta` is the required prognostic coordinate used during advection.
`eta_dot` and `eta_d` are optional particle diagnostics: `eta_dot` is the
meteorological eta tendency interpolated to the parcel position, and `eta_d`
is eta diagnosed independently from parcel pressure on the native model
levels. The diagnostic `eta_d` is available with
`MET_VERT_COORD = 2` or `3` except during diabatic zeta advection, because
both native coordinates share a meteorological buffer. `eta` and `eta_dot`
may only be requested with `ADVECT_VERT_COORD = 3`. Missing `etadot` (in s⁻¹) or the required zeta-tendency input is treated
as an error when the corresponding vertical-advection mode is enabled.
Eta advection reconstructs `eta` from particle pressure at each step; initial
pressure, rather than a supplied `eta` value, determines the initial position.
