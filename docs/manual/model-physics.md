# Model physics

MPTRAC advances Lagrangian air parcels through resolved meteorological
winds and optionally represents unresolved dispersion, mixing, chemical
transformations, and deposition. The sections below describe the numerical
methods, their configuration, and their limitations. See the
[control parameter guide](control-parameters.md) for configuration syntax.

## Model timestep

`DT_MOD` specifies the nominal model timestep in seconds. At each step,
MPTRAC determines individual particle timesteps from
the simulation direction and release times. A newly released particle can
have a shorter step than `DT_MOD`; unreleased particles generally do not
participate in transport or tracer updates.

The main sequence of enabled processes is:

1. Check positions and apply advection, fixed-K and optional Hanna-PBL
   diffusion, mesoscale wind perturbations, convection, sedimentation,
   and isosurface forcing.
2. Check positions again, exchange particles between MPI subdomains if
   enabled, and sample meteorological quantities.
3. Apply prescribed tracer boundary conditions, generic decay, inter-parcel
   mixing, and chemistry-grid concentration diagnostics.
4. Apply OH, aqueous H2O2 and long-lived tracer chemistry, radioactive
   decay and deposition, KPP chemistry, and general wet and dry deposition.
5. Reapply prescribed tracer boundary conditions. Output is handled
   separately (see [model output data](model-output-data.md)).

Periodic processes run only on their scheduled steps. Individual module
assumptions are described below; the order matters when combining processes.

## Advection

Advection follows the resolved meteorological flow. The particle position
$\vec{x}(t)$ satisfies the trajectory equation:

$$
\begin{align}
  \frac{d\vec{x}}{dt}=\vec{v}(\vec{x}, t).
\end{align}
$$

Here, $\vec{v}$ denotes the coordinate-space velocity, not necessarily
wind components in m/s. On geographic grids, with longitude and latitude
in radians, the horizontal tendencies are $\dot\lambda=u/(R_E\cos\phi)$
and $\dot\phi=v/R_E$, where $R_E$ is Earth's radius. MPTRAC converts these
increments to degrees; on UTM grids the horizontal increments are in metres.
The vertical tendency depends on the selected vertical coordinate.

### Integration method

The explicit midpoint method is the default, based on its accuracy and
computational efficiency for trajectory calculations (Rößler et al., 2018):

$$
\begin{align}
  \vec{x}(t+\Delta t) = \vec{x}(t) + \vec{v}(\vec{x}(t) + \frac{\Delta t}{2}\vec{v}\left[\vec{x}(t), t\right], t+\frac{\Delta t}{2})  \Delta t.
\end{align}
$$

The explicit Euler method uses one velocity evaluation per step rather
than two and is generally less accurate:

$$
\vec{x}(t+\Delta t)=\vec{x}(t)+\Delta t\,\vec{v}(\vec{x}(t),t).
$$

On geographic grids, the midpoint method evaluates the longitude conversion
using the midpoint latitude for the final increment. Select the integration method
with `ADVECT`:

| ADVECT      | Integration Method                |
|-------------|-----------------------------------|
| 1           | explicit Euler                    |
| 2 (default) | mid-point                         |

### Timestep selection

`DT_MOD` must not exceed the meteorological interval `DT_MET`. Normally,
`DT_MOD` should be much smaller than `DT_MET` to resolve temporal changes in
the winds and limit extrapolation near meteorological time boundaries. This is
an accuracy recommendation, not a mathematical stability requirement.

Periodic convection, mixing, and KPP chemistry intervals must be integer
multiples of `DT_MOD` when enabled; incompatible settings are rejected.
Incompatible meteorological sampling and periodic output intervals produce
warnings. For convection and mixing, nonpositive invocation intervals select every
model step; KPP requires a positive interval. MPTRAC aligns the simulation start time to the `DT_MOD` grid
automatically. Fractional `DT_MOD` values can still miss events because
periodic triggers compare floating-point remainders with zero exactly.

At the first model step, `trac` estimates a recommended maximum time step from
the horizontal meteorological grid spacing:

- Geographic grids: `abs(lon[1] - lon[0]) * 111132 / 150` seconds, using
  longitude spacing in degrees and a reference speed of 150 m/s. No
  latitude-dependent distance correction is applied.
- Cartesian/UTM grids: `min(dx, dy) / 50` seconds, using the smallest adjacent
  x and y grid spacings in metres and a reference speed of 50 m/s.

The estimate roughly limits horizontal displacement to one grid cell per step
at the assumed speed. Exceeding it produces one warning, not an error. It is
an accuracy guideline rather than a strict CFL stability criterion; actual
accuracy also depends on wind speed, spatial gradients, temporal variability,
and the integration scheme. Strong gradients or extreme storms may require
smaller steps, which can be assessed with timestep sensitivity studies.

The estimate uses nominal meteorological grid spacing, which may differ from
the effective resolution of the underlying atmospheric model. Interpolating
onto a finer grid does not necessarily increase effective resolution or require
a proportionally smaller model time step.

### Vertical coordinates

The `ADVECT_VERT_COORD` parameter selects the vertical advection mode:

| Mode | Vertical coordinate and wind input |
| --- | --- |
| 0 (default) | Pressure; winds interpolated on pressure levels |
| 1 | Diabatic zeta coordinate on native model levels |
| 2 | Pressure; winds interpolated on native model levels |
| 3 | Eta coordinate and eta tendency on native model levels |

Besides the pressure coordinate with the pressure tendency as vertical
velocity, MPTRAC applies the hybrid vertical coordinate $\zeta$ with
associated diabatic vertical velocity $\dot\zeta=\frac{d\zeta}{dt}$
for trajectory calculations. The hybrid coordinate $\zeta$ is defined
as shown in the equation below. Near the surface, the hybrid
coordinate $\zeta$ follows the orography in the form of a sigma-like
coordinate $\sigma=\frac{p}{p_s}$, where $p_s$ is the surface
pressure. At and above the level where $\sigma_{r}=0.3$ (i.e., for $\sigma\leq\sigma_r$),
the zeta coordinate equals the potential temperature
$\theta=T(p_0/p)^\kappa$, with reference pressure $p_0=1000$ hPa and
$\kappa=0.286$ (see also Mahowald et al., 2004).

$$
\begin{equation}
    \zeta(p) = \begin{cases}
                \theta(p) & \text{if}\,\sigma \leq \sigma_r \\
                \theta(p) \sin{\left(\frac{\pi}{2}\frac{1-\sigma(p)}{1-\sigma_r}\right)} & \text{if}\,\sigma > \sigma_r
                \end{cases}
\end{equation}
$$

Kinematic pressure tendencies are obtained from meteorological winds;
diabatic-coordinate tendencies describe changes of $\zeta$ and depend
on atmospheric heating as well as pressure changes in the sigma-like
part of the coordinate. Diabatic advection is particularly useful in
the stratosphere, where motion is approximately isentropic on short
timescales. MPTRAC converts back to pressure after advection so that
convection, diffusion and other modules can operate in pressure coordinates. Eta-coordinate advection similarly uses
the native hybrid coordinate and its meteorological tendency, with
conversion back to pressure after advection.

See [diabatic and eta-coordinate transport](diabatic-transport.md) for
required input fields and configuration. See [boundary conditions](#boundary-conditions)
for position handling.

## Turbulent diffusion

Turbulent diffusion represents unresolved particle dispersion through
stochastic displacements. Set `DIFFUSION=1` to enable diffusion (disabled
by default). MPTRAC provides a prescribed-diffusivity (fixed-K) scheme,
an optional Hanna-style planetary boundary layer (PBL) closure, and
[mesoscale wind fluctuations](#subgrid-scale-wind-fluctuations).

### Fixed-K diffusion

For either horizontal component, $x_i$ denotes local displacement in metres:

$$
\begin{align}
  x_i(t+\Delta t) = x_i(t) + \sqrt{2\,D_x\,|\Delta t|}\,\xi_i.
\end{align}
$$

For vertical displacement in approximate height, the implementation uses

$$
\Delta z = \sqrt{2\,D_z\,|\Delta t|}\,\xi_z
  + \left(\frac{dD_z}{dz}-\frac{D_z}{H}\right)|\Delta t|,

$$

where $H=1000H_0=7000$ m is the assumed atmospheric scale height.
The deterministic term accounts for changes in vertical diffusivity and
the decrease of atmospheric density with height. MPTRAC converts
$\Delta z$ to a pressure increment using the linearized hydrostatic
relation $\Delta p=-p\,\Delta z/H$, before applying vertical boundary
conditions. The vertical update is applied only where $D_z>0$; its gradient
is approximated by a centered difference over offsets of 10 m, with the
sampling pressures clipped to the vertical domain.

This method requires a vector $\vec{\xi}=(\xi_x, \xi_y, \xi_z)$ of
random variates to be drawn from the standard normal distribution for
each air parcel at each time step. The horizontal diffusivity $D_x$ and vertical diffusivity $D_z$ can be
prescribed separately for the PBL, free troposphere,
and stratosphere. MPTRAC blends them using the diagnosed PBL top and a
smooth transition within 1 km on either side of the climatological tropopause
(Kalnay et al., 1996). `TURB_PBL_TRANS` controls the PBL transition. The
default free-tropospheric and stratospheric values follow choices made for
FLEXPART (Stohl et al., 2005). All diffusivities are in m²/s.

| Parameter | Region | Direction | Default (m²/s) |
| --- | --- | --- | --- |
| `TURB_DX_PBL` | PBL | Horizontal | 50 |
| `TURB_DZ_PBL` | PBL | Vertical | 0 |
| `TURB_DX_TROP` | Free troposphere | Horizontal | 50 |
| `TURB_DZ_TROP` | Free troposphere | Vertical | 0 |
| `TURB_DX_STRAT` | Stratosphere | Horizontal | 0 |
| `TURB_DZ_STRAT` | Stratosphere | Vertical | 0.1 |

### Hanna-PBL turbulence

Set `TURB_PBL_SCHEME=1` (default 0) to use a simplified
Hanna/FLEXPART-style closure inside the diagnosed PBL; fixed-K diffusion
remains active outside it. Horizontal velocity
fluctuations and their Lagrangian timescales are defined along and
across the local mean wind; MPTRAC stores the resulting perturbations
in east/north coordinates. For nearly calm winds, east/north serves as
the along/cross basis. The closure reflects particles at the surface
and diagnosed PBL top. With Hanna enabled, Fixed-`K` particles
starting above the PBL also reflect at its top; turbulent transport does
not cross the interface in either direction. Resolved advection,
convection, and changes in diagnosed PBL height can still move particles
between the two regimes. Fixed-`K`-only runs retain their existing
`TURB_PBL_TRANS` blending. With Hanna enabled, that parameter still blends
diffusivities immediately above the reflecting top; its default is zero.
The Hanna velocity cache is cleared while particles are above the PBL, so
re-entry after PBL-height changes starts without a stale PBL velocity.
The closure has not been fully validated against the reference formulation.

`DT_PBL` specifies the maximum internal timestep in seconds (default 2)
and must be finite and positive when the closure is active.
For each model step, the Hanna closure divides the largest absolute
individual particle timestep by `DT_PBL` to choose one common number of
internal substeps. Each particle uses its own signed timestep divided by
that number. At every substep, MPTRAC draws new Gaussian perturbations,
recomputes the local height-dependent turbulence statistics, advances the
particle, and applies the existing surface and PBL-top reflections.
Meteorological time interpolation remains at the model-step level.
Reducing `DT_PBL` generally improves temporal resolution but increases
random-number generation and CPU/GPU kernel work; it does not by itself
establish the well-mixed condition.

Hanna-PBL and mesoscale Langevin turbulence use the same cached
velocity state and cannot be combined. With Hanna-PBL enabled,
`TURB_MESOX` and `TURB_MESOZ` default to zero; explicitly setting either
to a nonzero value is rejected when `DIFFUSION=1`. Without Hanna-PBL,
both retain their default of 0.16.

The current implementation interprets surface sensible heat flux in ECMWF
convention, that is, positive downward and negative upward. Accordingly,
negative `SHF` drives unstable daytime conditions in the closure.

## Subgrid-scale wind fluctuations

Mesoscale wind perturbations represent temporally correlated unresolved
motion. The wind vector is separated into the resolved meteorological mean
$\bar{\vec{v}}$ and the stochastic perturbation $\vec{v}'$:

$$
\begin{equation}
  \vec{v}=\bar{\vec{v}} + \vec{v}'.
\end{equation}
$$

The perturbations follow a discrete Langevin equation:

$$
\begin{align}
  & v_i'(t+\Delta t) = rv_i'(t) + \sqrt{1-r^2} \, f_i\sigma_i \, \xi_i, \\
  & r = 1-2\frac{|\Delta t|}{\Delta t_{met}}.
\end{align}
$$

The correlation coefficient $r$ depends on the individual particle
step and the meteorological interval. The stochastic increment is
proportional to the grid-scale standard deviation
$\sigma_i$ of the wind or vertical velocity and to a user-defined
scaling factor $f_i$ for the corresponding component. In MPTRAC these
scaling factors are specified directly through the control parameters
`TURB_MESOX` (horizontal) and `TURB_MESOZ` (vertical). Without the
Hanna-PBL closure, their default value is 16%, following a choice made
for the FLEXPART model (Stohl et al., 2005). For each air parcel, the
grid-scale standard deviation is calculated from the eight surrounding
grid points at each of the two meteorological times (16 values in total).
The $\xi_i$ are standard normal random variates. The updated perturbations
are multiplied by the signed particle timestep to calculate displacements.

## Convection

MPTRAC's Extreme Convection Parameterization (ECP) represents unresolved
convection by randomly redistributing particles vertically in a column.
It uses convective available potential energy (CAPE) and equilibrium-level
(EL) pressure from meteorological fields. Convective inhibition (CIN) is
an optional additional filter.

At each scheduled evaluation, ECP acts on an active particle at or below
the EL when its interpolated CAPE is at least `CONV_CAPE`, the EL pressure is
finite and between zero and surface pressure, and, if `CONV_CIN > 0`,
its interpolated CIN is finite and at most `CONV_CIN`. A nonpositive
`CONV_CIN` disables the CIN filter.

During a convective event, the implementation draws a uniform random
value between the endpoint density proxies $p_b/T_b$ and $p_t/T_t$ and
linearly maps it back to pressure. For distinct endpoint densities this
is equivalent to drawing pressure uniformly between $p_b$ and $p_t$:

$$
p_{\mathrm{new}}=p_b+U(p_t-p_b),\qquad U\sim\mathcal U(0,1).
$$

Here $p_b$ is surface pressure and $p_t$ is the selected upper boundary.
Uniform pressure sampling approximates mass-weighted redistribution in a
hydrostatic column of constant horizontal area. The routine does not directly change particle number
or tracer mass. Particles with zero individual timestep do not participate.

Setting `CONV_CAPE=0` gives the extreme-convection upper-limit scenario
wherever CAPE meets the zero threshold below a valid equilibrium level.
A negative threshold disables ECP; resolved convective motion and other
vertical processes are unaffected. Positive thresholds and the optional
CIN filter restrict where unresolved convection is applied.

With `CONV_DT <= 0`, convection is evaluated every model timestep. A
positive `CONV_DT` selects steps whose absolute model time is an exact
multiple of that interval. Choose `CONV_DT` as an integer multiple of
`DT_MOD`; incompatible positive intervals are rejected.

Separately, `CONV_MIX_PBL = 1` enables stochastic pressure redistribution
between the surface and the PBL top. `CONV_PBL_TRANS` extends the upper
boundary by a fraction of the PBL pressure thickness above that top.
This option is separate from the PBL Langevin diffusion scheme and does
not require CAPE or EL. If both convection options are enabled, the
lower-pressure upper boundary is used.

For netCDF and GRIB input, `MET_CAPE = 1` computes CAPE, CIN and EL from
meteorological profiles on geographic grids. Binary meteorological input
contains these fields. With `MET_CAPE = 0`, the netCDF and GRIB readers do
not load EL, so ECP cannot use that combination; PBL-only redistribution
remains available.

Convection is off by default.

|Parameter|Explanation|Default Value|
|---|---|---|
|CONV_CAPE|CAPE threshold [J/kg]; negative disables ECP|-999|
|CONV_CIN|Maximum CIN when positive [J/kg]; nonpositive disables the filter|-999|
|CONV_DT|Evaluation interval [s]; nonpositive evaluates every step|-999|
|CONV_MIX_PBL|Enable PBL pressure redistribution|0|
|CONV_PBL_TRANS|Fractional extension above the PBL top|0|

## Sedimentation

Sedimentation represents gravitational settling of spherical aerosol
particles following Jacobson (1999). It is active when particle radius
`rp` and density `rhop` are configured. The calculation first obtains dry
air density:

$$
\begin{equation}
  \rho=\frac{p}{RT},
\end{equation}
$$

using the atmospheric pressure $p$ in Pa, temperature $T$, and the specific
gas constant $R$ of dry air. Particle pressures are stored in hPa and
converted to Pa for this calculation. The dynamic viscosity of air,

$$
\begin{equation}
  \eta=1.8325 \cdot 10^{-5} \frac{\rm{kg}}{\rm{m}~\rm{s}} \left (\frac{416.16~\sf{K}}{T+120~\rm{K}} \right ) \left (\frac{T}{296.16~\rm{K}} \right )^{1.5},
  \end{equation}
$$

and the thermal velocity of an air molecule,

$$
\begin{equation}
  v=\sqrt{\frac{8k_B T}{\pi m_{\rm air}}}=\sqrt{\frac{8RT}{\pi}},
\end{equation}
$$

where $k_B$ is Boltzmann's constant and $m_{\rm air}$ is the mass of an air
molecule, are used to calculate the mean free path $\lambda$,
as well as the Knudsen number $K_n$ for air,

$$
\begin{equation}
  \lambda=\frac{2\eta}{\rho v} \quad \text{and} \quad K_n=\frac{\lambda}{r_p},
\end{equation}
$$

where $r_p$ is the particle radius in metres. The Cunningham slipflow
correction is calculated from

$$
\begin{equation}
  G=1+K_n \left [1.249+0.42 \exp \left ( \frac{-0.87}{K_n} \right ) \right]
\end{equation}
$$

Finally, the sedimentation velocity is obtained by means of Stokes law
and from the slip-flow correction,

$$
\begin{equation}
 v_s=\frac{2r_p^2g(\rho_p-\rho)}{9\eta}G
\end{equation}
$$

with particle density $\rho_p$ and conventional standard gravitational
acceleration $g$. The input quantity `rp` is specified in micrometres (converted to metres
for the equations), and `rhop` in kg/m³. Both can be specified individually for each air parcel;
a larger set of parcels can represent a size distribution. Invalid,
nonpositive, or nonfinite radius or density gives zero settling velocity.
The spherical-particle Stokes–Cunningham approximation is intended for
small particle Reynolds numbers, approximately $Re_p \leq 1$.

The signed particle timestep $\Delta t$ changes pressure by
$\Delta p=p v_s\Delta t/(1000 H_0)$, where $p$ is in hPa, $v_s$ in m/s,
and the fixed scale height $H_0=7$ km. This linearized approximation
increases pressure for positive settling velocity in forward time.
Sedimentation does not directly change tracer mass; dry deposition is
handled separately.

## Isosurface transport and balloon forcing

Isosurface forcing adjusts particle pressure after advection and the other
position-changing processes. It can constrain motion to a prescribed
pressure, density or potential-temperature reference, or impose a balloon
pressure time series. Select the mode with `ISOSURF`:

| Mode | Constraint |
| --- | --- |
| 0 (default) | No forcing |
| 1 | Initial pressure |
| 2 | Initial pressure-to-temperature ratio (proportional to dry-air density) |
| 3 | Initial potential temperature |
| 4 | Prescribed balloon pressure time series |

For modes 2 and 3, the reference is evaluated from meteorology at the
particle release time, including staggered releases. The pressure adjustment
uses temperature interpolated at the current particle position; it is not
an iterative search for the exact isosurface. Release schedules must be
covered by the required meteorological input. Final position checks still
apply after the forcing.

For `ISOSURF=1`, `2`, or `3`, include `iso_var` among the configured
quantities. It stores each particle's initial isosurface reference and is
included in particle output and MPI domain-decomposition exchanges. Its
units depend on `ISOSURF`: hPa for pressure (`1`), hPa/K for the
pressure-to-temperature ratio (`2`), and K for potential temperature (`3`).
Existing particle files without this quantity need a configuration that
provides a free quantity slot; `NQ` and other quantity indices are not
changed automatically. `ISOSURF=0` and `4` do not require it.
For `ISOSURF=4`, `BALLOON` names a text file with two columns: particle time
in seconds since 2000-01-01 00:00 UTC and pressure in hPa. Times must be
finite and strictly increasing; pressures must be finite and positive.
Pressure is linearly interpolated between records and held at the nearest
endpoint outside the tabulated time range.

## Inter-parcel mixing

Lagrangian air parcels do not exchange their carried quantities unless an
explicit mixing process is applied. The inter-parcel mixing module groups
active particles into configurable geographic longitude, latitude, and
log-pressure altitude boxes and relaxes each supported quantity towards its local box mean. The update
for particle $i$ is

$$
q_i^\prime = q_i + \alpha_i (\overline{q}_\alpha-q_i),

$$

where the mixing-parameter-weighted target mean

$$
\overline{q}_\alpha =
\frac{\sum_i \alpha_i q_i}{\sum_i \alpha_i}
$$

conserves the unweighted sum of the mixed quantity within each box and
ensemble. Air-mass-weighted conservation requires additional assumptions,
such as equal represented air masses. Particles with zero individual time
steps do not participate. Boxes containing only one particle are unaffected.
Consequently, the effective mixing also depends on particle density and box
size.

Users specify e-folding times rather than per-call exchange fractions. The
tropospheric weight $w_i$ is used to interpolate the mixing rates,

$$
k_i = \frac{w_i}{\tau_\mathrm{trop}} +
      \frac{1-w_i}{\tau_\mathrm{strat}},
\qquad
\alpha_i = 1-\exp(-k_i\,\Delta t_\mathrm{mix}).
$$

For a fixed box mean, a tracer anomaly is reduced to $1/e$ (about 36.8 %)
of its initial value after one e-folding time; about 63.2 % of the anomaly
has then been removed. Mixing is enabled only when both
`MIXING_TAU_TROP` and `MIXING_TAU_STRAT` are positive. Both values are
given in seconds. Their defaults are `-999`, so inter-parcel mixing is
disabled by default. `MIXING_DT` controls the invocation interval and
defaults to 3600 s. If it is non-positive, mixing is applied every model
time step and `DT_MOD` is used as the interval in the exponential update. A
positive `MIXING_DT` must be an integer multiple of `DT_MOD`.

These intervals define discrete mixing events at scheduled model times.
Every particle active during the corresponding model step receives the full
mixing fraction for `MIXING_DT` (or `DT_MOD` for every-step mixing), including
particles released shortly before an event. Individual exposure times within
the mixing interval are not represented explicitly.

The default `MIXING_*` grid covers the globe from -5 to 85 km in
log-pressure altitude with
$1^\circ \times 1^\circ \times 1$ km boxes. A useful starting point for
sensitivity studies on this grid is

```text
MIXING_DT = 3600
MIXING_TAU_TROP = 2592000    # 30 days
MIXING_TAU_STRAT = 31557600  # 1 year
```

These are example values rather than universal atmospheric constants. Shorter
e-folding times produce faster relaxation, whereas larger boxes mix particles
over larger spatial scales. The mixing times, box dimensions, and particle
density should therefore be varied together in sensitivity studies.

Mixing currently requires geographic coordinates; Cartesian/UTM mixing is
unsupported. With MPI domain decomposition, box means use only particles on
the local rank. Subdomain boundaries follow the meteorological grid and may
split mixing boxes. Particle migration occurs before mixing in each step.

## Wet deposition

Wet deposition removes trace gases and aerosol particles within or below
clouds.

In-cloud and below-cloud scavenging are configured independently. For
each branch, a positive `WET_DEPO_IC_A` or `WET_DEPO_BC_A` takes precedence
over the corresponding positive `WET_DEPO_IC_H[0]` or `WET_DEPO_BC_H[0]`.
If neither is positive, that branch is disabled. The corresponding Henry-law temperature coefficients are
`WET_DEPO_IC_H[1]` and `WET_DEPO_BC_H[1]`; `SPECIES` supplies defaults that can be overridden.
`WET_DEPO_PRE[0]` and `[1]` specify the precipitation proxy coefficients;
radioactive wet deposition uses them independently of general scavenging.
A positive `WET_DEPO_SO2_PH` with an explicitly named different species
is rejected.

The calculation proceeds as follows:

(1) A parcel must be below the diagnosed cloud top. Cloud-top and
cloud-bottom pressures $p_{ct}$ and $p_{cb}$ are diagnosed from cloud
cover and cloud liquid, rain, ice, or snow water content.

(2) Column-integrated condensate $c_l$ (kg m$^{-2}$) provides an
empirical precipitation proxy $I_s$ (mm h$^{-1}$), obtained by inverting
the relationship reported by Pisso et al. (2019). The default values are
$a_{\rm pre}=0.5$ kg m$^{-2}$(mm h$^{-1}$)$^{-b_{\rm pre}}$
and dimensionless $b_{\rm pre}=0.36$:

$$
\begin{equation}
 I_s=\left(\frac{c_l}{a_{\rm pre}}\right)^{1/b_{\rm pre}}.
\end{equation}
$$

(3) Positive local cloud liquid, rain, ice, or snow water content selects
in-cloud scavenging; otherwise below-cloud scavenging is used. Wet
deposition requires $I_s\geq0.01$ mm h$^{-1}$.

(4) Each branch independently selects empirical aerosol scavenging if
$A>0$, otherwise Henry-law gas scavenging if $H^\ominus>0$. An
unconfigured branch has zero scavenging. The rates are

$$
\begin{equation}
 \Lambda_{\rm aerosol}=A I_s^B\eta,\qquad
 \Lambda_{\rm gas}=\frac{H(T)RT\eta}{\Delta z_c}
                    \frac{I_s}{3.6\times10^6},
\end{equation}
$$

where $A$ has units s$^{-1}$(mm h$^{-1}$)$^{-B}$, $B$ and the retention
factor $\eta$ are dimensionless, $H$ has units mol m$^{-3}$ Pa$^{-1}$,
$R$ is the universal gas constant, and $\Delta z_c$ is the cloud-layer
depth in metres, calculated as $\Delta z_c=1000H_0\ln(p_{cb}/p_{ct})$,
with $H_0=7$ km. The factor
$3.6\times10^6$ converts mm h$^{-1}$ to m s$^{-1}$. Henry's constant is

$$
\begin{equation}
  H(T)=H^\ominus\exp\left[C\left(\frac{1}{T}-\frac{1}{T^\ominus}\right)\right],
\end{equation}
$$

with $C=-\Delta_{\rm sol}H/R$ in kelvin and
$T^\ominus=298.15$ K. Selected species defaults are listed below;
Sander (2023) provides a current Henry-law compilation. Setting
`WET_DEPO_SO2_PH` to a positive pH applies an SO$_2$ dissociation
correction to in-cloud Henry-law scavenging only, as described by
[Liu et al. (2023)](https://doi.org/10.5194/gmd-16-5197-2023) in their
improved treatment of SO$_2$ depletion. The mass update is $m_{\rm new}=m_{\rm old}\exp(-\Lambda\Delta t)$;
the same factor applies to generic VMR. Negative individual timesteps
mathematically reverse this loss.


| Species      | $H^\ominus$ (mol m$^{-3}$ Pa$^{-1}$ at 298.15 K) | $C$ (K) |
| ------------ | ------------------ | ------|
| $\sf{CF_2Cl_2}$ |  3.0 $\cdot 10^{-5}$ | 3500 |
| $\sf{CFCl_3}$  | 1.1 $\cdot 10^{-4}$ | 3300 |
| $\sf{CH_4}$    | 1.4 $\cdot 10^{-5}$ | 1600 |
| $\sf{CO}$      | 9.7 $\cdot 10^{-6}$ | 1300 |
| $\sf{CO_2}$    | 3.3 $\cdot 10^{-4}$ | 2400 |
| $\sf{N_2O}$    | 2.4 $\cdot 10^{-4}$ | 2600 |
| $\sf{NH_3}$    | 5.9 $\cdot 10^{-1}$ | 4200 |
| $\sf{HNO_3}$   | 2.1 $\cdot 10^3$    | 8700 |
| $\sf{NO}$      | 1.9 $\cdot 10^{-5}$ | 1600 |
| $\sf{NO_2}$    | 1.2 $\cdot 10^{-4}$ | 2400 |
| $\sf{O_3}$     | 1.0 $\cdot 10^{-4}$ | 2800 |
| $\sf{SF_6}$    | 2.4 $\cdot 10^{-6}$ | 3100 |
| $\sf{SO_2}$    | 1.3 $\cdot 10^{-2}$ | 2900 |

## Dry deposition

Dry deposition reduces particle-associated tracer mass or volume mixing
ratio; sedimentation separately changes particle position. Set
`DRY_DEPO_MODE=0` (the default) to disable dry deposition, `1` to use the
positive prescribed velocity `DRY_DEPO_VDEP` (m/s), or `2` to calculate an aerosol
velocity from particle radius `rp` and density `rhop` using the [sedimentation velocity](#sedimentation).
`DRY_DEPO_VDEP` does not activate deposition and is ignored in mode 2.
Both active modes use the lowermost `DRY_DEPO_DZ` metres above the local
surface (default 30 m). This replaces the former pressure-thickness
parameter `DRY_DEPO_DP`; the two layers and their results differ. Old
pressure-thickness values cannot be reused as metres.

In mode 2, the aerosol velocity $v_{dep}$ is calculated from particle
pressure, interpolated atmospheric temperature, radius, and density as
described in Hoffmann et al. (2022). Nonpositive calculated velocities
produce no dry-deposition loss. In mode 1, $v_{dep}$ is the prescribed
constant velocity, including when aerosol quantities are present.

For both modes, the loss uses the deposition velocity $v_{dep}$, each
particle's signed time step $\Delta t$, and the surface layer depth
$\Delta z=\texttt{DRY\_DEPO\_DZ}$:

$$
\begin{equation}
  m(t+\Delta t)=m(t) \mathrm{exp} \left ( -\frac{\Delta t v_{dep}}{\Delta z} \right )
\end{equation}
$$

For negative time steps, the exponential mathematically reverses the
forward loss and may increase airborne mass.
The layer boundary is evaluated in pressure coordinates with the fixed
scale height $H_0$: $p_{\mathrm{limit}}=p_s\exp[-\Delta z/(1000H_0)]$,
where $H_0$ is in km, $\Delta z$ is in m, and $p_s$ is local surface
pressure. This is layer-averaged loss, not explicit surface contact.

## Chemistry grid

The chemistry grid estimates local tracer mole fractions for use in OH,
aqueous oxidation and KPP chemistry. It sums the mass `m` of active
particles in geographic longitude, latitude and log-pressure altitude
cells configured by `CHEMGRID_*`. In ensemble mode, masses are accumulated
separately for each ensemble. The cell mass is converted to a dimensionless
mole fraction `Cx` using the air density at the cell centre, cell volume
and the tracer molar mass (`MOLMASS`).

The diagnostic requires both `m` and `Cx` and a positive molar mass.
Without both quantities the grid does not update `Cx`. Particles outside
the grid retain their previous or prescribed `Cx`, which may affect
chemical loss rates. Choose grid bounds and resolution with care.
Cartesian/UTM chemistry grids are unsupported. In domain-decomposed runs,
accumulation is rank-local, so cells crossing subdomain boundaries may
not contain the full tracer mass. Rank-independent agreement and GPU
runtime validation remain outstanding.

## Hydroxyl chemistry

The hydroxyl radical (OH) is an important oxidant in the atmosphere,
causing the decomposition of many gas-phase species. The oxidation of
different gas-phase species with OH can be classified into two main
categories, bimolecular reactions (e.g., reactions of $\sf{CH_4}$ or
$\sf{NH_3}$), and termolecular reactions (e.g., CO or $\sf{SO_2}$).

`OH_CHEM_REACTION=0` disables OH chemistry. Active modes require a valid
`CLIM_OH_FILENAME`; `OH_CHEM_BETA` controls optional diurnal variation.
At least one of the quantities `m` and `vmr` is required. The selected
reaction mode determines the meaning of the `OH_CHEM` coefficients.

`OH_CHEM_REACTION=1` uses a constant bimolecular coefficient;
`OH_CHEM_REACTION=2` uses the Arrhenius form

$$
\begin{equation}
  k(T)=A \times \mathrm{exp} \left ( -\frac{E}{RT} \right )
\end{equation}
$$

where $A$ is `OH_CHEM[0]` in cm$^3$ molecule$^{-1}$ s$^{-1}$ and
$E/R$ is `OH_CHEM[1]` in K. Mode 1 uses only `OH_CHEM[0]`.
Both modes multiply the coefficient by OH number density to obtain a
first-order loss rate. The modes and their coefficients can describe
species other than SO$_2$.

`OH_CHEM_REACTION=3` uses the existing termolecular falloff expression
with low- and high-pressure limits

$$
\begin{equation}
  k_0=k_0^{298} \left ( \frac{T}{298} \right )^{-n}, \quad
  k_\infty=k_\infty^{298} \left ( \frac{T}{298}\right )^{-m} .
\end{equation}
$$

The coefficients `OH_CHEM[0]` through `OH_CHEM[3]` specify
$k_0^{298}$, $n$, $k_\infty^{298}$, and $m$, respectively. Both limiting
coefficients must be positive. The low-pressure coefficient is in
cm$^6$ molecule$^{-2}$ s$^{-1}$ and the high-pressure coefficient in
cm$^3$ molecule$^{-1}$ s$^{-1}$. With air number density $[M]$ in
molecules cm$^{-3}$, MPTRAC uses the falloff expression

$$
k=\frac{k_0[M]}{1+k_0[M]/k_\infty}
\,0.6^{1/(1+\log_{10}^2(k_0[M]/k_\infty))}.
$$

For comparison, selected bimolecular Arrhenius coefficients (mode 2)
are listed below.

| Reaction | A (cm³ molecule⁻¹ s⁻¹) | E/R (K) |
| --- | --- | --- |
| $\sf{CH}_4+\sf{OH} \to \sf{CH}_3+\rm{H_2O}$ | $2.45\times10^{-12}$ | 1775 |
| $\sf{NH}_3+\sf{OH} \to \sf{H_2O}+\rm{NH}_2$ | $1.7\times10^{-12}$ | 710 |
| $\sf{O}_3+\sf{OH} \to \sf{HO}_2+\rm{O}_2$ | $1.7\times10^{-12}$ | 940 |

Based on the bimolecular reaction rate k=k(T) or the termolecular
reaction rate k=k(T, [M]), the loss of mass of the gas-phase species
over time is calculated from

$$
\begin{equation}
m(t+\Delta t)=m(t) \mathrm{exp} (-k[OH] \Delta t).
\end{equation}
$$

The same exponential factor applies to configured generic VMR. OH number
density is calculated from air number density and the OH mixing ratio.
The mixing ratio is obtained from the monthly mean zonal mean
climatology of Pommrich et al. (2014). This prescribed climatology does
not resolve local variations in atmospheric composition; optional diurnal
scaling does not replace a fully coupled chemistry calculation.

The [chemistry grid](#chemistry-grid) supplies the local tracer mole
fraction `Cx` when configured. For `SPECIES=SO2`, an empirical
high-concentration plume correction reduces the effective OH abundance;
this correction also remains active when `SPECIES` is unspecified for
compatibility with existing configurations. An explicitly selected other
species uses the configured OH kinetics without the SO$_2$ plume
correction. The correction coefficients apply to the *numerical mole
fraction*, not to a value converted to ppbv, and represent the empirical
oxidant-availability fit of [Liu et al. (2025)](https://doi.org/10.5194/acp-25-4403-2025).

## Aqueous SO2 oxidation by H2O2

Aqueous oxidation removes SO$_2$ by reaction with dissolved H$_2$O$_2$
in cloud or rain water. Set `H2O2_CHEM_REACTION=1` to enable this
simplified parameterization (0 disables it). It requires a valid
`CLIM_H2O2_FILENAME`. It uses a monthly
H$_2$O$_2$ mixing-ratio climatology, SO$_2$ dissolution and first
dissociation, and the local liquid-water volume fraction. The Henry
constants stored in MPTRAC have units mol m$^{-3}$ Pa$^{-1}$, so their
products with $RT$ are dimensionless. The aqueous reaction coefficient
has units L$^2$ mol$^{-2}$ s$^{-1}$ and follows

$$
k(T)=9.1\times10^7\exp\!\left[-\frac{29700}{R}
\left(\frac1T-\frac1{298.15}\right)\right].
$$

The resulting effective first-order loss rate multiplies the SO$_2$
tracer mass or VMR by $\exp(-\lambda\Delta t)$; H$_2$O$_2$ is prescribed
and is not depleted by this module. The same SO$_2$ plume correction and species-selection rules as in
[OH chemistry](#hydroxyl-chemistry) apply. The aqueous approximation is
described by [Liu et al. (2023)](https://doi.org/10.5194/gmd-16-5197-2023);
the reaction-rate temperature dependence uses the positive activation
energy reported by Maaß et al. (1999). The published Liu et al. equation
displays the opposite exponent sign; MPTRAC retains its existing rate.

## Long-lived tracer chemistry

Long-lived tracer chemistry represents photolysis and reaction with
O($^1$D) for CCl$_4$, CFC-11, CFC-12, and N$_2$O. Enable it with
`TRACER_CHEM=1` (default 0) and configure the desired quantities
`Cccl4`, `Cccl3f`, `Cccl2f2`, or `Cn2o`. The module requires the
photolysis file `CLIM_PHOTO` and O($^1$D) file `CLIM_O1D_FILENAME`,
whose default paths point to the bundled climatologies. Prescribed
[boundary values](#prescribed-tracer-boundary-values) are independent
of chemistry.

The species-specific volume mixing ratio evolves as

$$
C(t+\Delta t)=C(t)\exp\!\left[-\left(J+A\exp(-B/T)[\mathrm{O}(^1\mathrm{D})]\right)\Delta t\right].
$$

Here $J$ is the climatological photolysis frequency (s$^{-1}$), $A$ is
the reaction coefficient (cm$^3$ molecule$^{-1}$ s$^{-1}$), $B$ is its
temperature parameter (K), $T$ is air temperature (K), and
$[\mathrm{O}(^1\mathrm{D})]$ is molecular number density (molecules
cm$^{-3}$) derived from the O($^1$D) mixing-ratio climatology. The
photolysis lookup also uses solar zenith angle and total-column ozone.
The individual particle timestep $\Delta t$ is signed; negative steps
mathematically reverse the prescribed loss. The halocarbon coefficients
account for parent-preserving O($^1$D) quenching, following the
evaluated reaction channels and direct CFC-11 reactive-rate measurements
(NASA/JPL Evaluation 19-5; Baasandorj et al., 2013). For CFC-12, JPL
lists 14% physical quenching, 76% ClO-producing reactions, and 10% other
product-forming reactions. Both product-forming channels destroy CFC-12,
giving a parent-loss fraction of 0.86. SPARC (2013) quotes a 0.76 yield
associated with ClO formation; that yield alone does not include the
other product-forming channel.
This module updates neither generic tracer mass nor `mloss_decay`.

## KPP chemistry

MPTRAC optionally integrates a chemical reaction mechanism generated with
the Kinetic PreProcessor (KPP). The compiled mechanism is used to initialize
parcel concentrations and reaction coefficients from the particle state and
meteorological and climatological inputs. A Rosenbrock solver (Rodas3)
integrates the reaction system; valid results are mapped back to particle
quantities. Failed integrations, nonfinite results, or negative SO2
concentrations are not applied.

This is an experimental module. Build with `KPP=1` and enable it with `KPP_CHEM=1` (off by default).
The quantities `m` and `Cx` are required. `DT_KPP` (default 1800 s) must be
a positive integer multiple of `DT_MOD`. The existing mechanism and a
complete example configuration are exercised by
[`tests/kpp_test`](https://github.com/slcs-jsc/mptrac/tree/master/tests/kpp_test).

The current solver always integrates over the full positive `DT_KPP`
interval, including particles released shortly before a chemistry event
and backward trajectories. Partial-interval and backward chemistry
semantics and GPU runtime agreement require further validation.

## Exponential decay

Generic first-order decay represents prescribed tracer loss over the
individual particle timestep $\Delta t$:

$$
\begin{equation}
m(t+\Delta t)=m(t)\mathrm{exp} \left ( -\frac{\Delta t}{t_e} \right ).
\end{equation}
$$

The e-folding lifetime $t_e$ is specified by `TDEC_TROP` and
`TDEC_STRAT`, both in seconds. Both zero values disable this module;
both must be finite and positive to enable it. MPTRAC blends the two
lifetimes as $t_e=w\,\texttt{TDEC\_TROP}+(1-w)\,\texttt{TDEC\_STRAT}$,
with a smooth transition extending 1 km on either side of the tropopause
in log-pressure altitude (2 km total). It applies the factor to configured generic mass `m`
and volume mixing ratio `vmr`; for mass it also accumulates
`mloss_decay` and `loss_rate` when present. This process is independent
of `TRACER_CHEM` and of the radionuclide activity-decay module. Signed
individual timesteps mathematically reverse loss in backward runs.

### Radionuclide decay and deposition

Radioactive decay changes airborne radionuclide activities, while
radioactive deposition transfers activity to a ground inventory.
Enable the processes independently with `RADIO_DECAY=1` and
`RADIO_DEPO=1` (both default to 0).
Particle activities are in Bq. `RADIO_DECAY` applies to `Arn222`, `Apb210`,
`Abe7`, `Acs137`, `Ai131`, and `Axe133`. Only Pb-210, Be-7, Cs-137, and
aerosol-bound I-131 have deposition parameterizations. The half-lives are
3.8235 days for Rn-222, 22.3 years for Pb-210, 53.22 days for Be-7,
30.05 years for Cs-137, 8.02 days for I-131, and 5.2474 days for Xe-133.
For each individual signed timestep, airborne decay follows
$A(t+\Delta t)=A(t)\exp[-(\ln 2)\Delta t/T_{1/2}]$. Negative timesteps
mathematically reverse this decay. Rn-222 decay also produces Pb-210 through
a simplified parent–daughter update; Rn-222 and Xe-133 have no deposition
inventories.

The activity $A$ of a parcel is reduced over a model time step according to

$$
A(t+\Delta t)=A(t)\exp[-(k_\mathrm{dry}+k_\mathrm{wet})\Delta t].
$$

This equation describes deposition loss only. `RADIO_DEPO` applies it only
for positive individual timesteps; radioactive decay is a separate process.

Radioactive dry deposition uses the same `DRY_DEPO_DZ` metre layer above
the local surface, independently of `DRY_DEPO_MODE`. For its thickness
$\Delta z$, the rate is
$k_\mathrm{dry}=v_\mathrm{d}/\Delta z$. The fixed deposition velocities are
0.002 m s$^{-1}$ for Pb-210 and Cs-137, 0.001 m s$^{-1}$ for Be-7, and
0.0005 m s$^{-1}$ for aerosol-bound I-131.

Wet deposition is applied below the diagnosed cloud top when the precipitation
proxy

$$
I_s=\left(\frac{c_l}{p_0}\right)^{1/p_1}
$$

is at least 0.01 mm h$^{-1}$. Here, $c_l$ is total column cloud water and $p_0$ and $p_1$
are `WET_DEPO_PRE[0]` and `WET_DEPO_PRE[1]`. The wet rates are
$10^{-4} I_s \eta$ s$^{-1}$ for Pb-210 and Cs-137 and
$5\times10^{-5} I_s \eta$ s$^{-1}$ for Be-7 and I-131. Equivalently,
$k_\mathrm{wet}=c_i I_s\eta$, where the empirical defaults $c_i$ have units
s$^{-1}$(mm h$^{-1}$)$^{-1}$; their original provenance has not been
established. The retention factor
$\eta$ uses `WET_DEPO_IC_RET_RATIO` in cold in-cloud conditions and
`WET_DEPO_BC_RET_RATIO` below cold clouds, with temperature interpolation for
mixed-phase clouds.

The half-lives, dry deposition velocities, and wet deposition coefficients are
defined as `RADIO_HALF_LIFE_*`, `RADIO_DRY_VDEP_*`, and
`RADIO_WET_COEFF_*` macros in `mptrac.h`. Each definition is guarded by
`#ifndef` and can be replaced at compile time, for example with
`make DEFINES="-DRADIO_DRY_VDEP_CS137=0.0015"`.

Deposited activities are accumulated in Bq per cell on the `GRID_*` grid and
written by `DEPO_*` as Bq m$^{-2}$. With `RADIO_DECAY=1`, deposited activity
continues to decay at output time; without decay, output is cumulative
deposition. Activity deposited outside the configured grid is removed from
air but not recorded in the ground inventory. Ground inventories are not
contained in atmospheric restart files, so a restarted run begins with zero
ground inventory.

The radionuclide deposition module currently requires a latitude/longitude
meteorological grid (`MET_COORD_TYPE=0`). Domain-decomposed simulations are
not yet supported; enabling `RADIO_DEPO` in a DD build terminates with an
error rather than producing incomplete ground inventories.

## Age-of-air reference clock

The particle quantity `aoa` stores a reference-contact timestamp, in seconds
since 2000-01-01 00:00 UTC; it does not store elapsed age. At observation
time $t$, the transit time relative to that reference is $t-\mathrm{aoa}$.
Particle initialization sets `aoa` to the particle time. In a forward run,
the [configured boundary region](#prescribed-tracer-boundary-values)
resets it to the time of the last sampled contact.
Without such resets, it normally remains the initialization or release time.
Contacts are resolved at model timestep intervals, rather than at the exact
crossing time. Backward trajectories need a separately defined reference:
repeated contacts overwrite the timestamp as integration proceeds backward.

Inter-parcel mixing also mixes `aoa`. At a common observation time, linear
mixing of timestamps is equivalent to linear mixing of elapsed ages when the
particle representation and mixing weights reflect the intended air fractions.
The resulting `aoa` is an effective mean clock timestamp, not an individual
particle's literal last contact time. It does not retain the full age spectrum.

Particle output stores `aoa` as a timestamp. Grid and ensemble statistics
of `aoa` likewise describe reference timestamps, not elapsed ages. At a
common observation time, subtract the mean timestamp from that time to
obtain mean elapsed age; the standard deviation is unchanged and is
expressed in seconds.

## Boundary conditions

### Particle positions

At the start of each active particle step, MPTRAC clips pressure at the
model top and, for pressures greater than 300 hPa, at the local surface. After advection and the position-changing modules, it reflects
vertical overshoots at these boundaries in log-pressure altitude, using the pressure transform
$p\mapsto p_b^2/p$ at boundary pressure $p_b$. Geographic longitudes are
wrapped into the interval [-180°, 180°), and crossings of the poles are
handled by reflecting latitude and shifting longitude by 180°. These
position checks skip particles with zero individual timestep.

### Prescribed tracer boundary values

The `BOUND_*` parameters define a latitude and pressure region
(`BOUND_LAT0` < `BOUND_LAT1`, `BOUND_P0` > `BOUND_P1`). Optional positive
`BOUND_DPS`, `BOUND_DZS`, `BOUND_ZETAS` limits and `BOUND_PBL` further
restrict the region relative to the surface or diagnosed PBL top.

Within the region, `BOUND_MASS` and `BOUND_VMR` can prescribe particle
mass and volume mixing ratio, optionally with linear time trends
(`BOUND_MASS_TREND`, `BOUND_VMR_TREND`). Configured climatological time
series can prescribe the mixing ratios of CCl4, CFC-11, CFC-12, N2O, and
SF6. The [age-of-air reference clock](#age-of-air-reference-clock) is also
reset here. Boundary values are applied before and after the tracer
processes within a model step; they need not conserve tracer mass.

## Backward simulations

Set `DIRECTION=-1` for backward trajectory integration. Resolved advection
and sedimentation use signed particle timesteps, while fixed-K diffusion
uses their magnitude and stochastic convection and mixing remain
redistribution processes. These stochastic operations do not reconstruct
the unique forward history of an air parcel.

Several first-order chemical and deposition losses mathematically reverse
their exponential factors for negative timesteps; this can increase tracer
mass or concentration. Radioactive deposition is applied only in forward
time, and the current KPP solver uses a positive chemistry interval in
either direction. A backward calculation with these processes is not
automatically a physical inverse or an adjoint of a forward simulation.
Select the enabled modules according to the intended scientific application.
