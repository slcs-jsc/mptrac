/*
  This file is part of MPTRAC.
  
  MPTRAC is free software: you can redistribute it and/or modify it
  under the terms of the GNU General Public License as published by
  the Free Software Foundation, either version 3 of the License, or
  (at your option) any later version.
  
  MPTRAC is distributed in the hope that it will be useful,
  but WITHOUT ANY WARRANTY; without even the implied warranty of
  MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
  GNU General Public License for more details.
  
  You should have received a copy of the GNU General Public License
  along with MPTRAC. If not, see <http://www.gnu.org/licenses/>.
  
  Copyright (C) 2013-2026 Forschungszentrum Juelich GmbH
*/

/*! 
  \file
  MPTRAC library declarations.
*/

/*! 
  \mainpage
  
  MPTRAC (Massive-Parallel Trajectory Calculations) is a
  high-performance Lagrangian particle dispersion model for
  simulating atmospheric transport in the free troposphere and
  stratosphere. The code supports large ensembles of air parcels and
  combines trajectory calculations with optional modules for diffusion,
  convection, sedimentation, chemistry, deposition, and diagnostic
  post-processing.

  This Doxygen manual is the API and source-code reference for the
  MPTRAC core library and command-line tools. It is intended to
  complement, not replace, the project-level documentation in the
  repository.

  \section mainpage_start_here Start here

  - For installation, build instructions, and a project overview, see
    the [README](https://github.com/slcs-jsc/mptrac/blob/master/README.md).
  - For usage guidance, application workflows, and control-file syntax,
    see the [User Manual](https://slcs-jsc.github.io/mptrac).
  - For source code, issues, and contributions, see the
    [GitHub repository](https://github.com/slcs-jsc/mptrac).

  \section mainpage_api_map API map

  Important entry points in this Doxygen manual include:

  - [mptrac.h](mptrac_8h.html): public declarations, constants, data
    structures, and function prototypes.
  - [mptrac.c](mptrac_8c.html): core implementation of the MPTRAC
    library routines.
  - [ctl_t](structctl__t.html): control parameters used by the
    command-line applications and library workflows.
  - [atm_t](structatm__t.html): air parcel state vectors and associated
    metadata.
  - [met_t](structmet__t.html): meteorological fields and diagnostics.
  - [clim_t](structclim__t.html): climatological input data.
  - [cache_t](structcache__t.html): interpolation and runtime cache
    structures.

  \section mainpage_apps Command-line applications

  MPTRAC provides a set of standalone tools built from the `src/`
  directory. Commonly used entry points are:

  - [trac](trac_8c.html): main trajectory calculation program.
  - [atm_init](atm__init_8c.html): initialize air parcel ensembles.
  - [atm_split](atm__split_8c.html): split or duplicate particle sets.
  - [atm_select](atm__select_8c.html): select subsets of particle data.
  - [atm_stat](atm__stat_8c.html): compute statistics from particle output.
  - [met_map](met__map_8c.html), [met_prof](met__prof_8c.html), and
    [met_zm](met__zm_8c.html): meteorological diagnostics and analysis.

  These file pages document the corresponding source files and, where
  available, the command-line entrypoints. The user manual remains the
  better place for end-to-end examples and application recipes.

  \section mainpage_parallel Parallel execution

  MPTRAC supports OpenMP throughout the core code and can optionally be
  compiled with MPI and OpenACC/GPU support depending on the selected
  build configuration. Build flags and external dependencies are
  documented in the repository `README.md`, `DEPENDENCIES.md`, and the
  developer manual.

  \section mainpage_reference_docs Related documentation

  - [README](https://github.com/slcs-jsc/mptrac/blob/master/README.md):
    installation, build, and project overview.
  - [User Manual](https://slcs-jsc.github.io/mptrac): application
    usage, configuration, and scientific background.
  - [Contributing Guide](https://github.com/slcs-jsc/mptrac/blob/master/CONTRIBUTING.md):
    contribution workflow.
  - [Code of Conduct](https://github.com/slcs-jsc/mptrac/blob/master/CODE_OF_CONDUCT.md):
    collaboration guidelines.

  \section mainpage_citation Citation

  If you use MPTRAC in scientific work, please cite the relevant
  publications:

  - Hoffmann, L., Clemens, J., Griessbach, S., Haghighi Mood, K.,
    Heng, Y., Khosrawi, F., Liu, M., Lu, Y.-S., Meyer, C., Nobre
    Wittwer, N., Wu, X., Zou, L., MPTRAC: A high-performance
    Lagrangian transport model for atmospheric air parcel dispersion,
    Journal of Open Source Software, 10(111), 8177,
    https://doi.org/10.21105/joss.08177, 2025.

  - Hoffmann, L., Baumeister, P. F., Cai, Z., Clemens, J., Griessbach,
    S., Günther, G., Heng, Y., Liu, M., Haghighi Mood, K., Stein, O.,
    Thomas, N., Vogel, B., Wu, X., and Zou, L.: Massive-Parallel
    Trajectory Calculations version 2.2 (MPTRAC-2.2): Lagrangian
    transport simulations on graphics processing units (GPUs),
    Geosci. Model Dev., 15, 2731–2762,
    https://doi.org/10.5194/gmd-15-2731-2022, 2022.

  - Hoffmann, L., Rößler, T., Griessbach, S., Heng, Y., and Stein, O.:
    Lagrangian transport simulations of volcanic sulfur dioxide
    emissions: Impact of meteorological data products,
    J. Geophys. Res. Atmos., 121, 4651–4673,
    https://doi.org/10.1002/2015JD023749, 2016.

  For a complete list of related publications and references, please
  visit the [references page](https://slcs-jsc.github.io/mptrac/references).

  \section mainpage_license License

  MPTRAC is distributed under the terms of the
  [GNU General Public License v3.0](https://github.com/slcs-jsc/mptrac/blob/master/COPYING).
  This open-source license ensures that MPTRAC remains free to use,
  modify, and distribute, while encouraging community-driven
  development.

  \section mainpage_contributing Contributing

  We welcome contributions to MPTRAC from both researchers and
  developers.  If you encounter bugs, have suggestions, or want to
  propose new features, please use the
  [issue tracker](https://github.com/slcs-jsc/mptrac/issues)
  to report problems or ideas.

  Contributions to the codebase, including bug fixes and enhancements,
  can be submitted via
  [pull requests](https://github.com/slcs-jsc/mptrac/pulls).
  For detailed instructions on contributing, please see the
  contributing guidelines in the repository.

  \section mainpage_contact Contact

  For inquiries, support, or collaboration opportunities, please
  contact:

  Dr. Lars Hoffmann  

  Jülich Supercomputing Centre, Forschungszentrum Jülich, Germany

  e-mail: <l.hoffmann@fz-juelich.de>
*/

#ifndef LIBTRAC_H
#define LIBTRAC_H

/** @defgroup mptrac_interface High-level interface
 * @brief Model setup, data exchange, timestep execution, and output entry points.
 * @details These functions form the main library workflow used by the
 * trajectory driver and external callers. mptrac_alloc() creates the
 * principal model objects, while mptrac_read_ctl(), mptrac_read_clim(),
 * and mptrac_read_atm() load configuration and initial data.
 * mptrac_get_met() supplies successive meteorological snapshots to
 * mptrac_run_timestep(), which invokes the enabled transport and process
 * modules. mptrac_write_output() schedules the requested products, and
 * mptrac_free() releases allocated objects. The caller controls the time
 * loop and must follow the initialization and final-step sequence described
 * in the user manual. In OpenACC builds, mptrac_update_host() and
 * mptrac_update_device() make host/device synchronization explicit. The
 * entry points operate on @ref ctl_t, @ref atm_t, @ref met_t, and the other
 * structures described in @ref mptrac_model "model state"; their specialized
 * readers, modules, and writers remain documented in the related groups.
 */
/** @defgroup mptrac_model Model configuration, state and execution
 * @brief Control settings, parcel and runtime state, lifecycle, timesteps, and logging.
 * @details @ref ctl_t holds run controls and the mapping from configured
 * quantity names to indices in @ref atm_t. Particle arrays in atm_t have
 * compile-time capacities, but only active parcels and quantities take part
 * in a run. @ref cache_t stores per-particle timesteps, perturbations, and
 * other runtime state that must follow the particle ordering. This group
 * also contains capacity constants, allocation and logging macros, timing
 * support, and the random-number routines module_rng_init() and
 * module_rng(). The timestep and observation-window helpers support the
 * scheduling performed by @ref mptrac_interface "the high-level interface".
 * Keep quantity indices and cache entries aligned with their parcels when
 * sorting or migrating particles; @ref mptrac_parallel "parallel execution"
 * handles those transfers. The model state is shared by transport,
 * physics, diagnostics, and input/output routines.
 */
/** @defgroup mptrac_transport Atmospheric transport
 * @brief Advection, parcel positioning, boundary conditions, and vertical trajectories.
 * @details This group advances parcel positions and applies the positional
 * rules used by the timestep driver. module_timesteps() determines which
 * parcels participate in a step and their individual signed timesteps.
 * module_advect() integrates motion from resolved winds supplied through
 * @ref mptrac_meteorology "meteorological data" and
 * @ref mptrac_interpolation "interpolation". The selected vertical mode
 * may use pressure, zeta, or eta on native model levels; downstream
 * process modules continue to use parcel pressure. module_isosurf() adds
 * the configured isosurface constraint, while module_position() checks
 * positions around movement and module_bound_cond() applies prescribed
 * tracer boundary conditions. Initialization routines establish state
 * needed by advection and isosurface modes. @ref atm_t holds the parcel
 * coordinates; @ref cache_t carries their associated timestep and
 * isosurface state. @ref mptrac_interface "The high-level driver" selects
 * and orders these operations each model step.
 */
/** @defgroup mptrac_mixing Convection and mixing
 * @brief Convective transport, diffusion, boundary-layer processes, and mixing.
 * @details These optional modules represent unresolved movement and
 * exchange in addition to the resolved advection in @ref mptrac_transport.
 * module_diff_turb() applies configured turbulent diffusion;
 * module_diff_pbl() provides the optional PBL-specific scheme, and
 * module_diff_meso() uses correlated mesoscale wind perturbations.
 * module_convection() handles the configured convective transport, while
 * module_mixing() exchanges tracer quantities among parcels. The weighting
 * helpers pbl_weight() and tropo_weight() distinguish atmospheric regions
 * for relevant parameterizations. The modules use @ref met_t fields and
 * @ref ctl_t settings, and stochastic schemes draw from the random-number
 * support in @ref mptrac_model. Perturbation state in @ref cache_t must
 * remain aligned with @ref atm_t when particles are sorted or exchanged.
 * Invocation intervals and module order are controlled by
 * mptrac_run_timestep(), rather than by these routines independently.
 */
/** @defgroup mptrac_chemistry Chemistry and deposition
 * @brief Chemical transformations, decay, sedimentation, deposition, and process parameters.
 * @details This group changes parcel quantities or removes material through
 * configured processes. module_chem_init() prepares chemistry state, and
 * module_chem_grid() derives concentrations needed by selected reactions.
 * The OH, aqueous H2O2, tracer, and optional KPP modules use combinations
 * of @ref clim_t and @ref met_t data. Separate routines implement generic
 * decay, radioactive decay, sedimentation, and wet or dry deposition.
 * @ref depo_t holds ground inventories accumulated by radioactive
 * deposition; its contents are distinct from the particle state in
 * @ref atm_t and are not part of particle restart files. Constants in this
 * group record the rates and reference values used by these processes.
 * @ref ctl_t selects the enabled modules, and mptrac_run_timestep() invokes
 * them in a defined order after transport and mixing. Output of deposition
 * inventories belongs to @ref mptrac_diagnostics "diagnostics".
 */
/** @defgroup mptrac_meteorology Meteorological data
 * @brief Meteorological fields, input and output, preprocessing, and derived quantities.
 * @details @ref met_t stores a meteorological snapshot, including grid
 * coordinates, surface fields, vertical profiles, and derived diagnostics.
 * Its arrays have fixed capacities, while dimensions in the structure
 * identify active extents. Readers accept supported NetCDF, binary, and
 * GRIB inputs; format-specific routines populate the same internal fields.
 * Preprocessing derives quantities such as boundary-layer, cloud,
 * geopotential, and tropopause information for transport and physics.
 * Writers export supported meteorological formats, with native-level
 * information subject to the format's documented limits. The
 * @ref mptrac_interface "high-level interface" selects and loads snapshots;
 * @ref mptrac_interpolation "interpolation" uses the two surrounding
 * snapshots when sampling winds or other fields at parcel positions.
 * Pressure-level and native-level paths have different input requirements,
 * so a reader's coordinate and unit conventions matter to downstream
 * modules.
 */
/** @defgroup mptrac_climatology Climatological data
 * @brief Climatological fields, readers, and lookup calculations.
 * @details @ref clim_t collects reference fields used when a process needs
 * information beyond the current meteorological snapshots. Its component
 * structures @ref clim_photo_t, @ref clim_ts_t, and @ref clim_zm_t represent
 * photolysis data, time series, and zonal means. Readers initialize these
 * tables, while clim_oh(), clim_photo(), clim_ts(), clim_zm(), and
 * clim_tropo() evaluate them for a requested time and location. The
 * climatology capacities in this group bound the supported input grids.
 * Chemistry and some transport or boundary-condition calculations obtain
 * these values through @ref mptrac_chemistry and @ref mptrac_transport.
 * Climatological lookup is distinct from sampling the time-varying
 * @ref met_t snapshots: callers must initialize the configured tables
 * before using modules that depend on them. The high-level workflow
 * loads climatology through mptrac_read_clim().
 */
/** @defgroup mptrac_interpolation Interpolation and grid lookup
 * @brief Spatial and temporal interpolation, grid searches, and splines.
 * @details These routines locate parcel coordinates within meteorological
 * grids and sample fields between grid points and snapshot times.
 * intpol_met_space_2d() and intpol_met_space_3d() handle spatial fields;
 * intpol_met_time_2d() and intpol_met_time_3d() combine successive
 * snapshots. intpol_met_4d_zeta() supports the native-coordinate path,
 * and intpol_tropo_3d() samples tropopause information. The locate_*
 * functions search regular, irregular, and vertical coordinate axes;
 * spline() and the interpolation macros provide lower-level operations.
 * Grid metadata and values come from @ref met_t in
 * @ref mptrac_meteorology, while @ref mptrac_transport and other process
 * modules request values at particle positions. Coordinate normalization,
 * monotonicity, active grid extents, and the distinction between pressure
 * and native levels determine which interpolation path is valid. These
 * helpers do not own the meteorological snapshots.
 */
/** @defgroup mptrac_io Data formats and input/output
 * @brief Parcel and observation files, compression, and format helpers.
 * @details Format-specific readers and writers convert @ref atm_t parcel
 * state to and from ASCII, binary, NetCDF, and CLaMS representations.
 * Observation readers and read_kernel() supply external data used by
 * verification and sampling diagnostics. Compression helpers encode or
 * decode supported meteorological cache formats, while NetCDF and ecCodes
 * macros centralize repetitive format operations and error checks.
 * High-level entry points in @ref mptrac_interface choose formats and
 * filenames; this group implements the lower-level file operations.
 * Meteorological readers and writers remain together in
 * @ref mptrac_meteorology because they also interpret field and grid
 * conventions. Optional compression and GRIB paths depend on their build
 * features. Particle files preserve configured quantities and coordinates,
 * but are not complete checkpoints for random-generator, cache, or
 * deposition-inventory state.
 */
/** @defgroup mptrac_diagnostics Output and diagnostics
 * @brief Budgets, grids, statistics, profiles, and analysis output.
 * @details These routines turn model state into products for analysis and
 * verification. write_budget(), write_grid(), and write_ens() summarize
 * parcels; write_csi() compares modeled and observed distributions, while
 * write_prof(), write_sample(), and write_station() use configured
 * observation or sampling locations. write_depo() exports accumulated
 * @ref depo_t inventories, and write_vtk() provides a visualization format.
 * Statistical and kernel-weight helpers support those calculations.
 * mptrac_write_output() in @ref mptrac_interface determines which products
 * are due and prepares host data when needed. Most diagnostics consume
 * @ref atm_t, and some also sample @ref met_t through
 * @ref mptrac_interpolation. With domain decomposition, output represents
 * each rank's local parcels; combination rules depend on the statistic.
 * Diagnostic output is distinct from a full model restart, particularly
 * for stochastic or history-dependent processes.
 */
/** @defgroup mptrac_parallel Parallel execution and domain decomposition
 * @brief MPI exchange, domain decomposition, sorting, and host/device transfers.
 * @details @ref dd_t holds spatial subdomain geometry and MPI exchange
 * buffers; @ref particle_t packages the state needed when an individual
 * parcel moves between ranks. Assignment, packing, communication, and
 * sorting routines keep @ref atm_t and @ref cache_t entries aligned.
 * Domain-decomposed meteorological input also uses dd_t to redistribute
 * local NetCDF slices, while local @ref met_t fields include the required
 * halos. The main timestep calls module_dd() after particle movement;
 * mptrac_update_host() and mptrac_update_device() in
 * @ref mptrac_interface expose host/device transfers to callers.
 * OpenMP operates within a rank, and optional OpenACC paths keep active
 * particle state on the device where supported. Spatial decomposition
 * requires the configured geographic grid and matching rank/subdomain
 * layout. Sorting or migration can change which random draws a parcel
 * receives, so identical trajectories across parallel configurations are
 * not guaranteed.
 */
/** @defgroup mptrac_utilities Physical constants and numerical utilities
 * @brief Coordinate and time conversions, thermodynamics, and numerical operations.
 * @details This group contains shared constants and small calculations used
 * across the model. Coordinate macros convert between angles, distance,
 * pressure, and reference pressure altitude; thermodynamic macros evaluate
 * quantities such as humidity, density, and potential temperature.
 * cart2geo() and geo2cart() convert geographic and Cartesian positions,
 * while jsec2time(), time2jsec(), day2doy(), and doy2day() connect model
 * time to calendar values. Array indexing, vector, clamping, and other
 * numerical macros support the grid and particle code. @ref mptrac_transport
 * uses the coordinate conversions, @ref mptrac_meteorology uses the physical
 * constants, and @ref mptrac_io uses time conversion for file naming.
 * Units and coordinate conventions vary by operation and are specified on
 * the individual API entries. Some macros evaluate arguments more than
 * once; callers must follow their documented argument constraints.
 */

/* ------------------------------------------------------------
   Includes...
   ------------------------------------------------------------ */

#include <ctype.h>
#include <float.h>
#include <gsl/gsl_fft_complex.h>
#include <gsl/gsl_randist.h>
#include <gsl/gsl_rng.h>
#include <gsl/gsl_sort.h>
#include <gsl/gsl_spline.h>
#include <gsl/gsl_statistics.h>
#include <limits.h>
#include <math.h>
#include <omp.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#include <sys/time.h>

#include <netcdf.h>
#ifdef NC4_FILTERS
/* netcdf_filter.h repeats two declarations from netcdf.h in netCDF 4.9.2. */
#pragma GCC diagnostic push
#pragma GCC diagnostic ignored "-Wredundant-decls"
#include <netcdf_filter.h>
#pragma GCC diagnostic pop
#endif

#ifdef MPI
#include "mpi.h"
#endif

#ifdef DD
#include <netcdf_par.h>
#endif

#ifdef _OPENACC
#include "openacc.h"
#endif

#ifdef CURAND
#include "curand.h"
#endif

#ifdef THRUST
#include "thrustsort.h"
#endif

#ifdef ZFP
#include "zfp.h"
#endif

#ifdef ZSTD
#include "zstd.h"
#endif

#ifdef LZ4
#include "lz4.h"
#endif

#ifdef SZ3
#include "SZ3c/sz3c.h"
#endif

#ifdef CMS
#include "cmultiscale.h"
#endif

#ifdef KPP
#include "chem_Parameters.h"
#include "chem_Global.h"
#include "chem_Sparse.h"
#endif

#ifdef ECCODES
#include "eccodes.h"
#else
/*! Placeholder when ECCODES is not available.  @ingroup mptrac_io */
#define codes_handle void*
#endif

/* ------------------------------------------------------------
   Constants...
   ------------------------------------------------------------ */

/*! Avogadro constant [1/mol].  @ingroup mptrac_utilities */
#ifndef AVO
#define AVO 6.02214076e23
#endif

/*! Specific heat of dry air at constant pressure [J/(kg K)].  @ingroup mptrac_utilities */
#ifndef CPD
#define CPD 1003.5
#endif

/*! Ratio of dry-air to water-vapor specific gas constants (RA/Rv = MH2O/MA) [1].  @ingroup mptrac_utilities */
#ifndef EPS
#define EPS (MH2O / MA)
#endif

/*! Standard gravity [m/s^2].  @ingroup mptrac_utilities */
#ifndef G0
#define G0 9.80665
#endif

/*! Constant reference scale height of the exponential pressure-altitude relation [km].  @ingroup mptrac_utilities */
#ifndef H0
#define H0 7.0
#endif

/*! Latent heat of vaporization of water [J/kg].  @ingroup mptrac_utilities */
#ifndef LV
#define LV 2501000.
#endif

/*! Karman's constant.  @ingroup mptrac_utilities */
#ifndef KARMAN
#define KARMAN 0.40
#endif

/*! Boltzmann constant [kg m^2/(K s^2)].  @ingroup mptrac_utilities */
#ifndef KB
#define KB 1.3806504e-23
#endif

/*! Molar mass of dry air [g/mol].  @ingroup mptrac_utilities */
#ifndef MA
#define MA 28.9644
#endif

/*! Molar mass of water vapor [g/mol].  @ingroup mptrac_utilities */
#ifndef MH2O
#define MH2O 18.01528
#endif

/*! Molar mass of ozone [g/mol].  @ingroup mptrac_chemistry */
#ifndef MO3
#define MO3 48.00
#endif

/*! Standard pressure [hPa].  @ingroup mptrac_utilities */
#ifndef P0
#define P0 1013.25
#endif

/*! Specific gas constant of dry air [J/(kg K)].  @ingroup mptrac_utilities */
#ifndef RA
#define RA (1e3 * RI / MA)
#endif

/*! Mean radius of Earth [km].  @ingroup mptrac_utilities */
#ifndef RE
#define RE 6367.421
#endif

/*! Ideal gas constant [J/(mol K)].  @ingroup mptrac_utilities */
#ifndef RI
#define RI 8.3144598
#endif

/*! Exponent used for potential-temperature calculations [1].  @ingroup mptrac_utilities */
#ifndef KAPPA
#define KAPPA 0.286
#endif

/*! Angular velocity of Earth [s^-1].  @ingroup mptrac_utilities */
#ifndef OMEGA_EARTH
#define OMEGA_EARTH 7.2921e-5
#endif

/*! Ozone column mass corresponding to one Dobson unit [kg/m^2].  @ingroup mptrac_chemistry */
#ifndef DOBSON_UNIT
#define DOBSON_UNIT 2.1415e-5
#endif

/*! Mean mass of an air molecule [kg].  @ingroup mptrac_utilities */
#ifndef M_AIR_MOLECULE
#define M_AIR_MOLECULE 4.8096e-26
#endif

/*! Reference temperature for chemical equilibrium constants [K].  @ingroup mptrac_chemistry */
#ifndef CHEM_REF_TEMP
#define CHEM_REF_TEMP 298.15
#endif

/*! Reference rate for aqueous H2O2-SO2 chemistry [L^2/(mol^2 s)].  @ingroup mptrac_chemistry */
#ifndef H2O2_SO2_RATE_REF
#define H2O2_SO2_RATE_REF 9.1e7
#endif

/*! Activation energy of the aqueous H2O2-SO2 rate [J/mol]; divided by RI in the rate expression.  @ingroup mptrac_chemistry */
#ifndef H2O2_SO2_RATE_TEMP
#define H2O2_SO2_RATE_TEMP 29700.
#endif

/*! SO2 Henry constant at CHEM_REF_TEMP [mol/(m^3 Pa)].  @ingroup mptrac_chemistry */
#ifndef SO2_HENRY_REF
#define SO2_HENRY_REF 1.3e-2
#endif

/*! Temperature dependence of the SO2 Henry constant [K].  @ingroup mptrac_chemistry */
#ifndef SO2_HENRY_TEMP
#define SO2_HENRY_TEMP 2900.
#endif

/*! H2O2 Henry constant at CHEM_REF_TEMP [mol/(m^3 Pa)].  @ingroup mptrac_chemistry */
#ifndef H2O2_HENRY_REF
#define H2O2_HENRY_REF 8.3e2
#endif

/*! Temperature dependence of the H2O2 Henry constant [K].  @ingroup mptrac_chemistry */
#ifndef H2O2_HENRY_TEMP
#define H2O2_HENRY_TEMP 7600.
#endif

/*! Scale factor of the high-SO2 correction for fractional SO2 mole fraction.  @ingroup mptrac_chemistry */
#ifndef SO2_CORR_A
#define SO2_CORR_A 3.12541941e-06
#endif

/*! Exponent of the high-SO2 correction [1].  @ingroup mptrac_chemistry */
#ifndef SO2_CORR_B
#define SO2_CORR_B -5.72532259e-01
#endif

/*! O(1D) parent-destruction pre-factor for CCl4 [cm^3 molecule^-1 s^-1].  @ingroup mptrac_chemistry */
#ifndef O1D_RATE_CCL4_A
#define O1D_RATE_CCL4_A 2.607e-10
#endif

/*! O(1D) reaction temperature parameter for CCl4 [K].  @ingroup mptrac_chemistry */
#ifndef O1D_RATE_CCL4_B
#define O1D_RATE_CCL4_B 0.
#endif

/*! O(1D) parent-destruction pre-factor for CFC-11 [cm^3 molecule^-1 s^-1].  @ingroup mptrac_chemistry */
#ifndef O1D_RATE_CFC11_A
#define O1D_RATE_CFC11_A 2.070e-10
#endif

/*! O(1D) reaction temperature parameter for CFC-11 [K].  @ingroup mptrac_chemistry */
#ifndef O1D_RATE_CFC11_B
#define O1D_RATE_CFC11_B 0.
#endif

/*! O(1D) parent-destruction pre-factor for CFC-12 [cm^3 molecule^-1 s^-1].  @ingroup mptrac_chemistry */
#ifndef O1D_RATE_CFC12_A
#define O1D_RATE_CFC12_A 1.204e-10
#endif

/*! O(1D) reaction temperature parameter for CFC-12 [K].  @ingroup mptrac_chemistry */
#ifndef O1D_RATE_CFC12_B
#define O1D_RATE_CFC12_B -25.
#endif

/*! O(1D) parent-destruction pre-factor for N2O [cm^3 molecule^-1 s^-1].  @ingroup mptrac_chemistry */
#ifndef O1D_RATE_N2O_A
#define O1D_RATE_N2O_A 1.19e-10
#endif

/*! O(1D) reaction temperature parameter for N2O [K].  @ingroup mptrac_chemistry */
#ifndef O1D_RATE_N2O_B
#define O1D_RATE_N2O_B -20.
#endif

/*! First SO2 dissociation constant at CHEM_REF_TEMP [mol/L].  @ingroup mptrac_chemistry */
#ifndef SO2_DISS_K1_REF
#define SO2_DISS_K1_REF 1.23e-2
#endif

/*! Temperature dependence of the first SO2 dissociation constant [K].  @ingroup mptrac_chemistry */
#ifndef SO2_DISS_K1_TEMP
#define SO2_DISS_K1_TEMP 2.01e3
#endif

/*! Second SO2 dissociation constant at CHEM_REF_TEMP [mol/L].  @ingroup mptrac_chemistry */
#ifndef SO2_DISS_K2_REF
#define SO2_DISS_K2_REF 6e-8
#endif

/*! Temperature dependence of the second SO2 dissociation constant [K].  @ingroup mptrac_chemistry */
#ifndef SO2_DISS_K2_TEMP
#define SO2_DISS_K2_TEMP 1.12e3
#endif

/*! Upper temperature of the ice-cloud retention transition [K].  @ingroup mptrac_chemistry */
#ifndef WET_DEPO_T_LIQUID
#define WET_DEPO_T_LIQUID T0
#endif

/*! Lower temperature of the ice-cloud retention transition [K].  @ingroup mptrac_chemistry */
#ifndef WET_DEPO_T_ICE
#define WET_DEPO_T_ICE 238.15
#endif

/*! Temperature threshold for below-cloud retention [K].  @ingroup mptrac_chemistry */
#ifndef WET_DEPO_T_LIQUID_BC
#define WET_DEPO_T_LIQUID_BC 270.
#endif

/*! Half-life of Rn-222 [s].  @ingroup mptrac_chemistry */
#ifndef RADIO_HALF_LIFE_RN222
#define RADIO_HALF_LIFE_RN222 (3.8235 * 86400.0)
#endif

/*! Half-life of Pb-210 [s].  @ingroup mptrac_chemistry */
#ifndef RADIO_HALF_LIFE_PB210
#define RADIO_HALF_LIFE_PB210 (22.3 * 365.25 * 86400.0)
#endif

/*! Half-life of Be-7 [s].  @ingroup mptrac_chemistry */
#ifndef RADIO_HALF_LIFE_BE7
#define RADIO_HALF_LIFE_BE7 (53.22 * 86400.0)
#endif

/*! Half-life of Cs-137 [s].  @ingroup mptrac_chemistry */
#ifndef RADIO_HALF_LIFE_CS137
#define RADIO_HALF_LIFE_CS137 (30.05 * 365.25 * 86400.0)
#endif

/*! Half-life of I-131 [s].  @ingroup mptrac_chemistry */
#ifndef RADIO_HALF_LIFE_I131
#define RADIO_HALF_LIFE_I131 (8.02 * 86400.0)
#endif

/*! Half-life of Xe-133 [s].  @ingroup mptrac_chemistry */
#ifndef RADIO_HALF_LIFE_XE133
#define RADIO_HALF_LIFE_XE133 (5.2474 * 86400.0)
#endif

/*! Dry deposition velocity of Pb-210 [m/s].  @ingroup mptrac_chemistry */
#ifndef RADIO_DRY_VDEP_PB210
#define RADIO_DRY_VDEP_PB210 0.002
#endif

/*! Dry deposition velocity of Be-7 [m/s].  @ingroup mptrac_chemistry */
#ifndef RADIO_DRY_VDEP_BE7
#define RADIO_DRY_VDEP_BE7 0.001
#endif

/*! Dry deposition velocity of Cs-137 [m/s].  @ingroup mptrac_chemistry */
#ifndef RADIO_DRY_VDEP_CS137
#define RADIO_DRY_VDEP_CS137 0.002
#endif

/*! Dry deposition velocity of aerosol-bound I-131 [m/s].  @ingroup mptrac_chemistry */
#ifndef RADIO_DRY_VDEP_I131
#define RADIO_DRY_VDEP_I131 0.0005
#endif

/*! Wet deposition coefficient of Pb-210 [s^-1 (mm h^-1)^-1].  @ingroup mptrac_chemistry */
#ifndef RADIO_WET_COEFF_PB210
#define RADIO_WET_COEFF_PB210 1e-4
#endif

/*! Wet deposition coefficient of Be-7 [s^-1 (mm h^-1)^-1].  @ingroup mptrac_chemistry */
#ifndef RADIO_WET_COEFF_BE7
#define RADIO_WET_COEFF_BE7 5e-5
#endif

/*! Wet deposition coefficient of Cs-137 [s^-1 (mm h^-1)^-1].  @ingroup mptrac_chemistry */
#ifndef RADIO_WET_COEFF_CS137
#define RADIO_WET_COEFF_CS137 1e-4
#endif

/*! Wet deposition coefficient of aerosol-bound I-131 [s^-1 (mm h^-1)^-1].  @ingroup mptrac_chemistry */
#ifndef RADIO_WET_COEFF_I131
#define RADIO_WET_COEFF_I131 5e-5
#endif

/*! Standard temperature [K].  @ingroup mptrac_utilities */
#ifndef T0
#define T0 273.15
#endif

/* ------------------------------------------------------------
   Dimensions...
   ------------------------------------------------------------ */

/*! Compile-time capacity for pressure and native model levels.  @ingroup mptrac_model */
#ifndef EP
#define EP 140
#endif

/*! Compile-time x-axis capacity of a meteorological grid, including local halos with DD.  @ingroup mptrac_model */
#ifndef EX
#define EX 1444
#endif

/*! Compile-time y-axis capacity of a meteorological grid, including local halos with DD.  @ingroup mptrac_model */
#ifndef EY
#define EY 724
#endif

/*! Maximum length of ASCII data lines.  @ingroup mptrac_model */
#ifndef LEN
#define LEN 5000
#endif

/*! Number of pressure-level fields in the binary meteorological format and per-field compression settings (must be 13: z, t, u, v, w, pv, h2o, o3, lwc, rwc, iwc, swc, cc).  @ingroup mptrac_model */
#ifndef METVAR
#define METVAR 13
#endif

/*! Compile-time air-parcel array capacity (per MPI rank).  @ingroup mptrac_model */
#ifndef NP
#define NP 10000000
#endif

/*! Compile-time capacity for quantities per air parcel.  @ingroup mptrac_model */
#ifndef NQ
#define NQ 15
#endif

/*! Maximum number of data points for CSI calculation.  @ingroup mptrac_model */
#ifndef NCSI
#define NCSI 1000000
#endif

/*! Maximum number of data points for ensemble analysis.  @ingroup mptrac_model */
#ifndef NENS
#define NENS 2000
#endif

/*! Maximum number of observation data points.  @ingroup mptrac_model */
#ifndef NOBS
#define NOBS 10000000
#endif

/*! Maximum number of OpenMP threads.  @ingroup mptrac_parallel */
#ifndef NTHREADS
#define NTHREADS 512
#endif

/*! Maximum number of latitudes for climatological data.  @ingroup mptrac_climatology */
#ifndef CY
#define CY 250
#endif

/*! Compile-time capacity of the total-column-ozone axis of photolysis climatologies.  @ingroup mptrac_climatology */
#ifndef CO3
#define CO3 30
#endif

/*! Maximum number of pressure levels for climatological data.  @ingroup mptrac_model */
#ifndef CP
#define CP 70
#endif

/*! Maximum number of solar zenith angles for climatological data.  @ingroup mptrac_climatology */
#ifndef CSZA
#define CSZA 50
#endif

/*! Maximum number of time steps for climatological data.  @ingroup mptrac_climatology */
#ifndef CT
#define CT 12
#endif

/*! Maximum number of data points of climatological time series.  @ingroup mptrac_climatology */
#ifndef CTS
#define CTS 1000
#endif

/*! Compile-time x-axis capacity of the global meteorological grid in DD.  @ingroup mptrac_parallel */
#ifndef DD_EX_GLOB
#define DD_EX_GLOB (EX * 16)
#endif

/*! Compile-time y-axis capacity of the global meteorological grid in DD.  @ingroup mptrac_parallel */
#ifndef DD_EY_GLOB
#define DD_EY_GLOB (EY * 16)
#endif

/* ------------------------------------------------------------
   Macros...
   ------------------------------------------------------------ */

/**
 * @brief Allocate zero-initialized host memory with calloc().
 *
 * In OpenACC builds, also require at least one visible NVIDIA device.
 * This check does not allocate device memory or establish a data region.
 * A failed device check or allocation terminates the program via ERRMSG().
 *
 * @param ptr Writable pointer variable receiving the allocation.
 * @param type Element type.
 * @param n Number of elements.
 *
 * @author Lars Hoffmann
  * @ingroup mptrac_model
 */
#ifdef _OPENACC
#define ALLOC(ptr, type, n) do {					\
    if (acc_get_num_devices(acc_device_nvidia) <= 0)                    \
      ERRMSG("Not running on a GPU device!");				\
    if (((ptr) = calloc((size_t)(n), sizeof(type))) == NULL)            \
      ERRMSG("Out of memory!");						\
  } while (0)
#else
#define ALLOC(ptr, type, n) do {					\
    if (((ptr) = calloc((size_t)(n), sizeof(type))) == NULL)            \
      ERRMSG("Out of memory!");						\
  } while (0)
#endif

/**
 * @brief Compute a row-major linear index for a 2-D array.
 *
 * The last index varies fastest; no bounds checking is performed.
 *
 * @param ix Row index.
 * @param iy Column index.
 * @param ny Row stride (number of columns).
 * @return Linear index.
 *
 * @author Lars Hoffmann
  * @ingroup mptrac_utilities
 */
#define ARRAY_2D(ix, iy, ny)			\
  ((ix) * (ny) + (iy))

/**
 * @brief Compute a row-major linear index for a 3-D array.
 *
 * The last index varies fastest; no bounds checking is performed.
 *
 * @param ix First index.
 * @param iy Second index.
 * @param ny Extent of the second dimension.
 * @param iz Third index.
 * @param nz Extent of the third dimension.
 * @return Linear index.
 *
 * @author Lars Hoffmann
  * @ingroup mptrac_utilities
 */
#define ARRAY_3D(ix, iy, ny, iz, nz)		\
  (((ix)*(ny) + (iy)) * (nz) + (iz))

/**
 * @brief Calculate the Arrhenius rate constant.
 *
 * The Arrhenius equation is commonly used in chemical kinetics to
 * describe the temperature dependence of reaction rates. This macro
 * calculates the rate constant (k) based on the Arrhenius equation:
 *
 * \f[ k = a \times \exp( -b / T ), \f]
 *
 * where:
 *   - k is the rate constant.
 *   - a is the pre-exponential factor or frequency factor.
 *   - b is the activation energy divided by the molar gas constant [K].
 *   - T is the temperature in Kelvin.
 *
 * @param a Pre-exponential factor or frequency factor.
 * @param b Signed activation-temperature parameter [K].
 * @param t Temperature in Kelvin.
 * @return Calculated rate constant based on the Arrhenius equation.
 *
 * @author Mingzhao Liu
  * @ingroup mptrac_chemistry
 */
#define ARRHENIUS(a, b, t)			\
  ((a) * exp( -(b) / (t)))

/**
 * @brief Clamp a value to a specified range.
 *
 * Ensures that @p v lies between @p lo and @p hi.
 * If @p v < @p lo, returns @p lo.
 * If @p v > @p hi, returns @p hi.
 * Otherwise, returns @p v unchanged.
 *
 * This macro works with any numeric type (e.g., int, float, double).
 * Arguments may be evaluated more than once. Require lo <= hi and
 * use side-effect-free arguments.
 *
 * @param v   Input value to clamp.
 * @param lo  Lower bound.
 * @param hi  Upper bound.
 * @return The clamped value between @p lo and @p hi.
 *
 * @author Lars Hoffmann
  * @ingroup mptrac_utilities
 */
#define CLAMP(v, lo, hi)				\
  (((v) < (lo)) ? (lo) : (((v) > (hi)) ? (hi) : (v)))

/**
 * @brief Calculate compression throughput in MiB/s.
 *
 * This helper converts a processed byte count and elapsed wall-clock
 * time into a throughput value expressed in MiB/s.
 *
 * @param nbytes Number of processed bytes.
 * @param dt     Elapsed time in seconds.
 * @return Throughput in MiB/s, or @c NAN if @p dt is not positive.
 *
 * @author Lars Hoffmann
  * @ingroup mptrac_io
 */
#define COMPRESS_SPEED(nbytes, dt) \
  ((dt) > 0 ? ((double)(nbytes)) / ((dt) * 1024. * 1024.) : NAN)

/**
 * @brief Calculate the compression ratio from raw and stored byte counts.
 *
 * @param raw_size    Uncompressed payload size in bytes.
 * @param stored_size Compressed/stored payload size in bytes.
 * @return Compression ratio.
 *
 * @author Lars Hoffmann
  * @ingroup mptrac_io
 */
#define COMPRESS_RATIO(raw_size, stored_size) \
  ((double) (raw_size) / (double) (stored_size))

/**
 * @brief Calculate bits per value from stored size and element count.
 *
 * @param n           Number of stored values.
 * @param stored_size Compressed/stored payload size in bytes.
 * @return Bits per stored value.
 *
 * @author Lars Hoffmann
  * @ingroup mptrac_io
 */
#define COMPRESS_BPV(n, stored_size) \
  ((8.0 * (double) (stored_size)) / (double) (n))

/**
 * @brief Convert a longitude difference to a signed eastward distance.
 *
 * \f[ dx = RE \times dlon \times \pi / 180 \times \cos(lat) \f]
 *
 * @param dlon Longitude difference [deg].
 * @param lat Latitude [deg].
 * @return Eastward distance [km].
 *
 * @author Lars Hoffmann
  * @ingroup mptrac_utilities
 */
#define DEG2DX(dlon, lat)			\
  (RE * DEG2RAD(dlon) * cos(DEG2RAD(lat)))

/**
 * @brief Convert a latitude difference to a signed northward distance.
 *
 * \f[ dy = RE \times dlat \times \pi / 180 \f]
 *
 * @param dlat Latitude difference [deg].
 * @return Northward distance [km].
 *
 * @author Lars Hoffmann
  * @ingroup mptrac_utilities
 */
#define DEG2DY(dlat)				\
  (RE * DEG2RAD(dlat))

/**
 * @brief Convert degrees to radians.
 *
 * Uses M_PI from <math.h>.
 *
 * @param deg Angle [deg].
 * @return Angle [rad].
 *
 * @author Lars Hoffmann
  * @ingroup mptrac_utilities
 */
#define DEG2RAD(deg)				\
  ((deg) * (M_PI / 180.0))

/**
 * @brief Convert a small pressure difference to a reference pressure-altitude difference.
 *
 * \f[ dz = -dp \times H_0 / p \f]
 *
 * @param dp Pressure difference [hPa].
 * @param p Reference pressure [hPa].
 * @return Reference pressure-altitude difference [km].
 * @warning The linear approximation is unsuitable for large pressure differences.
 *
 * @author Lars Hoffmann
  * @ingroup mptrac_utilities
 */
#define DP2DZ(dp, p)				\
  (- (dp) * H0 / (p))

/**
 * @brief Convert an eastward distance to a longitude difference.
 *
 * \f[ dlon = \frac{dx \times 180}{\pi \times RE \times \cos(lat)} \f]
 *
 * @param dx Eastward distance [km].
 * @param lat Latitude [deg].
 * @return Longitude difference [deg], or zero outside [-89.999, 89.999] degrees.
 *
 * @author Lars Hoffmann
  * @ingroup mptrac_utilities
 */
#define DX2DEG(dx, lat)						\
  (((lat) < -89.999 || (lat) > 89.999) ? 0			\
   : (dx) * 180. / (M_PI * RE * cos(DEG2RAD(lat))))

/**
 * @brief Convert a northward distance to a latitude difference.
 *
 * \f[ dlat = \frac{dy \times 180}{\pi \times RE} \f]
 *
 * @param dy Northward distance [km].
 * @return Latitude difference [deg].
 *
 * @author Lars Hoffmann
  * @ingroup mptrac_utilities
 */
#define DY2DEG(dy)				\
  ((dy) * 180. / (M_PI * RE))

/**
 * @brief Convert a small reference pressure-altitude difference to a pressure difference.
 *
 * Uses the linearized exponential pressure-altitude relation:
 * \f[ dp = -dz \times p / H_0 \f]
 *
 * @param dz Reference pressure-altitude difference [km].
 * @param p Reference pressure [hPa].
 * @return Pressure difference [hPa].
 * @warning The linear approximation is unsuitable for large altitude differences.
 *
 * @author Lars Hoffmann
  * @ingroup mptrac_utilities
 */
#define DZ2DP(dz, p)				\
  (-(dz) * (p) / H0)

/**
 * @brief Convert an eastward displacement to a horizontal grid-coordinate increment.
 *
 * For geographic grids (coord_type=0), convert to degrees using DX2DEG().
 * For UTM grids (coord_type=1), retain the displacement in meters.
 *
 * @param met Meteorological grid metadata.
 * @param dx Eastward displacement [m].
 * @param lat Latitude [deg], used for geographic grids.
 * @return Longitude increment [deg] or UTM easting increment [m].
 *
 * @author Robin Brase
  * @ingroup mptrac_utilities
 */
#define DX2COORD(met, dx, lat)						\
  (((met)->coord_type == 0)? DX2DEG((dx) / 1000.0, (lat)) : ((dx) ))

/**
 * @brief Convert a northward displacement to a horizontal grid-coordinate increment.
 *
 * For geographic grids (coord_type=0), convert to degrees using DY2DEG().
 * For UTM grids (coord_type=1), retain the displacement in meters.
 *
 * @param met Meteorological grid metadata.
 * @param dy Northward displacement [m].
 * @return Latitude increment [deg] or UTM northing increment [m].
 *
 * @author Robin Brase
  * @ingroup mptrac_utilities
 */
#define DY2COORD(met, dy) \
  (((met)->coord_type == 0)? DY2DEG((dy) / 1000.0) : ((dy) ))

/**
 * @brief Calculate the distance between two points in Cartesian coordinates.
 *
 * This macro calculates the Euclidean distance between two points in
 * Cartesian coordinates.  It uses the square root of the square of
 * the distance obtained from the DIST2 macro.
 *
 * @param a Coordinates of the first point as an array of doubles.
 * @param b Coordinates of the second point as an array of doubles.
 * @return The distance between the two points.
 *
 * @author Lars Hoffmann
  * @ingroup mptrac_utilities
 */
#define DIST(a, b)				\
  sqrt(DIST2(a, b))

/**
 * @brief Calculate the squared Euclidean distance between two points in Cartesian coordinates.
 *
 * This macro calculates the squared Euclidean distance between two
 * points in Cartesian coordinates.  It computes the sum of the
 * squares of the differences of corresponding coordinates.
 *
 * @param a Coordinates of the first point as an array of doubles.
 * @param b Coordinates of the second point as an array of doubles.
 * @return The squared distance between the two points.
 *
 * @author Lars Hoffmann
  * @ingroup mptrac_utilities
 */
#define DIST2(a, b)                                                     \
  ((a[0]-b[0])*(a[0]-b[0])+(a[1]-b[1])*(a[1]-b[1])+(a[2]-b[2])*(a[2]-b[2]))

/**
 * @brief Calculate the dot product of two vectors.
 *
 * This macro computes the dot product of two vectors represented as
 * arrays of doubles.  It multiplies corresponding components of the
 * vectors and sums the results.
 *
 * @param a The first vector as an array of doubles.
 * @param b The second vector as an array of doubles.
 * @return The dot product of the two vectors.
 *
 * @author Lars Hoffmann
  * @ingroup mptrac_utilities
 */
#define DOTP(a, b)				\
  (a[0]*b[0]+a[1]*b[1]+a[2]*b[2])

/**
 * @brief Execute an ECCODES command and check for errors.
 *
 * This macro executes an ECCODES command and checks the result. If the
 * result indicates an error, it prints the error message using
 * ERRMSG.
 *
 * @param cmd ECCODES command to execute.
 *
 * @author Nils Nobre Wittwer
  * @ingroup mptrac_io
 */
#define ECC(cmd) do {							\
    int ecc_result=(cmd);						\
    if(ecc_result!=0)							\
      ERRMSG("ECCODES error: %s", codes_get_error_message(ecc_result));	\
  } while (0)

/**
 * @brief Writes 2-D data from a grib message into the meteo struct.
 *
 * This macro writes 2-D data from a one-dimensional grib message into the
 * corresponding 2-D variable in the meteo struct. 
 * 
 * @param variable Name of the current meteorological variable 
 * @param target Pointer to the 2-D array in the meteo struct where the data will be stored.
 * @param scaling_factor Scaling factor to apply to the data.
 * @param found_flag Flag to store, that the variable was found in the grib message.
 *
 * @author Nils Nobre Wittwer
  * @ingroup mptrac_io
 */
#define ECC_READ_2D(variable, target, scaling_factor, found_flag) do {	\
    if(strcmp(short_name, variable) == 0) {				\
      if ((found_flag) == 0)						\
	LOG(2, "Read 2-D variable: %s (GRIB)", variable);		\
      for (int ix = 0; ix < met->nx; ix++)				\
	for (int iy = 0; iy < met->ny; iy++)				\
	  target[ix][iy] = (float)(values[iy * met->nx + ix] * scaling_factor); \
      found_flag = 1;							\
    }									\
  } while (0)

/**
 * @brief Writes 3D data from a grib message into the meteo struct.
 *
 * This macro writes 3D data from a one-dimensional grib message into the
 * corresponding 3D variable in the meteo struct. 
 * 
 * @param variable Name of the current meteorological variable.
 * @param level Index of the vertical level in the 3D array where the data should be stored.
 * @param target Pointer to the 3D array in the meteo struct where the data will be stored.
 * @param scaling_factor Scaling factor to apply to the data.
 * @param found_flag Counter to store, how many messages containing data for this variable have been read.
 *
 * @author Nils Nobre Wittwer
  * @ingroup mptrac_io
 */
#define ECC_READ_3D(variable, level, target, scaling_factor, found_flag) do { \
    if(strcmp(short_name, variable) == 0) {				\
      if ((found_flag) == 0)						\
	LOG(2, "Read 3-D variable: %s (GRIB)", variable);		\
      for (int ix = 0; ix < met->nx; ix++)				\
	for (int iy = 0; iy < met->ny; iy++)				\
	  target[ix][iy][level] = (float) (values[iy * met->nx + ix] * scaling_factor); \
      found_flag += 1;							\
    }									\
  } while (0)

/**
 * @brief Calculate the floating-point remainder of dividing x by y.
 *
 * This macro computes the floating-point remainder of dividing x by
 * y.  It calculates this remainder as x minus the integer part of
 * (x / y) times y.
 *
 * @param x The dividend.
 * @param y The divisor.
 * @return The floating-point remainder of x divided by y.
 *
 * @note Substitute for fmod() on GPU devices. The divisor must be nonzero
 * and the truncated quotient must fit in an int. Arguments may be
 * evaluated more than once.
 *
 * @author Lars Hoffmann
  * @ingroup mptrac_utilities
 */
#define FMOD(x, y)				\
  ((x) - (int) ((x) / (y)) * (y))

/**
 * @brief Test whether a positive interval is an integer multiple of the model timestep.
 *
 * The ratio must be at least one and no greater than 2^52. A small
 * floating-point tolerance is applied to the difference from the nearest integer.
 * Arguments must be side-effect-free; each may be evaluated more than once.
 *
 * @param dt Interval [s].
 * @param dt_mod Model timestep [s].
 * @return Nonzero if the interval is finite and aligned, zero otherwise.
 *
 * @author OpenAI Codex
  * @ingroup mptrac_model
 */
#define DT_ALIGNED(dt, dt_mod)				 \
  (isfinite(dt) && isfinite(dt_mod) && (dt_mod) > 0 &&	 \
   (dt) >= (dt_mod) && (dt) / (dt_mod) <= 0x1p52 &&	 \
   fabs((dt) / (dt_mod) - nearbyint((dt) / (dt_mod))) <= \
   fmin(8 * DBL_EPSILON * ((dt) / (dt_mod)), 1e-8))

/**
 * @brief Set the half-open observation window for a model output time.
 *
 * The window is centered on the output time with width DT_MOD. If the final
 * model step is shorter, adjacent windows meet at the midpoint of that step
 * so an observation cannot belong to both output times. The output bounds
 * are in seconds since 2000-01-01 UTC and select times in [t0, t1).
 * Arguments must be side-effect-free because the macro evaluates them more
 * than once; t0 and t1 must be writable variables.
 *
 * @param ctl Pointer to the model control settings.
 * @param t Current model output time in seconds since 2000-01-01 UTC.
 * @param t0 Variable receiving the lower observation-time bound.
 * @param t1 Variable receiving the upper observation-time bound.
 *
 * @author OpenAI Codex
  * @ingroup mptrac_model
 */
#define OBS_TIME_WINDOW(ctl, t, t0, t1) do {				\
    (t0) = (t) - 0.5 * (ctl)->dt_mod;					\
    (t1) = (t) + 0.5 * (ctl)->dt_mod;					\
    const double remaining = (ctl)->direction * ((ctl)->t_stop - (t));	\
    if (remaining > 0 && remaining < (ctl)->dt_mod) {			\
      const double boundary = 0.5 * ((t) + (ctl)->t_stop);		\
      if ((ctl)->direction > 0) (t1) = boundary;			\
      else (t0) = boundary;						\
    } else if ((t) == (ctl)->t_stop) {					\
      const double remainder = fmod(fabs((ctl)->t_stop - (ctl)->t_start), \
                                    (ctl)->dt_mod);			\
      if (remainder > 0 && remainder < (ctl)->dt_mod) {			\
        const double boundary = (t) - 0.5 * (ctl)->direction * remainder; \
        if ((ctl)->direction > 0) (t0) = boundary;			\
        else (t1) = boundary;						\
      }									\
    }									\
  } while (0)

/**
 * @brief Read exactly the requested number of elements from a file stream.
 *
 * A short read is fatal via ERRMSG().
 *
 * @param ptr Destination buffer.
 * @param type Element type.
 * @param size Number of elements.
 * @param in Input file stream.
 *
 * @author Lars Hoffmann
  * @ingroup mptrac_io
 */
#define FREAD(ptr, type, size, in) do {					\
    if(fread(ptr, sizeof(type), size, in)!=size)			\
      ERRMSG("Error while reading!");					\
  } while (0)

/**
 * @brief Write exactly the requested number of elements to a file stream.
 *
 * A short write is fatal via ERRMSG().
 *
 * @param ptr Source buffer.
 * @param type Element type.
 * @param size Number of elements.
 * @param out Output file stream.
 *
 * @author Lars Hoffmann
  * @ingroup mptrac_io
 */
#define FWRITE(ptr, type, size, out) do {				\
    if(fwrite(ptr, sizeof(type), size, out)!=size)			\
      ERRMSG("Error while writing!");					\
  } while (0)

/**
 * @brief Declare and zero-initialize interpolation weights cw[4] and indices ci[3].
 *
 * @author Lars Hoffmann
  * @ingroup mptrac_interpolation
 */
#define INTPOL_INIT						\
  double cw[4] = {0.0, 0.0, 0.0, 0.0}; int ci[3] = {0, 0, 0};

/**
 * @brief Interpolate a 2-D meteorological field at the current parcel.
 *
 * Uses enclosing met0, met1, atm, ip, ci and cw variables. Writes
 * into the local scalar named var; it does not return a value.
 *
 * @param var Meteorological member name and writable result variable.
 * @param init Nonzero to calculate indices and weights; zero to reuse
 *             them at the same interpolation point on compatible grids.
 *
 * @author Lars Hoffmann
  * @ingroup mptrac_interpolation
 */
#define INTPOL_2D(var, init) do {					\
    intpol_met_time_2d(met0, met0->var, met1, met1->var,		\
		       atm->time[ip], atm->lon[ip], atm->lat[ip],	\
		       &var, ci, cw, init);				\
  } while (0)

/**
 * @brief Interpolate a 3-D meteorological field at the current parcel.
 *
 * Uses enclosing met0, met1, atm, ip, ci and cw variables. Writes
 * into the local scalar named var; it does not return a value.
 *
 * @param var Meteorological member name and writable result variable.
 * @param init Nonzero to calculate indices and weights; zero to reuse
 *             them at the same interpolation point on compatible grids.
 *
 * @author Lars Hoffmann
  * @ingroup mptrac_interpolation
 */
#define INTPOL_3D(var, init) do {					\
    intpol_met_time_3d(met0, met0->var, met1, met1->var,		\
		       atm->time[ip], atm->p[ip],			\
		       atm->lon[ip], atm->lat[ip],			\
		       &var, ci, cw, init);				\
  } while (0)

/**
 * @brief Interpolate multiple meteorological variables in space.
 *
 * This macro uses enclosing met, ci and cw variables and writes to
 * local scalars named after the meteorological fields. The first call
 * initializes the interpolation indices and weights; subsequent calls
 * reuse them.
 *
 * @param p Interpolation pressure [hPa].
 * @param lon Longitude [deg] or UTM x [m].
 * @param lat Latitude [deg] or UTM y [m].
 *
 * @author Lars Hofmann
  * @ingroup mptrac_interpolation
 */
#define INTPOL_SPACE_ALL(p, lon, lat) do {				\
    intpol_met_space_3d(met, met->z, p, lon, lat, &z, ci, cw, 1);	\
    intpol_met_space_3d(met, met->t, p, lon, lat, &t, ci, cw, 0);	\
    intpol_met_space_3d(met, met->u, p, lon, lat, &u, ci, cw, 0);	\
    intpol_met_space_3d(met, met->v, p, lon, lat, &v, ci, cw, 0);	\
    intpol_met_space_3d(met, met->w, p, lon, lat, &w, ci, cw, 0);	\
    intpol_met_space_3d(met, met->pv, p, lon, lat, &pv, ci, cw, 0);	\
    intpol_met_space_3d(met, met->h2o, p, lon, lat, &h2o, ci, cw, 0);	\
    intpol_met_space_3d(met, met->o3, p, lon, lat, &o3, ci, cw, 0);	\
    intpol_met_space_3d(met, met->lwc, p, lon, lat, &lwc, ci, cw, 0);	\
    intpol_met_space_3d(met, met->rwc, p, lon, lat, &rwc, ci, cw, 0);	\
    intpol_met_space_3d(met, met->iwc, p, lon, lat, &iwc, ci, cw, 0);	\
    intpol_met_space_3d(met, met->swc, p, lon, lat, &swc, ci, cw, 0);	\
    intpol_met_space_3d(met, met->cc, p, lon, lat, &cc, ci, cw, 0);	\
    intpol_met_space_2d(met, met->ps, lon, lat, &ps, ci, cw, 0);	\
    intpol_met_space_2d(met, met->ts, lon, lat, &ts, ci, cw, 0);	\
    intpol_met_space_2d(met, met->zs, lon, lat, &zs, ci, cw, 0);	\
    intpol_met_space_2d(met, met->us, lon, lat, &us, ci, cw, 0);	\
    intpol_met_space_2d(met, met->vs, lon, lat, &vs, ci, cw, 0);	\
    intpol_met_space_2d(met, met->ess, lon, lat, &ess, ci, cw, 0);	\
    intpol_met_space_2d(met, met->nss, lon, lat, &nss, ci, cw, 0);	\
    intpol_met_space_2d(met, met->shf, lon, lat, &shf, ci, cw, 0);	\
    intpol_met_space_2d(met, met->lsm, lon, lat, &lsm, ci, cw, 0);	\
    intpol_met_space_2d(met, met->sst, lon, lat, &sst, ci, cw, 0);	\
    intpol_met_space_2d(met, met->pbl, lon, lat, &pbl, ci, cw, 0);	\
    intpol_met_space_2d(met, met->pt, lon, lat, &pt, ci, cw, 0);	\
    intpol_met_space_2d(met, met->tt, lon, lat, &tt, ci, cw, 0);	\
    intpol_met_space_2d(met, met->zt, lon, lat, &zt, ci, cw, 0);	\
    intpol_met_space_2d(met, met->h2ot, lon, lat, &h2ot, ci, cw, 0);	\
    intpol_met_space_2d(met, met->pct, lon, lat, &pct, ci, cw, 0);	\
    intpol_met_space_2d(met, met->pcb, lon, lat, &pcb, ci, cw, 0);	\
    intpol_met_space_2d(met, met->cl, lon, lat, &cl, ci, cw, 0);	\
    intpol_met_space_2d(met, met->plcl, lon, lat, &plcl, ci, cw, 0);	\
    intpol_met_space_2d(met, met->plfc, lon, lat, &plfc, ci, cw, 0);	\
    intpol_met_space_2d(met, met->pel, lon, lat, &pel, ci, cw, 0);	\
    intpol_met_space_2d(met, met->cape, lon, lat, &cape, ci, cw, 0);	\
    intpol_met_space_2d(met, met->cin, lon, lat, &cin, ci, cw, 0);	\
    intpol_met_space_2d(met, met->o3c, lon, lat, &o3c, ci, cw, 0);	\
  } while (0)

/**
 * @brief Interpolate multiple meteorological variables in space and time.
 *
 * This macro performs spatial and temporal interpolation using enclosing
 * met0, met1, ci and cw variables and writes to local scalars named
 * after the meteorological fields. The first call initializes the
 * interpolation indices and weights; subsequent calls reuse them.
 *
 * @param time Interpolation time [s since 2000-01-01 UTC].
 * @param p Interpolation pressure [hPa].
 * @param lon Longitude [deg] or UTM x [m].
 * @param lat Latitude [deg] or UTM y [m].
 *
 * @author Lars Hoffmann
  * @ingroup mptrac_interpolation
 */
#define INTPOL_TIME_ALL(time, p, lon, lat) do {				\
    intpol_met_time_3d(met0, met0->z, met1, met1->z, time, p, lon, lat, &z, ci, cw, 1); \
    intpol_met_time_3d(met0, met0->t, met1, met1->t, time, p, lon, lat, &t, ci, cw, 0); \
    intpol_met_time_3d(met0, met0->u, met1, met1->u, time, p, lon, lat, &u, ci, cw, 0); \
    intpol_met_time_3d(met0, met0->v, met1, met1->v, time, p, lon, lat, &v, ci, cw, 0); \
    intpol_met_time_3d(met0, met0->w, met1, met1->w, time, p, lon, lat, &w, ci, cw, 0); \
    intpol_met_time_3d(met0, met0->pv, met1, met1->pv, time, p, lon, lat, &pv, ci, cw, 0); \
    intpol_met_time_3d(met0, met0->h2o, met1, met1->h2o, time, p, lon, lat, &h2o, ci, cw, 0); \
    intpol_met_time_3d(met0, met0->o3, met1, met1->o3, time, p, lon, lat, &o3, ci, cw, 0); \
    intpol_met_time_3d(met0, met0->lwc, met1, met1->lwc, time, p, lon, lat, &lwc, ci, cw, 0); \
    intpol_met_time_3d(met0, met0->rwc, met1, met1->rwc, time, p, lon, lat, &rwc, ci, cw, 0); \
    intpol_met_time_3d(met0, met0->iwc, met1, met1->iwc, time, p, lon, lat, &iwc, ci, cw, 0); \
    intpol_met_time_3d(met0, met0->swc, met1, met1->swc, time, p, lon, lat, &swc, ci, cw, 0); \
    intpol_met_time_3d(met0, met0->cc, met1, met1->cc, time, p, lon, lat, &cc, ci, cw, 0); \
    intpol_met_time_2d(met0, met0->ps, met1, met1->ps, time, lon, lat, &ps, ci, cw, 0); \
    intpol_met_time_2d(met0, met0->ts, met1, met1->ts, time, lon, lat, &ts, ci, cw, 0); \
    intpol_met_time_2d(met0, met0->zs, met1, met1->zs, time, lon, lat, &zs, ci, cw, 0); \
    intpol_met_time_2d(met0, met0->us, met1, met1->us, time, lon, lat, &us, ci, cw, 0); \
    intpol_met_time_2d(met0, met0->vs, met1, met1->vs, time, lon, lat, &vs, ci, cw, 0); \
    intpol_met_time_2d(met0, met0->ess, met1, met1->ess, time, lon, lat, &ess, ci, cw, 0); \
    intpol_met_time_2d(met0, met0->nss, met1, met1->nss, time, lon, lat, &nss, ci, cw, 0); \
    intpol_met_time_2d(met0, met0->shf, met1, met1->shf, time, lon, lat, &shf, ci, cw, 0); \
    intpol_met_time_2d(met0, met0->lsm, met1, met1->lsm, time, lon, lat, &lsm, ci, cw, 0); \
    intpol_met_time_2d(met0, met0->sst, met1, met1->sst, time, lon, lat, &sst, ci, cw, 0); \
    intpol_met_time_2d(met0, met0->pbl, met1, met1->pbl, time, lon, lat, &pbl, ci, cw, 0); \
    intpol_met_time_2d(met0, met0->pt, met1, met1->pt, time, lon, lat, &pt, ci, cw, 0); \
    intpol_met_time_2d(met0, met0->tt, met1, met1->tt, time, lon, lat, &tt, ci, cw, 0); \
    intpol_met_time_2d(met0, met0->zt, met1, met1->zt, time, lon, lat, &zt, ci, cw, 0); \
    intpol_met_time_2d(met0, met0->h2ot, met1, met1->h2ot, time, lon, lat, &h2ot, ci, cw, 0); \
    intpol_met_time_2d(met0, met0->pct, met1, met1->pct, time, lon, lat, &pct, ci, cw, 0); \
    intpol_met_time_2d(met0, met0->pcb, met1, met1->pcb, time, lon, lat, &pcb, ci, cw, 0); \
    intpol_met_time_2d(met0, met0->cl, met1, met1->cl, time, lon, lat, &cl, ci, cw, 0); \
    intpol_met_time_2d(met0, met0->plcl, met1, met1->plcl, time, lon, lat, &plcl, ci, cw, 0); \
    intpol_met_time_2d(met0, met0->plfc, met1, met1->plfc, time, lon, lat, &plfc, ci, cw, 0); \
    intpol_met_time_2d(met0, met0->pel, met1, met1->pel, time, lon, lat, &pel, ci, cw, 0); \
    intpol_met_time_2d(met0, met0->cape, met1, met1->cape, time, lon, lat, &cape, ci, cw, 0); \
    intpol_met_time_2d(met0, met0->cin, met1, met1->cin, time, lon, lat, &cin, ci, cw, 0); \
    intpol_met_time_2d(met0, met0->o3c, met1, met1->o3c, time, lon, lat, &o3c, ci, cw, 0); \
  } while (0)

/**
 * @brief Calculate lapse rate.
 *
 * This macro calculates the lapse rate between two pressure levels
 * given their temperatures and pressures.
 * 
 * @param p1 Pressure at the first level (in hPa).
 * @param t1 Temperature at the first level (in K).
 * @param p2 Pressure at the second level (in hPa).
 * @param t2 Temperature at the second level (in K).
 * @return The lapse rate (in K/km).
 *
 * @author Lars Hoffmann
  * @ingroup mptrac_utilities
 */
#define LAPSE(p1, t1, p2, t2)						\
  (1e3 * G0 / RA * ((t2) - (t1)) / ((t2) + (t1))			\
   * ((p2) + (p1)) / ((p2) - (p1)))

/**
 * @brief Linear interpolation.
 *
 * This macro performs linear interpolation to estimate the value of y
 * at a given x based on two points (x0, y0) and (x1, y1).
 * 
 * @param x0 X-coordinate of the first point.
 * @param y0 Y-coordinate of the first point.
 * @param x1 X-coordinate of the second point.
 * @param y1 Y-coordinate of the second point.
 * @param x The x-coordinate at which to estimate the y-value.
 * @return The estimated y-value at the given x-coordinate.
 *
 * @author Lars Hoffmann
  * @ingroup mptrac_interpolation
 */
#define LIN(x0, y0, x1, y1, x)			\
  ((y0)+((y1)-(y0))/((x1)-(x0))*((x)-(x0)))

/**
 * @brief Return the larger of two values.
 *
 * Both arguments are evaluated for the comparison; the selected
 * argument is evaluated again. Use side-effect-free arguments of
 * compatible types.
 *
 * @param a First value.
 * @param b Second value.
 * @return The larger value.
 *
 * @author Lars Hoffmann
  * @ingroup mptrac_utilities
 */
#define MAX(a,b)				\
  (((a)>(b))?(a):(b))

/**
 * @brief Write the meteorological ASCII column header.
 *
 * Requires a writable FILE stream named out in the enclosing scope.
 *
 * @author Lars Hoffmann
  * @ingroup mptrac_io
 */
#define MET_HEADER do {							\
    fprintf(out,							\
	    "# $1 = time [s]\n"						\
	    "# $2 = altitude [km]\n"					\
	    "# $3 = longitude [deg]\n"					\
	    "# $4 = latitude [deg]\n"					\
	    "# $5 = pressure [hPa]\n"					\
	    "# $6 = temperature [K]\n"					\
	    "# $7 = zonal wind [m/s]\n"					\
	    "# $8 = meridional wind [m/s]\n"				\
	    "# $9 = vertical velocity [hPa/s]\n"			\
	    "# $10 = H2O volume mixing ratio [ppv]\n");			\
    fprintf(out,							\
	    "# $11 = O3 volume mixing ratio [ppv]\n"			\
	    "# $12 = geopotential height [km]\n"			\
	    "# $13 = potential vorticity [PVU]\n"			\
	    "# $14 = surface pressure [hPa]\n"				\
	    "# $15 = surface temperature [K]\n"				\
	    "# $16 = surface geopotential height [km]\n"		\
	    "# $17 = surface zonal wind [m/s]\n"			\
	    "# $18 = surface meridional wind [m/s]\n"			\
	    "# $19 = eastward turbulent surface stress [N/m^2]\n"	\
	    "# $20 = northward turbulent surface stress [N/m^2]\n");	\
    fprintf(out,							\
	    "# $21 = surface sensible heat flux [W/m^2]\n"	      	\
	    "# $22 = land-sea mask [1]\n"				\
	    "# $23 = sea surface temperature [K]\n"			\
	    "# $24 = tropopause pressure [hPa]\n"			\
	    "# $25 = tropopause geopotential height [km]\n"		\
	    "# $26 = tropopause temperature [K]\n"			\
	    "# $27 = tropopause water vapor [ppv]\n"			\
	    "# $28 = cloud liquid water content [kg/kg]\n"		\
	    "# $29 = cloud rain water content [kg/kg]\n"		\
	    "# $30 = cloud ice water content [kg/kg]\n");		\
    fprintf(out,							\
	    "# $31 = cloud snow water content [kg/kg]\n"		\
	    "# $32 = cloud cover [1]\n"					\
	    "# $33 = total column cloud water [kg/m^2]\n"		\
	    "# $34 = cloud top pressure [hPa]\n"			\
	    "# $35 = cloud bottom pressure [hPa]\n"			\
	    "# $36 = pressure at lifted condensation level (LCL) [hPa]\n" \
	    "# $37 = pressure at level of free convection (LFC) [hPa]\n" \
	    "# $38 = pressure at equilibrium level (EL) [hPa]\n"	\
	    "# $39 = convective available potential energy (CAPE) [J/kg]\n" \
	    "# $40 = convective inhibition (CIN) [J/kg]\n");		\
    fprintf(out,							\
	    "# $41 = relative humidity over water [%%]\n"		\
	    "# $42 = relative humidity over ice [%%]\n"			\
	    "# $43 = dew point temperature [K]\n"			\
	    "# $44 = frost point temperature [K]\n"			\
	    "# $45 = NAT temperature [K]\n"				\
	    "# $46 = HNO3 volume mixing ratio [ppv]\n"			\
	    "# $47 = OH volume mixing ratio [ppv]\n"			\
	    "# $48 = H2O2 volume mixing ratio [ppv]\n"			\
	    "# $49 = HO2 volume mixing ratio [ppv]\n"			\
	    "# $50 = O(1D) volume mixing ratio [ppv]\n");		\
    fprintf(out,							\
	    "# $51 = boundary layer pressure [hPa]\n"			\
	    "# $52 = total column ozone [DU]\n"				\
	    "# $53 = number of data points\n"				\
	    "# $54 = number of tropopause data points\n"		\
	    "# $55 = number of CAPE data points\n");			\
  } while (0)

/**
 * @brief Return the smaller of two values.
 *
 * Both arguments are evaluated for the comparison; the selected
 * argument is evaluated again. Use side-effect-free arguments of
 * compatible types.
 *
 * @param a First value.
 * @param b Second value.
 * @return The smaller value.
 *
 * @author Lars Hoffmann
  * @ingroup mptrac_utilities
 */
#define MIN(a,b)				\
  (((a)<(b))?(a):(b))

/**
 * @brief Calculate the molecular number density of air.
 *
 * This macro calculates molecular number density from the ideal gas law.
 *
 * @param p Air pressure in hPa.
 * @param t Air temperature in K.
 * @return Air molecular number density in molecules/cm^3.
 *
 * @author Lars Hoffmann
  * @ingroup mptrac_chemistry
 */
#define MOLEC_DENS(p,t)				\
  (AVO * 1e-6 * ((p) * 100) / (RI * (t)))

/**
 * @brief Execute a NetCDF command and check for errors.
 *
 * This macro executes a NetCDF command and checks the result. If the
 * result indicates an error, it prints the error message using
 * ERRMSG.
 *
 * @param cmd NetCDF command to execute.
 *
 * @author Lars Hoffmann
  * @ingroup mptrac_io
 */
#define NC(cmd) do {				     \
    int nc_result=(cmd);			     \
    if(nc_result!=NC_NOERR)			     \
      ERRMSG("%s", nc_strerror(nc_result));	     \
  } while (0)

/**
 * @brief Define a NetCDF variable with attributes.
 *
 * This macro defines a NetCDF variable with the specified name, data
 * type, dimensions, long name, and units. It also sets the
 * `long_name` and `units` attributes for the variable.
 * It applies the requested compression and Granular BitRound quantization
 * through nc_set_compression(). Requires enclosing ncid and varid variables.
 *
 * @param varname Name of the variable.
 * @param type Data type of the variable.
 * @param ndims Number of dimensions for the variable.
 * @param dims Array of dimension IDs.
 * @param long_name Long name of the variable.
 * @param units Units of the variable.
 * @param level Compression level (0 = off, 1..9 = zlib, -1..-22 = Zstandard).
 * @param quant Number of significant digits for quantization (nonpositive = off).
 *
 * @author Lars Hoffmann
  * @ingroup mptrac_io
 */
#define NC_DEF_VAR(varname, type, ndims, dims, long_name, units, level, quant) do { \
    NC(nc_def_var(ncid, varname, type, ndims, dims, &varid));		\
    NC(nc_put_att_text(ncid, varid, "long_name", strnlen(long_name, LEN), long_name)); \
    NC(nc_put_att_text(ncid, varid, "units", strnlen(units, LEN), units)); \
    nc_set_compression(ncid, varid, level, quant);				\
  } while (0)

/**
 * @brief Retrieve a double-precision variable from a NetCDF file.
 *
 * This macro retrieves a double-precision variable from a NetCDF
 * file. It first checks if the variable exists in the file and then
 * reads its data into the specified pointer. If the `force` parameter
 * is set to true, it forces the retrieval of the variable, raising an
 * error if the variable does not exist.  If `force` is false, it
 * retrieves the variable if it exists and issues a warning if it does
 * not, leaving the destination unchanged in that case.
 * Requires enclosing ncid and varid variables and sufficient destination storage.
 *
 * @param varname Name of the variable to retrieve.
 * @param ptr Pointer to the memory location where the data will be stored.
 * @param force Boolean flag indicating whether to force retrieval (true) or not (false).
 *
 * @author Lars Hoffmann
  * @ingroup mptrac_io
 */
#define NC_GET_DOUBLE(varname, ptr, force) do {			\
    if(force) {							\
      NC(nc_inq_varid(ncid, varname, &varid));			\
      NC(nc_get_var_double(ncid, varid, ptr));			\
    } else {							\
      if(nc_inq_varid(ncid, varname, &varid) == NC_NOERR) {	\
	NC(nc_get_var_double(ncid, varid, ptr));		\
      } else							\
	WARN("netCDF variable %s is missing!", varname);	\
    }								\
  } while (0)

/**
 * @brief Inquire the length of a dimension in a NetCDF file.
 *
 * This macro retrieves the length of a specified dimension from a
 * NetCDF file.  It checks if the length of the dimension is within a
 * specified range and assigns the length to the provided pointer. If
 * the length is outside the specified range, an error message is
 * raised.
 *
 * @param dimname Name of the dimension to inquire.
 * @param ptr Pointer to an integer where the dimension length will be stored.
 * @param min Minimum acceptable length for the dimension.
 * @param max Maximum acceptable length for the dimension.
 * @param check Flag to check bounds. Set to 1 for bounds check.
 *
 * @author Lars Hoffmann
 * @author Jan Clemens
  * @ingroup mptrac_io
 */
#define NC_INQ_DIM(dimname, ptr, min, max, check) do {       \
    int dimid; size_t naux;				     \
    NC(nc_inq_dimid(ncid, dimname, &dimid));		     \
    NC(nc_inq_dimlen(ncid, dimid, &naux));		     \
    *ptr = (int)naux;					     \
    if (check)						     \
      if ((*ptr) < (min) || (*ptr) > (max))		     \
        ERRMSG("Dimension %s is out of range!", dimname);    \
  } while (0)

/**
 * @brief Write double-precision data to a netCDF variable.
 *
 * @param varname Variable name.
 * @param ptr Source buffer.
 * @param hyperslab Nonzero for a hyperslab using start and count; zero for the entire variable.
 *
 * @author Lars Hoffmann
  * @ingroup mptrac_io
 */
#define NC_PUT_DOUBLE(varname, ptr, hyperslab) do {		\
    NC(nc_inq_varid(ncid, varname, &varid));			\
    if(hyperslab) {						\
      NC(nc_put_vara_double(ncid, varid, start, count, ptr));	\
    } else {							\
      NC(nc_put_var_double(ncid, varid, ptr));			\
    }								\
  } while (0)

/**
 * @brief Write single-precision data to a netCDF variable.
 *
 * @param varname Variable name.
 * @param ptr Source buffer.
 * @param hyperslab Nonzero for a hyperslab using start and count; zero for the entire variable.
 *
 * @author Lars Hoffmann
  * @ingroup mptrac_io
 */
#define NC_PUT_FLOAT(varname, ptr, hyperslab) do {		\
    NC(nc_inq_varid(ncid, varname, &varid));			\
    if(hyperslab) {						\
      NC(nc_put_vara_float(ncid, varid, start, count, ptr));	\
    } else {							\
      NC(nc_put_var_float(ncid, varid, ptr));			\
    }								\
  } while (0)

/**
 * @brief Write integer data to a netCDF variable.
 *
 * @param varname Variable name.
 * @param ptr Source buffer.
 * @param hyperslab Nonzero for a hyperslab using start and count; zero for the entire variable.
 *
 * @author Lars Hoffmann
  * @ingroup mptrac_io
 */
#define NC_PUT_INT(varname, ptr, hyperslab) do {		\
    NC(nc_inq_varid(ncid, varname, &varid));			\
    if(hyperslab) {						\
      NC(nc_put_vara_int(ncid, varid, start, count, ptr));	\
    } else {							\
      NC(nc_put_var_int(ncid, varid, ptr));			\
    }								\
  } while (0)

/**
 * @brief Add a text attribute to a netCDF variable.
 *
 * @param varname Variable name.
 * @param attname Attribute name.
 * @param text Attribute value.
 *
 * @author Lars Hoffmann
  * @ingroup mptrac_io
 */
#define NC_PUT_ATT(varname, attname, text) do {				\
    NC(nc_inq_varid(ncid, varname, &varid));				\
    NC(nc_put_att_text(ncid, varid, attname, strnlen(text, LEN), text)); \
  } while (0)

/**
 * @brief Add a global text attribute to a netCDF file.
 *
 * @param attname Attribute name.
 * @param text Attribute value.
 *
 * @author Lars Hoffmann
  * @ingroup mptrac_io
 */
#define NC_PUT_ATT_GLOBAL(attname, text) do {				\
    NC(nc_put_att_text(ncid, NC_GLOBAL, attname, strnlen(text, LEN), text)); \
  } while (0)

/**
 * @brief Perform nearest-neighbor interpolation.
 *
 * This macro returns the value of the nearest neighbor (y0 or y1) for
 * a given x value.  It compares the distances between x and x0, and
 * between x and x1, and returns the y value corresponding to the
 * closer x value.
 *
 * @param x0 The x-coordinate of the first point.
 * @param y0 The y-coordinate of the first point.
 * @param x1 The x-coordinate of the second point.
 * @param y1 The y-coordinate of the second point.
 * @param x The x-coordinate for which the nearest neighbor is to be found.
 * @return The y-coordinate of the nearest neighbor (either y0 or y1).
 *
 * @author Lars Hoffmann
  * @ingroup mptrac_interpolation
 */
#define NN(x0, y0, x1, y1, x)				\
  (fabs((x) - (x0)) <= fabs((x) - (x1)) ? (y0) : (y1))

/**
 * @brief Loop over particle indices with OpenACC acceleration.
 *
 * This macro defines a loop over particle indices from `ip0` to `ip1`
 * with optional checking of `dt`. If `_OPENACC` is defined, the loop
 * is accelerated using OpenACC directives. Otherwise, OpenMP
 * parallelization is used.
 * 
 * @param ip0 The starting index of the loop (inclusive).
 * @param ip1 The ending index of the loop (exclusive).
 * @param check_dt Flag indicating whether to check the array `dt` for non-zero values.
 * @param ... String literal for an additional OpenACC pragma; ignored
 *            in CPU builds.
 * @note Uses enclosing cache when check_dt is nonzero and declares
 *       ip0_const, ip1_const and loop index ip. The caller supplies the loop body.
 *
 * @author Lars Hoffmann
  * @ingroup mptrac_parallel
 */
#ifdef _OPENACC
#define PARTICLE_LOOP(ip0, ip1, check_dt, ...)			\
  const int ip0_const = ip0;					\
  const int ip1_const = ip1;					\
  _Pragma(__VA_ARGS__)						\
       _Pragma("acc parallel loop independent gang vector")	\
       for (int ip = ip0_const; ip < ip1_const; ip++)		\
	 if (!check_dt || cache->dt[ip] != 0)
#else
#define PARTICLE_LOOP(ip0, ip1, check_dt, ...)		\
  const int ip0_const = ip0;                            \
  const int ip1_const = ip1;                            \
  _Pragma("omp parallel for default(shared)")           \
  for (int ip = ip0_const; ip < ip1_const; ip++)        \
    if (!check_dt || cache->dt[ip] != 0)
#endif

/**
 * @brief Compute pressure at given altitude.
 *
 * This macro calculates the pressure at a given altitude using the
 * barometric formula.
 * 
 * @param z The altitude in kilometers.
 * @return The pressure in hPa at the given altitude.
 *
 * The barometric formula used for this calculation is:
 *
 * \f[ P(z) = P_0 \times e^{-(z / H_0)}, \f]
 *
 * where:
 * - \f$ P(z) \f$ is the pressure at altitude \f$ z \f$,
 * - \f$ P_0 \f$ is the standard pressure,
 * - \f$ H_0 \f$ is the scale height.
 *
 * @note The constants \f$ P_0 \f$ and \f$ H_0 \f$ must be defined before using this macro.
 *
 * @author Lars Hoffmann
  * @ingroup mptrac_utilities
 */
#define P(z)					\
  (P0 * exp(-(z) / H0))

/**
 * @brief Compute saturation pressure over water.
 *
 * This macro calculates the saturation pressure over water based on
 * the WMO (2018) formula.
 * 
 * @param t The temperature in degrees Celsius.
 * @return The saturation pressure over water at the given temperature.
 *
 * The saturation pressure over water is calculated using the formula:
 *
 * \f[ P_{\textrm{sat}}(t) = 6.112 \times e^{17.62 \times \frac{(t - T_0)}{243.12 + (t - T_0)}}, \f]
 *
 * where:
 * - \f$ P_{\textrm{sat}}(t) \f$ is the saturation pressure over water at temperature \f$ t \f$,
 * - \f$ T_0 \f$ is the reference temperature (0°C).
 *
 * @note The constants \f$ T_0 \f$ must be defined before using this macro.
 *
 * @author Lars Hoffmann
  * @ingroup mptrac_utilities
 */
#define PSAT(t)							\
  (6.112 * exp(17.62 * ((t) - T0) / (243.12 + (t) - T0)))

/**
 * @brief Compute saturation pressure over ice (WMO, 2018).
 *
 * This macro calculates the saturation pressure over ice based on the
 * WMO (2018) formula.
 * 
 * @param t The temperature in K.
 * @return The saturation pressure over ice at the given temperature.
 *
 * The saturation pressure over ice is calculated using the formula:
 *
 * \f[ P_{\textrm{ice}}(t) = 6.112 \times e^{22.46 \times \frac{(t - T_0)}{272.62 + (t - T_0)}}, \f]
 *
 * where:
 * - \f$ P_{\textrm{ice}}(t) \f$ is the saturation pressure over ice at temperature \f$ t \f$,
 * - \f$ T_0 \f$ is the reference temperature (0°C).
 *
 * @note The constant \f$ T_0 \f$ must be defined before using this macro.
 *
 * @author Lars Hoffmann
  * @ingroup mptrac_utilities
 */
#define PSICE(t)						\
  (6.112 * exp(22.46 * ((t) - T0) / (272.62 + (t) - T0)))

/**
 * @brief Calculate partial water vapor pressure.
 *
 * This macro calculates the partial water vapor pressure using the
 * given total pressure and water vapor mixing ratio.
 * 
 * @param p The total pressure in hPa (hectopascals).
 * @param h2o The water vapor mixing ratio in ppv (parts per volume).
 * @return The partial water vapor pressure [hPa].
 *
 * The partial water vapor pressure is calculated using the formula:
 *
 * \f[ P_{\textrm{w}}(p, h_2o) = \frac{p \times \max(h_2o, 0.1 \times 10^{-6})}{1 + (1 - \epsilon) \times \max(h_2o, 0.1 \times 10^{-6})}, \f]
 *
 * where:
 * - \f$ P_{\textrm{w}}(p, h_2o) \f$ is the partial water vapor pressure,
 * - \f$ p \f$ is the total pressure in hPa,
 * - \f$ h_2o \f$ is the water vapor mixing ratio in ppv,
 * - \f$ \epsilon \f$ is the ratio of dry-air to water-vapor specific gas constants (EPS).
 *
 * @note The constant \f$ \epsilon \f$ must be defined before using this macro.
 * 
 * @author Lars Hoffmann
  * @ingroup mptrac_utilities
 */
#define PW(p, h2o)							\
  ((p) * MAX((h2o), 0.1e-6) / (1. + (1. - EPS) * MAX((h2o), 0.1e-6)))

/**
 * @brief Convert radians to degrees.
 *
 * Uses M_PI from <math.h>.
 *
 * @param rad Angle [rad].
 * @return Angle [deg].
 *
 * @author Lars Hoffmann
  * @ingroup mptrac_utilities
 */
#define RAD2DEG(rad)				\
  ((rad) * (180.0 / M_PI))

/**
 * @brief Compute relative humidity over water.
 *
 * This macro calculates the relative humidity over water using the
 * given total pressure, temperature, and water vapor mixing ratio.
 * 
 * @param p The total pressure in hPa.
 * @param t The temperature in K.
 * @param h2o The water vapor mixing ratio in ppv (parts per volume).
 * @return The relative humidity over water in percentage.
 *
 * The relative humidity over water is calculated using the formula:
 *
 * \f[ RH_{\textrm{w}}(p, t, h_2o) = \frac{P_{\textrm{w}}(p, h_2o)}{P_{\textrm{sat}}(t)} \times 100, \f]
 *
 * where:
 * - \f$ RH_{\textrm{w}}(p, t, h_2o) \f$ is the relative humidity over water,
 * - \f$ P_{\textrm{w}}(p, h_2o) \f$ is the partial water vapor pressure,
 * - \f$ P_{\textrm{sat}}(t) \f$ is the saturation pressure over water at the given temperature,
 * - \f$ p \f$ is the total pressure in hPa,
 * - \f$ t \f$ is the temperature in Kelvin,
 * - \f$ h_2o \f$ is the water vapor mixing ratio in ppv.
 *
 * @note The macros PW() and PSAT() must be defined before using this macro.
 * 
 * @author Lars Hoffmann
  * @ingroup mptrac_utilities
 */
#define RH(p, t, h2o)				\
  (PW(p, h2o) / PSAT(t) * 100.)

/**
 * @brief Compute relative humidity over ice.
 *
 * This macro calculates the relative humidity over ice using the
 * given total pressure, temperature, and water vapor mixing ratio.
 * 
 * @param p The total pressure in hPa.
 * @param t The temperature in K.
 * @param h2o The water vapor mixing ratio in ppv (parts per volume).
 * @return The relative humidity over ice in percentage.
 *
 * The relative humidity over ice is calculated using the formula:
 *
 * \f[ RH_{\textrm{ice}}(p, t, h_2o) = \frac{P_{\textrm{w}}(p, h_2o)}{P_{\textrm{ice}}(t)} \times 100, \f]
 *
 * where:
 * - \f$ RH_{\textrm{ice}}(p, t, h_2o) \f$ is the relative humidity over ice,
 * - \f$ P_{\textrm{w}}(p, h_2o) \f$ is the partial water vapor pressure,
 * - \f$ P_{\textrm{ice}}(t) \f$ is the saturation pressure over ice at the given temperature,
 * - \f$ p \f$ is the total pressure in hPa,
 * - \f$ t \f$ is the temperature in Kelvin,
 * - \f$ h_2o \f$ is the water vapor mixing ratio in ppv.
 *
 * @note The macros PW() and PSICE() must be defined before using this macro.
 * 
 * @author Lars Hoffmann
  * @ingroup mptrac_utilities
 */
#define RHICE(p, t, h2o)			\
  (PW(p, h2o) / PSICE(t) * 100.)

/**
 * @brief Compute density of air.
 *
 * This macro calculates the density of air using the given total
 * pressure and temperature.
 * 
 * @param p The total pressure in hPa.
 * @param t The temperature in K.
 * @return The density of air in kg/m^3.
 *
 * The density of air is calculated using the formula:
 *
 * \f[ \rho(p, t) = \frac{100 \times p}{R_a \times t}, \f]
 *
 * where:
 * - \f$ \rho(p, t) \f$ is the density of air,
 * - \f$ p \f$ is the total pressure in hPa,
 * - \f$ t \f$ is the temperature in Kelvin,
 * - \f$ R_a \f$ is the specific gas constant for dry air (287.05 J/(kg·K)).
 *
 * @author Lars Hoffmann
  * @ingroup mptrac_utilities
 */
#define RHO(p, t)				\
  (100. * (p) / (RA * (t)))

/**
 * @brief Set atmospheric quantity value.
 *
 * This macro sets the value of a specific atmospheric quantity at a
 * given index 'ip'.  The macro first checks if the control index
 * 'ctl->qnt' is non-negative before assigning the value, skipping unconfigured quantities. The caller must ensure that any
 * nonnegative index is within the active quantity range.
 * 
 * @param qnt The index representing the atmospheric quantity to set.
 * @param val The value to set for the atmospheric quantity.
 *
 * @note The macro assumes the existence of structures 'ctl' and 'atm' containing the control indices
 *       and atmospheric data, respectively, and an index 'ip' representing the data point.
 *
 * @author Lars Hoffmann
  * @ingroup mptrac_model
 */
#define SET_ATM(qnt, val) do {			\
    if (ctl->qnt >= 0)				\
      atm->q[ctl->qnt][ip] = val;		\
  } while (0)

/**
 * @brief Set atmospheric quantity index.
 *
 * This macro sets the index, long name, and unit of a specific
 * atmospheric quantity based on its name.  It compares the name
 * parameter with the name of the atmospheric quantity stored in
 * 'ctl->qnt_name'.  If a match is found, it assigns the index to
 * 'ctl->qnt', updates the long name, and updates the unit.
 * 
 * @param qnt The index representing the atmospheric quantity.
 * @param name The name of the atmospheric quantity.
 * @param longname The long name of the atmospheric quantity.
 * @param unit The unit of the atmospheric quantity.
 *
 * @note The macro assumes the existence of structures 'ctl' containing control information.
 *       It also assumes the presence of 'iq', representing the index of the atmospheric quantity.
 *
 * @author Lars Hoffmann
  * @ingroup mptrac_model
 */
#define SET_QNT(qnt, name, longname, unit)		\
  if (strcasecmp(ctl->qnt_name[iq], name) == 0) {	\
    ctl->qnt = iq;					\
    sprintf(ctl->qnt_longname[iq], longname);		\
    sprintf(ctl->qnt_unit[iq], unit);			\
  } else

/**
 * @brief Compute specific humidity from water vapor volume mixing ratio.
 *
 * This macro calculates the specific humidity from the water vapor
 * volume mixing ratio.  Uses the dilute-vapor approximation EPS times the volume mixing
 * ratio, floored at 0.1 ppmv before multiplication.
 * 
 * @param h2o The water vapor volume mixing ratio.
 * @return Approximate specific humidity [kg/kg].
 *
 * @note The macro assumes that 'EPS' is defined and represents the ratio of the molecular weight of water vapor to the molecular weight of dry air.
 *
 * @author Lars Hoffmann
  * @ingroup mptrac_utilities
 */
#define SH(h2o)					\
  (EPS * MAX((h2o), 0.1e-6))

/**
 * @brief Compute the square of a value.
 *
 * @param x The input value.
 * @return The square of the input value.
 * @warning The argument is evaluated twice; use a side-effect-free expression.
 *
 * @author Lars Hoffmann
  * @ingroup mptrac_utilities
 */
#define SQR(x)					\
  ((x)*(x))

/**
 * @brief Swap two values.
 *
 * @param x The first variable to be swapped.
 * @param y The second variable to be swapped.
 * @param type The type of the variables.
 *
 * @author Lars Hoffmann
  * @ingroup mptrac_utilities
 */
#define SWAP(x, y, type)			\
  do {type tmp = x; x = y; y = tmp;} while(0)

/**
 * @brief Calculate dew point temperature.
 *
 * This macro computes the dew point temperature using the formula
 * provided by the World Meteorological Organization (WMO, 2018).
 * 
 * @param p The atmospheric pressure in hPa.
 * @param h2o The water vapor volume mixing ratio.
 * @return The dew point temperature in Kelvin.
 *
 * Formula:
 *
 * \f[ T_{\textrm{dew}} = T_0 + \frac{243.12 \times \ln\left(\frac{{P_W(p, h_{2}O)}}{6.112}\right)}{17.62 - \ln\left(\frac{{P_W(p, h_{2}O)}}{6.112}\right)} \f]
 *
 * where:
 * - \f$ T_{\textrm{dew}} \f$ is the dew point temperature.
 * - \f$ T_0 \f$ is the reference temperature in Kelvin (typically 273.15 K).
 * - \f$ P_W(p, h_{2}O) \f$ is the partial water vapor pressure.
 * 
 * @author Lars Hoffmann
  * @ingroup mptrac_utilities
 */
#define TDEW(p, h2o)				\
  (T0 + 243.12 * log(PW((p), (h2o)) / 6.112)	\
   / (17.62 - log(PW((p), (h2o)) / 6.112)))

/**
 * @brief Calculate frost point temperature (WMO, 2018).
 *
 * This macro computes the frost point temperature using the formula
 * provided by the World Meteorological Organization (WMO, 2018).
 * 
 * @param p The atmospheric pressure in hPa.
 * @param h2o The water vapor volume mixing ratio.
 * @return The frost point temperature in Kelvin.
 *
 * Formula:
 *
 * \f[ T_{\textrm{ice}} = T_0 + \frac{272.62 \times \ln\left(\frac{{P_W(p, h_{2}O)}}{6.112}\right)}{22.46 - \ln\left(\frac{{P_W(p, h_{2}O)}}{6.112}\right)} \f]
 *
 * where:
 * - \f$ T_{\textrm{ice}} \f$ is the frost point temperature.
 * - \f$ T_0 \f$ is the reference temperature in Kelvin (typically 273.15 K).
 * - \f$ P_W(p, h_{2}O) \f$ is the partial water vapor pressure.
 * 
 * @author Lars Hoffmann
  * @ingroup mptrac_utilities
 */
#define TICE(p, h2o)				\
  (T0 + 272.62 * log(PW((p), (h2o)) / 6.112)	\
   / (22.46 - log(PW((p), (h2o)) / 6.112)))

/**
 * @brief Compute potential temperature.
 *
 * This macro calculates the potential temperature of the atmosphere.
 * 
 * @param p The atmospheric pressure in hPa.
 * @param t The temperature in Kelvin.
 * @return The potential temperature in Kelvin.
 *
 * Formula:
 *
 * \f[ \theta = T \left( \frac{1000}{P} \right)^{\kappa} \f]
 *
 * where:
 * - \f$ \theta \f$ is the potential temperature.
 * - \f$ T \f$ is the temperature in Kelvin.
 * - \f$ P \f$ is the atmospheric pressure in hPa.
 * 
 * @author Lars Hoffmann
  * @ingroup mptrac_utilities
 */
#define THETA(p, t)				\
  ((t) * pow(1000. / (p), KAPPA))

/**
 * @brief Compute virtual potential temperature.
 *
 * This macro calculates the virtual potential temperature of the
 * atmosphere, which takes into account the effect of water vapor on
 * the atmosphere's buoyancy.
 * 
 * @param p The atmospheric pressure in hPa.
 * @param t The temperature in Kelvin.
 * @param h2o The water vapor volume mixing ratio (ppv).
 * @return The virtual potential temperature in Kelvin.
 *
 * Formula:
 *
 * The virtual potential temperature (\f$ \theta_v \f$) is computed as
 *
 * \f[ \theta_v = \theta (1 + (1-\epsilon) \max(h_2o, 0.1 \times 10^{-6})), \f]
 *
 * where:
 * - \f$ \theta_v \f$ is the virtual potential temperature.
 * - \f$ \theta \f$ is the potential temperature.
 * - \f$ h_2o \f$ is the fractional water vapor volume mixing ratio.
 * - \f$ \epsilon \f$ is the ratio of the molecular weight of water vapor to dry air.
 * 
 * @author Lars Hoffmann
  * @ingroup mptrac_utilities
 */
#define THETAVIRT(p, t, h2o)			\
  (TVIRT(THETA((p), (t)), MAX((h2o), 0.1e-6)))

/**
 * @brief Get string tokens.
 *
 * This macro extracts tokens from a given string, typically used for
 * parsing input lines.
 * 
 * @param line The input string containing tokens.
 * @param tok A pointer to the token string.
 * @param format The format string specifying the expected format of the token.
 * @param var The variable to store the parsed token value.
 *
 * The macro tokenizes the input line using space and tab characters
 * as delimiters.  It then parses each token according to the
 * specified format string and stores the parsed value in the provided
 * variable.
 * 
 * @author Lars Hoffmann
  * @ingroup mptrac_io
 */
#define TOK(line, tok, format, var) {					\
    if(((tok)=strtok((line), " \t"))) {					\
      if(sscanf(tok, format, &(var))!=1) continue;			\
    } else ERRMSG("Error while reading!");				\
  }

/**
 * @brief Compute virtual temperature.
 *
 * This macro calculates the virtual temperature of air given its
 * temperature and water vapor volume mixing ratio.
 * 
 * @param t The temperature of the air in Kelvin.
 * @param h2o The water vapor volume mixing ratio.
 * @return The virtual temperature of the air.
 *
 * The virtual temperature (T_v) is computed as the temperature (t)
 * multiplied by (1 + (1 - EPS) * max(h2o, 0.1e-6)), where EPS is the
 * ratio of the molar mass of water vapor to the molar mass of dry
 * air.
 * 
 * @note EPS is typically defined as 0.622.
 * 
 * @author Lars Hoffmann
  * @ingroup mptrac_utilities
 */
#define TVIRT(t, h2o)					\
  ((t) * (1. + (1. - EPS) * MAX((h2o), 0.1e-6)))

/**
 * @brief Print usage information on `-h` or `--help`.
 *
 * Calls the local `usage()` function and exits successfully when any command
 * argument is `-h` or `--help`.
 *
 * @note This macro expects local `argc` and `argv` variables and a local
 *       `usage()` function.
 *
 * @author Lars Hoffmann
  * @ingroup mptrac_model
 */
#define USAGE								\
  do {									\
    int iusage;								\
    for (iusage = 1; iusage < argc; iusage++)				\
      if (!strcmp(argv[iusage], "-h")					\
	  || !strcmp(argv[iusage], "--help")) {				\
	usage();							\
	return EXIT_SUCCESS;						\
      }									\
  } while (0)

/**
 * @brief Convert pressure to altitude.
 *
 * This macro calculates the altitude from the given pressure using
 * the barometric formula.
 * 
 * @param p The pressure in hPa (hectopascal).
 * @return The altitude in kilometers (km).
 *
 * Formula:
 *
 * The altitude (z) is computed as H0 times the natural logarithm of the
 * ratio of the reference pressure (P0) to the given pressure (p), where H0
 * is the scale height and P0 is the reference pressure at sea level.
 * 
 * @note H0 and P0 are typically defined as constants specific to the atmosphere.
 * 
 * @author Lars Hoffmann
  * @ingroup mptrac_utilities
 */
#define Z(p)					\
  (H0 * log(P0 / (p)))

/**
 * @brief Calculate geopotential height difference.
 *
 * This macro calculates the geopotential height difference between two
 * pressure levels using the hypsometric equation.
 * 
 * @param lnp0 The natural logarithm of the pressure at the first level.
 * @param t0 The temperature at the first level in Kelvin (K).
 * @param h2o0 The water vapor volume mixing ratio at the first level.
 * @param lnp1 The natural logarithm of the pressure at the second level.
 * @param t1 The temperature at the second level in Kelvin (K).
 * @param h2o1 The water vapor volume mixing ratio at the second level.
 * @return The geopotential height difference in kilometers (km).
 *
 * Formula:
 * The geopotential height difference (dz) is computed as a function of the
 * difference in natural logarithm of pressure (lnp) between the two levels,
 * the average virtual temperature (TVIRT) of the two levels, the universal
 * molar gas constant (RI), and the acceleration due to gravity at the
 * surface of the Earth (G0).
 * 
 * @note
 * The universal molar gas constant (RI), the molar mass of dry air (MA),
 * and the acceleration due to gravity at the surface of the Earth (G0) are
 * typically defined as constants specific to the atmosphere.
 * 
 * @author Lars Hoffmann
  * @ingroup mptrac_utilities
 */
#define ZDIFF(lnp0, t0, h2o0, lnp1, t1, h2o1)				\
  (RI / MA / G0 * 0.5 * (TVIRT((t0), (h2o0)) + TVIRT((t1), (h2o1)))	\
   * ((lnp0) - (lnp1)))

/**
 * @brief Computes the value of the zeta vertical coordinate.
 *
 * This macro calculates the zeta vertical coordinate based on the given surface pressure (`ps`), 
 * pressure (`p`), and temperature (`t`). The calculation depends on the ratio `p/ps`:
 * - If `p/ps <= 0.3`, the function returns 1.0 multiplied by `THETA(p, t)`.
 * - Otherwise, it computes a sine function transformation scaled by `THETA(p, t)`.
 *
 * @param ps Surface pressure [hPa].
 * @param p  Pressure at the given level [hPa].
 * @param t  Temperature at the given level [K].
 * @return Computed zeta vertical coordinate [K].
 * 
 * @author Lars Hoffmann
  * @ingroup mptrac_utilities
 */
#define ZETA(ps, p, t)							\
  (((p) / (ps) <= 0.3 ? 1. :						\
    sin(M_PI / 2. * (1. - (p) / (ps)) / (1. - 0.3)))			\
   * THETA((p), (t)))

/* ------------------------------------------------------------
   Log messages...
   ------------------------------------------------------------ */

/*! Level of log messages (0=none, 1=basic, 2=detailed, 3=debug).  @ingroup mptrac_model */
#ifndef LOGLEV
#define LOGLEV 2
#endif

/*!
 * \brief Print a log message with a specified logging level.
 *
 * This macro prints a formatted log message to the standard output if
 * the specified logging level meets certain conditions. The message
 * will be indented if the logging level is greater than or equal to
 * 2.
 * 
 * \param level The logging level of the message. This should be an integer value.
 * \param ... The formatted message string and its arguments, similar to printf.
 *
 * \details
 * The `LOG` macro provides a simple way to log messages with
 * different levels of importance. The message is only printed if the
 * specified `level` is less than or equal to the pre-defined `LOGLEV`
 * macro. If the `level` is greater than or equal to 2, the message is
 * preceded by two spaces for indentation.
 *
 * The macro expands to a block of code that:
 * - Checks if the `level` is greater than or equal to 2, and if so, prints two spaces.
 * - Checks if the `level` is less than or equal to `LOGLEV`, and if so, prints the
 *   formatted message followed by a newline.
 *
 * \note
 * The `LOGLEV` macro must be defined with an appropriate logging level
 * before using the `LOG` macro.
 * 
 * @author Lars Hoffmann
  * @ingroup mptrac_model
 */
#define LOG(level, ...) do {						\
    if(level >= 2)							\
      printf("  ");							\
    if(level <= LOGLEV) {						\
      printf(__VA_ARGS__);						\
      printf("\n");							\
    }									\
  } while (0)

/*!
 * \brief Print a warning message with contextual information.
 *
 * This macro prints a formatted warning message to the standard
 * output, including the file name, function name, and line number
 * where the warning occurred. The message is then passed to the `LOG`
 * macro with a logging level of 0.
 * 
 * \param ... The formatted warning message string and its arguments, similar to printf.
 *
 * \details
 * The `WARN` macro is used to print warning messages with additional context
 * about where the warning was triggered. The message includes the following
 * contextual information:
 * - The name of the source file where the macro is called (`__FILE__`).
 * - The name of the function where the macro is called (`__func__`).
 * - The line number in the source file where the macro is called (`__LINE__`).
 *
 * After printing this contextual information, the macro uses the
 * `LOG` macro with a logging level of 0 to print the actual warning
 * message. This ensures that warning messages are always logged,
 * regardless of the value of `LOGLEV`.
 *
 * \note
 * The `LOG` macro must be defined before using the `WARN` macro.
 * 
 * @author Lars Hoffmann
  * @ingroup mptrac_model
 */
#define WARN(...) do {							\
    printf("\nWarning (%s, %s, l%d): ", __FILE__, __func__, __LINE__);	\
    LOG(0, __VA_ARGS__);						\
  } while (0)

/*!
 * \brief Print an error message with contextual information and terminate the program.
 *
 * This macro prints a formatted error message to the standard output,
 * including the file name, function name, and line number where the
 * error occurred. After printing the message, the program is
 * terminated with an exit status indicating failure.
 * 
 * \param ... The formatted error message string and its arguments, similar to printf.
 *
 * \details
 * The `ERRMSG` macro is used to report critical errors that require the
 * program to terminate immediately. The message includes the following
 * contextual information:
 * - The name of the source file where the macro is called (`__FILE__`).
 * - The name of the function where the macro is called (`__func__`).
 * - The line number in the source file where the macro is called (`__LINE__`).
 *
 * After printing this contextual information, the macro uses the
 * `LOG` macro with a logging level of 0 to print the actual error
 * message. Finally, the program exits with a failure status
 * (`EXIT_FAILURE`).
 *
 * \note
 * The `LOG` macro must be defined before using the `ERRMSG` macro.
 * 
 * @author Lars Hoffmann
  * @ingroup mptrac_model
 */
#define ERRMSG(...) do {							\
    printf("\nError (%s, %s, l%d): ", __FILE__, __func__, __LINE__);	\
    LOG(0, __VA_ARGS__);						\
    exit(EXIT_FAILURE);							\
  } while (0)

/*!
 * \brief Print the value of a variable with contextual information.
 *
 * This macro prints the value of a variable to the standard output,
 * including the file name, function name, and line number where the
 * macro is called. The output also includes the variable's name and
 * value in a formatted string.
 * 
 * \param format The format string used to print the variable's value, similar to printf.
 * \param var The variable to be printed.
 *
 * \details
 * The `PRINT` macro is used to output the value of a variable along with
 * additional context about where the macro is called. The message includes:
 * - The name of the source file where the macro is called (`__FILE__`).
 * - The name of the function where the macro is called (`__func__`).
 * - The line number in the source file where the macro is called (`__LINE__`).
 * - The name of the variable being printed (`#var`).
 * - The value of the variable, formatted according to the provided format string (`format`).
 *
 * This macro is particularly useful for debugging purposes, providing
 * a convenient way to trace variable values and their locations in
 * the code.
 *
 * \note
 * The format string must be compatible with the type of the variable being printed.
 * 
 * @author Lars Hoffmann
  * @ingroup mptrac_model
 */
#define PRINT(format, var)						do { \
  printf("Print (%s, %s, l%d): %s= "format"\n",				\
	 __FILE__, __func__, __LINE__, #var, var); \
  } while (0)

/* ------------------------------------------------------------
   Timers...
   ------------------------------------------------------------ */

/*! Maximum number of timers.  @ingroup mptrac_model */
#define NTIMER 100

/*!
 * \brief Print the current state of all timers.
 *
 * This macro calls the `timer` function with predefined arguments to
 * signify the end of the timer logging process. It is used to print
 * the results of all the timers that have been tracked.
 *
 * \note
 * The `timer` function must be defined elsewhere in the codebase for this
 * macro to function correctly.
 * 
 * @author Lars Hoffmann
  * @ingroup mptrac_model
 */
#define PRINT_TIMERS				do { \
  timer("END", "END", 1); \
  } while (0)

/*!
 * \brief Select and start a timer with specific attributes.
 *
 * This macro stops the current timer (if any) and starts a new timer
 * with the specified ID and group. It uses the `timer`
 * function to log the timer start event.
 *
 * \param id The identifier for the timer.
 * \param group The group name associated with the timer.
 * 
 * @author Lars Hoffmann
  * @ingroup mptrac_model
 */
#define SELECT_TIMER(id, group)			do { \
  timer(id, group, 0); \
  } while (0)

/* ------------------------------------------------------------
   Structs...
   ------------------------------------------------------------ */

/**
 * @brief Control parameters.
 * 
 * This structure contains all control parameters used by the MPTRAC
 * model. mptrac_read_ctl() initializes the control settings and quantity
 * indices. Named qnt_* indices are zero-based indices into atm_t::q,
 * or -1 if the quantity is not configured. Only nq entries of the
 * quantity metadata arrays are active (capacity NQ).
  * @ingroup mptrac_model
 */
typedef struct {

  /* ------------------------------------------------------------
     Quantity parameters...
     ------------------------------------------------------------ */

  /*! Number of active quantities (capacity NQ). */
  int nq;

  /*! Quantity names. */
  char qnt_name[NQ][LEN];

  /*! Quantity long names. */
  char qnt_longname[NQ][LEN];

  /*! Quantity units. */
  char qnt_unit[NQ][LEN];

  /*! Quantity output format. */
  char qnt_format[NQ][LEN];

  /*! Quantity array index for air parcel IDs. */
  int qnt_idx;

  /*! Quantity array index for ensemble IDs. */
  int qnt_ens;

  /*! Quantity array index for station flag. */
  int qnt_stat;

  /*! Quantity array index for mass. */
  int qnt_m;

  /*! Quantity array index for volume mixing ratio. */
  int qnt_vmr;

  /*! Quantity array index for particle radius. */
  int qnt_rp;

  /*! Quantity array index for particle density. */
  int qnt_rhop;

  /*! Quantity array index for surface pressure. */
  int qnt_ps;

  /*! Quantity array index for surface temperature. */
  int qnt_ts;

  /*! Quantity array index for surface geopotential height. */
  int qnt_zs;

  /*! Quantity array index for surface zonal wind. */
  int qnt_us;

  /*! Quantity array index for surface meridional wind. */
  int qnt_vs;

  /*! Quantity array index for eastward turbulent surface stress. */
  int qnt_ess;

  /*! Quantity array index for northward turbulent surface stress. */
  int qnt_nss;

  /*! Quantity array index for surface sensible heat flux. */
  int qnt_shf;

  /*! Quantity array index for land-sea mask. */
  int qnt_lsm;

  /*! Quantity array index for sea surface temperature. */
  int qnt_sst;

  /*! Quantity array index for boundary layer pressure. */
  int qnt_pbl;

  /*! Quantity array index for tropopause pressure. */
  int qnt_pt;

  /*! Quantity array index for tropopause temperature. */
  int qnt_tt;

  /*! Quantity array index for tropopause geopotential height. */
  int qnt_zt;

  /*! Quantity array index for tropopause water vapor volume mixing ratio. */
  int qnt_h2ot;

  /*! Quantity array index for geopotential height. */
  int qnt_zg;

  /*! Quantity array index for pressure. */
  int qnt_p;

  /*! Quantity array index for temperature. */
  int qnt_t;

  /*! Quantity array index for density of air. */
  int qnt_rho;

  /*! Quantity array index for zonal wind. */
  int qnt_u;

  /*! Quantity array index for meridional wind. */
  int qnt_v;

  /*! Quantity array index for pressure velocity [hPa/s]. */
  int qnt_w;

  /*! Quantity array index for water vapor volume mixing ratio. */
  int qnt_h2o;

  /*! Quantity array index for ozone volume mixing ratio. */
  int qnt_o3;

  /*! Quantity array index for cloud liquid water content. */
  int qnt_lwc;

  /*! Quantity array index for cloud rain water content. */
  int qnt_rwc;

  /*! Quantity array index for cloud ice water content. */
  int qnt_iwc;

  /*! Quantity array index for cloud snow water content. */
  int qnt_swc;

  /*! Quantity array index for cloud cover. */
  int qnt_cc;

  /*! Quantity array index for cloud top pressure. */
  int qnt_pct;

  /*! Quantity array index for cloud bottom pressure. */
  int qnt_pcb;

  /*! Quantity array index for total column cloud water. */
  int qnt_cl;

  /*! Quantity array index for pressure at lifted condensation level (LCL). */
  int qnt_plcl;

  /*! Quantity array index for pressure at level of free convection (LFC). */
  int qnt_plfc;

  /*! Quantity array index for pressure at equilibrium level (EL). */
  int qnt_pel;

  /*! Quantity array index for convective available potential energy (CAPE). */
  int qnt_cape;

  /*! Quantity array index for convective inhibition (CIN). */
  int qnt_cin;

  /*! Quantity array index for total column ozone. */
  int qnt_o3c;

  /*! Quantity array index for HNO3 volume mixing ratio (climatology). */
  int qnt_hno3;

  /*! Quantity array index for OH volume mixing ratio (climatology). */
  int qnt_oh;

  /*! Quantity array index for H2O2 volume mixing ratio (climatology). */
  int qnt_h2o2;

  /*! Quantity array index for HO2 volume mixing ratio (climatology). */
  int qnt_ho2;

  /*! Quantity array index for O(1D) volume mixing ratio (climatology). */
  int qnt_o1d;

  /*! Quantity array index for total mass loss due to OH chemistry. */
  int qnt_mloss_oh;

  /*! Quantity array index for total mass loss due to H2O2 chemistry. */
  int qnt_mloss_h2o2;

  /*! Quantity array index for total mass loss due to KPP chemistry. */
  int qnt_mloss_kpp;

  /*! Quantity array index for total mass loss due to wet deposition. */
  int qnt_mloss_wet;

  /*! Quantity array index for total mass loss due to dry deposition. */
  int qnt_mloss_dry;

  /*! Quantity array index for total mass loss due to exponential decay. */
  int qnt_mloss_decay;

  /*! Quantity array index for total loss rate. */
  int qnt_loss_rate;

  /*! Quantity array index for saturation pressure over water. */
  int qnt_psat;

  /*! Quantity array index for saturation pressure over ice. */
  int qnt_psice;

  /*! Quantity array index for partial water vapor pressure. */
  int qnt_pw;

  /*! Quantity array index for specific humidity. */
  int qnt_sh;

  /*! Quantity array index for relative humidity over water. */
  int qnt_rh;

  /*! Quantity array index for relative humidity over ice. */
  int qnt_rhice;

  /*! Quantity array index for potential temperature. */
  int qnt_theta;

  /*! Quantity array index for isosurface reference (units depend on ISOSURF). */
  int qnt_iso_var;

  /*! Quantity array index for zeta vertical coordinate. */
  int qnt_zeta;

  /*! Quantity array index for diagnosed zeta vertical coordinate. */
  int qnt_zeta_d;

  /*! Quantity array index for zeta tendency diagnostic [K/s]. */
  int qnt_zeta_dot;

  /*! Quantity array index for eta vertical coordinate. */
  int qnt_eta;

  /*! Quantity array index for diagnosed eta vertical coordinate. */
  int qnt_eta_d;

  /*! Quantity array index for eta velocity diagnostic [1/s]. */
  int qnt_eta_dot;

  /*! Quantity array index for virtual temperature. */
  int qnt_tvirt;

  /*! Quantity array index for lapse rate. */
  int qnt_lapse;

  /*! Quantity array index for horizontal wind. */
  int qnt_vh;

  /*! Quantity array index for diagnosed geometric vertical velocity [m/s], using the reference scale height. */
  int qnt_vz;

  /*! Quantity array index for potential vorticity. */
  int qnt_pv;

  /*! Quantity array index for dew point temperature. */
  int qnt_tdew;

  /*! Quantity array index for frost point temperature. */
  int qnt_tice;

  /*! Quantity array index for STS existence temperature. */
  int qnt_tsts;

  /*! Quantity array index for NAT existence temperature. */
  int qnt_tnat;

  /*! Quantity array index for trace species x volume mixing ratio (chemistry code). */
  int qnt_Cx;

  /*! Quantity array index for H2O volume mixing ratio (chemistry code). */
  int qnt_Ch2o;

  /*! Quantity array index for O3 volume mixing ratio (chemistry code). */
  int qnt_Co3;

  /*! Quantity array index for CO volume mixing ratio (chemistry code). */
  int qnt_Cco;

  /*! Quantity array index for OH volume mixing ratio (chemistry code). */
  int qnt_Coh;

  /*! Quantity array index for H volume mixing ratio (chemistry code). */
  int qnt_Ch;

  /*! Quantity array index for HO2 volume mixing ratio (chemistry code). */
  int qnt_Cho2;

  /*! Quantity array index for H2O2 volume mixing ratio (chemistry code). */
  int qnt_Ch2o2;

  /*! Quantity array index for O(1D) volume mixing ratio (chemistry code). */
  int qnt_Co1d;

  /*! Quantity array index for O(3P) volume mixing ratio (chemistry code). */
  int qnt_Co3p;

  /*! Quantity array index for CFC-10 volume mixing ratio (chemistry code). */
  int qnt_Cccl4;

  /*! Quantity array index for CFC-11 volume mixing ratio (chemistry code). */
  int qnt_Cccl3f;

  /*! Quantity array index for CFC-12 volume mixing ratio (chemistry code). */
  int qnt_Cccl2f2;

  /*! Quantity array index for N2O volume mixing ratio (chemistry code). */
  int qnt_Cn2o;

  /*! Quantity array index for SF6 volume mixing ratio (chemistry code). */
  int qnt_Csf6;

  /*! Quantity array index for the age-of-air reference timestamp
     [s since 2000-01-01 00:00 UTC]. */
  int qnt_aoa;

  /*! Quantity array index for radioactive activity of Rn-222. */
  int qnt_Arn222;

  /*! Quantity array index for radioactive activity of Pb-210. */
  int qnt_Apb210;

  /*! Quantity array index for radioactive activity of Be-7. */
  int qnt_Abe7;

  /*! Quantity array index for radioactive activity of Cs-137. */
  int qnt_Acs137;

  /*! Quantity array index for radioactive activity of I-131. */
  int qnt_Ai131;

  /*! Quantity array index for radioactive activity of Xe-133. */
  int qnt_Axe133;

  /*! Quantity array index for current subdomain in domain decomposition. */
  int qnt_current_subdomain;

  /*! Quantity array index for destination subdomain in domain decomposition. */
  int qnt_target_subdomain;

  /*! Direction flag (1=forward calculation, -1=backward calculation). */
  int direction;

  /*! Derived simulation start time [s since 2000-01-01 UTC], aligned to the model timestep. */
  double t_start;

  /*! Simulation stop time [s since 2000-01-01 UTC]; values above 1e99 select the endpoint from parcel times. */
  double t_stop;

  /*! Nominal positive model timestep magnitude [s] (default 180); must not exceed DT_MET. */
  double dt_mod;

  /* ------------------------------------------------------------
     Meteo data parameters...
     ------------------------------------------------------------ */

  /*! Basename for meteo data. */
  char metbase[LEN];

  /*! Interval between meteorological input times [s] (default 3600). */
  double dt_met;

  /*! Input meteorological array layout (0=[lev, lat, lon], 1=[lon, lat, lev]); does not change the internal storage layout. */
  int met_convention;

  /*! Meteorological and particle horizontal coordinates (0=longitude/latitude [deg], default; 1=UTM x/y [m]). */
  int met_coord_type;

  /*! Reference latitude [deg] for UTM grid. */
  double met_utm_ref_lat;

  /*! Reference longitude [deg] for UTM grid. */
  double met_utm_ref_lon;

  /*! Vertical coordinate of input meteo data
     (0=plev, 1=mlev_p_file, 2=mlev_ab_file, 3=mlev_ab_full, 4=mlev_ab_half). */
  int met_vert_coord;

  /*! Convert surface geopotential to geopotential height (0=no, 1=yes). */
  int met_gp2z;

  /*! Type of meteo data files
     (0=netCDF, 1=binary, 2=pck, 3=ZFP, 4=ZSTD, 5=cms, 6=grib, 7=SZ3, 8=LZ4). */
  int met_type;

  /*! Read MPTRAC or CLaMS meteo data (0=MPTRAC, 1=CLaMS). */
  int met_clams;

  /*! Check netCDF scaling factors (0=no, 1=yes). */
  int met_nc_scale;

  /*! NetCDF DD input (0=local hyperslabs, 1=global 2-D slices via MPI). */
  int met_nc_read_mode;

  /*! netCDF meteo compression level (0=off, 1..9=zlib, -1..-22=Zstandard). */
  int met_nc_level;

  /*! Number of significant decimal digits for Granular BitRound quantization of netCDF meteorological fields (0=off). */
  int met_nc_quant;

  /*! ZSTD compression level (from -5 to 22, default=-3). */
  int met_zstd_level;

  /*! ZSTD number of worker threads (0=single-threaded, default=4). */
  int met_zstd_nworkers;

  /*! LZ4 acceleration factor (>=1, default=8). */
  int met_lz4_accel;

  /*! Apply an additional ZSTD compression step to PCK payloads (0=off, 1=on). */
  int met_pck_zstd;

  /*! ZFP fixed precision [bits], per METVAR field; positive precision excludes positive tolerance. */
  int met_zfp_prec[METVAR];

  /*! ZFP absolute error tolerance, per METVAR field; positive tolerance excludes positive precision. */
  double met_zfp_tol[METVAR];

  /*! SZ3 relative error setting, per METVAR field; positive precision gives error bound 2^(-precision). */
  int met_sz3_prec[METVAR];

  /*! SZ3 absolute error tolerance, per METVAR field; positive tolerance excludes positive precision. */
  double met_sz3_tol[METVAR];

  /*! Apply levelwise [0,1] scaling before lossy compression (0=off, 1=on). */
  int met_lossy_scale[METVAR];

  /*! Filename for per-level compression diagnostics ("-" disables output). */
  char met_comp_logfile[LEN];

  /*! cmultiscale batch size. */
  int met_cms_batch;

  /*! cmultiscale ZSTD compression (0=off, 1=on). */
  int met_cms_zstd;

  /*! cmultiscale number of cells of coarsest grid in x-direction. */
  int met_cms_nd0x;

  /*! cmultiscale number of cells of coarsest grid in y-direction. */
  int met_cms_nd0y;

  /*! cmultiscale maximum refinement level. */
  int met_cms_maxlev;

  /*! cmultiscale compression epsilon. */
  double met_cms_eps[METVAR];

  /*! X-axis subsampling stride in grid points (>=1). */
  int met_dx;

  /*! Y-axis subsampling stride in grid points (>=1). */
  int met_dy;

  /*! Pressure-axis subsampling stride in grid points (>=1). */
  int met_dp;

  /*! X-axis triangular smoothing half-width in grid points (1=no smoothing). */
  int met_sx;

  /*! Y-axis triangular smoothing half-width in grid points (1=no smoothing). */
  int met_sy;

  /*! Pressure-axis triangular smoothing half-width in grid points (1=no smoothing). */
  int met_sp;

  /*! FWHM of horizontal Gaussian used for detrending [km]; nonpositive disables detrending. */
  double met_detrend;

  /*! Number of target pressure levels (capacity EP); 0 requests no explicit target grid unless a predefined grid is selected. */
  int met_np;

  /*! Target pressure levels [hPa]. */
  double met_p[EP];

  /*! Predefined target pressure grid identifier (0 to 7); negative uses explicit MET_NP and MET_P settings. */
  int met_press_level_def;

  /*! Number of meteo data model levels. */
  int met_nlev;

  /*! Input hybrid A coefficients [Pa]. */
  double met_lev_hyam[EP];

  /*! Input hybrid B coefficients [1]. */
  double met_lev_hybm[EP];

  /*! X-axis geopotential-height smoothing width in grid points (0=off, negative=automatic). */
  int met_geopot_sx;

  /*! Y-axis geopotential-height smoothing width in grid points (0=off, negative=automatic). */
  int met_geopot_sy;

  /*! Try to read relative humidity (0=no, 1=yes). */
  int met_relhum;

  /*! Convective available potential energy data (0=file, 1=calculate). */
  int met_cape;

  /*! Planetary boundary layer data (0=file, 1=z2p, 2=Richardson, 3=theta). */
  int met_pbl;

  /*! Minimum depth of planetary boundary layer [km]. */
  double met_pbl_min;

  /*! Maximum depth of planetary boundary layer [km]. */
  double met_pbl_max;

  /*! Tropopause definition
     (0=none, 1=clim, 2=cold point, 3=WMO_1st, 4=WMO_2nd, 5=dynamical). */
  int met_tropo;

  /*! Dynamical tropopause potential vorticity threshold [PVU]. */
  double met_tropo_pv;

  /*! Dynamical tropopause potential temperature threshold [K]. */
  double met_tropo_theta;

  /*! Tropopause interpolation method (0=linear, 1=spline). */
  int met_tropo_spline;

  /*! Time step for sampling of meteo data along trajectories [s]. */
  double met_dt_out;

  /*! Preload meteo data into disk cache (0=no, 1=yes). */
  int met_cache;

  /*! Use MPI to share meteo (0=no, 1=yes). */
  int met_mpi_share;

  /* ------------------------------------------------------------
     Geophysical module parameters...
     ------------------------------------------------------------ */

  /*! Particle sorting interval [s]; nonpositive disables periodic sorting. */
  double sort_dt;

  /*! Isosurface mode (0=none, 1=pressure, 2=density, 3=theta, 4=balloon).
     Modes 1 to 3 require the iso_var quantity; mode 4 requires balloon data. */
  int isosurf;

  /*! Balloon position filename. */
  char balloon[LEN];

  /*! Advection scheme (1=Euler, 2=midpoint). */
  int advect;

  /*! Advection vertical coordinate (0=pressure on pressure levels, 1=zeta on native levels,
     2=pressure on native levels, 3=eta on native levels). Modes 1 and 3 require
     netCDF input and the respective parcel coordinate quantity; mode 3 requires MET_VERT_COORD=3. */
  int advect_vert_coord;

  /*! Random number generator (0=GSL, 1=Squares, default, 2=cuRAND with CURAND support). */
  int rng_type;

  /*! Diffusion switch (0=off, 1=on). */
  int diffusion;

  /*! PBL turbulence scheme (0=fixed diffusivity/mesoscale, 1=Hanna closure); Hanna excludes nonzero mesoscale fluctuation factors when diffusion is enabled. */
  int turb_pbl_scheme;

  /*! Maximum internal Hanna-PBL timestep [s] (default: 2 s). */
  double dt_pbl;

  /*! Horizontal turbulent diffusion coefficient (PBL) [m^2/s]. */
  double turb_dx_pbl;

  /*! Horizontal turbulent diffusion coefficient (troposphere) [m^2/s]. */
  double turb_dx_trop;

  /*! Horizontal turbulent diffusion coefficient (stratosphere) [m^2/s]. */
  double turb_dx_strat;

  /*! Vertical turbulent diffusion coefficient (PBL) [m^2/s]. */
  double turb_dz_pbl;

  /*! Vertical turbulent diffusion coefficient (troposphere) [m^2/s]. */
  double turb_dz_trop;

  /*! Vertical turbulent diffusion coefficient (stratosphere) [m^2/s]. */
  double turb_dz_strat;

  /*! Horizontal scaling factor for mesoscale wind fluctuations. */
  double turb_mesox;

  /*! Vertical scaling factor for mesoscale wind fluctuations. */
  double turb_mesoz;

  /*! Depth of turbulent PBL transition layer (fraction of PBL pressure thickness). */
  double turb_pbl_trans;

  /*! Vertical mixing in the PBL (0=off, 1=on). */
  int conv_mix_pbl;

  /*! Depth of PBL transition layer (fraction of PBL pressure thickness). */
  double conv_pbl_trans;

  /*! Minimum CAPE for convection [J/kg]; negative disables CAPE-triggered convection. */
  double conv_cape;

  /*! Maximum CIN for CAPE-triggered convection [J/kg]; nonpositive disables the CIN criterion. */
  double conv_cin;

  /*! Convection interval [s]; nonpositive runs at every model step, positive must align with DT_MOD when active. */
  double conv_dt;

  /*! Boundary conditions mass per particle [kg]. */
  double bound_mass;

  /*! Boundary conditions mass per particle trend [kg/s]. */
  double bound_mass_trend;

  /*! Boundary conditions volume mixing ratio [ppv]. */
  double bound_vmr;

  /*! Boundary conditions volume mixing ratio trend [ppv/s]. */
  double bound_vmr_trend;

  /*! Lower latitude (or UTM y coordinate) of boundary-condition region [deg or m]. */
  double bound_lat0;

  /*! Upper latitude (or UTM y coordinate) of boundary-condition region [deg or m]. */
  double bound_lat1;

  /*! Boundary conditions bottom pressure [hPa]. */
  double bound_p0;

  /*! Boundary conditions top pressure [hPa]. */
  double bound_p1;

  /*! Boundary conditions surface layer depth [hPa]. */
  double bound_dps;

  /*! Boundary conditions surface layer depth [km]. */
  double bound_dzs;

  /*! Boundary conditions surface layer zeta [K]. */
  double bound_zetas;

  /*! Boundary conditions planetary boundary layer (0=no, 1=yes). */
  int bound_pbl;

  /*! Species. */
  char species[LEN];

  /*! Molar mass [g/mol]. */
  double molmass;

  /*! Life time of particles in the troposphere [s]. */
  double tdec_trop;

  /*! Life time of particles in the stratosphere  [s]. */
  double tdec_strat;

  /*! Filename of photolysis rates climatology. */
  char clim_photo[LEN];

  /*! Filename of HNO3 climatology. */
  char clim_hno3_filename[LEN];

  /*! Filename of OH climatology. */
  char clim_oh_filename[LEN];

  /*! Filename of H2O2 climatology. */
  char clim_h2o2_filename[LEN];

  /*! Filename of HO2 climatology. */
  char clim_ho2_filename[LEN];

  /*! Filename of O(1D) climatology. */
  char clim_o1d_filename[LEN];

  /*! Filename of O3 climatology. */
  char clim_o3_filename[LEN];

  /*! Filename of CFC-10 time series. */
  char clim_ccl4_timeseries[LEN];

  /*! Filename of CFC-11 time series. */
  char clim_ccl3f_timeseries[LEN];

  /*! Filename of CFC-12 time series. */
  char clim_ccl2f2_timeseries[LEN];

  /*! Filename of N2O time series. */
  char clim_n2o_timeseries[LEN];

  /*! Filename of SF6 time series. */
  char clim_sf6_timeseries[LEN];

  /*! Time interval for mixing [s]. */
  double mixing_dt;

  /*! E-folding time for interparcel mixing in the troposphere [s]. */
  double mixing_tau_trop;

  /*! E-folding time for interparcel mixing in the stratosphere [s]. */
  double mixing_tau_strat;

  /*! Number of altitudes of mixing grid. */
  int mixing_nz;

  /*! Lower altitude of mixing grid [km]. */
  double mixing_z0;

  /*! Upper altitude of mixing grid [km]. */
  double mixing_z1;

  /*! Number of longitudes of mixing grid. */
  int mixing_nx;

  /*! Lower longitude of mixing grid [deg]. */
  double mixing_lon0;

  /*! Upper longitude of mixing grid [deg]. */
  double mixing_lon1;

  /*! Number of latitudes of mixing grid. */
  int mixing_ny;

  /*! Lower latitude of mixing grid [deg]. */
  double mixing_lat0;

  /*! Upper latitude of mixing grid [deg]. */
  double mixing_lat1;

  /*! Number of altitudes of chemistry grid. */
  int chemgrid_nz;

  /*! Lower altitude of chemistry grid [km]. */
  double chemgrid_z0;

  /*! Upper altitude of chemistry grid [km]. */
  double chemgrid_z1;

  /*! Number of longitudes of chemistry grid. */
  int chemgrid_nx;

  /*! Lower longitude of chemistry grid [deg]. */
  double chemgrid_lon0;

  /*! Upper longitude of chemistry grid [deg]. */
  double chemgrid_lon1;

  /*! Number of latitudes of chemistry grid. */
  int chemgrid_ny;

  /*! Lower latitude of chemistry grid [deg]. */
  double chemgrid_lat0;

  /*! Upper latitude of chemistry grid [deg]. */
  double chemgrid_lat1;

  /*! OH reaction type (0=off, 1=constant, 2=bimolecular, 3=termolecular). */
  int oh_chem_reaction;

  /*! Coefficients for OH reaction rate (A, E/R or k0, n, kinf, m). */
  double oh_chem[4];

  /*! Beta parameter for diurnal variability of OH. */
  double oh_chem_beta;

  /*! Reaction type for H2O2 chemistry (0=none, 1=SO2). */
  int h2o2_chem_reaction;

  /*! Switch for KPP chemistry module (0=off, 1=on). */
  int kpp_chem;

  /*! Time step for KPP chemistry [s]. */
  double dt_kpp;

  /*! Switch for first order tracer chemistry module (0=off, 1=on). */
  int tracer_chem;

  /*! RADIO_DECAY switch for airborne and deposited activity (0=off, 1=on, default: 0). */
  int radio_decay;

  /*! RADIO_DEPO switch for radionuclide deposition (0=off, 1=on, default: 0). */
  int radio_depo;

  /*! Positive coefficients for the column-condensate precipitation proxy. */
  double wet_depo_pre[2];

  /*! Coefficient A for wet deposition below cloud (exponential form). */
  double wet_depo_bc_a;

  /*! Coefficient B for wet deposition below cloud (exponential form). */
  double wet_depo_bc_b;

  /*! Coefficient A for wet deposition in cloud (exponential form). */
  double wet_depo_ic_a;

  /*! Coefficient B for wet deposition in cloud (exponential form). */
  double wet_depo_ic_b;

  /*! In-cloud Henry coefficients (reference solubility, temperature coefficient). */
  double wet_depo_ic_h[2];

  /*! Below-cloud Henry coefficients (reference solubility, temperature coefficient). */
  double wet_depo_bc_h[2];

  /*! pH value used to calculate effective Henry constant of SO2. */
  double wet_depo_so2_ph;

  /*! Coefficients for wet deposition in cloud: retention ratio. */
  double wet_depo_ic_ret_ratio;

  /*! Coefficients for wet deposition below cloud: retention ratio. */
  double wet_depo_bc_ret_ratio;

  /*! Dry deposition mode: 0=off, 1=prescribed velocity, 2=aerosol velocity. */
  int dry_depo_mode;

  /*! Geometric dry-deposition layer thickness above the surface [m]. */
  double dry_depo_dz;

  /*! Prescribed dry deposition velocity for mode 1 [m/s]. */
  double dry_depo_vdep;

  /*! H2O volume mixing ratio for PSC analysis. */
  double psc_h2o;

  /*! HNO3 volume mixing ratio for PSC analysis. */
  double psc_hno3;

  /* ------------------------------------------------------------
     Output parameters...
     ------------------------------------------------------------ */

  /*! DEPO_BASENAME for radioactive deposition files (default: disabled with "-"). */
  char depo_basename[LEN];

  /*! DEPO_DT_OUT time interval for radioactive deposition output [s] (default: 86400). */
  double depo_dt_out;

  /*! DEPO_TYPE of deposition files (0=ASCII, 1=netCDF, default: 0). */
  int depo_type;

  /*! Basename of atmospheric data files. */
  char atm_basename[LEN];

  /*! Gnuplot file for atmospheric data. */
  char atm_gpfile[LEN];

  /*! Time step for atmospheric data output [s]. */
  double atm_dt_out;

  /*! Time filter for atmospheric data output (0=none, 1=missval, 2=remove). */
  int atm_filter;

  /*! Particle index stride for atmospheric data files. */
  int atm_stride;

  /*! Type of atmospheric data files
     (0=ASCII, 1=binary, 2=netCDF, 3=CLaMS_traj, 4=CLaMS_pos). */
  int atm_type;

  /*! Type of atmospheric data files for output
     (-1=same as ATM_TYPE, 0=ASCII, 1=binary, 2=netCDF,
     3=CLaMS_traj, 4=CLaMS_pos). */
  int atm_type_out;

  /*! netCDF atmospheric compression level (0=off, 1..9=zlib, -1..-22=Zstandard). */
  int atm_nc_level;

  /*! Number of digits for quantization of netCDF atmospheric data files (0=off). */
  int atm_nc_quant[NQ];

  /*! Type of observation data files (0=ASCII, 1=netCDF). */
  int obs_type;

  /*! Basename of mass budget data file. */
  char budget_basename[LEN];

  /*! Time step for mass budget output [s]. */
  double budget_dt_out;

  /*! Basename of CSI data files. */
  char csi_basename[LEN];

  /*! Kernel data file for CSI output. */
  char csi_kernel[LEN];

  /*! Time step for CSI output [s]. */
  double csi_dt_out;

  /*! Observation data file for CSI analysis. */
  char csi_obsfile[LEN];

  /*! Minimum observation index to trigger detection. */
  double csi_obsmin;

  /*! Minimum column density to trigger detection [kg/m^2]. */
  double csi_modmin;

  /*! Number of altitudes of gridded CSI data. */
  int csi_nz;

  /*! Lower altitude of gridded CSI data [km]. */
  double csi_z0;

  /*! Upper altitude of gridded CSI data [km]. */
  double csi_z1;

  /*! Number of longitudes of gridded CSI data. */
  int csi_nx;

  /*! Lower longitude of gridded CSI data [deg]. */
  double csi_lon0;

  /*! Upper longitude of gridded CSI data [deg]. */
  double csi_lon1;

  /*! Number of latitudes of gridded CSI data. */
  int csi_ny;

  /*! Lower latitude of gridded CSI data [deg]. */
  double csi_lat0;

  /*! Upper latitude of gridded CSI data [deg]. */
  double csi_lat1;

  /*! Number of ensembles. */
  int nens;

  /*! Basename of ensemble data file. */
  char ens_basename[LEN];

  /*! Time step for ensemble output [s]. */
  double ens_dt_out;

  /*! Basename of grid data files. */
  char grid_basename[LEN];

  /*! Kernel data file for grid output. */
  char grid_kernel[LEN];

  /*! Gnuplot file for gridded data. */
  char grid_gpfile[LEN];

  /*! Time step for gridded data output [s]. */
  double grid_dt_out;

  /*! Sparse output in grid data files (0=no, 1=yes). */
  int grid_sparse;

  /*! netCDF grid compression level (0=off, 1..9=zlib, -1..-22=Zstandard). */
  int grid_nc_level;

  /*! Number of digits for quantization of netCDF grid data files (0=off). */
  int grid_nc_quant[NQ];

  /*! Include standard deviations in grid output (0=no, 1=yes). */
  int grid_stddev;

  /*! Number of altitudes of gridded data. */
  int grid_nz;

  /*! Lower altitude of gridded data [km]. */
  double grid_z0;

  /*! Upper altitude of gridded data [km]. */
  double grid_z1;

  /*! Number of longitudes of gridded data. */
  int grid_nx;

  /*! Lower longitude of gridded data [deg]. */
  double grid_lon0;

  /*! Upper longitude of gridded data [deg]. */
  double grid_lon1;

  /*! Number of latitudes of gridded data. */
  int grid_ny;

  /*! Lower latitude of gridded data [deg]. */
  double grid_lat0;

  /*! Upper latitude of gridded data [deg]. */
  double grid_lat1;

  /*! Type of grid data files (0=ASCII, 1=netCDF). */
  int grid_type;

  /*! Basename for profile output file. */
  char prof_basename[LEN];

  /*! Observation data file for profile output. */
  char prof_obsfile[LEN];

  /*! Number of altitudes of gridded profile data. */
  int prof_nz;

  /*! Lower altitude of gridded profile data [km]. */
  double prof_z0;

  /*! Upper altitude of gridded profile data [km]. */
  double prof_z1;

  /*! Number of longitudes of gridded profile data. */
  int prof_nx;

  /*! Lower longitude of gridded profile data [deg]. */
  double prof_lon0;

  /*! Upper longitude of gridded profile data [deg]. */
  double prof_lon1;

  /*! Number of latitudes of gridded profile data. */
  int prof_ny;

  /*! Lower latitude of gridded profile data [deg]. */
  double prof_lat0;

  /*! Upper latitude of gridded profile data [deg]. */
  double prof_lat1;

  /*! Basename of sample data file. */
  char sample_basename[LEN];

  /*! Kernel data file for sample output. */
  char sample_kernel[LEN];

  /*! Observation data file for sample output. */
  char sample_obsfile[LEN];

  /*! Horizontal radius for sample output [km]. */
  double sample_dx;

  /*! Layer depth for sample output [km]. */
  double sample_dz;

  /*! Basename of station data file. */
  char stat_basename[LEN];

  /*! Longitude of station [deg]. */
  double stat_lon;

  /*! Latitude of station [deg]. */
  double stat_lat;

  /*! Search radius around station [km]. */
  double stat_r;

  /*! Start time for station output [s]. */
  double stat_t0;

  /*! Stop time for station output [s]. */
  double stat_t1;

  /*! Basename of VTK data files. */
  char vtk_basename[LEN];

  /*! Time step for VTK data output [s]. */
  double vtk_dt_out;

  /*! Particle index stride for VTK data. */
  int vtk_stride;

  /*! Vertical scaling factor for VTK data. */
  double vtk_scale;

  /*! Vertical offset for VTK data [km]. */
  double vtk_offset;

  /*! Spherical projection for VTK data (0=no, 1=yes). */
  int vtk_sphere;

  /* ------------------------------------------------------------
     Domain decomposition...
     ------------------------------------------------------------ */

  /*! Domain decomposition (0=no, 1=yes). Only implemented by the trac tool.
     Defaults to 1 if the executable has been started with more than one MPI
     task, otherwise it defaults to 0. If enabled, the number of tasks has to
     be identical to the number of subdomains. */
  int dd;

  /*! Domain decomposition zonal subdomain number (defaults to 2 if domain
     decomposition is used, otherwise 1). */
  int dd_subdomains_zonal;

  /*! Domain decomposition meridional subdomain number (defaults to 2 if domain
     decomposition is used, otherwise 1). */
  int dd_subdomains_meridional;

  /*! Domain decomposition halo size in grid points. Must be non-negative and
     fit within the global grid and local EX/EY array capacities. */
  int dd_halos_size;

  /*! Sorting interval for compactification in DD_EXCHANGE_MODE=0 [s]. */
  double dd_sort_dt;

  /*! Particle exchange: 0=sort/push (default), 1=direct pack/compact. */
  int dd_exchange_mode;

  /*! Whether the executable implements the domain decomposition. This flag is
     set by the trac tool; all other tools of MPTRAC always work on the full
     meteorological grid and must not be used with domain decomposition. */
  int dd_supported;

} ctl_t;

/**
 * @brief Air parcel data.
 * 
 * This structure contains information related to air parcel data,
 * including the number of air parcels, their respective times,
 * pressures, longitudes, latitudes, and various user-defined
 * attributes. Arrays use structure-of-arrays storage with fixed capacity
 * NP; only indices below np and quantity indices below ctl_t::nq
 * are active.
  * @ingroup mptrac_model
 */
typedef struct {

  /*! Number of active air parcels (capacity NP, per rank with DD). */
  int np;

  /*! Parcel times [s since 2000-01-01 UTC]. */
  double time[NP];

  /*! Pressure [hPa]. */
  double p[NP];

  /*! Longitude [deg] or UTM x coordinate [m]. */
  double lon[NP];

  /*! Latitude [deg] or UTM y coordinate [m]. */
  double lat[NP];

  /*! Quantity values in the units specified by ctl_t::qnt_unit. */
  double q[NQ][NP];

} atm_t;

/**
 * @brief Particle data.
 * 
 * This structure contains information related to a single air parcel,
 * including time, pressure, position, quantities, and the turbulent
 * velocity state and individual time step needed when the particle migrates
 * between MPI ranks.
  * @ingroup mptrac_parallel
 */
typedef struct {

  /*! Time [s since 2000-01-01 UTC]. */
  double time;

  /*! Pressure [hPa]. */
  double p;

  /*! Longitude [deg] or UTM x coordinate [m]. */
  double lon;

  /*! Latitude [deg] or UTM y coordinate [m]. */
  double lat;

  /*! Signed individual timestep [s]; zero for an inactive parcel. */
  double dt;

  /*! Quantity values in the units specified by ctl_t::qnt_unit. */
  double q[NQ];

  /*! Correlated velocity perturbations: horizontal [m/s], vertical [hPa/s] for mesoscale diffusion or [m/s] for Hanna PBL. */
  float uvwp[3];

  /*! Isosurface reference state: 0 unset, 1 active, 2 saved before a met-file boundary. */
  uint8_t iso_init;

} particle_t;

/**
 * @brief Cache data structure.
 * 
 * This structure contains shared balloon data and runtime particle state.
 * Particle-indexed state follows the ordering of atm_t, including during
 * sorting and MPI migration. The random-number array is scratch storage.
  * @ingroup mptrac_model
 */
typedef struct {

  /*! Shared balloon pressure time series [hPa] for ISOSURF=4. */
  double iso_ps[NP];

  /*! Shared balloon times [s since 2000-01-01 UTC] for ISOSURF=4. */
  double iso_ts[NP];

  /*! Isosurface balloon number of data points. */
  int iso_n;

  /*! Per-particle reference state for ISOSURF=2 or 3 (0 unset, 1 active, 2 saved). */
  uint8_t iso_init[NP];

  /*! Wind perturbations: horizontal [m/s], vertical [hPa/s] for mesoscale diffusion or [m/s] for Hanna PBL. */
  float uvwp[NP][3];

  /*! Random-number scratch buffer; extra element permits paired generation for odd sample counts. */
  double rs[3 * NP + 1];

  /*! Signed parcel timesteps [s]; zero skips inactive parcels. */
  double dt[NP];

} cache_t;

/**
 * @brief Ground inventories of deposited radionuclides.
 *
 * The arrays contain cumulative activities in units of Bq per grid cell.
 * With RADIO_DECAY enabled, values are internally referenced to the
 * simulation start time so that output can be decayed to its valid time.
 * With RADIO_DECAY disabled, values are accumulated without decay. Only
 * the active part of each array, as defined by GRID_NX and GRID_NY, is
 * used. Ground inventories are not stored in atmospheric restart files
 * and therefore start from zero when a simulation is restarted.
  * @ingroup mptrac_chemistry
 */
typedef struct {

  /*! Deposited Pb-210 activity [Bq]. */
  double Apb210[EX * EY];

  /*! Deposited Be-7 activity [Bq]. */
  double Abe7[EX * EY];

  /*! Deposited Cs-137 activity [Bq]. */
  double Acs137[EX * EY];

  /*! Deposited I-131 activity [Bq]. */
  double Ai131[EX * EY];

} depo_t;

/**
 * @brief Climatological data in the form of photolysis rates.
 * 
 * This structure contains climatological data related to photolysis
 * rates at various pressure levels, solar zenith angles, and total
 * ozone columns. Rate arrays are indexed [pressure][solar zenith angle][ozone column];
 * np, nsza and no3c give active extents, not allocated capacities.
  * @ingroup mptrac_climatology
 */
typedef struct {

  /*! Number of pressure levels. */
  int np;

  /*! Number of solar zenith angles. */
  int nsza;

  /*! Number of total ozone columns. */
  int no3c;

  /*! Pressure [hPa]. */
  double p[CP];

  /*! Solar zenith angle [rad]. */
  double sza[CSZA];

  /*! Total column ozone [DU]. */
  double o3c[CO3];

  /*! N2O photolysis rate [1/s]. */
  double n2o[CP][CSZA][CO3];

  /*! CCl4 photolysis rate [1/s]. */
  double ccl4[CP][CSZA][CO3];

  /*! CCl3F photolysis rate [1/s]. */
  double ccl3f[CP][CSZA][CO3];

  /*! CCl2F2 photolysis rate [1/s]. */
  double ccl2f2[CP][CSZA][CO3];

  /*! O2 photolysis rate [1/s]. */
  double o2[CP][CSZA][CO3];

  /*! O3 photolysis rate (O3 + hv = O1d + O2) [1/s]. */
  double o3_1[CP][CSZA][CO3];

  /*! O3 photolysis rate (O3 + hv = O3p + O2) [1/s]. */
  double o3_2[CP][CSZA][CO3];

  /*! H2O2 photolysis rate [1/s]. */
  double h2o2[CP][CSZA][CO3];

  /*! H2O photolysis rate [1/s]. */
  double h2o[CP][CSZA][CO3];

} clim_photo_t;

/**
 * @brief Climatological data in the form of time series.
 * 
 * This structure contains climatological data in the form of time
 * series, representing the evolution of volume mixing ratio over
 * time.
  * @ingroup mptrac_climatology
 */
typedef struct {

  /*! Number of timesteps. */
  int ntime;

  /*! Ascending time axis [(decimal year - 2000) * 365.25 * 86400 s]. */
  double time[CTS];

  /*! Volume mixing ratio [ppv]. */
  double vmr[CTS];

} clim_ts_t;

/**
 * @brief Climatological data in the form of zonal means.
 * 
 * This structure contains climatological data organized as zonal
 * means, representing the distribution of volume mixing ratio over
 * latitudes and pressure levels across multiple timesteps.
  * @ingroup mptrac_climatology
 */
typedef struct {

  /*! Number of timesteps. */
  int ntime;

  /*! Number of latitudes. */
  int nlat;

  /*! Number of pressure levels. */
  int np;

  /*! Climatological time axis [s within a 365.25-day year]. */
  double time[CT];

  /*! Geographic latitude [deg]. */
  double lat[CY];

  /*! Pressure [hPa]. */
  double p[CP];

  /*! Volume mixing ratio [ppv]. */
  double vmr[CT][CP][CY];

} clim_zm_t;

/**
 * @brief Climatological data.
 * 
 * This structure represents climatological data containing various
 * atmospheric parameters organized in different formats such as zonal
 * means, time series, photolysis rates, and tropopause data.
  * @ingroup mptrac_climatology
 */
typedef struct {

  /*! Number of tropopause timesteps. */
  int tropo_ntime;

  /*! Number of tropopause latitudes. */
  int tropo_nlat;

  /*! Tropopause climatology time axis [s within a 365.25-day year]. */
  double tropo_time[12];

  /*! Tropopause latitudes [deg]. */
  double tropo_lat[73];

  /*! Tropopause pressure values [hPa]. */
  double tropo[12][73];

  /*! Photolysis rates. */
  clim_photo_t photo;

  /*! HNO3 zonal means. */
  clim_zm_t hno3;

  /*! OH zonal means. */
  clim_zm_t oh;

  /*! H2O2 zonal means. */
  clim_zm_t h2o2;

  /*! HO2 zonal means. */
  clim_zm_t ho2;

  /*! O(1D) zonal means. */
  clim_zm_t o1d;

  /*! CFC-10 time series. */
  clim_ts_t ccl4;

  /*! CFC-11 time series. */
  clim_ts_t ccl3f;

  /*! CFC-12 time series. */
  clim_ts_t ccl2f2;

  /*! N2O time series. */
  clim_ts_t n2o;

  /*! SF6 time series. */
  clim_ts_t sf6;

} clim_t;

/*!
 * @brief Meteo data structure.
 *
 * This structure holds meteorological data such as time, dimensions,
 * coordinates, surface properties, atmospheric profiles, and derived
 * variables of a given meteorological model. Internally, 2-D fields are
 * indexed [x][y] and 3-D fields [x][y][level], with fixed capacities
 * EX, EY and EP. nx, ny, np and npl describe the active extents.
 * With DD, the horizontal extents include local halos. Pressure levels
 * are strictly descending; native-level fields use npl rather than np.
  * @ingroup mptrac_meteorology
 */
typedef struct {

  /*! Time [s since 2000-01-01 UTC]. */
  double time;

  /*! Grid type: 0=lat/lon [deg], 1=UTM [m]. */
  int coord_type;

  /*! Number of active x coordinates (capacity EX). */
  int nx;

  /*! Number of active y coordinates (capacity EY). */
  int ny;

  /*! Number of pressure levels. */
  int np;

  /*! Number of model levels. */
  int npl;

  /*! Longitude [deg] or UTM x [m], strictly ascending. */
  double lon[EX];

  /*! Latitude [deg] or UTM y [m]. */
  double lat[EY];

  /*! Pressure levels [hPa]. */
  double p[EP];

  /*! Model hybrid levels. */
  double hybrid[EP];

  /*! Model level a coefficients [Pa]. */
  double hyam[EP];

  /*! Model level B coefficients [1]. */
  double hybm[EP];

  /*! Model level eta values [1], computed from A/(100*P0) + B. */
  double eta[EP];

  /*! Surface pressure [hPa]. */
  float ps[EX][EY];

  /*! Surface temperature [K]. */
  float ts[EX][EY];

  /*! Surface geopotential height [km]. */
  float zs[EX][EY];

  /*! Surface zonal wind [m/s]. */
  float us[EX][EY];

  /*! Surface meridional wind [m/s]. */
  float vs[EX][EY];

  /*! Eastward turbulent surface stress [N/m^2]. */
  float ess[EX][EY];

  /*! Northward turbulent surface stress [N/m^2]. */
  float nss[EX][EY];

  /*! Surface sensible heat flux [W/m^2]. */
  float shf[EX][EY];

  /*! Land-sea mask [1]. */
  float lsm[EX][EY];

  /*! Sea surface temperature [K]. */
  float sst[EX][EY];

  /*! Pressure at the planetary boundary layer top [hPa]. */
  float pbl[EX][EY];

  /*! Tropopause pressure [hPa]. */
  float pt[EX][EY];

  /*! Tropopause temperature [K]. */
  float tt[EX][EY];

  /*! Tropopause geopotential height [km]. */
  float zt[EX][EY];

  /*! Tropopause water vapor volume mixing ratio [ppv]. */
  float h2ot[EX][EY];

  /*! Cloud top pressure [hPa]. */
  float pct[EX][EY];

  /*! Cloud bottom pressure [hPa]. */
  float pcb[EX][EY];

  /*! Total column cloud water [kg/m^2]. */
  float cl[EX][EY];

  /*! Pressure at lifted condensation level (LCL) [hPa]. */
  float plcl[EX][EY];

  /*! Pressure at level of free convection (LFC) [hPa]. */
  float plfc[EX][EY];

  /*! Pressure at equilibrium level (EL) [hPa]. */
  float pel[EX][EY];

  /*! Convective available potential energy [J/kg]. */
  float cape[EX][EY];

  /*! Convective inhibition [J/kg]. */
  float cin[EX][EY];

  /*! Total column ozone [DU]. */
  float o3c[EX][EY];

  /*! Geopotential height [km]. */
  float z[EX][EY][EP];

  /*! Temperature [K]. */
  float t[EX][EY][EP];

  /*! Zonal wind [m/s]. */
  float u[EX][EY][EP];

  /*! Meridional wind [m/s]. */
  float v[EX][EY][EP];

  /*! Vertical velocity [hPa/s]. */
  float w[EX][EY][EP];

  /*! Potential vorticity [PVU]. */
  float pv[EX][EY][EP];

  /*! Water vapor volume mixing ratio [1]. */
  float h2o[EX][EY][EP];

  /*! Ozone volume mixing ratio [1]. */
  float o3[EX][EY][EP];

  /*! Cloud liquid water content [kg/kg]. */
  float lwc[EX][EY][EP];

  /*! Cloud rain water content [kg/kg]. */
  float rwc[EX][EY][EP];

  /*! Cloud ice water content [kg/kg]. */
  float iwc[EX][EY][EP];

  /*! Cloud snow water content [kg/kg]. */
  float swc[EX][EY][EP];

  /*! Cloud cover [1]. */
  float cc[EX][EY][EP];

  /*! Pressure on model levels [hPa]. */
  float pl[EX][EY][EP];

  /*! Zonal wind on model levels [m/s]. */
  float ul[EX][EY][EP];

  /*! Meridional wind on model levels [m/s]. */
  float vl[EX][EY][EP];

  /*! Vertical velocity on model levels [hPa/s]. */
  float wl[EX][EY][EP];

  /*! Native-level vertical coordinate: zeta [K] or eta [1] when eta is used or diagnosed. */
  float zetal[EX][EY][EP];

  /*! Native-level coordinate tendency: zeta [K/s] or eta [1/s], according to ADVECT_VERT_COORD. */
  float zeta_dotl[EX][EY][EP];

} met_t;

/*!
 * @brief Domain decomposition data structure.
 *
 * This structure holds global grid coordinates, local netCDF hyperslab
 * descriptors and MPI particle-exchange state. Global coordinate capacities
 * are DD_EX_GLOB and DD_EY_GLOB; local fields reside in met_t.
  * @ingroup mptrac_parallel
 */
typedef struct {

  /* ------------------------------------------------------------
     Global grid...
     ------------------------------------------------------------ */

  /*! Number of global longitudes. */
  int nx_glob;

  /*! Number of global latitudes. */
  int ny_glob;

  /*! Longitudes of the global grid [deg]. */
  double lon_glob[DD_EX_GLOB];

  /*! Latitudes of the global grid [deg]. */
  double lat_glob[DD_EY_GLOB];

  /* ------------------------------------------------------------
     Subdomains...
     ------------------------------------------------------------ */

  /*! Start indices of the local subdomain hyperslab (including inner halos). */
  size_t subdomain_start[4];

  /*! Extent of the local subdomain hyperslab (including inner halos). */
  size_t subdomain_count[4];

  /*! Start indices of the periodic boundary halo hyperslab. */
  size_t halo_bnd_start[4];

  /*! Extent of the periodic boundary halo hyperslab. */
  size_t halo_bnd_count[4];

  /*! Offset of the periodic halo block at the beginning of the local x-array. */
  int halo_offset_start;

  /*! Offset of the periodic halo block at the end of the local x-array. */
  int halo_offset_end;

  /* ------------------------------------------------------------
     Helpers...
     ------------------------------------------------------------ */

#ifdef DD

  /*! MPI datatype for particle exchange. */
  MPI_Datatype MPI_Particle;

  /*! Auxiliary array for sorting. */
  double sort_key[NP];

  /*! Auxiliary permutation array for sorting. */
  int perm[NP];

  /*! Auxiliary temporary array for sorting. */
  double tmp[NP];

  /*! Host-only geometry for global NetCDF slice redistribution (eight entries per rank). */
  unsigned long long *met_nc_geometry;

  /*! Host-only global horizontal slice, allocated lazily on reader ranks. */
  float *met_nc_global;

  /*! Host-only buffer for the largest packed DD window. */
  float *met_nc_packed;

  /*! Host-only local horizontal slice. */
  float *met_nc_local;

  /*! Cached MPI rank for global NetCDF slice redistribution. */
  int met_nc_rank;

  /*! Cached MPI size for global NetCDF slice redistribution. */
  int met_nc_size;

#endif

} dd_t;

/* ------------------------------------------------------------
   Functions...
   ------------------------------------------------------------ */

/**
 * @brief Broadcast a large byte buffer from rank zero in MPI_COMM_WORLD.
 *
 * Broadcasts the byte count first, then transfers the buffer in chunks of
 * at most INT_MAX bytes to stay within the MPI integer count limit.
 * All ranks must call the routine and provide buffers large enough for
 * the byte count supplied by rank zero. Requires an initialized MPI environment.
 *
 * @param[in,out] data Source buffer on rank zero, destination buffer on other ranks.
 * @param[in] N Number of bytes on rank zero; overwritten locally on other ranks.
 *
 * @author Lars Hoffmann
  * @ingroup mptrac_parallel
 */
void broadcast_large_data(
  void *data,
  size_t N);

/**
 * @brief Converts Cartesian coordinates to geographic coordinates.
 *
 * This function converts a point from Cartesian coordinates (x, y, z)
 * to geographic coordinates (longitude, latitude, and altitude).  It
 * uses the spherical Earth approximation for the conversion.
 *
 * @param x Pointer to an array containing the Cartesian coordinates (x, y, z) in kilometers.
 * @param z Pointer to a double where the computed altitude (above the reference sphere) will be stored, in kilometers.
 * @param lon Pointer to a double where the computed longitude (in degrees) will be stored.
 * @param lat Pointer to a double where the computed latitude (in degrees) will be stored.
 *
 * @author Lars Hoffmann
  * @ingroup mptrac_utilities
 */
void cart2geo(
  const double *x,
  double *z,
  double *lon,
  double *lat);

/**
 * @brief Calculates the hydroxyl radical (OH) concentration from climatology data, 
 *        with an optional diurnal correction based on solar zenith angle.
 *
 * This function retrieves OH data from a given climatology and
 * applies a diurnal correction if the correction factor
 * (oh_chem_beta) is greater than zero. The diurnal correction
 * accounts for the variation in OH concentration due to changes in
 * the solar zenith angle. The cosine is bounded below by the cosine of 85 degrees.
 * For UTM grids, the configured geographic reference coordinates are used.
 *
 * @param ctl  Pointer to the control structure containing configuration parameters.
 * @param clim Pointer to the climatology structure containing OH data.
 * @param t    Time [s since 2000-01-01 00:00 UTC].
 * @param lon  Longitude [deg] for geographic grids.
 * @param lat  Latitude [deg] for geographic grids.
 * @param p    Pressure [hPa].
 * @return     The OH concentration at the specified time, location, and pressure,
 *             possibly adjusted by a diurnal correction.
 *
 * @author Lars Hoffmann
 * @author Mingzhao Liu
  * @ingroup mptrac_climatology
 */
double clim_oh(
  const ctl_t * ctl,
  const clim_t * clim,
  const double t,
  const double lon,
  const double lat,
  const double p);

/**
 * @brief Applies a diurnal correction to the hydroxyl radical (OH) concentration 
 *        in climatology data.
 *
 * This function iterates over the climatology data points for OH
 * concentration and integrates the day/night correction factor over
 * longitude. The correction factor is based on the solar zenith
 * angle, and it adjusts the OH data to account for diurnal
 * variations. Each climatological value is divided by the mean correction
 * factor evaluated at 1-degree longitude intervals, preserving the zonal
 * mean when clim_oh() applies the local correction. A nonpositive or
 * nonfinite normalization factor causes a fatal error.
 *
 * @param ctl  Pointer to the control structure containing configuration parameters,
 *             including the correction factor (oh_chem_beta).
 * @param clim Pointer to the climatology structure containing OH data that will be
 *             corrected.
 *
 * @author Lars Hoffmann
 * @author Mingzhao Liu
  * @ingroup mptrac_climatology
 */
void clim_oh_diurnal_correction(
  const ctl_t * ctl,
  clim_t * clim);

/**
 * @brief Calculates the photolysis rate for a given set of atmospheric conditions.
 *
 * This function computes the photolysis rate based on provided
 * climatology data and input parameters such as pressure, solar
 * zenith angle (SZA), and ozone column. It ensures that the input
 * parameters are within the valid range of the climatology data and
 * interpolates the photolysis rate accordingly.
 *
 * @param rate 3D array containing the photolysis rates for different combinations 
 *             of pressure, SZA, and ozone column.
 * @param photo Pointer to the climatology data structure containing arrays of valid 
 *              pressure levels, SZAs, and ozone columns.
 * @param p    Pressure [hPa].
 * @param sza  Solar zenith angle [rad].
 * @param o3c  Total ozone column [DU].
 * @return     The interpolated photolysis rate [1/s]. If the 
 *             calculated rate is negative, it returns 0.0.
 *
 * This function performs the following steps:
 * 1. Checks and adjusts the input parameters (pressure, SZA, and ozone column) to 
 *    ensure they are within the valid range.
 * 2. Determines the appropriate indices in the climatology data for interpolation.
 * 3. Performs trilinear interpolation to calculate the photolysis rate based on 
 *    the input parameters.
 *
 * @author Lars Hoffmann
 * @author Mingzhao Liu
  * @ingroup mptrac_climatology
 */
double clim_photo(
  const double rate[CP][CSZA][CO3],
  const clim_photo_t * photo,
  const double p,
  const double sza,
  const double o3c);

/**
 * @brief Calculates the tropopause pressure based on climatological data.
 *
 * This function computes the tropopause pressure using climatological
 * data for different times and latitudes. It interpolates the
 * tropopause pressure based on the input time and latitude
 * parameters.
 *
 * @param clim Pointer to the climatology structure containing tropopause 
 *             pressure data.
 * @param t    Time for which the tropopause pressure is to be calculated, 
 *             in seconds since 2000-01-01 00:00 UTC.
 * @param lat  Latitude [deg].
 * @return     The interpolated tropopause pressure [hPa] for the specified time 
 *             and latitude.
 *
 * This function performs the following steps:
 * 1. Reduces time modulo a 365.25-day climatological year.
 * 2. Determines the appropriate indices in the climatology data for 
 *    interpolation based on time and latitude.
 * 3. Interpolates the tropopause pressure using linear interpolation 
 *    based on latitude and time.
 *
 * @author Lars Hoffmann
  * @ingroup mptrac_climatology
 */
double clim_tropo(
  const clim_t * clim,
  const double t,
  const double lat);

/**
 * @brief Initializes the tropopause data in the climatology structure.
 *
 * This function initializes the tropopause data in the climatology
 * structure.  It sets the time steps, latitudes, and tropopause
 * pressure values based on predefined arrays.
 *
 * @param clim Pointer to the climatology structure to be initialized.
 *
 * This function performs the following steps:
 * 1. Sets the number of time steps and initializes the time array.
 * 2. Sets the number of latitudes and initializes the latitude array.
 * 3. Initializes the tropopause pressure values based on predefined arrays.
 * 4. Computes the range of tropopause pressure values.
 * 5. Logs information about the initialization process.
 *
 * @author Lars Hoffmann
  * @ingroup mptrac_climatology
 */
void clim_tropo_init(
  clim_t * clim);

/**
 * @brief Interpolates a time series of climatological variables.
 *
 * This function interpolates a time series of climatological
 * variables based on the input time and the provided data points.
 *
 * @param ts Pointer to the time series structure containing data points.
 * @param t Time [s since 2000-01-01 00:00 UTC].
 * @return Interpolated value of the climatological variable at the given time.
 *
 * This function performs linear interpolation between the closest data points
 * to the input time `t`. If `t` is outside the range of the provided time
 * series, the value at the nearest boundary is returned.
 *
 * @author Lars Hoffmann
  * @ingroup mptrac_climatology
 */
double clim_ts(
  const clim_ts_t * ts,
  const double t);

/**
 * @brief Interpolates monthly mean zonal mean climatological variables.
 *
 * This function interpolates climatological variables based on
 * pressure, latitude, and time. The climatological data is provided
 * in the form of monthly mean zonal mean values.
 *
 * @param zm Pointer to the climatological zonal mean structure containing data points.
 * @param t Time at which to interpolate the climatological variable (in seconds since 2000-01-01 00:00 UTC).
 * @param lat Latitude at which to interpolate the climatological variable (in degrees).
 * @param p Pressure at which to interpolate the climatological variable (in hPa).
 * @return Interpolated value of the climatological variable at the given pressure, latitude, and time.
 *
 * This function performs trilinear interpolation between the nearest
 * data points in time, latitude and pressure. Time is reduced modulo
 * a 365.25-day climatological year. Pressure and latitude are clamped
 * to the input grid bounds. Negative interpolated values are set to zero.
 *
 * @author Lars Hoffmann
  * @ingroup mptrac_climatology
 */
double clim_zm(
  const clim_zm_t * zm,
  const double t,
  const double lat,
  const double p);

/**
 * @brief Write one row of per-level compression diagnostics.
 *
 * This helper computes the error statistics for one level (from @p org and
 * @p cmp) and writes one ASCII table row to @p out. If @p rho is @c NAN, the
 * correlation coefficient is derived from @p org and @p cmp using GSL.
 *
 * @param[in,out] out       Output stream.
 * @param[in]     codec     Compression codec name.
 * @param[in]     varname   Variable name.
 * @param[in]     lev       Level index.
 * @param[in]     plev      Pressure level in hPa.
 * @param[in]     ratio     Compression ratio.
 * @param[in]     bpv       Bits per value.
 * @param[in]     t_comp    Compression time in seconds.
 * @param[in]     t_decomp  Decompression time in seconds.
 * @param[in]     n         Number of data values in the level slice.
 * @param[in]     nbytes    Byte count used for throughput reporting.
 * @param[in]     org       Original level data.
 * @param[in]     cmp       Reconstructed level data.
 *
 * @author Lars Hoffmann
  * @ingroup mptrac_io
 */
void compress_log_level(
  FILE * out,
  const char *codec,
  const char *varname,
  const size_t lev,
  const double plev,
  const double ratio,
  const double bpv,
  const double t_comp,
  const double t_decomp,
  const size_t n,
  const size_t nbytes,
  const float *org,
  const float *cmp);

/**
 * @brief Write per-level compression diagnostics for a full 3-D field.
 *
 * This helper extracts each vertical level from the original and reconstructed
 * 3-D fields and forwards the diagnostics to ::compress_log_level().
 *
 * @param[in,out] out       Output stream, or @c NULL to disable logging.
 * @param[in]     codec     Compression codec name.
 * @param[in]     varname   Variable name.
 * @param[in]     met       Meteorological meta-data with pressure levels.
 * @param[in]     org_all   Original 3-D field in horizontal-major order.
 * @param[in]     cmp_all   Reconstructed 3-D field in horizontal-major order.
 * @param[in]     nxy       Number of horizontal points per level.
 * @param[in]     nz        Number of vertical levels.
 * @param[in]     ratio     Compression ratio.
 * @param[in]     bpv       Bits per value.
 * @param[in]     t_comp    Compression time in seconds.
 * @param[in]     t_decomp  Decompression time in seconds.
 * @param[in]     nbytes    Byte count used for throughput reporting.
 *
 * @author Lars Hoffmann
  * @ingroup mptrac_io
 */
void compress_log_levels_3d(
  FILE * out,
  const char *codec,
  const char *varname,
  const met_t * met,
  const float *org_all,
  const float *cmp_all,
  const size_t nxy,
  const size_t nz,
  const double ratio,
  const double bpv,
  const double t_comp,
  const double t_decomp,
  const size_t nbytes);

/**
 * @brief Compresses or decompresses a 3-D meteorological field using cmultiscale.
 *
 * This routine compresses or decompresses a meteorological field described
 * by the metadata in @p met. Compression thresholds are selected from
 * @p ctl based on @p varname.
 *
 * @param[in] ctl Control/settings structure providing CMS parameters.
 * @param[in] met Meteorological metadata describing the field layout.
 * @param[in] varname Variable name used for selecting the CMS epsilon threshold.
 * @param[in,out] array Field data buffer (decompress: output, compress: input).
 * @param[in] decompress Non-zero to decompress; zero to compress.
 * @param[in,out] level_log Optional output stream for per-level compression diagnostics, or @c NULL to disable.
 * @param[in,out] inout Binary stream used for CMS I/O (decompress: read, compress: write).
 *
 * @author Lars Hoffmann
  * @ingroup mptrac_io
 */
void compress_cms(
  const ctl_t * ctl,
  const met_t * met,
  const char *varname,
  float *array,
  const int decompress,
  FILE * level_log,
  FILE * inout);

/**
 * @brief Scales each vertical level of a 3-D field independently to the interval [0,1].
 *
 * The routine computes per-level offsets and scales from the minimum and maximum values
 * of each vertical slice and transforms the field in place. Constant or nearly constant
 * levels are mapped to zero and can be reconstructed exactly with the stored offsets.
 *
 * @param[in,out] array Field values stored in horizontal-major order.
 * @param[in]     nxy   Number of horizontal points per level.
 * @param[in]     nz    Number of vertical levels.
 * @param[out]    off   Per-level offsets (minimum values).
 * @param[out]    scl   Per-level scales (ranges).
 *
 * @author Lars Hoffmann
  * @ingroup mptrac_io
 */
void compress_scale_to_unit(
  float *array,
  const size_t nxy,
  const size_t nz,
  double *off,
  double *scl);

/**
 * @brief Restores a levelwise [0,1]-scaled 3-D field to physical units.
 *
 * This routine applies the inverse transformation of ::compress_scale_to_unit() using
 * the supplied per-level offsets and scales. Constant levels are restored directly from
 * their offsets.
 *
 * @param[in,out] array Field values stored in horizontal-major order.
 * @param[in]     nxy   Number of horizontal points per level.
 * @param[in]     nz    Number of vertical levels.
 * @param[in]     off   Per-level offsets (minimum values).
 * @param[in]     scl   Per-level scales (ranges).
 *
 * @author Lars Hoffmann
  * @ingroup mptrac_io
 */
void compress_unscale_from_unit(
  float *array,
  const size_t nxy,
  const size_t nz,
  const double *off,
  const double *scl);

/**
 * @brief Read optional lossyscaling metadata for a 3-D field.
 *
 * This helper reads the stored `MET_LOSSY_SCALE` flag and, if enabled,
 * allocates and fills the per-level offset and scale arrays used by
 * ::compress_unscale_from_unit(). The caller owns the returned arrays and
 * must free them.
 *
 * @param[in,out] in   Input stream.
 * @param[in]     nz   Number of vertical levels.
 * @param[out]    off  Returned per-level offsets, or @c NULL if disabled.
 * @param[out]    scl  Returned per-level scales, or @c NULL if disabled.
 * @return Stored lossyscaling flag (`0` or `1`).
 *
 * @author Lars Hoffmann
  * @ingroup mptrac_io
 */
int compress_read_lossy_scale(
  FILE * in,
  const size_t nz,
  double **off,
  double **scl);

/**
 * @brief Write optional lossyscaling metadata for a 3-D field.
 *
 * This helper writes the `MET_LOSSY_SCALE` flag and, if enabled, allocates
 * the per-level offset and scale arrays, scales the field in place to
 * `[0,1]`, and writes the resulting metadata to @p out. The caller owns the
 * returned arrays and must free them.
 *
 * @param[in,out] out      Output stream.
 * @param[in]     enabled  Lossyscaling flag (`0` or `1`).
 * @param[in,out] array    Field values stored in horizontal-major order.
 * @param[in]     nxy      Number of horizontal points per level.
 * @param[in]     nz       Number of vertical levels.
 * @param[out]    off      Returned per-level offsets, or @c NULL if disabled.
 * @param[out]    scl      Returned per-level scales, or @c NULL if disabled.
 *
 * @author Lars Hoffmann
  * @ingroup mptrac_io
 */
void compress_write_lossy_scale(
  FILE * out,
  const int enabled,
  float *array,
  const size_t nxy,
  const size_t nz,
  double **off,
  double **scl);

#ifdef ZSTD
/**
 * @brief Create and initialize a ZSTD compression context.
 *
 * This helper allocates a ZSTD compression context and applies the
 * compression level and worker count used by MPTRAC compression helpers.
 *
 * @param[in] level     ZSTD compression level.
 * @param[in] nworkers  Number of ZSTD worker threads.
 * @return Initialized ZSTD compression context.
 *
 * @author Lars Hoffmann
 */
ZSTD_CCtx *compress_zstd_create_cctx(
  const int level,
  const int nworkers);
#endif

/**
 * @brief Maps a meteorological variable name to its internal MPTRAC variable index.
 *
 * The returned index can be used to access variable-specific control arrays such as
 * `MET_LOSSY_SCALE`, `MET_ZFP_PREC`, and `MET_SZ3_PREC`.
 *
 * @param varname Meteorological variable name as stored in the meteorological file.
 * @return Internal MPTRAC meteorological variable index.
 *
 * @author Lars Hoffmann
  * @ingroup mptrac_io
 */
int compress_metvar_index(
  const char *varname);

/**
 * @brief Compresses or decompresses a 3‑D float array using the PCK format.
 *
 * The routine works on the regular longitude/latitude grid described by the
 * supplied @p met structure (nx, ny, np and pressure levels). In compress mode
 * the data are scaled to unsigned short values; in decompress mode the values
 * are reconstructed.
 *
  * @param[in] ctl Control structure with compression parameters.
 * @param[in] met      Meteorological meta‑data providing grid dimensions and
 *                     pressure levels.
 * @param[in] varname  Variable name for logging and error‑bound selection.
 * @param[in,out] array Float array to compress or decompress.
 * @param[in] decompress Non‑zero to decompress; zero to compress.
 * @param[in,out] level_log Optional per‑level diagnostics stream, or @c NULL.
 * @param[in,out] inout File stream for reading/writing the PCK payload.
 *
 * @author Lars Hoffmann
  * @ingroup mptrac_io
 */
void compress_pck(
  const ctl_t * ctl,
  const met_t * met,
  const char *varname,
  float *array,
  const int decompress,
  FILE * level_log,
  FILE * inout);

/**
 * @brief Compresses or decompresses a 3-D float array using the SZ3 library.
 *
 * This function either compresses a 3-D floating-point array and writes it to a file stream,
 * or reads compressed SZ3 data from a file stream and decompresses it into the provided array.
 * The SZ3 error bound can be specified either by relative precision (bits) or absolute tolerance.
 *
 * @param[in] ctl Control structure with compression parameters.
 * @param[in] met Meteorological data providing dimensions.
 * @param[in] varname Variable name for logging.
 * @param[in,out] array Float array to compress or decompress.
 * @param[in] decompress Non-zero to decompress; zero to compress.
 * @param[in,out] level_log Optional per-level diagnostics stream, or @c NULL.
 * @param[in,out] inout File stream for reading/writing compressed data.
 *
 * @note The function uses @c ctl->met_sz3_prec[] and @c ctl->met_sz3_tol[] to determine the error bound.
 * @note Exactly one of @c ctl->met_sz3_prec[] or @c ctl->met_sz3_tol[] must be set to a positive value.
 * @note The SZ3 data type is fixed to @c SZ_FLOAT for this function.
 *
 * @throws ERRMSG if input parameters are invalid, memory allocation fails,
 *                compression/decompression fails, or file I/O errors occur.
 *
 * @see SZ_compress_args
 * @see SZ_decompress
 *
 * @author Lars Hoffmann
  * @ingroup mptrac_io
 */
void compress_sz3(
  const ctl_t * ctl,
  const met_t * met,
  const char *varname,
  float *array,
  const int decompress,
  FILE * level_log,
  FILE * inout);

/**
 * @brief Compresses or decompresses a 3D array of floats using the ZFP library.
 *
 * This function either compresses or decompresses a 3D array of
 * floats based on the value of the `decompress`
 * parameter. Compression reduces the storage size using the ZFP
 * compression algorithm, which supports fixed-precision or
 * fixed-accuracy modes. Decompression restores the original float
 * values from the compressed representation.
 *
 * @param[in] ctl Control structure with compression parameters.
 * @param[in] met Meteorological data providing dimensions.
 * @param[in] varname Variable name for logging.
 * @param[in,out] array Float array to compress or decompress.
 * @param[in] decompress Non-zero to decompress; zero to compress.
 * @param[in,out] level_log Optional per-level diagnostics stream, or @c NULL.
 * @param[in,out] inout File stream for reading/writing compressed data.
 *
 * The function performs the following steps:
 * - Allocates metadata for the 3D array and the ZFP compressed stream.
 * - Sets the compression mode based on the precision or tolerance parameters.
 * - Allocates a buffer for the compressed data.
 * - Associates a bit stream with the allocated buffer and sets up the ZFP stream.
 * - If decompressing:
 *   - Reads the size of the compressed data and the compressed data itself from the file.
 *   - Decompresses the data and stores it in the `array`.
 * - If compressing:
 *   - Compresses the data and writes the compressed data size and the compressed data itself to the file.
 *
 * The function logs the compression or decompression details and frees allocated resources before returning.
 *
 * @note The function uses @c ctl->met_zfp_prec[] and @c ctl->met_zfp_tol[] to determine the error bound.
 * @note Ensure that either the precision or tolerance parameter is set to a value greater than 0.
 *
 * @author Lars Hoffmann
  * @ingroup mptrac_io
 */
void compress_zfp(
  const ctl_t * ctl,
  const met_t * met,
  const char *varname,
  float *array,
  const int decompress,
  FILE * level_log,
  FILE * inout);

/**
 * @brief Compresses or decompresses a float array using ZSTD.
 *
 * The routine compresses or decompresses one full 3-D meteorological field as a raw byte stream.
 * It does not apply level-wise scaling or quantization; the reconstructed field is the direct
 * result of the ZSTD frame decode.
 *
 * @param[in] ctl Control structure with compression parameters.
 * @param[in] met Meteorological data providing grid dimensions and pressure levels.
 * @param[in] varname Variable name for logging.
 * @param[in,out] array Float array to compress or decompress.
 * @param[in] decompress Non-zero to decompress; zero to compress.
 * @param[in,out] level_log Optional per-level diagnostics stream, or @c NULL.
 * @param[in,out] inout File stream for reading/writing the ZSTD payload.
 *
 * @note This function uses ZSTD's advanced compression API (ZSTD_compress2) and may use multiple workers as configured in @p ctl.
 *
 * @author Lars Hoffmann
  * @ingroup mptrac_io
 */
void compress_zstd(
  const ctl_t * ctl,
  const met_t * met,
  const char *varname,
  float *array,
  const int decompress,
  FILE * level_log,
  FILE * inout);

/**
 * @brief Compresses or decompresses a float array using LZ4.
 *
 * The routine compresses or decompresses one full 3-D meteorological field as a raw byte stream.
 * It does not apply level-wise scaling or quantization; the reconstructed field is the direct
 * result of the LZ4 block decode.
 *
 * @param[in] ctl Control structure with compression parameters.
 * @param[in] met Meteorological data providing grid dimensions and pressure levels.
 * @param[in] varname Variable name for logging.
 * @param[in,out] array Float array to compress or decompress.
 * @param[in] decompress Non-zero to decompress; zero to compress.
 * @param[in,out] level_log Optional per-level diagnostics stream, or @c NULL.
 * @param[in,out] inout File pointer for input/output. Used for reading or writing compressed data.
 *
 * @note This function uses the block API (`LZ4_compress_fast` / `LZ4_decompress_safe`).
 * @note The default acceleration factor is 1 when @c ctl->met_lz4_accel is not positive.
 *
 * @author Lars Hoffmann
  * @ingroup mptrac_io
 */
void compress_lz4(
  const ctl_t * ctl,
  const met_t * met,
  const char *varname,
  float *array,
  const int decompress,
  FILE * level_log,
  FILE * inout);

/**
 * @brief Calculates the cosine of the solar zenith angle.
 *
 * This function computes the cosine of the solar zenith angle (SZA), which describes
 * the angle between the local zenith (straight up) and the line connecting the
 * observer to the center of the Sun. The cosine of the SZA is often used directly
 * in radiative transfer and photochemical calculations to avoid unnecessary use
 * of trigonometric inverse functions.
 *
 * @param sec Seconds elapsed since 2000-01-01T00:00Z.
 * @param lon Observer's longitude in degrees.
 * @param lat Observer's latitude in degrees.
 * @return The cosine of the solar zenith angle (dimensionless, range [-1, 1]).
 *
 * The cosine of the solar zenith angle is computed based on the observer's position
 * (longitude and latitude) and the specified time in seconds elapsed since
 * 2000-01-01T00:00Z.
 *
 * @note The input longitude and latitude must be specified in degrees.
 *
 * @see acos() — can be used to convert the returned value to the solar zenith angle in radians if needed.
 *
 * @author Lars Hoffmann
  * @ingroup mptrac_utilities
 */
double cos_sza(
  const double sec,
  const double lon,
  const double lat);

/*! Get day of year from date. */
/**
 * @brief Converts a given date to the day of the year (DOY).
 *
 * This function computes the day of the year (DOY) for a given date
 * specified by the year, month, and day. It takes into account
 * whether the given year is a leap year or not.
 *
 * @param year The year of the date.
 * @param mon The month of the date (1-12).
 * @param day The day of the month (1-31).
 * @param doy Pointer to an integer where the computed day of the year will be stored.
 *
 * @note The function assumes that the input date is valid.
 * 
 * @author Lars Hoffmann
  * @ingroup mptrac_utilities
 */
void day2doy(
  const int year,
  const int mon,
  const int day,
  int *doy);

/**
 * @brief Assign or update particle subdomain ownership.
 *
 * This routine determines whether each atmospheric particle belongs to
 * the local MPI subdomain and updates the domain-decomposition bookkeeping
 * quantities stored in the atmospheric state.
 *
 * The particle longitude and latitude are first normalized using
 * ::dd_normalize_lon_lat() to ensure consistency with the longitude
 * convention and pole handling of the global meteorological grid stored
 * in the domain decomposition structure.
 *
 * The particle position is then mapped to global grid indices using
 * ::locate_reg() for longitude and ::locate_irr() for latitude. These
 * indices are compared with the index range of the local subdomain
 * owned by the current MPI rank, excluding halos. Remainder grid points
 * are assigned to the final block in each direction. Coordinate normalization
 * operates on temporary copies and does not change the stored particle positions.
 *
 * If @p init is nonzero, the routine performs the initial ownership
 * assignment. Particles inside the local subdomain are assigned to the
 * current MPI rank by setting both `ctl->qnt_current_subdomain` and
 * `ctl->qnt_target_subdomain` to that rank. Particles outside the local
 * subdomain are marked invalid by setting both quantities to `-1`.
 *
 * If @p init is zero, the routine updates only the destination rank.
 * Particles already marked invalid (`qnt_current_subdomain == -1`) are skipped.
 * For particles that remain inside the local subdomain,
 * `ctl->qnt_target_subdomain` is set to the current MPI rank. For particles
 * that have left the local subdomain, the destination rank is recomputed
 * with ::dd_calc_subdomain_from_coords().
 *
 * @param[in]     ctl   Control structure containing the indices of the
 *                      domain-decomposition quantities `qnt_current_subdomain`
 *                      and `qnt_target_subdomain`.
 * @param[in]     dd    Domain decomposition structure containing the
 *                      global grid and subdomain layout information.
 * @param[in,out] atm   Atmospheric state. Particle positions are read
 *                      from this structure and the subdomain and/or
 *                      destination quantities are updated in place.
 * @param[in]     init  Initialization flag. If nonzero, perform the
 *                      initial subdomain assignment; otherwise only
 *                      update destination ranks for particle exchange.
 *
 * @note
 * - The local MPI rank is obtained internally from `MPI_COMM_WORLD`.
 * - During non-initial updates, particles already marked invalid are
 *   ignored.
 * - When compiled with `_OPENACC`, the particle loop may execute on an
 *   accelerator.
 *
 * @author Jan Clemens
 * @author Lars Hoffmann
  * @ingroup mptrac_parallel
 */
void dd_assign_subdomains(
  const ctl_t * ctl,
  const dd_t * dd,
  atm_t * atm,
  const int init);

/**
 * @brief Copy migratable atmospheric particles from the ATM state into a particle buffer.
 *
 * This routine scans the domain-decomposition particle region of the
 * atmospheric state and copies particles that must be transferred to a
 * different MPI rank into the temporary particle communication buffer.
 *
 * The routine processes atmospheric entries in the index range
 * `[atm->np, atm->np + npart)`. A particle is selected for export
 * if all of the following conditions are met:
 * - `atm->q[ctl->qnt_target_subdomain][ip] != rank`,
 * - `atm->q[ctl->qnt_target_subdomain][ip] >= 0`,
 * - `atm->q[ctl->qnt_current_subdomain][ip] >= 0`.
 *
 * For each selected entry, the particle coordinates (`time`, `lon`,
 * `lat`, `p`), all quantities `q[iq]`, `cache->dt[ip]`, `cache->uvwp[ip]`, and `cache->iso_init[ip]`
 * are copied into `particles[ip - atm->np]`.
 *
 * After copying, the atmospheric entry is marked as inactive for local
 * ownership by setting `atm->q[ctl->qnt_current_subdomain][ip] = -1`, and the
 * cached time step `cache->dt[ip]` is reset to zero.
 *
 * @param[in]     ctl         Pointer to the control structure
 *                            containing the quantity indices
 *                            `qnt_target_subdomain`, `qnt_current_subdomain`, and
 *                            the number of quantities `nq`.
 * @param[in,out] cache       Pointer to the cache structure. The cached
 *                            time-step values `dt[ip]` of exported
 *                            particles are reset to zero.
 * @param[in,out] atm         Pointer to the atmospheric state. Particle
 *                            data are read from the domain-decomposition
 *                            particle region, and exported entries are
 *                            marked by setting their subdomain index to
 *                            `-1`.
 * @param[out]    particles   Buffer receiving the particles selected
 *                            for communication. Selected atmospheric
 *                            entries are copied to index `ip - atm->np`.
 * @param[in]     npart       Number of candidate particle entries in
 *                            the atmospheric communication region.
 *
 * @note
 * - The current MPI rank is obtained internally from `MPI_COMM_WORLD`.
 * - This routine serves the legacy DD_EXCHANGE_MODE=0 path. With OpenACC,
 *   the outgoing buffer is copied to the host before returning.
 * - This routine does not compact the particle buffer; entries
 *   corresponding to non-selected atmospheric particles remain
 *   untouched.
 * - When compiled with `_OPENACC`, the selection and copy loop may run
 *   on the accelerator.
 *
 * @author Jan Clemens
 * @author Lars Hoffmann
  * @ingroup mptrac_parallel
 */
void dd_atm2particles(
  const ctl_t * ctl,
  cache_t * cache,
  atm_t * atm,
  particle_t * particles,
  const int npart);

/**
 * @brief Pack outgoing particles and compact local arrays without sorting.
 *
 * This routine writes particles assigned to another MPI rank into
 * @p particles, removes those particles and invalid entries from the
 * active atmosphere (warning if invalid entries are discarded), and compacts the particles retained on the current
 * rank into the first @p nkeep slots. It moves `time`, `p`, `lon`, `lat`,
 * all quantities `q[iq]`, and the particle-specific cache values `dt`, `uvwp`, and
 * `iso_init` together. Random values in `rs` are regenerated
 * before their next use. The shared `iso_ps` and `iso_ts` cache series are
 * not changed.
 *
 * The caller must first call ::dd_count_outgoing() and provide space for
 * @p npart outgoing particles. With OpenACC, that call also places source
 * indices in `dd->perm`. This routine uses those indices to pack particles
 * on the device before compacting the local arrays, then copies only the
 * outgoing particle buffer to the host for MPI communication. On the CPU,
 * packing and compaction proceed in one sequential pass, preserving the
 * relative order of retained particles. Classification and packing must use
 * the same particle state.
 *
 * @param[in]     ctl       Control structure containing the subdomain
 *                        quantity indices and the number of quantities.
 * @param[in,out] cache     Particle-specific cache values for retained
 *                        particles are compacted with the atmosphere.
 * @param[in,out] atm       Atmospheric state. On return, `atm->np` equals
 *                        the number of retained particles.
 * @param[in]     dd        Source-index mapping produced by
 *                        ::dd_count_outgoing() in OpenACC builds.
 * @param[out]    particles Buffer for @p npart outgoing particles,
 *                        allocated by the caller.
 * @param[in]     nkeep     Number of particles retained on this rank.
 * @param[in]     npart     Number of particles sent to other ranks.
 *
 * @note `dt`, `uvwp`, and `iso_init` are packed for outgoing particles and preserved for
 *       retained particles. Atomic index assignment in OpenACC builds may change
 *       particle order relative to the CPU implementation.
 *
 * @author Lars Hoffmann
  * @ingroup mptrac_parallel
 */
void dd_pack_compact(
  const ctl_t * ctl,
  cache_t * cache,
  atm_t * atm,
  dd_t * dd,
  particle_t * particles,
  const int nkeep,
  const int npart);

/*!
 * @brief Determine MPI subdomain from particle coordinates.
 *
 * This function maps a particle position to the corresponding MPI rank
 * in the domain-decomposed grid. The longitude and latitude are first
 * normalized using dd_normalize_lon_lat(). The corresponding global grid
 * cell indices are then determined using locate_reg() for longitude and
 * locate_irr() for latitude.
 *
 * The grid indices are mapped to the zonal and meridional subdomain blocks
 * defined by ctl->dd_subdomains_zonal and ctl->dd_subdomains_meridional.
 * The resulting subdomain indices are converted to an MPI rank assuming
 * the layout:
 *
 *   rank = zonal_rank * dd_subdomains_meridional + merid_rank
 *
 * Longitude must be regularly spaced; latitude may be irregular. Integer
 * division defines the block sizes, with remainder indices assigned to
 * the final block in each direction. The lookup returns a rank, not an
 * outside-domain sentinel.
 *
 * @param ctl Pointer to control structure.
 * @param dd  Pointer to domain decomposition structure.
 * @param lon Longitude of particle [deg].
 * @param lat Latitude of particle [deg].
 *
 * @return MPI rank of the target subdomain.
 *
 * @author Jan Clemens
 * @author Lars Hoffmann
  * @ingroup mptrac_parallel
 */
int dd_calc_subdomain_from_coords(
  const ctl_t * ctl,
  const dd_t * dd,
  const double lon,
  const double lat);

/**
 * @brief Exchange particles between MPI ranks according to their destination rank.
 *
 * This routine migrates particles to their assigned destination MPI
 * ranks using host buffers and collective communication on MPI_COMM_WORLD.
 * All ranks must participate, even when they have no outgoing particles. The destination rank of each
 * particle is read from `(*particles)[ip].q[ctl->qnt_target_subdomain]`.
 *
 * First, the routine counts how many local particles must be sent to
 * each MPI rank, excluding particles whose destination equals the
 * current rank. These counts are exchanged using `MPI_Alltoall` to
 * determine the number of incoming particles. Temporary send and
 * receive buffers are then allocated, the outgoing particles are
 * packed into the send buffer, and particle data are exchanged with
 * `MPI_Alltoallv` using the MPI datatype stored in `dd->MPI_Particle`.
 *
 * After communication, the received particles replace the leading
 * entries of the particle buffer. For each received particle, both
 * `ctl->qnt_target_subdomain` and `ctl->qnt_current_subdomain` are reset to the
 * current MPI rank.
 *
 * If the receive buffer exceeds the currently allocated particle
 * capacity, the particle array is automatically resized using
 * `realloc()`, with new capacity nrecv + nrecv/2 + 1.
 *
 * @param[in]     ctl        Pointer to the control structure containing
 *                           the quantity indices `qnt_target_subdomain` and
 *                           `qnt_current_subdomain`.
 * @param[in]     dd         Pointer to the domain decomposition
 *                           structure containing the MPI datatype
 *                           `MPI_Particle` used for particle
 *                           communication.
 * @param[in,out] particles  Pointer to the particle buffer. The pointer
 *                           may be updated if the buffer is resized.
 *                           On output, the leading entries contain the
 *                           particles received by the current MPI rank.
 * @param[in,out] npart      Number of local particles. On input, it
 *                           specifies the number of valid particles
 *                           stored in @p particles. On output, it is
 *                           replaced by the number of particles
 *                           received by the current MPI rank.
 * @param[in,out] capacity   Allocated capacity of the particle buffer.
 *                           If necessary, the routine increases this
 *                           value when resizing the particle array.
 *
 * @note
 * - Particles whose destination rank equals the current MPI rank are
 *   not packed into the send buffer.
 * - Destination ranks are validated against the number of MPI tasks and
 *   must refer to a valid MPI rank.
 * - At LOGLEV >= 2, node placement is used to accumulate intra-node and
 *   inter-node send counts when the mapping is available.
 * - Temporary communication buffers are allocated internally and freed
 *   before returning.
 *
 * @author Jan Clemens
 * @author Lars Hoffmann
  * @ingroup mptrac_parallel
 */
void dd_communicate_particles(
  const ctl_t * ctl,
  const dd_t * dd,
  particle_t ** particles,
  int *npart,
  int *capacity);

/**
 * @brief Initialize the domain decomposition infrastructure.
 *
 * This routine initializes the MPI-related data structures required
 * for domain decomposition. It first verifies that the number of MPI
 * ranks in `MPI_COMM_WORLD` matches the total number of requested
 * subdomains,
 *
 *   `ctl->dd_subdomains_meridional * ctl->dd_subdomains_zonal`.
 *
 * It then constructs and commits the MPI datatype `dd->MPI_Particle`
 * corresponding to the `particle_t` structure. Its extent is set to
 * `sizeof(particle_t)` so arrays use the correct stride in MPI exchanges.
 * The datatype includes the full NQ quantity array, individual timestep,
 * three persistent wind perturbations and the isosurface initialization flag.
 * At LOGLEV >= 2, node placement is discovered with a shared-memory
 * communicator and communication statistics are initialized.
 *
 * Finally, the routine performs the initial particle-to-subdomain
 * assignment by calling ::dd_assign_subdomains() with `init = 1`.
 *
 * @param[in]     ctl   Pointer to the control structure containing the
 *                      domain-decomposition settings, in particular
 *                      the number of zonal and meridional subdomains.
 * @param[in,out] dd    Pointer to the domain decomposition structure.
 *                      On return, the MPI datatype `MPI_Particle` is
 *                      initialized and committed.
 * @param[in,out] atm   Pointer to the atmospheric state. Its
 *                      domain-decomposition bookkeeping quantities are
 *                      initialized by the call to
 *                      ::dd_assign_subdomains().
 *
 * @note
 * - DD must be enabled and more than one subdomain configured.
 * - The global grid must already be initialized for ownership assignment.
 * - The routine aborts if the number of MPI ranks does not equal the
 *   total number of configured subdomains.
 * - The committed MPI datatype stored in `dd->MPI_Particle` must be
 *   released later with `MPI_Type_free()` when the domain
 *   decomposition is finalized.
 *
 * @author Jan Clemens
 * @author Lars Hoffmann
  * @ingroup mptrac_parallel
 */
void dd_init(
  const ctl_t * ctl,
  dd_t * dd,
  atm_t * atm);

/**
 * @brief Normalize geographic coordinates to the global grid convention.
 *
 * This helper routine normalizes a longitude/latitude pair so that it is
 * consistent with the longitude convention of the global meteorological
 * grid stored in the domain decomposition structure.
 *
 * The function performs the following steps:
 * - Normalizes longitude to the grid convention used by `dd->lon_glob`
 *   (either [-180,180) or [0,360)).
 * - Reflects latitude once across a pole if outside [-90,90], shifting
 *   longitude by 180° accordingly. This assumes at most one pole crossing.
 * - Renormalizes longitude again after pole crossing.
 *
 * This ensures that coordinates used for domain-decomposition checks and
 * subdomain index calculations are mapped consistently for finite coordinates within the supported range to the
 * global grid representation.
 *
 * @param[in]     dd   Pointer to the domain decomposition structure
 *                     containing the global longitude grid (`dd->lon_glob`).
 * @param[in,out] lon  Pointer to longitude [deg]. The value is normalized
 *                     in-place to match the grid convention.
 * @param[in,out] lat  Pointer to latitude [deg]. Values outside [-90,90]
 *                     are wrapped across the poles in-place.
 *
 * @note
 * - Uses the `FMOD` macro instead of `fmod()` to ensure compatibility
 *   with GPU/OpenACC builds.
 * - The routine is marked with `#pragma acc routine seq` so it can be
 *   called from within OpenACC parallel loops.
 *
 * @author Lars Hoffmann
  * @ingroup mptrac_parallel
 */
void dd_normalize_lon_lat(
  const dd_t * dd,
  double *lon,
  double *lat);

/**
 * @brief Copy received particles from the communication buffer into the atmospheric state.
 *
 * This routine appends particles from the temporary domain-decomposition
 * particle buffer to the atmospheric particle arrays. The particles are
 * written into the index range
 *
 *   [atm->np, atm->np + npart)
 *
 * of the atmospheric state.
 *
 * For each transferred particle, the routine copies the particle
 * coordinates (`time`, `lon`, `lat`, `p`) and all particle quantities
 * `q[iq]` into the atmospheric arrays and restores the individual time step
 * all three `uvwp` components, and `iso_init` into the cache.
 *
 * After all particles have been copied, the total number of
 * atmospheric particles `atm->np` is increased by `npart`.
 *
 * @param[in]     ctl         Pointer to the control structure
 *                            containing the number of quantities `nq`.
 * @param[in,out] cache       Pointer to the cache structure. The
 *                            cached time-step values, `uvwp` and `iso_init` are
 *                            restored from @p particles.
 * @param[in]     particles   Buffer containing the particles to be
 *                            appended to the atmospheric state.
 * @param[in]     npart       Number of valid particles stored in
 *                            @p particles.
 * @param[in,out] atm         Pointer to the atmospheric state. The
 *                            particle data are appended to its arrays,
 *                            and `atm->np` is incremented accordingly.
 *
 * @note
 * - The routine appends particles starting at the current value of
 *   `atm->np`.
 * - The routine aborts if the updated number of atmospheric particles
 *   exceeds the compile-time limit `NP`.
 * - When compiled with `_OPENACC`, particle data may be copied on the
 *   accelerator and the updated value of `atm->np` is synchronized to
 *   the device.
 *
 * @author Jan Clemens
 * @author Lars Hoffmann
  * @ingroup mptrac_parallel
 */
void dd_particles2atm(
  const ctl_t * ctl,
  cache_t * cache,
  const particle_t * particles,
  const int npart,
  atm_t * atm);


/**
 * @brief Stage non-local particles for domain decomposition transfer.
 *
 * This routine scans all local atmospheric particles and moves those
 * that need to be transferred to other MPI ranks to a contiguous region
 * at the end of the particle arrays (starting at index @c atm->np).
 *
 * A particle is selected for transfer if:
 * - @c atm->q[ctl->qnt_current_subdomain][ip] != -1 (particle is active), AND
 * - @c atm->q[ctl->qnt_target_subdomain][ip] != rank (destination is not current rank)
 *
 * For each selected particle:
 * - All particle data (time, p, lon, lat, all quantities q[iq]) are copied
 *   to the end of the respective arrays
 * - The original particle is marked as invalid by setting both
 *   @c q[ctl->qnt_target_subdomain][ip] = -1 and
 *   @c q[ctl->qnt_current_subdomain][ip] = -1
 * - The cached time step @c cache->dt[ip] is copied to the new location and
 *   reset to zero at the original position
 * - All three @c cache->uvwp[ip] components and the isosurface initialization
 *   flag are copied to the staged entry
 *
 * @param[in]     ctl    Pointer to the control structure containing the
 *                       quantity indices @c qnt_target_subdomain and
 *                       @c qnt_current_subdomain.
 * @param[in,out] atm    Pointer to the atmospheric state. Selected particles
 *                       are copied to indices [atm->np, atm->np+npart) and
 *                       original entries are invalidated.
 * @param[in,out] cache  Pointer to the cache structure. Time-step values
 *                       and velocity perturbations follow staged particles;
 *                       original time-step values are reset to zero.
 * @param[out]    npart  Number of particles staged for transfer (i.e., the
 *                       number of valid particles in the range
 *                       [atm->np, atm->np + npart)).
 *
 * @note
 * - The current MPI rank is obtained internally from @c MPI_COMM_WORLD.
 * - This legacy DD_EXCHANGE_MODE=0 routine does not compact the active
 *   arrays or change atm->np. Invalidated source slots remain in place
 *   until a later sorting/compaction operation. Outgoing copies occupy
 *   [atm->np, atm->np + npart).
 * - When compiled with @c _OPENACC, the selection and copy operations
 *   execute on the accelerator using atomic operations for the counter.
 * - The routine reports an error if the active particles and staged copies
 *   exceed the compile-time capacity @c NP; no out-of-bounds copy is made.
 *
 * @author Jan Clemens
 * @author Lars Hoffmann
  * @ingroup mptrac_parallel
 */
void dd_push(
  const ctl_t * ctl,
  atm_t * atm,
  cache_t * cache,
  int *npart);

/**
 * @brief Classify particles before direct packing and compaction.
 *
 * For DD_EXCHANGE_MODE=1, classify each active particle by its current
 * and target subdomain indices. Particles with either index negative are
 * invalid. Valid particles targeting the current MPI rank are retained;
 * the other valid particles are outgoing. The routine returns the two
 * counts without changing the atmospheric state.
 *
 * With OpenACC, atomic counters also place retained source indices at the
 * front of `dd->perm` and outgoing source indices at the back. Invalid
 * particles receive no index. Only the two counts are copied to the host;
 * particle data remain on the device. In CPU builds, the routine counts
 * particles without filling `dd->perm`.
 *
 * @param[in]  ctl    Control structure containing the current and target
 *                   subdomain quantity indices.
 * @param[in]  atm    Atmospheric state containing particles to classify.
 * @param[out] dd     Source-index mapping in OpenACC builds; unused in
 *                   CPU builds.
 * @param[out] nkeep  Number of valid particles retained on this rank.
 * @param[out] npart  Number of valid particles sent to other ranks.
 *
 * @note The local MPI rank is obtained from `MPI_COMM_WORLD`. The order
 *       of indices generated by atomic operations is not deterministic.
 *
 * @author Lars Hoffmann
  * @ingroup mptrac_parallel
 */
void dd_count_outgoing(
  const ctl_t * ctl,
  const atm_t * atm,
  dd_t * dd,
  int *nkeep,
  int *npart);

/**
 * @brief Read meteorological grid information and construct the
 *        domain-decomposed grid with halo regions.
 *
 * This routine reads the global longitude and latitude grid from a
 * NetCDF meteorological input file and initializes the domain
 * decomposition used for parallel processing. The global grid is
 * partitioned into zonal and meridional subdomains according to
 * `ctl->dd_subdomains_zonal` and `ctl->dd_subdomains_meridional`.
 *
 * For the current MPI rank, the routine determines the core subdomain
 * in index space and constructs a hyperslab describing the portion of
 * the meteorological grid that must be read from the NetCDF file.
 * The hyperslab is extended with inner halo cells to overlap with
 * neighboring subdomains. For ranks located at the zonal boundaries,
 * additional periodic boundary halos are created.
 *
 * The function populates the local longitude and latitude arrays in
 * the `met_t` structure for the subdomain including halos, and stores
 * the hyperslab definitions and halo offsets in the `dd_t` structure.
 *
 * @param[out] dd   Domain decomposition structure. On return it contains
 *                  global grid dimensions, hyperslab definitions for the
 *                  local subdomain, and halo metadata.
 * @param[in]  ctl  Control structure specifying the number of zonal and
 *                  meridional subdomains and the halo size
 *                  (`dd_subdomains_zonal`, `dd_subdomains_meridional`,
 *                  `dd_halos_size`).
 * @param[out] met  Meteorological grid structure. On return it contains
 *                  the local longitude and latitude arrays and the grid
 *                  dimensions (`nx`, `ny`, `np`) of the halo-extended
 *                  subdomain.
 * @param[in]  ncid NetCDF file identifier returned by `nc_open()`.
 *
 * @note
 * - Requires a DD build with MPI. Longitude must be regular; latitude may
 *   be irregular. Remainder points belong to the last block of each axis.
 * - Zonal halos are added only when there is more than one zonal subdomain.
 *   Meridional halos do not wrap at the global latitude boundaries.
 * - The domain decomposition is performed in index space; the global
 *   latitude grid may therefore have irregular spacing (e.g. Gaussian latitudes).
 * - Zonal periodicity is handled by constructing additional boundary
 *   halo hyperslabs with appropriate longitude shifts.
 *
 * @author Jan Clemens
 * @author Lars Hoffmann
  * @ingroup mptrac_parallel
 */
void dd_read_met_nc_grid(
  dd_t * dd,
  const ctl_t * ctl,
  met_t * met,
  const int ncid);

/**
 * @brief Sort local atmospheric particles and determine export counts
 *        for domain decomposition.
 *
 * This routine reorders the local atmospheric particle arrays so that
 * particles remaining on the current MPI rank are placed first,
 * followed by particles that must be sent to other ranks, and finally
 * particles already marked invalid with subdomain index `-1`.
 *
 * For each particle a sorting key is constructed:
 * - particles with a valid subdomain and destination equal to the
 *   current MPI rank receive a key derived from their meteorological
 *   grid-box index,
 * - particles with a valid subdomain but destination on another rank
 *   receive a key larger than any valid grid-box key,
 * - particles with subdomain index `-1` receive the largest keys and
 *   are moved to the end of the arrays.
 *
 * The resulting permutation is applied to all particle arrays
 * (`time`, `p`, `lon`, `lat`, and all quantities `q[iq]`) and their
 * persistent particle-specific cache values (`dt`, `uvwp`, and `iso_init`).
 * Random values in `rs` are regenerated before use; shared cache data
 * remain unchanged.
 *
 * After sorting, the routine
 * - counts the number of particles that remain on the current rank,
 * - counts the number of particles that must be exported to other
 *   ranks,
 * - stores the export count in @p npart,
 * - reduces `atm->np` to the number of particles kept locally.
 *
 * Particles with subdomain index `-1` are removed from the active
 * particle set. A warning is issued if such particles are encountered.
 *
 * @param[in]     ctl    Control structure containing the quantity
 *                       indices `qnt_current_subdomain`, `qnt_target_subdomain`,
 *                       and the number of quantities `nq`.
 * @param[in]     met0   Meteorological grid used to compute sorting
 *                       keys from particle longitude, latitude, and
 *                       pressure.
 * @param[in,out] cache  Particle-specific cache values to reorder with
 *                       the atmospheric state.
 * @param[in,out] atm    Atmospheric state. Particle arrays are
 *                       reordered in place and `atm->np` is reduced
 *                       to the number of particles retained locally.
 * @param[in,out] dd     Domain decomposition structure providing the
 *                       temporary arrays `sort_key` and `perm` used
 *                       during sorting.
 * @param[out]    npart  Number of particles that must be sent to
 *                       other MPI ranks.
 *
 * @note
 * - Used by the legacy sorted DD exchange path (DD_EXCHANGE_MODE=0).
 * - The current MPI rank is obtained internally from `MPI_COMM_WORLD`.
 * - When compiled with `_OPENACC`, key generation, counting, and
 *   selected data movement may execute on the accelerator.
 * - When compiled with `THRUST`, sorting may use the GPU-based
 *   `thrustSortWrapper`; otherwise a GSL-based index sort is used.
 *
 * @author Jan Clemens
 * @author Lars Hoffmann
  * @ingroup mptrac_parallel
 */
void dd_sort(
  const ctl_t * ctl,
  const met_t * met0,
  cache_t * cache,
  atm_t * atm,
  dd_t * dd,
  int *npart);

/**
 * @brief Converts a given day of the year (DOY) to a date (month and day).
 *
 * This function computes the month and day for a given day of the
 * year (DOY) and year. It accounts for whether the given year is a
 * leap year or not.
 *
 * @param year The year corresponding to the DOY.
 * @param doy The day of the year (1-365 or 1-366).
 * @param mon Pointer to an integer where the computed month will be stored.
 * @param day Pointer to an integer where the computed day of the month will be stored.
 *
 * @note The function assumes that the input DOY is valid for the given year.
 * 
 * @author Lars Hoffmann
  * @ingroup mptrac_utilities
 */
void doy2day(
  const int year,
  const int doy,
  int *mon,
  int *day);

/**
 * @brief Computes the Fast Fourier Transform (FFT) of a complex sequence.
 *
 * This function calculates the FFT of a complex sequence represented
 * by separate arrays for the real and imaginary parts. The input
 * arrays `fcReal` and `fcImag` are modified in place to contain the
 * transformed data.
 *
 * @param fcReal Pointer to an array of doubles representing the real part of the input sequence. 
 *               The array should have at least `n` elements.
 * @param fcImag Pointer to an array of doubles representing the imaginary part of the input sequence. 
 *               The array should have at least `n` elements.
 * @param n The number of complex data points in the input sequence. This value should not exceed PMAX.
 *
 * @pre `fcReal` and `fcImag` must point to arrays of at least `n` elements.
 * @pre `n` must be less than or equal to PMAX.
 *
 * @post The arrays `fcReal` and `fcImag` will contain the real and imaginary parts of the FFT result, respectively.
 *
 * @note This function uses the GNU Scientific Library (GSL) for computing the FFT. Ensure that GSL is properly installed 
 *       and linked in your project.
 *
 * @warning If `n` exceeds PMAX, the function will trigger an error message and terminate.
 * 
 * @author Lars Hoffmann
  * @ingroup mptrac_utilities
 */
void fft_help(
  double *fcReal,
  double *fcImag,
  const int n);

/**
 * @brief Converts geographic coordinates (longitude, latitude, altitude) to Cartesian coordinates.
 *
 * This function converts geographic coordinates specified by
 * longitude, latitude, and altitude into Cartesian coordinates. The
 * Earth is approximated as a sphere with radius defined by the
 * constant `RE`.
 *
 * @param z The altitude above the Earth's surface in kilometers.
 * @param lon The longitude in degrees.
 * @param lat The latitude in degrees.
 * @param x Pointer to an array of three doubles where the computed Cartesian coordinates (x, y, z) will be stored.
 *
 * The function computes the Cartesian coordinates using the given altitude, longitude, and latitude.
 * It assumes the Earth is a perfect sphere and uses the following formulas:
 * - \f$ x = (\textrm{radius}) \cos(\textrm{lat in radians}) \cos(\textrm{lon in radians}) \f$
 * - \f$ y = (\textrm{radius}) \cos(\textrm{lat in radians}) \sin(\textrm{lon in radians}) \f$
 * - \f$ z = (\textrm{radius}) \sin(\textrm{lat in radians}) \f$
 *
 * @note The constant `RE` is defined as the Earth's radius in kilometers.
 * @note Longitude and latitude should be in degrees.
 *
 * @see https://en.wikipedia.org/wiki/Geographic_coordinate_conversion
 *
 * @author Lars Hoffmann
  * @ingroup mptrac_utilities
 */
void geo2cart(
  const double z,
  const double lon,
  const double lat,
  double *x);

/**
 * @brief Generates a formatted filename for meteorological data files based on the input parameters.
 *
 * This function determines a rounded time interval, decodes the time
 * components (year, month, day, hour, minute, second), and constructs
 * a filename string for meteorological data files in various
 * formats. The filename is adjusted based on the input control
 * settings.
 *
 * @param[in] ctl       Pointer to the control structure containing configuration settings.
 * @param[in] t         The time value in seconds since a reference epoch.
 * @param[in] direct    Direction to round the time value. Use -1 for rounding down and 1 for rounding up.
 * @param[in] metbase   Base string for the filename, representing the dataset.
 * @param[in] dt_met    Time interval for rounding in seconds.
 * @param[out] filename Output buffer to store the generated filename.
 *
 * @note The function modifies the provided filename buffer to include placeholders (e.g., YYYY, MM, DD, HH)
 *       replaced with the corresponding time values. The format of the filename depends on the values in
 *       the control structure (e.g., ctl->met_type).
 *
 * @warning Ensure that the filename buffer has sufficient size to accommodate the resulting string.
 *
 * @author Lars Hoffmann
  * @ingroup mptrac_meteorology
 */
void get_met_filename(
  const ctl_t * ctl,
  const double t,
  const int direct,
  const char *metbase,
  const double dt_met,
  char *filename);

/**
 * @brief Replaces occurrences of a substring in a string with another substring.
 *
 * This function replaces occurrences of the substring `search` in the
 * string `orig` with the substring `repl`. The replacement is
 * performed in-place.
 *
 * @param orig The original string where replacements are to be made.
 * @param search The substring to be replaced.
 * @param repl The substring to replace occurrences of `search`.
 *
 * The function iterates over the original string `orig` and replaces
 * each occurrence of the substring `search` with the substring
 * `repl`. It performs the replacement operation up to three times to
 * ensure multiple occurrences are replaced.
 *
 * @note We use this function to replace the strings `YYYY`, `MM`, and `DD` by year,
 *       month, and day in filenames.
 * @note Ensure that `orig`, `search`, and `repl` are properly initialized
 *       and have sufficient memory allocated before calling this function.
 *
 * @author Lars Hoffmann
  * @ingroup mptrac_meteorology
 */
void get_met_replace(
  char *orig,
  const char *search,
  const char *repl);

/**
 * @brief Calculate tropopause data.
 *
 * This function reads and interpolates various meteorological
 * parameters such as tropopause pressure, temperature, and ozone
 * concentration at specified latitudes and longitudes. The
 * interpolated data is stored in the provided arrays.
 *
 * @param met_tropo An integer specifying the type of meteorological data to use.
 * @param ctl Pointer to a `ctl_t` structure that controls the meteorological data processing.
 * @param clim Pointer to a `clim_t` structure containing climatological data.
 * @param met Pointer to a `met_t` structure containing meteorological data.
 * @param lons Array of longitudes at which to interpolate data. The array should have `nx` elements.
 * @param nx Number of longitude points.
 * @param lats Array of latitudes at which to interpolate data. The array should have `ny` elements.
 * @param ny Number of latitude points.
 * @param pt Pointer to an array where the interpolated pressure values will be stored. The array should have `nx * ny` elements.
 * @param zt Pointer to an array where the interpolated height values will be stored. The array should have `nx * ny` elements.
 * @param tt Pointer to an array where the interpolated temperature values will be stored. The array should have `nx * ny` elements.
 * @param qt Pointer to an array where the interpolated specific humidity values will be stored. The array should have `nx * ny` elements.
 * @param o3t Pointer to an array where the interpolated ozone concentration values will be stored. The array should have `nx * ny` elements.
 * @param ps Pointer to an array where the interpolated surface pressure values will be stored. The array should have `nx * ny` elements.
 * @param zs Pointer to an array where the interpolated surface height values will be stored. The array should have `nx * ny` elements.
 *
 * @pre `lons` must have at least `nx` elements.
 * @pre `lats` must have at least `ny` elements.
 * @pre `pt`, `zt`, `tt`, `qt`, `o3t`, `ps`, and `zs` must have at least `nx * ny` elements.
 *
 * @post The arrays `pt`, `zt`, `tt`, `qt`, `o3t`, `ps`, and `zs` will contain the interpolated meteorological data.
 *
 * @note The function utilizes OpenMP for parallel processing of the interpolation tasks.
 *
 * @note The function uses the auxiliary functions `read_met_tropo`, `intpol_met_space_2d`, and `intpol_met_space_3d` for reading and interpolating the tropopause data.
 *
 * @author Lars Hoffmann
  * @ingroup mptrac_meteorology
 */
void get_tropo(
  const int met_tropo,
  ctl_t * ctl,
  const clim_t * clim,
  met_t * met,
  const double *lons,
  const int nx,
  const double *lats,
  const int ny,
  double *pt,
  double *zt,
  double *tt,
  double *qt,
  double *o3t,
  double *ps,
  double *zs);

/**
 * @brief Adjusts longitude and latitude to ensure they fall within valid bounds.
 *
 * This function checks and modifies the given longitude and latitude
 * values to fit within the specified longitude and latitude
 * arrays. The longitude is wrapped within a 360-degree range, and the
 * latitude is clamped within the valid range defined by the latitude
 * array. Longitude is adjusted by one revolution if necessary after
 * taking the remainder modulo 360; it is not clamped to a regional grid.
 * The longitude array must be ascending; latitude may have either ordering.
 *
 * @param[in] lons Pointer to an array of valid longitude values.
 * @param[in] nlon Number of elements in the longitude array.
 * @param[in] lats Pointer to an array of valid latitude values.
 * @param[in] nlat Number of elements in the latitude array.
 * @param[in] lon Input longitude to be checked and adjusted.
 * @param[in] lat Input latitude to be checked and adjusted.
 * @param[out] lon2 Pointer to the adjusted longitude.
 * @param[out] lat2 Pointer to the adjusted latitude.
 *
 * @author Lars Hoffmann
  * @ingroup mptrac_interpolation
 */
void intpol_check_lon_lat(
  const double *lons,
  const int nlon,
  const double *lats,
  const int nlat,
  const double lon,
  const double lat,
  double *lon2,
  double *lat2);

/**
 * @brief Clamps UTM coordinates to the valid bounds.
 *
 * This function constrains the given UTM easting and northing values
 * so they remain within the limits defined by the provided x and y
 * coordinate arrays. Both coordinates are in metres; either array ordering
 * is accepted.
 *
 * @param[in] lons Pointer to an array of valid x/easting values.
 * @param[in] nlon Number of elements in the x/easting array.
 * @param[in] lats Pointer to an array of valid y/northing values.
 * @param[in] nlat Number of elements in the y/northing array.
 * @param[in] lon Input x/easting coordinate to be checked and adjusted.
 * @param[in] lat Input y/northing coordinate to be checked and adjusted.
 * @param[out] lon2 Pointer to the adjusted x/easting coordinate.
 * @param[out] lat2 Pointer to the adjusted y/northing coordinate.
 *
 * @author Robin Brase
  * @ingroup mptrac_interpolation
 */
void intpol_check_cartesian(
  const double *lons,
  const int nlon,
  const double *lats,
  const int nlat,
  const double lon,
  const double lat,
  double *lon2,
  double *lat2);

/**
 * @brief Interpolates meteorological variables to a given position and time.
 *
 * This function interpolates meteorological variables to a specified
 * position and time. It calculates the interpolated value based on
 * the values provided at two time steps and performs interpolation in
 * time, horizontal coordinates, and a column-dependent vertical coordinate.
 *
 * @param met0 Pointer to the meteorological data at the first time step.
 * @param height0 Array of native-level vertical coordinates at the first time step.
 * @param array0 Array containing meteorological variable values at the first time step.
 * @param met1 Pointer to the meteorological data at the second time step.
 * @param height1 Array of native-level vertical coordinates at the second time step.
 * @param array1 Array containing meteorological variable values at the second time step.
 * @param ts Absolute interpolation time [s] on the same time axis as met0 and met1.
 * @param height Vertical coordinate at which to interpolate (e.g., pressure or zeta).
 * @param lon Longitude [deg] or UTM easting [m].
 * @param lat Latitude [deg] or UTM northing [m].
 * @param var Pointer to store the interpolated variable value.
 * @param ci Array to store the calculated indices.
 * @param cw Array to store the weighting factors.
 * @param init Recompute indices and weights (1), or reuse them for the same location and grid (0).
 *
 * The function first adjusts geographic or projected coordinates to the grid
 * convention. It then calculates the horizontal indices (`ci[0]`
 * and `ci[1]`) based on the provided longitude and latitude. Next, it
 * locates the vertical indices for each edge of the column based on
 * the provided height.
 *
 * The function then calculates the weighting factors for time,
 * longitude, latitude, and altitude. It iterates over the
 * interpolation process to determine the altitude weighting
 * factor. After initializing the interpolation parameters, it
 * calculates the interpolated variable value and stores it in the
 * memory location pointed to by `var`.
 *
 * Time and vertical weights are not clamped, allowing extrapolation from the
 * selected intervals. This is intended primarily to tolerate small boundary
 * excursions from integration, diffusion, or floating-point rounding.
 *
 * @note Ensure that all arrays (`height0`, `array0`, `height1`, `array1`, `ci`, `cw`)
 *       have sufficient memory allocated before calling this function. At least
 *       three indices and four weights are required. Reuse requires the
 *       same vertical-coordinate fields and interpolation time.
 *
 * @author Jan Clemens
  * @ingroup mptrac_interpolation
 */
void intpol_met_4d_zeta(
  const met_t * met0,
  float height0[EX][EY][EP],
  float array0[EX][EY][EP],
  const met_t * met1,
  float height1[EX][EY][EP],
  float array1[EX][EY][EP],
  const double ts,
  const double height,
  const double lon,
  const double lat,
  double *var,
  int *ci,
  double *cw,
  const int init);

/**
 * @brief Interpolates meteorological variables in 3D space.
 *
 * This function interpolates meteorological variables at a specified
 * pressure level and geographic position. It calculates the
 * interpolated value based on the values provided at neighboring grid
 * points and performs interpolation in pressure, longitude, and
 * latitude dimensions.
 *
 * @param met Pointer to the meteorological data.
 * @param array Array containing meteorological variable values.
 * @param p Pressure [hPa].
 * @param lon Longitude [deg] or UTM easting [m].
 * @param lat Latitude [deg] or UTM northing [m].
 * @param var Pointer to store the interpolated variable value.
 * @param ci Array to store the calculated indices.
 * @param cw Array to store the weighting factors.
 * @param init Recompute indices and weights (1), or reuse them for the same location and grid (0).
 *
 * The function first checks the longitude and adjusts it if necessary
 * to ensure it falls within the valid range. It then calculates the
 * interpolation indices based on the provided pressure level,
 * longitude, and latitude. Next, it computes the interpolation
 * weights for pressure, longitude, and latitude.
 *
 * The function interpolates vertically first and then
 * horizontally. The interpolated value is stored in the memory
 * location pointed to by `var`.
 *
 * Pressures outside the level range are linearly extrapolated using the
 * nearest level interval, primarily to tolerate small boundary excursions.
 *
 * @note No missing-value fallback is applied; nonfinite inputs can propagate.
 * @note The horizontal longitude/easting axis must be regular. Geographic
 * latitude is clamped; UTM coordinates are clamped on both axes.
 * @note Ensure that the `array`, `ci`, and `cw` arrays have sufficient memory allocated
 *       before calling this function.
 *
 * @author Lars Hoffmann
  * @ingroup mptrac_interpolation
 */
void intpol_met_space_3d(
  const met_t * met,
  float array[EX][EY][EP],
  const double p,
  const double lon,
  const double lat,
  double *var,
  int *ci,
  double *cw,
  const int init);

/**
 * @brief Interpolates meteorological variables in 2D space.
 *
 * This function interpolates meteorological variables at a specified
 * geographic position. It calculates the interpolated value based on
 * the values provided at neighboring grid points and performs
 * interpolation in longitude and latitude dimensions.
 *
 * @param met Pointer to the meteorological data.
 * @param array Array containing meteorological variable values.
 * @param lon Longitude [deg] or UTM easting [m].
 * @param lat Latitude [deg] or UTM northing [m].
 * @param var Pointer to store the interpolated variable value.
 * @param ci Array to store the calculated indices.
 * @param cw Array to store the weighting factors.
 * @param init Recompute indices and weights (1), or reuse them for the same location and grid (0).
 *
 * The function first checks the longitude and adjusts it if necessary
 * to ensure it falls within the valid range. It then calculates the
 * interpolation indices based on the provided longitude and
 * latitude. Next, it computes the interpolation weights for longitude
 * and latitude.
 *
 * The function uses bilinear interpolation when all four corners are finite.
 * Otherwise, it returns the nearest corner according to the interpolation
 * weights, even if that value is nonfinite. This preserves the spatial pattern
 * of valid and missing data; selecting only finite corners would expand valid
 * regions, for example for a second tropopause or land-sea classifications.
 *
 * @note The horizontal longitude/easting axis must be regular. Geographic
 * latitude is clamped; UTM coordinates are clamped on both axes.
 * @note Ensure that the `array`, `ci`, and `cw` arrays have sufficient memory allocated
 *       before calling this function.
 *
 * @author Lars Hoffmann
  * @ingroup mptrac_interpolation
 */
void intpol_met_space_2d(
  const met_t * met,
  float array[EX][EY],
  const double lon,
  const double lat,
  double *var,
  int *ci,
  double *cw,
  const int init);

/**
 * @brief Interpolates meteorological data in 3D space and time.
 *
 * This function interpolates meteorological data in three dimensions
 * (longitude, latitude, and pressure) and time. It calculates the
 * interpolated value based on the values provided at neighboring grid
 * points and performs interpolation both spatially and temporally.
 *
 * @param met0 Pointer to the meteorological data at time t0.
 * @param array0 3D array of meteorological data at time t0.
 * @param met1 Pointer to the meteorological data at time t1.
 * @param array1 3D array of meteorological data at time t1.
 * @param ts Model time [s since 2000-01-01 00:00 UTC].
 * @param p Pressure [hPa].
 * @param lon Longitude [deg] or UTM easting [m].
 * @param lat Latitude [deg] or UTM northing [m].
 * @param var Pointer to store the interpolated value.
 * @param ci Array to store the calculated indices.
 * @param cw Array to store the weighting factors.
 * @param init Recompute indices and weights (1), or reuse them for the same location and grid (0).
 *
 * The function first performs spatial interpolation for both time
 * instances (t0 and t1) using the `intpol_met_space_3d` function. It
 * then calculates the weighting factor `wt` based on the time stamp
 * `ts`. Finally, it performs temporal interpolation using the
 * interpolated values at t0 and t1 along with the weighting factor to
 * compute the final interpolated value stored in `var`.
 *
 * Times outside the two meteorological timestamps are linearly extrapolated,
 * primarily to tolerate small boundary excursions.
 *
 * @note Both snapshots must have matching grids and distinct, ordered times.
 * Spatial indices and weights calculated for met0 are reused for met1.
 * @note No missing-value fallback is applied; nonfinite inputs can propagate.
 * @note The horizontal longitude/easting axis must be regular. Geographic
 * latitude is clamped; UTM coordinates are clamped on both axes.
 * @note Ensure that the `ci` and `cw` arrays have sufficient memory allocated
 *       before calling this function.
 *
 * @author Lars Hoffmann
  * @ingroup mptrac_interpolation
 */
void intpol_met_time_3d(
  const met_t * met0,
  float array0[EX][EY][EP],
  const met_t * met1,
  float array1[EX][EY][EP],
  const double ts,
  const double p,
  const double lon,
  const double lat,
  double *var,
  int *ci,
  double *cw,
  const int init);

/**
 * @brief Interpolates meteorological data in 2D space and time.
 *
 * This function interpolates meteorological data in two dimensions
 * (longitude and latitude) and time. It calculates the interpolated
 * value based on the values provided at neighboring grid points and
 * performs interpolation both spatially and temporally.
 *
 * @param met0 Pointer to the meteorological data at time t0.
 * @param array0 2D array of meteorological data at time t0.
 * @param met1 Pointer to the meteorological data at time t1.
 * @param array1 2D array of meteorological data at time t1.
 * @param ts Model time [s since 2000-01-01 00:00 UTC].
 * @param lon Longitude [deg] or UTM easting [m].
 * @param lat Latitude [deg] or UTM northing [m].
 * @param var Pointer to store the interpolated value.
 * @param ci Array to store the calculated indices.
 * @param cw Array to store the weighting factors.
 * @param init Recompute indices and weights (1), or reuse them for the same location and grid (0).
 *
 * The function first performs spatial interpolation for both time
 * instances (t0 and t1) using the `intpol_met_space_2d` function. It
 * then calculates the weighting factor `wt` based on the time stamp
 * `ts`. Finally, it performs temporal interpolation using the
 * interpolated values at t0 and t1 along with the weighting factor to
 * compute the final interpolated value stored in `var`.  If either
 * spatial value is nonfinite, the value from the nearer timestamp is
 * returned, even if it is nonfinite (ties select met0).
 *
 * When both spatial values are finite, times outside the two meteorological
 * timestamps are linearly extrapolated, primarily to tolerate small boundary
 * excursions.
 *
 * @note Both snapshots must have matching grids and distinct, ordered times.
 * Spatial indices and weights calculated for met0 are reused for met1.
 * @note The horizontal longitude/easting axis must be regular. Geographic
 * latitude is clamped; UTM coordinates are clamped on both axes.
 * @note Ensure that the `ci` and `cw` arrays have sufficient memory allocated
 *       before calling this function.
 *
 * @author Lars Hoffmann
  * @ingroup mptrac_interpolation
 */
void intpol_met_time_2d(
  const met_t * met0,
  float array0[EX][EY],
  const met_t * met1,
  float array1[EX][EY],
  const double ts,
  const double lon,
  const double lat,
  double *var,
  int *ci,
  double *cw,
  const int init);

/**
 * @brief Interpolates tropopause data in 3D (latitude, longitude, and time).
 *
 * This function performs interpolation of tropopause data at a given
 * latitude, longitude, and time.  The interpolation can be performed
 * using trilinear interpolation only when method is 1 and all eight
 * neighboring samples are finite; otherwise nearest-neighbor sampling
 * is used, even if the selected sample is nonfinite. The population
 * standard deviation is computed from all finite neighboring samples,
 * independently of the interpolation method (zero if none are finite).
 *
 * @param time0 Time corresponding to the first data array `array0`.
 * @param array0 A 2D array of tropopause data at `time0`. The dimensions are `EX` by `EY`.
 * @param time1 Time corresponding to the second data array `array1`.
 * @param array1 A 2D array of tropopause data at `time1`. The dimensions are `EX` by `EY`.
 * @param lons Array of longitudes with `EX` elements.
 * @param lats Array of latitudes with `EY` elements.
 * @param nlon Number of longitudes.
 * @param nlat Number of latitudes.
 * @param time The specific time at which to interpolate the data.
 * @param lon The specific longitude at which to interpolate the data.
 * @param lat The specific latitude at which to interpolate the data.
 * @param method Interpolation method: `1` for linear interpolation if all samples are finite, otherwise nearest neighbor.
 * @param var Pointer to the variable where the interpolated value will be stored.
 * @param sigma Pointer to the variable where the standard deviation of the data points will be stored.
 *
 * @pre `array0` and `array1` must be 2D arrays of size `EX` by `EY`.
 * @pre `lons` must have at least `nlon` elements and `lats` must have at least `nlat` elements.
 *
 * @post `var` will contain the interpolated value.
 * @post `sigma` will contain the standard deviation of the data points used in the interpolation.
 *
 * @note The function adjusts the longitude to ensure it is within the range defined by `lons`.
 * @note This function uses the auxiliary functions `locate_reg`, `LIN`, and `NN` for locating indices and performing interpolation.
 *
 * @warning Ensure that `EX` and `EY` are defined appropriately to match the dimensions of `array0` and `array1`.
 *
 * @author Lars Hoffmann
  * @ingroup mptrac_interpolation
 */
void intpol_tropo_3d(
  const double time0,
  float array0[EX][EY],
  const double time1,
  float array1[EX][EY],
  const double lons[EX],
  const double lats[EY],
  const int nlon,
  const int nlat,
  const double time,
  const double lon,
  const double lat,
  const int method,
  double *var,
  double *sigma);

/**
 * @brief Converts Julian seconds to calendar date and time components.
 *
 * This function converts Julian seconds to calendar date and time
 * components, including year, month, day, hour, minute, and
 * second. It also calculates the fractional part of the seconds.
 *
 * @param jsec Seconds since 2000-01-01 00:00 UTC.
 * @param year Pointer to store the year.
 * @param mon Pointer to store the month.
 * @param day Pointer to store the day.
 * @param hour Pointer to store the hour.
 * @param min Pointer to store the minute.
 * @param sec Pointer to store the second.
 * @param remain Pointer to store the fractional part of seconds.
 *
 * The function initializes a time structure `t0` with a fixed
 * starting date and time. It then converts the Julian seconds to a
 * time_t type by adding the seconds to the epoch time. Next, it
 * converts the time_t value to a UTC time structure `t1`. Finally, it
 * extracts the year, month, day, hour, minute, and second components
 * from `t1` and calculates the fractional part of seconds, which is
 * stored in `remain`.
 *
 * @author Lars Hoffmann
  * @ingroup mptrac_utilities
 */
void jsec2time(
  const double jsec,
  int *year,
  int *mon,
  int *day,
  int *hour,
  int *min,
  int *sec,
  double *remain);

/**
 * @brief Calculates the kernel weight based on altitude and given kernel data.
 *
 * This function calculates the kernel weight based on altitude and
 * given kernel data. It takes arrays of altitudes (`kz`) and
 * corresponding weights (`kw`), the number of data points (`nk`), and
 * the current pressure (`p`) as input.
 *
 * @param kz Array of strictly increasing pressure altitudes [km].
 * @param kw Array of corresponding weights.
 * @param nk Number of data points.
 * @param p Pressure [hPa].
 * @return The calculated kernel weight.
 *
 * If the number of data points is less than 2 (`nk < 2`), the
 * function returns a default weight of 1.0.
 *
 * The function first computes the altitude `z` based on the current
 * pressure `p` using Z(p).  Then it checks whether `z` is outside the range of
 * altitudes in the kernel data.  If so, it returns the corresponding
 * weight at the nearest altitude boundary.  Otherwise, it
 * interpolates linearly between the two closest altitudes in the
 * kernel data to determine the weight at altitude `z`.
 *
 * @author Lars Hoffmann
  * @ingroup mptrac_diagnostics
 */
double kernel_weight(
  const double kz[EP],
  const double kw[EP],
  const int nk,
  const double p);

/**
 * @brief Calculates the moist adiabatic lapse rate in Kelvin per kilometer.
 *
 * This function calculates the moist adiabatic lapse rate in Kelvin
 * per kilometer from the given temperature (`t`) in Kelvin and water
 * vapor volume mixing ratio (`h2o`).
 *
 * @param t Temperature in Kelvin.
 * @param h2o Water vapor volume mixing ratio.
 * @return The moist adiabatic lapse rate in Kelvin per kilometer.
 *
 * The moist adiabatic lapse rate is calculated using the formula:
 *
 * \f[ \Gamma = \frac{{1000 \times g \times \left(a + L_v \times r \times T\right)}} {{C_{pd} \times a + L_v^2 \times r \times \epsilon}} \f]
 *
 * where:
 * - \f$ \Gamma \f$ is the lapse rate in Kelvin per kilometer.
 * - \f$ g \f$ is the acceleration due to gravity (constant).
 * - \f$ a = R_a \times T^2 \f$ is a term based on the gas constant for dry air and temperature squared.
 * - \f$ R_a \f$ is the gas constant for dry air.
 * - \f$ T \f$ is the temperature in Kelvin.
 * - \f$ L_v \f$ is the latent heat of vaporization.
 * - \f$ r = \frac{{S_h(h_2o)}}{{1 - S_h(h_2o)}} \f$ is a term based on the water vapor mixing ratio.
 * - \f$ S_h(h_2o) \f$ is the specific humidity approximation computed by SH(h2o).
 * - \f$ C_{pd} \f$ is the specific heat of dry air at constant pressure.
 * - \f$ \epsilon \f$ is the ratio of the gas constants for dry air and water vapor.
 *
 * The constants used in the calculation are defined externally:
 * - \f$ g \f$: Acceleration due to gravity (constant).
 * - \f$ R_a \f$: Gas constant for dry air.
 * - \f$ L_v \f$: Latent heat of vaporization.
 * - \f$ C_{pd} \f$: Specific heat of dry air at constant pressure.
 * - \f$ \epsilon \f$: Ratio of the gas constants for dry air and water vapor.
 *
 * @see [Wikipedia - Lapse rate](https://en.wikipedia.org/wiki/Lapse_rate)
 *
 * @author Lars Hoffmann
  * @ingroup mptrac_meteorology
 */
double lapse_rate(
  const double t,
  const double h2o);

/**
 * @brief Defines pressure levels for meteorological data.
 *
 * This function defines pressure levels for meteorological data based
 * on the given control structure (`ctl`).  Pressure levels are
 * defined differently based on the value of `met_press_level_def` in
 * `ctl`.
 *
 * @param ctl Control structure containing information about pressure level definitions.
 *
 * The function determines the number of pressure levels (`met_np`)
 * and the corresponding pressure values (`met_p`) based on the value
 * of `met_press_level_def` in the control structure `ctl`. It initializes
 * the `met_np` and `met_p` fields accordingly.
 *
 * @note Valid values for `met_press_level_def` are:
 * - 3: Define 147 pressure levels.
 * - 4: Define 101 pressure levels.
 * - 5: Define 62 pressure levels.
 * - 6: Define 137 pressure levels.
 * - 7: Define 59 pressure levels.
 * Values 0, 1, and 2 are disabled and any other value will result in
 * an error message.
 *
 * @author Jan Clemens
  * @ingroup mptrac_meteorology
 */
void level_definitions(
  ctl_t * ctl);

/**
 * @brief Locate the index of the interval containing a given value in a sorted array.
 *
 * This function locates the index of the interval containing a given
 * value in a sorted array.  It uses a binary search algorithm to
 * efficiently find the interval.
 *
 * @param xx Pointer to the sorted array.
 * @param n Size of the array.
 * @param x Value to be located.
 * @return Lower array index of the bracketing interval, in [0, n-2].
 *
 * The function assumes that the array `xx` is strictly monotonic (ascending or descending), with at least two elements.  It returns the index of the interval where the value `x` is
 * located.  If the value `x` is outside the range of the array, the
 * function returns the index of the closest interval.
 *
 * @author Lars Hoffmann
  * @ingroup mptrac_interpolation
 */
int locate_irr(
  const double *xx,
  const int n,
  const double x);

/**
 * @brief Locate the index of the interval containing a given value in an irregularly spaced array.
 *
 * This function performs a binary search to locate the interval in the array `xx` such that 
 * `xx[ig] <= x < xx[ig + 1]` for ascending arrays, or
 * `xx[ig] >= x > xx[ig + 1]` for descending arrays. If the value `x` lies within the interval specified by the initial 
 * guess index `ig`, the function returns `ig`. Otherwise, it searches the array to find the correct interval.
 *
 * @param xx Pointer to the array of floats representing the irregularly spaced intervals. 
 *           The array must be of size `n`.
 * @param n The number of elements in the array `xx`.
 * @param x The value to locate within the intervals of the array `xx`.
 * @param ig The initial guess index in [0, n-2]. If the guessed interval contains `x`, 
 *           the function returns `ig` directly.
 * 
 * @return The lower array index of the bracketing interval (ascending or descending). If `x` is out of bounds, 
 *         it returns the index of the closest interval.
 *
 * @note The function assumes that the array `xx` contains at least two elements.
 * @note The function can handle both increasing and decreasing sequences in the array `xx`.
 *
 * @warning The behavior is undefined if the array `xx` is not sorted in either increasing or 
 *          decreasing order, or if it contains less than two elements.
 *
 * @author Lars Hoffmann
  * @ingroup mptrac_interpolation
 */
int locate_irr_float(
  const float *xx,
  const int n,
  const double x,
  const int ig);

/**
 * @brief Locate the index of the interval containing a given value in a regular grid.
 *
 * This function locates the index of the interval containing a given
 * value in a regular grid.  It calculates the index based on the
 * spacing between grid points and the value to be located.
 *
 * @param xx Pointer to the array representing the regular grid.
 * @param n Size of the grid (number of grid points).
 * @param x Value to be located.
 * @return Index of the interval containing the value `x`.
 *
 * The function assumes that the array `xx` represents a regular grid
 * with at least two equally spaced, strictly monotonic points.  It calculates the index of the
 * interval where the value `x` is located based on the spacing
 * between grid points.  If the value `x` is outside the range of the
 * grid, the function returns the index of the closest interval.
 *
 * @author Lars Hoffmann
  * @ingroup mptrac_interpolation
 */
int locate_reg(
  const double *xx,
  const int n,
  const double x);

/**
 * @brief Locate the four vertical indices of a box for a given vertical coordinate value.
 *
 * This function locates the vertical indices corresponding to a given
 * height in a 3D irregular grid.  It calculates the indices based on
 * the specified longitude and latitude indices of the grid.
 *
 * @param profiles 3D array representing the irregular grid.
 * @param np Size of the profile (number of data points).
 * @param lon_ap_ind Index of the longitude.
 * @param lat_ap_ind Index of the latitude.
 * @param alt_ap Vertical coordinate value in the same units as profiles.
 * @param ind Output array of four bracketing indices in corner order (x,y),
 *           (x+1,y), (x,y+1), (x+1,y+1).
 *
 * The function calculates the indices corresponding to the specified
 * height in the 3D irregular grid. It stores the resulting indices
 * in the array pointed to by `ind`. The indices are calculated based
 * on the specified longitude and latitude indices of the grid.
 *
 * @author Lars Hoffmann
  * @ingroup mptrac_interpolation
 */
void locate_vert(
  float profiles[EX][EY][EP],
  const int np,
  const int lon_ap_ind,
  const int lat_ap_ind,
  const double alt_ap,
  int *ind);

/**
 * @brief Advances particle positions using different advection schemes.
 *
 * This function updates particle positions using omega, zeta tendency, or eta
 * tendency as the vertical velocity, according to `advect_vert_coord`.
 * The advection is performed over a number of integration nodes, using meteorological
 * data interpolated in time and space.
 *
 * @param[in] ctl Pointer to the control structure containing configuration settings.
 * @param[in] cache Pointer to the cache structure storing precomputed time step values.
 * @param[in] met0 Pointer to the meteorological data structure at the initial time.
 * @param[in] met1 Pointer to the meteorological data structure at the next time step.
 * @param[in,out] atm Pointer to the atmospheric data structure containing particle states.
 *
 * @details
 * - Modes 0 and 2 use omega on pressure and native model levels, respectively.
 * - Modes 1 and 3 integrate zeta and eta tendencies on native model levels.
 * - The function interpolates meteorological data either on pressure levels or model levels.
 * - The advection scheme supports Euler and explicit midpoint integration.
 * - The function updates longitude and latitude; modes 0 and 2 update pressure
 *   directly, while modes 1 and 3 convert the updated coordinate to pressure.
 *
 * @author Lars Hoffmann
 * @author Jan Clemens
  * @ingroup mptrac_transport
 */
void module_advect(
  const ctl_t * ctl,
  const cache_t * cache,
  met_t * met0,
  met_t * met1,
  atm_t * atm);

/**
 * @brief Initializes the advection module by setting up pressure fields.
 * 
 * This function initializes the advection module, setting up the air parcel pressure
 * to be consistent with the given zeta vertical coordinate.
 * It utilizes meteorological data from two time steps and interpolates
 * the pressure values accordingly.
 * 
 * @param ctl   Pointer to the control structure containing configuration flags.
 * @param cache Pointer to the cache structure for temporary data and random numbers.
 * @param met0  Pointer to the initial meteorological data structure.
 * @param met1  Pointer to the final meteorological data structure.
 * @param atm   Pointer to the air parcel data structure.
 * 
 * @details
 * The function performs the following operations:
 * - Sets up a timer labeled "MODULE_ADVECT_INIT" within the "PHYSICS" category.
 * - If `ctl->advect_vert_coord == 1`, it initializes
 *   the pressure fields to be consistent with the zeta coordinate using 4D interpolation.
 * - Initial particle times must be identical; `mptrac_init` checks this once.
 * 
 * @author Jan Clemens
  * @ingroup mptrac_transport
 */
void module_advect_init(
  const ctl_t * ctl,
  const cache_t * cache,
  met_t * met0,
  met_t * met1,
  atm_t * atm);

/**
 * @brief Apply boundary conditions to particles based on meteorological and climatological data.
 *
 * This function applies boundary conditions to particles based on
 * specified criteria, including latitude, pressure, surface layer
 * parameters, and climatological data. It loops over each particle
 * and checks whether it satisfies the specified boundary
 * conditions. If a particle satisfies the conditions, its properties
 * such as mass, volume mixing ratio, and the age-of-air reference
 * timestamp are updated accordingly.
 *
 * It checks for quantity flags to determine which properties need to
 * be updated. If the latitude or pressure of a particle falls outside
 * the specified ranges, it skips the particle. It also considers
 * surface layer parameters such as surface pressure, height, zeta
 * range, and planetary boundary layer. If a particle is within the
 * specified surface layer boundaries, its properties are updated
 * accordingly.
 *
 * The function updates properties such as mass and volume mixing
 * ratio if the corresponding flags are set. It retrieves volume
 * mixing ratio values for various trace gases (e.g., CFC-10, CFC-11, CFC-12,
 * N2O, SF6) from climatological time series data and updates the
 * particle properties accordingly. Additionally, it resets `aoa` to the
 * current particle time [s since 2000-01-01 00:00 UTC]. Elapsed age is
 * observation time minus this reference timestamp.
 *
 *
 * Only particles with nonzero individual timesteps participate. Prescribed
 * mass and VMR may include a linear trend in absolute model time.
 * @param ctl Pointer to the control structure containing simulation parameters.
 * @param cache Pointer to the cache structure for temporary data and random numbers.
 * @param clim Pointer to the climatological data structure containing time series data.
 * @param met0 Pointer to the meteorological data structure at the initial time step.
 * @param met1 Pointer to the meteorological data structure at the next time step.
 * @param atm Pointer to the atmospheric data structure containing particle information.
 *
 * @author Lars Hoffmann
 * @author Mingzhao Liu
  * @ingroup mptrac_transport
 */
void module_bound_cond(
  const ctl_t * ctl,
  const cache_t * cache,
  const clim_t * clim,
  met_t * met0,
  met_t * met1,
  atm_t * atm);

/**
 * @brief Computes gridded chemical tracer concentrations (volume mixing ratio)
 *        from individual air parcel mass data and assigns them back to the parcels.
 *
 * This function aggregates the mass of tracer particles onto a 3D chemical grid
 * (longitude × latitude × altitude), accounting for either single or ensemble
 * simulations depending on `ctl->nens`. It then interpolates meteorological
 * temperature fields and computes volume mixing ratios, storing them in the
 * specified tracer quantity (e.g., `ctl->qnt_Cx`).
 *
 * Missing mass or Cx quantity indices cause an early return. A nonpositive
 * molar mass or a projected meteorological grid causes a fatal error.
 * Aggregation is rank-local; particles excluded by the time window, grid,
 * timestep or ensemble selection retain their previous Cx value.
 *
 * Parallelization is supported via OpenMP or OpenACC.
 *
 * @param[in]  ctl   Pointer to the control structure containing configuration
 *                   parameters, including grid dimensions, tracer indices, and
 *                   simulation mode.
 * @param[in]  cache Pointer to individual particle timesteps; zero-step
 *                   particles are excluded from the chemistry grid.
 * @param[in]  met0  Pointer to the meteorological data at the beginning of the
 *                   interpolation interval.
 * @param[in]  met1  Pointer to the meteorological data at the end of the
 *                   interpolation interval.
 * @param[in,out] atm Pointer to the atmospheric state, including parcel
 *                    coordinates, time, mass, and output tracer fields.
 * @param[in]  t     Central time step used for output and interpolation.
 *
 * @note
 * - Requires `ctl->molmass > 0`, and `ctl->qnt_m` and `ctl->qnt_Cx` to be set.
 * - Uses ensemble mode if `ctl->nens > 0` and assigns each parcel to its
 *   ensemble member via `ctl->qnt_ens`.
 * - Grid box volume mixing ratios are computed assuming ideal gas law and a
 *   layered spherical grid.
 * - The output quantity `qnt_Cx` is a dimensionless mole fraction, not ppbv.
 *
 * @see intpol_met_time_3d()
 * @see P(), Z(), RHO()
 * @see ARRAY_3D macro
 *
 * @author Mingzhao Liu
 * @author Lars Hoffmann
  * @ingroup mptrac_chemistry
 */
void module_chem_grid(
  const ctl_t * ctl,
  const cache_t * cache,
  met_t * met0,
  met_t * met1,
  atm_t * atm,
  const double t);

/**
 * @brief Initializes the chemistry modules by setting atmospheric composition.
 * 
 * This function initializes various chemical components of the
 * atmosphere using meteorological data and climatological
 * information. It interpolates and sets values for water vapor (H2O),
 * ozone (O3), and several radical species such as OH, HO2, H2O2, and
 * O1D for each air parcel.
 * 
 * @param ctl   Pointer to the control structure containing quantity flags.
 * @param cache Pointer to the cache structure for temporary data and random numbers.
 * @param clim  Pointer to the climatology structure containing climatological data.
 * @param met0  Pointer to the initial meteorological data structure.
 * @param met1  Pointer to the final meteorological data structure.
 * @param atm   Pointer to the air parcel data structure.
 * 
 * @details
 * The function uses OpenMP or OpenACC and initializes all particles,
 * including those with zero individual timestep. Climatologies use the
 * configured geographic reference latitude for UTM grids.  It performs the following steps:
 * - Interpolates H2O and O3 data from meteorological input if the
 *   respective quantity flags (ctl->qnt_Ch2o and ctl->qnt_Co3) are set.
 * - Sets the concentrations of OH, HO2, H2O2, and O1D using
 *   climatological data if the respective quantity flags are set.
 *
 * @author Mingzhao Liu
  * @ingroup mptrac_chemistry
 */
void module_chem_init(
  const ctl_t * ctl,
  const cache_t * cache,
  const clim_t * clim,
  met_t * met0,
  met_t * met1,
  atm_t * atm);

/**
 * @brief Performs convective mixing of atmospheric particles.
 *
 * Randomly redistributes particle pressure within a PBL or CAPE/EL column.
 * Draws uniformly between the endpoint p/T values and maps the draw linearly
 * back to pressure, which is equivalent to uniform pressure sampling for
 * distinct endpoint p/T values. Persistent turbulent velocities are not reset.
 * A positive CIN threshold additionally limits ECP to columns with CIN at
 * or below that threshold. ECP requires a finite EL pressure above the
 * surface; PBL-only redistribution does not require EL. Particles with
 * zero individual timestep are skipped. Particle number and tracer mass
 * are not directly changed.
 *
 * @param[in] ctl     Pointer to the control structure with simulation settings.
 * @param[in,out] cache Pointer to the cache structure for temporary data and random numbers.
 * @param[in] met0 Pointer to the earlier meteorological data.
 * @param[in] met1 Pointer to the later meteorological data.
 * @param[in,out] atm  Pointer to the atmospheric data structure with particle properties.
 *
 * @author Lars Hoffmann
  * @ingroup mptrac_mixing
 */
void module_convection(
  const ctl_t * ctl,
  cache_t * cache,
  met_t * met0,
  met_t * met1,
  atm_t * atm);

/**
 * @brief Perform domain decomposition and exchange particles between MPI ranks.
 *
 * This routine redistributes atmospheric particles across MPI processes
 * according to the current spatial domain decomposition so that each
 * process owns the particles located inside its subdomain.
 *
 * The routine performs the following steps:
 * 1. Determine the destination subdomain for each particle.
 * 2. With DD_EXCHANGE_MODE=0, use the original sort/push path; with mode 1,
 *    pack outgoing particles and compact retained particles without sorting.
 * 3. Convert particle data from the atmospheric structure-of-arrays
 *    representation into a temporary particle buffer
 *    (array-of-structures).
 * 4. Exchange particles between MPI ranks according to their destination
 *    rank.
 * 5. Convert the received particle data back into the atmospheric
 *    structure-of-arrays representation.
 *
 * A temporary particle buffer is maintained locally and resized
 * dynamically when necessary to hold outgoing or incoming particles.
 * After the communication step, the atmospheric particle arrays are
 * updated to contain only the particles owned by the current MPI rank.
 *
 * @param[in]     t     Current simulation time in seconds since 2000-01-01.
 * @param[in]     ctl   Control structure containing simulation settings
 *                      and quantity indices.
 * @param[in,out] cache Cache structure used for temporary particle data
 *                      during data layout transformations.
 * @param[in,out] dd    Domain decomposition structure containing grid
 *                      metadata and auxiliary buffers.
 * @param[in,out] atm   Atmospheric particle state. Particle ownership
 *                      and particle arrays are updated in place.
 * @param[in]     met   Pointer to the meteorological data used for
 *                      subdomain assignment and sorting.
 *
 * @note
 * - This routine is available only when MPTRAC is compiled with domain
 *   decomposition support (`DD`) and MPI enabled.
 * - Particle exchange is performed using MPI collective communication.
 *
 * @author Jan Clemens
 * @author Lars Hoffmann
  * @ingroup mptrac_parallel
 */
void module_dd(
  double t,
  const ctl_t * ctl,
  cache_t * cache,
  dd_t * dd,
  atm_t * atm,
  met_t ** met);

/**
 * @brief Simulate exponential decay processes for atmospheric particles.
 *
 * This function simulates decay processes for atmospheric particles
 * based on their mass or volume mixing ratio. It loops over each
 * particle and calculates the decay rate using weighting factors for
 * tropospheric and stratospheric lifetimes.  Exponential decay is
 * then calculated, and the mass or volume mixing ratio of particles
 * is updated accordingly. Loss rates can also be calculated and
 * updated based on the decay process.
 *
 * The function checks for quantity flags to ensure that mass or
 * volume mixing ratio data is available. It then calculates the
 * weighting factor based on the particle's location in the atmosphere
 * and sets the lifetime accordingly. Exponential decay is calculated
 * using the time step and the lifetime, and the particle's mass or
 * volume mixing ratio is updated. Loss rates can also be updated
 * based on the decay process.
 *
 *
 * The lifetime, not the decay rate, is linearly blended using the
 * climatological tropopause weight. The exponential uses the signed particle
 * timestep, so backward steps mathematically reverse the loss. Both mass and
 * VMR are updated if present; mass-loss and loss-rate diagnostics are updated
 * only when mass is available.
 * @param ctl Pointer to the control structure containing simulation parameters.
 * @param cache Pointer to the cache structure for temporary data and random numbers.
 * @param clim Pointer to the climate data structure containing atmospheric data.
 * @param atm Pointer to the atmospheric data structure containing particle information.
 *
 * @author Lars Hoffmann
  * @ingroup mptrac_chemistry
 */
void module_decay(
  const ctl_t * ctl,
  const cache_t * cache,
  const clim_t * clim,
  atm_t * atm);

/**
 * @brief Simulate mesoscale diffusion for atmospheric particles.
 *
 * This function simulates mesoscale diffusion for atmospheric
 * particles, including horizontal and vertical wind fluctuations. It
 * calculates standard deviations of local wind data and temporal
 * correlations for mesoscale fluctuations. Mesoscale wind
 * fluctuations are then calculated based on the provided random
 * numbers and turbulence parameters. The particle positions are
 * updated accordingly.
 *
 * The function loops over each particle and calculates indices for
 * interpolation of wind data. It then computes standard deviations of
 * local wind data and temporal correlations for mesoscale
 * fluctuations. Based on the turbulence parameters and provided
 * random numbers, it calculates horizontal and vertical mesoscale
 * wind fluctuations. Finally, it updates the particle positions based
 * on the calculated wind fluctuations.
 *
 *
 * The stochastic correlation uses the absolute particle timestep; displacement
 * uses the signed timestep. Persistent wind perturbations in cache are updated.
 * @param ctl Pointer to the control structure containing simulation parameters.
 * @param cache Pointer to the cache structure for temporary data and random numbers.
 * @param met0 Pointer to the meteorological data structure at the current time step.
 * @param met1 Pointer to the meteorological data structure at the next time step.
 * @param atm Pointer to the atmospheric data structure containing particle information.
 *
 * @note Control parameters `TURB_MESOX` and `TURB_MESOZ` define the 
 * subgrid-scale velocity standard deviations as a fraction of the local
 * grid-scale standard deviations (16 values from two meteorological snapshots). 
 * Stohl et al. (2005) recommend a default value of 0.16 for both 
 * parameters, providing a standard approach for turbulence representation. 
 * However, recent findings by Bakels et al. (2024) suggest disabling this 
 * approach to improve model accuracy under certain conditions. It is advised 
 * to evaluate the applicability of these recommendations based on the specific 
 * simulation context and objectives.
 *
 * @author Lars Hoffmann
  * @ingroup mptrac_mixing
 */
void module_diff_meso(
  const ctl_t * ctl,
  cache_t * cache,
  const met_t * met0,
  const met_t * met1,
  atm_t * atm);

/**
 * @brief Computes particle diffusion within the planetary boundary layer (PBL).
 *
 * This function handles the effects of turbulence on particles within
 * the PBL. It calculates turbulent velocity variances, Lagrangian
 * timescales, and updates particle positions and perturbations based
 * on random fluctuations and boundary layer physics. This module adapts
 * the approach of Ryall and Maryon (1998) and Stohl et al. (2005).
 *
 *
 * Invalid PBL layers and pathological turbulence states are skipped. Vertical
 * motion is reflected at the surface and PBL top; persistent turbulent
 * velocities are cleared for active particles above the PBL.
 * @param ctl    Pointer to the control structure containing model settings.
 * @param cache  Pointer to the cache structure for temporary data and random numbers.
 * @param met0   Pointer to the meteorological data structure for the current timestep.
 * @param met1   Pointer to the meteorological data structure for the next timestep.
 * @param atm    Pointer to the atmospheric data structure containing particle states.
 *
 * The function:
 * - Generates random numbers in the existing cache using module_rng().
 * - Loops over all particles to compute their behavior within the boundary layer.
 * - Distinguishes neutral, unstable and stable regimes using the Monin-Obukhov length.
 * - Calculates turbulent velocity variances (`sig_u`, `sig_w`), their vertical derivatives, 
 *   and Lagrangian timescales (`tau_u`, `tau_w`).
 * - Updates particle velocity perturbations and positions using turbulent diffusion equations.
 * - Uses ensemble-wide substeps of at most `DT_PBL` seconds, preserving each
 *   particle's signed individual timestep and refreshing random numbers each substep.
 *
 * The function uses OpenACC directives for GPU acceleration.
 * 
 * @note The function handles edge cases like zero diffusivity and imposes minimum
 *       limits on calculated values to ensure stability.
 *
 * @warning Ensure that all input pointers are properly initialized and accessible 
 *          before calling this function.
 *
 * @author Lars Hoffmann
  * @ingroup mptrac_mixing
 */
void module_diff_pbl(
  const ctl_t * ctl,
  cache_t * cache,
  met_t * met0,
  met_t * met1,
  atm_t * atm);

/**
 * @brief Applies turbulent diffusion processes to atmospheric particles.
 *
 * This function calculates and applies turbulent diffusion effects, including 
 * horizontal and vertical diffusion, as well as vertical mixing in the planetary 
 * boundary layer (PBL), to a set of atmospheric particles based on input parameters 
 * and environmental conditions.
 *
 * @param[in] ctl  Pointer to the control structure containing simulation parameters.
 * @param[in,out] cache Pointer to the cache structure for temporary data and random numbers.
 * @param[in] clim Pointer to the climate structure containing climatological data.
 * @param[in,out] met0 Pointer to the meteorological data structure for the initial timestep.
 * @param[in,out] met1 Pointer to the meteorological data structure for the next timestep.
 * @param[in,out] atm  Pointer to the atmospheric structure containing particle data.
 *
 * @details
 * The function performs the following operations:
 * * - Generates random numbers for simulating diffusion effects.
 * - Loops over atmospheric particles to compute and apply:
 *   - Horizontal turbulent diffusion, based on prescribed diffusivity values.
 *   - Vertical turbulent diffusion, using vertical diffusivity values.
 *
 * Random draws use the existing cache. The displacement uses the absolute
 * particle timestep; vertical diffusion includes a well-mixed drift from
 * a centered finite difference of vertical diffusivity. With Hanna PBL
 * diffusion enabled, particles starting above the PBL are reflected at its
 * top and the model top when a trial vertical displacement crosses a boundary.
 *
 * Turbulent diffusivity parameters are derived from control inputs and weighted 
 * based on atmospheric layer influences (PBL, troposphere, stratosphere).
 *
 * @note
 * - Control parameters `TURB_DX_PBL`, `TURB_DX_TROP`, `TURB_DX_STRAT`, `TURB_DZ_PBL`, `TURB_DZ_TROP`, and `TURB_DZ_STRAT` define horizontal and vertical
 *   diffusivities (in units of m**2 s**-1) in the PBL, troposphere, and stratosphere, respectively.
 * - Control parameter `TURB_PBL_SCHEME` activates an optional PBL-specific closure scheme. If a PBL scheme is active, the fixed-K module is only applied outside the PBL.
 * - Apply the following settings to reproduce Stohl et al. (2005):
 *       TURB_DX_PBL = 50
 *       TURB_DX_TROP = 50
 *       TURB_DX_STRAT = 0
 *       TURB_DZ_PBL = 0
 *       TURB_DZ_TROP = 0
 *       TURB_DZ_STRAT = 0.1
 *       TURB_MESOX = 0.16
 *       TURB_MESOZ = 0.16
 *       TURB_PBL_SCHEME = 0
 * - Apply the following setting to reproduce Maryon et al. (1991) and Ryall et al. (1998):
 *       TURB_DX_PBL = 5300
 *       TURB_DX_TROP = 1325
 *       TURB_DX_STRAT = 1325
 *       TURB_DZ_PBL = 0
 *       TURB_DZ_TROP = 1.5
 *       TURB_DZ_STRAT = 1.5
 *       TURB_MESOX = 0
 *       TURB_MESOZ = 0
 *       TURB_PBL_SCHEME = 1
 *
 * @author Lars Hoffmann
  * @ingroup mptrac_mixing
 */
void module_diff_turb(
  const ctl_t * ctl,
  cache_t * cache,
  const clim_t * clim,
  met_t * met0,
  met_t * met1,
  atm_t * atm);

/**
 * @brief Simulate dry deposition of atmospheric particles.
 *
 * Mode 1 uses a prescribed deposition velocity; mode 2 calculates aerosol
 * velocity with sedi() from particle pressure, temperature, radius, and
 * density. Within the geometric surface layer, mass and volume mixing ratio
 * follow exponential loss using each particle's signed timestep. Negative
 * timesteps mathematically reverse the loss. Invalid local surface pressure
 * leaves the particle unchanged.
 *
 *
 * The surface-layer pressure threshold is ps * exp(-DRY_DEPO_DZ / (1000 * H0)),
 * using the model's pressure-altitude relation. Mass-loss and loss-rate diagnostics
 * are updated only if the mass quantity is configured.
 *
 * @param ctl Pointer to the control structure containing simulation parameters.
 * @param cache Pointer to the cache structure for temporary data and random numbers.
 * @param met0 Pointer to the meteorological data structure at the current time step.
 * @param met1 Pointer to the meteorological data structure at the next time step.
 * @param atm Pointer to the atmospheric data structure containing particle information.
 *
 * @author Lars Hoffmann
  * @ingroup mptrac_chemistry
 */
void module_dry_depo(
  const ctl_t * ctl,
  const cache_t * cache,
  met_t * met0,
  met_t * met1,
  atm_t * atm);

/**
 * @brief Apply aqueous H2O2 oxidation of SO2 in liquid cloud water.
 *
 * This function reduces the transported SO2 mass or VMR using a
 * pseudo-first-order aqueous oxidation rate. It uses prescribed H2O2
 * climatology, SO2 solubility and dissociation, and liquid cloud and
 * rain water. H2O2 itself is not updated.
 *
 *
 * Only geographic grids are supported. The Cx correction is applied only
 * for SO2 or unspecified SPECIES. Invalid meteorological or chemical inputs
 * and nonfinite exponential factors leave the particle unchanged. The loss
 * uses the signed particle timestep.
 *
 * @param ctl Pointer to the control structure containing simulation parameters.
 * @param cache Pointer to the cache structure for temporary data and random numbers.
 * @param clim Pointer to the climatological data structure.
 * @param met0 Pointer to the first meteorological data structure.
 * @param met1 Pointer to the second meteorological data structure.
 * @param atm Pointer to the atmospheric data structure containing particle information.
 *
 * @note The function assumes that the necessary control structure (ctl), climatological
 *       data structure (clim), meteorological data structures (met0, met1), and atmospheric
 *       data structure (atm) have been initialized and are accessible.
 * @note Positive liquid cloud water or rain water activates this SO2-specific
 *       approximation. Its optional high-concentration correction uses the
 *       dimensionless SO2 mole fraction stored in `Cx`.
 * @note The aqueous reaction coefficient uses
 *       k(T) = k(298.15 K) exp[-E/R (1/T - 1/298.15 K)].
 * @note If the particle has a quantity flag for either mass (ctl->qnt_m) or volume mixing
 *       ratio (ctl->qnt_vmr), the function updates the quantity based on the exponential decay.
 * @note If both mass and loss-rate quantities are configured, the function
 *       accumulates the reaction rate coefficient in the loss-rate diagnostic.
 *
 * @author Mingzhao Liu
  * @ingroup mptrac_chemistry
 */
void module_h2o2_chem(
  const ctl_t * ctl,
  const cache_t * cache,
  const clim_t * clim,
  met_t * met0,
  met_t * met1,
  atm_t * atm);

/**
 * @brief Initialize the isosurface module based on atmospheric data.
 *
 * This function initializes the isosurface module based on the
 * atmospheric data provided. It calculates the reference pressure, density,
 * or potential temperature at particle release. A reference may be saved
 * before first activation when the loaded meteorological pair brackets the
 * release time. Additionally, it can read balloon
 * pressure data from a file if specified in the control
 * structure. For modes 1-3 the reference is stored in the `iso_var`
 * particle quantity; mode 4 stores a shared pressure series in the cache.
 *
 * @param ctl Pointer to the control structure containing simulation parameters.
 * @param met0 Pointer to the meteorological data structure at the current time step.
 * @param met1 Pointer to the meteorological data structure at the next time step.
 * @param atm Pointer to the atmospheric data structure containing particle information.
 * @param cache Pointer to the cache structure for the shared balloon series.
 * @param initial Whether this is the initial model step (before timesteps are set).
 * @param model_t Current model time [s].
 *
 * @author Lars Hoffmann
  * @ingroup mptrac_transport
 */
void module_isosurf_init(
  const ctl_t * ctl,
  cache_t * cache,
  met_t * met0,
  met_t * met1,
  atm_t * atm,
  const int initial,
  const double model_t);

/**
 * @brief Apply the isosurface module to adjust atmospheric properties.
 *
 * This function applies the isosurface module to adjust atmospheric
 * properties based on the initialized particle quantity or balloon cache. It
 * interpolates and restores atmospheric pressure, density, or
 * potential temperature according to the specified isosurface mode in
 * the control structure.
 *
 *
 * Mode 2 restores pressure using the stored p/T ratio and locally interpolated
 * temperature; mode 3 restores pressure from stored potential temperature.
 * Both skip uninitialized particles. Mode 4 linearly interpolates the shared
 * balloon pressure series, holding endpoint values outside its time range.
 * The module does not require a nonzero particle timestep.
 * @param ctl Pointer to the control structure containing simulation parameters.
 * @param cache Pointer to the cache structure for temporary data and random numbers.
 * @param met0 Pointer to the meteorological data structure at the current time step.
 * @param met1 Pointer to the meteorological data structure at the next time step.
 * @param atm Pointer to the atmospheric data structure containing particle information.
 *
 * @author Lars Hoffmann
  * @ingroup mptrac_transport
 */
void module_isosurf(
  const ctl_t * ctl,
  const cache_t * cache,
  met_t * met0,
  met_t * met1,
  atm_t * atm);

/*! KPP chemistry module. */
/**
 * @brief Simulate chemical reactions using the Kinetic PreProcessor (KPP) integration scheme.
 *
 * This function simulates chemical reactions using the Kinetic
 * PreProcessor (KPP) integration scheme for atmospheric particles. It
 * loops over each particle in the atmospheric data structure and
 * integrates chemical reactions over a specified time step using the
 * Rodas3 Rosenbrock solver, with scalar relative tolerance 1e-3 and
 * absolute tolerance 1.0 in the solver's concentration units.
 *
 * @param ctl Pointer to the control structure containing simulation parameters.
 * @param cache Pointer to the cache structure for temporary data and random numbers.
 * @param clim Pointer to the climatological data structure.
 * @param met0 Pointer to the first meteorological data structure.
 * @param met1 Pointer to the second meteorological data structure.
 * @param atm Pointer to the atmospheric data structure containing particle information.
 *
 * @note The function initializes a timer to measure the execution time of the chemical simulation.
 * @note Particles with a zero individual time step are skipped. Other particles
 *       are integrated over ctl->dt_kpp, regardless of timestep sign or a
 *       release within the KPP interval.
 * @note KPP initialization converts mixing ratios to molecular number densities.
 *       Results are written back only after a successful solver step with a
 *       finite, nonnegative SO2 concentration and finite values for all
 *       integrated species.
 *
 * @author Mingzhao Liu
  * @ingroup mptrac_chemistry
 */
void module_kpp_chem(
  ctl_t * ctl,
  cache_t * cache,
  clim_t * clim,
  met_t * met0,
  met_t * met1,
  atm_t * atm);

/**
 * @brief Update atmospheric properties using meteorological data.
 *
 * This function updates atmospheric properties based on
 * meteorological data interpolated between two time steps. It
 * calculates various atmospheric quantities such as pressure,
 * temperature, wind speed, humidity, etc., and updates the
 * corresponding fields in the atmospheric data structure.
 *
 * @param ctl Pointer to the control structure containing simulation parameters.
 * @param cache Pointer to the cache structure for temporary data and random numbers.
 * @param clim Pointer to the climate data structure containing climatological data.
 * @param met0 Pointer to the meteorological data structure at the current time step.
 * @param met1 Pointer to the meteorological data structure at the next time step.
 * @param atm Pointer to the atmospheric data structure containing particle information.
 *
 * @author Lars Hoffmann
  * @ingroup mptrac_meteorology
 */
void module_meteo(
  const ctl_t * ctl,
  const cache_t * cache,
  const clim_t * clim,
  met_t * met0,
  met_t * met1,
  atm_t * atm);

/**
 * @brief Update atmospheric properties through interparcel mixing.
 *
 * This function updates atmospheric properties by performing
 * interparcel mixing based on the given meteorological and
 * climatological data. It calculates the indices of grid boxes and
 * performs mixing for various quantities such as mass, volume mixing
 * ratio, and other chemical species concentrations. Only particles
 * with nonzero individual time steps participate. Geographic mixing
 * boxes are evaluated locally on each MPI rank.
 *
 *
 * Mixing is evaluated separately per ensemble when ensembles are enabled.
 * The relaxation fraction uses the configured mixing interval (or DT_MOD),
 * not the individual timestep. The tropospheric and stratospheric inverse
 * timescales are blended using the climatological tropopause weight.
 * @param ctl Pointer to the control structure containing simulation parameters.
 * @param cache Pointer to the cache structure containing individual time steps.
 * @param clim Pointer to the climate data structure containing climatological data.
 * @param atm Pointer to the atmospheric data structure containing particle information.
 * @param t Time at which mixing is performed.
 *
 * @author Mingzhao Liu
 * @author Lars Hoffmann
  * @ingroup mptrac_mixing
 */
void module_mixing(
  const ctl_t * ctl,
  const cache_t * cache,
  const clim_t * clim,
  atm_t * atm,
  const double t);

/**
 * @brief Perform subgrid-scale interparcel mixing of a given quantity.
 *
 * This function computes the mixing-parameter-weighted mean of a specified
 * quantity within each subgrid box (and optionally for each ensemble member)
 * and applies a mixing adjustment to particle values based on the computed
 * local mean. The weighted mean conserves the unweighted sum of the quantity
 * within each rank-local box and ensemble when the mixing parameter varies
 * between particles. Air-mass-weighted conservation requires additional
 * assumptions about the mass represented by each particle.
 *
 * The mixing accounts for differences in tropospheric and stratospheric mixing
 * via a weighted parameterization. It supports both ensemble and non-ensemble
 * modes using the `use_ensemble` flag.
 *
 * @param[in] ctl            Pointer to control/configuration structure.
 * @param[in,out] atm        Pointer to atmospheric state (includes particles).
 * @param[in] ixs            Array of x-grid indices for each particle.
 * @param[in] iys            Array of y-grid indices for each particle.
 * @param[in] izs            Array of z-grid indices for each particle (-1 for invalid).
 * @param[in] mixparam       Mixing parameter for each particle.
 * @param[in] qnt_idx        Index of the quantity in atm->q to be mixed.
 * @param[in] use_ensemble   Flag indicating whether to use ensemble-aware logic (0 = no, 1 = yes).
 *
 * @note Particles with `izs[ip] < 0` are excluded from mixing.
 * @note Uses OpenACC or OpenMP for parallelism depending on compilation options.
 * @note Requires `ctl->qnt_ens` to be valid if `use_ensemble` is true.
 *
 * @author Mingzhao Liu
 * @author Lars Hoffmann
  * @ingroup mptrac_mixing
 */
void module_mixing_help(
  const ctl_t * ctl,
  atm_t * atm,
  const int *ixs,
  const int *iys,
  const int *izs,
  const double *mixparam,
  const int qnt_idx,
  const int use_ensemble);

/**
 * @brief Perform hydroxyl chemistry calculations for atmospheric particles.
 *
 * This function calculates generic OH chemistry for each atmospheric
 * particle based on the specified reaction mechanism and updates the
 * particle quantities accordingly.  The OH chemistry includes
 * bimolecular and termolecular reactions, and the reaction rates are
 * calculated based on the provided climatological data and
 * atmospheric conditions. The function supports both mass and volume
 * mixing ratio quantities for the particles.
 * The empirical high-concentration SO2 correction applies when `Cx` is
 * configured and `SPECIES` is SO2 or unspecified; it is not used for an
 * explicitly selected different species.
 *
 *
 * OH_CHEM_REACTION selects a constant rate coefficient (1), an Arrhenius
 * bimolecular coefficient (2), or a pressure-dependent termolecular falloff
 * coefficient (3). The pseudo-first-order rate is the coefficient times OH
 * mole fraction, molecular number density and the optional plume correction.
 * Loss uses the signed particle timestep; mass-loss and loss-rate diagnostics
 * require the mass quantity. Invalid rates or nonfinite exponential factors
 * leave the particle unchanged.
 *
 * @param ctl Pointer to the control structure containing simulation parameters.
 * @param cache Pointer to the cache structure for temporary data and random numbers.
 * @param clim Pointer to the climate data structure containing climatological data.
 * @param met0 Pointer to the first meteorological data structure.
 * @param met1 Pointer to the second meteorological data structure.
 * @param atm Pointer to the atmospheric data structure containing particle information.
 *
 * @note The function assumes that the necessary meteorological and climatological
 *       data structures have been initialized and are accessible via the pointers
 *       met0, met1, and clim, respectively.
 * @note The reaction rates are calculated based on the provided reaction mechanism
 *       and atmospheric conditions, including temperature, pressure, and the
 *       concentrations of relevant species.
 * @note The function updates the particle quantities based on the calculated
 *       reaction rates and the specified time steps. The update can include both
 *       mass and volume mixing ratio quantities, as determined by the control
 *       structure (ctl).
 *
 * @author Lars Hoffmann
 * @author Mingzhao Liu
  * @ingroup mptrac_chemistry
 */
void module_oh_chem(
  const ctl_t * ctl,
  const cache_t * cache,
  const clim_t * clim,
  met_t * met0,
  met_t * met1,
  atm_t * atm);

/**
 * @brief Update the positions and pressure levels of atmospheric particles.
 *
 * This function updates the positions and pressure levels of atmospheric particles based on the
 * meteorological data and the specified time step. It loops over each particle in the atmospheric
 * data structure and performs the following operations:
 * - Initializes variables required for interpolation.
 * - Calculates modulo for longitude and latitude to ensure they remain within valid ranges.
 * - Adjusts latitude if it exceeds the range [-90, 90] degrees.
 * - Adjusts longitude if it exceeds the range [-180, 180] degrees.
 * - Clamps or reflects pressure at the model top and local surface, as selected by `reflect`.
 *
 * @param cache Pointer to the cache structure for temporary data and random numbers.
 * @param met0 Pointer to the first meteorological data structure.
 * @param met1 Pointer to the second meteorological data structure.
 * @param atm Pointer to the atmospheric data structure containing particle information.
 * @param reflect Select reflection (1) or clamping (0) at vertical boundaries.
 *
 * @note The function initializes a timer to measure the execution time of the position update process.
 * @note Only particles with nonzero individual timesteps are processed.
 * Geographic coordinates are normalized across the poles and into [-180,180)
 * longitude; UTM coordinates are clamped to the meteorological grid.
 * Vertical reflection is in log-pressure height: p becomes p_boundary squared
 * divided by p. The surface check is performed only for p > 300 hPa and
 * when the model-top correction was not applied.
 *
 * @author Lars Hoffmann
  * @ingroup mptrac_transport
 */
void module_position(
  const cache_t * cache,
  met_t * met0,
  met_t * met1,
  atm_t * atm,
  const int reflect);

/**
 * @brief Initialize random number generators for parallel tasks.
 *
 * This function initializes random number generators for parallel
 * tasks using GSL (GNU Scientific Library), Squares, and cuRAND
 * (NVIDIA CUDA Random Number Generation Library) if available. GSL
 * generators are seeded per OpenMP thread, cuRAND is seeded per task,
 * and Squares starts at a task-dependent counter offset.
 *
 * @param ntask Task identifier used to initialize the generator streams.
 *
 * @note This function must be called before using any random number generation functions to ensure proper 
 * initialization of random number generators.
 * @note GSL random number generators are initialized for each OpenMP thread, while cuRAND is initialized per task.
 * @note If cuRAND is not available (CURAND macro not defined), the cuRAND initialization section is skipped.
 * @note Squares spaces initial counters by 2^48 values; task 0 retains the
 * original sequence. Streams can overlap after that many draws, counter
 * wraparound, or reuse of task identifiers.
 *
 * @author Lars Hoffmann
  * @ingroup mptrac_model
 */
void module_rng_init(
  const int ntask);

/**
 * @brief Generate random numbers using various methods and distributions.
 *
 * This function generates random numbers using different methods and
 * distributions based on the specified method and random number
 * generator type. It supports uniform and normal distributions and
 * can utilize GSL, Squares (Widynski, 2022), or cuRAND random number
 * generators.
 *
 * @param ctl Pointer to the control structure containing parameters and settings.
 * @param rs Pointer to the array where the generated random numbers will be stored.
 * @param n The number of random numbers to generate.
 * @param method The method for generating random numbers: 
 *               - 0: Uniform distribution
 *               - 1: Normal distribution
 *
 * @note The function selects the appropriate random number generator based on the specified method and 
 * the random number generator type defined in the control structure (ctl->rng_type).
 * @note Uniform endpoint conventions depend on the backend: GSL uses [0,1),
 * Squares may include either endpoint, and cuRAND uses (0,1]. GSL uses
 * the Ziggurat algorithm for normal draws; Squares uses Box-Muller pairs.
 * @note The output buffer must accommodate backend padding: Squares writes
 * n+1 values; cuRAND writes at least four values for uniform or positive
 * normal counts and rounds positive normal counts up to an even number.
 * In OpenACC builds, GSL draws are copied to the device; Squares and cuRAND
 * generate directly on the device.
 * @note Requesting cuRAND without CURAND support causes a fatal error.
 *
 * @author Lars Hoffmann
  * @ingroup mptrac_model
 */
void module_rng(
  const ctl_t * ctl,
  double *rs,
  const size_t n,
  const int method);

/**
 * @brief Apply radioactive decay to atmospheric tracer species.
 *
 * This routine updates radionuclide activities [Bq] carried by atmospheric
 * particles by applying exponential decay over the current
 * particle timestep. The decay constants are derived from the half-lives of
 * the respective isotopes.
 *
 * Implemented isotopes:
 * - Rn-222
 * - Pb-210
 * - Be-7
 * - Cs-137
 * - I-131
 * - Xe-133
 *
 * For each particle, activity follows
 * \f$ A(t+\Delta t) = A(t) \exp(-\lambda \Delta t) \f$, where
 * \f$\lambda\f$ is the decay constant and \f$\Delta t\f$ is the particle
 * timestep.
 *
 * Additionally, the decay of Rn-222 contributes to the production of Pb-210
 * via a simplified parent–daughter relationship. Negative particle timesteps
 * mathematically reverse the exponential decay.
 *
 * The update is performed only if the corresponding tracer index in
 * the control structure is non-negative.
 *
 *
 * Existing Pb-210 is decayed first. The simplified daughter source adds the
 * lost Rn-222 activity multiplied by the ratio of Pb-210 to Rn-222 decay
 * constants, neglecting decay of the newly produced daughter during the step.
 *
 * @param[in]  ctl   Control structure containing tracer indices.
 * @param[in]  cache Cache structure providing particle timesteps.
 * @param[in,out] atm Atmospheric state containing particle tracer fields
 *                    that are updated in place.
 *
 * @author Lars Hoffmann
  * @ingroup mptrac_chemistry
 */
void module_radio_decay(
  const ctl_t * ctl,
  const cache_t * cache,
  atm_t * atm);

/**
 * @brief Deposit supported radionuclides from air parcels onto the ground grid.
 *
 * Applies fixed dry-deposition velocities within DRY_DEPO_DZ metres above
 * the local surface and precipitation-dependent wet scavenging to Apb210,
 * Abe7, Acs137, and Ai131.
 * Air-parcel activities are reduced exponentially and the removed activity is
 * accumulated in @p depo. When RADIO_DECAY is enabled, ground inventories are
 * referenced to the simulation start for decay-correct output. Backward or
 * zero-length particle timesteps are ignored.
 *
 * @note This module requires a latitude/longitude meteorological grid and is
 * not currently supported with domain decomposition (DD).
 *
 *
 * Airborne activity is reduced even outside the deposition output grid;
 * removed activity is accumulated only within that grid. Invalid wet rates
 * are treated as zero independently of dry deposition.
 *
 * @param[in] ctl Control parameters, quantity indices, and deposition grid.
 * @param[in] cache Per-particle model timesteps.
 * @param[in] met0 Meteorological field at the earlier bracketing time.
 * @param[in] met1 Meteorological field at the later bracketing time.
 * @param[in,out] atm Air-parcel positions and activities [Bq].
 * @param[in,out] depo Cumulative ground inventories [Bq per grid cell].
 *
 * @author Lars Hoffmann
  * @ingroup mptrac_chemistry
 */
void module_radio_depo(
  const ctl_t * ctl,
  const cache_t * cache,
  met_t * met0,
  met_t * met1,
  atm_t * atm,
  depo_t * depo);

/**
 * @brief Simulate sedimentation of particles in the atmosphere.
 *
 * This function calculates the sedimentation velocity of particles
 * based on atmospheric pressure, temperature, and particle properties
 * such as radius and density. It then updates the pressure of each
 * particle based on the sedimentation velocity and the specified time
 * step.
 *
 * @param ctl Pointer to the control structure containing parameters and settings.
 * @param cache Pointer to the cache structure for temporary data and random numbers.
 * @param met0 Pointer to the meteorological data at the current time step.
 * @param met1 Pointer to the meteorological data at the next time step.
 * @param atm Pointer to the atmospheric data containing particle information.
 *
 * @note The sedimentation velocity is calculated using the `sedi` function, which takes atmospheric pressure, 
 * temperature, particle radius, and particle density as inputs.
 * @note The pressure change for each particle is calculated based on the sedimentation velocity and the 
 * signed individual timestep using the DZ2DP() macro. Particles with
 * zero individual timestep are skipped.
 *
 * @author Lars Hoffmann
  * @ingroup mptrac_chemistry
 */
void module_sedi(
  const ctl_t * ctl,
  const cache_t * cache,
  met_t * met0,
  met_t * met1,
  atm_t * atm);

/**
 * @brief Reorder a double array according to particle source indices.
 *
 * The destination element at index @p i receives the original value at
 * @c perm[i]. Values are first gathered into @p tmp and then copied back,
 * so parallel writes cannot overwrite source values still being read.
 * The caller provides both the permutation and a distinct temporary buffer;
 * this function does not allocate memory.
 *
 * @param[in,out] array  Data array to reorder. It must contain every source
 *                       index referenced by @p perm.
 * @param[in]     perm   Source index for each of the @p np destination values.
 * @param[out]    tmp    Temporary buffer with room for at least @p np doubles.
 * @param[in]     np     Number of destination values to reorder.
 *
 * @note In OpenACC builds, the arrays must already be present on the device.
 *       The two copy passes run on the device; CPU builds use OpenMP.
 *
 * @author Lars Hoffmann
  * @ingroup mptrac_parallel
 */
void sort_array(
  double *array,
  const int *perm,
  double *tmp,
  const int np);

/**
 * @brief Reorder particle-specific wind perturbations.
 *
 * Applies the same source-index mapping as ::sort_array() to all three
 * components of @c cache->uvwp. Each float component is staged in the
 * caller-provided double buffer before being written back. The particle's
 * isosurface initialization state is reordered as well; shared balloon data
 * are not modified.
 *
 * @param[in,out] cache  Cache containing wind perturbations and isosurface initialization flags to reorder.
 * @param[in]     perm   Source index for each of the @p np destination particles.
 * @param[out]    tmp    Temporary buffer with room for at least @p np doubles.
 * @param[in]     np     Number of destination particles to reorder.
 *
 * @note In OpenACC builds, @p cache, @p perm, and @p tmp must already be
 *       present on the device. CPU builds use OpenMP.
 *
 * @author Lars Hoffmann
  * @ingroup mptrac_parallel
 */
void sort_uvwp(
  cache_t * cache,
  const int *perm,
  double *tmp,
  const int np);

/**
 * @brief Sort particles according to box index.
 *
 * This function sorts particles within the atmosphere data structure
 * based on their geographical coordinates (longitude and latitude)
 * and pressure level. It allocates temporary arrays to store indices
 * and auxiliary data for sorting, then performs the sorting
 * operation. After sorting, it updates the order of particles and their
 * persistent particle-specific cache values (`dt`, `uvwp`, and `iso_init`).
 * Random values in `rs` are regenerated before use; shared cache data
 * remain unchanged.
 *
 * @param ctl Pointer to the control structure containing parameters and settings.
 * @param met0 Pointer to the meteorological data at the current time step.
 * @param cache Pointer to the particle-specific cache data to reorder.
 * @param atm Pointer to the atmospheric data containing particle information.
 *
 * @note The function utilizes the `locate_reg` and `locate_irr` functions to determine the 
 * appropriate index for sorting particles based on their longitude, latitude, and pressure level.
 * @note With THRUST enabled, particle indices are sorted using the optional
 * Thrust wrapper. Otherwise, GSL (`gsl_sort_index`) computes the permutation
 * on the CPU; in OpenACC builds, sorting keys are copied to the host and the
 * resulting permutation is copied back to the device.
 * @note The calling physics driver invokes this routine when SORT_DT is
 * positive and the time matches the configured interval, independently of
 * DD_EXCHANGE_MODE. SORT_DT controls spatial sorting, whereas DD_SORT_DT
 * controls sorting for the legacy DD exchange path (mode 0).
 * @note After sorting, the function updates the order of particle-related data arrays in the atmosphere 
 * data structure to maintain consistency.
 *
 * @author Lars Hoffmann
  * @ingroup mptrac_parallel
 */
void module_sort(
  const ctl_t * ctl,
  const met_t * met0,
  cache_t * cache,
  atm_t * atm);

/**
 * @brief Calculate time steps for air parcels based on specified conditions.
 *
 * This function calculates the time steps for air parcels based on
 * specified conditions, including the direction of simulation, start
 * and stop times, and a given target time.  It adjusts the time step
 * for each air parcel accordingly and checks for horizontal boundary
 * conditions of local meteorological data.
 *
 *
 * Eligible particles receive the signed difference t - particle time; all
 * others receive zero. Without DD, particles on or outside a local grid
 * boundary are disabled. With DD enabled, particles marked with subdomain
 * index -1 are disabled instead.
 * @param ctl Pointer to the control structure containing simulation parameters.
 * @param cache Pointer to the cache structure for temporary data and random numbers.
 * @param met0 Pointer to the initial meteorological data structure.
 * @param atm Pointer to the atmospheric data structure containing air parcel information.
 * @param t The target time for which time steps are calculated.
 *
 * @note The function sets the time step for each air parcel based on its current time 
 * relative to the start and stop times of the simulation, as well as the specified 
 * target time `t`.
 * @note It also checks for horizontal boundaries of local meteorological data and adjusts 
 * the time step accordingly if necessary.
 *
 * @author Lars Hoffmann
  * @ingroup mptrac_transport
 */
void module_timesteps(
  const ctl_t * ctl,
  cache_t * cache,
  const met_t * met0,
  atm_t * atm,
  const double t);

/**
 * @brief Initialize start time and time interval for time-stepping.
 *
 * This function initializes the start time and time interval for
 * time-stepping based on the direction of simulation and the provided
 * atmospheric data. It sets the start time according to the minimum
 * or maximum time in the atmospheric data, depending on the
 * simulation direction. Additionally, it checks the time interval and
 * adjusts the start time accordingly for rounding purposes.
 *
 *
 * If T_STOP is unspecified, the opposite extreme of particle times is used.
 * A nonpositive duration in the integration direction is rejected before
 * rounding the start time down (forward) or up (backward) to a multiple of DT_MOD.
 * @param ctl Pointer to the control structure containing simulation parameters.
 * @param atm Pointer to the atmospheric data structure containing air parcel information.
 *
 * @note The function sets the start time based on the direction of simulation and the 
 * minimum or maximum time in the atmospheric data.
 * @note It checks the time interval to ensure that there is a valid time range for 
 * simulation and adjusts the start time for rounding purposes.
 *
 * @author Lars Hoffmann
  * @ingroup mptrac_transport
 */
void module_timesteps_init(
  ctl_t * ctl,
  const atm_t * atm);

/**
 * @brief Simulate chemical reactions involving long-lived atmospheric tracers.
 *
 * This function simulates chemical reactions involving atmospheric
 * tracers, such as CFC-10, CFC-11, CFC-12, and N2O. It calculates the
 * change in tracer concentrations over time based on reaction rates
 * and environmental factors such as temperature, ozone concentration,
 * solar zenith angle, and O(1D) volume mixing ratio.
 *
 *
 * Only geographic grids are supported. Each configured tracer mole fraction
 * is multiplied by the exponential of minus the signed timestep times the sum
 * of its photolysis and O(1D) reaction rates. Invalid rates leave the corresponding
 * tracer unchanged. No reaction products are accumulated.
 *
 * @param ctl Pointer to the control structure containing simulation parameters.
 * @param cache Pointer to the cache structure for temporary data and random numbers.
 * @param clim Pointer to the climatological data structure.
 * @param met0 Pointer to the first meteorological data structure.
 * @param met1 Pointer to the second meteorological data structure.
 * @param atm Pointer to the atmospheric data structure containing particle information.
 *
 * @note The function assumes that the necessary control structure (ctl), climatological
 *       data structure (clim), meteorological data structures (met0, met1), and atmospheric
 *       data structure (atm) have been initialized and are accessible.
 * @note Chemical reactions involving CFC-10, CFC-11, CFC-12, and N2O are simulated for each
 *       particle in the atmospheric data structure.
 * @note The function calculates reaction rates based on temperature, solar zenith angle,
 *       total column ozone, and the volume mixing ratio of O(1D).
 * @note The exponential decay of tracer concentrations due to chemical reactions is calculated
 *       using reaction rate coefficients and the time step (dt) for each particle.
 * @note If the particle has a quantity flag for the tracer species (e.g., ctl->qnt_Cccl4,
 *       ctl->qnt_Cccl3f, ctl->qnt_Cccl2f2, ctl->qnt_Cn2o), the function updates the
 *       concentration of the tracer based on the exponential decay.
 *
 * @author Mingzhao Liu
 * @author Lars Hoffmann
  * @ingroup mptrac_chemistry
 */
void module_tracer_chem(
  const ctl_t * ctl,
  const cache_t * cache,
  const clim_t * clim,
  met_t * met0,
  met_t * met1,
  atm_t * atm);

/**
 * @brief Perform wet deposition calculations for air parcels.
 *
 * This function calculates the wet deposition process for each air
 * parcel based on provided atmospheric and meteorological data. It
 * estimates the precipitation rate and scavenging coefficients for
 * particles and gases inside and below cloud layers.  The scavenging
 * coefficients are used to calculate the exponential decay of mass or
 * volume mixing ratio over time due to wet deposition.
 *
 *
 * Particles at or above cloud top and precipitation rates below 0.01 mm/h
 * are excluded. Invalid temperatures and scavenging coefficients are skipped.
 * Mass-loss and loss-rate diagnostics require the mass quantity.
 *
 * @param ctl Pointer to the control structure containing simulation parameters.
 * @param cache Pointer to the cache structure for temporary data and random numbers.
 * @param met0 Pointer to the initial meteorological data structure.
 * @param met1 Pointer to the updated meteorological data structure.
 * @param atm Pointer to the atmospheric data structure containing air parcel information.
 *
 * @note The function calculates the wet deposition process for particles and gases 
 * based on precipitation rate and scavenging coefficients inside and below cloud layers.
 * @note It estimates the exponential decay of mass or volume mixing ratio over time 
 * due to wet deposition.
 * @note Positive empirical A takes precedence over Henry coefficients in each
 * cloud branch; an unconfigured branch has zero scavenging. For empirical
 * coefficient examples see Bakels et al. (2024).
 * @note For Henry's law constants see Sander (2023) or https://henrys-law.org/.
 * @note Some species (e.g. SO2) require an effective Henry constant to account not only
 * for physical solubility in water but also for chemical reactions, such as hydrolysis
 * and ionization, which significantly enhance dissolution in aqueous solutions.
 * The SO2 pH correction applies to the in-cloud Henry branch only; see
 * Liu et al. (2023), https://doi.org/10.5194/gmd-16-5197-2023.
 * The mass update uses each particle's signed timestep; negative timesteps reverse
 * the exponential loss mathematically.
 *
 * @author Lars Hoffmann
 * @author Mingzhao Liu
  * @ingroup mptrac_chemistry
 */
void module_wet_depo(
  const ctl_t * ctl,
  const cache_t * cache,
  met_t * met0,
  met_t * met1,
  atm_t * atm);

/**
 * @brief Allocate MPTRAC host and device storage.
 *
 * Allocates zero-initialized host structures using calloc. Each argument
 * is an optional pointer to a pointer; pass NULL to omit a structure.
 * In OpenACC builds, the routine initializes the GPU and creates device
 * storage for each requested structure (dd only in DD builds). Device
 * storage is not initialized from the host at allocation time.
 *
 * @param[out] ctl Address of the pointer receiving the control structure (ctl_t).
 * @param[out] cache Address of the pointer receiving the cache structure (cache_t).
 * @param[out] clim Address of the pointer receiving the climatology structure (clim_t).
 * @param[out] met0 Address of the pointer receiving the first meteorology structure (met_t).
 * @param[out] met1 Address of the pointer receiving the second meteorology structure (met_t).
 * @param[out] atm Address of the pointer receiving the atmospheric structure (atm_t).
 * @param[out] depo Address of the pointer receiving the radionuclide ground-inventory structure (depo_t).
 * @param[out] dd Address of the pointer receiving the domain decomposition structure (dd_t).
 *
 * @post Host storage is allocated and zero-initialized; in DD builds the
 *       MPI particle datatype is initially MPI_DATATYPE_NULL. Device data
 *       must be synchronized after host initialization and before use.
 * @warning Allocation failure or absence of an NVIDIA GPU in an OpenACC
 *          build causes a fatal error.
 *
 * @author Lars Hoffmann
  * @ingroup mptrac_interface
 */
void mptrac_alloc(
  ctl_t ** ctl,
  cache_t ** cache,
  clim_t ** clim,
  met_t ** met0,
  met_t ** met1,
  atm_t ** atm,
  depo_t ** depo,
  dd_t ** dd);

/**
 * @brief Frees memory resources allocated for MPTRAC.
 *
 * This function releases the memory allocated for various data
 * structures and deletes any associated data regions on GPUs if
 * OpenACC is enabled. Every argument may be NULL. Device data are deleted
 * without copying results back; explicitly synchronize required results first.
 * DD cleanup frees the committed particle datatype, if present, and releases
 * process-wide node-mapping statistics. Call before MPI_Finalize() when DD
 * resources have been initialized.
 *
 * @param[in] ctl Pointer to the control structure (ctl_t) to be freed.
 * @param[in] cache Pointer to the cache structure (cache_t) to be freed.
 * @param[in] clim Pointer to the climatology structure (clim_t) to be freed.
 * @param[in] met0 Pointer to the first meteorology structure (met_t) to be freed.
 * @param[in] met1 Pointer to the second meteorology structure (met_t) to be freed.
 * @param[in] atm Pointer to the atmospheric structure (atm_t) to be freed.
 * @param[in] depo Pointer to the radionuclide ground-inventory structure (depo_t) to be freed.
 * @param[in] dd Pointer to an `dd_t` structure containing MPI information, including rank and neighbours.
 *
 * @note This function uses OpenACC for GPU memory management. If
 *       OpenACC is not enabled, the GPU-specific code is ignored.
 *
 * @pre Non-NULL input pointers must have been returned through the
 *      corresponding argument of mptrac_alloc().
 *
 * @post Non-NULL structures are freed and their device allocations deleted.
 *       The caller's pointer variables are not set to NULL.
 *
 * @warning Ensure that the input pointers are not used after calling
 *          this function as they will be invalidated.
 *
 * @author Lars Hoffmann
  * @ingroup mptrac_interface
 */
void mptrac_free(
  ctl_t * ctl,
  cache_t * cache,
  clim_t * clim,
  met_t * met0,
  met_t * met1,
  atm_t * atm,
  depo_t * depo,
  dd_t * dd);

/**
 * @brief Retrieves meteorological data for the specified time.
 *
 * This function retrieves meteorological data for the given time `t`
 * and updates the provided pointers to the met0 and met1 structures
 * accordingly. It handles both the initialization and subsequent
 * updates of the meteorological data based on the direction of time
 * integration. Both buffers must already be allocated. The routine may
 * exchange their pointers; met0 is always earlier than met1. Calls at
 * T_START reload both snapshots, while subsequent calls outside the loaded
 * time interval replace one snapshot. Updated snapshots are transferred
 * to the device in OpenACC builds.
 *
 * @param ctl Pointer to the control structure containing configuration settings.
 * @param clim Pointer to the climate structure.
 * @param t The current time for which meteorological data is to be retrieved.
 * @param met0 Pointer to the pointer of the first meteorological data structure.
 * @param met1 Pointer to the pointer of the second meteorological data structure.
 * @param dd A pointer to an `dd_t` structure containing MPI information, including rank and neighbours.
 *
 * The function performs the following steps:
 * - Initializes meteorological data on the first call or when the simulation restarts.
 * - Reads new meteorological data when advancing forward or backward in time.
 * - Swaps pointers to manage double buffering of the meteorological data.
 * - Optionally prefetches the next file into the operating system file cache
 *   using MET_CACHE.
 * - Checks strictly ordered timestamps, matching coordinate types and grid
 *   dimensions, coordinate differences within 0.001, and matching native
 *   level counts when required.
 *
 * @note Initialization state is process-wide (static); independent concurrent
 *       model instances are not supported by this routine.
 * @note Ensure that `ctl`, `clim`, `met0`, and `met1` are properly initialized before calling this function.
 *
 * @see get_met_filename
 * @see mptrac_read_met()
 * @see SELECT_TIMER
 * @see LOG
 * @see ERRMSG
 * @see WARN
 *
 * @author Lars Hoffmann
  * @ingroup mptrac_interface
 */
void mptrac_get_met(
  ctl_t * ctl,
  clim_t * clim,
  const double t,
  met_t ** met0,
  met_t ** met1,
  dd_t * dd);

/**
 * @brief Initializes the MPTRAC model and its associated components.
 *
 * This function sets up the necessary components and subsystems for the MPTRAC 
 * module, including timesteps, random number generation, and GPU memory updates.
 * Call after reading control, climatology and initial particle data on the
 * host. Zeta advection requires identical initial particle times. For
 * isosurface modes 2 and 3, per-particle initialization flags are reset.
 * The routine does not load meteorological snapshots or initialize DD.
 *
 * @param ctl   Pointer to the control structure containing configuration and state information.
 * @param cache Pointer to the cache structure used for data storage and retrieval.
 * @param clim  Pointer to the climatology structure containing climate-related data.
 * @param atm   Pointer to the atmospheric structure containing atmospheric state data.
 * @param depo Pointer to ground inventories initialized by the caller (normally
 *             zero-initialized by mptrac_alloc()). Existing inventories are not reset.
 * @param ntask Task identifier used to seed random number streams (not a task count).
 *
 * The function performs the following operations:
 * - Initializes the timesteps using the `module_timesteps_init` function.
 * - Initializes the random number generator using the `module_rng_init` function.
 * - Transfers control, cache, climatology, particles and ground inventories to the device.
 *
 * @author Lars Hoffmann
  * @ingroup mptrac_interface
 */
void mptrac_init(
  ctl_t * ctl,
  cache_t * cache,
  clim_t * clim,
  atm_t * atm,
  depo_t * depo,
  const int ntask);

/**
 * @brief Reads air parcel data from a specified file into the given atmospheric structure.
 *
 * This function reads air parcel data from a file and populates the
 * provided `atm_t` structure based on the type of data specified in
 * the `ctl_t` control structure. It supports various data formats
 * including ASCII, binary, netCDF, and CLaMS.
 *
 * @param filename The name of the file containing the atmospheric data.
 * @param ctl      A pointer to the control structure (`ctl_t`) that specifies the type of data.
 * @param atm      A pointer to the atmospheric structure (`atm_t`) that will be populated with the data.
 * @return         Returns 1 on success or 0 if the reader cannot open the input file.
 * Unsupported formats, empty particle sets and required-data errors are fatal.
 *
 * This function performs the following steps:
 * - Sets a timer for performance measurement.
 * - Resets atm->np to zero before reading into host storage; other fields
 * are not globally cleared. Device synchronization is the caller's responsibility.
 * - Logs the file being read.
 * - Reads data from the file based on the specified type (`ctl->atm_type`):
 *   - `0` for ASCII data
 *   - `1` for binary data
 *   - `2` for netCDF data
 *   - `3` or `4` for CLaMS data
 * - Handles errors if the data type is not supported.
 * - Checks the result of the data reading function and ensures data was read successfully.
 * - Logs information about the number of air parcels and the ranges of various parameters (time, altitude, pressure, longitude, latitude, and other quantities).
 *
 * The function utilizes several helper functions and macros:
 * - `SELECT_TIMER` for setting the timer.
 * - `LOG` for logging information.
 * - `ERRMSG` for handling error messages.
 * - `gsl_stats_minmax` for calculating minimum and maximum values.
 * - `Z` for converting altitude.
 *
 * @author Lars Hoffmann
  * @ingroup mptrac_interface
 */
int mptrac_read_atm(
  const char *filename,
  const ctl_t * ctl,
  atm_t * atm);

/**
 * @brief Reads various climatological data and populates the given climatology structure.
 *
 * This function reads a range of climatological datasets based on the
 * specified control settings and stores the data in the provided
 * `clim_t` structure. It handles initialization of tropopause
 * climatology, photolysis rates, and multiple gas species'
 * climatologies and time series. Configured filenames beginning with a
 * hyphen disable the corresponding read. Activated OH and H2O2 chemistry
 * require valid zonal-mean climatologies; enabled long-lived tracer chemistry
 * for a configured reactive tracer requires photolysis and O(1D) data.
 * Reads and validation operate on host storage.
 *
 * @param ctl   A pointer to the control structure (`ctl_t`) that specifies file names and parameters for climatology data.
 * @param clim  A pointer to the climatology structure (`clim_t`) that will be populated with the data.
 *
 * This function performs the following steps:
 * - Sets a timer for reading climatology data.
 * - Initializes the tropopause climatology.
 * - Reads photolysis rates if specified in `ctl`.
 * - Reads HNO3 climatology if specified in `ctl`.
 * - Reads OH climatology if specified in `ctl` and applies a diurnal correction if specified.
 * - Reads H2O2, HO2, O(1D) climatologies if specified in `ctl`.
 * - Reads time series data for various gases (CFC-10, CFC-11, CFC-12, N2O, SF6) if specified in `ctl`.
 *
 * The function utilizes several helper functions:
 * - `clim_tropo_init` for initializing tropopause climatology.
 * - `read_clim_photo` for reading photolysis rates.
 * - `read_clim_zm` for reading zonal mean climatologies.
 * - `clim_oh_diurnal_correction` for applying diurnal correction to OH climatology.
 * - `read_clim_ts` for reading time series data.
 *
 * @author Lars Hoffmann
 * @author Mingzhao Liu
  * @ingroup mptrac_interface
 */
void mptrac_read_clim(
  const ctl_t * ctl,
  clim_t * clim);

/**
 * @brief Reads control parameters from a configuration file and populates the given structure.
 *
 * This function reads control parameters from a specified
 * configuration file and command line arguments, populating the
 * provided `ctl_t` structure with the parsed data. It handles a wide
 * range of parameters, performing necessary checks and providing
 * default values where applicable.
 *
 * @param filename  A string containing the path to the configuration file.
 * @param argc      An integer representing the number of command line arguments.
 * @param argv      An array of strings containing the command line arguments.
 * @param ctl       A pointer to the structure (`ctl_t`) that will be populated with the control parameters.
 *
 * The function performs the following steps:
 * - Sets a timer for reading the control file.
 * - Logs information about the MPTRAC executable version and compilation details.
 * - Initializes quantity indices.
 * - Reads and sets various control parameters such as quantities, vertical coordinates, time steps,
 *   meteorological data, sorting options, isosurface parameters, random number generator type,
 *   advection parameters, diffusion parameters, convection parameters, boundary conditions,
 *   species parameters, molar mass, OH chemistry parameters, H2O2 chemistry parameters,
 *   KPP chemistry parameters, first order tracer chemistry parameters, wet deposition parameters,
 *   dry deposition parameters, climatological data paths, mixing parameters, chemistry grid parameters,
 *   exponential decay parameters, PSC analysis parameters, output parameters for atmospheric data,
 *   CSI data, ensemble data, grid data, profile data, sample data, station data, and VTK data.
 *
 * @author Lars Hoffmann
  * @ingroup mptrac_interface
 */
void mptrac_read_ctl(
  const char *filename,
  int argc,
  char *argv[],
  ctl_t * ctl);

/**
 * @brief Reads meteorological data from a file, supporting multiple formats and MPI broadcasting.
 *
 * This function reads meteorological data from a file specified by the `filename` parameter. It supports 
 * NetCDF, binary and optionally GRIB formats based on the `met_type` field in the `ctl_t` structure. The function can 
 * also handle parallel processing with MPI, broadcasting the data across ranks if required by the 
 * configuration.
 *
 * @param filename A constant character pointer representing the name of the file to read the 
 * meteorological data from.
 * @param ctl A pointer to a `ctl_t` structure, which holds control parameters including the type of 
 * meteorological data, MPI sharing flags, and configuration details.
 * @param clim A pointer to a `clim_t` structure, which contains climatological data to be used in the 
 * process, if applicable.
 * @param met A pointer to a `met_t` structure that will store the meteorological data read from the file.
 * @param dd A pointer to an `dd_t` structure containing MPI information, including rank and neighbours.
 *
 * @return Returns 1 on success or 0 on file-open failure on the reading rank.
 * Unsupported formats and invalid grid coordinates cause fatal errors.
 *
 * @note NetCDF and GRIB inputs undergo meteorological preprocessing;
 * binary inputs are treated as already processed. Geographic longitude
 * must be strictly increasing, latitude finite and within geographic bounds
 * where applicable, and pressure finite and strictly descending. Input PV
 * is retained if supplied by the NetCDF reader. With MPI sharing enabled,
 * rank zero reads and broadcasts the complete met_t structure; all ranks
 * must participate. This routine writes host storage, not device storage.
 *
 * @note
 * - The function logs the action of reading meteorological data, including the file name.
 * - It supports MPI parallelization and will share the data across multiple processes if the 
 * `met_mpi_share` flag is set in the control structure.
 * - If `ctl->met_type` is 0, the data is read from a NetCDF file using the `read_met_nc` function.
 * - If `ctl->met_type` is between 1 and 5, or equals 7 or 8, the data is read from a binary file using the `read_met_bin` function.
 * - If `ctl->met_type` is 6, the data is read from grib files using the `read_met_grib` function.
 * - If the `met_type` is not recognized, an error message is generated.
 *
 * @author Lars Hoffmann
  * @ingroup mptrac_interface
 */
int mptrac_read_met(
  const char *filename,
  const ctl_t * ctl,
  const clim_t * clim,
  met_t * met,
  dd_t * dd);

/**
 * @brief Executes a single timestep of the MPTRAC model simulation.
 *
 * This function performs all operations required to advance the model 
 * simulation by one timestep. It includes updating air parcel positions, 
 * applying advection, diffusion, convection, and other processes such as 
 * sedimentation, chemistry, and deposition. Each process is conditionally 
 * executed based on the control settings provided in the `ctl` structure.
 * The caller must initialize the model and provide meteorological snapshots
 * bracketing the step; in OpenACC builds the device copies must be current.
 * The first call at T_START initializes isosurface, advection and chemistry
 * state. Subsequent calls advance eligible particles to the supplied target
 * time. Transport and final position checks precede DD exchange; meteorological
 * diagnostics and the first boundary-condition application precede loss,
 * mixing, chemistry and deposition modules. Boundary conditions are applied
 * again at the end. Output is a separate call to mptrac_write_output().
 *
 * @param ctl   Pointer to the control structure containing model parameters and settings.
 * @param cache Pointer to the cache structure used for intermediate calculations.
 * @param clim  Pointer to the climatology structure containing climatological data.
 * @param met0  Address of the pointer to the earlier meteorological snapshot.
 * @param met1  Address of the pointer to the later meteorological snapshot.
 * @param atm   Pointer to the atmosphere structure containing air parcel data.
 * @param depo  Pointer to cumulative radionuclide ground inventories.
 * @param t     Target model time [s since 2000-01-01 00:00 UTC].
 * @param dd Domain decomposition state, required when DD is enabled.
 * @note Particle state and persistent cache remain on the device in OpenACC
 *       builds; synchronize explicitly before direct host access.
 *
 * @author Lars Hoffmann
  * @ingroup mptrac_interface
 */
void mptrac_run_timestep(
  ctl_t * ctl,
  cache_t * cache,
  clim_t * clim,
  met_t ** met0,
  met_t ** met1,
  atm_t * atm,
  depo_t * depo,
  double t,
  dd_t * dd);

/**
 * @brief Writes air parcel data to a file in various formats.
 *
 * The `mptrac_write_atm` function writes the air parcel data stored in the
 * `atm` structure to a file specified by `filename`. The format of
 * the output file is determined by the `atm_type_out` field in the
 * `ctl` control structure. This function reads host data; synchronize the
 * atmospheric state first if it was modified on the device. For format 3,
 * filename denotes an output directory rather than an individual file.
 *
 * @param filename A string representing the name of the file to write the data to.
 * @param ctl A pointer to a `ctl_t` structure containing control parameters.
 * @param atm A pointer to an `atm_t` structure containing atmospheric data.
 * @param t The current time, used for certain output formats.
 * 
 * The function performs the following steps:
 * - Sets a timer for the write operation using the `SELECT_TIMER` macro.
 * - Logs the beginning of the write operation with the specified filename.
 * - Depending on the `atm_type_out` value in the `ctl` structure, writes the data in one of the following formats:
 *   - ASCII (`atm_type_out == 0`): Calls `write_atm_asc`.
 *   - Binary (`atm_type_out == 1`): Calls `write_atm_bin`.
 *   - netCDF (`atm_type_out == 2`): Calls `write_atm_nc`.
 *   - CLaMS trajectory data (`atm_type_out == 3`): Calls `write_atm_clams_traj`.
 *   - CLaMS position data (`atm_type_out == 4`): Calls `write_atm_clams`.
 * - If the `atm_type_out` value is not supported, triggers an error message.
 * - Logs various statistics about the atmospheric data, including the number of particles,
 *   time range, altitude range, pressure range, longitude range, and latitude range.
 * - Logs the range for each quantity specified in the `ctl` structure.
 *
 * @author Lars Hoffmann
  * @ingroup mptrac_interface
 */
void mptrac_write_atm(
  const char *filename,
  const ctl_t * ctl,
  const atm_t * atm,
  const double t);

/**
 * @brief Writes meteorological data to a file, supporting multiple formats and compression options.
 *
 * This function handles writing meteorological data based on the specified control (`ctl_t`) and 
 * meteorological data (`met_t`) structures. The file format and compression type are determined 
 * by the `met_type` in the control structure. The function supports netCDF, binary output, and 
 * various compression methods (ZFP, ZSTD, CMS, SZ3, LZ4), while providing error handling for unsupported 
 * configurations. MET_TYPE=6 (GRIB) is input-only. Native model-level
 * fields are not written; the supplied host structure must be current.
 *
 * @param filename A constant character pointer representing the name of the file to write the 
 * meteorological data to.
 * @param ctl A pointer to a `ctl_t` structure, which holds the configuration and control parameters 
 * for the output, including the type of meteorological data and compression method.
 * @param met A pointer to a `met_t` structure that holds the meteorological data to be written 
 * to the file.
 *
 * @note 
 * - The function selects a timer for performance profiling or debugging.
 * - It logs the action of writing meteorological data, including the file name.
 *
 * @warning 
 * - If `ctl->met_type` is 3, ZFP compression is required, and the function will generate an error 
 * if compiled without ZFP support.
 * - If `ctl->met_type` is 4, ZSTD compression is required, and the function will generate an error 
 * if compiled without ZSTD support.
 * - If `ctl->met_type` is 5, CMS compression is required, and the function will generate an error 
 * if compiled without CMS support.
 * - If `ctl->met_type` is 7, SZ3 compression is required, and the function will generate an error 
 * if compiled without SZ3 support.
 * - If `ctl->met_type` is 8, LZ4 compression is required, and the function will generate an error
 * if compiled without LZ4 support.
 *
 * @note 
 * - If `ctl->met_type` is 0, the function writes data in netCDF format via `write_met_nc`.
 * - If `ctl->met_type` is between 1 and 5, or equals 7 or 8, the function writes data in binary format via `write_met_bin`.
 * - If `ctl->met_type` is not recognized, an error message is generated.
 *
 * @author Lars Hoffmann
  * @ingroup mptrac_interface
 */
void mptrac_write_met(
  const char *filename,
  const ctl_t * ctl,
  met_t * met);

/**
 * @brief Writes various types of output data to files in a specified directory.
 *
 * The `mptrac_write_output` function writes various types of output data to
 * files in the directory specified by the `dirname` parameter. The
 * function takes control parameters (`ctl`), two meteorological data
 * structures (`met0` and `met1`), an atmospheric data structure
 * (`atm`), ground inventories (`depo`), and a time value (`t`) as input.
 * Call at every model timestep, including T_START and T_STOP. Enabled
 * ATM, GRID, BUDGET, DEPO, ENS and VTK outputs are scheduled at absolute
 * model-time multiples of their output intervals or at T_STOP. CSI, PROF,
 * SAMPLE and STAT writers are invoked at each step when enabled and
 * manage their own timing. In OpenACC builds, atmospheric and deposition
 * data are copied to the host only when their outputs require them.
 *
 * @param dirname A string representing the directory path where output files will be written.
 * @param ctl A pointer to a `ctl_t` structure containing control parameters.
 * @param met0 A pointer to a `met_t` structure representing the first set of meteorological data.
 * @param met1 A pointer to a `met_t` structure representing the second set of meteorological data.
 * @param atm A pointer to an `atm_t` structure representing atmospheric data.
 * @param depo A pointer to the cumulative radionuclide ground inventories.
 * @param t Output model time [s since 2000-01-01 00:00 UTC].
 *
 * The function performs the following steps:
 * - Parses the input time (`t`) to extract year, month, day, hour, minute, and second.
 * - Updates host memory if necessary based on control parameters.
 * - Writes atmospheric data to files if specified by control parameters.
 * - Writes gridded data to files if specified by control parameters.
 * - Writes mass-budget data if configured.
 * - Writes cumulative radionuclide deposition if specified by control parameters.
 * - Writes CSI (Critical Success Index) data to files if specified by control parameters.
 * - Writes ensemble data to files if specified by control parameters.
 * - Writes profile data to files if specified by control parameters.
 * - Writes sample data to files if specified by control parameters.
 * - Writes station data to files if specified by control parameters.
 * - Writes VTK (Visualization Toolkit) data to files if specified by control parameters.
 *
 * @note This function orchestrates the writing of various types of output data to files
 *       based on control parameters and the current simulation time.
 *
 * @author Lars Hoffmann
  * @ingroup mptrac_interface
 */
void mptrac_write_output(
  const char *dirname,
  const ctl_t * ctl,
  met_t * met0,
  met_t * met1,
  atm_t * atm,
  depo_t * depo,
  const double t);

/**
 * @brief Updates device memory for specified data structures.
 *
 * This function updates the GPU memory with the data from the provided
 * host data structures (`ctl`, `cache`, `clim`, `met0`, `met1`, `atm`) using OpenACC directives.
 * It ensures that the host data is transferred to the device for further computation.
 *
 * @param[in] ctl Pointer to the `ctl_t` structure. If not `NULL`, the corresponding
 *                device memory for `ctl` is updated.
 * @param[in] cache Pointer to the `cache_t` structure. If not `NULL`, the corresponding
 *                  device memory for `cache` is updated.
 * @param[in] clim Pointer to the `clim_t` structure. If not `NULL`, the corresponding
 *                 device memory for `clim` is updated.
 * @param[in] met0 Address of the pointer to the first `met_t` structure. If not `NULL`, the corresponding
 *                 device memory for `met0` is updated.
 * @param[in] met1 Address of the pointer to the second `met_t` structure. If not `NULL`, the corresponding
 *                 device memory for `met1` is updated.
 * @param[in] atm Pointer to the `atm_t` structure. If not `NULL`, the corresponding
 *                device memory for `atm` is updated.
 *
 * @note Without OpenACC, this routine is a no-op. With OpenACC, every non-NULL
 *       argument must refer to an existing device allocation. The whole
 *       structure is transferred, not just its active array elements.
 *       Ground inventories and DD state are not handled by this API.
 *       It uses the `#pragma acc update` 
 *       directive for device memory synchronization. Each update operation is wrapped
 *       with a timer labeled as "UPDATE_DEVICE" for performance tracking.
 *
 * @warning Ensure that the pointers passed to this function are valid and properly 
 *          initialized before calling this function. Passing invalid or uninitialized
 *          pointers may lead to undefined behavior.
 *
 * @author Lars Hoffmann
  * @ingroup mptrac_interface
 */
void mptrac_update_device(
  const ctl_t * ctl,
  const cache_t * cache,
  const clim_t * clim,
  met_t ** met0,
  met_t ** met1,
  const atm_t * atm);

/**
 * @brief Updates host memory for specified data structures.
 *
 * This function transfers data from the device (GPU) memory back to the host memory 
 * for the provided data structures (`ctl`, `cache`, `clim`, `met0`, `met1`, `atm`) using OpenACC directives.
 * It ensures that the latest data from the device is synchronized with the host.
 *
 * @param[in] ctl Pointer to the `ctl_t` structure. If not `NULL`, the corresponding
 *                host memory for `ctl` is updated from the device.
 * @param[in] cache Pointer to the `cache_t` structure. If not `NULL`, the corresponding
 *                  host memory for `cache` is updated from the device.
 * @param[in] clim Pointer to the `clim_t` structure. If not `NULL`, the corresponding
 *                 host memory for `clim` is updated from the device.
 * @param[in] met0 Address of the pointer to the first `met_t` structure. If not `NULL`, the corresponding
 *                 host memory for `met0` is updated.
 * @param[in] met1 Address of the pointer to the second `met_t` structure. If not `NULL`, the corresponding
 *                 host memory for `met1` is updated.
 * @param[in] atm Pointer to the `atm_t` structure. If not `NULL`, the corresponding
 *                host memory for `atm` is updated from the device.
 *
 * @note Without OpenACC, this routine is a no-op. With OpenACC, every non-NULL
 *       argument must refer to an existing device allocation. The whole
 *       structure is transferred, not just its active array elements.
 *       Ground inventories and DD state are not handled by this API.
 *       It uses the `#pragma acc update` 
 *       directive for host memory synchronization. Each update operation is wrapped
 *       with a timer labeled as "UPDATE_HOST" for performance tracking.
 *
 * @warning Ensure that the pointers passed to this function are valid and properly 
 *          initialized before calling this function
 *
 * @author Lars Hoffmann
  * @ingroup mptrac_interface
 */
void mptrac_update_host(
  const ctl_t * ctl,
  const cache_t * cache,
  const clim_t * clim,
  met_t ** met0,
  met_t ** met1,
  const atm_t * atm);

/**
 * @brief Calculates the nitric acid trihydrate (NAT) temperature.
 *
 * This function computes the temperature at which nitric acid
 * trihydrate (NAT) can form given the partial pressures of water
 * vapor and nitric acid in the atmosphere.
 *
 * @param p     The total atmospheric pressure (in hPa).
 * @param h2o   The volume mixing ratio of water vapor (H2O).
 * @param hno3  The volume mixing ratio of nitric acid (HNO3).
 * @return      The NAT temperature (in Kelvin).
 *
 * This function follows these steps:
 * - Ensures the water vapor volume mixing ratio is above a minimum threshold.
 * - Converts the volume mixing ratios of H2O and HNO3 to partial pressures.
 * - Uses these partial pressures to compute coefficients for the quadratic equation
 *   that determines the NAT temperature.
 * - Solves the quadratic equation to find the NAT temperature.
 *
 * The calculations are based on empirical relationships involving logarithms of the 
 * partial pressures of H2O and HNO3.
 *
 * @note The constants and formulae used are specific to the context of atmospheric
 * chemistry and the formation of NAT.
 *
 * @author Lars Hoffmann
  * @ingroup mptrac_chemistry
 */
double nat_temperature(
  const double p,
  const double h2o,
  const double hno3);

/**
 * @brief Set compression and Granular BitRound quantization for a netCDF variable.
 *
 * Call after defining the variable and before ending define mode. Positive
 * compression levels 1..9 select zlib with shuffle; negative levels -1..-22
 * select Zstandard at the corresponding positive level. Zero leaves lossless
 * compression disabled. Positive quant values enable Granular BitRound
 * quantization independently of the lossless compressor; nonpositive values
 * leave it disabled. Quantization and Zstandard require an MPTRAC build with
 * NC4_FILTERS=1 and a compatible netCDF library. Invalid levels and
 * unavailable requested features terminate the program via ERRMSG() or NC().
 *
 * @param ncid netCDF file ID in define mode.
 * @param varid Variable ID returned by nc_def_var().
 * @param level Compression level (0, 1..9, or -1..-22).
 * @param quant Number of significant decimal digits (nonpositive = off).
 *
 * @author OpenAI Codex
  * @ingroup mptrac_io
 */
void nc_set_compression(
  int ncid,
  int varid,
  int level,
  int quant);

/**
 * @brief Computes a weighting factor based on planetary boundary layer pressure.
 *
 * This function calculates a weighting factor that determines the
 * contribution of a pressure level to processes within the planetary
 * boundary layer. The factor is based on the relative position of the
 * pressure within a linear transition range defined by `pbl`, `ps`,
 * and `TURB_PBL_TRANS`, expressed as a fraction of the PBL pressure
 * thickness `(ps - pbl)`.
 *
 * @param ctl Pointer to the control structure containing configuration parameters.
 * @param atm Pointer to the atmospheric data structure containing pressure levels.
 * @param ip Particle index in the atmospheric data array.
 * @param pbl Pressure at the PBL top [hPa].
 * @param ps Surface pressure [hPa].
 * @return Weighting factor for the specified pressure level:
 *         - Returns 1.0 if the particle pressure exceeds pbl (below the PBL top).
 *         - Returns 0.0 if the particle pressure is smaller than pbl - TURB_PBL_TRANS * (ps - pbl) (above the transition layer).
 *         - Returns a linearly interpolated value between 1.0 and 0.0 for pressures within the transition range.
 *
 * @author Lars Hoffmann
  * @ingroup mptrac_mixing
 */
double pbl_weight(
  const ctl_t * ctl,
  const atm_t * atm,
  const int ip,
  const double pbl,
  const double ps);

/**
 * @brief Reads air parcel data from an ASCII file and populates the given atmospheric structure.
 *
 * This function reads air parcel data from an ASCII file and stores
 * the data in the provided `atm_t` structure. It reads each line of
 * the file, extracts the necessary data fields, and converts the
 * pressure altitude [km] to pressure [hPa]. Records are appended starting at
 * atm->np, which the caller must initialize. Time is in seconds since
 * 2000-01-01 00:00 UTC; horizontal coordinates are degrees or metres
 * according to the configured grid. Quantities follow control-file order.
 *
 * @param filename The name of the ASCII file containing the atmospheric data.
 * @param ctl      A pointer to the control structure (`ctl_t`) that specifies the number of quantities.
 * @param atm      A pointer to the atmospheric structure (`atm_t`) that will be populated with the data.
 * @return         Returns 1 after reading, or 0 if the file cannot be opened. Exceeding NP is fatal.
 *
 * This function performs the following steps:
 * - Attempts to open the specified file for reading.
 * - Logs a warning and returns 0 if the file cannot be opened.
 * - Reads each line of the file and extracts data values for time, altitude, longitude, latitude, 
 *   and other specified quantities.
 * - Converts the altitude to pressure.
 * - Increments the data point counter.
 * - Checks if the number of data points exceeds the maximum allowed (`NP`) and logs an error message if so.
 * - Closes the file after reading all data.
 * - Returns 1 to indicate successful data reading.
 *
 * The function utilizes several macros and helper functions:
 * - `WARN` for logging warnings.
 * - `ERRMSG` for handling error messages.
 * - `TOK` for tokenizing and reading values from the line.
 * - `P` for converting altitude to pressure.
 *
 * @author Lars Hoffmann
  * @ingroup mptrac_io
 */
int read_atm_asc(
  const char *filename,
  const ctl_t * ctl,
  atm_t * atm);

/**
 * @brief Reads air parcel data from a binary file and populates the given atmospheric structure.
 *
 * This function reads air parcel data from a binary file and stores
 * the data in the provided `atm_t` structure. It checks the version
 * of the binary data, reads the data values, and verifies the
 * integrity of the data read. Only version 100 is supported. The file
 * stores native C binary representations; quantity count and order must
 * match the control file. The particle count must be in [1, NP].
 *
 * @param filename The name of the binary file containing the atmospheric data.
 * @param ctl      A pointer to the control structure (`ctl_t`) that specifies the number of quantities.
 * @param atm      A pointer to the atmospheric structure (`atm_t`) that will be populated with the data.
 * @return         Returns 1 on success, or 0 if the file cannot be opened. Invalid contents are fatal.
 *
 * This function performs the following steps:
 * - Attempts to open the specified file for reading.
 * - Returns 0 if the file cannot be opened.
 * - Checks the version of the binary data and logs an error message if the version is incorrect.
 * - Reads the number of data points (`np`).
 * - Reads the data arrays for time, pressure, longitude, latitude, and other specified quantities.
 * - Checks a final flag to ensure the data was read correctly.
 * - Logs an error message if the final flag is incorrect.
 * - Closes the file after reading all data.
 * - Returns 1 to indicate successful data reading.
 *
 * The function utilizes several macros and helper functions:
 * - `ERRMSG` for handling error messages.
 * - `FREAD` for reading data from the binary file.
 *
 * @author Lars Hoffmann
  * @ingroup mptrac_io
 */
int read_atm_bin(
  const char *filename,
  const ctl_t * ctl,
  atm_t * atm);

/**
 * @brief Reads atmospheric data from a CLAMS NetCDF file.
 *
 * This function opens a NetCDF file, reads various atmospheric parameters, 
 * and stores them in the provided `atm_t` structure. It handles both zeta
 * and pressure coordinate systems depending on the control settings.
 * Only geographic coordinates are supported. Scalar fallback time is
 * assigned to all particles; additional requested quantities are optional.
 *
 * @param[in] filename Path to the NetCDF file containing atmospheric data.
 * @param[in] ctl Pointer to the control structure containing configuration settings.
 * @param[out] atm Pointer to the atmospheric data structure where the data will be stored.
 *
 * @return Returns 1 on success, 0 if the file cannot be opened. Required-variable and dimension errors are fatal.
 *
 * @details
 * - Opens the NetCDF file in read-only mode.
 * - Retrieves the number of particles (`NPARTS`).
 * - Reads initial time (`TIME_INIT`) or falls back to `time` if unavailable.
 * - Depending on `ctl->advect_vert_coord`, reads `ZETA` and optionally `PRESS`,
 *   or reads `PRESS_INIT` with fallback to `PRESS`.
 * - Reads longitude (`LON`) and latitude (`LAT`).
 * - Closes the NetCDF file before returning.
 *
 * @author Jan Clemens
  * @ingroup mptrac_io
 */
int read_atm_clams(
  const char *filename,
  const ctl_t * ctl,
  atm_t * atm);

/**
 * @brief Reads air parcel data from a generic netCDF file and populates the given atmospheric structure.
 *
 * This function reads air parcel data from a netCDF file and stores
 * the data in the provided `atm_t` structure.  It retrieves the
 * dimensions, geolocations (time, pressure, longitude, latitude), and
 * specified variables from the file. The required coordinate variables are
 * time, press, lon and lat, with particle dimension obs. Pressure is in hPa;
 * additional quantities are optional and identified by their configured names.
 *
 * @param filename The name of the netCDF file containing the atmospheric data.
 * @param ctl      A pointer to the control structure (`ctl_t`) that specifies the number of quantities and their names.
 * @param atm      A pointer to the atmospheric structure (`atm_t`) that will be populated with the data.
 * @return         Returns 1 on success, or 0 if the file cannot be opened. Required-variable and dimension errors are fatal.
 *
 * This function performs the following steps:
 * - Attempts to open the specified netCDF file for reading.
 * - Returns 0 if the file cannot be opened.
 * - Retrieves the number of observations (`np`) from the "obs" dimension.
 * - Reads the geolocation data arrays for time, pressure, longitude, and latitude.
 * - Reads the specified variables into the corresponding arrays in the `atm_t` structure.
 * - Closes the netCDF file after reading all data.
 * - Returns 1 to indicate successful data reading.
 *
 * The function utilizes several macros and helper functions:
 * - `NC_INQ_DIM` for inquiring about dimensions in the netCDF file.
 * - `NC_GET_DOUBLE` for reading double values from the netCDF file.
 * - `NC` for checking netCDF function return values.
 *
 * @author Lars Hoffmann
  * @ingroup mptrac_io
 */
int read_atm_nc(
  const char *filename,
  const ctl_t * ctl,
  atm_t * atm);

/**
 * @brief Reads photolysis rates from a NetCDF file and populates the given photolysis structure.
 *
 * This function opens a NetCDF file specified by the filename, reads
 * various dimensions and data related to photolysis rates, and stores
 * this data in the provided `clim_photo_t` structure.  It includes
 * checks for data consistency and logs detailed information about the
 * loaded data.
 *
 * @param filename  A string containing the path to the NetCDF file containing photolysis rate data.
 * @param photo     A pointer to the photolysis structure (`clim_photo_t`) that will be populated with the data.
 *
 * The function performs the following steps:
 * - Logs the initiation of reading photolysis rates.
 * - Opens the NetCDF file in read-only mode.
 * - Reads pressure data and checks for descending order.
 * - Reads total column ozone data and checks for ascending order.
 * - Reads solar zenith angle data and checks for ascending order.
 * - Allocates memory for temporary arrays to hold the data.
 * - Reads various photolysis rates (e.g., J_N2O, J_CCl4, J_CFC-11, J_CFC-12, J_O2, J_O3b, J_O3a, J_H2O2, J_H2O) 
 *   and stores them in the `clim_photo_t` structure.
 * - Frees the allocated memory for temporary arrays.
 * - Closes the NetCDF file.
 * - Logs detailed information about the loaded data, including pressure levels, solar zenith angles, 
 *   and photolysis rates.
 *
 * @author Mingzhao Liu
  * @ingroup mptrac_climatology
 */
void read_clim_photo(
  const char *filename,
  clim_photo_t * photo);

/**
 * @brief Reads a 3D climatological photochemistry variable from a NetCDF file.
 *
 * This function reads a variable from a NetCDF file into a 3D array
 * based on the dimensions provided by the `clim_photo_t` structure.
 *
 * @param[in] ncid      NetCDF file ID.
 * @param[in] varname   Name of the variable to read from the NetCDF file.
 * @param[in] photo     Pointer to a structure defining the data dimensions (np, nsza, no3c).
 * @param[out] var      3D array to store the read data, with dimensions [CP][CSZA][CO3].
 *
 * @note Allocates temporary memory for reading and copies data into the provided array.
 *       The memory is freed after the data is copied.
 *
 * @author Lars Hoffmann
  * @ingroup mptrac_climatology
 */
void read_clim_photo_help(
  const int ncid,
  const char *varname,
  const clim_photo_t * photo,
  double var[CP][CSZA][CO3]);

/**
 * @brief Reads a climatological time series from a file and populates the given time series structure.
 *
 * This function reads time and volume mixing ratio (VMR) data from a
 * specified file, processes the data, and stores it in the provided
 * `clim_ts_t` structure. It also includes checks for data consistency
 * and logs detailed information about the loaded data.
 *
 * @param filename  A string containing the path to the file containing the climatological time series data.
 * @param ts        A pointer to the time series structure (`clim_ts_t`) that will be populated with the data.
 * @return          Returns 1 on success, or 0 if the file cannot be opened. Nonascending times or invalid point counts are fatal.
 *
 * The function performs the following steps:
 * - Logs the initiation of reading the climatological time series.
 * - Opens the file for reading.
 * - Reads time and VMR data from the file, converting years to seconds.
 * - Checks for ascending order of time data and ensures the number of data points does not exceed the limit.
 * - Closes the file after reading.
 * - Checks if there are enough data points.
 * - Logs detailed information about the loaded data, including the number of time steps and the range of VMR values.
 *
 * @author Lars Hoffmann
  * @ingroup mptrac_climatology
 */
int read_clim_ts(
  const char *filename,
  clim_ts_t * ts);

/**
 * @brief Reads zonally averaged climatological data from a netCDF file and populates the given structure.
 *
 * This function reads data from a specified netCDF file, including
 * pressure levels, latitudes, and volume mixing ratios (VMR) for a
 * specified variable. It performs necessary checks and logs detailed
 * information about the loaded data.
 *
 * @param filename  A string containing the path to the netCDF file.
 * @param varname   A string containing the name of the variable to be read from the netCDF file.
 * @param zm        A pointer to the structure (`clim_zm_t`) that will be populated with the data.
 *
 * The function performs the following steps:
 * - Logs the initiation of reading the specified data.
 * - Opens the netCDF file for reading.
 * - Reads pressure level data and checks for descending order.
 * - Reads latitude data and checks for ascending order.
 * - Sets the time data for monthly means.
 * - Checks the number of time steps.
 * - Reads the specified variable data from the file.
 * - Fixes any gaps in the data by interpolating from valid values.
 * - Logs detailed information about the loaded data, including the number of time steps, pressure levels, 
 *   latitude values, and the range of the variable's volume mixing ratios.
 *
 * @author Lars Hoffmann
  * @ingroup mptrac_climatology
 */
void read_clim_zm(
  const char *filename,
  const char *varname,
  clim_zm_t * zm);

/**
 * @brief Reads kernel function data from a file and populates the provided arrays.
 *
 * This function reads kernel function data from a specified file,
 * populating the provided arrays `kz` and `kw` with the parsed
 * data. It also updates the variable pointed to by `nk` with the
 * number of data points read. Heights must be finite and strictly
 * increasing. Weights must be finite and nonnegative, with at least one
 * positive weight. At least two and fewer than EP data pairs are required.
 * Missing files or invalid kernel data cause a fatal error.
 *
 * @param filename  A string containing the path to the file containing kernel function data.
 * @param kz        A double array to store the pressure altitude levels [km] of the kernel function.
 * @param kw        A double array to store the weights corresponding to the height levels.
 * @param nk        A pointer to an integer variable representing the number of data points read.
 *
 * The function performs the following steps:
 * - Logs information indicating the kernel function file being read.
 * - Attempts to open the specified file for reading.
 * - Reads data from the file line by line, parsing height levels and weights.
 * - Checks that the height levels are in ascending order and that the number of data points does
 *   not exceed the defined maximum.
 * - Closes the file after reading.
 * - Updates the value of `nk` with the number of data points read.
 * - Normalizes the kernel function weights by dividing each weight by the maximum weight.
 *
 * @author Lars Hoffmann
  * @ingroup mptrac_io
 */
void read_kernel(
  const char *filename,
  double kz[EP],
  double kw[EP],
  int *nk);

/**
 * @brief Reads meteorological data from a binary file.
 *
 * This function reads meteorological data from a binary file and populates the provided `met_t` structure 
 * with the data. It checks the binary file's format version and `met_type`, ensuring compatibility with the 
 * control structure (`ctl_t`). The function reads time, grid, surface data, and multi-level data, using binary format version 104.
 *
 * @param filename A constant character pointer representing the name of the binary file to read the 
 * meteorological data from.
 * @param ctl A pointer to a `ctl_t` structure that holds control parameters such as the expected 
 * `met_type` and other configuration options.
 * @param met A pointer to a `met_t` structure that will store the meteorological data read from the binary file.
 * @return 1 on success, 0 if the file cannot be opened. Invalid file contents cause a fatal error.
 *
 * @note
 * - The function logs the progress and details of the read operation, such as time, number of longitudes, 
 * latitudes, levels, and various meteorological variables.
 * - It uses the `FREAD` macro for safe binary reading operations, which checks the integrity of the read 
 * operation.
 * - The function reads and verifies the `met_type` and binary file version to ensure compatibility.
 * - The supported binary file version is 104.
 * 
 * @warning
 * - The function will raise an error if the `met_type` in the file does not match the `ctl->met_type`.
 * - It will raise an error if the binary file version is not supported.
 * - If the dimensions of the data (e.g., number of longitudes, latitudes, or levels) are outside the 
 * expected range, an error will be raised.
 *
 * @author Lars Hoffmann
  * @ingroup mptrac_meteorology
 */
int read_met_bin(
  const char *filename,
  const ctl_t * ctl,
  met_t * met);

/**
 * @brief Reads a 2-dimensional meteorological variable from a binary file and stores it in the provided array.
 *
 * This function reads a 2-dimensional meteorological variable from a
 * binary file, which is assumed to be uncompressed, and stores it in
 * the provided 2-dimensional array `var`. The variable name is used
 * for logging purposes to identify the data being read.
 *
 * @param in        A pointer to the FILE structure representing the binary file to read from.
 * @param met       A pointer to a structure containing meteorological data.
 * @param var       A 2-dimensional array to store the read variable.
 * @param varname   A string containing the name of the variable being read.
 *
 * The function performs the following steps:
 * - Allocates memory for a temporary buffer to hold the uncompressed data.
 * - Logs information about the variable being read from the file.
 * - Reads the uncompressed data from the file into the temporary buffer.
 * - Copies the data from the temporary buffer to the provided 2-dimensional array.
 * - Frees the memory allocated for the temporary buffer.
 *
 * @note The function assumes that the binary file contains uncompressed data and reads the data
 *       directly into the provided array without any additional processing.
 *
 * @author Lars Hoffmann
  * @ingroup mptrac_meteorology
 */
void read_met_bin_2d(
  FILE * in,
  const met_t * met,
  float var[EX][EY],
  const char *varname);

/**
 * @brief Reads 3D meteorological data from a binary file, potentially using different compression methods.
 *
 * This function reads 3-dimensional meteorological data from a binary
 * file into a specified variable array.  The data can be read in
 * uncompressed form or using one of several supported compression
 * methods.  The data is then clamped to specified minimum and maximum
 * bounds.
 *
 * @param[in] in       Pointer to the input file from which to read the data.
 * @param[in] ctl      Pointer to the control structure that contains metadata about the type of data and how it is stored.
 * @param[in] met      Pointer to the meteorological structure that contains the dimensions of the data.
 * @param[out] var     3D array to store the read data, with dimensions [EX][EY][EP].
 * @param[in] varname  Name of the variable being read, used for logging and debugging.
 * @param[in] bound_min Minimum bound to which data values should be clamped.
 * @param[in] bound_max Maximum bound to which data values should be clamped.
 *
 * The function supports the following types of data:
 * - Uncompressed data
 * - Packed data
 * - ZFP compressed data (if compiled with ZFP support)
 * - ZSTD compressed data (if compiled with ZSTD support)
 * - cmultiscale compressed data (if compiled with CMS support)
 *
 * Depending on the compression type specified in the control
 * structure, the appropriate reading and decompression function is
 * used. The data is read into a temporary buffer, then copied into
 * the output array, applying the specified bounds to each value.
 *
 * @note The function assumes that the dimensions EX, EY, and EP are
 *       correctly defined and match the dimensions specified in the
 *       `met` structure.
 * @note If the appropriate compression support is not compiled, an
 *       error message is generated.
 *
 * @author Lars Hoffmann
  * @ingroup mptrac_meteorology
 */
void read_met_bin_3d(
  FILE * in,
  const ctl_t * ctl,
  const met_t * met,
  float var[EX][EY][EP],
  const char *varname,
  const float bound_min,
  const float bound_max);

/**
 * @brief Calculates Convective Available Potential Energy (CAPE) for each grid point.
 *
 * This function calculates the Convective Available Potential Energy
 * (CAPE) at each grid point based on the provided meteorological
 * data. CAPE is a measure of the energy available for deep
 * convection, which is essential for severe weather development.
 *
 * @param ctl  Pointer to the control structure that contains metadata about the type of data and how it is stored.
 * @param clim A pointer to a structure containing climatological data.
 * @param met  A pointer to a structure containing meteorological data.
 *
 * The function performs the following steps:
 * - Sets up a timer to monitor the calculation time.
 * - Initializes variables and constants required for the computation, such as vertical spacing and pressure levels.
 * - Iterates over each grid point in parallel using OpenMP.
 * - Calculates CAPE by integrating the difference in virtual temperatures between the environment and the parcel,
 *   up to the level of free convection (LFC).
 * - Determines the lifted condensation level (LCL), level of free convection (LFC), equilibrium level (EL),
 *   and Convective Inhibition (CIN) for each grid point.
 * - Checks the results and updates the corresponding fields in the meteorological data structure.
 *
 * @note The function utilizes OpenMP for parallelization to enhance performance by distributing
 *       the computation across multiple threads.
 *
 * @author Lars Hoffmann
  * @ingroup mptrac_meteorology
 */
void read_met_cape(
  const ctl_t * ctl,
  const clim_t * clim,
  met_t * met);

/**
 * @brief Calculates cloud-related variables for each grid point.
 *
 * This function calculates cloud-related variables, such as cloud
 * cover, cloud top pressure, cloud bottom pressure, and total cloud
 * water content, based on the provided meteorological data.
 *
 * @param met A pointer to a structure containing meteorological data.
 *
 * The function performs the following steps:
 * - Sets up a timer to monitor the calculation time.
 * - Initializes variables and constants required for the computation.
 * - Iterates over each grid point in parallel using OpenMP.
 * - Determines cloud-related variables based on thresholds for liquid water content (LWC), rain water content (RWC), ice water content (IWC) and snow water content (SWC).
 * - Calculates cloud cover, cloud top pressure, cloud bottom pressure, and total cloud water content for each grid point.
 * - Updates the corresponding fields in the meteorological data structure.
 *
 * @note The function utilizes OpenMP for parallelization to enhance performance by distributing
 *       the computation across multiple threads.
 *
 * @author Lars Hoffmann
  * @ingroup mptrac_meteorology
 */
void read_met_cloud(
  met_t * met);

/**
 * @brief Detrends meteorological data.
 *
 * This function detrends meteorological data by removing spatially
 * varying backgrounds from each grid point.  Detrending helps in
 * removing systematic biases and trends from the data, enabling
 * better analysis and modeling.
 *
 * @param ctl A pointer to a structure containing control parameters.
 * @param met A pointer to a structure containing meteorological data.
 *
 * The function performs the following steps:
 * - Checks if detrending is enabled based on the control parameters.
 * - Sets up a timer to monitor the detrending time.
 * - Allocates memory for a temporary meteorological data structure.
 * - Calculates the standard deviation and box size for detrending.
 * - Calculates the detrended data by subtracting spatially varying backgrounds.
 * - Updates the original meteorological data with the detrended values.
 * - Frees the allocated memory.
 *
 * @note Detrending is performed by subtracting spatially varying backgrounds calculated from neighboring grid points.
 * @note OpenMP is utilized for parallelization to enhance performance by distributing the computation across multiple threads.
 *
 * @author Lars Hoffmann
  * @ingroup mptrac_meteorology
 */
void read_met_detrend(
  const ctl_t * ctl,
  met_t * met);

/**
 * @brief Extrapolates meteorological data.
 *
 * This function scans each pressure column from the model top downward
 * until the first nonfinite temperature or wind component is encountered.
 * From that level downward, temperature, winds, humidity, ozone and
 * cloud fields are copied from the adjacent level above. It is intended
 * for missing near-surface or below-ground data, not arbitrary gaps.
 *
 * @param met Meteorological fields, modified in place.
 * @pre The topmost level must contain finite temperature and winds.
 *
 * @author Lars Hoffmann
  * @ingroup mptrac_meteorology
 */
void read_met_extrapolate(
  met_t * met);

/**
 * @brief Calculates geopotential heights from meteorological data.
 *
 * This function calculates geopotential heights from provided
 * meteorological data using the hydrostatic equation.  Geopotential
 * heights are computed column-wise for each grid point based on the
 * temperature, pressure, and surface height information.  Optionally,
 * the calculated geopotential heights can be smoothed horizontally
 * using a weighted averaging scheme.
 *
 * @param ctl A pointer to a structure containing control parameters.
 * @param met A pointer to a structure containing meteorological data.
 *
 * The function performs the following steps:
 * - Sets up a timer to monitor the geopotential height calculation time.
 * - Calculates the logarithm of pressure levels for efficient computation.
 * - Applies the hydrostatic equation to determine geopotential heights based on temperature, pressure, and height information.
 * - Optionally, performs horizontal smoothing on the calculated geopotential heights.
 * - Updates the meteorological data structure with the computed geopotential heights.
 *
 * @note The hydrostatic equation is utilized to calculate geopotential heights, ensuring consistency with atmospheric conditions.
 *       Optionally, horizontal smoothing can be applied to the calculated geopotential heights to reduce spatial variability.
 *       OpenMP is utilized for parallelization to enhance performance by distributing the computation across multiple threads.
 *
 * @author Lars Hoffmann
  * @ingroup mptrac_meteorology
 */
void read_met_geopot(
  const ctl_t * ctl,
  met_t * met);

/**
 * @brief Reads meteorological data from a grib file and processes it.
 *
 * This function reads meteorological data from a grib file specified
 * by the `filename` parameter, using the ECCODES library. It reads
 * grid, surface, and vertical level data, constructs native-level pressures from hybrid coefficients and surface
 * pressure. Subsequent meteorological preprocessing and derived diagnostics
 * are performed by mptrac_read_met().
 *
 * @param filename A constant character pointer representing the name of the grib files to read the 
 * meteorological data from. The sf or ml suffixes indicating surface or multi-level data should be replaced with XX.
 * @param ctl A pointer to a `ctl_t` structure, which contains control parameters for reading and 
 * processing the meteorological data.
 * @param met A pointer to a `met_t` structure that will store the meteorological data read and 
 * read from the GRIB files.
 *
 * @return Returns 1 on success, or 0 if the file cannot be opened.
 *
 * @note
 * - The function reads grid data, vertical level data, and surface data from the file, and processes 
 * the data to calculate additional meteorological parameters.
 * - If the file cannot be opened, the function logs a warning and returns 0.
 *
 * @author Nils Nobre Wittwer
  * @ingroup mptrac_meteorology
 */
int read_met_grib(
  const char *filename,
  const ctl_t * ctl,
  met_t * met);

/**
 * @brief Reads global meteorological information from a grib file.
 *
 * This function reads meteorological grid information from a grib
 * file, including time and spatial dimensions. The function computes the 
 * latitude and longitude grid based on the provided boundaries and increment values.
 *
 * @param handles A pointer to an array of codes_handle pointers representing the grib messages.
 * @param count_handles The total number of grib messages in the handles array.
 * @param met A pointer to a structure to store meteorological data.
 *
 * The function performs the following steps:
 * - Sets up a timer to monitor the reading time for meteorological grid information.
 * - Determines the time information from the data file.
 * - Retrieves grid dimensions (longitude, latitude, and vertical levels) from the grib file.
 * - Reads longitudes and latitudes boundaries and increments from the grib file and computes the grid.
 * - Logs the retrieved grid information for verification and debugging purposes.
 *
 * @author Nils Nobre Wittwer
  * @ingroup mptrac_meteorology
 */
void read_met_grib_grid(
  codes_handle ** handles,
  int count_handles,
  met_t * met);

/**
 * @brief Reads meteorological variables at different vertical levels from a grib file.
 *
 * This function reads meteorological variables such as temperature,
 * wind components, specific humidity, ozone data, cloud parameters,
 * and cloud cover at various vertical levels from a grib file.
 *
 * @param handles A pointer to an array of codes_handle pointers representing the grib messages.
 * @param num_messages The total number of grib messages in the handles array.
 * @param ctl A pointer to a structure containing control parameters.
 * @param met A pointer to a structure to store meteorological data.
 *
 * The function performs the following steps:
 * - Sets up a timer to monitor the reading time for meteorological level data.
 * - Reads meteorological variables from the grib file.
 * - Checks the ordering of pressure levels to ensure they are in descending order.
 *
 * @author Nils Nobre Wittwer
  * @ingroup mptrac_meteorology
 */
void read_met_grib_levels(
  codes_handle ** handles,
  const int num_messages,
  const ctl_t * ctl,
  met_t * met);

/**
 * @brief Reads surface meteorological data from a grib file and stores it in the meteorological data structure.
 *
 * This function reads various surface meteorological variables from a
 * grib file and stores them in the provided meteorological data
 * structure.  Depending on the configuration, it may read data for
 * surface pressure, geopotential height, temperature, zonal and
 * meridional wind components, land-sea mask, and sea surface
 * temperature.
 *
 * @param handles A pointer to an array of codes_handle pointers representing the grib messages.
 * @param num_messages The total number of grib messages in the handles array.
 * @param ctl A pointer to a structure containing control parameters.
 * @param met A pointer to a structure to store meteorological data.
 *
 * The function performs the following steps:
 * - Sets a timer for performance monitoring.
 * - Reads surface meteorological data based on the configuration:
 * - Reads surface pressure from "lnsp", "ps", or "sp" variables.
 * - Converts surface pressure to Pa.
 * - Reads geopotential height at the surface from "z" or "zm" variables.
 * - Reads surface temperature from "t2m" or "2t" variables.
 * - Reads zonal wind at the surface from "u10m" or "10u" variables.
 * - Reads meridional wind at the surface from "v10m" or "10v" variables.
 * - Reads land-sea mask from "lsm" variable.
 * - Reads sea surface temperature from "sstk" or "sst" variables.
 *
 * @author Nils Nobre Wittwer
  * @ingroup mptrac_meteorology
 */
void read_met_grib_surface(
  codes_handle ** handles,
  const int num_messages,
  const ctl_t * ctl,
  met_t * met);

/**
 * @brief Interpolates meteorological data to specified pressure levels.
 *
 * This function interpolates meteorological data from model levels to pressure levels.
 * Linear interpolation in pressure is performed in parallel over the spatial grid defined in the 
 * meteorological data structure.
 *
 * @param[in] ctl A pointer to a control structure containing the number of pressure levels (`met_np`)
 *                and the pressure levels themselves (`met_p`).
 * @param[in] met A pointer to a meteorological data structure containing the grid dimensions 
 *                (`nx`, `ny`) and the pressure profile (`pl`).
 * @param[in, out] var A 3D array containing the meteorological variable to be interpolated.
 *                      On output, this array will contain the interpolated values at the specified
 *                      pressure levels.
 * @param[in] varname A string representing the name of the meteorological variable being interpolated.
 *
 * This function performs the following steps:
 * - Sets a timer for the operation.
 * - Logs the start of the interpolation process with the variable name.
 * - Loops over the spatial columns (grid points).
 * - For each column, copies the pressure profile.
 * - Interpolates the meteorological variable to the specified pressure levels.
 * - Copies the interpolated data back into the `var` array.
 *
 * @note Source pressure profiles may be ascending or descending. Target
 * pressures outside the source range are clamped to the nearest endpoint.
 * The input variable is overwritten, but met->np and met->p are not changed.
 * The interpolation is performed in parallel using OpenMP.
 *
 * @author Lars Hoffmann
  * @ingroup mptrac_meteorology
 */
void read_met_ml2pl(
  const ctl_t * ctl,
  const met_t * met,
  float var[EX][EY][EP],
  const char *varname);

/**
 * @brief Makes zeta and pressure profiles monotone.
 *
 * This function ensures that zeta and pressure profiles are monotone
 * increasing and decreasing with altitude.  It iterates over each
 * grid point and each level to identify inversions and linearly
 * interpolate between them to maintain monotonicity.  The
 * interpolation is performed for both zeta and pressure profiles.
 *
 * @param ctl A pointer to a control parameter structure.
 * @param met A pointer to a structure containing meteorological data.
 *
 * The function performs the following steps:
 * - Sets up a timer to monitor the processing time.
 * - Iterates over each grid point in parallel using OpenMP.
 * - Identifies inversions in both zeta and pressure profiles and interpolates linearly between them to make zeta increase and pressure decrease with native level index.
 *
 * @note Only active for ADVECT_VERT_COORD=1. Interpolation across inversions
 * uses the hybrid coordinate. The algorithm requires an upper level beyond
 * each inversion with a value that restores the expected ordering.
 *
 * @author Jan Clemens
  * @ingroup mptrac_meteorology
 */
void read_met_monotonize(
  const ctl_t * ctl,
  met_t * met);

/**
 * @brief Reads meteorological data from a NetCDF file and processes it.
 *
 * This function reads meteorological data from a NetCDF file specified by the `filename` parameter, 
 * using the NetCDF library. It reads grid, surface, and vertical level data, including native-level
 * conversion as configured. Further meteorological preprocessing and derived
 * diagnostics are performed by mptrac_read_met().
 *
 * @param filename A constant character pointer representing the name of the NetCDF file to read the 
 * meteorological data from.
 * @param ctl A pointer to a `ctl_t` structure, which contains control parameters for reading and 
 * processing the meteorological data.
 * @param met A pointer to a `met_t` structure that will store the meteorological data read and 
 * processed from the NetCDF file.
 * @param dd A pointer to an `dd_t` structure containing MPI information, including rank and neighbours.
 * @param pv_supplied Set to one when the input contains a PV field, or zero otherwise.
 *
 * @return Returns 1 on success, or 0 if the file cannot be opened.
 *
 * @note
 * - The function opens the NetCDF file in read-only mode using `nc_open` and handles any errors 
 * during the file opening process.
 * - The function reads grid data, vertical level data, and surface data from the file, and processes 
 * the data to calculate additional meteorological parameters.
 * - If the file cannot be opened, the function logs a warning and returns 0.
 * - It is important to ensure that the NetCDF file contains the expected structure for meteorological 
 * data (grid, levels, surface data).
 *
 * @author Lars Hoffmann
  * @ingroup mptrac_meteorology
 */
int read_met_nc(
  const char *filename,
  const ctl_t * ctl,
  met_t * met,
  dd_t * dd,
  int *pv_supplied);

#ifdef DD
/**
 * @brief Prepare host buffers for global NetCDF slice redistribution.
 *
 * All ranks gather their DD read windows once per meteorological file.
 * The local and packing buffers are sized to the current grid; the global
 * slice is allocated only when a rank first reads a field. Call
 * dd_met_nc_free() after the file has been read.
 *
 * @param dd Domain decomposition state and destination for the buffers.
 * @param met Local meteorological grid dimensions including halos.
 *
 * @author OpenAI Codex
  * @ingroup mptrac_parallel
 */
void dd_met_nc_init(
  dd_t * dd,
  const met_t * met);

/**
 * @brief Release host buffers used for global NetCDF slice redistribution.
 *
 * Clears the buffer pointers so the same DD state can be initialized for
 * another meteorological file.
 *
 * @param dd Domain decomposition state containing the buffers.
 * @author OpenAI Codex
  * @ingroup mptrac_parallel
 */
void dd_met_nc_free(
  dd_t * dd);

/**
 * @brief Pack a rank's DD window from a global horizontal field.
 *
 * Copies the inner window and periodic longitude halo, including corners,
 * into a latitude-major buffer with longitude fastest.
 *
 * @param global Complete horizontal field.
 * @param packed Destination DD window.
 * @param geometry Eight window geometry entries for the destination rank.
 * @param nx Number of longitudes in the global field.
 * @author OpenAI Codex
  * @ingroup mptrac_parallel
 */
void dd_met_nc_pack(
  const float *global,
  float *packed,
  const unsigned long long *geometry,
  size_t nx);

/**
 * @brief Read and redistribute one global horizontal NetCDF slice.
 *
 * The selected reader rank reads the first time record and sends packed
 * windows to the other ranks in chunks no larger than INT_MAX elements.
 * Reader rank selection and MPI communication follow the level index.
 *
 * @param ncid Open NetCDF file identifier.
 * @param varid NetCDF variable identifier.
 * @param ndims Variable dimension count (3 for surface, 4 for levels).
 * @param level Zero-based level index; zero for surface fields.
 * @param dd Domain decomposition state with initialized host buffers.
 * @return Rank-local raw float slice, overwritten by the next call and
 * invalidated by dd_met_nc_free().
 * @author OpenAI Codex
  * @ingroup mptrac_parallel
 */
const float *dd_met_nc_read(
  int ncid,
  int varid,
  int ndims,
  int level,
  dd_t * dd);

/**
 * @brief Validate a NetCDF variable for global horizontal-slice reading.
 *
 * Requires time first, latitude before longitude, and global grid lengths;
 * four-dimensional fields must also contain the expected vertical levels.
 * Invalid layouts cause a fatal error.
 *
 * @param ncid Open NetCDF file identifier.
 * @param varid NetCDF variable identifier.
 * @param ndims Expected dimension count (3 or 4).
 * @param dd Domain decomposition state with global grid dimensions.
 * @param levels Expected level count for four-dimensional fields.
 * @author OpenAI Codex
  * @ingroup mptrac_parallel
 */
void dd_met_nc_check_var(
  int ncid,
  int varid,
  int ndims,
  const dd_t * dd,
  int levels);
#endif

/**
 * @brief Reads meteorological grid data from NetCDF files with domain decomposition.
 *
 * The `read_met_nc_grid` function reads meteorological data from NetCDF files and processes it
 * with domain decomposition for parallel processing. It extracts time information, grid dimensions,
 * and coordinates, and sets up hyperslabs for subdomains and halos. It also reads pressure levels
 * and handles model level and surface data.
 *
 * @param filename A string representing the filename of the NetCDF file to read.
 * @param ncid A NetCDF file ID.
 * @param ctl A pointer to a `ctl_t` structure containing control parameters.
 * @param met A pointer to a `met_t` structure where meteorological data will be stored.
 * @param dd A pointer to an `dd_t` structure containing MPI information, including rank and neighbours.
 *
 * The function performs the following steps:
 * - Sets filenames for meteorological data files.
 * - Extracts time information from the filename or NetCDF file.
 * - Validates the time information and logs it.
 * - Retrieves global and local grid dimensions and checks for regular grid spacing.
 * - Sets up hyperslabs for subdomains and halos, considering edge cases.
 * - Adjusts grid dimensions and coordinates for subdomains and halos.
 * - Reads pressure levels and computes the 3D pressure field.
 * - Handles model level and surface data using GRIB handles.
 * - Reads grid data and surface data from the respective files.
 * - Computes the 3D pressure field and reads model level data.
 *
 * @note This function assumes that the input filename and structures are properly initialized.
 * It uses MPI for parallel processing and handles domain decomposition.
 * The function is designed to work with NetCDF and GRIB file formats.
 * It logs various stages of processing for debugging and validation purposes.
 *
 * @author Lars Hoffmann
 * @author Jan Clemens
  * @ingroup mptrac_meteorology
 */
void read_met_nc_grid(
  const char *filename,
  const int ncid,
  const ctl_t * ctl,
  met_t * met,
  dd_t * dd);

/**
 * @brief Reads and processes meteorological level data from NetCDF files with domain decomposition.
 *
 * The `read_met_nc_levels` function reads meteorological level data from a NetCDF file and processes it
 * for use in a domain decomposition context. It handles various meteorological parameters such as
 * temperature, wind components, humidity, ozone, cloud data, and vertical velocity. The function also
 * processes pressure levels and interpolates data between model and pressure levels as needed.
 *
 * @param ncid An integer representing the NetCDF file ID.
 * @param ctl A pointer to a `ctl_t` structure containing control parameters and settings.
 * @param met A pointer to a `met_t` structure where meteorological level data will be stored.
 * @param dd A pointer to an `dd_t` structure containing MPI information, including rank and neighbours.
 *
 * The function performs the following steps:
 * - Reads temperature, horizontal wind components, and vertical velocity data.
 * - Processes water vapor data, handling both specific and relative humidity.
 * - Reads ozone and various cloud-related data such as liquid water content, ice water content, and cloud cover.
 * - Processes zeta and zeta_dot data.
 * - Stores velocities on model levels and saves the number of model levels.
 * - Computes pressure on model levels using different methods based on control parameters.
 * - Checks the ordering of pressure levels to ensure they are monotonic.
 * - Interpolates meteorological variables from model levels to pressure levels if specified.
 * - Validates the ordering of pressure levels to ensure they are in descending order.
 *
 * @return One when the input contains a PV field, or zero otherwise.
 *
 * @note This function assumes that the NetCDF file ID and structures are properly initialized.
 * It is designed to work with NetCDF files and uses OpenMP for parallel processing.
 * The function logs errors and warnings for missing or unreadable data fields and handles different data formats.
 *
 * @author Lars Hoffmann
 * @author Jan Clemens
  * @ingroup mptrac_meteorology
 */
int read_met_nc_levels(
  const int ncid,
  const ctl_t * ctl,
  met_t * met,
  dd_t * dd);

/**
 * @brief Reads and processes surface meteorological data from NetCDF files with domain decomposition.
 *
 * The `read_met_nc_surface` function reads surface meteorological data from a NetCDF file
 * and processes it for use in a domain decomposition context. It handles various surface parameters
 * such as pressure, geopotential height, temperature, wind components, and other relevant meteorological
 * data. The function is designed to work with different meteorological data formats and configurations.
 *
 * @param ncid An integer representing the NetCDF file ID.
 * @param ctl A pointer to a `ctl_t` structure containing control parameters and settings.
 * @param met A pointer to a `met_t` structure where surface meteorological data will be stored.
 * @param dd A pointer to an `dd_t` structure containing MPI information, including rank and neighbours.
 *
 * The function performs the following steps:
 * - Reads surface pressure data and converts it if necessary.
 * - Handles different data formats for MPTRAC and CLaMS meteorological data.
 * - Reads geopotential height at the surface and processes it based on the data format.
 * - Optionally converts `zm` surface geopotential data from m^2 s^-2 to km when `MET_GP2Z = 1`.
 * - Retrieves surface temperature, zonal and meridional wind, and other surface parameters.
 * - Logs warnings if specific data fields cannot be read.
 * - Uses helper functions to read 2D and 3D data fields from the NetCDF file.
 * - Processes and stores the read data into the provided meteorological data structure.
 *
 * @note This function assumes that the NetCDF file ID and structures are properly initialized.
 * It is designed to work with NetCDF files and uses MPI for parallel processing.
 * The function logs warnings for missing or unreadable data fields and handles different data formats.
 *
 * @author Lars Hoffmann
 * @author Jan Clemens
  * @ingroup mptrac_meteorology
 */
void read_met_nc_surface(
  const int ncid,
  const ctl_t * ctl,
  met_t * met,
  dd_t * dd);

/**
 * @brief Reads a 2-dimensional meteorological variable from a NetCDF file.
 *
 * This function reads a 2-dimensional meteorological variable from a
 * NetCDF file and stores it in a specified destination array.  It
 * supports both packed and unpacked data formats and handles missing
 * values and scaling factors accordingly.  The function also checks
 * the meteorological data layout to ensure correct data copying.
 *
 * @param ncid The NetCDF file ID.
 * @param varnames Array of variable names in order of preference.
 * @param nvarnames Number of entries in varnames.
 * @param ctl A pointer to a structure containing control parameters.
 * @param met A pointer to a structure containing meteorological data.
 * @param dd  A pointer to an `dd_t` structure containing MPI information, including rank and neighbours.
 * @param dest The destination array to store the read data.
 * @param scl A scaling factor to apply to the read data.
 * @param init Flag indicating whether to initialize the destination array before reading.
 * @return Returns 1 if a named variable is read, or 0 if no candidate exists.
 * NetCDF read errors are fatal.
 *
 * @note Packed short decoding requires MET_NC_SCALE, both scale_factor and
 * add_offset attributes, no DD, and MET_CONVENTION=0. Otherwise the float
 * read path is used. Missing markers (except zero) and values with magnitude
 * at least 1e14 before the caller's scaling are mapped to NaN.
 * With init=0, scaled values are added to the existing destination;
 * with init nonzero, the destination is reset before accumulation.
 *
 * @author Lars Hoffmann
  * @ingroup mptrac_meteorology
 */
int read_met_nc_2d(
  const int ncid,
  const char *const varnames[],
  const size_t nvarnames,
  const ctl_t * ctl,
  const met_t * met,
  dd_t * dd,
  float dest[EX][EY],
  const float scl,
  const int init);

/**
 * @brief Reads a 3-dimensional meteorological variable from a NetCDF file.
 *
 * This function reads a 3-dimensional meteorological variable from a
 * NetCDF file and stores it in a specified destination array. It
 * supports both packed and unpacked data formats and handles missing
 * values and scaling factors accordingly. The function also checks
 * the meteorological data layout to ensure correct data copying.
 *
 * @param ncid The NetCDF file ID.
 * @param varnames Array of variable names in order of preference.
 * @param nvarnames Number of entries in varnames.
 * @param ctl A pointer to a structure containing control parameters.
 * @param met A pointer to a structure containing meteorological data.
 * @param dd A pointer to an `dd_t` structure containing MPI information, including rank and neighbours.
 * @param dest The destination array to store the read data.
 * @param scl A scaling factor to apply to the read data.
 * @return Returns 1 if a named variable is read, or 0 if no candidate exists.
 * NetCDF read errors are fatal.
 *
 * @note Packed short decoding requires MET_NC_SCALE, both scale_factor and
 * add_offset attributes, no DD, and MET_CONVENTION=0. Otherwise the float
 * read path is used. Missing markers (except zero) and values with magnitude
 * at least 1e14 before the caller's scaling are mapped to NaN.
 *
 * @author Lars Hoffmann
  * @ingroup mptrac_meteorology
 */
int read_met_nc_3d(
  const int ncid,
  const char *const varnames[],
  const size_t nvarnames,
  const ctl_t * ctl,
  const met_t * met,
  dd_t * dd,
  float dest[EX][EY][EP],
  const float scl);

/**
 * @brief Computes the planetary boundary layer (PBL) pressure based on meteorological data.
 *
 * This function determines the PBL pressure for each grid point using one of four methods:
 * 0. Read PBL pressure from meteo data file.
 * 1. Read PBL heights from meteo data file and convert to pressure.
 * 2. Determine PBL pressure based on bulk Richardson number criterion.
 * 3. Determine PBL pressure Based on potential temperature difference.
 * The calculated PBL height is constrained by user-defined minimum and maximum limits.
 *
 * @param[in] ctl Pointer to the control structure (`ctl_t`), which contains
 *                parameters controlling the PBL calculation.
 * @param[in,out] met Pointer to the meteorological data structure (`met_t`), 
 *                    which contains grid and atmospheric data.
 *                    The `met->pbl` array is updated with the calculated PBL pressure.
 *
 * Method 0 (Precomputed PBL pressure from file):
 * - Read PBL pressure from meteo data file.
 *
 * Method 1 (Precomputed PBL height from file):
 * - Read PBL height from meteo data file.
 * - Interpolates the PBL pressure using the geopotential heights from the meteo file.
 *
 * Method 2 (Richardson number criterion):
 * - Implements a method based on the bulk Richardson number (critical value: Ri = 0.25).
 * - Iteratively evaluates vertical levels, calculating wind shear, and thermal gradients,
 *   until the Richardson number exceeds the critical threshold.
 * - Interpolates between levels to find the precise height.
 *
 * Method 3 (Potential temperature difference):
 * - Computes the PBL height as the altitude where the potential temperature exceeds
 *   the surface value by 2 K.
 * - Interpolates between levels to find the precise height.
 *
 * Final Adjustments:
 * - Ensures the PBL height respects user-defined minimum and maximum thresholds.
 *
 * @note Method 2 is a standard method for estimating PBL depths, but
 * the current implementation seems to underestimate PBL depths
 * compared to ECMWF PBL data or Method 3. Therefore, Method 3, is
 * selected by default. If PBL heights are available from the meteo
 * data files, it is recommended to select Method 1.
 *
 * @author Lars Hoffmann
  * @ingroup mptrac_meteorology
 */
void read_met_pbl(
  const ctl_t * ctl,
  met_t * met);

/**
 * @brief Applies periodic boundary conditions to meteorological data along longitudinal axis.
 *
 * This function applies periodic boundary conditions to
 * meteorological data along the longitudinal axis.  It checks if the
 * sum of the longitude span and the first grid spacing is approximately
 * equal to 360 degrees, indicating periodicity.  If the condition is met, the
 * function increases the longitude counter, sets the longitude value
 * for the new grid point, and copies meteorological data from the
 * first grid point to the last grid point to ensure periodicity.
 *
 * @param met A pointer to a structure containing meteorological data.
 *
 * The function performs the following steps:
 * - Sets timer for performance monitoring.
 * - Checks if the sum of the longitude span and the first grid spacing
 *   is approximately equal to 360 degrees, indicating periodicity.
 * - If periodicity is confirmed:
 *   - Increases the longitude counter.
 *   - Sets the longitude value for the new grid point by adding the difference between the second and first longitudes
 *     to the longitude of the penultimate grid point.
 *   - Copies meteorological data from the first grid point to the last grid point to ensure periodicity:
 *     - Surface variables (e.g., pressure, temperature, wind speed, land-sea mask, sea surface temperature) are copied.
 *     - Meteorological variables at each pressure level are copied.
 *     - Meteorological variables at each hybrid pressure level are copied.
 *
 * @note This function is useful for generating continuous meteorological fields over a periodic domain, which is common in atmospheric modeling, especially for global simulations.
 *
 * @author Lars Hoffmann
  * @ingroup mptrac_meteorology
 */
void read_met_periodic(
  met_t * met);

/**
 * @brief Applies a fix for polar winds in meteorological data.
 *
 * This function applies a fix for polar winds in meteorological data,
 * particularly focusing on the u and v wind components.  It checks if
 * the latitudes at the top and bottom of the grid are close to the
 * poles.  If so, it transforms the winds at the adjacent latitude ring into
 * Cartesian coordinates, takes their mean, and replaces the winds at
 * 90-degree latitude with this mean, effectively fixing the
 * unrealistic behavior of winds at the poles.
 *
 * @param met A pointer to a structure containing meteorological data.
 *
 * The function performs the following steps:
 * - Sets a timer for performance monitoring.
 * - Checks if the latitudes at the top and bottom of the grid are close to the poles (within 0.001 degree latitude of the poles).
 * - For each hemisphere (north and south):
 *   - Sets latitude indices for the adjacent latitude ring and the polar row.
 *   - Determines the sign of longitude adjustments based on the hemisphere.
 *   - Constructs lookup tables for cosine and sine of longitudes.
 *   - Loops over pressure levels and performs the following operations:
 *     - Transforms u and v wind components at the adjacent latitude ring into Cartesian coordinates and calculates their mean.
 *     - Replaces u and v wind components at 90 degrees latitude with the calculated mean, effectively fixing the polar winds.
 *
 * @note Projected grids and grids without both polar rows are left unchanged.
 * @note This function is useful for correcting unrealistic behavior of winds near the poles in meteorological data, which can affect various atmospheric simulations.
 * @note Based on a Python code provided by Jens-Uwe Grooß.
 *
 * @author Lars Hoffmann
  * @ingroup mptrac_meteorology
 */
void read_met_polar_winds(
  met_t * met);

/**
 * @brief Calculates potential vorticity (PV) from meteorological data.
 *
 * This function calculates the potential vorticity (PV) from the
 * provided meteorological data.  It employs finite difference methods
 * to estimate gradients of temperature, wind components, and pressure
 * in longitude, latitude, and pressure dimensions. These gradients
 * are then used to compute PV at each grid point.  Additionally, a
 * fix for polar regions is applied to ensure smoothness of PV values
 * in these regions.
 *
 * @param met A pointer to a structure containing meteorological data.
 *
 * The function performs the following steps:
 * - Sets a timer for performance monitoring.
 * - Computes powers for pressure calculation.
 * - Loops over grid points in longitude:
 *   - Sets latitude indices.
 *   - Loops over grid points in latitude:
 *     - Sets indices and auxiliary variables.
 *     - Loops over pressure levels:
 *       - Computes gradients in longitude, latitude, and pressure.
 *       - Calculates PV using computed gradients.
 * - Applies a fix for polar regions to ensure smoothness of PV values.
 *
 * @note Potential vorticity is a fundamental quantity in atmospheric dynamics, representing the potential of a fluid parcel to rotate due to changes in pressure, temperature, and wind fields.
 * @note For UTM grids, this function sets PV to `NaN` because geographic latitude is unavailable.
 * @note Based on a Python code by Mathew Barlow (https://github.com/mathewbarlow/potential-vorticity).
 *
 * @author Lars Hoffmann
  * @ingroup mptrac_meteorology
 */
void read_met_pv(
  met_t * met);

/**
 * @brief Calculates the total column ozone from meteorological ozone data.
 *
 * This function calculates the total column ozone from the provided
 * meteorological ozone data.  It integrates ozone mass per unit area hydrostatically in pressure
 * coordinates, using the mean mole fraction of each adjacent level pair.
 * Only complete layers whose lower pressure level is at or above the
 * local surface are included; no partial surface layer is integrated.  The result is then
 * converted to Dobson units, which represent the thickness of the
 * ozone layer if compressed into one layer at standard temperature
 * and pressure.
 *
 * @param met A pointer to a structure containing meteorological ozone data.
 *
 * The function performs the following steps:
 * - Sets a timer for performance monitoring.
 * - Loops over columns in longitude and latitude:
 *   - Integrates ozone mole fractions weighted by pressure thickness, molar mass ratio and inverse gravity.
 *   - Converts the integrated ozone density to Dobson units.
 *
 * @note Total column ozone is a critical metric for understanding ozone distribution in the atmosphere, with implications for climate, air quality, and UV radiation.
 *
 * @author Lars Hoffmann
  * @ingroup mptrac_meteorology
 */
void read_met_ozone(
  met_t * met);

/**
 * @brief Downsamples meteorological data based on specified parameters.
 *
 * This function downsamples meteorological data based on the provided
 * control parameters.  It reduces the resolution of meteorological
 * data by averaging over specified intervals in longitude, latitude,
 * and pressure-level indices. Smoothing uses separable tapered weights,
 * normalized at each sampled grid point; the longitude stencil wraps,
 * while latitude and pressure stencils are truncated at the edges.
 *
 * @param ctl A pointer to a structure containing control parameters for downsampling.
 * @param met A pointer to a structure containing meteorological data to be downsampled.
 *
 * The function performs the following steps:
 * - Checks if downsampling parameters are set to a value less than or equal to 1, if so, returns without downsampling.
 * - Sets a timer for performance monitoring.
 * - Allocates memory for a temporary meteorological data structure.
 * - Copies metadata from the original structure to the temporary structure.
 * - Performs downsampling by smoothing over specified intervals:
 *   - Computes weighted averages over the specified intervals.
 *   - Updates the temporary structure with the smoothed values.
 * - Downsamples the smoothed data:
 *   - Updates longitude and latitude arrays with downsampled values.
 *   - Stores downsampled meteorological variables in the original structure.
 * - Frees memory allocated for the temporary structure.
 *
 * @note Downsampling meteorological data can be useful for reducing computational cost while preserving essential features for modeling and analysis.
 *
 * @author Lars Hoffmann
  * @ingroup mptrac_meteorology
 */
void read_met_sample(
  const ctl_t * ctl,
  met_t * met);

/**
 * @brief Calculates the tropopause and related meteorological variables based on various methods and stores the results in the meteorological data structure.
 *
 * This function calculates the tropopause and related meteorological
 * variables using different methods specified by the control
 * parameters.  The calculated tropopause pressure is stored in the
 * provided meteorological data structure.
 *
 * @param ctl A pointer to a structure containing control parameters.
 * @param clim A pointer to the climatological data structure.
 * @param met A pointer to the meteorological data structure to store the calculated tropopause pressure and related variables.
 *
 * The function performs the following steps:
 * - Sets a timer for performance monitoring.
 * - Retrieves altitude and pressure profiles from the meteorological data structure.
 * - Depending on the control parameters (ctl->met_tropo), it calculates the tropopause using one of the following methods:
 *   - If ctl->met_tropo == 0, it does not calculate the tropopause and assigns NaN values to the tropopause pressure.
 *   - If ctl->met_tropo == 1, it uses tropopause climatology to estimate the tropopause pressure based on latitude and time.
 *   - If ctl->met_tropo == 2, it calculates the tropopause based on the cold point method, finding the altitude where the temperature is at a minimum.
 *   - If ctl->met_tropo == 3 or ctl->met_tropo == 4, it calculates the tropopause using the WMO definition, which involves identifying a sharp temperature lapse rate between two pressure levels.
 *   - If ctl->met_tropo == 5, it calculates the dynamical tropopause based on potential vorticity and potential temperature profiles.
 * - Interpolates temperature, geopotential height, and water vapor content to the tropopause pressure level using spatial interpolation.
 * - Stores the interpolated values in the meteorological data structure.
 *
 * @note The function supports parallelization using OpenMP directives to improve performance.
 *
 * @author Lars Hoffmann
  * @ingroup mptrac_meteorology
 */
void read_met_tropo(
  const ctl_t * ctl,
  const clim_t * clim,
  met_t * met);

/**
 * @brief Reads observation data from a file and stores it in arrays.
 *
 * This function reads observation data from a specified file in
 * either ASCII or NetCDF format, depending on the value of the
 * OBS_TYPE control parameter. It stores the time, altitude,
 * longitude, latitude, and observation values in the provided arrays.
 *
 * @param filename The path to the observation data file.
 * @param ctl A pointer to a structure containing control parameters.
 * @param rt An array to store the time values of the observations.
 * @param rz An array to store the altitude values of the observations.
 * @param rlon An array to store the longitude values of the observations.
 * @param rlat An array to store the latitude values of the observations.
 * @param robs An array to store the observation values.
 * @param nobs A pointer to an integer variable to store the number of observations read.
 *
 * The function performs the following steps:
 * - Logs an informational message indicating the observation data file being read.
 * - Reads the observation data from the file based on the OBS_TYPE control parameter:
 *   - If ctl->obs_type == 0, it reads the data from an ASCII file using the read_obs_asc function.
 *   - If ctl->obs_type == 1, it reads the data from a NetCDF file using the read_obs_nc function.
 *   - If ctl->obs_type is neither 0 nor 1, it generates an error message indicating that the OBS_TYPE must be set to 0 or 1.
 * - Checks if the time values are in ascending order and generates an error message if not.
 * - Logs statistical information about the observation data, including the number of observations, time range, altitude range, longitude range, latitude range, and observation value range.
 *
 * @note The function assumes that the observation data file is formatted correctly and that the arrays provided have sufficient memory allocated to store the data.
 *
 * @author Lars Hoffmann
 * @author Mingzhao Liu
  * @ingroup mptrac_io
 */
void read_obs(
  const char *filename,
  const ctl_t * ctl,
  double *rt,
  double *rz,
  double *rlon,
  double *rlat,
  double *robs,
  int *nobs);

/**
 * @brief Reads observation data from an ASCII file.
 *
 * This function reads observation data from a specified ASCII
 * file. It extracts time, altitude, longitude, latitude, and
 * observation values from each line of the file and stores them in
 * the provided arrays.
 *
 * @param filename The path to the ASCII file containing the observation data.
 * @param rt An array to store the time values of the observations.
 * @param rz An array to store the altitude values of the observations.
 * @param rlon An array to store the longitude values of the observations.
 * @param rlat An array to store the latitude values of the observations.
 * @param robs An array to store the observation values.
 * @param nobs A pointer to an integer variable to store the number of observations read.
 *
 * The function performs the following steps:
 * - Attempts to open the specified observation data file in read mode.
 * - Reads each line of the file and parses it to extract the time, altitude, longitude, latitude, and observation values using the sscanf function.
 * - Stores the extracted values in the respective arrays.
 * - Checks if the number of observations exceeds the maximum allowed limit (NOBS) and generates an error message if so.
 * - Closes the observation data file after reading all data.
 *
 * @note The function assumes that the observation data file is properly formatted and that the arrays provided have sufficient memory allocated to store the data.
 *
 * @author Lars Hoffmann
  * @ingroup mptrac_io
 */
void read_obs_asc(
  const char *filename,
  double *rt,
  double *rz,
  double *rlon,
  double *rlat,
  double *robs,
  int *nobs);

/**
 * @brief Reads observation data from a NetCDF file.
 *
 * This function reads observation data from a specified NetCDF
 * file. It extracts time, altitude, longitude, latitude, and
 * observation values from the variables in the NetCDF file and stores
 * them in the provided arrays.
 *
 * @param filename The path to the NetCDF file containing the observation data.
 * @param rt An array to store the time values of the observations.
 * @param rz An array to store the altitude values of the observations.
 * @param rlon An array to store the longitude values of the observations.
 * @param rlat An array to store the latitude values of the observations.
 * @param robs An array to store the observation values.
 * @param nobs A pointer to an integer variable to store the number of observations read.
 *
 * The function performs the following steps:
 * - Attempts to open the specified NetCDF file in read-only mode using the nc_open function.
 * - Queries the dimensions of the 'nobs' variable in the NetCDF file to determine the number of observations using the NC_INQ_DIM macro.
 * - Reads the 'time', 'alt', 'lon', 'lat', and 'obs' variables from the NetCDF file using the NC_GET_DOUBLE macro and stores them in the respective arrays.
 * - Closes the NetCDF file after reading all data using the nc_close function.
 *
 * @note The function assumes that the NetCDF file contains the required variables ('time', 'alt', 'lon', 'lat', 'obs') and that the arrays provided have sufficient memory allocated to store the data.
 *
 * @author Lars Hoffmann
  * @ingroup mptrac_io
 */
void read_obs_nc(
  const char *filename,
  double *rt,
  double *rz,
  double *rlon,
  double *rlat,
  double *robs,
  int *nobs);

/**
 * @brief Scans a control file or command-line arguments for a specified variable.
 *
 * This function scans either a control file or command-line arguments
 * for a specified variable name and retrieves its value.  It searches
 * for the variable name in the control file or command-line arguments
 * and returns its corresponding value.  If the variable is not found,
 * it returns a default value specified by the user.
 *
 * @param filename The name of the control file to be scanned. If NULL, only command-line arguments will be scanned.
 * @param argc The number of command-line arguments.
 * @param argv An array of command-line arguments.
 * @param varname The name of the variable to be searched.
 * @param arridx The index of the variable array, if applicable. Set to -1 if not an array.
 * @param defvalue The default value to be returned if the variable is not found.
 * @param value A pointer to a character array to store the retrieved value.
 * @return The retrieved value of the variable as a double.
 *
 * The function performs the following steps:
 * - Attempts to open the specified control file in read mode using the fopen function. If the filename ends with a '-', the file is not opened.
 * - Constructs the full variable name based on the variable name and array index provided.
 * - Reads data from the control file, searching for the full variable name. If found, it sets the contain flag to 1 and breaks the loop.
 * - Searches through the command-line arguments for the full variable name. If found, it sets the value and contain flag and breaks the loop.
 * - Closes the control file if opened.
 * - If the variable is not found, it sets the value to the default value provided or throws an error if no default value is provided.
 * - Writes the variable name and its value to the log.
 * - Copies the retrieved value to the value parameter if it is not NULL.
 * - Returns the retrieved value as a double after converting it from a string using the atof function.
 *
 * @note This function assumes that the variable names and their values in the control file or command-line arguments are separated by whitespace.
 *
 * @author Lars Hoffmann
  * @ingroup mptrac_model
 */
double scan_ctl(
  const char *filename,
  int argc,
  char *argv[],
  const char *varname,
  const int arridx,
  const char *defvalue,
  char *value);

/**
 * @brief Calculates the sedimentation velocity of a particle in air.
 *
 * This function calculates the sedimentation velocity of a particle
 * in air using the given parameters.
 *
 * @param p The atmospheric pressure [hPa].
 * @param T The temperature [K].
 * @param rp The radius of the particle [microns].
 * @param rhop The density of the particle [kg/m^3].
 * @return The sedimentation velocity of the particle [m/s].
 *
 * The function performs the following steps:
 * - Converts the radius of the particle from microns to meters.
 * - Calculates the density of dry air using the given atmospheric pressure and temperature.
 * - Calculates the dynamic viscosity of air using Sutherland's formula.
 * - Calculates the thermal velocity of an air molecule using the given temperature.
 * - Calculates the mean free path of an air molecule.
 * - Computes the Knudsen number for air based on the ratio of mean free path to particle radius.
 * - Applies the Cunningham slip-flow correction factor to account for particle size.
 * - Computes the sedimentation velocity of the particle based on the difference in densities between the particle and air, incorporating the slip-flow correction.
 *
 * @note This function assumes that the ideal gas law and Stokes' law are applicable for calculating the sedimentation velocity of the particle.
 * @note Nonpositive or nonfinite particle radius or density gives zero velocity.
 *
 * @author Lars Hoffmann
  * @ingroup mptrac_chemistry
 */
double sedi(
  const double p,
  const double T,
  const double rp,
  const double rhop);

/**
 * @brief Performs spline interpolation or linear interpolation.
 *
 * This function interpolates a set of data points using either cubic
 * spline interpolation or linear interpolation, depending on the
 * specified method.
 *
 * @param x The array of x-coordinates of the data points.
 * @param y The array of y-coordinates of the data points.
 * @param n The number of data points.
 * @param x2 The array of x-coordinates where interpolation is required.
 * @param y2 The array to store the interpolated y-values.
 * @param n2 The number of points to interpolate.
 * @param method The interpolation method: 1 for cubic spline, any other value for linear interpolation.
 *
 * If the method is set to 1 (cubic spline interpolation):
 * - The function initializes a cubic spline interpolator using GSL.
 * - It interpolates the y-values at the specified x-coordinates using the spline.
 * - The interpolated y-values are stored in the provided y2 array.
 *
 * If the method is set to 0 (linear interpolation):
 * - The function performs linear interpolation between adjacent data points.
 * - It locates the interval where each interpolation point falls and calculates the interpolated y-value using linear interpolation.
 * - The interpolated y-values are stored in the provided y2 array.
 *
 * @note Input x must be strictly increasing (at least three points for cubic
 * spline or two for linear interpolation). Evaluation points x2 need not
 * be sorted. Both methods return the nearest endpoint value outside the grid.
 *
 * @author Lars Hoffmann
  * @ingroup mptrac_interpolation
 */
void spline(
  const double *x,
  const double *y,
  const int n,
  const double *x2,
  double *y2,
  const int n2,
  const int method);

/**
 * @brief Update a weighted mean and second central moment with one value.
 *
 * Uses Welford's online recurrence. The caller maintains the weight sum;
 * `weight_old` is its value before adding `w`. `m2` accumulates the weighted
 * squared deviations, so the population variance is `m2 / weight_sum` and
 * the population standard deviation is `sqrt(m2 / weight_sum)` for a
 * positive final weight sum. Zero weight leaves the statistics unchanged.
 * Negative or nonfinite weights and invalid accumulated weights cause an
 * error. Nonfinite data values propagate to the statistics rather than being
 * silently omitted.
 *
 * @param x New data value.
 * @param w Nonnegative statistical weight of the new value.
 * @param weight_old Accumulated weight before the new value.
 * @param mean Running weighted mean, updated in place.
 * @param m2 Running weighted second central moment, updated in place.
 *
 * @author OpenAI Codex
  * @ingroup mptrac_diagnostics
 */
void stats_welford_update(
  const double x,
  const double w,
  const double weight_old,
  double *mean,
  double *m2);

/**
 * @brief Calculates the standard deviation of a set of data.
 *
 * This function calculates the standard deviation of a set of
 * floating-point data values.
 *
 * @param data Pointer to the array of data values.
 * @param n Number of data values in the array.
 * @return The standard deviation of the data values. If the number of data values is less than or equal to 0, returns 0.
 *
 * The standard deviation is calculated using the formula:
 *
 * \f[ \sigma = \sqrt{\frac{\sum_{i=1}^{n} (x_i - \bar{x})^2}{n}} \f]
 *
 * where:
 * - \f$ \sigma \f$ is the standard deviation,
 * - \f$ x_i \f$ is each data value,
 * - \f$ \bar{x} \f$ is the mean of the data values, and 
 * - \f$ n \f$ is the total number of data values.
 *
 * @author Lars Hoffmann
  * @ingroup mptrac_diagnostics
 */
float stddev(
  const float *data,
  const int n);

/**
 * @brief Converts time components to seconds since January 1, 2000, 00:00:00 UTC.
 *
 * This function calculates the number of seconds elapsed since
 * January 1, 2000, 00:00:00 UTC, based on the provided year, month,
 * day, hour, minute, and second. It also includes a fractional part
 * to represent the remaining seconds.
 *
 * @param year The year.
 * @param mon The month (1-12).
 * @param day The day of the month (1-31).
 * @param hour The hour of the day (0-23).
 * @param min The minute (0-59).
 * @param sec The second (0-59).
 * @param remain The fractional part of seconds.
 * @param jsec Pointer to store the calculated number of seconds since January 1, 2000, 00:00:00 UTC.
 *
 * @note The function uses the timegm function, which is similar to mktime but operates in UTC.
 *
 * @author Lars Hoffmann
  * @ingroup mptrac_utilities
 */
void time2jsec(
  const int year,
  const int mon,
  const int day,
  const int hour,
  const int min,
  const int sec,
  const double remain,
  double *jsec);

/**
 * @brief Measures and reports elapsed time for named and grouped timers.
 *
 * The `timer` function measures elapsed time for a specified named
 * timer and an optional group of timers, accumulating time statistics
 * such as minimum, maximum, and mean elapsed times. It also provides
 * an option to log the timing statistics to an output.
 *
 * @param name A string representing the name of the timer.
 * @param group A string representing the group to which the timer belongs.
 * @param output An integer flag indicating whether to report the timing statistics (non-zero to report).
 *
 * The function keeps track of multiple timers and groups. When called, it:
 * - Gets the current time and calculates the elapsed time since the last call.
 * - Adds the elapsed time to the current timers' statistics.
 * - Reports the statistics if the `output` parameter is non-zero.
 * - Identifies the IDs of the next timer and group based on the provided `name` and `group`.
 * - Checks if the `name` and `group` are new, and if so, initializes them.
 * - Saves the starting time for the next measurement.
 *
 * @note The function uses OpenMP's `omp_get_wtime()` to get the current wall time.
 * @note The function maintains static arrays and variables to store timer names, groups, and statistics.
 * @note The maximum number of timers and groups is defined by the `NTIMER` macro.
 * 
 * @warning If the number of timers or groups exceeds `NTIMER`, the function will trigger an error message.
 * 
 * @author Lars Hoffmann
  * @ingroup mptrac_model
 */
void timer(
  const char *name,
  const char *group,
  const int output);

/**
 * @brief Extracts and converts a timestamp from a filename to Julian seconds.
 *
 * The `time_from_filename` function parses a given filename to
 * extract a timestamp and converts it to Julian seconds. The
 * timestamp is expected to follow a specific format and position
 * within the filename, defined by the `offset` parameter.
 *
 * @param filename A string representing the filename containing the timestamp.
 * @param offset An integer indicating the position from the end of the filename where the timestamp starts.
 * @param with_seconds An integer indicating if the filename contains seconds or not.
 *
 * @return The time in Julian seconds as a double.
 *
 * The function performs the following steps:
 * - Extracts the year, month, day, hour, minute and (optionally) second components of the timestamp
 *   from the filename using the given offset.
 * - Validates the extracted components to ensure they represent a valid date and time.
 * - Converts the validated date and time components to Julian seconds using the `time2jsec` function.
 * - Returns the computed time in Julian seconds.
 *
 * @note The expected formats of the timestamp in the filename are:
 *  - if with_seconds=0: `YYYY-MM-DD_HH-MM` (e.g., "2023-05-27_14-45")
 *  - if with_seconds=1: `YYYY-MM-DD_HH-MM-SS` (e.g., "2023-05-27_14-45-12")
 *
 * @warning If the extracted components do not represent a valid date and time, the function will trigger an error message.
 * 
 * @author Lars Hoffmann
  * @ingroup mptrac_utilities
 */
double time_from_filename(
  const char *filename,
  const int offset,
  const int with_seconds);

/**
 * @brief Computes a weighting factor based on tropopause pressure.
 *
 * This function calculates a weighting factor for a given pressure value in relation to 
 * the tropopause pressure. The climatological tropopause pressure pt is evaluated at the particle time
 * and latitude (UTM reference latitude for projected grids). The weighting factor is determined as follows:
 * - Returns 1 if the pressure is greater than pt / 0.866877899.
 * - Returns 0 if the pressure is less than pt * 0.866877899.
 * - Linearly interpolates between 1 and 0 within the range defined by the upper and lower limits.
 *
 * @param[in] ctl Pointer to the control data structure.
 * @param[in] clim Pointer to the climatology data structure.
 * @param[in] atm Pointer to the atmospheric data structure.
 * @param[in] ip Particle index in the atmospheric data.
 * 
 * @return Weighting factor (double) in the range [0, 1].
 *
 * @author Lars Hoffmann
  * @ingroup mptrac_mixing
 */
double tropo_weight(
  const ctl_t * ctl,
  const clim_t * clim,
  const atm_t * atm,
  const int ip);

/**
 * @brief Writes air parcel data to an ASCII file or gnuplot.
 *
 * The `write_atm_asc` function writes the atmospheric data stored in
 * the `atm` structure to an ASCII file specified by `filename` or to
 * pipe to gnuplot if requested. The output window is t +/- DT_MOD/2
 * (inclusive). ATM_FILTER=2 omits particles outside this window;
 * ATM_FILTER=1 retains their coordinates but writes NaN for their quantities.
 * Other filter values retain all particles and quantities. The vertical
 * coordinate is pressure altitude [km], not pressure.
 *
 * @param filename A string representing the name of the file to write the data to.
 * @param ctl A pointer to a `ctl_t` structure containing control parameters.
 * @param atm A pointer to an `atm_t` structure containing atmospheric data.
 * @param t Output model time [s since 2000-01-01 00:00 UTC].
 * 
 * The function performs the following steps:
 * - Sets the time interval for the output data based on the control parameters.
 * - Checks if gnuplot output is requested and, if so, creates a pipe to gnuplot and sets up the plot.
 * - If gnuplot output is not requested, creates an ASCII file for writing.
 * - Writes the header information to the output file, including the description of each column.
 * - Iterates over the particles in the `atm` structure, filtering by time if specified, and writes the data to the output file.
 * - Closes the output file or gnuplot pipe.
 *
 * @author Lars Hoffmann
  * @ingroup mptrac_io
 */
void write_atm_asc(
  const char *filename,
  const ctl_t * ctl,
  const atm_t * atm,
  const double t);

/**
 * @brief Writes air parcel data to a binary file.
 *
 * The `write_atm_bin` function writes the air parcel data stored in
 * the `atm` structure to a binary file specified by `filename`. The
 * function includes versioning information and ensures that all
 * relevant data arrays are written in native C binary representations.
 * Version 100 stores all particles, irrespective of ATM_FILTER, and
 * quantity arrays in control-file order; the final marker is 999.
 *
 * @param filename A string representing the name of the file to write the data to.
 * @param ctl A pointer to a `ctl_t` structure containing control parameters.
 * @param atm A pointer to an `atm_t` structure containing atmospheric data.
 * 
 * The function performs the following steps:
 * - Creates the binary file for writing. If the file cannot be created, it triggers an error message.
 * - Writes a version number for the binary data format.
 * - Writes the number of particles to the file.
 * - Writes the time, pressure, longitude, and latitude arrays to the file.
 * - Iterates over the quantities specified in the `ctl` structure and writes each quantity array to the file.
 * - Writes a final flag to indicate the end of the binary data.
 * - Closes the file.
 *
 * @author Lars Hoffmann
  * @ingroup mptrac_io
 */
void write_atm_bin(
  const char *filename,
  const ctl_t * ctl,
  const atm_t * atm);

/**
 * @brief Writes air parcel data to a NetCDF file in the CLaMS format.
 *
 * The `write_atm_clams` function creates a NetCDF file and writes air
 * parcel data into it. The data includes time, latitude, longitude,
 * pressure, and other specified quantities. The function defines the
 * dimensions and variables, sets global attributes, and writes the
 * data to the file. Only geographic grids are supported. ZETA [K] is
 * taken from prognostic zeta in diabatic mode and diagnostic zeta_d otherwise.
 *
 * @param filename A string representing the name of the output file.
 * @param ctl A pointer to a `ctl_t` structure containing control parameters.
 * @param atm A pointer to an `atm_t` structure containing atmospheric data.
 *
 * The function performs the following steps:
 * - Creates the NetCDF file with the specified filename.
 * - Defines the dimensions for time and the number of particles (`NPARTS`).
 * - Defines variables for time, latitude, longitude, pressure, zeta, and other quantities.
 * - Sets global attributes for the vertical coordinate name and model.
 * - Writes the data into the NetCDF file.
 * - Closes the NetCDF file after writing.
 *
 * @author Jan Clemens
  * @ingroup mptrac_io
 */
void write_atm_clams(
  const char *filename,
  const ctl_t * ctl,
  const atm_t * atm);

/**
 * @brief Writes CLaMS trajectory data to a NetCDF file.
 *
 * The `write_atm_clams_traj` function writes trajectory data for the
 * CLaMS model to a NetCDF file. The file is created and populated
 * with data including time, latitude, longitude, pressure, and other
 * quantities. The function also handles the creation of a final
 * initialization file at the last time step. Only geographic grids are
 * supported. ZETA is taken from prognostic zeta in diabatic mode and
 * diagnostic zeta_d otherwise, including in the final initialization file.
 * A static output counter tracks successive
 * records and is reset at the simulation start.
 *
 * @param dirname A string representing the directory name where the file will be created.
 * @param ctl A pointer to a `ctl_t` structure containing control parameters.
 * @param atm A pointer to an `atm_t` structure containing atmospheric data.
 * @param t Output model time [s since 2000-01-01 00:00 UTC].
 *
 * The function performs the following steps:
 * - Determines the start and stop times of the calculation.
 * - Constructs the output filename based on the start and stop times.
 * - Defines the hyperslab for the trajectory file.
 * - Creates the NetCDF file if it's the first time step and defines dimensions and variables.
 * - Writes the trajectory data to the NetCDF file.
 * - At the last time step, creates an initialization file with the final data.
 *
 * @author Jan Clemens
  * @ingroup mptrac_io
 */
void write_atm_clams_traj(
  const char *dirname,
  const ctl_t * ctl,
  const atm_t * atm,
  const double t);

/**
 * @brief Writes air parcel data to a NetCDF file.
 *
 * The `write_atm_nc` function creates a NetCDF file and writes air
 * parcel data into it.  The data includes time, pressure, longitude,
 * latitude, and other specified quantities.  The function defines the
 * dimensions and variables, sets global attributes, and writes the
 * data to the file. All particles are written without ATM_FILTER selection.
 * The coordinate variables time, press, lon and lat and configured quantities
 * are double precision on the obs dimension; pressure is in hPa.
 *
 * @param filename A string representing the name of the output file.
 * @param ctl A pointer to a `ctl_t` structure containing control parameters.
 * @param atm A pointer to an `atm_t` structure containing atmospheric data.
 *
 * The function performs the following steps:
 * - Creates the NetCDF file with the specified filename.
 * - Defines the dimension for the number of observations (obs).
 * - Defines variables for time, pressure, longitude, latitude, and other quantities.
 * - Sets global attributes for the feature type.
 * - Writes the data into the NetCDF file.
 * - Closes the NetCDF file after writing.
 *
 * @author Lars Hoffmann
  * @ingroup mptrac_io
 */
void write_atm_nc(
  const char *filename,
  const ctl_t * ctl,
  const atm_t * atm);

/**
 * @brief Writes a time series of the atmospheric tracer mass budget.
 *
 * The output contains the number of active air parcels, their total mass,
 * and sums of the configured cumulative mass-loss quantities. If ensembles
 * are enabled, one row per ensemble and an additional total row are written.
 * Domain-decomposed runs report the local budget of each subdomain.
 * Missing mass-loss quantities are reported as NaN.
 *
 *
 * The selected particles are those within t +/- DT_MOD/2 (inclusive),
 * not necessarily those with nonzero individual timesteps. The total row
 * uses ensemble ID -999. Mass plus accumulated configured losses is also
 * reported. The output stream is retained between calls and closed at T_STOP.
 *
 * @param filename Path to the budget output file.
 * @param ctl Pointer to the control structure.
 * @param atm Pointer to the atmospheric data structure.
 * @param t Current model time [s].
 *
 * @author Lars Hoffmann
  * @ingroup mptrac_diagnostics
 */
void write_budget(
  const char *filename,
  const ctl_t * ctl,
  const atm_t * atm,
  const double t);

/**
 * @brief Writes Critical Success Index (CSI) data to a file.
 *
 * The `write_csi` function processes air parcel and observation data
 * to calculate and write various verification statistics, including
 * the Critical Success Index (CSI), to a specified output file at
 * regular intervals. The statistics include measures such as the
 * number of hits, misses, and false alarms, bias, probability of
 * detection, false alarm rate, equitable threat score, and
 * correlation coefficients.
 *
 *
 * Only geographic grids are supported and particle mass is required.
 * Each snapshot uses an independent half-open time window for both
 * observations and particles; nonfinite observations are excluded.
 * Output is written at CSI_DT_OUT multiples or the simulation end.
 *
 * @param filename A string representing the name of the output file.
 * @param ctl A pointer to a `ctl_t` structure containing control parameters.
 * @param atm A pointer to an `atm_t` structure containing atmospheric data.
 * @param t A double representing the current time.
 *
 * The function performs the following steps:
 * - Initializes resources and sets up the output file if the current time is the start time.
 * - Reads observation data and kernel data if provided.
 * - Sets grid box sizes and horizontal coordinates.
 * - Allocates memory for mean and count arrays.
 * - Loops over observations and model data to accumulate mean values and counts.
 * - Analyzes the grid cells to calculate CSI and other statistics.
 * - Writes the calculated statistics to the output file at specified intervals.
 * - Frees allocated resources and closes the file when the processing is complete.
 *
 * @author Lars Hoffmann
  * @ingroup mptrac_diagnostics
 */
void write_csi(
  const char *filename,
  const ctl_t * ctl,
  const atm_t * atm,
  const double t);

/**
 * @brief Writes ensemble data to a file.
 *
 * The `write_ens` function processes air parcel data to calculate
 * ensemble means and standard deviations for various quantities and
 * writes them to a specified output file. It handles ensemble members
 * and calculates statistics such as means and standard deviations for
 * each ensemble, along with latitude, longitude, altitude, and time
 * information.
 *
 *
 * Only geographic grids are supported. Particles in the inclusive time
 * window t +/- DT_MOD/2 are grouped by their configured ensemble ID.
 * The horizontal mean is derived from averaged Cartesian positions on the reference
 * sphere, and altitude is averaged separately.
 * Quantity standard deviations are population statistics; empty groups
 * are omitted.
 *
 * @param filename A string representing the name of the output file.
 * @param ctl A pointer to a `ctl_t` structure containing control parameters.
 * @param atm A pointer to an `atm_t` structure containing atmospheric data.
 * @param t A double representing the current time.
 *
 * The function performs the following steps:
 * - Initializes resources and sets up necessary variables.
 * - Sets a time interval for processing data.
 * - Loops over air parcels to accumulate means and standard deviations 
 *   for each ensemble member.
 * - Creates an output file and writes header information.
 * - Writes ensemble data, including time, altitude, latitude, longitude, 
 *   means, standard deviations, and the number of members.
 * - Closes the output file.
 *
 * @author Lars Hoffmann
  * @ingroup mptrac_diagnostics
 */
void write_ens(
  const char *filename,
  const ctl_t * ctl,
  const atm_t * atm,
  const double t);

/**
 * @brief Convert cumulative ground inventories to Bq m^-2 and write them.
 *
 * Cell centers and areas are derived from GRID_LON*, GRID_LAT*, GRID_NX, and
 * GRID_NY. If RADIO_DECAY is enabled, inventories are decayed to @p t. Output
 * format is selected by DEPO_TYPE.
 *
 * @param[in] filename Output filename.
 * @param[in] ctl Grid, format, compression, and decay settings.
 * @param[in] depo Cumulative radionuclide inventories.
 * @param[in] t Output validity time [s since 2000-01-01 00:00 UTC].
  * @ingroup mptrac_diagnostics
 */
void write_depo(
  const char *filename,
  const ctl_t * ctl,
  const depo_t * depo,
  const double t);

/**
 * @brief Write radioactive deposition densities as a gnuplot-compatible table.
 *
 * @param[in] filename Output filename.
 * @param[in] ctl Deposition grid dimensions.
 * @param[in] data Four consecutive fields in Bq m^-2.
 * @param[in] t Output validity time [s since 2000-01-01 00:00 UTC].
 * @param[in] lon Grid-cell center longitudes [deg].
 * @param[in] lat Grid-cell center latitudes [deg].
 * @param[in] area Grid-cell areas by latitude [m^2].
  * @ingroup mptrac_diagnostics
 */
void write_depo_asc(
  const char *filename,
  const ctl_t * ctl,
  const double *data,
  const double t,
  const double *lon,
  const double *lat,
  const double *area);

/**
 * @brief Write radioactive deposition densities as a CF-style netCDF file.
 *
 * @param[in] filename Output filename.
 * @param[in] ctl Deposition grid dimensions and netCDF compression setting.
 * @param[in] data Four consecutive fields in Bq m^-2.
 * @param[in] t Output validity time [s since 2000-01-01 00:00 UTC].
 * @param[in] lon Grid-cell center longitudes [deg].
 * @param[in] lat Grid-cell center latitudes [deg].
 * @param[in] area Grid-cell areas by latitude [m^2].
  * @ingroup mptrac_diagnostics
 */
void write_depo_nc(
  const char *filename,
  const ctl_t * ctl,
  const double *data,
  const double t,
  const double *lon,
  const double *lat,
  const double *area);

/**
 * @brief Writes grid data to a file in ASCII or netCDF format.
 *
 * The `write_grid` function processes air parcel data to calculate
 * various grid-based statistics such as column density, mean, and
 * standard deviation for specified quantities. It then writes this
 * data to a specified output file either in ASCII or netCDF format
 * based on the configuration parameters provided in the `ctl`
 * structure.
 *
 *
 * Only geographic grids are supported. Particles are selected within the
 * inclusive time window t +/- DT_MOD/2 and half-open spatial grid bounds.
 * Column density is kernel-weighted mass divided by cell area [kg/m2];
 * quantity means and population standard deviations are normalized by the
 * sum of kernel weights. Implicit VMR requires mass, positive molar mass
 * and meteorological data, using air density at the cell center and the
 * layer thickness. Missing prerequisites produce NaN.
 *
 * @param filename A string representing the name of the output file.
 * @param ctl A pointer to a `ctl_t` structure containing control parameters.
 * @param met0 A pointer to a `met_t` structure containing meteorological data
 *             for the initial time step.
 * @param met1 A pointer to a `met_t` structure containing meteorological data
 *             for the final time step.
 * @param atm A pointer to an `atm_t` structure containing atmospheric data.
 * @param t A double representing the current time.
 *
 * The function performs the following steps:
 * - Initializes resources and sets up necessary variables.
 * - Reads kernel data if it is specified in the control parameters.
 * - Allocates memory for various arrays to store grid data.
 * - Determines the grid box size and sets up vertical and horizontal
 *   coordinates.
 * - Sets a time interval for output data processing.
 * - Calculates grid box indices for atmospheric model data.
 * - Computes kernel-weighted quantity means and standard deviations within
 *   each grid box when GRID_KERNEL is set; an empty total weight gives NaN.
 * - Calculates column density and volume mixing ratio.
 * - Writes data to the output file either in ASCII or netCDF format based
 *   on the specified `grid_type` in the control parameters.
 * - Frees allocated memory.
 *
 * @note The function supports parallel processing using OpenMP for certain
 *       computational tasks to improve performance.
 *
 * @author Lars Hoffmann
  * @ingroup mptrac_diagnostics
 */
void write_grid(
  const char *filename,
  const ctl_t * ctl,
  met_t * met0,
  met_t * met1,
  const atm_t * atm,
  const double t);

/**
 * @brief Writes grid data to an ASCII file.
 *
 * The `write_grid_asc` function writes gridded air parcel data,
 * including column density, mean and standard deviation for specified
 * quantities, and volume mixing ratio (if available), to an ASCII
 * file. The function also supports writing gnuplot commands to
 * generate plots if requested in the control parameters.
 *
 * @param filename A string representing the name of the output file.
 * @param ctl A pointer to a `ctl_t` structure containing control parameters.
 * @param cd An array of doubles representing column density values.
 * @param mean An array of arrays of doubles representing the mean values for
 *             specified quantities.
 * @param sigma An array of arrays of doubles representing the standard
 *              deviation values for specified quantities.
 * @param vmr_impl An array of doubles representing the volume mixing ratio
 *                 (implicit) values.
 * @param t A double representing the current time.
 * @param z An array of doubles representing vertical coordinates (altitude).
 * @param lon An array of doubles representing longitudinal coordinates.
 * @param lat An array of doubles representing latitudinal coordinates.
 * @param area An array of doubles representing surface area values.
 * @param dz A double representing the layer depth.
 * @param np An array of integers representing the number of particles.
 *
 * The function performs the following steps:
 * - Checks if gnuplot output is requested in the control parameters and sets
 *   up a gnuplot pipe if needed.
 * - If gnuplot output is requested, sets the plot filename and time string,
 *   and dumps gnuplot file contents to the pipe.
 * - Otherwise, creates the output file for writing in ASCII format.
 * - Writes the header information to the output file, including column labels.
 * - Writes the grid data to the output file, including time, altitude,
 *   coordinates, surface area, layer depth, column density, volume mixing
 *   ratio, number of particles, mean values for specified quantities, and
 *   standard deviation values if requested.
 * - Closes the output file.
 *
 * @note The function supports writing gnuplot commands to generate plots if
 *       requested in the control parameters. It also supports writing mean and
 *       standard deviation values for specified quantities if requested.
 *
 * @author Lars Hoffmann
  * @ingroup mptrac_diagnostics
 */
void write_grid_asc(
  const char *filename,
  const ctl_t * ctl,
  const double *cd,
  double *mean[NQ],
  double *sigma[NQ],
  const double *vmr_impl,
  const double t,
  const double *z,
  const double *lon,
  const double *lat,
  const double *area,
  const double dz,
  const int *np);

/**
 * @brief Writes grid data to a NetCDF file.
 *
 * The `write_grid_nc` function writes gridded air parcel data,
 * including column density, mean and standard deviation for specified
 * quantities, and volume mixing ratio (if available), to a NetCDF
 * file. NetCDF is a self-describing, machine-independent data format
 * for storing scientific data.
 *
 * @param filename A string representing the name of the output file.
 * @param ctl A pointer to a `ctl_t` structure containing control parameters.
 * @param cd An array of doubles representing column density values.
 * @param mean An array of arrays of doubles representing the mean values for
 *             specified quantities.
 * @param sigma An array of arrays of doubles representing the standard
 *              deviation values for specified quantities.
 * @param vmr_impl An array of doubles representing the volume mixing ratio
 *                 (implicit) values.
 * @param t A double representing the current time.
 * @param z An array of doubles representing vertical coordinates (altitude).
 * @param lon An array of doubles representing longitudinal coordinates.
 * @param lat An array of doubles representing latitudinal coordinates.
 * @param area An array of doubles representing surface area values.
 * @param dz A double representing the layer depth.
 * @param np An array of integers representing the number of particles.
 *
 * The function performs the following steps:
 * - Allocates memory for temporary arrays required for writing data.
 * - Creates a NetCDF file with the specified filename.
 * - Defines dimensions and variables in the NetCDF file, along with their
 *   attributes.
 * - Writes the data arrays to the NetCDF file.
 * - Closes the NetCDF file.
 * - Frees allocated memory.
 *
 * @note NetCDF files are commonly used in scientific computing and can be
 *       accessed by various programming languages and software packages.
 *       Additionally, the function supports writing mean and standard
 *       deviation values for specified quantities if requested.
 *
 * @author Lars Hoffmann
  * @ingroup mptrac_diagnostics
 */
void write_grid_nc(
  const char *filename,
  const ctl_t * ctl,
  const double *cd,
  double *mean[NQ],
  double *sigma[NQ],
  const double *vmr_impl,
  const double t,
  const double *z,
  const double *lon,
  const double *lat,
  const double *area,
  const double dz,
  const int *np);

/**
 * @brief Writes meteorological data in binary format to a specified file.
 *
 * This function writes meteorological data from the `met_t` structure to a binary file. The 
 * data includes grid and surface data, as well as multi-level data such as temperature, 
 * velocity components, and atmospheric properties. The binary format version is 104. MET_TYPE selects raw, packed,
 * or optionally compiled compression formats for multi-level data.
 * Native model-level fields are not serialized. The function supports multiple variables, 
 * such as surface pressure, temperature, wind components, and cloud properties.
 *
 * @param filename A constant character pointer representing the name of the file to write the 
 * binary data to.
 * @param ctl A pointer to a `ctl_t` structure, which holds control parameters including the type 
 * of meteorological data, compression settings, and grid dimensions.
 * @param met A pointer to a `met_t` structure that contains the meteorological data to be written 
 * to the binary file.
 *
 * @note 
 * - The function creates a new file to write the data. If the file cannot be created, an error 
 * is generated.
 * - The type of meteorological data (`ctl->met_type`) and the version of the binary format 
 * are written at the beginning of the file.
 * - Grid data such as longitude, latitude, pressure levels, and time are written to the file.
 * - Surface data (e.g., pressure, temperature, wind components) are written using the `write_met_bin_2d` 
 * helper function.
 * - Multi-level (3D) data such as geopotential height, temperature, and wind velocity are written 
 * using the `write_met_bin_3d` function with the encoding selected by MET_TYPE.
 * 
 * @author Lars Hoffmann
  * @ingroup mptrac_meteorology
 */
void write_met_bin(
  const char *filename,
  const ctl_t * ctl,
  met_t * met);

/**
 * @brief Writes a 2-dimensional meteorological variable to a binary file.
 *
 * The `write_met_bin_2d` function writes a 2-dimensional
 * meteorological variable to a binary file specified by the `out`
 * parameter. The variable data is provided in a 2-dimensional array
 * `var` with maximum dimensions `EX` by `EY`.  The variable name is
 * provided as a string in the `varname` parameter.
 *
 * @param out A pointer to a FILE structure representing the output file.
 * @param met A pointer to a `met_t` structure containing meteorological data.
 * @param var An array of floats representing the 2-dimensional variable data.
 * @param varname A string containing the name of the variable being written.
 *
 * The function performs the following steps:
 * - Allocates memory for a temporary buffer to hold the variable data.
 * - Copies the variable data from the 2-dimensional array `var` to the temporary
 *   buffer `help`.
 * - Writes the uncompressed variable data to the binary file specified by `out`.
 * - Logs a message indicating the successful writing of the variable data.
 * - Frees the allocated memory.
 *
 * @note This function is typically used to write surface data or other
 *       2-dimensional meteorological variables to a binary file.
 *
 * @author Lars Hoffmann
  * @ingroup mptrac_meteorology
 */
void write_met_bin_2d(
  FILE * out,
  met_t * met,
  float var[EX][EY],
  const char *varname);

/**
 * @brief Writes a 3-dimensional meteorological variable to a binary file.
 *
 * The `write_met_bin_3d` function writes a 3-dimensional
 * meteorological variable to a binary file specified by the `out`
 * parameter. The variable data is provided in a 3-dimensional array
 * `var` with maximum dimensions `EX` by `EY` by `EP`. The variable
 * name is provided as a string in the `varname` parameter.
 * Additionally, the function takes parameters for specifying the
 * compression precision and tolerance.
 *
 * @param out A pointer to a FILE structure representing the output file.
 * @param ctl A pointer to a `ctl_t` structure containing control parameters.
 * @param met A pointer to a `met_t` structure containing meteorological data.
 * @param var An array of floats representing the 3-dimensional variable data.
 * @param varname A string containing the name of the variable being written.
 * @param metvar Index of the meteorological variable, used to select
 * codec-specific compression settings.
 * @param level_log Optional file stream for per-level compression diagnostics,
 * or @c NULL to disable logging.
 *
 * The function performs the following steps:
 * - Allocates memory for a temporary buffer to hold the variable data.
 * - Copies the variable data from the 3-dimensional array `var` to the temporary
 *   buffer `help`.
 * - Writes the variable data to the binary file specified by `out` using the specified compression method
 *   (uncompressed, packed, ZFP, ZSTD, cmultiscale).
 * - Logs a message indicating the successful writing of the variable data.
 * - Frees the allocated memory.
 *
 * @note This function is typically used to write level data or other
 *       3-dimensional meteorological variables to a binary file.
 *
 * @note Depending on the value of `ctl->met_type`, the function writes the
 *       variable data using different compression methods. If `ctl->met_type`
 *       is not supported, an error message is logged.
 *
 * @author Lars Hoffmann
  * @ingroup mptrac_meteorology
 */
void write_met_bin_3d(
  FILE * out,
  const ctl_t * ctl,
  met_t * met,
  float var[EX][EY][EP],
  const char *varname,
  const int metvar,
  FILE * level_log);

/**
 * @brief Writes meteorological data to a NetCDF file.
 *
 * This function creates and writes meteorological data to a NetCDF file in the NetCDF-4 format. It defines 
 * the required dimensions, grid, surface variables, and level data within the NetCDF structure and 
 * writes the corresponding values from the `met_t` structure. The function uses helper functions 
 * to write 2D surface and 3D level data.
 *
 * @param filename A constant character pointer representing the name of the NetCDF file to create and 
 * write the data to.
 * @param ctl A pointer to a `ctl_t` structure that contains control parameters, such as the 
 * NetCDF level and quantization settings.
 * @param met A pointer to a `met_t` structure that contains the meteorological data to be written 
 * to the NetCDF file.
 *
 * @note
 * - The function uses the NetCDF-4 format for efficient data storage.
 * - It defines a single time slice, horizontal coordinates and pressure levels,
 * with units and descriptions attached to individual variables. Native model-level
 * fields are not written.
 * - The surface variables include surface pressure, geopotential, 2-meter temperature, and wind 
 * components, which are defined with dimensions (time, latitude, longitude), or (time, y, x).
 * - The level variables, such as temperature, wind velocities, and cloud properties, are defined 
 * with dimensions (time, pressure level, latitude, longitude), or (time, pressure level, y, x).
 * - Pressure and pressure velocity are converted from hPa and hPa/s to Pa and Pa/s.
 * Water vapor and ozone mole fractions are multiplied by their molar mass ratios
 * relative to air to obtain mass-based quantities.
 *
 * @author
 * Lars Hoffmann
  * @ingroup mptrac_meteorology
 */
void write_met_nc(
  const char *filename,
  const ctl_t * ctl,
  met_t * met);

/**
 * @brief Writes a 2D meteorological variable to a NetCDF file.
 *
 * This function writes a 2D meteorological variable, stored in the
 * array `var`, to a NetCDF file with the specified variable name.
 * The data is scaled by a factor `scl` before being written. The
 * function handles memory allocation for the data copy, scaling, and
 * freeing the allocated memory after writing the data to the NetCDF
 * file.
 *
 * @param ncid     The NetCDF file ID. This is an integer that identifies the NetCDF file where the data will be written. 
 *                 It is assumed that this file has already been opened for writing.
 * @param varname  A pointer to a string containing the name of the variable in the NetCDF file where the data will be stored.
 * @param met      A pointer to a structure of type `met_t` that contains metadata about the meteorological field, 
 *                 including the dimensions `nx` (number of points in x-direction) and `ny` (number of points in y-direction).
 * @param var      A 2D array of dimensions `EX x EY` containing the meteorological data to be written. 
 *                 The data is provided in the format `var[ix][iy]`, where `ix` is the index in the x-direction and 
 *                 `iy` is the index in the y-direction.
 * @param scl      A scaling factor applied to each element in the `var` array before writing to the NetCDF file.
 *
 * @author Lars Hoffmann
  * @ingroup mptrac_meteorology
 */
void write_met_nc_2d(
  const int ncid,
  const char *varname,
  met_t * met,
  float var[EX][EY],
  const float scl);

/**
 * @brief Writes a 3D meteorological variable to a NetCDF file.
 *
 * This function writes a 3D meteorological variable, stored in the
 * array `var`, to a NetCDF file with the specified variable name.
 * The data is scaled by a factor `scl` before being written. The
 * function handles memory allocation for the data copy, scaling, and
 * freeing the allocated memory after writing the data to the NetCDF
 * file.
 *
 * @param ncid     The NetCDF file ID. This is an integer that identifies the NetCDF file where the data will be written.
 *                 It is assumed that this file has already been opened for writing.
 * @param varname  A pointer to a string containing the name of the variable in the NetCDF file where the data will be stored.
 * @param met      A pointer to a structure of type `met_t` that contains metadata about the meteorological field, 
 *                 including the dimensions `nx` (number of points in the x-direction), `ny` (number of points in the y-direction), 
 *                 and `np` (number of points in the third dimension, e.g., pressure levels).
 * @param var      A 3D array of dimensions `EX x EY x EP` containing the meteorological data to be written.
 *                 The data is provided in the format `var[ix][iy][ip]`, where `ix` is the index in the x-direction, 
 *                 `iy` is the index in the y-direction, and `ip` is the index in the third dimension (e.g., vertical levels).
 * @param scl      A scaling factor applied to each element in the `var` array before writing to the NetCDF file.
 *
 * @author Lars Hoffmann
  * @ingroup mptrac_meteorology
 */
void write_met_nc_3d(
  const int ncid,
  const char *varname,
  met_t * met,
  float var[EX][EY][EP],
  const float scl);

/**
 * @brief Writes profile data to a specified file.
 *
 * The `write_prof` function writes profile data to a file specified
 * by the `filename` parameter. It takes control parameters (`ctl`),
 * two meteorological data structures (`met0` and `met1`), an
 * atmospheric data structure (`atm`), and a time value (`t`) as
 * input.
 *
 *
 * Only geographic grids are supported; particle mass and positive molar
 * mass are required. Observations and particles are selected using half-open
 * time windows. Profiles are written for horizontal grid cells containing
 * observations, with model tracer VMR derived from gridded particle mass.
 *
 * @param filename A string representing the filename where the profile data will be written.
 * @param ctl A pointer to a `ctl_t` structure containing control parameters.
 * @param met0 A pointer to a `met_t` structure representing the first set of meteorological data.
 * @param met1 A pointer to a `met_t` structure representing the second set of meteorological data.
 * @param atm A pointer to an `atm_t` structure representing atmospheric data.
 * @param t A double value representing the time at which the profile data is being written.
 *
 * The function performs the following steps:
 * - Initializes variables and allocates memory if it's the start of the simulation.
 * - Reads observation data and creates a new output file if necessary.
 * - Writes header information to the output file.
 * - Sets grid box size and vertical coordinates.
 * - Processes observations and model data within the specified time interval.
 * - Calculates and writes output data for each grid cell.
 * - Finalizes by closing the output file and freeing allocated memory if it's the end of the simulation.
 *
 * @note This function writes profile data to a file, including time, altitude, coordinates,
 *       atmospheric properties, observed data, and the number of observations.
 *
 * @author Lars Hoffmann
  * @ingroup mptrac_diagnostics
 */
void write_prof(
  const char *filename,
  const ctl_t * ctl,
  met_t * met0,
  met_t * met1,
  const atm_t * atm,
  const double t);

/**
 * @brief Writes sample data to a specified file.
 *
 * The `write_sample` function writes sample data to a file specified
 * by the `filename` parameter. It takes control parameters (`ctl`),
 * two meteorological data structures (`met0` and `met1`), an
 * atmospheric data structure (`atm`), and a time value (`t`) as
 * input.
 *
 *
 * Only geographic grids are supported. The horizontal selection uses
 * Cartesian chord distance on the reference sphere, with nominal area
 * pi * SAMPLE_DX squared. A positive SAMPLE_DZ restricts particle pressure
 * to the observation-centered layer. For positive molar mass and layer
 * depth, VMR is normalized by the atmospheric pressure thickness clipped
 * to the surface and model top. Column density uses the optional kernel.
 *
 * @param filename A string representing the filename where the sample data will be written.
 * @param ctl A pointer to a `ctl_t` structure containing control parameters.
 * @param met0 A pointer to a `met_t` structure representing the first set of meteorological data.
 * @param met1 A pointer to a `met_t` structure representing the second set of meteorological data.
 * @param atm A pointer to an `atm_t` structure representing atmospheric data.
 * @param t A double value representing the time at which the sample data is being written.
 *
 * The function performs the following steps:
 * - Initializes variables and allocates memory if it's the start of the simulation.
 * - Reads observation data and kernel data if necessary.
 * - Creates a new output file and writes header information to it.
 * - Sets latitude range, squared radius, and area.
 * - Processes observations and calculates sample data within the specified time interval.
 * - Writes output data for each observation.
 * - Finalizes by closing the output file and freeing allocated memory if it's the end of the simulation.
 *
 * @note This function writes sample data to a file, including time, altitude, coordinates,
 *       surface area, layer depth, number of particles, column density, volume mixing ratio,
 *       and observed data.
 *
 * @author Lars Hoffmann
  * @ingroup mptrac_diagnostics
 */
void write_sample(
  const char *filename,
  const ctl_t * ctl,
  met_t * met0,
  met_t * met1,
  const atm_t * atm,
  const double t);

/**
 * @brief Writes station data to a specified file.
 *
 * The `write_station` function writes station data to a file
 * specified by the `filename` parameter. It takes control parameters
 * (`ctl`), an atmospheric data structure (`atm`), and a time value
 * (`t`) as input.
 *
 *
 * Only geographic grids are supported. Station proximity is evaluated
 * using Cartesian chord distance on the reference sphere. In addition to
 * the half-open snapshot window, STAT_T0 and STAT_T1 restrict particle time.
 * If the stat quantity is configured, previously flagged particles are
 * skipped and newly selected particles are flagged in place, including
 * synchronization of the flag to the device in OpenACC builds.
 *
 * @param filename A string representing the filename where the station data will be written.
 * @param ctl A pointer to a `ctl_t` structure containing control parameters.
 * @param atm A pointer to an `atm_t` structure representing atmospheric data.
 * @param t A double value representing the time at which the station data is being written.
 *
 * The function performs the following steps:
 * - Initializes variables and opens a new file if it's the start of the simulation.
 * - Writes header information to the output file.
 * - Sets geolocation and search radius for station data.
 * - Processes air parcels and writes station data within the specified time interval and search radius.
 * - Writes station data for each air parcel satisfying the criteria.
 * - Closes the output file if it's the end of the simulation.
 *
 * @note This function writes station data to a file, including time, altitude, longitude, latitude,
 *       and additional quantities specified in the control parameters.
 *
 * @author Lars Hoffmann
  * @ingroup mptrac_diagnostics
 */
void write_station(
  const char *filename,
  const ctl_t * ctl,
  atm_t * atm,
  const double t);

/**
 * @brief Writes VTK (Visualization Toolkit) data to a specified file.
 *
 * The `write_vtk` function writes VTK data to a file specified by the
 * `filename` parameter. It takes control parameters (`ctl`), an
 * atmospheric data structure (`atm`), and a time value (`t`) as
 * input. Only geographic grids are supported. Particles are sampled with
 * VTK_STRIDE and selected within t +/- DT_MOD/2 (inclusive). Output is
 * legacy VTK 3.0 ASCII POLYDATA. VTK_SPHERE selects Cartesian coordinates
 * normalized by Earth radius; otherwise longitude, latitude and scaled
 * pressure altitude are written. VTK_SCALE and VTK_OFFSET modify altitude
 * in both representations.
 *
 * @param filename A string representing the filename where the VTK data will be written.
 * @param ctl A pointer to a `ctl_t` structure containing control parameters.
 * @param atm A pointer to an `atm_t` structure representing atmospheric data.
 * @param t Output model time [s since 2000-01-01 00:00 UTC].
 *
 * The function performs the following steps:
 * - Sets a timer and logs information about writing VTK data.
 * - Sets a time interval for output based on the specified time and control parameters.
 * - Creates a new file and checks if the file creation was successful.
 * - Counts the number of data points to be written.
 * - Writes the VTK header, including metadata.
 * - Writes point coordinates based on the sphere or Cartesian coordinate system.
 * - Writes point data for each quantity specified in the control parameters.
 * - Closes the output file.
 *
 * @note This function writes VTK data in ASCII format, including point coordinates
 *       and associated scalar data for visualization purposes.
 *
 * @author Lars Hoffmann
  * @ingroup mptrac_diagnostics
 */
void write_vtk(
  const char *filename,
  const ctl_t * ctl,
  const atm_t * atm,
  const double t);

/* ------------------------------------------------------------
   OpenACC routines...
   ------------------------------------------------------------ */

#ifdef _OPENACC
#pragma acc routine (clim_oh)
#pragma acc routine (clim_photo)
#pragma acc routine (clim_tropo)
#pragma acc routine (clim_ts)
#pragma acc routine (clim_zm)
#pragma acc routine (cos_sza)
#pragma acc routine (dd_calc_subdomain_from_coords)
#pragma acc routine (dd_normalize_lon_lat)
#pragma acc routine (intpol_check_lon_lat)
#pragma acc routine (intpol_met_4d_zeta)
#pragma acc routine (intpol_met_space_3d)
#pragma acc routine (intpol_met_space_2d)
#pragma acc routine (intpol_met_time_3d)
#pragma acc routine (intpol_met_time_2d)
#pragma acc routine (kernel_weight)
#pragma acc routine (lapse_rate)
#pragma acc routine (locate_irr)
#pragma acc routine (locate_irr_float)
#pragma acc routine (locate_reg)
#pragma acc routine (locate_vert)
#pragma acc routine (nat_temperature)
#pragma acc routine (pbl_weight)
#pragma acc routine (sedi)
#pragma acc routine (stddev)
#pragma acc routine (tropo_weight)
#endif

#endif /* LIBTRAC_H */
