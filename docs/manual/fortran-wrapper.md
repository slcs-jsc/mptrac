# Fortran wrapper

MPTRAC has been equipped with a wrapper to access the C functions from
Fortran. The project started as a coding sprint in the
[natESM project LAGOOn](https://www.nat-esm.de/services/support-through-sprints/documentation).

The wrapper uses the Fortran 2003 interoperability module
[`ISO_C_BINDING`](https://gcc.gnu.org/onlinedocs/gfortran/ISO_005fC_005fBINDING.html)
and `BIND(C)` declarations to match C structures and function interfaces.

## Compilation and testing

To compile the Fortran wrapper, navigate to the `src` directory and
run the following command:

```
make wrapper
```

To test the compiled wrapper, use the following command in the same
directory:

```
make wrapper_test
```

Use matching compiler, MPI implementation, build flags and compile-time
array dimensions for both languages. For MPI builds, configure `MPIFC`
to match the C MPI compiler; both domain-decomposition exchange modes
are supported. Clean and rebuild the wrapper after changes to the C ABI.
With `COMPILER=nvc GPU=1`, the final `nvfortran` link includes `-acc` to
link the NVIDIA OpenACC runtime. The wrapper tests do not validate GPU
runtime behavior.

## Application

### trac_fortran.f90

This program calculates trajectories by calling MPTRAC's time step
routine. It is the Fortran counterpart to trac.c. The program is called
with a directory list, a control file name, and an atmospheric input
file name:

```
# calling trac_fortran
./trac_fortran <dirlist> <ctl> <atm_in> [KEY VALUE ...]
```

The required arguments are:

* `dirlist`: A file containing directories to be processed. Each
  directory has to have an own control parameter file and a starting
  point file.

* `ctl`: In the control parameter file the configuration parameters can
  be set.

* `atm_in`: The starting point file contains a list of starting points
  for the trajectory calculation.

Example from the repository:

```
# minimal required input to run trac_fortran
./trac_fortran data/dirlist trac.ctl atm_split.tab
```

In addition it is possible to append control parameters, giving the
flag name first, followed by the parameter, all separated by a
space. Example:

```
#
./trac_fortran data/dirlist trac.ctl atm_split.tab ATM_BASENAME atm_diff GRID_BASENAME grid_diff
```

## Interface

### mptrac_fortran.f90

To ensure the interoperability between Fortran and C an interface is
needed. This interface includes some general dimension variables, the
structures `atm_t`, `cache_t`, `clim_photo_t`, `clim_t`, `clim_ts_t`,
`clim_zm_t`, `ctl_t`, `depo_t`, `dd_t`, `met_t` and the functions
`mptrac_alloc`, `mptrac_free`, `mptrac_get_met`, `mptrac_init`,
`mptrac_read_atm`, `mptrac_read_clim`, `mptrac_read_ctl`,
`mptrac_read_met`, `mptrac_run_timestep`, `mptrac_write_atm`,
`mptrac_write_met`, `mptrac_write_output`, `mptrac_update_device`, and
`mptrac_update_host`. The functions have the prefix `mptrac` to
indicate that they are interfaces to the original MPTRAC functions.

The Fortran `depo_t` mirrors the four cumulative ground-inventory arrays used
by the C interface. `trac_fortran` allocates it, passes it through model
initialization and each time step, writes deposition output through
`mptrac_write_output`, and frees it together with the other model structures.
The Fortran `dd_t` contains only the common prefix of the C structure. C
allocates and frees the full structure, including the DD-only fields; Fortran
passes its pointer to C and does not access those fields.

### Checking structures and dimensions

The shared field order, types, alignment and array sizes must match the C ABI.
The `find-vars.sh` script in `tests/wrapper_test/` runs during
`make wrapper_test`. It compares member names and order for all ten mirrored
structures and evaluates all 15 shared compile-time dimensions numerically.
It also compares total C and Fortran sizes for the nine fully mirrored
structures. The Fortran `dd_t` contains only the common prefix, so its total
size is not compared. The member checks do not verify individual types,
offsets, or array shapes; equal total sizes do not prove an identical layout.
The wrapper test also compares C and Fortran simulation output. With
`DD=1 MPI=1`, it runs a separate DD comparison using meteorological
reader mode 1; this does not compare
against the direct DD test's reference files. See the
[test catalog](https://github.com/slcs-jsc/mptrac/blob/master/tests/README.md).

## Example

An example of using the Fortran wrapper for trajectory calculations
can be found in `tests/wrapper_test/run.sh`.

This file executes the trajectory calculation first with the original C
code `trac.c`. The output is stored in the directory `data/c/`.
Afterwards, the Fortran code `trac_fortran.f90` is called. This output
is stored in the directory `data/fortran/`. Both directories are
compared to make sure that the Fortran version produces the same
results as the C version.
