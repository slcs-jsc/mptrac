# High-level interface

## Overview

The MPTRAC Lagrangian transport model provides a high-level interface
for simulating atmospheric transport processes, which can be applied
easily from other models.

This high-level interface, implemented through the `mptrac_*`
functions in [`mptrac.c`](https://github.com/slcs-jsc/mptrac/blob/master/src/mptrac.c)
and [`mptrac.h`](https://github.com/slcs-jsc/mptrac/blob/master/src/mptrac.h),
facilitates memory management, initialization, data input/output, and
simulation execution.

This document describes the core functions of the interface and
demonstrates their usage with an example workflow.

## Function categories

### 1. Memory Management

- **`void mptrac_alloc(...)`**: Allocates memory for control, cache, climatology, meteorology, atmospheric, deposition, and domain-decomposition data structures on the CPU and GPU.

- **`void mptrac_free(...)`**: Frees memory allocated for these structures.

### 2. Initialization and memory updates

- **`void mptrac_init(...)`**: Initializes model timesteps and the random number generator and transfers the deposition inventories allocated and zero-initialized by `mptrac_alloc` to the GPU.

- **`void mptrac_update_device(...)`**: Updates device memory with the latest data from CPU memory.

- **`void mptrac_update_host(...)`**: Updates host memory from GPU memory.

### 3. Data input

- **`void mptrac_read_ctl(...)`**: Reads control parameters from a file or the command line.

- **`void mptrac_read_clim(...)`**: Reads various climatology data from data files.

- **`int mptrac_read_met(...)`**: Reads meteorological data from a file and returns a success flag.

- **`int mptrac_read_atm(...)`**: Reads air parcel data from a file and returns a success flag.

### 4. Data output

- **`void mptrac_write_output(...)`**: Writes simulation results, including cumulative radionuclide deposition when enabled.

- **`void mptrac_write_met(...)`**: Writes meteorological data to a file.

- **`void mptrac_write_atm(...)`**: Writes air parcel data to a file.

### 5. Simulation execution

- **`void mptrac_run_timestep(...)`**: Executes a single timestep of the Lagrangian transport model. Simulates various processes such as advection, diffusion, convection, chemistry, etc.

### 6. Meteorological data handling

- **`void mptrac_get_met(...)`**: Retrieves meteorological data for a specific time.

## Example workflow

Below is an example of how to use the high-level MPTRAC interface in a
typical simulation. Please see [`trac.c`](https://github.com/slcs-jsc/mptrac/blob/master/src/trac.c)
for the full code.

### 1. Allocate memory

```
mptrac_alloc(&ctl, &cache, &clim, &met0, &met1, &atm, &depo, &dd);
```

### 2. Initialize the model

```
mptrac_read_ctl(filename, argc, argv, ctl);
mptrac_read_clim(ctl, clim);
if (!mptrac_read_atm(atm_filename, ctl, atm))
    /* handle input error */;
mptrac_init(ctl, cache, clim, atm, depo, ntask);
```

### 3. Run the simulation

The following sketch illustrates the non-DD execution path. Use the
actual time-loop logic in `trac.c`, including its final-step handling.
MPI domain decomposition additionally requires initialization of the
subdomain geometry and particle ownership before stepping.

```
mptrac_get_met(ctl, clim, t, &met0, &met1, dd);
mptrac_run_timestep(ctl, cache, clim, &met0, &met1, atm, depo, t, dd);
mptrac_write_output(dirname, ctl, met0, met1, atm, depo, t);
```

### 4. Free memory

```
mptrac_free(ctl, cache, clim, met0, met1, atm, depo, dd);
```

## Host and device state

With OpenACC, the active particle state can reside on the device.
External callers must synchronize the relevant arrays before accessing
or modifying them on the host. Use `mptrac_update_host` and
`mptrac_update_device` as appropriate; follow `trac.c` and the API
reference for the supported call sequence and data ownership.
Use distinct task identifiers when initializing independent simulations.

## References

- [`mptrac.h`](https://github.com/slcs-jsc/mptrac/blob/master/src/mptrac.h): Header file with function declarations.

- [`trac.c`](https://github.com/slcs-jsc/mptrac/blob/master/src/trac.c): Example implementation of the MPTRAC interface.
