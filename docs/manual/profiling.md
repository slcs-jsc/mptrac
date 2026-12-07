# Profiling

Use the built-in timers to identify expensive model components before
investigating individual CPU functions or GPU kernels with a profiler.
Compare runs with equivalent inputs, physics, output settings and
parallel configurations.

## Timers in MPTRAC

A set of timers has been directly implemented in the `trac` tool. In
addition to the runtime for different parts of the code, estimates of
memory usage and problem size are also reported.

Excerpt from an illustrative `trac` timer report:

```
SIZE_NP = 10000
SIZE_MPI_TASKS = 1
SIZE_OMP_THREADS = 4
MEMORY_ATM = 1449.58 MByte
MEMORY_CACHE = 648.499 MByte
MEMORY_CLIM = 15.3182 MByte
MEMORY_METEO = 7408.74 MByte
TIMER_ALLOC = 0.000 s    (min= 6.9767e-05 s, mean= 6.9767e-05 s, max= 6.9767e-05 s, n= 1)
TIMER_READ_CTL = 0.007 s    (min= 0.00717609 s, mean= 0.00717609 s, max= 0.00717609 s, n= 1)
...
TIMER_TOTAL = 37.936 s
```

`SIZE_NP` refers to the number of particles used in the
simulation. `SIZE_MPI_TASKS` refers to the number of MPI
tasks. `SIZE_OMP_THREADS` refers to the number of OpenMP threads per
MPI task. `SIZE_ACC_DEVICES` refers to the number of GPU devices per
MPI task.

The memory figures estimate allocated data structures rather than
measured peak resident or GPU memory. Timer sums are not necessarily
synchronized wall-clock times across MPI ranks or GPU operations.

Some timers are zero or not shown because the corresponding modules
have not been used in this run.

A simple optimization of memory requirements (and runtime!) is to
adjust the constants `EX`, `EY`, and `EP`, defined in `mptrac.h`, to
match the grid dimensions of the meteorological data set and the
constant `NP` to match the number of particles used in the simulation.

## Profiling of CPU runs

CPU profiling of MPTRAC is enabled using `gprof`. Set `PROF = 1` in
the Makefile, recompile the code, and run a test case.

Runtime information will be collected in the file `gmon.out` in the
working directory. Use `gprof [binary]` to see the runtime profile.

Example output for the `trac` tool:

```
Flat profile:
Each sample counts as 0.01 seconds.
  %   cumulative   self              self     total           
 time   seconds   seconds    calls  ms/call  ms/call  name    
 27.09      2.85     2.85 21071464     0.00     0.00  intpol_met_space_3d
 15.49      4.48     1.63       96    16.98    17.61  write_output
  8.27      5.35     0.87     7770     0.11     0.68  frame_dummy
  7.13      6.10     0.75 11636847     0.00     0.00  intpol_met_time_3d
  5.04      6.63     0.53                             gomp_team_barrier_wait_end
  4.56      7.11     0.48                             cspline_eval
  3.33      7.46     0.35  2357631     0.00     0.00  clim_tropo
  3.33      7.81     0.35                             __cos_avx
  3.04      8.13     0.32                             __printf_fp_l
  2.57      8.40     0.27                             gsl_ran_gaussian_ziggurat
  2.28      8.64     0.24  3977062     0.00     0.00  intpol_met_space_2d
  2.28      8.88     0.24        3    80.00    80.00  spline
  2.09      9.10     0.22                             __mpn_divrem
  1.71      9.28     0.18                             gomp_barrier_wait_end
  1.62      9.45     0.17  7475552     0.00     0.00  locate_irr
  1.05      9.56     0.11  2658144     0.00     0.00  intpol_met_time_2d
  ...
```

## Profiling of GPU runs

Use NVIDIA Nsight Systems with a GPU build to examine GPU kernels,
OpenACC activity and host/device transfers. For example:

```bash
nsys profile -o trac_profile --trace=cuda,openacc,osrt \
    ./trac data/dirlist trac.ctl atm_split.tab
```

Add `mpi` to the trace list for MPI profiling when supported by the
installed Nsight Systems version. Use `--delay` or `--duration` to
restrict profiling to the relevant portion of the run. Open the
resulting report in Nsight Systems or inspect it using `nsys stats`.

## Further reading

- [gprof manual](http://sourceware.org/binutils/docs/gprof)

- [Nsight Systems documentation](https://developer.nvidia.com/nsight-systems)
