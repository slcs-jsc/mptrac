# MPTRAC third-party libraries

This directory contains source archives for third-party libraries used by
MPTRAC and the [`build.sh`](build.sh) script for building them locally.
The script installs selected components under `libs/build/`; it does not
install them into the system directories.

## Bundled sources

| Archive | Version | Purpose |
| --- | --- | --- |
| `gsl-2.7.1.tar.bz2` | 2.7.1 | GNU Scientific Library, used by MPTRAC's numerical routines |
| `zlib-1.3.1.tar.bz2` | 1.3.1 | Compression support for the HDF5/netCDF stack |
| `szip-2.1.1.tar.bz2` | 2.1.1 | Additional HDF5 compression support |
| `hdf5-1.14.4-3.tar.bz2` | 1.14.4-3 | Hierarchical scientific data storage |
| `netcdf-c-4.9.2.tar.bz2` | 4.9.2 | netCDF input/output |
| `zfp-1.0.1.tar.bz2` | 1.0.1 | Floating-point data compression |
| `zstd-1.5.7.tar.bz2` | 1.5.7 | Zstandard compression |
| `lz4-1.9.4.tar.bz2` | 1.9.4 | LZ4 compression |
| `SZ3-3.2.1.tar.bz2` | 3.2.1 | Lossy scientific data compression |
| `eccodes-2.38.3.tar.bz2` | 2.38.3 | GRIB meteorological-data support |
| `KPP.tar.bz2` | Not encoded in archive name | Kinetic PreProcessor for chemical integration |
| `thrustsort-1.4.tar.bz2` | 1.4 | Optional CPU/GPU Thrust sorting wrappers |

The archives are checked into the repository. Their availability makes
the corresponding source files accessible without downloading them during
the build; a working compiler and any build-time tools are still required.
See `build.sh` for the exact configuration commands and build options.

## Build prerequisites

- Bash, GNU Make, standard Unix build utilities (including `tar` with
  bzip2 support), and a C compiler are needed for the mandatory stack.
- CMake is required for ecCodes and SZ3 (and therefore for `-a`, but
  not for `-m`). ecCodes also uses CTest. Provide a C++ compiler for
  the optional C++ components, including SZ3 and Thrust.
- KPP requires its code-generation toolchain; have Flex and Bison
  available when building KPP. The MPTRAC KPP build generates and
  compiles C solver code; the separate MPTRAC Fortran wrapper requires
  a Fortran compiler. See [`projects/kpp/`](../projects/kpp/) for details.
- Parallel HDF5/netCDF builds require a compatible MPI toolchain
  (`mpicc` and `mpicxx`). The optional GPU Thrust wrapper requires
  the CUDA toolkit (`nvcc`); both Thrust wrappers need Thrust headers.

The optional cmultiscale (CMS) library is external, is not bundled or
built by this script, and must be provided separately via `CMSDIR`
when building MPTRAC with `CMS=1`.

## Building

Run the script **from this directory** so that its relative paths resolve
correctly:

```bash
cd libs
./build.sh -m
```

`-m` selects the mandatory library stack: GSL, zlib, SZIP, HDF5, and
netCDF-C. The script builds these in dependency order. A larger build is:

```bash
./build.sh -a
```

`-a` removes the existing `libs/build/` directory and builds all supported
components **except the optional Thrust wrappers**, including KPP chemistry
and libraries that may not be required by a particular MPTRAC configuration.

To select individual components, or limit compilation parallelism, use
options such as:

```bash
./build.sh -g -p 8
./build.sh -tu
./build.sh -h
```

The first command builds GSL with eight make jobs. The second builds both
CPU and GPU Thrust wrappers, requiring the corresponding Thrust headers
and, for the GPU variant, `nvcc`. Either `-t` or `-u` removes both
previously installed Thrust archives before building the selected variant;
use `-tu` to install both in one invocation. The last command displays the
complete option list.

Compilation uses all available CPU cores by default; use `-p` to limit
the number of make jobs where supported. Additional selections include
`-e` for ecCodes, `-k` for KPP, `-f` for ZFP, `-s` for Zstandard,
`-x` for LZ4, and `-j` for SZ3.

The `-l` option enables an MPI-based parallel HDF5/netCDF build
and requires MPI compiler wrappers. Parallel netCDF support is required
for MPTRAC's domain decomposition (`MPI=1 DD=1`), but not for ordinary
MPI task parallelism. Use `./build.sh -ml` for the mandatory parallel
library stack or `./build.sh -al` to include the optional libraries
built by `-a`. An existing compatible parallel HDF5/netCDF installation
can also be used.

The script builds from the bundled source archives. For components that
depend on each other, build their prerequisites first or select the
mandatory stack. Compiler, MPI, and GPU toolchain compatibility depend
on the selected options and target platform.

The script runs library tests where configured. HDF5 and netCDF-C test
failures are explicitly tolerated (`make check || true`), so successful
completion of the build script does not establish that all library tests
passed. Review their test output when validating a new installation.

## Build output

The local installation prefix is `libs/build/`, which contains directories
such as `bin/`, `include/`, `lib/`, and `src/`. The script adds
`libs/build/lib` to `LD_LIBRARY_PATH` for its own execution; users may
also need to configure library search paths when running the resulting
MPTRAC executables.

The netCDF-C build configures `libs/build/share/netcdf-plugins` as the
plugin directory. External HDF5 filter plugins, if needed, must be
available at runtime; setting `HDF5_PLUGIN_PATH` may be necessary. The
build script does not itself install a separate HDF5 plugin package.

`./build.sh -c` removes the existing build directory and recreates its
empty directory structure without compiling libraries. `./build.sh -a`
also cleans it before building. Both discard previously built artifacts
in `libs/build/`.

To build MPTRAC itself after installing the required dependencies, follow
the repository's main build documentation and [`src/Makefile`](../src/Makefile).
