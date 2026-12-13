# Installation

This guide covers the installation of MPTRAC on a Linux system. The
process involves several steps: meeting prerequisites, downloading the
source code, building the required libraries, compiling the source
code, and verifying the installation.

## Prerequisites

To build and run MPTRAC, you will need some basic tools and libraries,
including [Git](https://git-scm.com/),
[GNU Make](https://www.gnu.org/software/make),
[GCC](https://gcc.gnu.org/),
[GSL](https://www.gnu.org/software/gsl),
[HDF5](https://www.hdfgroup.org/solutions/hdf5), and
[netCDF](https://www.unidata.ucar.edu/software/netcdf).

For additional features such as HPC and GPU support, optional
dependencies like [OpenMPI](https://www.open-mpi.org) and the
[NVIDIA HPC SDK](https://developer.nvidia.com/hpc-sdk) are required.

Some of the required dependencies are included with the MPTRAC
repository. See the next section for more details.

For a complete list of dependencies, including specific versions and
installation instructions, refer to the
[dependencies file](https://github.com/slcs-jsc/mptrac/blob/master/DEPENDENCIES.md).

## Downloading the source code

Get the latest or a previous version from the
[MPTRAC releases](https://github.com/slcs-jsc/mptrac/releases)
page. After downloading, extract the release file:

    unzip mptrac-x.y.zip

Alternatively, to get the latest development version, clone the GitHub
repository:

    git clone https://github.com/slcs-jsc/mptrac.git

To update an existing installation, navigate to the directory and pull
the latest changes:

    git pull https://github.com/slcs-jsc/mptrac.git

------------------------------------------------------------------------

## Precompiled development binaries

Successful runs of the
[binaries workflow](https://github.com/slcs-jsc/mptrac/actions/workflows/binaries.yml)
provide working artifacts for Linux x86_64. These packages allow MPTRAC to
be used without installing a compiler or the GSL, netCDF, and HDF5 libraries.

To download a package:

1. Open the binaries workflow and select the latest successful run for the
   `master` branch.
2. In the **Artifacts** section, download the
   `mptrac-linux-x86_64-<commit>` artifact. A GitHub login may be required.
3. Extract the downloaded ZIP file. It contains a `.tar.gz` archive and its
   SHA-256 checksum.
4. Verify and extract the archive:

```bash
sha256sum -c mptrac-linux-x86_64-<commit>.tar.gz.sha256
tar -xzf mptrac-linux-x86_64-<commit>.tar.gz
./mptrac-linux-x86_64-<commit>/bin/trac --help
```

The binaries are built on Ubuntu 22.04 in CPU/OpenMP configuration without
MPI, GPU, compression extensions, ecCodes, KPP, or CMS support. They are
intended for Ubuntu 22.04 or newer and may work on other Linux x86_64 systems
with a compatible glibc. Each package is a development snapshot identified
by its Git commit, not a versioned release, and is retained by GitHub for 30
days.

## Building the libraries

MPTRAC includes several libraries that can be compiled and installed
using a build script:

    cd [mptrac_directory]/libs
    ./build.sh -m

`-m` builds the mandatory libraries. `-a` builds all bundled libraries
except the optional Thrust wrappers. The standard MPTRAC build and tests
use `THRUST=0` and need neither Thrust headers nor `nvcc`.

The bundled `thrustsort-1.4` archive contains the MPTRAC wrapper source,
not NVIDIA Thrust. To enable Thrust sorting, provide compatible Thrust
headers separately and build a wrapper for the target machine:

    cd [mptrac_directory]/libs
    ./build.sh -t    # CPU wrapper and small C interface/sort check
    ./build.sh -u    # GPU wrapper; requires nvcc

Use `./build.sh -tu` to build both. Each invocation replaces both previous
wrapper archives in `libs/build/lib`. If the compiler does not find the
Thrust headers, set `THRUST_INCLUDE_DIR`; the wrapper build also checks
`CUDA_HOME` or `CUDA_PATH`, including CUDA 13's `include/cccl` layout.
Only then compile MPTRAC with `THRUST=1`. GPU Thrust additionally requires
`GPU=1 COMPILER=nvc` and a compatible CUDA toolchain. Build the wrapper
and MPTRAC on the target architecture, and run GPU sorting tests on an
allocated compute node.

For domain decomposition with parallel netCDF input, build HDF5 and netCDF
with the same MPI implementation used to compile MPTRAC. If the other
libraries are already installed locally, rebuild just these two. For example,
when MPTRAC uses `/usr/bin/mpicc`:

    cd [mptrac_directory]/libs
    PATH=/usr/bin:$PATH ./build.sh -d -n -l -p 4
    ./build/bin/nc-config --has-parallel4

The last command should print `yes`. For dynamically linked binaries, put
`[mptrac_directory]/libs/build/lib` on `LD_LIBRARY_PATH` when running MPTRAC.

The build process of the libraries can take considerable time. If your
system already has compatible versions of the libraries, consider
using those instead.

## Configure the Makefile

Navigate to the source directory and adjust the `Makefile` as needed:

    cd [mptrac_directory]/src
    emacs Makefile

Pay special attention to the following settings:

* Edit the `LIBDIR` and `INCDIR` paths to point to the directories
  where the GSL, netCDF, and other required libraries are located on
  your system.

* By default, the MPTRAC binaries are linked dynamically. Ensure that
  the `LD_LIBRARY_PATH` is properly configured to include the paths to
  the shared libraries. If you prefer static linking, you can enable
  it by setting the `STATIC` flag, which allows you to copy and use
  the binaries on other machines. Use `STATIC=1 NC4_FILTERS=0`: netCDF's
  dynamically loaded Zstandard filter plugin links shared HDF5 and can
  corrupt memory when the application links HDF5 statically. The Makefile
  rejects `STATIC=1 NC4_FILTERS=1` explicitly.

* Set `MPI=1` to run independent simulations across MPI ranks. Add
  `DD=1` to build spatial domain decomposition; both modes are
  described under [parallelization](parallelization.md). An MPI
  library, such as OpenMPI, must be installed. To use OpenACC, set
  `GPU=1` and install the NVIDIA HPC SDK. OpenMP parallelization is
  always enabled.

* Set `NC4_FILTERS=1` to enable netCDF Granular BitRound quantization and
  Zstandard compression. This requires a compatible netCDF library providing
  both APIs; Zstandard also needs a working filter plugin. Set
  `HDF5_PLUGIN_PATH` to its directory if HDF5 cannot find it. The default is
  `NC4_FILTERS=1`; use `NC4_FILTERS=0` with older or incompatible netCDF
  libraries. Static builds require `NC4_FILTERS=0`, which also disables
  netCDF quantization. Uncompressed netCDF and zlib with shuffle remain
  available in static builds. This option is independent of `ZSTD=1`, which
  controls MPTRAC's separate meteorological compression format.

* Some options in the Makefile are labeled as experimental. These
  features are still under development and may not be fully functional
  or tested. Use them at your own risk.

## Compile and test the installation

Once the Makefile is configured, compile the code using:

    make [-j]

To verify the installation, run the test suite:

    make check

These tests cover a wide range of MPTRAC functionalities. Make sure
all tests pass successfully before using the model in other
applications. If any test fails, check the log messages for further
details.
