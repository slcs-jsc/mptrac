# Building from source

These commands are run from the MPTRAC `src/` directory. For prerequisites and setup, see [Installation](installation.md). For MPI, OpenMP, and OpenACC execution modes, see [Parallelization](parallelization.md). For validation after a build, see [Testing and code quality](testing.md).

## Compilation

To remove old binaries, backup files, etc., and to clean up the source code directory:

```bash
make clean
```

For faster compilation, you can use parallel compilation with `make`:

```bash
make -j
```

To compile a specific binary (e.g., `trac`):

```bash
make trac
```

You can change Makefile variables at the command line:

```bash
make DEFINES="-DNP=100000" GPU=1 STATIC=0
```

Run `make clean` before changing compilers, build flags or compile-time
array dimensions. Make does not automatically detect all such changes.
Rebuild the Fortran wrapper with matching settings when using it.

## Installation

To copy the executables from the source directory to the `DESTDIR`
directory (default `../bin/`):

```bash
make install
```

To remove the executables from the installation directory:

```bash
make uninstall
```

To package the Git-tracked files from the current working tree into a
compressed tar archive (`mptrac_<version>.tgz`), run:

```bash
make dist
```

