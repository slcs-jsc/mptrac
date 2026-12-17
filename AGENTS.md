# AGENTS.md

Guidance for coding agents working in this repository.

## Scope

These instructions apply to the entire repository rooted at this directory.

## Repository Map

- `src/`: primary C codebase, public header `mptrac.h`, build logic in `Makefile`, optional Fortran wrapper sources, and locally built executables.
- `tests/`: shell-driven regression and interoperability tests plus shared test data.
- `libs/`: third-party dependency build helpers and locally built libraries.
- `projects/`: examples, analysis scripts, web runner, and research workflows. Treat most subdirectories as user-facing experiments, not core library code.
- `docs/`: documentation assets.

## Working Rules

- Build from `src/`, not the repository root.
- When changing compile-time options, run `make clean` before rebuilding; Make does not track changes to command-line flags.
- Prefer minimal, focused changes. Avoid broad refactors unless required by the task.
- Before changing behavior, check the existing implementation, callers, tests, and documented expectations. Challenge assumptions and explain non-obvious choices in the change summary.
- Keep solutions as simple as the requirement allows. Add abstractions, dependencies, or compatibility paths only when a concrete use case needs them.
- Avoid new `static` helper functions. Use a macro for a small operation when its arguments can be evaluated safely, or use a regular function declared and documented with Doxygen in the relevant header (usually `src/mptrac.h`).
- Reuse existing data structures where possible. Introduce a new `struct` only when the required state does not fit an existing one cleanly; first check the established OpenACC host/device transfers and other code paths that depend on those structures.
- When changing public declarations or data layouts in `src/mptrac.h`, check affected C callers, the Fortran wrapper in `src/mptrac_fortran.f90`, and MPI/OpenACC data paths as applicable. Run `make wrapper_test` for changes that affect the C/Fortran interface.
- Preserve the existing C style and warning-clean build expectations. `src/Makefile` enables strict warnings and treats them as errors for `gcc` and `clang`.
- Format C source and headers from `src/` with `make indent` after a successful build. This target rewrites all `*.c` and `*.h` files there, so review the diff and keep only changes relevant to the task.
- Do not edit generated build outputs in `src/` such as compiled executables or object files unless the task explicitly involves build artifacts. Edit the corresponding source files instead.
- When touching `projects/`, keep changes scoped to the relevant project; do not assume scripts there are interchangeable with the core test suite.

## Scientific and Numerical Correctness

- Preserve physical consistency, units, coordinate conventions, and numerical accuracy.
- Check conservation properties and physical bounds where applicable.
- Consider missing values, NaNs, boundary conditions, and numerical edge cases.
- Validate changes to physical parameterizations and numerical algorithms against analytical solutions, independent calculations, or established scientific references where feasible.
- Do not interpret passing regression tests as proof of scientific correctness.
- Preserve numerical precision and stability when optimizing computational performance.

## Build And Test

Standard local workflow:

```bash
cd src
make
make check
```

Run `make check` without `-j`; parallel test execution can hide failures.

The main CI test workflow on Ubuntu 24.04 builds with optional compression and GRIB support, then checks the Fortran wrapper:

```bash
cd src
make ZSTD=1 LZ4=1 ZFP=1 ECCODES=1
make check ZSTD=1 LZ4=1 ZFP=1 ECCODES=1
make grib_test ZSTD=1 LZ4=1 ZFP=1 ECCODES=1
make wrapper ZSTD=1 LZ4=1 ZFP=1 ECCODES=1
make wrapper_test ZSTD=1 LZ4=1 ZFP=1 ECCODES=1
```

CI also runs a coverage workflow. To include optional features in a coverage report, pass their flags to `make coverage`, which cleans and rebuilds:

```bash
cd src
make coverage ZSTD=1 LZ4=1 ZFP=1 ECCODES=1
```

## Dependencies

- Core builds expect GSL, netCDF, HDF5, and GNU Make.
- Optional CI-tested features depend on `zstd`, `lz4`, `zfp`, and `ecCodes`. The Fortran wrapper also needs a Fortran compiler.
- Repository-local libraries are typically built under `libs/build/`, and `src/Makefile` links against that location by default.
- Use the existing library installation where possible. See `libs/README.md` and `libs/build.sh` for dependency builds. Avoid unnecessary full rebuilds or changes to the system environment.

## Optional Features

- Besides the CI-tested options above, `src/Makefile` supports SZ3 compression (`SZ3=1`), experimental cmultiscale compression (`CMS=1`, external library located via `CMSDIR`), and experimental KPP chemistry (`KPP=1`).
- netCDF-4 quantization and Zstandard filter support (`NC4_FILTERS=1`) is enabled by default. Keep it distinct from the separate `ZSTD=1` compression option. Static linking requires `NC4_FILTERS=0` and is not supported with CMS.
- When modifying shared interfaces, compression, meteorological I/O, or chemistry, inspect the affected optional code paths and build or test relevant configurations where dependencies are available. Do not assume the standard CI covers every optional feature. Report configurations that could not be verified.
- Optional features also include cuRAND (`CURAND=1`) for GPU random number generation and CPU/GPU Thrust sorting (`THRUST=1`). Check their dependencies and compiler requirements when modifying random number generation or particle sorting.
- Use `make kpp_test` with the corresponding KPP-enabled build for relevant chemistry changes.

## Parallelization and Domain Decomposition

- Consider MPI, OpenMP, and OpenACC execution paths when changing shared model logic. GPU builds use `GPU=1`; check compiler and feature requirements in `src/Makefile`.
- Distinguish ordinary MPI task parallelism from experimental spatial domain decomposition (`MPI=1 DD=1`); domain decomposition requires MPI.
- For relevant changes, check meteorological subdomains and halos, interpolation near domain boundaries, particle migration, and global particle conservation.
- Preserve thread safety, MPI communication consistency, and OpenACC host/device data synchronization. When changing data layouts, inspect the affected particle exchange and device data management paths.
- Check CPU/GPU consistency where applicable. Use targeted `dd_test` and `gpu_test` configurations as appropriate; see `tests/dd_test/README.md` and `docs/manual/parallelization.md` for details. Report untested configurations rather than assuming serial regression tests validate parallel behavior.

## Testing Notes

- `make check` runs the main regression tests listed in `src/Makefile`. Individual tests can be run from `src/` with targets such as `make trac_test`.
- Additional targets include `grib_test`, `wrapper_test`, `dd_test`, `gpu_test`, `cms_test`, and `kpp_test`; their scripts are under `tests/`. See `tests/README.md` for the test catalog and configuration requirements.
- Prefer running the narrowest relevant test first, then the broader `make check` pass when your change affects shared core logic.
- Investigate test failures against the intended behavior. Update reference data only when the new results are understood and verified as correct.
- Account for architecture-specific regression references (`data.ref/` and `data.ref.arm/`). Update only verified reference sets and report platforms that could not be tested.
- Do not weaken regression comparisons or adjust tolerances merely to make failing tests pass.

## Change Expectations

- Keep the MkDocs user manual in `docs/manual/` and the Doxygen API documentation in sync with relevant code, build, and workflow changes. Build the affected documentation from `src/` with `make mkdocs` and/or `make doxygen` when the required tools are available. For Doxygen API changes, run `make doxygen` and require zero warnings; report the Doxygen version and any unverified checks.
- For new or revised Doxygen API comments, follow the established `/** ... */` blocks in `src/mptrac.h`: use `@brief` plus a substantive description, document parameters, return values, and behavior where relevant, and always include `@author` with the responsible author's name. Do not invent attribution. Preserve the surrounding style for other comments.
- If a change affects command-line behavior or file formats, inspect related scripts in `tests/` and `projects/` for necessary updates.
- Keep paths and commands portable; CI uses non-interactive shell execution on Linux.
- When completing an issue, update its task checklist and document the scientific or technical rationale, relevant commits, validation results, and remaining limitations. Avoid redundant comments and unsupported completion claims.

## Version Control

- Preserve unrelated local changes and user-generated files.
- Keep commits focused, logically consistent, and reviewable.
- Use concise and descriptive commit messages.
- Review the final diff for unintended changes, generated artifacts, and unrelated formatting changes.

## Avoid

- Do not introduce new build systems unless explicitly requested. The repository standard is `make` via `src/Makefile`.
- Do not silently change default compiler flags or optional feature toggles without updating docs and validating affected targets.
