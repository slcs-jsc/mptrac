# AGENTS.md

Guidance for coding agents working in this repository and its subdirectories.

## Repository Map

- `src/`: C codebase, public header `mptrac.h`, Makefile, and Fortran wrapper.
- `tests/`: regression and interoperability tests and shared test data.
- `libs/`: third-party library sources and build helpers.
- `projects/`: examples, web runner, and research workflows; keep changes scoped to the relevant project.
- `docs/`: user manual and documentation assets.

## Working Rules

- Prefer minimal, focused changes. Check existing implementation, callers, tests, and documented expectations before changing behavior. Challenge assumptions and explain non-obvious decisions.
- Avoid unnecessary abstractions, dependencies, compatibility paths, and new build systems.
- Avoid new `static` helper functions. Use a macro for small operations with safely evaluated arguments, or a regular function declared and documented with Doxygen in the relevant header.
- Reuse existing data structures; introduce new structs only when necessary. Check affected interfaces and parallel data paths when changing declarations or layouts.
- Preserve the existing C style and warning-clean builds. Format C sources and headers with `make indent` from `src/` after a successful build; retain only relevant formatting changes.
- Edit source files rather than generated build outputs. Keep paths and commands portable.

## Scientific and Numerical Correctness

- Preserve physical consistency, units, coordinate conventions, numerical accuracy, and stability, including during performance optimization.
- Check conservation properties and physical bounds where applicable.
- Consider missing values, NaNs, boundary conditions, and numerical edge cases.
- Validate changes to physical parameterizations and numerical algorithms against analytical solutions, independent calculations, or established scientific references where feasible.
- Do not interpret passing regression tests as proof of scientific correctness.

## Build and Test

Build from `src/`:

```bash
cd src
make
make check
```

- Run `make clean` before changing compile-time options; Make does not track changes to command-line flags. Pass consistent options to build and test commands.
- Run `make check` without `-j`; parallel test execution can hide failures.
- Consult `src/Makefile` and `.github/workflows/` for supported configurations, CI and coverage workflows.
- Do not silently change default compiler flags or feature toggles; document and validate intentional changes.

## Dependencies and Optional Features

- Core builds require GSL, netCDF, HDF5, and GNU Make. The Fortran wrapper also requires a Fortran compiler.
- Reuse existing library installations, typically under `libs/build/`. Consult `libs/README.md` and `libs/build.sh`; avoid unnecessary full rebuilds or system environment changes.
- Consider optional compression (ZSTD, LZ4, ZFP, SZ3, CMS), netCDF-4 filters and quantization (NC4_FILTERS), GRIB input (ECCODES), chemistry (KPP), GPU random number generation (CURAND), and CPU/GPU sorting (THRUST). Consult the Makefile for flags, prerequisites, and restrictions.
- NetCDF-4 filter support is enabled by default and distinct from the separate ZSTD option.
- Inspect affected optional code paths and validate relevant configurations; standard CI does not cover every feature.

## Parallelization and Domain Decomposition

- Consider MPI, OpenMP, and OpenACC execution paths. Distinguish ordinary MPI task parallelism from experimental spatial domain decomposition (`MPI=1 DD=1`).
- For relevant changes, check meteorological subdomains and halos, boundary interpolation, particle migration, and global particle conservation.
- Preserve thread safety, MPI communication consistency, and OpenACC host/device synchronization, including particle exchange and device data management when changing data layouts.
- Check CPU/GPU and serial/parallel numerical consistency where applicable. See `tests/dd_test/README.md` and `docs/manual/parallelization.md`.

## Testing Notes

- Consult `tests/README.md` for available tests and configuration requirements. Run the narrowest relevant test first, then `make check` when shared core logic changes.
- Check C callers and the Fortran wrapper (`src/mptrac_fortran.f90`) when changing public declarations or data layouts; run `make wrapper_test` for changes affecting the C/Fortran interface.
- Investigate failures and update regression references only after verifying the intended scientific or technical changes. Do not weaken comparisons or tolerances merely to make tests pass.
- Account for architecture-specific references (`data.ref/` and `data.ref.arm/`). Update only verified reference sets.
- Report validation results and untested configurations or platforms explicitly; compilation alone does not establish numerical agreement.

## Change Expectations

- Keep the MkDocs manual (`docs/manual/`) and Doxygen API documentation in sync with relevant changes. Build affected documentation from `src/` using `make mkdocs` and/or `make doxygen` when tools are available. For Doxygen API changes, require zero warnings and report the Doxygen version and any unverified checks.
- Follow established Doxygen `/** ... */` blocks in `src/mptrac.h`: include `@brief`, a substantive description, parameters, return values and behavior where relevant, and `@author` with the responsible author's name. Do not invent attribution.
- For command-line or file-format changes, check related scripts in `tests/` and `projects/`.
- When completing an issue, update its checklist and document the scientific or technical rationale, relevant commits, validation results, and remaining limitations. Avoid redundant comments and unsupported completion claims.

## Version Control

- Preserve unrelated local changes and user-generated files.
- Keep commits focused and reviewable, with concise, descriptive messages.
- Review the final diff for unintended changes, generated artifacts, and unrelated formatting.
