# Testing and code quality

## Testing

From `src/`, run the default regression suite after code changes:

```bash
make check
```

Do not run tests in parallel (i.e., avoid using the `-j` option with
`make check`), as this may cause test failures to be missed.

The default suite contains 11 test targets. Additional suites cover CMS,
GRIB, KPP, GPU, MPI domain decomposition and the Fortran wrapper, and
require the corresponding builds and dependencies. See the
[regression test catalog](https://github.com/slcs-jsc/mptrac/blob/master/tests/README.md)
for the test inventory, execution instructions and validation scope.

To run an individual suite:

```bash
make trac_test
```

For the local MPI domain-decomposition regression, build and run its target
from `src/`:

```bash
make MPI=1 DD=1 MPICC=mpicc.openmpi dd_test
```

This target is separate from `make check`. See the
[DD test guide](https://github.com/slcs-jsc/mptrac/blob/master/tests/dd_test/README.md)
for direct script and HPC use.

If a test fails, please carefully compare the test results with the
reference data. The Linux tool `xxdiff` can be used to compare test
data and reference data number by number. The graphing utility
`gnuplot` can be used to visualize any differences. Update reference data only after identifying and verifying the reason
for the numerical change. Where feasible, verify affected results
independently rather than accepting new output as its own reference.
Regression agreement is not a substitute for scientific validation.

Eight CPU suites (`atm_test`, `compress_test`, `coord_test`, `depo_test`,
`dt_test`, `met_test`, `trac_test`, and `tropo_test`) use complete
`data.ref.arm/` references on `aarch64` and `data.ref/` elsewhere. Maintain
both sets after verified code changes; comparisons remain exact. Four
optional ARM64 netCDF filter checksums in `compress_test` remain unverified
and require validation before those filter cases can pass.
The GPU suite uses its shared `data.ref/` references on both x86-64 and
ARM64 hosts; it does not select the CPU `trac_test` ARM64 references.

## Static code analysis

You can use static code analysis to automatically detect potential
problems in the code:

```bash
make cppcheck
make lizard
```

## Coverage testing

You can perform a coverage analysis to determine which parts of the
code are covered by tests:

```bash
make coverage
```

The coverage target cleans and rebuilds the code with `COV=1`, runs the
default tests, and generates `coverage.info` with lcov and a local HTML
report with genhtml. lcov uses gcov internally to read GCC coverage data;
individual `.gcov` files are not needed. The LCOV report includes line,
function, and branch coverage for MPTRAC source files.

To include additional suites in the same LCOV report, build with `COV=1`,
run the suites, then use `make coverage_report`. This captures the existing
coverage data without cleaning or rerunning tests.

If you find that parts of the code are not covered by the coverage
analysis, please consider adding a new test.

## Automated testing and code analysis

After committing revised code to the GitHub repository, please check
the [GitHub Actions page](https://github.com/slcs-jsc/mptrac/actions)
to see if the automated tests were successfully passed.

Please also check the
[Codacy](https://app.codacy.com/gh/slcs-jsc/mptrac?utm_source=github.com&utm_medium=referral&utm_content=slcs-jsc/mptrac&utm_campaign=Badge_Grade_Settings)
and [Codecov](https://codecov.io/gh/slcs-jsc/mptrac) websites for test
results.

Please check the
[nightly build website](https://datapub.fz-juelich.de/slcs/mptrac/nightly_builds)
to see if the tests passed on the Juelich supercomputers, especially for
the GPU code.

Users at the Jülich Supercomputing Centre can also check the test
results at the [ESM Buildbot](https://esm-buildbot.fz-juelich.de).

