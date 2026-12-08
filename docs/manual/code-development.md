# Code development

Please follow these guidelines when developing new code for MPTRAC.
For issue reports and pull requests, see the [contribution guidelines](https://github.com/slcs-jsc/mptrac/blob/master/CONTRIBUTING.md).

## Code formatting

On Linux, use the `indent` tool to apply a selected formatting style
to the source code:

```
    make indent
```

Compile successfully before running `indent`, review the formatting diff,
and compile and test again afterwards. You may
need to run the `indent` command 2-3 times to achieve the desired
formatting.


## Documentation

Update the documentation alongside changes to interfaces, parameters,
numerical methods or file formats. Keep the README as an entry point,
the user manual as the guide to configuration and scientific behavior,
and Doxygen as the detailed source and API reference. Link to existing
descriptions instead of duplicating them.

Use consistent units, inline code for control parameters and executable
commands, and distinguish implemented behavior from experimental
features and validation limitations.

From `src/`, build the manuals locally:

```bash
make mkdocs
make doxygen
```

MkDocs requires `mkdocs` and `mkdocs-material`. Inspect the generated
pages in `docs/site/`, including equations, tables and internal links.
Doxygen output is generated under `docs/docs/html/`.

For changes to the API documentation, run the strict HTML audit from `src/`:

```bash
make doxygen-audit
```

This target uses the repository Doxyfile with `EXTRACT_ALL=NO`,
`EXTRACT_STATIC=YES`, and `WARN_NO_PARAMDOC=YES`, preserves the configured preprocessing and
exclusions, and fails on any Doxygen warning or build error. It writes
warning diagnostics to `docs/docs/doxygen-audit.log` and prints the
Doxygen version. Install Doxygen and Graphviz; the audit does not build
MPTRAC or its libraries. Doxygen 1.9.8 is the reference version for the
initial zero-warning audit; newer versions may report additional issues.
The GitHub Actions documentation workflow runs the same target on pull
requests and before publishing the site. Inspect the generated HTML for
scientific accuracy, readability, and links: a warning-free build alone
does not establish documentation correctness.

## Related developer pages

- [Code structure](code-structure.md): architecture and major data structures.
- [Building from source](building.md): compilation and installation.
- [Testing and code quality](testing.md): regression tests, static analysis, coverage, and automated checks.
- [Parallelization](parallelization.md): MPI, OpenMP, and OpenACC.
- [Profiling and benchmarking](profiling.md): timers and CPU/GPU profiling.
- [Release management](releases.md): release policy and checklist.
- [High-level interface](high-level-interface.md) and [Fortran wrapper](fortran-wrapper.md): integration APIs.
