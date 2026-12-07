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

## Related developer pages

- [Code structure](code-structure.md): architecture and major data structures.
- [Building from source](building.md): compilation and installation.
- [Testing and code quality](testing.md): regression tests, static analysis, coverage, and automated checks.
- [Parallelization](parallelization.md): MPI, OpenMP, and OpenACC.
- [Profiling and benchmarking](profiling.md): timers and CPU/GPU profiling.
- [Release management](releases.md): release policy and checklist.
- [High-level interface](high-level-interface.md) and [Fortran wrapper](fortran-wrapper.md): integration APIs.
