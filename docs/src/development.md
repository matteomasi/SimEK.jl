# Development set-up

This page provides instructions for setting up the development environment, running
tests, and building the documentation. The procedure for reporting bugs and proposing changes 
is described in the [contributing guidelines](https://github.com/matteomasi/SimEK.jl/blob/main/CONTRIBUTING.md).

Common development tasks can be performed using `make` (GNU Make) from the repository root. 
The available tasks and their descriptions can be listed by running `make help`:

```console
make install-dev    # instantiate the environments and install the development tools
make test           # run the unit tests (directly in the package environment)
make test-pkg       # run the unit tests with Pkg.test, in an isolated test environment
make examples       # run all examples (figures in the output/ folder of each group)
make docs           # build the documentation (site in docs/build)
make docs-rerun     # build the documentation, running all examples again
make docs-serve     # build the documentation and serve it locally with live reload
make lint           # check package quality with Aqua.jl
make format         # format the code with JuliaFormatter (settings in .JuliaFormatter.toml)
```

On Windows, `make` can be installed with `winget install ezwinports.make`. The terminal must
be restarted after the installation.

Without `make`, the Julia environment can be instantiated and the test suite executed directly 
through the Julia package manager.

```julia
pkg> activate .
pkg> instantiate
pkg> test
```

## Tests

The unit tests are located in the `test/` folder and are intended to verify physical and chemical 
principles, including mass and charge conservation, chemical equilibrium, stoichiometry 
and analytical solutions. They avoid comparisons against reference values that may vary across 
versions of external databases or libraries. 
More comprehensive benchmarcks and example simulations are provided in `examples/`.

Tests involving geochemical reactions are skipped if the PhreeqcRM library is unavailable. 
By default, these tests use the `../database/phreeqc.dat` database, resolved relative to the 
library folder. An alternative database can be specified through the `SIMEK_PHREEQC_DATABASE` 
environment variable.

## Documentation

The documentation is built with [Documenter.jl](https://documenter.juliadocs.org/). The
page sources are in `docs/src`; the pages of the examples are generated from the scripts 
in `examples/` by [Literate.jl](https://fredrikekre.github.io/Literate.jl/), which runs them 
and writes their output into the pages and their figures into PNG files next to the pages. An example is run
again only when the script, the files in the `data/` folder next to it, or the source code
and dependencies of SimEK (`src/`, `Project.toml`) have changed since the previous build;
`make docs-rerun` runs all of them again. In the scripts, lines ending with `#src` are omitted from the pages, and lines
starting with `#md` appear only in the pages.

The documentation is built using [Documenter.jl](https://documenter.juliadocs.org/). 
The page sources are located in `docs/src`, while the example pages are generated from the scripts in 
`examples/` using [Literate.jl](https://fredrikekre.github.io/Literate.jl/). Literate executes the scripts 
and incorporates their output into the corresponding pages, saving generated figures as PNG files.
Examples are re-executed only when their script or the SimEK source code and dependencies (`src/`, `Project.toml`) 
have changed since the previous build. The command `make docs-rerun` forces the re-execution of all examples.

In the example scripts, lines ending with `#src` are excluded from the generated pages, whereas lines beginning
with `#md` are included only in the documentation.

Equations are written in LaTeX: inline as ``` ``\sigma = F^2 / (R T)`` ```, and in display
mode using the `math` code block. Docstrings that contain backslashes are written as
`@doc raw"""..."""`.

`make docs` writes the site to `docs/build`; its pages are opened directly in a browser from
`docs/build/index.html`. `make docs-serve` builds the site, serves it locally with
[LiveServer.jl](https://github.com/JuliaDocs/LiveServer.jl) and builds it again whenever a
page in `docs/src` or an example script has been modified.
