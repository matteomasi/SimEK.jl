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
make docs-norun     # build the documentation without running the examples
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
More comprehensive benchmarks and example simulations are provided in `examples/`.

Tests involving geochemical reactions are skipped if the PhreeqcRM library is unavailable. 
By default, these tests use the `../database/phreeqc.dat` database, resolved relative to the 
library folder. An alternative database can be specified through the `SIMEK_PHREEQC_DATABASE` 
environment variable.

## Documentation

The documentation is built using [Documenter.jl](https://documenter.juliadocs.org/). 
The page sources are located in `docs/src`, while the example pages are generated from the scripts in 
`examples/` using [Literate.jl](https://fredrikekre.github.io/Literate.jl/). Literate executes the scripts 
and incorporates their output into the corresponding pages, saving generated figures as PNG files.
Examples are re-executed only when their script, the files in the `data/` folder, or the SimEK 
source code and dependencies (`src/`, `Project.toml`) have changed since the previous build. 
The command `make docs-rerun` forces the re-execution of all examples, whereas `make docs-norun` 
builds the pages without executing them, in order to verify the pages and their links. In this case, 
the pages of the modified examples contain no results.

In the example scripts, lines ending with `#src` are excluded from the generated pages, whereas lines beginning
with `#md` are included only in the documentation.

Equations are written in LaTeX: inline as ``` ``\sigma = F^2 / (R T)`` ```, and in display
mode using the `math` code block. Docstrings that contain backslashes are written as
`@doc raw"""..."""`.

`make docs` writes the site to `docs/build`; its pages are opened directly in a browser from
`docs/build/index.html`. `make docs-serve` builds the site, serves it locally with
[LiveServer.jl](https://github.com/JuliaDocs/LiveServer.jl) and builds it again whenever a
page in `docs/src` or an example script has been modified.

The documentation of the development version is published manually, by copying the site to the 
`dev` folder of the `gh-pages` branch, which contains the pages of the website. This branch is 
opened in a separate folder next to the repository, created once with 
`git worktree add ../SimEK-gh-pages gh-pages`. The documentation is then built and published with 
the following commands (PowerShell):

```powershell
# Build the site with the page addresses used on the website (without .html)
$env:CI = "true"
make docs
Remove-Item Env:CI

# Update the local copy of the branch and replace the dev folder
git -C ../SimEK-gh-pages pull
Remove-Item -Recurse -Force ../SimEK-gh-pages/dev -ErrorAction SilentlyContinue
Copy-Item -Recurse docs/build ../SimEK-gh-pages/dev

# Publish
git -C ../SimEK-gh-pages add dev
git -C ../SimEK-gh-pages commit -m "Update dev documentation"
git -C ../SimEK-gh-pages push
```

The folders of the released versions and the link `stable` are managed by GitHub Actions (see 
below) and should not be modified manually.

## Continuous integration

Every pull request and every change to the `main` branch are checked automatically using 
[GitHub Actions](https://github.com/matteomasi/SimEK.jl/actions). The checks include:

- **Tests**: the unit tests are run on Linux, Windows and macOS with the current version of Julia. 
  On Linux, they are also run with Julia 1.10, the oldest supported version, and the test coverage 
  is computed. The PhreeqcRM library is provided by the Julia package 
  [PhreeqcRM_jll](https://github.com/JuliaBinaryWrappers/PhreeqcRM_jll.jl). On macOS, the tests 
  involving geochemical reactions are skipped.
- **Linting**: the code formatting is checked with JuliaFormatter, and the package quality with Aqua.jl.
- **Documentation**: the pages and their links are checked by building the documentation without 
  running the examples.

Because the examples are not run, these checks do not detect errors in the example scripts. 
Modified examples should therefore be run locally, for instance with `make docs`, before a pull 
request is opened.

The complete documentation, including the results of the examples (e.g., figures), is built on GitHub in two cases:

- when a version tag is created: the documentation is published as the `stable` version;
- when the *Documentation* workflow is started manually: the documentation is not published, but it 
  can be verified before a release.

In both cases, the results of a previous build are reused, if available, for the examples that have 
not been modified. The documentation of the development version (`dev`) is published manually, 
as described above.
