# Contributing to SimEK

Contributions to SimEK are welcome, from questions and bug reports to pull requests with
new features, fixes or documentation. This document describes how each kind of
contribution is handled and how the project is maintained.

## Questions

1. Search the [issue tracker](https://github.com/matteomasi/SimEK.jl/issues) for an existing
   issue on the same topic.
2. If none is found, open a new issue and apply the label `question`.

Questions on the theory (Nernst–Planck transport, electric potential, coupling with
PhreeqcRM) are also welcome, but the documentation (in `docs/`, built with `make docs`)
should be consulted first.

## Bug reports

1. Search the [issue tracker](https://github.com/matteomasi/SimEK.jl/issues) for an existing
   issue on the same problem.
2. If none is found, open a new issue with the label `bug`. The report should contain:
   - a minimal script that reproduces the problem, and the full error message or a
     description of the unexpected result;
   - the version of SimEK (or the commit hash), the output of `versioninfo()` and the
     operating system;
   - for problems involving geochemical reactions, the version of PhreeqcRM, the
     thermodynamic database and the PHREEQC input.

Results that disagree with an analytical solution or with another code are reported as
bugs, together with the reference solution.

## Changes to the code

1. Open an issue that describes the proposed change *before starting the work*, and wait
   for a discussion of the approach. This avoids duplicated effort and changes that do not
   fit the design of the package.
2. Fork the repository and create a branch from the latest commit of `main`.
3. Set up the development environment (see the
   [development set-up](docs/src/development.md)):

   ```console
   make install-dev
   ```

   The tests of the geochemical coupling require the PhreeqcRM shared library, set with
   `set_phreeqcrm_library(path)` or with the environment variable `SIMEK_PHREEQCRM`.
   Without the library, these tests are skipped.
4. Make the change, and add tests for it.
5. Check the change:

   ```console
   make test           # unit tests
   make lint           # package quality (Aqua.jl)
   make format         # formatting (JuliaFormatter, settings in .JuliaFormatter.toml)
   make docs           # documentation, if docstrings or pages were changed
   ```

6. Add an entry to the section `[Unreleased]` of [CHANGELOG.md](CHANGELOG.md).
7. Push the branch to the fork and open a pull request against `main`. The continuous
   integration runs the tests on Linux, Windows and macOS, checks the formatting and the
   package quality, and builds the documentation without running the examples.

A contribution is not refused because tests or documentation are missing: the pull request
can be opened anyway, and help will be provided to complete it.

### Conventions

- **Tests.** The tests in `test/` are fast unit tests. They check results that follow from
  physics and chemistry (conservation of mass and charge, equilibrium, stoichiometry,
  analytical solutions), not values that may change between versions of a thermodynamic
  database or of a dependency. Complete simulations belong in `examples/`.
- **Examples.** A new example is a script in `examples/`, run from the repository root with
  the `examples` environment. Benchmarks compare the result with an analytical solution or
  with another code, and cite the source of the reference solution.
- **Documentation.** Exported functions and types have docstrings, including the units of
  physical quantities (SI units are used throughout).
- **Style.** The code is formatted with JuliaFormatter (Blue style, 120 characters).

## Releases

SimEK follows [Semantic Versioning](https://semver.org/). To make a release, please follow these steps:

1. increase the version number using `make bump-patch`, `make bump-minor` or `make bump-major`.
   The version is updated in `Project.toml`, in `CITATION.cff` (with the current date as the
   release date), in the README and in the installation page of the documentation. Then:
   - in `CHANGELOG.md`, rename the section `[Unreleased]` with the new version and its date,
     add a new empty section `[Unreleased]` and update the links at the end of the file;
   - if the release is published on another day, correct `date-released` in `CITATION.cff`;
2. check the complete documentation before it is published:
   - on GitHub, open the *Actions* page of the repository, select the workflow *Documentation*,
     press *Run workflow* and choose the branch `main`. The examples are run and all pages are
     built, but they are not published;
   - when the run is completed, open its page, download the file `documentation` from the
     section *Artifacts*, extract it and open `index.html` in a browser;
3. create the GitHub release, together with the Git tag of the version:
   - in the *Releases* page of the repository, press *Draft a new release*;
   - in the tag field, create the new tag `vX.Y.Z`, with the branch `main` as the target;
   - copy the changelog entry of the version into the description and press *Publish release*.

   The tag is created on the latest commit of `main`. The release is then archived by Zenodo,
   the documentation of the version is published, and the link `stable` is updated, all
   automatically. Check in the *Actions* page that the workflow *Documentation* is completed.

## Support and governance

SimEK is developed and maintained by Matteo Masi. Issues and pull requests are reviewed on a
best-effort basis, usually within two weeks. Decisions on the scope and the design of the
package are taken by the maintainer, after discussion in the corresponding issue.
Contributors whose work is merged are acknowledged in the release notes.
