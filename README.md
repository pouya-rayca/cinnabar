# Budgeted network design in Cinnabar

**Research fork** · [Reproduce the analysis](RESEARCH.md)

## How accurate must a proposed calculation be to justify its cost?

With five credits available, the exact design switches from a direct A–D calculation to two cheaper measurements as the assumed standard error rises from 0.30 to 0.36 kcal/mol.

Budgeted free energy network design with exact and greedy variance reduction. [Read the extension guide](cinnabar/NETWORK_DESIGN.md) for the method, runnable examples and limitations.

This is a downstream fork of [OpenFreeEnergy/cinnabar](https://github.com/OpenFreeEnergy/cinnabar) based on [revision fdd8a78d](https://github.com/OpenFreeEnergy/cinnabar/commit/fdd8a78d1f0a32f71f9da987ccb55ecfa51b836b). The extension was developed with AI assistance. The upstream project retains its authorship and license. Changes here have not been reviewed or endorsed by upstream maintainers.

---

[![Logo](https://img.shields.io/badge/OSMF-OpenFreeEnergy-%23002f4a)](https://openfree.energy/)
[![build](https://github.com/OpenFreeEnergy/cinnabar/actions/workflows/ci.yml/badge.svg)](https://github.com/OpenFreeEnergy/cinnabar/actions/workflows/ci.yml)
[![coverage](https://codecov.io/gh/OpenFreeEnergy/cinnabar/branch/main/graph/badge.svg)](https://codecov.io/gh/OpenFreeEnergy/cinnabar/main)
[![license](https://img.shields.io/badge/License-MIT-yellow.svg)](https://opensource.org/licenses/MIT)
[![Documentation Status](https://readthedocs.org/projects/cinnabar/badge/?version=latest)](https://cinnabar.readthedocs.io/en/latest/?badge=latest)
[![pre-commit.ci status](https://results.pre-commit.ci/badge/github/OpenFreeEnergy/cinnabar/main.svg)](https://results.pre-commit.ci/latest/github/OpenFreeEnergy/cinnabar/main)
[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.15678719.svg)](https://doi.org/10.5281/zenodo.15678719)

# cinnabar (formerly Arsenic)

Issue: we _must_ report statistics consistently and we would _like_ to plot these results consistently too

Solution: The ``cinnabar`` package ensures a fair comparison of computational methods via robust and reproducible metrics implemented in the analysis functions following [standardized best practices](https://livecomsjournal.org/index.php/livecoms/article/view/v4i1e1497).
``cinnabar`` is designed with generality in mind, and can be used to analyse results from any free energy calculation software package.


## Installation

This package can be installed using `mamba`:

```shell
mamba install -c conda-forge cinnabar
```

## Getting started

To get started with ``cinnabar``, please see the [documentation](https://cinnabar.readthedocs.io/en/latest/).


### Copyright

Copyright (c) 2021, Hannah Bruce Macdonald


#### Acknowledgements

Project based on the
[Computational Molecular Science Python Cookiecutter](https://github.com/molssi/cookiecutter-cms) version 1.1.
