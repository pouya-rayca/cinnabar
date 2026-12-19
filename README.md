# Five credits to improve a free energy network

**Cinnabar research fork** · [Run the planner](#replay-the-purchase) · [Change a forecast](RESEARCH.md) · [FEMap integration](#using-an-existing-femap) · [Upstream installation](#installation)

You already have relative measurements along the path A–B–C–D. The separation between A and D matters most, but a decision also depends on A versus C. You have enough compute for one expensive direct measurement or two cheaper ones.

The tempting first choice is B–D. It buys the most uncertainty reduction per credit. It also makes the best five-credit plan impossible.

This fork adds a prospective design calculation to [Cinnabar](https://github.com/OpenFreeEnergy/cinnabar). It ranks measurements using the topology of the existing network, its reported uncertainties, the contrasts you care about and the budget available. The [example input](examples/network_design.json) contains no measured free energy values. For this fixed-noise criterion, the design can be evaluated before the outcomes are known.

## The decision in numbers

| Plan | Cost | Weighted variance after purchase | Reduction from baseline |
|---|---:|---:|---:|
| Existing network | 0 | 0.31750 | — |
| B–D followed by a repeat of C–D | 5 | 0.09094 | 0.22656 |
| A–D alone | 5 | 0.04465 | 0.27285 |

The final column is a reduction in a weighted mean of variances. If the standard errors are in kcal/mol, the numbers in that column are in squared kcal/mol. The [complete output](examples/network_frontier.json) also contains standard deviations for each target in the original energy unit.

```mermaid
flowchart LR
    A((A)) -->|"0.20"| B((B))
    B -->|"0.30"| C((C))
    C -->|"0.50"| D((D))
    A -.->|"AD · 5 credits"| D
    A -.->|"AC · 3 credits"| C
    B -.->|"BD · 3 credits"| D
    C -.->|"Repeat · 2 credits"| D
```

Solid edges are already measured and carry standard errors. Dashed edges are available purchases and carry prices. The C–D repeat is another observation of an existing contrast. It has its own forecast uncertainty and its own name.

## Replay the purchase

The [standalone planner](cinnabar/design.py) needs Python with NumPy. From the root of this checkout, run

```sh
python cinnabar/design.py examples/network_design.json > plan.json
```

Inspect the result using standard Python. The exact frontier is ordered by increasing cost, and only strict improvements survive. Its last entry is the best available risk within the supplied budget.

```python
import json
from pathlib import Path

report = json.loads(Path("plan.json").read_text())
for plan in report["frontier"]:
    purchases = [step["name"] for step in plan["steps"]]
    print(plan["cost"], purchases, round(plan["final"], 5))
print(round(report["greedy_gap"], 5))
```

```text
0 [] 0.3175
2 ['CD-repeat'] 0.17963
3 ['BD'] 0.10262
5 ['AD'] 0.04465
0.04629
```

Read each line as a fresh decision under a different budget. A line does not extend the preceding purchase. If the team has already committed the two credits for the repeat, it cannot retroactively replace that decision with B–D at a total cost of three.

```mermaid
flowchart TD
    Start["Existing network · 0.31750"] -->|"Spend 2"| CD["Repeat C–D · 0.17963"]
    Start -->|"Spend 3"| BD["Buy B–D · 0.10262"]
    Start -->|"Spend 5"| AD["Buy A–D · 0.04465"]
    BD -->|"Spend remaining 2"| Both["Greedy finish · 0.09094"]
    CD -->|"Spend remaining 3 on B–D"| Both
```

### Reconstruct the baseline with a pencil

The supplied chain has independent edge errors. The contrast A–C traverses two edges. Add their variances to obtain $0.20^2+0.30^2=0.13$. A–D traverses all three edges. Its variance is $0.13+0.50^2=0.38$.

A–D carries weight three and A–C weight one. Normalize by their sum.

$$
R_0=\frac{3(0.38)+0.13}{4}=0.3175.
$$

Now add the direct A–D observation with forecast standard error 0.18. The two independent estimates of A–D combine by precision weighting. The variance becomes

$$
V_{AD}'=\frac{0.38\cdot0.18^2}{0.38+0.18^2}\approx 0.02985.
$$

A–C also benefits. Its original path shares both of its edges with A–D, giving the two path estimates covariance 0.13. The updated A–C variance is

$$
V_{AC}'=0.13-\frac{0.13^2}{0.38+0.18^2}\approx0.08902.
$$

Take square roots and compare the results with `after_sd`. The planner reports approximately 0.17278 and 0.29836, in target order. Weight the **variances** again to reproduce 0.04465. This second reduction is easy to miss if a candidate is scored only against the contrast named on its endpoints.

## The forecast that changes the recommendation

![The optimal design switches from the direct A–D edge to A–C plus a repeat of C–D between forecast standard errors of 0.30 and 0.36.](figures/forecast-risk.svg)

Hold every other input fixed and increase the forecast uncertainty of A–D. At 0.30 the direct purchase still wins. At 0.36 the preferred plan contains A–C and a C–D repeat. Their joint risk stays at 0.08022 as the forecast for the unused direct edge deteriorates.

The [sensitivity experiment](RESEARCH.md) includes six forecasts and the code to regenerate them. The connected line shows sampled settings. It locates the switch between two tested values. A team uncertain about the direct edge should examine forecasts on both sides of that interval before committing the full budget.

### What the greedy rule optimizes

The [implementation](cinnabar/design.py) calculates every affordable candidate's current reduction in risk, divides each reduction by cost and selects the largest positive ratio. It updates the covariance before reevaluating the remaining choices. Equal ratios favor the cheaper edge, with the candidate name resolving a remaining tie.

At the first step, B–D reduces risk by about 0.21488 for three credits, or 0.07163 per credit. A–D reduces it by about 0.27285 for five, or 0.05457 per credit. The repeat available after buying B–D contributes only 0.01168 more. The first decision is locally reasonable and globally expensive.

Exact enumeration is practical here because there are four candidates. The search first removes individually unaffordable candidates and checks the power-set size of those left. With the default limit of 65,536 subsets, sixteen individually affordable candidates fit the guard and seventeen exceed it. This check occurs before pruning combinations whose combined price exceeds the budget. The heuristic remains available for larger lists.

## Inside the covariance update

For a general graph, create one signed incidence row for each observation and remove the column of an anchor node. Only differences are identified, so fixing a reference removes the common additive offset. The observed graph must already connect the nodes. An unidentified component cannot acquire a finite starting covariance through this interface.

```mermaid
flowchart TB
    X["Anchored incidence matrix"] --> D{"Correlated observations?"}
    D -->|No| S["Divide rows by standard error"]
    D -->|Yes| L["Solve with Cholesky factor"]
    S --> QR["Reduced QR factorization"]
    L --> QR
    QR --> C["Covariance of node potentials"]
    C --> T["Project onto target contrasts"]
    C --> U["Rank-one update for a candidate"]
    U --> T
    T --> G["Change in weighted variance"]
```

The planner forms the initial covariance from the inverse triangular factor of the whitened design. For a candidate with row $x$, independent standard error $s$ and current covariance $C$, the update is

$$
C'=C-\frac{(Cx^\top)(Cx^\top)^\top}{s^2+xCx^\top}.
$$

Projecting the subtracted term onto a target row explains why a measurement on one edge can help another contrast. A target with zero covariance with the candidate receives zero reduction under this model.

A supplied observation covariance must be finite, symmetric and positive definite, with a diagonal equal to the squared reported errors. Its ordering must match the observed edge list. Future errors are assumed independent of the existing errors and one another. A proposed repeat sharing the same simulation trajectory may violate that assumption. In that case the modeled gain can overstate the information the repeat will add.

## Using an existing FEMap

The [map adapter](cinnabar/femap.py) is for projects already using a unit-aware Cinnabar environment. Install this checkout with the upstream dependencies before running the example. Values passed through the map carry units. Forecast standard errors in `Candidate` use numeric kcal/mol.

```python
from cinnabar import FEMap, unit
from cinnabar.design import Candidate, Contrast

m = FEMap()
u = unit.kilocalorie_per_mole
m.add_relative_calculation("A", "B", 0.7 * u, 0.3 * u, source="run1")
m.add_relative_calculation("B", "C", 0.1 * u, 0.4 * u, source="run1")
plan = m.plan_measurements(
    [Candidate("A", "C", 0.25, 4, "direct")],
    [Contrast("A", "C")],
    budget=4,
    source="run1",
    exact=True,
)
print(plan.before_sd, plan.after_sd)
```

This is a separate three-node check. The original A–C standard deviation is 0.5. Combining that path with an independent direct measurement of standard error 0.25 gives a standard deviation of approximately 0.22361. The adapter skips experimental results, absolute measurements and artificial reverse entries. Choose the source deliberately when a map contains several estimators of the same underlying simulation.

## A review before launching calculations

1. **Check the targets.** Confirm direction, weights and units. A change to the set of scientific priorities can change the preferred purchase even when all candidate forecasts stay fixed.
2. **Check dependence.** Examine shared trajectories and common error sources. Use the direct covariance interface when the observed measurements are correlated.
3. **Check failure penalties.** The example reports the increase in risk after losing one selected greedy purchase, holding all others fixed. Losing B–D costs about 0.08870 in risk. Losing the repeat costs about 0.01168. These figures assume no replacement job.
4. **Check numerical invariance.** The [tests](cinnabar/tests/test_design.py) compare incremental updates with a full refit, change the anchor and reverse edges. Run `python -m pytest -q cinnabar/tests/test_design.py` in the integrated environment.

The [design notes](cinnabar/NETWORK_DESIGN.md) specify the public interfaces and constraints. The example is a synthetic planning exercise. Reported uncertainties do not account for model bias, convergence failures or unknown correlations beyond those explicitly supplied.

This is a downstream fork of [OpenFreeEnergy/cinnabar](https://github.com/OpenFreeEnergy/cinnabar) based on [revision fdd8a78d](https://github.com/OpenFreeEnergy/cinnabar/commit/fdd8a78d1f0a32f71f9da987ccb55ecfa51b836b). The extension was developed with AI assistance. The upstream project retains its authorship and license. Changes here have not been reviewed or endorsed by upstream maintainers.

The upstream README follows.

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
