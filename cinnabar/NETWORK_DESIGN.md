# Which relative calculation should run next?

Given a connected network of measured free energy differences, choose additional calculations to reduce uncertainty in specific contrasts. A study may care more about the separation between A and D than about the average variance of all four ligands. The target weights express that preference explicitly.

## Reproduce the five-credit decision

```sh
python cinnabar/design.py examples/network_design.json
python -m pytest -q cinnabar/tests/test_design.py
```

The standalone command needs NumPy. The tests also exercise Cinnabar's unit-aware FEMap adapter, so install the upstream package and its dependencies first.

In the [example](../examples/network_design.json), three independent calculations connect A, B, C and D. The A–D contrast carries three times the weight of A–C. A budget of five credits gives the following [frontier](../examples/network_frontier.json).

| Credits used | Selected calculation | Weighted mean variance |
| ---: | --- | ---: |
| 0 | Existing network | 0.31750 |
| 2 | Repeat C–D | 0.17963 |
| 3 | B–D | 0.10262 |
| 5 | A–D | 0.04465 |

The gain-per-credit heuristic buys B–D first. It spends the remaining two credits on a C–D repeat and finishes at 0.09094. The exact search can see that the initial purchase makes A–D unaffordable. The numbers are variances in squared energy units. The per-contrast standard deviations in the JSON report are in the original energy unit.

## Connect a Cinnabar map

```python
from cinnabar import FEMap, unit
from cinnabar.design import Candidate, Contrast

m = FEMap()
u = unit.kilocalorie_per_mole
m.add_relative_calculation("A", "B", 0.7*u, 0.3*u, source="run1")
m.add_relative_calculation("B", "C", 0.1*u, 0.4*u, source="run1")
plan = m.plan_measurements(
    [Candidate("A", "C", 0.25, 4, "direct")],
    [Contrast("A", "C")],
    budget=4, source="run1", exact=True,
)
print(plan.before_sd, plan.after_sd)
```

The adapter uses the public map iterator, which skips artificial reverse entries. It excludes absolute and experimental results and converts observed errors to kcal/mol. Candidate uncertainties must be supplied in that same unit. Separate estimators computed from one simulation can share errors. Choose one source or construct the covariance explicitly through the direct interface.

## Derivation

```mermaid
flowchart TD
    A[Observed edges and covariance] --> B[Fix a reference potential]
    B --> C[Cholesky whitening and QR]
    C --> D[Covariance of relative potentials]
    D --> E[Contrast variance objective]
    E --> F[Rank-one update for each candidate]
    F --> G[Greedy plan]
    F --> H[Exact cost frontier]
    G --> I[Remove each purchase and re-evaluate]
```

Let X be the directed incidence matrix after the anchor column is removed. Whiten X by the Cholesky factor of the observation covariance. A reduced QR factorization of the whitened matrix gives covariance C equal to the inverse triangular factor times its transpose. Shifting every potential by a common constant leaves all contrasts unchanged.

A new measurement with row x and standard error s changes the covariance by a rank-one subtraction.

$$
C' = C - \frac{Cx^\top xC}{s^2+xCx^\top}.
$$

For target rows L and normalized weights w, the risk is the weighted sum of diagonal entries of the target covariance. The rank-one formula scores each prospective calculation without knowing its outcome. This is a fixed-noise design criterion. If the uncertainty estimate itself depends strongly on the unknown result, the ranking can change.

## Interpretation and constraints

- The observed network must already connect every candidate endpoint. Bridging unidentified components is a different design problem.
- The direct API accepts an observation covariance ordered like the supplied measurements. Its diagonal must match the stated variances. Future calculations are independent of past and future errors in this model.
- Parallel purchases are possible when they have distinct names. Cost is a positive integer. No item can be purchased twice in one schedule.
- Exact search checks the subset count before beginning and defaults to at most 65,536 subsets. A frontier contains strictly improving plans only. A selected plan can leave budget unspent.
- Failure penalties measure how much risk returns if a selected job fails and the rest of the schedule remains fixed. They do not model replacement jobs.

Regression tests compare incremental updates to full refits, change anchors and edge directions, exercise correlated path errors and check a map that mixes energy units.
