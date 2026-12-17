# How accurate must a proposed calculation be to justify its cost?

[Network design guide](cinnabar/NETWORK_DESIGN.md) · [Planner](cinnabar/design.py) · [Tests](cinnabar/tests/test_design.py)

## Change the forecast for one calculation

The [example network](examples/network_design.json) connects A, B, C and D in a chain. A new measurement of A–D consumes all five credits. The competing plan buys A–C and a repeat of C–D. The objective weights the variance of A–D three times as heavily as that of A–C.

```mermaid
flowchart LR
    A -->|observed| B -->|observed| C -->|observed| D
    A -. five credits .-> D
    A -. three credits .-> C
    C -. two credits .-> D
```

All inputs stay fixed except the candidate standard error on A–D. Risks and gaps below are weighted mean variances in squared energy units. The gap equals greedy risk minus the best achievable risk under the same budget.

| Forecast SD for A–D | Exact purchases | Exact risk | Greedy gap |
|---:|---|---:|---:|
| 0.12 | A–D | 0.03219 | 0.05874 |
| 0.18 | A–D | 0.04465 | 0.04629 |
| 0.24 | A–D | 0.06036 | 0.03058 |
| 0.30 | A–D | 0.07809 | 0.01285 |
| 0.36 | A–C and C–D repeat | 0.08022 | 0.01072 |
| 0.42 | A–C and C–D repeat | 0.08022 | 0.01072 |

## Repeat the forecast sweep

From this checkout’s root, use Python with NumPy. Loading the standalone planner this way skips the optional FEMap integration.

```sh
python - <<'PYTHON'
import json
from pathlib import Path
from runpy import run_path

run = run_path("cinnabar/design.py")["run"]
spec = json.loads(Path("examples/network_design.json").read_text())
for sigma in (0.12, 0.18, 0.24, 0.30, 0.36, 0.42):
    direct = next(c for c in spec["candidates"] if c["name"] == "AD")
    direct["sigma"] = sigma
    report = run(spec)
    best = report["frontier"][-1]
    print(sigma, [s["name"] for s in best["steps"]],
          best["final"], report["greedy_gap"])
PYTHON
```

## Reading the switch

The final two rows have identical exact risk because the chosen plan excludes A–D. The sweep brackets the switch without estimating an exact threshold. To narrow it, rerun with additional values inside the interval and retain both proposed plans.

The [baseline frontier](examples/network_frontier.json) also reports failure penalties for the greedy purchases. Their interpretation assumes no replacement after a failed job. A policy that can reallocate credits would require a sequential decision model.

The comparison assumes fixed candidate errors independent of each other and of the existing observations. Shared trajectories could violate this assumption. Check the origin of each uncertainty estimate before interpreting a small difference in risk.

This is a downstream example on synthetic observations. The [upstream Cinnabar project](https://github.com/OpenFreeEnergy/cinnabar) retains its own authorship and license.
