"""Numerical reference checks for the experimental-design extension."""

import itertools
import json
from pathlib import Path
import numpy as np
import pytest
from cinnabar.design import Candidate, Contrast, NetworkDesign, Observation, run

BASE = [Observation("A", "B", 0.3), Observation("B", "C", 0.4)]
EDGES = [Candidate("A", "C", 0.5, 2, "cross"), Candidate("B", "A", 0.2, 1, "repeat")]
TARGETS = [Contrast("A", "C"), Contrast("C", "B", 2)]


def test_independent_refactorization():
    network = NetworkDesign(BASE, EDGES, TARGETS)
    for k in range(3):
        for chosen in itertools.permutations(EDGES, k):
            plan = network.evaluate([e.name for e in chosen])
            rebuilt = NetworkDesign(BASE + list(chosen), [], TARGETS)
            assert plan.final == pytest.approx(rebuilt.risk(rebuilt.initial))
            assert plan.final + sum(step.gain for step in plan.steps) == pytest.approx(plan.baseline)


def test_anchor_and_direction():
    results = []
    for anchor in "ABC":
        for observed in [BASE, [Observation(e.b, e.a, e.sigma) for e in BASE]]:
            design = NetworkDesign(observed, EDGES, TARGETS, anchor=anchor)
            results.append(design.frontier(3)[-1].final)
    assert max(results) - min(results) < 1e-12


def test_correlated_path():
    for rho in (-0.6, 0.6):
        cov = [[0.09, rho * 0.12], [rho * 0.12, 0.16]]
        design = NetworkDesign(BASE, EDGES, TARGETS, observation_covariance=cov)
        assert design.greedy(0).before_sd[0] ** 2 == pytest.approx(0.25 + 2 * rho * 0.12)


@pytest.mark.parametrize("cov", [[[0.09, 2], [2, 0.16]], [[0.09, 0], [0.1, 0.16]], [[1, 0], [0, 1]]])
def test_bad_covariance(cov):
    with pytest.raises(ValueError):
        NetworkDesign(BASE, EDGES, TARGETS, observation_covariance=cov)


def test_monotonic_frontier_and_interruption():
    d = NetworkDesign(BASE, EDGES, TARGETS)
    frontier = d.frontier(3)
    for p, q in itertools.pairwise(frontier):
        assert p.cost < q.cost and p.final > q.final
    assert min(d.failure_analysis(frontier[-1]).values()) > 0
    assert d.greedy(0).cost == 0
    with pytest.raises(ValueError):
        d.frontier(3, max_subsets=3)
    with pytest.raises(ValueError):
        d.evaluate(["cross", "cross"])


def test_disconnect():
    with pytest.raises(ValueError, match="connected"):
        NetworkDesign(BASE + [Observation("D", "E", 1)], EDGES, TARGETS)


def test_example():
    data = json.loads((Path(__file__).parents[2] / "examples" / "network_design.json").read_text())
    output = run(data)
    assert output["greedy_gap"] > 0
    assert output["frontier"][-1]["steps"][0]["name"] == "AD"


def test_femap_source_and_units():
    from cinnabar import FEMap, unit

    m = FEMap()
    kcal = unit.kilocalorie_per_mole
    kj = unit.kilojoule_per_mole
    m.add_relative_calculation("A", "B", 1 * kcal, 0.3 * kcal, source="one")
    m.add_relative_calculation("B", "C", 1 * kj, 1.6736 * kj, source="one")
    m.add_relative_calculation("A", "C", 1 * kcal, 0.01 * kcal, source="other")
    plan = m.plan_measurements(EDGES, TARGETS, 3, source="one", exact=True)
    ref = NetworkDesign(BASE, EDGES, TARGETS).frontier(3)[-1]
    assert plan.final == pytest.approx(ref.final)
    assert plan.before_sd == pytest.approx(ref.before_sd)
