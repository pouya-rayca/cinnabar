"""Plan relative free energy measurements by reduction of contrast uncertainty.

The standalone command needs NumPy only. Use FEMap.plan_measurements to
construct the observation list directly from a Cinnabar network.
"""

from __future__ import annotations

import argparse
import itertools
import json
import math
from dataclasses import asdict, dataclass
from pathlib import Path
from typing import Iterable

import numpy as np


@dataclass(frozen=True)
class Observation:
    a: str
    b: str
    sigma: float


@dataclass(frozen=True)
class Candidate(Observation):
    cost: int
    name: str


@dataclass(frozen=True)
class Contrast:
    a: str
    b: str
    weight: float = 1.0


@dataclass(frozen=True)
class Step:
    name: str
    spent: int
    gain: float
    risk: float


@dataclass(frozen=True)
class Plan:
    method: str
    baseline: float
    final: float
    cost: int
    steps: tuple[Step, ...]
    before_sd: tuple[float, ...]
    after_sd: tuple[float, ...]


def _positive(value, label):
    if isinstance(value, bool) or not math.isfinite(value) or value <= 0:
        raise ValueError(f"{label} must be finite and positive")


def _budget(value):
    if type(value) is not int or value < 0:
        raise ValueError("budget must be a nonnegative integer")


class NetworkDesign:
    """Budgeted A-optimal design on gauge-invariant linear contrasts.

    Relative errors are independent unless observation_covariance is supplied.
    Candidate errors remain independent of every previously observed error.
    All uncertainties use one energy unit. Costs are positive integer credits.
    """

    def __init__(
        self,
        observed: Iterable[Observation],
        candidates: Iterable[Candidate],
        targets: Iterable[Contrast],
        *,
        anchor: str | None = None,
        observation_covariance=None,
    ):
        self.observed = tuple(observed)
        self.candidates = tuple(sorted(candidates, key=lambda x: x.name))
        self.targets = tuple(targets)
        if not self.observed or not self.targets:
            raise ValueError("need a measured network and at least one target")
        labels = {n for edge in self.observed for n in (edge.a, edge.b)}
        if not all(isinstance(n, str) and n for n in labels):
            raise ValueError("node labels must be nonempty strings")
        self.anchor = min(labels) if anchor is None else anchor
        if self.anchor not in labels:
            raise ValueError("unknown anchor")
        self.nodes = tuple(sorted(labels - {self.anchor}))
        self.index = {n: i for i, n in enumerate(self.nodes)}
        names = [e.name for e in self.candidates]
        if len(set(names)) != len(names) or not all(isinstance(n, str) and n for n in names):
            raise ValueError("candidate IDs must be unique nonempty strings")
        for edge in self.observed + self.candidates:
            _positive(edge.sigma, "sigma")
        for candidate in self.candidates:
            if type(candidate.cost) is not int or candidate.cost <= 0:
                raise ValueError("candidate cost must be a positive integer")
        for target in self.targets:
            _positive(target.weight, "weight")
        design = np.array([self._row(e) for e in self.observed])
        sigma = np.array([e.sigma for e in self.observed])
        if observation_covariance is None:
            whitened = design / sigma[:, None]
        else:
            cov = np.asarray(observation_covariance, dtype=float)
            if (
                cov.shape != (len(sigma), len(sigma))
                or not np.isfinite(cov).all()
                or not np.allclose(cov, cov.T, rtol=1e-10, atol=1e-12)
                or not np.allclose(np.diag(cov), sigma**2, rtol=1e-8, atol=1e-12)
            ):
                raise ValueError("covariance must be symmetric with reported variances")
            try:
                whitened = np.linalg.solve(np.linalg.cholesky(cov), design)
            except np.linalg.LinAlgError as exc:
                raise ValueError("covariance must be positive definite") from exc
        if np.linalg.matrix_rank(whitened) != len(self.nodes):
            raise ValueError("observed graph must be connected")
        # QR avoids explicitly forming the normal equations for the initial fit.
        _, upper = np.linalg.qr(whitened, mode="reduced")
        inverse = np.linalg.solve(upper, np.eye(len(self.nodes)))
        self.initial = inverse @ inverse.T
        self.L = np.array([self._row(t) for t in self.targets])
        weights = np.array([t.weight for t in self.targets], dtype=float)
        self.weights = weights / weights.sum()
        self.rows = {e.name: self._row(e) for e in self.candidates}
        self.lookup = {e.name: e for e in self.candidates}

    def _row(self, edge):
        vec = np.zeros(len(self.nodes))
        if edge.a == edge.b:
            raise ValueError("self contrasts have no information")
        for label, sign in ((edge.a, -1.0), (edge.b, 1.0)):
            if label == self.anchor:
                continue
            if label not in self.index:
                raise ValueError(f"unobserved node {label}")
            vec[self.index[label]] = sign
        return vec

    def variances(self, cov):
        values = np.einsum("ij,ij->i", self.L @ cov, self.L)
        if np.any(values < -1e-9) or not np.isfinite(values).all():
            raise ArithmeticError("unstable covariance update")
        return np.maximum(values, 0)

    def risk(self, cov):
        return float(self.weights @ self.variances(cov))

    def _update(self, cov, candidate):
        x = self.rows[candidate.name]
        v = cov @ x
        denominator = candidate.sigma**2 + x @ v
        if denominator <= 0:
            raise ArithmeticError("invalid innovation variance")
        gain = self.weights @ (self.L @ v) ** 2 / denominator
        updated = cov - np.outer(v, v) / denominator
        return float(gain), (updated + updated.T) / 2

    def evaluate(self, names, method="fixed"):
        """Replay a proposed schedule and expose every marginal improvement."""
        seen = set()
        cost = 0
        cov = self.initial
        steps = []
        for name in names:
            if name in seen or name not in self.lookup:
                raise ValueError(f"duplicate or unknown candidate {name}")
            seen.add(name)
            edge = self.lookup[name]
            gain, cov = self._update(cov, edge)
            cost += edge.cost
            steps.append(Step(name, cost, gain, self.risk(cov)))
        return Plan(
            method,
            self.risk(self.initial),
            self.risk(cov),
            cost,
            tuple(steps),
            tuple(np.sqrt(self.variances(self.initial)).tolist()),
            tuple(np.sqrt(self.variances(cov)).tolist()),
        )

    def greedy(self, budget):
        """Recompute all affordable marginal gains after each purchase."""
        _budget(budget)
        cov = self.initial
        selected = []
        left = budget
        while True:
            choices = []
            for e in self.candidates:
                if e.cost > left or e.name in selected:
                    continue
                gain, _ = self._update(cov, e)
                if gain > 0:
                    choices.append((-gain / e.cost, e.cost, e.name))
            if not choices:
                break
            _, cost, name = min(choices)
            _, cov = self._update(cov, self.lookup[name])
            selected.append(name)
            left -= cost
        return self.evaluate(selected, "greedy")

    def frontier(self, budget, max_subsets=65536):
        """Enumerate feasible subsets and retain only strict improvements.

        The cap bounds total subsets before pruning, so a caller never enters
        an unbounded combinatorial search by accident. All ties are stable.
        """
        _budget(budget)
        feasible = [e for e in self.candidates if e.cost <= budget]
        if 2 ** len(feasible) > max_subsets:
            raise ValueError("subset budget exceeded, use greedy or narrow the candidate set")
        best = {}
        for size in range(len(feasible) + 1):
            for group in itertools.combinations(feasible, size):
                cost = sum(e.cost for e in group)
                if cost > budget:
                    continue
                names = tuple(e.name for e in group)
                cov = self.initial
                for e in group:
                    _, cov = self._update(cov, e)
                point = (self.risk(cov), names)
                if cost not in best or point < best[cost]:
                    best[cost] = point
        frontier = []
        for cost, (risk, names) in sorted(best.items()):
            if not frontier or risk < frontier[-1].final:
                frontier.append(self.evaluate(names, "exact"))
        return tuple(frontier)

    def failure_analysis(self, plan):
        """Leave out each selected simulation and recompute the remaining risk."""
        names = [s.name for s in plan.steps]
        full = self.evaluate(names)
        losses = {}
        for name in names:
            reduced = self.evaluate(n for n in names if n != name)
            losses[name] = reduced.final - full.final
        return losses


def run(data):
    network = NetworkDesign(
        [Observation(**e) for e in data["observed"]],
        [Candidate(**e) for e in data["candidates"]],
        [Contrast(**t) for t in data["targets"]],
        anchor=data.get("anchor"),
        observation_covariance=data.get("covariance"),
    )
    plan = network.greedy(data["budget"])
    result = {"greedy": asdict(plan), "failure_penalties": network.failure_analysis(plan)}
    if data.get("exact", False):
        frontier = network.frontier(data["budget"])
        result["frontier"] = [asdict(p) for p in frontier]
        result["greedy_gap"] = plan.final - frontier[-1].final
    return result


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("input", type=Path)
    args = cli.parse_args()
    print(json.dumps(run(json.loads(args.input.read_text())), indent=2, allow_nan=False))
