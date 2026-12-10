"""Heuristics for the wind-farm quota Steiner tree problem, run through AMPL.

Two methods, ported from the team's earlier work:

  savings  The savings heuristic from the "Clark-Wright Savings Hueristic" notebooks:
           greedy cost-per-GWh build and knapsack starts, a local search over the turbine
           set (drop, add, swap, 2->1, 1->2), then junction insertion.
  vns      Variable neighbourhood search from Provided Materials/vns.py: the same building
           blocks plus random "shakes" that escape local optima.

How AMPL is used (same model and data as start_here.ipynb):
  1. AMPL reads models/quota_steiner.mod and datasets/<case>/<case>.dat; the heuristic
     takes its data from AMPL.
  2. The heuristic designs a network (turbines, junctions, cables).
  3. The design is written back into quota_steiner.mod: z and x are fixed to the design,
     the flow variables get a matching start, and Gurobi solves the fixed model. The
     result then goes through export_and_validate, the same checker the base model uses.
     It writes results/<case>_<method>_nodes.csv, _edges.csv and _summary.json, which
     scripts/visualize_solution.py reads.
     With --gurobi-time T the design is NOT fixed: it is given to Gurobi as a MIP start
     and Gurobi improves it for T seconds, so the summary has a real bound and gap.

Usage (from the repository root):
    .venv/bin/python scripts/heuristics.py regionA                       # both methods
    .venv/bin/python scripts/heuristics.py regionA --method vns --time 30 --seeds 1 2 3
    .venv/bin/python scripts/heuristics.py regionB --method savings
    .venv/bin/python scripts/heuristics.py regionB --method vns --gurobi-time 600

Then draw a result (also done automatically unless --no-plot):
    .venv/bin/python scripts/visualize_solution.py regionA --tag regionA_vns
"""
from __future__ import annotations

import argparse
import json
import time
from collections import deque
from dataclasses import dataclass
from itertools import combinations
from pathlib import Path

import numpy as np
from amplpy import AMPL
from scipy.optimize import Bounds, LinearConstraint, milp
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import dijkstra, minimum_spanning_tree

from project_helpers import export_and_validate

BASE = Path(__file__).resolve().parent.parent          # repository root
MODEL = BASE / "models" / "quota_steiner.mod"
RESULTS = BASE / "results"
REFERENCE = {                                          # earlier results to compare with
    "regionA": BASE / "results" / "final" / "baseline" / "regionA_summary.json",
    "regionB": BASE / "results" / "final" / "baseline" / "regionB_heuristic_summary.json",
    "tiny": BASE / "results" / "final" / "baseline" / "tiny_summary.json",
}


# The problem data, read from AMPL. Vertices are stored by position (0 to n-1) so the
# algorithms can index numpy arrays; `ids` maps each position back to the AMPL vertex id.
@dataclass
class Instance:
    """One problem instance: the model's sets and parameters as numpy arrays."""

    case: str
    ids: list[int]          # AMPL vertex id of each position 0..n-1
    C: np.ndarray           # cable cost matrix, inf where there is no cable, 0 on the diagonal
    F: list[int]            # substations (positions)
    P: list[int]            # turbine sites (positions)
    r: int                  # root substation (position)
    w: np.ndarray           # vertex cost
    q: np.ndarray           # energy (0 for non-turbines)
    Q: float                # quota

    @property
    def n(self):
        return len(self.ids)


def load_ampl(case: str) -> AMPL:
    """Start AMPL with the base model and the case's data, as start_here.ipynb does."""
    ampl = AMPL()
    ampl.read(str(MODEL))
    ampl.read_data(str(BASE / "datasets" / case / f"{case}.dat"))
    return ampl


def instance_from_ampl(ampl: AMPL, case: str) -> Instance:
    """Copy V, E/c, F, P, r, w, q and Q out of AMPL into an Instance."""
    ids = [int(v) for v in ampl.get_set("V").get_values().to_list()]
    pos = {v: i for i, v in enumerate(ids)}
    n = len(ids)
    C = np.full((n, n), np.inf)
    edges = np.array(ampl.get_parameter("c").get_values().to_list(), dtype=float)
    if len(edges):
        u = np.array([pos[int(a)] for a in edges[:, 0]])
        v = np.array([pos[int(b)] for b in edges[:, 1]])
        C[u, v] = C[v, u] = edges[:, 2]
    np.fill_diagonal(C, 0.0)
    w, q = np.zeros(n), np.zeros(n)
    for v, val in ampl.get_parameter("w").get_values().to_list():
        w[pos[int(v)]] = val
    for v, val in ampl.get_parameter("q").get_values().to_list():
        q[pos[int(v)]] = val
    F = [pos[int(v)] for v in ampl.get_set("F").get_values().to_list()]
    P = [pos[int(v)] for v in ampl.get_set("P").get_values().to_list()]
    return Instance(case, ids, C, F, P, pos[int(ampl.get_parameter("r").value())],
                    w, q, float(ampl.get_parameter("Q").value()))


# Method 1: the savings heuristic, ported from the Clark-Wright Savings notebooks.
# It builds starting turbine sets (a greedy build and three knapsack starts), improves each
# with a local search over the turbine set, keeps the cheapest, and then adds junctions.
# Cable routes follow shortest paths in the cable graph (Dijkstra).
class Savings:
    """Positions are 0-based; turbines are referred to by position."""

    def __init__(self, inst: Instance, log=print):
        self.inst, self.log = inst, log
        n = inst.n
        cost = np.where(np.isfinite(inst.C), np.maximum(inst.C, 1e-9), 0.0)  # 0 = no edge for scipy
        np.fill_diagonal(cost, 0.0)
        self.graph = csr_matrix(cost)
        self.turbines = list(inst.P)
        self.row = {t: k for k, t in enumerate(self.turbines)}
        self.dist, self.pred = dijkstra(self.graph, directed=True, indices=self.turbines,
                                        return_predecessors=True)
        self.to_sub = self.dist[:, inst.F].min(axis=1)
        self.is_sub = np.zeros(n, bool)
        self.is_sub[inst.F] = True
        self.w, self.q, self.Q = inst.w, inst.q, inst.Q

    # Greedy build: keep adding the turbine with the lowest (turbine cost + cable to the
    # tree built so far) per GWh still needed, until the quota is met.
    def greedy(self):
        """Return the turbine set the greedy build ends with."""
        in_tree = self.is_sub.copy()
        q, w, Q = self.q, self.w, self.Q
        while q[in_tree].sum() < Q - 1e-9:
            missing = Q - q[in_tree].sum()
            tree_nodes = np.flatnonzero(in_tree)
            best = None
            for t in self.turbines:
                if in_tree[t]:
                    continue
                k = self.row[t]
                j = tree_nodes[np.argmin(self.dist[k, tree_nodes])]
                score = (w[t] + self.dist[k, j]) / min(q[t], missing)
                if best is None or score < best[0]:
                    best = (score, t, j)
            _, t, j = best
            v = j
            while v != t:                              # add the cable path from the tree to t
                in_tree[v] = True
                v = int(self.pred[self.row[t], v])
            in_tree[t] = True
        return {t for t in self.turbines if in_tree[t]}

    # Knapsack start: the cheapest turbine set that meets the quota when each turbine is
    # charged its own cost plus beta times its stand-alone cable to a substation.
    def knapsack(self, beta):
        """Solve the knapsack with scipy's MILP solver and return the turbine set."""
        charge = np.array([self.w[t] + beta * self.to_sub[k] for k, t in enumerate(self.turbines)])
        energy = np.array([self.q[t] for t in self.turbines])[None, :]
        res = milp(charge, constraints=LinearConstraint(energy, lb=self.Q),
                   integrality=np.ones(len(self.turbines)), bounds=Bounds(0, 1))
        return {self.turbines[k] for k in np.flatnonzero(res.x > 0.5)}

    # Pricing a turbine set: the cost of a good tree connecting it to the substations.
    def _mst_prune(self, nodes, needed):
        """MST on `nodes`, then repeatedly drop dead ends that are not needed."""
        nodes = np.array(sorted(nodes))
        while True:
            mst = minimum_spanning_tree(self.graph[nodes][:, nodes]).tocoo()
            nb = {int(v): set() for v in nodes}
            for a, b in zip(mst.row, mst.col):
                nb[int(nodes[a])].add(int(nodes[b]))
                nb[int(nodes[b])].add(int(nodes[a]))
            dead = [v for v in nb if len(nb[v]) <= 1 and not needed[v]]
            while dead:
                v = dead.pop()
                if v not in nb:
                    continue
                for u in nb[v]:
                    nb[u].discard(v)
                    if len(nb[u]) <= 1 and not needed[u]:
                        dead.append(u)
                del nb[v]
            kept = np.array(sorted(nb))
            if len(kept) == len(nodes):
                break
            nodes = kept
        cables = sorted({(min(a, b), max(a, b)) for a in nb for b in nb[a]})
        cable_cost = sum(0.0 if (self.is_sub[a] and self.is_sub[b]) else float(self.graph[a, b])
                         for a, b in cables)
        return cable_cost + float(self.w[nodes].sum()), [int(v) for v in nodes], cables

    def build_tree(self, S):
        """Grow a tree from the substations along shortest paths, then MST + prune."""
        tree = self.is_sub.copy()
        remaining = list(S)
        while remaining:
            tree_nodes = np.flatnonzero(tree)
            t = min(remaining, key=lambda t: self.dist[self.row[t], tree_nodes].min())
            v = tree_nodes[np.argmin(self.dist[self.row[t], tree_nodes])]
            while v != t:
                tree[v] = True
                v = int(self.pred[self.row[t], v])
            tree[t] = True
            remaining.remove(t)
        needed = self.is_sub.copy()
        needed[list(S)] = True
        return self._mst_prune(np.flatnonzero(tree), needed)

    def price(self, S):
        """Total cost of turbine set S (turbines + cables, no junctions added)."""
        return self.build_tree(S)[0]

    # Local search: the five kinds of move, and the search that applies them.
    def move_groups(self, S):
        """The five kinds of move from set S, smallest group first. Each group is a
        generator, so its sets are only built if the search reaches it."""
        S = set(S)
        inside, outside = sorted(S), [t for t in self.turbines if t not in S]

        def drops():
            for t in inside:
                yield S - {t}, f"drop {self.inst.ids[t]}"

        def adds():
            for u in outside:
                yield S | {u}, f"add {self.inst.ids[u]}"

        def swaps():
            for t in inside:
                for u in outside:
                    yield (S - {t}) | {u}, f"swap {self.inst.ids[t]} -> {self.inst.ids[u]}"

        def two_for_one():
            for a, b in combinations(inside, 2):
                for u in outside:
                    yield (S - {a, b}) | {u}, (f"replace {self.inst.ids[a]}+{self.inst.ids[b]} "
                                               f"-> {self.inst.ids[u]}")

        def one_for_two():
            for t in inside:
                for a, b in combinations(outside, 2):
                    yield (S - {t}) | {a, b}, (f"replace {self.inst.ids[t]} -> "
                                               f"{self.inst.ids[a]}+{self.inst.ids[b]}")

        return [drops, adds, swaps, two_for_one, one_for_two]

    def search(self, start, mode="vnd", time_limit=120.0):
        """mode 'best': each round prices every neighbour and takes the cheapest (the
        Region A notebook's swap_search). mode 'vnd': move groups smallest first, take the
        best move of the first group that improves, restart from drops (Region B's
        fast_search). Both stop when no move improves, or at the time limit."""
        t0 = time.perf_counter()
        current, cost = set(start), self.price(start)
        moves, stopped_by_time = 0, False
        while True:
            if time.perf_counter() - t0 > time_limit:
                stopped_by_time = True
                break
            groups = self.move_groups(current)
            if mode == "best":
                groups = [lambda gs=groups: (m for g in gs for m in g())]
            made = False
            for group in groups:
                best = None
                for S2, desc in group():
                    if time.perf_counter() - t0 > time_limit:
                        stopped_by_time = True
                        break
                    if sum(self.q[t] for t in S2) < self.Q:
                        continue
                    c2 = self.price(S2)
                    if c2 < cost - 1e-9 and (best is None or c2 < best[0]):
                        best = (c2, S2, desc)
                if best is not None:
                    cost, current = best[0], set(best[1])
                    moves += 1
                    made = True
                    self.log(f"      [{time.perf_counter() - t0:6.1f}s] move {moves}: "
                             f"{best[2]:<28} -> {cost:.4f} ({len(current)} turbines)")
                    break
                if stopped_by_time:
                    break
            if not made or stopped_by_time:
                break
        why = "time limit" if stopped_by_time else "no move improves (local optimum)"
        self.log(f"      moves made: {moves}; stopped: {why}")
        return current, cost, moves, why

    # Junctions: branching vertices with no turbine, added when they shorten the cables.
    def insert_junctions(self, S, K=200):
        """From build_tree(S), keep adding the vertex (among the K closest to the tree)
        that lowers the cost most."""
        needed = self.is_sub.copy()
        needed[list(S)] = True
        total, nodes, cables = self.build_tree(S)
        added = 0
        while True:
            near = self.graph[nodes].toarray()
            near[near == 0] = np.inf
            nearest = near.min(axis=0)
            nearest[nodes] = np.inf
            order = np.argsort(nearest)[:K]
            best = None
            for x in order[np.isfinite(nearest[order])]:
                res = self._mst_prune(nodes + [int(x)], needed)
                if res[0] < total - 1e-9 and (best is None or res[0] < best[0][0]):
                    best = (res, int(x))
            if best is None:
                break
            (total, nodes, cables), x = best
            added += 1
            self.log(f"      add junction {self.inst.ids[x]} -> {total:.4f}")
        return total, nodes, cables

    # The whole method: all starts, local search on each, junctions on the best.
    def run(self, search="auto", time_limit=120.0, betas=(0.0, 0.5, 1.0), K=200):
        """Run the full savings method and return the best design found."""
        mode = search if search != "auto" else ("best" if len(self.turbines) <= 30 else "vnd")
        t0 = time.perf_counter()
        starts = {"greedy": self.greedy()}
        for b in betas:
            starts[f"knapsack beta={b}"] = self.knapsack(b)
        runs, seen = [], {}
        for name, S in starts.items():
            key = frozenset(S)
            if key in seen:
                self.log(f"    start {name}: same set as {seen[key]}, skipped")
                continue
            seen[key] = name
            self.log(f"    start {name}: {len(S)} turbines, cost {self.price(S):.4f} "
                     f"(local search: {mode})")
            final, cost, moves, why = self.search(S, mode, time_limit)
            runs.append(dict(start=name, start_cost=self.price(S), cost=cost, moves=moves,
                             stopped=why, turbines=final))
        best = min(runs, key=lambda r: r["cost"])
        self.log(f"    best start: {best['start']} -> {best['cost']:.4f}; adding junctions")
        total, nodes, cables = self.insert_junctions(best["turbines"], K)
        for r in runs:
            r["turbines"] = sorted(self.inst.ids[t] for t in r["turbines"])
        return dict(cost=total, vertices=nodes, cables=cables, seconds=time.perf_counter() - t0,
                    details=dict(search=mode, starts=runs, best_start=best["start"],
                                 cost_before_junctions=best["cost"]))


# Method 2: variable neighbourhood search, ported from Provided Materials/vns.py.
# A design is described by its turbine set; the cables are the minimum spanning tree over
# those turbines and one "grid" vertex standing for all substations. After a greedy build
# and local search, the search repeatedly swaps k random turbines ("shake"), searches
# again, and keeps the result if it is cheaper.
def prim(cost, want_edges=False):
    """Prim's algorithm on a small square cost matrix (overwritten)."""
    k = len(cost)
    reach = cost[0].copy()
    source = np.zeros(k, dtype=int)
    cost[:, 0] = np.inf
    reach[0] = np.inf
    total, edges = 0.0, []
    for _ in range(k - 1):
        j = int(reach.argmin())
        total += float(reach[j])
        if want_edges:
            edges.append((int(source[j]), j))
        cost[:, j] = np.inf
        reach[j] = np.inf
        if want_edges:
            source[cost[j] < reach] = j
        np.minimum(reach, cost[j], out=reach)
    return total, edges


class VNS:
    """Variable neighbourhood search over the turbine set (see the comment above)."""

    def __init__(self, inst: Instance, junction_candidates=200, log=print):
        self.inst, self.log = inst, log
        n = inst.n
        self.w, self.q, self.Q = inst.w, inst.q, inst.Q
        self.energy_of = self.q.tolist()
        self.turbines = list(inst.P)
        self.substations = list(inst.F)
        fixed = set(self.turbines) | set(self.substations)
        self.junctions = np.array([v for v in range(n) if v not in fixed])
        self.K = junction_candidates
        # The substations are linked for free, so for cabling they act as one "grid" vertex.
        self.grid = n
        self.nearest_substation = np.array(self.substations)[inst.C[self.substations].argmin(axis=0)]
        D = np.zeros((n + 1, n + 1))
        D[:n, :n] = inst.C
        D[n, :n] = D[:n, n] = inst.C[self.substations].min(axis=0)
        self.D = D
        self.evaluations = 0
        self._cost_cache, self._polish_cache = {}, {}

    def energy(self, S):
        """Energy of turbine set S in GWh."""
        return sum(self.energy_of[t] for t in S)

    def cost(self, S):
        """Turbine costs + MST over the grid and S. The fast price used inside the
        search; results are cached."""
        key = frozenset(S)
        value = self._cost_cache.get(key)
        if value is None:
            nodes = [self.grid, *key]
            value = float(self.w[list(key)].sum()) + prim(self.D[np.ix_(nodes, nodes)])[0]
            self._cost_cache[key] = value
            self.evaluations += 1
        return value

    def cable_cost(self, nodes):
        """Cost of the MST over the given vertices."""
        return prim(self.D[np.ix_(nodes, nodes)])[0]

    def greedy_fill(self, S=(), banned=()):
        """Add turbines to S, cheapest per GWh first, until the quota is met. Turbines in
        `banned` are skipped unless the quota cannot be met without them."""
        S, banned = set(S), set(banned)
        energy = self.energy(S)
        while energy < self.Q:
            candidates = [t for t in self.turbines if t not in S and t not in banned]
            if not candidates:
                banned = set()
                continue
            built = [self.grid, *S]
            cable = self.D[np.ix_(candidates, built)].min(axis=1)
            useful = np.minimum(self.q[candidates], self.Q - energy)
            best = candidates[int(((self.w[candidates] + cable) / useful).argmin())]
            S.add(best)
            energy += self.energy_of[best]
        return S

    def moves(self, S):
        """The five kinds of move from set S, simplest first."""
        inside, outside = sorted(S), [t for t in self.turbines if t not in S]

        def drop():
            for t in inside:
                yield S - {t}

        def add():
            for u in outside:
                yield S | {u}

        def swap():
            for t in inside:
                for u in outside:
                    yield (S - {t}) | {u}

        def two_for_one():
            for a, b in combinations(inside, 2):
                for u in outside:
                    yield (S - {a, b}) | {u}

        def one_for_two():
            for t in inside:
                for a, b in combinations(outside, 2):
                    yield (S - {t}) | {a, b}

        return [drop, add, swap, two_for_one, one_for_two]

    def descend(self, S, deadline, kinds=5):
        """Local search: take the best move of the simplest kind that improves, then start
        again from the simplest kind. Stop when no kind improves or at the deadline."""
        S = set(S)
        current = self.cost(S)
        improved = True
        while improved and time.perf_counter() < deadline:
            improved = False
            for kind in self.moves(S)[:kinds]:
                best = None
                for S2 in kind():
                    if self.energy(S2) < self.Q:
                        continue
                    value = self.cost(S2)
                    if value < current - 1e-9 and (best is None or value < best[0]):
                        best = (value, S2)
                    if time.perf_counter() > deadline:
                        break
                if best is not None:
                    current, S = best[0], set(best[1])
                    improved = True
                    break
        return S

    def add_junctions(self, S):
        """Add the junction that shortens the cables most (among the K closest to the
        tree) until none helps, then remove junctions that stopped helping.
        Returns (total cost, tree vertices). Results are cached."""
        key = frozenset(S)
        if key in self._polish_cache:
            return self._polish_cache[key]
        terminals = [self.grid, *sorted(S)]
        nodes = list(terminals)
        cable = self.cable_cost(nodes)
        while True:
            distance = self.D[np.ix_(nodes, self.junctions)].min(axis=0)
            distance[np.isin(self.junctions, nodes)] = np.inf
            best = None
            for x in self.junctions[np.argsort(distance)[:self.K]]:
                value = self.cable_cost(nodes + [int(x)])
                if value < cable - 1e-9 and (best is None or value < best[0]):
                    best = (value, int(x))
            if best is None:
                break
            cable = best[0]
            nodes.append(best[1])
        removed_one = True
        while removed_one:
            removed_one = False
            for x in nodes[len(terminals):]:
                without = [v for v in nodes if v != x]
                value = self.cable_cost(without)
                if value <= cable + 1e-12:
                    nodes, cable, removed_one = without, value, True
        result = (float(self.w[sorted(S)].sum()) + cable, nodes)
        self._polish_cache[key] = result
        return result

    def shake(self, S, k, rng):
        """Swap k random built turbines for k random unbuilt ones, then refill to the
        quota if needed (avoiding the turbines just removed)."""
        outside = [t for t in self.turbines if t not in S]
        k = min(k, len(S), len(outside))
        removed = rng.choice(sorted(S), size=k, replace=False).tolist()
        added = rng.choice(outside, size=k, replace=False).tolist()
        return self.greedy_fill((S - set(removed)) | set(added), banned=removed)

    def vns(self, time_limit, seed, k_max=6, inner_kinds=5):
        """One VNS run: shake k turbines, search, add junctions; keep the result if
        cheaper and go back to k = 1, else try k + 1. Stops at the time limit."""
        rng = np.random.default_rng(seed)
        start = time.perf_counter()
        deadline = start + time_limit
        elapsed = lambda: time.perf_counter() - start
        S = self.descend(self.greedy_fill(), deadline, kinds=5)
        best_cost, best_nodes = self.add_junctions(S)
        best_S, start_cost = S, best_cost
        history = [(round(elapsed(), 2), best_cost)]
        self.log(f"      [{elapsed():6.1f}s] start (greedy + local search + junctions): {best_cost:.4f}")
        k, rounds = 1, 0
        while time.perf_counter() < deadline:
            rounds += 1
            S = self.shake(best_S, k, rng)
            S = self.descend(S, deadline, kinds=inner_kinds)
            cost, nodes = self.add_junctions(S)
            if cost < best_cost - 1e-9:
                best_cost, best_nodes, best_S = cost, nodes, S
                history.append((round(elapsed(), 2), best_cost))
                self.log(f"      [{elapsed():6.1f}s] round {rounds}, shake k={k}: {best_cost:.4f} "
                         f"({len(S)} turbines)")
                k = 1
            else:
                k = k + 1 if k < k_max else 1
        return dict(seed=seed, cost=best_cost, turbines=best_S, nodes=best_nodes,
                    start_cost=start_cost, seconds=elapsed(), time_to_best=history[-1][0],
                    rounds=rounds, evaluations=self.evaluations, history=history)

    def network(self, nodes):
        """Vertices and cables in the original graph (grid -> nearest substation,
        substations joined by their free links)."""
        _, tree = prim(self.D[np.ix_(nodes, nodes)], want_edges=True)
        cables = []
        for i, j in tree:
            a, b = nodes[i], nodes[j]
            if a == self.grid:
                a = int(self.nearest_substation[b])
            if b == self.grid:
                b = int(self.nearest_substation[a])
            cables.append((min(a, b), max(a, b)))
        first = self.substations[0]
        cables += [(min(first, f), max(first, f)) for f in self.substations[1:]]
        vertices = sorted(set(self.substations) | {v for v in nodes if v != self.grid})
        return vertices, sorted(set(cables))


def run_vns(inst, time_limit, seeds, k_max=6, inner_kinds=5, junction_candidates=200, log=print):
    """Run VNS once per seed and return the cheapest design over all seeds."""
    t0 = time.perf_counter()
    runs, best = [], None
    for seed in seeds:
        log(f"    seed {seed}")
        farm = VNS(inst, junction_candidates, log)            # fresh caches for every seed
        run = farm.vns(time_limit, seed, k_max, inner_kinds)
        vertices, cables = farm.network(run["nodes"])
        run_row = dict(seed=seed, start_cost=run["start_cost"], cost=run["cost"],
                       time_to_best=run["time_to_best"], rounds=run["rounds"],
                       evaluations=run["evaluations"], n_turbines=len(run["turbines"]))
        runs.append(run_row)
        if best is None or run["cost"] < best[0] - 1e-9:
            best = (run["cost"], vertices, cables, seed)
    costs = [r["cost"] for r in runs]
    log(f"    over {len(runs)} seeds: best {min(costs):.4f}, mean {np.mean(costs):.4f}, "
        f"worst {max(costs):.4f}")
    return dict(cost=best[0], vertices=best[1], cables=best[2], seconds=time.perf_counter() - t0,
                details=dict(best_seed=best[3], time_limit_per_seed=time_limit, k_max=k_max,
                             runs=runs))


# Checking a design in the AMPL model. The design is written into quota_steiner.mod,
# Gurobi solves it, and export_and_validate (the base model's checker) writes the files
# that visualize_solution.py reads.
def tree_flows(inst, vertices, cables):
    """Flows matching the model's connectivity constraints: from the root outwards, each
    cable carries one unit per selected vertex beyond it. Returns {(parent, child): flow}."""
    nb = {v: [] for v in vertices}
    for a, b in cables:
        nb[a].append(b)
        nb[b].append(a)
    parent, order, seen = {}, [], {inst.r}
    queue = deque([inst.r])
    while queue:
        v = queue.popleft()
        order.append(v)
        for u in nb[v]:
            if u not in seen:
                seen.add(u)
                parent[u] = v
                queue.append(u)
    if len(seen) != len(vertices):
        raise ValueError("heuristic design is not connected")
    size = {v: 1 for v in vertices}
    for v in reversed(order):
        if v in parent:
            size[parent[v]] += size[v]
    return {(parent[v], v): size[v] for v in parent}


def check_in_ampl(ampl, inst, design, tag, gurobi_time=None, extra_options="", log=print,
                  outdir=RESULTS, objective_name="Investment", cost_weight=1.0, impact_weight=0.0):
    """Put the design into the AMPL model, solve with Gurobi, validate and export.

    Works with quota_steiner.mod (the defaults) and with quota_steiner_landscape.mod
    (objective_name="Weighted" and the weights alpha, 1 - alpha). It can be called again
    in the same AMPL session for another design, e.g. the next alpha of a sweep."""
    ids = inst.ids
    vertices, cables = design["vertices"], design["cables"]
    flows = tree_flows(inst, vertices, cables)
    declared = {name for name, _ in ampl.get_sets()}
    if "HEUR_V" not in declared:                       # first check in this AMPL session
        ampl.eval("set HEUR_V within V; set HEUR_E within V cross V; param HEUR_FLOW {HEUR_E};")
    else:                                              # clear the previous design
        ampl.eval("reset data HEUR_FLOW, HEUR_E, HEUR_V;")
    ampl.eval("unfix z; unfix x;")                     # in case an earlier check fixed them
    ampl.set["HEUR_V"] = [ids[v] for v in vertices]
    ampl.set["HEUR_E"] = [(ids[p], ids[c]) for p, c in flows]
    ampl.param["HEUR_FLOW"] = {(ids[p], ids[c]): f for (p, c), f in flows.items()}
    missing = ampl.get_value("card({(a,b) in HEUR_E: (a,b) not in E and (b,a) not in E})")
    if missing:
        raise ValueError(f"{int(missing)} heuristic cables are not edges of the model")
    # Start values for every variable: the design itself plus its flows.
    ampl.eval("""
        let {v in V} z[v] := if v in HEUR_V then 1 else 0;
        let {(u,v) in E} x[u,v] := if (u,v) in HEUR_E or (v,u) in HEUR_E then 1 else 0;
        let {(u,v) in E} forward[u,v] := if (u,v) in HEUR_E then HEUR_FLOW[u,v] else 0;
        let {(u,v) in E} reverse[u,v] := if (v,u) in HEUR_E then HEUR_FLOW[v,u] else 0;
    """)
    options = ["mip:bestbound=1", "mipgap=0.0001"]
    log_file = None
    if gurobi_time is None:
        # Check only: the design is fixed, so the solve is quick and its log is not shown.
        ampl.eval("fix z; fix x;")
        options.append("timelim=300")
        ampl.option["solver_msg"] = 0
    else:
        # Improve from the design. Gurobi's log is printed live and saved, to show where
        # the time goes (presolve, root relaxation or branching).
        log_file = outdir / f"{tag}_gurobi.log"
        log_file.unlink(missing_ok=True)
        options += ["mip:start=1", f"timelim={gurobi_time}", "outlev=1", f"logfile={log_file}"]
        options += extra_options.split()
        ampl.option["solver_msg"] = 1
    ampl.option["solver"] = "gurobi"
    ampl.option["gurobi_options"] = " ".join(options)
    t0 = time.perf_counter()
    ampl.solve()
    solve_seconds = time.perf_counter() - t0
    solver_seconds = float(ampl.get_value("_solve_elapsed_time"))
    log(f"    AMPL/Gurobi: {ampl.get_value('solve_result')} in {solve_seconds:.1f} s, "
        f"of which Gurobi {solver_seconds:.1f} s "
        f"({ampl.get_value('solve_message').splitlines()[0]})")
    if log_file is not None:
        log(f"    Gurobi log saved to {log_file.relative_to(BASE)}")
    report = export_and_validate(ampl, outdir, tag, objective_name, cost_weight, impact_weight)
    if gurobi_time is None:
        # The fixed model's bound only describes the fixed design, not the problem.
        report["status"] = "heuristic (design fixed and checked in AMPL)"
        report["best_bound"] = None
        report["relative_gap"] = None
    report["ampl_solve_seconds"] = solve_seconds
    report["gurobi_seconds"] = solver_seconds
    report["gurobi_log"] = str(log_file.relative_to(BASE)) if log_file else None
    report["solver_options"] = ampl.option["gurobi_options"]
    return report


# Certified lower bound in milliseconds. Root the tree at r: every selected vertex other
# than r has its own parent edge, which costs at least the cheapest cable touching it.
# Turbines: pay w_t + m_t each, and the cheapest set meeting the quota is a 0-1 knapsack.
# Substations are forced in (z = 1), so their w and (except r) their cheapest cable are a
# constant added on top. Junctions and all other edges cost >= 0 and are dropped.
# Works on any Instance with nonnegative prices, including blended(...) landscape ones.
def knapsack_lower_bound(inst, include_substations=True):
    """Valid lower bound on the optimal cost; returns (bound, details)."""
    C = inst.C.copy()
    np.fill_diagonal(C, np.inf)
    m = C.min(axis=1)                                   # cheapest cable touching each vertex
    P = np.asarray(inst.P)
    res = milp(inst.w[P] + m[P],
               constraints=LinearConstraint(inst.q[P][None, :], lb=inst.Q),
               integrality=np.ones(len(P)), bounds=Bounds(0, 1),
               options={"mip_rel_gap": 0})
    assert res.status == 0, res.message                 # only an optimal knapsack value is a valid LB
    chosen = P[np.round(res.x).astype(bool)]
    fixed = 0.0
    if include_substations:
        fixed = float(inst.w[inst.F].sum() + sum(m[f] for f in inst.F if f != inst.r))
    return float(res.fun) + fixed, {
        "knapsack": float(res.fun), "substation_constant": fixed,
        "turbines": len(chosen), "energy": float(inst.q[chosen].sum()),
        "turbine_cost": float(inst.w[chosen].sum()), "cable_floor": float(m[chosen].sum())}


# Stronger bound: the spanning tree over the chosen terminals. A design's cables form a
# Steiner tree on its terminals T = (selected turbines) + (all substations, forced in), so
# with d = shortest-path distances, cables >= MST_d(T) / (2 (1 - 1/|T|)) >= MST_d(T) / 2.
# The turbine set is not fixed, so the MST term goes inside the optimisation:
#     LB = min over quota-feasible S of  w(S u F) + factor * MST_d(S u F),
# a quota tree problem on the small complete graph over P u F, solved with the same
# quota_steiner.mod. Gurobi's best bound is a valid LB even if it stops early.
# lam in [0, 1] blends in the parent-edge bound (both hold for every S, so any convex
# combination does): each terminal other than r also pays lam * (cheapest incident cable)
# and the tree term is scaled by (1 - lam).
def mst_lower_bound(inst, lam=0.0, time_limit=300, log=print, threads=None, log_file=None):
    """Valid lower bound from w + parent-edge/Steiner-MST terms; returns (bound, details)."""
    P, F = list(inst.P), list(inst.F)
    T = P + F
    cost = np.where(np.isfinite(inst.C), np.maximum(inst.C, 1e-12), 0.0)
    np.fill_diagonal(cost, 0.0)
    d = dijkstra(csr_matrix(cost), directed=False, indices=T)[:, T]
    C = inst.C.copy()
    np.fill_diagonal(C, np.inf)
    m = C.min(axis=1)
    k_min = int(np.searchsorted(np.cumsum(np.sort(inst.q[P])[::-1]), inst.Q - 1e-9) + 1)
    factor = 0.5 / (1 - 1 / (k_min + len(F)))           # |T| >= k_min + |F|
    tree_w = (1 - lam) * factor

    ampl = AMPL()
    ampl.read(str(MODEL))
    ids = list(range(len(T)))
    ampl.set["V"] = ids
    ampl.set["F"] = [i for i, v in enumerate(T) if v in F]
    ampl.set["P"] = ids[:len(P)]
    pairs = [(i, j) for i in ids for j in ids if i < j and np.isfinite(d[i, j])]
    ampl.set["E"] = pairs
    ampl.param["c"] = {(i, j): tree_w * d[i, j] for i, j in pairs}
    ampl.param["w"] = {i: inst.w[v] + (lam * m[v] if v != inst.r else 0.0)
                       for i, v in enumerate(T)}
    ampl.param["q"] = {i: inst.q[v] for i, v in enumerate(P)}
    ampl.param["Q"] = inst.Q
    ampl.param["r"] = T.index(inst.r)
    ampl.option["solver"] = "gurobi"
    ampl.option["solver_msg"] = 0
    opts = f"mip:bestbound=1 mipgap=0 timelim={time_limit}"
    if threads:
        opts += f" threads={threads}"
    if log_file:
        opts += f" outlev=1 logfile={log_file}"
    ampl.option["gurobi_options"] = opts
    t0 = time.perf_counter()
    ampl.solve()
    bound = float(ampl.get_value("Investment.bestbound"))
    obj = float(ampl.get_value("Investment"))
    z = ampl.get_variable("z").get_values().to_dict()
    chosen = [P[i] for i in range(len(P)) if z[i] > 0.5]
    result = ampl.get_value("solve_result")
    ampl.close()
    return bound, {"lam": lam, "factor": factor, "status": result, "mip_value": obj,
                   "seconds": time.perf_counter() - t0, "turbines": len(chosen),
                   "energy": float(inst.q[chosen].sum())}


def reference(case):
    """The earlier result this case is compared with: (cost, file), if it exists."""
    path = REFERENCE.get(case)
    if path and path.is_file():
        data = json.loads(path.read_text())
        return data.get("objective_million_EUR"), path.relative_to(BASE)
    return None, None


# Command line: run the chosen methods, check each design in AMPL, draw its map and
# print a comparison with the reference result.
def main():
    """Parse the command line and run everything."""
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0],
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("case", choices=["tiny", "regionA", "regionB"])
    ap.add_argument("--method", choices=["savings", "vns", "both"], default="both")
    ap.add_argument("--time", type=float, default=None,
                    help="vns: seconds per seed (default 30 Region A, 120 Region B); "
                         "savings: local-search limit per start (default 120)")
    ap.add_argument("--seeds", type=int, nargs="+", default=[1, 2, 3], help="vns seeds")
    ap.add_argument("--kmax", type=int, default=6, help="vns: largest shake")
    ap.add_argument("--search", choices=["auto", "best", "vnd"], default="auto",
                    help="savings local search: best = all moves each round, vnd = cheap "
                         "groups first (auto: best for <= 30 turbine sites, else vnd)")
    ap.add_argument("--junction-candidates", type=int, default=200)
    ap.add_argument("--gurobi-options", default="",
                    help="extra Gurobi options for --gurobi-time runs, in AMPL syntax, e.g. "
                         "\"presolve=0 method=2 crossover=0\"")
    ap.add_argument("--tag", default=None,
                    help="name of the result files (default: <case>_<method>[_gurobi<T>]); "
                         "only with a single method")
    ap.add_argument("--gurobi-time", type=float, default=None,
                    help="give the design to Gurobi as a MIP start and let it improve for "
                         "this many seconds (default: only check the design)")
    ap.add_argument("--plot", action=argparse.BooleanOptionalAction, default=True,
                    help="draw each result with visualize_solution.py (default on)")
    args = ap.parse_args()
    if args.tag and args.method == "both":
        ap.error("--tag needs a single --method")

    methods = ["savings", "vns"] if args.method == "both" else [args.method]
    ref_cost, ref_file = reference(args.case)
    summaries = []
    for method in methods:
        tag = args.tag or (f"{args.case}_{method}"
                           + (f"_gurobi{int(args.gurobi_time)}" if args.gurobi_time else ""))
        print(f"\n=== {args.case}: {method} ===")
        t0 = time.perf_counter()
        ampl = load_ampl(args.case)                    # fresh AMPL per method
        inst = instance_from_ampl(ampl, args.case)
        print(f"    data from AMPL: {inst.n} vertices, {len(inst.P)} turbine sites, "
              f"quota {inst.Q} GWh ({time.perf_counter() - t0:.1f} s)")
        if method == "savings":
            design = Savings(inst).run(args.search, args.time or 120.0,
                                       K=args.junction_candidates)
        else:
            limit = args.time or (120.0 if args.case == "regionB" else 30.0)
            design = run_vns(inst, limit, args.seeds, args.kmax,
                             junction_candidates=args.junction_candidates)
        print(f"    heuristic cost {design['cost']:.4f} in {design['seconds']:.1f} s")
        report = check_in_ampl(ampl, inst, design, tag, args.gurobi_time, args.gurobi_options)
        ampl.close()
        report.update(method=method, case=args.case, tag=tag,
                      heuristic_cost=design["cost"], heuristic_seconds=design["seconds"],
                      reference_cost=ref_cost, reference_file=str(ref_file) if ref_file else None,
                      details=design["details"])
        if abs(report["objective_million_EUR"] - design["cost"]) > 1e-6 and args.gurobi_time is None:
            raise ValueError(f"AMPL cost {report['objective_million_EUR']} differs from the "
                             f"heuristic's {design['cost']}")
        (RESULTS / f"{tag}_summary.json").write_text(json.dumps(report, indent=2, default=str))
        summaries.append(report)
        print(f"    validated in AMPL: {report['independently_validated']}; "
              f"wrote results/{tag}_nodes.csv, _edges.csv, _summary.json")
        if args.plot:
            import matplotlib.pyplot as plt
            plt.switch_backend("Agg")
            from visualize_solution import plot_solution
            plot_solution(args.case, tag=tag)
            plt.close("all")

    print(f"\n{'result':<26} {'cost (M EUR)':>12} {'vs reference':>13} {'turbines':>9} "
          f"{'energy':>8} {'gap':>8} {'valid':>6}")
    for r in summaries:
        diff = (f"{r['objective_million_EUR'] - ref_cost:+.4f}" if ref_cost is not None else "n/a")
        gap = f"{100 * r['relative_gap']:.2f}%" if r["relative_gap"] is not None else "-"
        print(f"{r['tag']:<26} {r['objective_million_EUR']:>12.4f} {diff:>13} "
              f"{r['selected_turbines']:>9} {r['energy_GWh']:>8.2f} {gap:>8} "
              f"{str(r['independently_validated']):>6}")
    if ref_cost is not None:
        print(f"reference: {ref_cost:.4f} from {ref_file}")


if __name__ == "__main__":
    main()
