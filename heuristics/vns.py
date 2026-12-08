"""Variable neighborhood search (VNS) for the wind-farm siting and cabling problem (Part A).

Run from the repository root:

    python heuristics/vns.py regionA --time 30 --seeds 1 2 3
    python heuristics/vns.py regionB --time 120 --seeds 1 2 3 4 5

THE IDEA IN ONE PARAGRAPH
A design is fully described by WHICH TURBINES we build. Once the turbines are chosen, the
cheapest way to wire them is a minimum spanning tree (MST), because the data has a direct
cable between every pair of vertices and a direct cable is never more expensive than a
detour. So the search only has to decide the turbine set; the cables follow from it.

THE STEPS
  1. greedy_fill    Build a first design: keep adding the turbine that is cheapest per GWh
                    (turbine cost + cable to reach what is already built).        [Uri's rule]
  2. descend        Local search: try small changes to the turbine set (drop one, add one,
                    swap one, ...) and take the best one, until nothing improves.  [Uri's moves]
  3. add_junctions  Polish: add branching points (junctions) wherever one shortens the cables
                    [Uri's idea], then remove junctions that stopped helping      [literature].
  4. vns            NEW. The local search gets stuck in a "local optimum". To escape:
                      shake   - swap k random built turbines for k random unbuilt ones
                                (if that misses the quota, refill with step 1)
                      descend - step 2
                      polish  - step 3
                    Keep the result if it is cheaper, and go back to k = 1.
                    Otherwise shake harder (k + 1; after k_max start again at 1).
                    Stop at the time limit. This is the textbook "basic VNS".

Vertex numbers inside this file start at 0. Files written to results/ use the original
numbers from the .dat file (starting at 1).
"""
import argparse
import csv
import json
import re
import time
from itertools import combinations
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "Provided Materials" / "datasets"
RESULTS = ROOT / "results" / "vns"


# --------------------------------------------------------------------------------------
# Reading the data
# --------------------------------------------------------------------------------------
def read_instance(case):
    """Read <case>.dat. Returns the cable cost matrix C, the substations F, the turbine
    sites P, the turbine costs w, the energies q and the quota Q."""
    text = (DATA / case / f"{case}.dat").read_text()
    edge_text, rest = text.split("set V", 1)
    rest = "set V" + rest
    rows = np.array(edge_text.split(":=", 1)[1].replace(";", " ").split(), dtype=float).reshape(-1, 3)

    def read_set(name):
        return [int(t) - 1 for t in re.search(rf"set {name} :=([^;]*);", rest).group(1).split()]

    def read_param(name, n):
        tokens = re.search(rf"param {name} :=([^;]*);", rest).group(1).split()
        values = np.zeros(n)
        for vertex, value in zip(tokens[0::2], tokens[1::2]):
            values[int(vertex) - 1] = float(value)
        return values

    n = len(read_set("V"))
    C = np.full((n, n), np.inf)
    u, v = rows[:, 0].astype(int) - 1, rows[:, 1].astype(int) - 1
    C[u, v] = C[v, u] = rows[:, 2]
    np.fill_diagonal(C, 0.0)
    Q = float(re.search(r"param Q :=\s*([0-9.eE+-]+)", rest).group(1))
    return dict(case=case, n=n, C=C, F=read_set("F"), P=read_set("P"),
                w=read_param("w", n), q=read_param("q", n), Q=Q)


# --------------------------------------------------------------------------------------
# Minimum spanning tree
# --------------------------------------------------------------------------------------
def prim(cost, want_edges=False):
    """Prim's algorithm on a small square cost matrix (the matrix is overwritten).
    Start from vertex 0 and keep attaching the vertex that is cheapest to reach.
    Returns (total cost, list of edges as (position, position))."""
    k = len(cost)
    reach = cost[0].copy()                 # reach[j] = cheapest cable from the tree to vertex j
    source = np.zeros(k, dtype=int)        # which tree vertex that cheapest cable starts from
    cost[:, 0] = np.inf                    # an infinite column marks "already in the tree"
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


# --------------------------------------------------------------------------------------
# The heuristic
# --------------------------------------------------------------------------------------
class WindFarm:
    def __init__(self, inst, junction_candidates=200):
        self.inst = inst
        n = inst["n"]
        self.w, self.q, self.Q = inst["w"], inst["q"], inst["Q"]
        self.energy_of = self.q.tolist()
        self.turbines = list(inst["P"])
        self.substations = list(inst["F"])
        fixed = set(self.turbines) | set(self.substations)
        self.junctions = np.array([v for v in range(n) if v not in fixed])
        self.K = junction_candidates

        # The substations are already linked to each other for free, so for cabling they act
        # as ONE point: "the grid". We add it as an extra vertex (number n) whose cable cost
        # to any vertex is the cost from the nearest substation.
        self.grid = n
        self.nearest_substation = np.array(self.substations)[inst["C"][self.substations].argmin(axis=0)]
        D = np.zeros((n + 1, n + 1))
        D[:n, :n] = inst["C"]
        D[n, :n] = D[:n, n] = inst["C"][self.substations].min(axis=0)
        self.D = D

        self.evaluations = 0
        self._cost_cache = {}
        self._polish_cache = {}

    # ---- pricing a set of turbines -------------------------------------------------
    def energy(self, S):
        return sum(self.energy_of[t] for t in S)

    def cost(self, S):
        """Turbine costs + MST connecting the grid and the turbines in S (no junctions).
        This is the fast price used inside the search. Results are remembered."""
        key = frozenset(S)
        value = self._cost_cache.get(key)
        if value is None:
            nodes = [self.grid, *key]
            value = float(self.w[list(key)].sum()) + prim(self.D[np.ix_(nodes, nodes)])[0]
            self._cost_cache[key] = value
            self.evaluations += 1
        return value

    def cable_cost(self, nodes):
        return prim(self.D[np.ix_(nodes, nodes)])[0]

    # ---- step 1: greedy build / repair ---------------------------------------------
    def greedy_fill(self, S=(), banned=()):
        """Add turbines one at a time until the quota is met. Each time, pick the turbine
        with the lowest (turbine cost + cable to the nearest built vertex) per GWh that
        still counts towards the quota. Turbines in `banned` are skipped if possible."""
        S, banned = set(S), set(banned)
        energy = self.energy(S)
        while energy < self.Q:
            candidates = [t for t in self.turbines if t not in S and t not in banned]
            if not candidates:             # cannot reach the quota without the banned ones
                banned = set()
                continue
            built = [self.grid, *S]
            cable = self.D[np.ix_(candidates, built)].min(axis=1)
            useful_energy = np.minimum(self.q[candidates], self.Q - energy)
            best = candidates[int(((self.w[candidates] + cable) / useful_energy).argmin())]
            S.add(best)
            energy += self.energy_of[best]
        return S

    # ---- step 2: local search over the turbine set ---------------------------------
    def moves(self, S):
        """The five kinds of change to the turbine set, simplest first."""
        inside, outside = sorted(S), [t for t in self.turbines if t not in S]

        def drop():
            for t in inside:
                yield S - {t}, f"drop {t + 1}"

        def add():
            for u in outside:
                yield S | {u}, f"add {u + 1}"

        def swap():
            for t in inside:
                for u in outside:
                    yield (S - {t}) | {u}, f"swap {t + 1} -> {u + 1}"

        def two_for_one():
            for a, b in combinations(inside, 2):
                for u in outside:
                    yield (S - {a, b}) | {u}, f"replace {a + 1}+{b + 1} -> {u + 1}"

        def one_for_two():
            for t in inside:
                for a, b in combinations(outside, 2):
                    yield (S - {t}) | {a, b}, f"replace {t + 1} -> {a + 1}+{b + 1}"

        return [drop, add, swap, two_for_one, one_for_two]

    def descend(self, S, deadline, kinds=5, log=None):
        """Variable neighborhood descent. Look at the simplest kind of move first and take
        the best improving one. Only when a kind has nothing to offer, look at the next
        kind. After any improvement start again from the simplest kind. Stop when no kind
        improves (a local optimum) or at the deadline. Sets that miss the quota are skipped."""
        S = set(S)
        current = self.cost(S)
        improved = True
        while improved and time.perf_counter() < deadline:
            improved = False
            for kind in self.moves(S)[:kinds]:
                best = None
                for S2, description in kind():
                    if self.energy(S2) < self.Q:
                        continue
                    value = self.cost(S2)
                    if value < current - 1e-9 and (best is None or value < best[0]):
                        best = (value, S2, description)
                    if time.perf_counter() > deadline:
                        break
                if best is not None:
                    current, S = best[0], set(best[1])
                    if log:
                        log(f"    {best[2]:<28} -> {current:.4f}")
                    improved = True
                    break
        return S

    # ---- step 3: junctions ----------------------------------------------------------
    def add_junctions(self, S):
        """Start from the MST on the grid and the turbines in S. Repeatedly add the single
        junction that lowers the cable cost the most (only the K junctions closest to the
        current tree are tried). Finally remove any junction that is not helping.
        Returns (total cost, vertices of the tree). Results are remembered."""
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
        while removed_one:                 # clean up junctions that stopped being useful
            removed_one = False
            for x in nodes[len(terminals):]:
                without = [v for v in nodes if v != x]
                value = self.cable_cost(without)
                if value <= cable + 1e-12:
                    nodes, cable, removed_one = without, value, True
        result = (float(self.w[sorted(S)].sum()) + cable, nodes)
        self._polish_cache[key] = result
        return result

    # ---- step 4: variable neighborhood search --------------------------------------
    def shake(self, S, k, rng):
        """Swap k random built turbines for k random unbuilt ones. If the result misses the
        quota, refill it greedily (without the turbines that were just removed, if possible)."""
        outside = [t for t in self.turbines if t not in S]
        k = min(k, len(S), len(outside))
        removed = rng.choice(sorted(S), size=k, replace=False).tolist()
        added = rng.choice(outside, size=k, replace=False).tolist()
        return self.greedy_fill((S - set(removed)) | set(added), banned=removed)

    def vns(self, time_limit, seed, k_max=6, inner_kinds=5, verbose=True):
        """Returns a dict with the best design found and a log of the run."""
        rng = np.random.default_rng(seed)
        start = time.perf_counter()
        deadline = start + time_limit
        elapsed = lambda: time.perf_counter() - start
        say = print if verbose else (lambda *a: None)

        # Starting design: greedy build, full local search, junctions (the team's first heuristic)
        S = self.descend(self.greedy_fill(), deadline, kinds=5)
        best_cost, best_nodes = self.add_junctions(S)
        best_S = S
        start_cost, start_seconds = best_cost, elapsed()
        history = [(round(start_seconds, 2), best_cost)]
        say(f"  [{start_seconds:6.1f}s] start (greedy + local search + junctions): {best_cost:.4f}")

        k, rounds = 1, 0
        while time.perf_counter() < deadline:
            rounds += 1
            S = self.shake(best_S, k, rng)
            S = self.descend(S, deadline, kinds=inner_kinds)
            cost, nodes = self.add_junctions(S)
            if cost < best_cost - 1e-9:
                best_cost, best_nodes, best_S = cost, nodes, S
                history.append((round(elapsed(), 2), best_cost))
                say(f"  [{elapsed():6.1f}s] round {rounds}, shake k={k}: {best_cost:.4f}  ({len(S)} turbines)")
                k = 1
            else:
                k = k + 1 if k < k_max else 1

        return dict(seed=seed, cost=best_cost, turbines=best_S, nodes=best_nodes,
                    start_cost=start_cost, start_seconds=start_seconds,
                    seconds=elapsed(), time_to_best=history[-1][0], rounds=rounds,
                    evaluations=self.evaluations, history=history)

    # ---- turning the result into the real network ----------------------------------
    def network(self, nodes):
        """Vertices and cables of the final design, in the original graph.
        A cable to "the grid" becomes a cable to the nearest substation, and the
        substations are joined by their free existing links."""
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
        return vertices, sorted(cables)


# --------------------------------------------------------------------------------------
# Independent check of a finished design (uses only the raw data)
# --------------------------------------------------------------------------------------
def validate(inst, vertices, cables, reported_cost):
    C, w, q = inst["C"], inst["w"], inst["q"]
    chosen = set(vertices)
    parent = {v: v for v in vertices}      # union-find to test connectivity

    def find(v):
        while parent[v] != v:
            parent[v] = parent[parent[v]]
            v = parent[v]
        return v

    for a, b in cables:
        if a in chosen and b in chosen:
            parent[find(a)] = find(b)
    cable_cost = sum(float(C[a, b]) for a, b in cables)
    turbine_cost = float(w[vertices].sum())
    energy = float(q[vertices].sum())
    checks = {
        "every cable exists in the data": all(np.isfinite(C[a, b]) and a != b for a, b in cables),
        "every cable joins two chosen vertices": all(a in chosen and b in chosen for a, b in cables),
        "all substations included": all(f in chosen for f in inst["F"]),
        "connected": len({find(v) for v in vertices}) == 1,
        "no cycles (cables = vertices - 1)": len(set(cables)) == len(cables) == len(vertices) - 1,
        "quota met": energy >= inst["Q"],
        "recomputed cost matches": abs(cable_cost + turbine_cost - reported_cost) < 1e-6,
    }
    return checks, dict(cable_cost=cable_cost, turbine_cost=turbine_cost,
                        cost=cable_cost + turbine_cost, energy=energy)


def save(inst, tag, vertices, cables, summary):
    RESULTS.mkdir(parents=True, exist_ok=True)
    turbines, substations = set(inst["P"]), set(inst["F"])
    with open(RESULTS / f"{tag}_nodes.csv", "w", newline="") as f:
        out = csv.writer(f)
        out.writerow(["vertex", "type", "turbine_cost", "energy_GWh"])
        for v in vertices:
            kind = "turbine" if v in turbines else "substation" if v in substations else "junction"
            out.writerow([v + 1, kind, inst["w"][v], inst["q"][v]])
    with open(RESULTS / f"{tag}_edges.csv", "w", newline="") as f:
        out = csv.writer(f)
        out.writerow(["u", "v", "cable_cost"])
        for a, b in cables:
            out.writerow([a + 1, b + 1, inst["C"][a, b]])
    (RESULTS / f"{tag}_summary.json").write_text(json.dumps(summary, indent=2))


# --------------------------------------------------------------------------------------
# Command line
# --------------------------------------------------------------------------------------
def main():
    ap = argparse.ArgumentParser(description="VNS for the wind-farm quota Steiner tree problem")
    ap.add_argument("case", choices=["regionA", "regionB"])
    ap.add_argument("--time", type=float, default=60, help="time limit per run, in seconds")
    ap.add_argument("--seeds", type=int, nargs="+", default=[1])
    ap.add_argument("--kmax", type=int, default=6, help="largest number of turbines removed in a shake")
    ap.add_argument("--inner-kinds", type=int, default=5, help="how many kinds of move the search uses after a shake")
    ap.add_argument("--junction-candidates", type=int, default=200)
    args = ap.parse_args()

    t0 = time.perf_counter()
    inst = read_instance(args.case)
    load_seconds = time.perf_counter() - t0
    print(f"{args.case}: {inst['n']} vertices, {len(inst['P'])} turbine sites, quota {inst['Q']} GWh "
          f"(data loaded in {load_seconds:.1f} s)")

    runs = []
    for seed in args.seeds:
        print(f"\nseed {seed}")
        farm = WindFarm(inst, args.junction_candidates)     # fresh memory for every run
        run = farm.vns(args.time, seed, k_max=args.kmax, inner_kinds=args.inner_kinds)
        vertices, cables = farm.network(run["nodes"])
        checks, recomputed = validate(inst, vertices, cables, run["cost"])
        for name, ok in checks.items():
            print(f"  {'PASS' if ok else 'FAIL'}  {name}")
        turbines = sorted(v + 1 for v in run["turbines"])
        junctions = sorted(v + 1 for v in vertices if v in set(farm.junctions.tolist()))
        summary = dict(case=args.case, seed=seed, time_limit=args.time, kmax=args.kmax,
                       inner_kinds=args.inner_kinds, junction_candidates=args.junction_candidates,
                       feasible=all(checks.values()), **recomputed,
                       n_turbines=len(turbines), turbines=turbines, junctions=junctions,
                       start_cost=run["start_cost"], start_seconds=run["start_seconds"],
                       load_seconds=load_seconds, search_seconds=run["seconds"],
                       time_to_best=run["time_to_best"], rounds=run["rounds"],
                       evaluations=run["evaluations"], history=run["history"])
        save(inst, f"{args.case}_seed{seed}", vertices, cables, summary)
        runs.append(summary)

    print(f"\n{'seed':>4} {'start':>10} {'final':>10} {'gain':>7} {'energy':>8} {'turb':>5} {'junc':>5} "
          f"{'t_best':>7} {'rounds':>7} {'ok':>4}")
    for r in runs:
        print(f"{r['seed']:>4} {r['start_cost']:>10.4f} {r['cost']:>10.4f} {r['start_cost'] - r['cost']:>7.4f} "
              f"{r['energy']:>8.2f} {r['n_turbines']:>5} {len(r['junctions']):>5} {r['time_to_best']:>7.1f} "
              f"{r['rounds']:>7} {'yes' if r['feasible'] else 'NO':>4}")
    costs = [r["cost"] for r in runs]
    print(f"best {min(costs):.4f} | mean {np.mean(costs):.4f} | worst {max(costs):.4f} over {len(runs)} seeds")
    with open(RESULTS / f"{args.case}_runs.csv", "w", newline="") as f:
        cols = ["case", "seed", "time_limit", "start_cost", "cost", "cable_cost", "turbine_cost", "energy",
                "n_turbines", "start_seconds", "time_to_best", "search_seconds", "load_seconds",
                "rounds", "evaluations", "feasible"]
        out = csv.DictWriter(f, fieldnames=cols, extrasaction="ignore")
        out.writeheader()
        out.writerows(runs)
    print(f"results saved in {RESULTS.relative_to(ROOT)}")


if __name__ == "__main__":
    main()
