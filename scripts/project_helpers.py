"""Data preparation and independent solution checks"""
from pathlib import Path
import json
import math


def export_and_validate(ampl, output_dir, tag, objective_name='Investment',
                        cost_weight=1.0, impact_weight=0.0):
    """Check selected subgraph independently; export only selected edges/nodes.

    Cost-only model: call with the defaults (objective 'Investment').
    Landscape model (cost + landscape impact): pass the name of the weighted objective and the weights it uses, e.g.
    alpha*Cost + (1-alpha)*Impact -> cost_weight=alpha, impact_weight=1-alpha.
    The model must then also declare h {E} and s_turbine {P}.
    """
    output_dir = Path(output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)
    # Landscape mode whenever a non-baseline objective is checked (alpha may put zero weight on impact).
    landscape = objective_name != 'Investment' or impact_weight != 0
    # Filter inside AMPL: do not transfer millions of unselected edges to Python.
    import pandas as pd
    if ampl.get_value('solve_result') in {'infeasible', 'unbounded', 'failure'}:
        raise ValueError('Solver did not return a usable solution; inspect solve_message.')
    edge_cols = '(c[u,v], h[u,v])' if landscape else 'c[u,v]'
    if ampl.get_value('sum {(u,v) in E} (if x[u,v] > 0.5 then 1 else 0)'):
        edges = ampl.get_data(f'{{(u,v) in E: x[u,v] > 0.5}} {edge_cols}').to_pandas()
    else:
        edges = pd.DataFrame({k: [] for k in (['c', 'h'] if landscape else ['c'])},
                             index=pd.MultiIndex.from_tuples([], names=['u','v']))
    if not ampl.get_value('sum {v in V} (if z[v] > 0.5 then 1 else 0)'):
        raise ValueError('No selected vertices; inspect the solver message for a feasible solution.')
    nodes = ampl.get_data('{v in V: z[v] > 0.5} w[v]').to_pandas()
    selected = set(int(v) for v in nodes.index)
    fixed = {int(v) for v in ampl.get_set('F').get_values().to_list()}
    profits = ({int(v): float(q) for v, q in ampl.get_parameter('q').get_values().to_list()}
               if ampl.get_value('card(P)') else {})
    # s_turbine is defined on P only (at most a few hundred values), so read it whole.
    scenic = ({int(v): float(s) for v, s in ampl.get_parameter('s_turbine').get_values().to_list()}
              if landscape else {})
    parent = {v: v for v in selected}
    def find(v):
        while parent[v] != v:
            parent[v] = parent[parent[v]]
            v = parent[v]
        return v
    acyclic = True
    for u, v in edges.index:
        u, v = int(u), int(v)
        if u not in selected or v not in selected: raise ValueError('Unselected endpoint')
        a, b = find(u), find(v)
        if a == b: acyclic = False
        parent[a] = b
    connected = bool(selected) and len({find(v) for v in selected}) == 1
    tree = connected and acyclic and len(edges) == len(selected)-1
    energy = sum(profits.get(v, 0) for v in selected)
    quota = ampl.get_value('Q')
    cost = float(edges.iloc[:, 0].sum() + nodes.iloc[:, 0].sum())
    impact = (float(edges.iloc[:, 1].sum()) + sum(scenic.get(v, 0) for v in selected)
              if landscape else 0.0)
    expected = cost_weight*cost + impact_weight*impact
    objective = float(ampl.get_objective(objective_name).value())
    integrality = max(float(ampl.get_value('max {(u,v) in E} abs(x[u,v]-round(x[u,v]))')),
                      float(ampl.get_value('max {v in V} abs(z[v]-round(z[v]))')))
    valid = (tree and fixed <= selected and energy + 1e-6 >= quota and
             abs(expected-objective) <= 1e-5*max(1, abs(objective)) and integrality <= 1e-5)
    bound = float(ampl.get_value(f'{objective_name}.bestbound'))
    bound = bound if math.isfinite(bound) else None
    gap = None if bound is None else (abs(objective-bound)/abs(objective)
           if objective else (0.0 if abs(bound) < 1e-8 else None))
    report = {'status': ampl.get_value('solve_result')}
    if landscape:
        # The weighted objective is not in M€; report cost and impact separately.
        report.update({'objective_name': objective_name, 'objective': objective,
                       'cost_weight': cost_weight, 'impact_weight': impact_weight,
                       'cost_million_EUR': cost, 'landscape_impact': impact})
    else:
        report['objective_million_EUR'] = objective
    report.update({'best_bound': bound,
              'relative_gap': gap,
              'energy_GWh': energy, 'quota_GWh': quota, 'selected_vertices': len(selected),
              'selected_edges': len(edges), 'selected_turbines': len(selected & profits.keys()),
              'is_tree': tree, 'all_fixed_selected': fixed <= selected,
              'independently_validated': bool(valid)})
    if not valid: raise ValueError(f'No valid integer solution to export: {report}')
    edges.index.names = ['u', 'v']
    edges.columns = ['cost_million_EUR', 'landscape_impact'] if landscape else ['cost_million_EUR']
    nodes.index.name = 'node_id'
    nodes.columns = ['cost_million_EUR']
    if landscape:
        nodes['landscape_impact'] = [scenic.get(int(v), 0.0) for v in nodes.index]
    edges.to_csv(output_dir / f'{tag}_edges.csv')
    nodes.to_csv(output_dir / f'{tag}_nodes.csv')
    (output_dir / f'{tag}_summary.json').write_text(json.dumps(report, indent=2))
    return report
