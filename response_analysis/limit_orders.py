from itertools import permutations
from statistics import mean

import numpy as np
from clay_order import WidenedBeam, D0, D1, HEIGHT, REACTIONS, TOL, write_csv


def force_at_limit(beam, mask, displacement=0.070, intervals=120):
    diameters = [D1 if mask & (1 << j) else D0 for j in range(4)]
    material = beam.law(diameters)
    q = np.zeros(len(beam.k))
    pattern = np.zeros_like(q)
    pattern[:2] = 1., -HEIGHT
    scale = beam.scale
    force = 0.
    for v in np.linspace(0., displacement, intervals+1)[1:]:
        previous = force
        q[0] = v
        for _ in range(60):
            soil, tangent = material(beam.a @ q)
            r = scale*(beam.internal(q) + beam.a.T @ soil - pattern*force)
            if np.max(np.abs(r)) < TOL*max(1., np.max(np.abs(pattern*force*scale))):
                break
            matrix = beam.k + (beam.a.T*tangent) @ beam.a
            matrix *= scale[:, None]*scale
            matrix[:, 0] = -scale*pattern*1.e6
            step = np.linalg.solve(matrix, -r)
            force += step[0]*1.e6
            q[1:] += scale[1:]*step[1:]
        else:
            raise ArithmeticError("No equilibrium at prescribed displacement")
        if not force > previous:
            raise ArithmeticError("The load path is not increasing")
    return force/1.e6, np.rad2deg(q[1])


def run():
    states, orders, summary = [], [], []
    for wall in (91, 150):
        for ne in (40, 80):
            beam = WidenedBeam(ne, thickness=wall/1000)
            case = dict(profile="Clay_D2", wall_mm=wall, elements=ne, displacement_mm=70)
            forces = []
            for mask in range(16):
                h, theta = force_at_limit(beam, mask)
                ds = {f"D_{k}_m": D1 if mask & (1 << j) else D0
                      for j, k in enumerate(REACTIONS)}
                states.append(dict(**case, mask=mask, **ds, H_MN=h, theta_deg=theta))
                forces.append(h)
            width = forces[15]-forces[0]
            if width <= 0:
                raise ArithmeticError("Nonpositive load interval")
            group = []
            for seq in permutations(range(4)):
                mask = 0
                delta = {}
                for j in seq:
                    nxt = mask | (1 << j)
                    delta[REACTIONS[j]] = forces[nxt]-forces[mask]
                    mask = nxt
                if abs(sum(delta.values())-width) > 1.e-10:
                    raise ArithmeticError("Marginal forces do not add to the endpoint difference")
                line = dict(**case, order=">".join(REACTIONS[j] for j in seq),
                            **{k+"_MN": delta[k] for k in REACTIONS},
                            **{k+"_pct": 100*delta[k]/width for k in REACTIONS},
                            leader=max(delta, key=delta.get))
                group.append(line)
                orders.append(line)
            totals = dict(**case, H_frozen_MN=forces[0], H_updated_MN=forces[15], width_MN=width)
            for k in REACTIONS:
                vals = [row[k+"_pct"] for row in group]
                totals[k+"_mean_MN"] = mean(row[k+"_MN"] for row in group)
                totals[k+"_min_pct"] = min(vals)
                totals[k+"_mean_pct"] = mean(vals)
                totals[k+"_max_pct"] = max(vals)
                totals[k+"_wins"] = sum(row["leader"] == k for row in group)
            summary.append(totals)
    write_csv("limit_states.csv", states)
    write_csv("limit_orders.csv", orders)
    write_csv("limit_summary.csv", summary)


if __name__ == "__main__":
    run()
