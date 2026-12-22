from __future__ import annotations

import csv
import os
import sys
from concurrent.futures import ProcessPoolExecutor
from itertools import permutations
from pathlib import Path

if __name__ == "__main__":
    for key in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS"):
        os.environ[key] = "1"

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "outputs" / "transition"
sys.path.insert(0, str(ROOT / "response_analysis"))
from clay_order import D0, D1, E, HEIGHT, HREF, L, REACTIONS, TOL, WidenedBeam

FRACTIONS = np.arange(1, 101) / 100.0
INTERVALS = (16, 32, 64)
GRID = np.linspace(D0, D1, max(INTERVALS) + 1)
STEP = 1e-4 * D0


def nominal_beam(elements):
    b = WidenedBeam(elements)
    ratio = D0 / D1
    shear = L / elements * 0.5 * E / 2.6 * np.pi * D1 * b.thickness
    b.ke[2, 2] -= shear
    b.ke *= ratio ** 3
    b.ke[2, 2] += shear * ratio
    b.k.fill(0)
    for i in range(elements):
        sl = slice(3 * i, 3 * i + 5)
        b.k[sl, sl] += b.ke
    b.scale[::3] = D0
    return b


def equilibria(beam, material):
    pattern = np.zeros(len(beam.k))
    pattern[:2] = 1.0, -HEIGHT
    q = np.zeros_like(pattern)
    scale = beam.scale
    for fraction in FRACTIONS:
        external = pattern * (fraction * HREF)
        for _ in range(60):
            field = beam.a @ q
            soil, tangent = material(field)
            r = scale * (beam.internal(q) + beam.a.T @ soil - external)
            if np.max(np.abs(r)) < TOL * max(1.0, np.max(np.abs(scale * external))):
                break
            jac = beam.k + (beam.a.T * tangent) @ beam.a
            q -= scale * np.linalg.solve(scale[:, None] * jac * scale, r)
        else:
            raise ArithmeticError(f"No equilibrium at load fraction {fraction}")
        yield q[0], field, soil, tangent


def mixed_path(beam, mask):
    ds = [D1 if mask & (1 << i) else D0 for i in range(4)]
    return np.array([v for v, *_ in equilibria(beam, beam.law(ds))])


def common_path(beam, ds, split):
    material = beam.law([ds] * 4)
    plus = beam.law([ds + STEP] * 4)
    minus = beam.law([ds - STEP] * 4)
    scale = beam.scale
    selector = np.zeros_like(scale)
    selector[0] = 1.0
    count = 4 * beam.ne
    displacement, derivatives, terms = [], [], []
    for v, field, soil, tangent in equilibria(beam, material):
        jac = beam.k + (beam.a.T * tangent) @ beam.a
        adj = scale * np.linalg.solve(scale[:, None] * jac.T * scale, selector * scale)
        weight = beam.a @ adj
        partial = (plus(field)[0] - minus(field)[0]) / (2 * STEP)
        product = weight * partial
        displacement.append(v)
        derivatives.append([sum(product[:count]), sum(product[count:2 * count]),
                            product[-2], product[-1]])
        if split:
            entry = {}
            for name, sl, power in (("p", slice(0, count), 1), ("m", slice(count, 2 * count), 2)):
                direct = power * soil[sl] / ds
                norm = -tangent[sl] * field[sl] / ds if name == "p" else np.zeros(count)
                entry[name + "_direct"] = weight[sl] @ direct
                entry[name + "_normalisation"] = weight[sl] @ norm
                entry[name + "_coefficients"] = weight[sl] @ (partial[sl] - direct - norm)
                entry[name + "_net"] = weight[sl] @ partial[sl]
                entry[name + "_cap_fraction"] = beam.w[sl] @ (tangent[sl] == 0) / L
            entry["p_offset_pct"] = -100 * entry["p_normalisation"] / entry["p_direct"]
            terms.append(entry)
    return np.array(displacement), np.array(derivatives), terms


def solve_case(task):
    mesh, kind, index = task
    if kind == "mixture":
        return mixed_path(WidenedBeam(mesh), index)
    if kind == "original":
        return common_path(nominal_beam(mesh), D0, False)
    return common_path(WidenedBeam(mesh), GRID[index], index in (0, len(GRID) - 1))


def integrate(gradients, n):
    if (len(gradients) - 1) % n or n % 2:
        raise ValueError("An even number of nested intervals is required")
    g = gradients[::(len(gradients) - 1) // n]
    return ((D1 - D0) / (3 * n)) * (g[0] + g[-1] + 4 * g[1:-1:2].sum(axis=0)
                                      + 2 * g[2:-1:2].sum(axis=0))


def columns(values, suffix):
    return {name + suffix: x for name, x in zip(REACTIONS, values)}


def all_orders(displacements, gap, key, output):
    parts = []
    for order in permutations(range(4)):
        mask = 0
        increments = np.zeros(4)
        for k in order:
            nxt = mask | (1 << k)
            increments[k] = displacements[mask] - displacements[nxt]
            mask = nxt
        pct = 100 * increments / gap
        if abs(sum(pct) - 100) > 1e-8:
            raise ArithmeticError("Increments do not sum to the displacement difference")
        row = dict(key, order=">".join(REACTIONS[k] for k in order),
                   leader=REACTIONS[np.argmax(pct)])
        row.update(columns(1000 * increments, "_mm"))
        row.update(columns(pct, "_pct"))
        output.append(row)
        parts.append(pct)
    shares = np.array(parts)
    lead = shares.argmax(axis=1)
    diff = shares[:, 0] - shares[:, 1]
    result = {"p_minus_m_min_pp": min(diff), "p_minus_m_max_pp": max(diff)}
    result.update(columns(np.bincount(lead, minlength=4), "_wins"))
    result.update(columns(shares.mean(axis=0), "_mean_pct"))
    result.update(columns(shares.min(axis=0), "_min_pct"))
    result.update(columns(shares.max(axis=0), "_max_pct"))
    return result


def tabulate(mesh, cases, output):
    nominal, local, _ = cases[(mesh, "original", 0)]
    path = [cases[(mesh, "continuous", i)] for i in range(len(GRID))]
    states = [path[0][0]] + [cases[(mesh, "mixture", k)] for k in range(1, 15)] + [path[-1][0]]
    values = np.stack(states, axis=1)
    gradients = np.stack([state[1] for state in path])
    for j, frac in enumerate(FRACTIONS):
        key = dict(mesh=mesh, fraction=frac, H_MN=frac * HREF / 1e6)
        v = values[j]
        gap = v[0] - v[15]
        if gap <= 0:
            raise ArithmeticError("Positive soil increment expected")
        for mask, disp in enumerate(v):
            ds = {"D_" + name + "_m": D1 if mask & (1 << k) else D0
                  for k, name in enumerate(REACTIONS)}
            output["states"].append(dict(key, mask=mask, **ds, v_mm=disp * 1000))
        for idx, ds in enumerate(GRID):
            row = dict(key, node=idx, Ds_m=ds, v_mm=1000 * path[idx][0][j])
            row.update(columns(gradients[idx, j], "_reduction_slope"))
            output["path"].append(row)
            if path[idx][2]:
                output["terms"].append(dict(key, Ds_m=ds, **path[idx][2][j]))
        row = dict(key, vF_mm=v[0] * 1000, vU_mm=v[15] * 1000, gap_mm=gap * 1000)
        row.update(all_orders(v, gap, key, output["orders"]))
        row.update(dict(v0_mm=nominal[j] * 1000))
        row.update(columns(local[j], "_nominal_reduction_slope"))
        row.update(columns(100 * local[j] / local[j].sum(), "_local_pct"))
        for n in INTERVALS:
            integral = integrate(gradients[:, j], n)
            closure = 100 * (sum(integral) / gap - 1)
            record = dict(key, intervals=n, gap_mm=gap * 1000, signed_closure_pct=closure)
            record.update(columns(integral * 1000, "_integral_mm"))
            record.update(columns(100 * integral / gap, "_integral_pct"))
            output["integrals"].append(record)
        row.update(columns(100 * integral / gap, "_integral_pct"))
        output["transition"].append(row)


def run():
    meshes = (40, 80)
    tasks = []
    for ne in meshes:
        tasks.append((ne, "original", 0))
        tasks.extend((ne, "mixture", k) for k in range(1, 15))
        tasks.extend((ne, "continuous", i) for i in range(len(GRID)))
    with ProcessPoolExecutor(max_workers=min(6, os.cpu_count() or 1)) as pool:
        cases = dict(zip(tasks, pool.map(solve_case, tasks)))
    output = {name: [] for name in ("states", "orders", "path", "terms", "integrals", "transition")}
    for ne in meshes:
        tabulate(ne, cases, output)
    OUT.mkdir(exist_ok=True, parents=True)
    for name, rows in output.items():
        with (OUT / (name + ".csv")).open("w", newline="", encoding="utf-8-sig") as file:
            writer = csv.DictWriter(file, fieldnames=list(rows[0]))
            writer.writeheader()
            writer.writerows(rows)


if __name__ == "__main__":
    run()
