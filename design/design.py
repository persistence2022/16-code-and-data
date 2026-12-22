"""Monopile wall thickness, response limits and interaction of soil reactions."""

import csv
from importlib.util import module_from_spec, spec_from_file_location
from itertools import permutations, product
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "outputs" / "design"
PROFILES = ("Clay_D2", "Sand_D2t_Dr55")
SECTIONS = ("thin_wall", "exact_annulus")
DIAMETERS = (8.75, 9.625)
GRIDS = (768, 1536)


def solver(name):
    """Each simultaneous or sequential loading study has its own model settings."""
    spec = spec_from_file_location(name, ROOT / "joint" / (name + ".py"))
    model = module_from_spec(spec)
    spec.loader.exec_module(model)
    return model


def read(name):
    with (ROOT / "transition" / name).open(encoding="utf-8-sig", newline="") as handle:
        return list(csv.DictReader(handle))


def write(name, rows):
    OUT.mkdir(parents=True, exist_ok=True)
    with (OUT / name).open("w", encoding="utf-8-sig", newline="") as handle:
        table = csv.DictWriter(handle, fieldnames=rows[0].keys())
        table.writeheader()
        table.writerows(rows)


def switch(model, n, profile, section, ds):
    """Locate the thickness where the rotation at 70 mm is 0.25 degrees."""
    def response(t_mm):
        return model.solve(profile, t_mm * .001, section, ds, n, "displacement")

    lower = 91.
    upper = 150.
    if response(upper)["abs_theta_deg"] >= model.T_LIM:
        upper = 165.
    if not response(lower)["abs_theta_deg"] > model.T_LIM > response(upper)["abs_theta_deg"]:
        raise ValueError("The response limits do not bracket a switch")
    for _ in range(22):
        mid = .5 * (lower + upper)
        if response(mid)["abs_theta_deg"] > model.T_LIM:
            lower = mid
        else:
            upper = mid
    wall = .5 * (lower + upper)
    result = response(wall)
    if result["peak_stress_MPa"] >= model.S_LIM:
        raise ValueError("Stress reaches its limit before the response switch")
    return wall, result


def soil_switches():
    """Scale the clay strength at fixed G0 or change the relative density of sand."""
    n = GRIDS[0]
    rows = []
    for profile, cases in zip(PROFILES, [[.95, 1., 1.05], [50, 55, 60]]):
        for value in cases:
            model = solver("limits_midpoint")
            if profile == PROFILES[0]:
                label = profile
                factor, density = value, ""
                model.CLAY["su_kPa"] = model.CLAY.su_kPa * value
            else:
                label = f"Sand_D2t_Dr{value}"
                factor, density = "", value
                model.DR = value / 100.
            for section in SECTIONS:
                frozen, updated = [switch(model, n, profile, section, ds)[0]
                                   for ds in DIAMETERS]
                rows.append(dict(intervals=n, profile=label, section=section,
                                 su_multiplier=factor, Dr_pct=density, frozen_mm=frozen,
                                 updated_mm=updated, width_mm=updated - frozen))
    write("soil_switches.csv", rows)


def wall_limits():
    """Compute the two limiting forces and the stress on the governing branch."""
    model = solver("limits_midpoint")
    model.PROBE = 12.300
    switches, limits, probes = [], [], []
    for n, profile, section in product(GRIDS, PROFILES, SECTIONS):
        for ds in DIAMETERS:
            wall, result = switch(model, n, profile, section, ds)
            switches.append(dict(intervals=n, profile=profile, section=section,
                                 Ds_m=ds, wall_mm=wall, **result))
        for wall, ds in product((91, 135, 137, 138, 139, 140, 150), DIAMETERS):
            args = (profile, wall * .001, section, ds, n)
            disp = model.solve(*args, "displacement")
            rot = model.solve(*args, "rotation")
            if max(disp["peak_stress_MPa"], rot["peak_stress_MPa"]) >= model.S_LIM:
                raise ValueError("Stress criterion needs separate treatment")
            governed_by_v = disp["H_MN"] <= rot["H_MN"]
            governing = disp if governed_by_v else rot
            limits.append(dict(intervals=n, profile=profile, section=section, Ds_m=ds,
                               wall_mm=wall, Hv_MN=disp["H_MN"], Hrot_MN=rot["H_MN"],
                               theta_at_70_deg=disp["abs_theta_deg"], mm_at_025=rot["v_mm"],
                               control="displacement" if governed_by_v else "rotation",
                               Hjoint_MN=governing["H_MN"], stress_MPa=governing["peak_stress_MPa"]))
    for n, profile, section, ds in product(GRIDS, PROFILES, SECTIONS, DIAMETERS):
        result = model.solve(profile, .138, section, ds, n, "load")
        probes.append(dict(profile=profile, section=section, Ds_m=ds, wall_mm=138,
                           intervals=n, **result))
    write("wall_switches.csv", switches)
    write("wall_limits.csv", limits)
    write("load_probe.csv", probes)


def order_effect():
    """Quantify how an earlier update alters the marginal displacement reduction."""
    states = read("states.csv")
    orders = read("orders.csv")
    effects = []
    for n, fraction in product((40, 80), (.28, .29)):
        def selected(row):
            return int(row["mesh"]) == n and abs(float(row["fraction"]) - fraction) < 1e-8

        v = {int(a["mask"]): float(a["v_mm"]) for a in states if selected(a)}
        sequences = [a for a in orders if selected(a)]
        if len(v) != 16 or len(sequences) != 24:
            raise ValueError("Incomplete reaction states or update orders")
        wins = {"p": 0, "m": 0}
        for row in sequences:
            first = next(term for term in row["order"].split(">") if term in wins)
            if row["leader"] == first:
                wins[first] += 1
        for mask in (0, 4, 8, 12):
            diff = v[mask + 1] + v[mask + 2] - v[mask + 3] - v[mask]
            effects.append(dict(mesh=n, H_fraction=fraction, toe_mask=mask,
                                p_then_m_p_wins=wins["p"], m_then_p_m_wins=wins["m"],
                                joint_minus_separate_mm=diff))
    write("order_effect.csv", effects)


def clay_case(model, n, factor, fraction, widening):
    """Perturb one constitutive diameter at a time, resolving the loaded state."""
    load = model.HREF * fraction
    d0 = model.D0
    d1 = d0 * (1 + widening)

    def response(steel, diameters, initial=None):
        return model.solve(n, force=load, su=factor, t=.091, D=steel,
                           diameters=diameters, initial=initial)[0]

    def reduction_slopes(steel, ds, state):
        values = []
        for offset in model.STEP * np.eye(4):
            left, right = [response(steel, ds + sign * offset, state)[0, 0]
                           for sign in (-1, 1)]
            values.append((left - right) / (2 * model.STEP))
        return np.array(values)

    state = response(d0, [d0] * 4)
    local = reduction_slopes(d0, d0, state)
    slopes, v = [], []
    for ds in np.linspace(d0, d1, 17):
        state = response(d1, [ds] * 4, state)
        v.append(1000 * state[0, 0])
        slopes.append(reduction_slopes(d1, ds, state))
    weights = np.array([1] + [2 if i % 2 == 0 else 4 for i in range(1, 16)] + [1])
    integral = 1000 * weights @ slopes * (d1 - d0) / 48
    gap = v[0] - v[-1]
    return dict(N=n, H_fraction=fraction, H_MN=load, su_multiplier=factor,
                widen_pct=100 * widening, p_local_pct=100 * local[0] / local.sum(),
                m_local_pct=100 * local[1] / local.sum(), p_share_pct=100 * integral[0] / gap,
                m_share_pct=100 * integral[1] / gap, Ip_minus_Im_mm=integral[0] - integral[1],
                gap_mm=gap, closure_pct=100 * (integral.sum() / gap - 1))


def clay_sensitivity():
    model = solver("clay_midpoint")
    cases = [(1, .28, .10), (.98, .28, .10), (.95, .28, .10), (1.05, .28, .10),
             (1, .28, .05), (.9, .1, .1), (1, .1, .1), (1.1, .1, .1)]
    rows = [clay_case(model, n, *case) for n, case in product((256, 1024), cases)]
    write("clay_sensitivity.csv", rows)


def control_shares():
    """Evaluate all 16 diameter assignments, then each of the 24 update orders."""
    model = solver("limits_midpoint")
    soil = model.soil

    def mixed(profile, z, mask):
        """In clay each reaction depends on its own diameter at a given state."""
        if profile != PROFILES[0]:
            raise ValueError("Mixed reaction calculation requires Clay D2")
        frozen, updated = [soil(profile, z, ds) for ds in DIAMETERS]

        def evaluate(v, theta):
            f, u = frozen(v, theta), updated(v, theta)
            return tuple(u[k] if mask & (1 << k) else f[k] for k in range(4))

        return evaluate

    model.soil = mixed
    states, shares = [], []
    for n, wall in product(GRIDS, (91, 138, 150)):
        forces = np.empty((16, 3))
        for mask in range(16):
            disp, rot = [model.solve(PROFILES[0], wall / 1000, SECTIONS[0], mask, n, mode)
                         for mode in ("displacement", "rotation")]
            if max(disp["peak_stress_MPa"], rot["peak_stress_MPa"]) >= model.S_LIM:
                raise ValueError("Stress criterion needs separate treatment")
            joint = min(disp["H_MN"], rot["H_MN"])
            forces[mask] = disp["H_MN"], rot["H_MN"], joint
            states.append(dict(n=n, wall_mm=wall, mask=mask, H70_MN=disp["H_MN"],
                               H025_MN=rot["H_MN"], Hjoint_MN=joint))
        increments = np.zeros((24, 4, 3))
        for i, order in enumerate(permutations(range(4))):
            mask = 0
            for reaction in order:
                after = mask + (1 << reaction)
                increments[i, reaction] = forces[after] - forces[mask]
                mask = after
        gap = forces[15] - forces[0]
        if abs(increments.sum(axis=1) - gap).max() > 1e-10:
            raise ArithmeticError("Increments do not sum to the endpoint difference")
        for column, label in enumerate(("70mm", "0.25deg", "joint")):
            terms = increments[:, :, column]
            mean = terms.mean(axis=0) / gap[column] * 100
            row = dict(n=n, wall_mm=wall, limit=label, F_MN=forces[0, column],
                       U_MN=forces[15, column], gap_MN=gap[column])
            for k, name in enumerate(("p", "m", "HB", "MB")):
                row[name + "_pct"] = mean[k]
                row[name + "_wins"] = int((terms.argmax(axis=1) == k).sum())
            shares.append(row)
    write("mixed_limits.csv", states)
    write("control_shares.csv", shares)


if __name__ == "__main__":
    soil_switches()
    wall_limits()
    order_effect()
    clay_sensitivity()
    control_shares()
