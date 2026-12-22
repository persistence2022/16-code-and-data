import csv
import math
from bisect import bisect_right
from collections import Counter, defaultdict
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "outputs" / "response_analysis"
RESEARCH = ROOT / "research_base" / "research"
RESULTS = RESEARCH / "reference_results"
FINITE = RESULTS / "finite_update"
REACTIONS = ("p", "m", "HB", "MB")
CLAY, SAND = "Clay_D2", "Sand_D2t_Dr55"


def read(path):
    with path.open(encoding="utf-8-sig", newline="") as stream:
        return list(csv.DictReader(stream))


def save(name, rows):
    OUT.mkdir(exist_ok=True, parents=True)
    with (OUT / name).open("w", newline="", encoding="utf-8-sig") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def state(row):
    return row["case_id"], float(row["load_fraction"])


def contributions():
    paths = defaultdict(list)
    for row in read(FINITE / "diameter_path.csv"):
        paths[state(row)].append(row)
    table = []
    for row in read(FINITE / "finite_update.csv"):
        case, fraction = state(row)
        nodes = sorted(paths[case, fraction], key=lambda r: float(r["tau"]))
        n = len(nodes) - 1
        if n <= 0 or n % 2 or any(abs(float(r["tau"]) - i / n) > 1e-12
                                  for i, r in enumerate(nodes)):
            raise ValueError("Integration requires an even number of equal intervals")
        v0, v_f, v_u = (1000 * float(row[name]) for name in
                        ("v_nominal_m", "v_frozen_m", "v_updated_m"))
        total, gap = v0 - v_u, v_f - v_u
        width = float(row["D_m"]) - float(row["D0_m"])
        result = dict(case_id=case, load_fraction=fraction, H_MN=float(row["H_N"]) / 1e6,
                      nominal_in_domain=row["nominal_in_domain"],
                      path_in_domain=row["path_in_domain"],
                      total_mm=total, beam_first_mm=v0 - v_f, soil_gap_mm=gap,
                      beam_first_pct_total=100 * (v0 - v_f) / total,
                      soil_gap_pct_total=100 * gap / total)
        integrals = {}
        for name in REACTIONS:
            values = [float(r["g" + name]) for r in nodes]
            integral = values[0] + values[-1] + 4 * sum(values[1:n:2]) + 2 * sum(values[2:n:2])
            integrals[name] = -1000 * width * integral / (3 * n)
        for name, value in integrals.items():
            result[name + "_mm"] = value
            result[name + "_pct_gap"] = 100 * value / gap
            result[name + "_pct_total"] = 100 * value / total
        table.append(result)
    return table


def moment_origins():
    table = []
    for row in read(FINITE / "matched_channels.csv"):
        case, fraction = state(row)
        ratio = 22.5 / 37.5 if case == "Clay_D1" else 35 / 87.5
        ground = {k: float(row["moment_" + k + "_pct"]) for k in REACTIONS}
        force = {k: float(row["force_" + k + "_pct"]) if k in ("p", "HB") else 0.
                 for k in REACTIONS}
        toe = {k: (ground[k] + ratio * force[k]) / (1 + ratio) for k in REACTIONS}
        if abs(toe["HB"]) > 1e-6:
            raise ArithmeticError("Unbalanced toe moment")
        toe["HB"] = 0.
        slope = {k: float(row["sensitivity_" + k + "_pct"]) for k in REACTIONS}
        result = dict(case_id=case, load_fraction=fraction, L_over_h=ratio,
                      ground_lead=max(ground, key=ground.get), toe_lead=max(toe, key=toe.get),
                      sensitivity_lead=max(slope, key=slope.get))
        for origin, shares in (("ground", ground), ("toe", toe), ("sensitivity", slope)):
            result.update({origin + "_" + k + "_pct": shares[k] for k in REACTIONS})
        table.append(result)
    return table


def differences(f_c, u_c, f_s, u_s, dr):
    dc, ds = f_c - u_c, f_s - u_s
    de = 100 * (dc / u_c - ds / u_s)
    return dict(clay_minus_sand_rF_pp=dr, clay_minus_sand_e_pp=de,
                clay_gap_mm=dc, sand_gap_mm=ds, clay_minus_sand_gap_mm=dc - ds,
                max_v_mm=max(f_c, u_c, f_s, u_s),
                relative_reversal=int(dr * de < 0),
                absolute_gap_reversal=int(dr * (dc - ds) < 0))


def refined_differences():
    table = []
    counts = Counter()
    counts_by_wall = Counter()
    variants = set()
    for row in read(ROOT / "refined_forces" / "refined_responses.csv"):
        force = float(row["H_MN"])
        wall = 1000 * float(row["wall_m"])
        variants.add((wall, row["section"], row["elements"]))
        v = [1000 * float(row[key]) for key in
             ("vF_clay_m", "vU_clay_m", "vF_sand_m", "vU_sand_m")]
        dr = float(row["rF_clay_pct"]) - float(row["rF_sand_pct"])
        result = dict(H_MN=force, t_mm=wall, section=row["section"], mesh=row["elements"],
                      **differences(*v, dr))
        table.append(result)
        counts[force] += result["relative_reversal"]
        counts_by_wall[wall, force] += result["relative_reversal"]
    variants_by_wall = Counter(v[0] for v in variants)
    for result in table:
        force, wall = result["H_MN"], result["t_mm"]
        result["all_variants_reversed"] = int(counts[force] == len(variants))
        result["all_variants_at_wall_reversed"] = int(
            counts_by_wall[wall, force] == variants_by_wall[wall])
    return table


def passes(row, model, v_mm=70., theta_deg=.25, stress_mpa=345.):
    disp = 1000 * abs(float(row["v" + model + "_m"]))
    rotation = abs(float(row["theta" + model + "_deg"]))
    stress = abs(float(row["stress" + model + "_MPa"]))
    return disp <= v_mm and rotation <= theta_deg and stress <= stress_mpa


def decisions(rows):
    pairs = defaultdict(dict)
    for row in rows:
        key = (float(row["H_MN"]), 1000 * float(row["t_m"]), row["section"], row["mesh"])
        if row["profile"] in pairs[key]:
            raise ValueError("Duplicate profile for matched case")
        pairs[key][row["profile"]] = row
    table = []
    for (force, wall, section, mesh), pair in sorted(pairs.items()):
        clay, sand = pair[CLAY], pair[SAND]
        v = [1000 * float(row[k]) for row in (clay, sand) for k in ("vF_m", "vU_m")]
        dr = float(clay["rF_pct"]) - float(sand["rF_pct"])
        result = dict(H_MN=force, t_mm=wall, section=section, mesh=mesh, **differences(*v, dr))
        for name, row in (("clay", clay), ("sand", sand)):
            single = [passes(row, model, 70., math.inf, math.inf) for model in ("F", "U")]
            combined = [passes(row, model) for model in ("F", "U")]
            result[name + "_V_only_change"] = single[1] - single[0]
            result[name + "_combined_change"] = combined[1] - combined[0]
            result[name + "_pass_F"] = int(combined[0])
            result[name + "_pass_U"] = int(combined[1])
        table.append(result)
    return table


def limits(rows):
    table = []
    for disp in (63., 70., 77.):
        single = sum(passes(r, "F", disp, math.inf, math.inf)
                     != passes(r, "U", disp, math.inf, math.inf) for r in rows)
        for theta in (.225, .25, .275):
            changed = [r for r in rows if passes(r, "F", disp, theta) != passes(r, "U", disp, theta)]
            groups = {(r["profile"], r["H_MN"], r["t_m"]) for r in changed}
            table.append(dict(v_limit_mm=disp, theta_limit_deg=theta, stress_limit_MPa=345,
                              states=len(rows), V_only=single, all_limits=len(changed),
                              distinct_profile_force_wall_groups=len(groups)))
    return table


def interpolate(points, x, cubic=False):
    xs, ys = zip(*sorted(set(points)))
    k = bisect_right(xs, x) - 1
    if k < 0 or k >= len(xs) - 1:
        raise ValueError("Displacement outside trace")
    h = xs[k + 1] - xs[k]
    t = (x - xs[k]) / h
    if not cubic:
        return ys[k] + t * (ys[k + 1] - ys[k])

    def slope(i):
        if i <= 0 or i >= len(xs) - 1:
            raise ValueError("Interior PCHIP derivatives require adjacent intervals")
        left, right = xs[i] - xs[i - 1], xs[i + 1] - xs[i]
        a, b = (ys[i] - ys[i - 1]) / left, (ys[i + 1] - ys[i]) / right
        if a * b <= 0:
            return 0.
        return 3 * (left + right) / ((left + 2 * right) / a + (right + 2 * left) / b)

    return ((1 + 2 * t) * (1 - t)**2 * ys[k] + t**2 * (3 - 2 * t) * ys[k + 1]
            + h * (t * (1 - t)**2 * slope(k) - t**2 * (1 - t) * slope(k + 1)))


def nominal_forces():
    traces = read(RESEARCH / "sources" / "design_benchmarks" / "published_design_curves.csv")
    predictions = read(RESULTS / "design" / "predicted_curves.csv")
    intervals = read(ROOT / "Load_intervals" / "displacement_limits.csv")
    table = []
    for case, wall in ((CLAY, .091), (SAND, .150)):
        trace = [r for r in traces if r["case_id"] == case and r["series"] == "3D"
                 and r["quantity"] == "force" and r["regime"].endswith("_ult")
                 and r["visible"] == "1" and float(r["x_value"]) >= 0]
        ref = [(float(r["x_value"]), float(r["y_value"]) / 1e6) for r in trace]
        pred = [(float(r["head_w_m"]), float(r["H_N"]) / 1e6) for r in predictions
                if r["case_id"] == case and r["model"] == "Full"]
        dx = max(float(r["x_halfstroke"]) for r in trace)
        dy = max(float(r["y_halfstroke"]) for r in trace) / 1e6
        row, = [r for r in intervals if r["profile"] == case and float(r["t_m"]) == wall
                and r["section"] == "thin_wall" and int(r["elements"]) == 40]
        x = float(row["v_limit_m"])
        h3, h1 = interpolate(ref, x), interpolate(pred, x, cubic=True)
        width = float(row["H_updated_MN"]) - float(row["H_frozen_MN"])
        table.append(dict(profile=case, t_mm=1000 * wall, v_limit_mm=1000 * x,
                          nominal_3D_MN=h3, trace_low_MN=interpolate(ref, x - dx) - dy,
                          trace_high_MN=interpolate(ref, x + dx) + dy,
                          nominal_beam_MN=h1, nominal_delta_MN=h1 - h3,
                          widened_interval_MN=width, scale_ratio=abs(h1 - h3) / width))
    return table


def run():
    rows = [r for r in read(ROOT / "diameter_study" / "sensitivity.csv") if r["test"] == "common"]
    save("contributions.csv", contributions())
    save("moment_origins.csv", moment_origins())
    save("matched_decisions.csv", decisions(rows))
    save("refined_differences.csv", refined_differences())
    save("limit_scenarios.csv", limits(rows))
    save("nominal_forces.csv", nominal_forces())


if __name__ == "__main__":
    run()
