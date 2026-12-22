import argparse
import csv
from itertools import product
from math import isclose, isfinite
from pathlib import Path


HERE = Path(__file__).resolve().parent
CLAY = 'Clay_D2'
SAND = 'Sand_D2t_Dr55'
SECTIONS = ('thin_wall', 'exact_annulus')
MESHES = (40, 80)
THICKNESSES = (0.091, 0.150)
CONTRASTS = ('rF_sand_minus_clay_pp', 'e_clay_minus_sand_pp')


def load_pairs(path):
    groups = {key: {} for key in product(THICKNESSES, SECTIONS, MESHES)}
    with path.open(encoding='utf-8-sig', newline='') as stream:
        for row in csv.DictReader(stream):
            if row['test'] != 'common':
                continue
            key = float(row['t_m']), row['section'], int(row['mesh'])
            profile, force = row['profile'], float(row['H_MN'])
            if key not in groups or profile not in (CLAY, SAND) or not isfinite(force) or force <= 0:
                raise ValueError('Unrecognised profile, section, mesh, wall thickness or force')
            pair = groups[key].setdefault(force, {})
            if profile in pair:
                raise ValueError(f'Duplicate observation at {key}, {force} MN, {profile}')
            r, e = float(row['rF_pct']), float(row['e_pct'])
            vf, vu = float(row['vF_m']), float(row['vU_m'])
            if not all(isfinite(x) and x > 0 for x in (r, e, vf, vu)):
                raise ValueError('Responses and force increments must be positive and finite')
            if not isclose(e, 100 * (vf / vu - 1), abs_tol=1e-10, rel_tol=1e-10):
                raise ValueError('Displacement bias disagrees with the paired displacements')
            pair[profile] = r, e
    forces = sorted(next(iter(groups.values())))
    if len(forces) != 20 or any(sorted(series) != forces for series in groups.values()):
        raise ValueError('All geometry and discretisation combinations require the same 20 forces')
    for series in groups.values():
        if any(set(pair) != {CLAY, SAND} for pair in series.values()):
            raise ValueError('Each force requires both profiles')
    return groups, forces


def paired_responses(groups, forces):
    series = []
    for (thickness, section, mesh), values in groups.items():
        geometry = dict(t_m=thickness, section=section, elements=mesh)
        rows = []
        for index, force in enumerate(forces, 1):
            rc, ec = values[force][CLAY]
            rs, es = values[force][SAND]
            row = dict(geometry, sample=index, H_MN=force,
                       rF_clay_pct=rc, rF_sand_pct=rs, e_clay_pct=ec, e_sand_pct=es,
                       rF_sand_minus_clay_pp=rs - rc, e_clay_minus_sand_pp=ec - es,
                       amplification_clay=ec / rc, amplification_sand=es / rs)
            if any(row[key] == 0 for key in CONTRASTS):
                raise ValueError('A tied sample requires a separate treatment')
            rows.append(row)
        series.append((geometry, rows))
    return series


def neighbouring_samples(series):
    intervals = []
    for geometry, rows in series:
        for key in CONTRASTS:
            for left, right in zip(rows, rows[1:]):
                if left[key] * right[key] < 0:
                    intervals.append(dict(geometry, contrast=key,
                                          sample_left=left['sample'], sample_right=right['sample'],
                                          H_left_MN=left['H_MN'], H_right_MN=right['H_MN'],
                                          left_pp=left[key], right_pp=right[key]))
    return intervals


def upper_force_range(series):
    start = len(series[0][1])
    while start > 0 and all(rows[start - 1][key] > 0 for _, rows in series for key in CONTRASTS):
        start -= 1
    if start == len(series[0][1]):
        raise ValueError('No shared upper range with the specified opposite ordering')
    ranges = []
    for geometry, rows in series:
        selected = rows[start:]
        item = dict(geometry, sample_first=selected[0]['sample'], sample_last=selected[-1]['sample'],
                    n_samples=len(selected), H_first_MN=selected[0]['H_MN'], H_last_MN=selected[-1]['H_MN'])
        for key in CONTRASTS:
            item[key + '_min'] = min(row[key] for row in selected)
            item[key + '_max'] = max(row[key] for row in selected)
        ranges.append(item)
    return ranges


def write_csv(path, records):
    with path.open('w', newline='', encoding='utf-8') as stream:
        writer = csv.DictWriter(stream, fieldnames=list(records[0]), lineterminator='\n')
        writer.writeheader()
        writer.writerows(records)


def main():
    parser = argparse.ArgumentParser(description='Compare soil profiles at matched absolute forces.')
    parser.add_argument('--input', type=Path, default=HERE / 'sensitivity.csv')
    parser.add_argument('--output', type=Path, default=HERE.parent / 'outputs' / 'diameter')
    args = parser.parse_args()
    series = paired_responses(*load_pairs(args.input))
    intervals = neighbouring_samples(series)
    ranges = upper_force_range(series)
    args.output.mkdir(parents=True, exist_ok=True)
    write_csv(args.output / 'ordering_samples.csv', [row for _, rows in series for row in rows])
    write_csv(args.output / 'ordering_intervals.csv', intervals)
    write_csv(args.output / 'ordering_ranges.csv', ranges)


if __name__ == '__main__':
    main()
