import csv
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "outputs" / "joint"
H_REF_MN = 21.8855724205542


def load(path):
    with path.open(encoding="utf-8-sig", newline="") as source:
        return list(csv.DictReader(source))


def produce():
    OUT.mkdir(exist_ok=True, parents=True)
    data = load(ROOT / "Load_intervals" / "displacement_limits.csv")
    thresholds = load(OUT / "fe_endpoints.csv")
    joint = {(r["profile"], int(r["wall_mm"]), r["section"], int(r["elements"]), r["branch"]):
             float(r["H_joint_MN"]) for r in thresholds if float(r["su_factor"]) == 1.}
    if len(data) != 16 or len(joint) != 32:
        raise ValueError("Expected 16 baseline pairs of finite element solutions.")
    step = H_REF_MN / 20
    counts = []
    for point in range(20):
        shift = point / 20
        forces = [(k - shift) * step for k in range(1, 21)]
        disp_count, joint_count = 0, 0
        for rec in data:
            key = (rec['profile'], round(1000 * float(rec['t_m'])), rec['section'], int(rec['elements']))
            f, u = float(rec['H_frozen_MN']), float(rec['H_updated_MN'])
            jf, ju = joint[(*key, 'frozen')], joint[(*key, 'updated')]
            if not (f < u and jf < ju):
                raise ValueError("The order of the critical loads changed.")
            disp_count += sum(f < h <= u for h in forces)
            joint_count += sum(jf < h <= ju for h in forces)
        counts.append(dict(phase=shift, first_fraction=(20-point)/400,
                           last_fraction=(400-point)/400, first_MN=forces[0],
                           last_MN=forces[-1], step_MN=step, cases=len(data)*len(forces),
                           displacement_only=disp_count, joint=joint_count))
    with (OUT / "force_sampling.csv").open("w", encoding="utf-8-sig", newline="") as file:
        writer = csv.DictWriter(file, fieldnames=list(counts[0]))
        writer.writeheader()
        writer.writerows(counts)


if __name__ == "__main__":
    produce()
