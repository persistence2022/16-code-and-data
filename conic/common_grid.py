"""Evaluate the two releases at the same displacement and rotation coordinates."""
import csv
import os
from pathlib import Path
from tempfile import TemporaryDirectory
from importlib.metadata import version

ROOT = Path(__file__).resolve().parents[1]
REFERENCE = ROOT / "research_base/research/pisa_model/results/openpile_reference_curves.csv"
OUT = ROOT / "outputs/conic"


def curve(row, curves):
    component = row["component"]
    args = dict(X=float(row["z_m"]), D=float(row["D_m"]),
                G0=float(row["G0_Pa"]) / 1000, output_length=45)
    if row["model"] == "cowden":
        fn = curves[component].cowden_clay
        args["Su"] = float(row["Su_Pa"]) / 1000
        if component in ("H", "M"):
            args["L"] = float(row["L_m"])
    elif row["model"] == "dunkirk":
        fn = curves[component].dunkirk_sand
        args.update(sig=float(row["sigma_Pa"]) / 1000,
                    Dr=100 * float(row["Dr_fraction"]), L=float(row["L_m"]))
        if component == "m":
            args["p"] = float(row["p_for_m_N_per_m"]) / 1000
    else:
        raise ValueError(row["model"])
    return fn(**args)


def main():
    if version("openpile") != "1.0.3":
        raise RuntimeError("Use OpenPile 1.0.3 for this comparison.")
    from openpile.utils import py_curves, mt_curves, Hb_curves, Mb_curves
    curves = {"p": py_curves, "m": mt_curves, "H": Hb_curves, "M": Mb_curves}
    with REFERENCE.open(encoding="utf-8-sig", newline="") as f:
        records = list(csv.DictReader(f))
    if len(records) != 96 * 41:
        raise ValueError("Expected 96 curves with 41 points each.")
    rows = []
    for start in range(0, len(records), 41):
        original = records[start:start + 41]
        x, y = curve(original[0], curves)
        if len(x) != 45 or len(y) != 45:
            raise ValueError("Expected 45 coordinates per curve in OpenPile 1.0.3.")
        for row, index in zip(original, [0] + list(range(5, 45)), strict=True):
            if float(x[index]) != float(row["x_SI"]):
                raise ValueError(f"Abscissa mismatch on curve {start // 41 + 1}, index {index}.")
            row["reaction_102_SI"] = row.pop("openpile_reaction_SI")
            row["reaction_103_SI"] = float(y[index]) * 1000
            rows.append(row)
    OUT.mkdir(parents=True, exist_ok=True)
    with (OUT / "common_grid.csv").open("w", encoding="utf-8", newline="") as f:
        writer = csv.DictWriter(f, list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


if __name__ == "__main__":
    with TemporaryDirectory(prefix="openpile103-") as cache:
        os.environ["NUMBA_CACHE_DIR"] = cache
        main()
