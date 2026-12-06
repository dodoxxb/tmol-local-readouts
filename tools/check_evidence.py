"""Recompute the three comparisons on the project page from the shipped records."""
import argparse
import csv
import json
import math
from itertools import groupby
from pathlib import Path
from statistics import mean

ROOT = Path(__file__).resolve().parents[1]
PANELS = {"original": "endpoint-replay", "reporter": "reporter-replay", "pigment": "pigment-replay"}


def records(name):
    with (ROOT / "evidence" / name).open(newline="") as handle:
        return list(csv.DictReader(handle))


def ranks(values):
    order = sorted(range(len(values)), key=values.__getitem__)
    ranked = [0.0] * len(values)
    start = 1
    for _, group in groupby(order, key=values.__getitem__):
        indices = list(group)
        for index in indices:
            ranked[index] = start + (len(indices) - 1) / 2
        start += len(indices)
    return ranked


def spearman(x, y):
    a, b = ranks(x), ranks(y)
    a0, b0 = mean(a), mean(b)
    return sum((u-a0)*(v-b0) for u,v in zip(a,b)) / math.sqrt(
        sum((u-a0)**2 for u in a) * sum((v-b0)**2 for v in b))


def screening(rows, panels):
    eligible = [r for r in rows if r["panel"] in panels and r["net_missed"] != ""]
    return {"eligible": len(eligible),
            "net_missed_cases": sum(int(r["net_missed"]) > 0 for r in eligible),
            "sign_mass_missed_cases": sum(int(r["sign_mass_missed"]) > 0 for r in eligible)}


def chart_numbers():
    refinement = json.loads((ROOT / "evidence/1mbo-refinement.json").read_text())
    def lys96(model):
        return next(s for s in refinement["models"][model]["sites"] if s["site"] == ["A",96,"","LYS"])
    original, redo = lys96("original"), lys96("redo")
    shifts = [r for r in records("2fr3-shifts.csv") if all(r[k] for k in
              ("score", "free_H", "bound_H", "free_N", "bound_N"))]
    response = [math.hypot(float(r["bound_H"]) - float(r["free_H"]),
                0.154 * (float(r["bound_N"]) - float(r["free_N"]))) for r in shifts]
    return {
        "1MBO": {"O1A_change": redo["endpoints"]["O1A"] - original["endpoints"]["O1A"],
                 "Lys96_change": redo["table_score"] - original["table_score"]},
        "2FR3": {"matched_residues": len(shifts),
                 "electrostatic_rho": spearman([abs(float(r["score"])) for r in shifts], response),
                 "distance_rho": spearman([float(r["minus_distance"]) for r in shifts], response)}}


def check_snapshots(data, rows):
    from screen import measure

    checked = 0
    for row in rows:
        if not row["endpoints"]:
            continue
        snapshot = data / PANELS[row["panel"]] / (row["component"] + ".npz")
        result = measure(snapshot, row["panel"])
        if result["endpoints"] != int(row["endpoints"]):
            raise ValueError(f"Endpoint count changed for {snapshot.name}")
        top = result["top"].get("5")
        for method, column in (("net", "net_missed"), ("signed_mass", "sign_mass_missed")):
            value = "" if top is None else str(top["methods"][method]["missed"])
            if value != row[column]:
                raise ValueError(f"Top-five mismatch for {snapshot.name} using {method}")
        checked += 1
    return checked


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--snapshots", type=Path, metavar="DATA", help="Also run exhaustive and bounded search on the extracted data directory (requires NumPy).")
    args = parser.parse_args()
    rows = records("top5.csv")
    result = chart_numbers()
    for name, panels in (("original_and_reporter", {"original","reporter"}), ("pigment", {"pigment"})):
        result[name] = screening(rows, panels)
    if args.snapshots:
        result["snapshots_recomputed"] = check_snapshots(args.snapshots, rows)
    print(json.dumps(result, indent=2, allow_nan=False))
