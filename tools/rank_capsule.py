"""Rank fixed-input endpoints by absolute score, selectively restoring double precision."""

import argparse
import hashlib
import json
from pathlib import Path
import numpy as np
from fixed_inputs import native_snapshot, read_capsule
from rank_review import TIE, review
from selected_fp64 import NativeDoubleReadout


def rank(path, lib, device="cpu", *, radius, decimals=None, full=False):
    r = read_capsule(path)
    if not np.isfinite(radius) or radius < 0:
        raise ValueError("invalid radius")
    if decimals is not None and not 0 <= decimals <= 15:
        raise ValueError("choose 0–15 decimal places")
    scores = (
        native_snapshot(r, lib, device).evaluate()[0].cpu().numpy().astype(np.float64)
    )
    if decimals is not None:
        scores = np.round(scores, decimals)
        radius += 0.5 * 10 ** (-decimals)
    oracle = NativeDoubleReadout(r, lib)
    if full:
        rows = np.arange(len(scores))
        final = oracle.selected(rows)
    else:
        final, rows = review(scores, radius, oracle.selected)
    selected = set(map(int, rows))
    return dict(
        capsule_sha256=hashlib.sha256(path.read_bytes()).hexdigest(),
        occurrence=json.loads(str(r["occurrence"])),
        device=device,
        empirical_error_radius=radius,
        decision_tolerance=TIE,
        decimal_places=decimals,
        reviewed=len(rows),
        endpoints=len(scores),
        order="descending absolute score, stable input order for exact ties",
        values=[
            dict(
                row=int(i),
                source=int(r["keys"][i, 0]),
                partner_block=int(r["keys"][i, 1]),
                original=float(scores[i]),
                score=float(final[i]),
                reviewed=int(i) in selected,
            )
            for i in np.argsort(-np.abs(final), kind="stable")
        ],
    )


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("capsule", type=Path)
    ap.add_argument("--lib", required=True, type=Path)
    ap.add_argument("--device", default="cpu")
    ap.add_argument("--radius", type=float, required=True, help="Upper error radius in score units for the current device and preparation")
    ap.add_argument("--decimals", type=int)
    ap.add_argument("--full", action="store_true")
    ap.add_argument("--out", type=Path, required=True)
    a = ap.parse_args()
    a.out.write_text(
        json.dumps(
            rank(
                a.capsule, a.lib, a.device, radius=a.radius, decimals=a.decimals, full=a.full
            ),
            indent=2,
        )
        + "\n"
    )
