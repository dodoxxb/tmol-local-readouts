"""Resolve adjacent rank comparisons within an empirical error radius."""
import numpy as np

TIE = 1e-12


def candidates(scores, radius, tie=TIE):
    """All endpoints touching a pair within 2*radius+tie in the FP32 ordering."""
    x = np.abs(np.asarray(scores, dtype=np.float64))
    if (
        x.ndim != 1
        or not np.isfinite(x).all()
        or not np.isfinite([radius, tie]).all()
        or min(radius, tie) < 0
    ):
        raise ValueError("finite scores and nonnegative finite radii required")
    order = np.argsort(x, kind="stable")
    close = np.diff(x[order]) <= 2 * radius + tie
    return np.union1d(order[:-1][close], order[1:][close])


def review(scores, radius, evaluate, tie=TIE, selector=candidates):
    selected = selector(scores, radius, tie)
    refined = np.array(scores, dtype=np.float64, copy=True)
    if len(selected):
        vals = np.asarray(evaluate(selected), dtype=np.float64)
        if vals.shape != selected.shape or not np.isfinite(vals).all():
            raise ValueError("invalid refinement")
        refined[selected] = vals
    return refined, selected
