"""Independent double-precision fixed-support electrostatic reference."""

import math

PARAMETERS = (
    "D",
    "D0",
    "S",
    "min_dis",
    "max_dis",
    "cutoff_offset",
    "min_score",
    "low_score",
    "low_deriv",
    "high_score",
    "high_deriv",
)


def hermite_v_dv(x, x0, p0, d0, x1, p1, d1):
    t = (x - x0) / (x1 - x0)
    dp0 = d0 * (x1 - x0)
    dp1 = d1 * (x1 - x0)
    p = p0 + t * (
        dp0 + t * (-2 * dp0 - dp1 - 3 * p0 + 3 * p1 + t * (dp0 + dp1 + 2 * p0 - 2 * p1))
    )
    dp = dp0 + t * (
        -4 * dp0 - 2 * dp1 - 6 * p0 + 6 * p1 + t * (3 * dp0 + 3 * dp1 + 6 * p0 - 6 * p1)
    )
    return p, dp / (x1 - x0)


def hermite_to_zero_v_dv(x, x0, p0, d0, x1):
    t = (x - x0) / (x1 - x0)
    dp0 = d0 * (x1 - x0)
    p = p0 + t * (dp0 + t * (-2 * dp0 - 3 * p0 + t * (dp0 + 2 * p0)))
    dpdt = dp0 + t * (-4 * dp0 - 6 * p0 + t * (3 * dp0 + 6 * p0))
    return p, dpdt / (x1 - x0)


def elec_eps_deps(dist, P):
    D, D0, S = P["D"], P["D0"], P["S"]
    e = math.exp(-dist * S)
    eps = D - 0.5 * (D - D0) * (2 + 2 * dist * S + dist * dist * S * S) * e
    deps = 0.5 * (D - D0) * dist * dist * S * S * S * e
    return eps, deps


def elec_pair_v_dv(dist, q1, q2, P):
    """Inter-block non-bonded (weight 1) fa_elec value and dE/ddist."""
    eiej = q1 * q2
    if eiej == 0.0:
        return 0.0, 0.0
    low0, low1 = P["min_dis"] - 0.25, P["min_dis"] + 0.25
    hi0, hi1 = P["max_dis"] - 1.0, P["max_dis"]
    if dist < low0:
        return eiej * P["min_score"], 0.0
    if dist < low1:
        p, dp = hermite_v_dv(
            dist,
            low0,
            eiej * P["min_score"],
            0.0,
            low1,
            eiej * P["low_score"],
            eiej * P["low_deriv"],
        )
        return p, dp
    if dist < hi0:
        eps, deps = elec_eps_deps(dist, P)
        v = eiej * (322.0637 / (dist * eps) - P["cutoff_offset"])
        dv = -322.0637 * eiej * (eps + dist * deps) / (dist * dist * eps * eps)
        return v, dv
    if dist < hi1:
        return hermite_to_zero_v_dv(
            dist, hi0, eiej * P["high_score"], eiej * P["high_deriv"], hi1
        )
    return 0.0, 0.0
