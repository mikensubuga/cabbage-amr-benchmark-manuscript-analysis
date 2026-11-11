"""Shared tests: cohort-stratified Mantel-Haenszel OR with RBG CI, CMH test, Breslow-Day."""
import numpy as np
from scipy import stats


def mh_full(t):
    """MH OR, Robins-Breslow-Greenland 95% CI, continuity-corrected CMH test, Breslow-Day homogeneity test."""
    T = np.array(t); a, b, c, d = T[:, 0, 0], T[:, 0, 1], T[:, 1, 0], T[:, 1, 1]; n = a + b + c + d
    R, S = a * d / n, b * c / n; P, Q = (a + d) / n, (b + c) / n
    or_ = R.sum() / S.sum()
    var = (P * R).sum() / (2 * R.sum() ** 2) + (P * S + Q * R).sum() / (2 * R.sum() * S.sum()) + (Q * S).sum() / (2 * S.sum() ** 2)
    se = np.sqrt(var); lo, hi = np.exp(np.log(or_) - 1.96 * se), np.exp(np.log(or_) + 1.96 * se)
    m1, n1, m0 = a + b, a + c, c + d
    Ea = m1 * n1 / n; Va = m1 * m0 * n1 * (b + d) / (n ** 2 * (n - 1))
    chi = (abs(a.sum() - Ea.sum()) - 0.5) ** 2 / Va.sum(); p = stats.chi2.sf(chi, 1)
    # Breslow-Day: expected a under common OR
    bd = 0.0
    for ai, m1i, n1i, ni in zip(a, m1, n1, n):
        lo_a, hi_a = max(0, n1i - (ni - m1i)), min(m1i, n1i)
        # solve x(n - m1 - n1 + x) = or * (m1 - x)(n1 - x)
        A = 1 - or_; B = (ni - m1i - n1i) + or_ * (m1i + n1i); C = -or_ * m1i * n1i
        roots = np.roots([A, B, C]) if abs(A) > 1e-12 else np.array([-C / B])
        x = [r.real for r in np.atleast_1d(roots) if abs(r.imag) < 1e-9 and lo_a - 1e-9 <= r.real <= hi_a + 1e-9]
        if not x: continue
        x = x[0]; v = 1 / (1 / x + 1 / (m1i - x) + 1 / (n1i - x) + 1 / (ni - m1i - n1i + x)) if min(x, m1i - x, n1i - x, ni - m1i - n1i + x) > 0 else np.inf
        if np.isfinite(v) and v > 0: bd += (ai - x) ** 2 / v
    bdp = stats.chi2.sf(bd, len(t) - 1) if len(t) > 1 else np.nan
    return or_, lo, hi, p, bdp
