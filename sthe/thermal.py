"""Mean temperature difference and effectiveness relations."""
from __future__ import annotations

import math


def lmtd_counterflow(Th_in, Th_out, Tc_in, Tc_out):
    d1, d2 = Th_in - Tc_out, Th_out - Tc_in
    if abs(d1 - d2) < 1e-9:
        return d1
    return (d1 - d2) / math.log(d1 / d2)


def RP(Th_in, Th_out, Tc_in, Tc_out):
    """R and P with the shell-side (cold) stream as reference."""
    R = (Th_in - Th_out) / (Tc_out - Tc_in)
    P = (Tc_out - Tc_in) / (Th_in - Tc_in)
    return R, P


def F_one_shell(P, R):
    """Bowman-Mueller-Nagle F for one shell pass, 2n tube passes. NaN if infeasible."""
    S = math.sqrt(R * R + 1)
    if abs(R - 1) < 1e-9:
        num = S * P / (1 - P)
        a, b = 2 - P * (2 - S), 2 - P * (2 + S)
        if a / b <= 0:
            return float("nan")
        return num / math.log(a / b)
    W = (1 - P * R) / (1 - P)
    if W <= 0:
        return float("nan")
    a, b = 2 - P * (R + 1 - S), 2 - P * (R + 1 + S)
    if b == 0 or a / b <= 0:
        return float("nan")
    return S * math.log(W) / ((R - 1) * math.log(a / b))


def F_n_shells(P, R, N):
    """F for N shells in series (Bowman): convert overall P to per-shell P."""
    if N == 1:
        return F_one_shell(P, R)
    if abs(R - 1) < 1e-9:
        P1 = P / (N - (N - 1) * P)
    else:
        X = ((1 - P * R) / (1 - P)) ** (1 / N)
        P1 = (X - 1) / (X - R)
    return abs(F_one_shell(P1, R))


def eps_E_shell(NTU, Cr):
    """Effectiveness, one shell pass, even number of tube passes (TEMA E)."""
    s = math.sqrt(1 + Cr ** 2)
    e = math.exp(-NTU * s)
    return 2 / (1 + Cr + s * (1 + e) / (1 - e))
