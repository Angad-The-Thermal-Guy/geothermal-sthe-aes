"""Regression tests: the claims in the README must keep holding."""
import math
from pathlib import Path

import numpy as np
import pytest
import yaml

from sthe.rating import design_from_yaml, rate, rate_T_dependent
from sthe.geometry import tubes_per_pass
from sthe.thermal import F_one_shell, F_n_shells, RP

ROOT = Path(__file__).resolve().parents[1]
SPEC = yaml.safe_load(open(ROOT / "params/spec.yaml"))


@pytest.fixture(scope="module")
def v1():
    return design_from_yaml(ROOT / "params/v1_htri_as_submitted.yaml")


@pytest.fixture(scope="module")
def v2():
    return design_from_yaml(ROOT / "params/v2_verified.yaml")


def test_one_shell_infeasible_two_shells_F():
    R, P = RP(80, 30, 10, 50)
    assert math.isnan(F_one_shell(P, R))
    assert F_n_shells(P, R, 2) == pytest.approx(0.843, abs=2e-3)


def test_v1_layout_matches_htri(v1):
    assert v1.N == 150
    assert tubes_per_pass(v1.bundle) == [27, 27, 21, 21, 27, 27]
    assert v1.area == pytest.approx(85.496, abs=2e-3)


def test_v1_htri_reproduction(v1):
    r = rate(v1, SPEC, "htri_as_entered")
    assert r["EMTD"] == pytest.approx(20.9, rel=0.01)
    assert r["U_req"] == pytest.approx(939.13, rel=0.01)
    assert r["U"] == pytest.approx(1015.7, rel=0.12)
    assert r["dP_shell_kPa"] == pytest.approx(4.024, rel=0.08)


def test_v1_fails_with_correct_viscosity(v1):
    r = rate(v1, SPEC, "constant")
    assert r["overdesign_pct"] < -30
    assert r["dP_tube_kPa"] > SPEC["hot"]["dP_allow_kPa"]
    # bound independent of the shell-side method
    Rmin = r["R_shell_fouling"] + r["R_wall"] + r["R_tube_fouling"] + r["R_tube_film"]
    assert 1 / Rmin < r["U_req"]


def test_v2_meets_brief(v2):
    r = rate(v2, SPEC, "constant")
    assert r["overdesign_pct"] >= 5.0
    assert r["dP_tube_kPa"] <= 150 and r["dP_shell_kPa"] <= 50
    assert 1.0 <= r["v_tube"] <= 3.0
    assert v2.L <= 6.096
    assert (v2.Nb + 1) % 2 == 1          # odd crosspasses -> nozzles on opposite sides


def test_v2_T_dependent(v2):
    t = rate_T_dependent(v2, SPEC)
    assert t["overdesign_pct"] >= 5.0
    assert t["Tc_out_delivered"] >= 50.0
    assert sum(s["Q_kW"] for s in t["shells"]) == pytest.approx(t["Q_delivered_kW"], rel=1e-9)


def test_v2_pass_velocities(v2):
    r = rate(v2, SPEC, "constant")
    A1 = math.pi * v2.di ** 2 / 4
    for n in tubes_per_pass(v2.bundle):
        v = r["m_hot"] / 1025 / (n * A1)
        assert 1.0 <= v <= 3.0


def test_layout_clearances(v2):
    xy = v2.bundle.xy
    d = np.hypot(xy[:, None, 0] - xy[None, :, 0], xy[:, None, 1] - xy[None, :, 1])
    d[np.diag_indices_from(d)] = 1
    assert d.min() >= v2.Pt - 1e-9                       # no tube closer than the pitch
    assert np.hypot(xy[:, 0], xy[:, 1]).max() + v2.do / 2 <= v2.Dotl / 2 + 1e-9


def test_bell_factors_match_ht_library(v2):
    import ht
    r = rate(v2, SPEC, "constant")
    g = v2.bd_geom()
    assert r["Jc"] == pytest.approx(ht.baffle_correction_Bell(g.Fc, method="HEDH"), rel=1e-6)
    assert r["Jl"] == pytest.approx(ht.baffle_leakage_Bell(g.Ssb, g.Stb, g.Sm, method="HEDH"), rel=1e-6)
    assert r["Jb"] == pytest.approx(ht.bundle_bypassing_Bell(g.Sb / g.Sm, g.Nss, g.Nc, method="HEDH"), rel=0.03)
