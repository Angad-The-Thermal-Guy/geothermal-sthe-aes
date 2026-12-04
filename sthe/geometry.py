"""Tube-bundle geometry: layout generator and the Bell-Delaware geometric parameters.

Coordinate convention (tubesheet face): x horizontal, y vertical (up).
Baffle cuts are horizontal (top / bottom), so shell-side crossflow is vertical.
Pass-partition lanes:
  2 passes : one horizontal lane (y = 0)
  4 passes : horizontal lane + vertical lane (quadrant)
  6 passes : two horizontal lanes + vertical lane (HTRI layout 1|2 / 4|3 / 5|6)
A lane is a clear gap of `lane` (edge to edge) between the tube rows either side.
"""
from __future__ import annotations

import math
from dataclasses import dataclass, field

import numpy as np


@dataclass
class Bundle:
    Ds: float            # shell ID, m
    do: float            # tube OD, m
    wall: float          # tube wall, m
    Pt: float            # tube pitch, m
    layout: int          # 30 or 90 deg
    passes: int
    Dotl: float          # outer tube limit diameter, m
    lane: float = 12.7e-3
    xy: np.ndarray = field(default=None, repr=False)   # (N,2) tube centres
    pass_id: np.ndarray = field(default=None, repr=False)

    @property
    def di(self) -> float:
        return self.do - 2 * self.wall

    @property
    def N(self) -> int:
        return int(len(self.xy))

    @property
    def Dctl(self) -> float:
        return self.Dotl - self.do

    @property
    def Lbb(self) -> float:
        return self.Ds - self.Dotl

    @property
    def Pp(self) -> float:
        """Row pitch parallel to (vertical) crossflow."""
        return self.Pt if self.layout == 90 else self.Pt * math.sqrt(3) / 2

    @property
    def has_vertical_lane(self) -> bool:
        return self.passes >= 4


def bundle_bypass_clearance(Ds: float) -> float:
    """Diametral bundle-to-shell clearance Lbb for a TEMA S (split-ring) floating head.
    Linear fit anchored on HTRI's value for v1 (457.2 - 414.028 = 43.17 mm)."""
    return 0.019 * Ds + 0.0345


def _row_positions(r_max: float, Pp: float, gap: float, passes: int, n_mid: int):
    """Vertical positions (y) of tube rows, with horizontal pass lanes."""
    ys = []
    if passes == 2 or passes == 4:
        # lane at y=0: first rows at +-(Pp+gap)/2 ... (gap measured centre-to-centre extra)
        y0 = (Pp + gap) / 2
        k = 0
        while y0 + k * Pp <= r_max + 1e-9:
            ys += [y0 + k * Pp, -(y0 + k * Pp)]
            k += 1
        bands = None
    elif passes == 6:
        # middle band of n_mid rows centred on 0, lanes above and below it
        half = (n_mid - 1) / 2 * Pp
        mid = [(-half + i * Pp) for i in range(n_mid)]
        ys += mid
        y_top = half + Pp + gap
        k = 0
        while y_top + k * Pp <= r_max + 1e-9:
            ys += [y_top + k * Pp, -(y_top + k * Pp)]
            k += 1
    else:
        raise ValueError("passes must be 2, 4 or 6")
    return sorted(ys)


def make_bundle(Ds, do, wall, Pt, layout, passes, Dotl=None, lane=12.7e-3) -> Bundle:
    """Generate the tube layout that fits inside the OTL with the pass lanes.

    Rows across a pass lane are (do + lane) apart centre-to-centre. For 6 passes the
    number of rows in the middle band is chosen to maximise tubes and balance passes.
    Without a vertical lane the column offset (0 or Pt/2) giving more tubes is used.
    """
    if Dotl is None:
        Dotl = Ds - bundle_bypass_clearance(Ds)
    b = Bundle(Ds, do, wall, Pt, layout, passes, Dotl, lane)
    r_max = (Dotl - do) / 2
    Pp = b.Pp
    gap = max(do + lane - Pp, 0.0)
    xc = (do + lane) / 2
    best = None
    for n_mid in (range(1, 9) if passes == 6 else [0]):
        ys = _row_positions(r_max, Pp, gap, passes, n_mid)
        for off in ((0.0,) if b.has_vertical_lane else (0.0, Pt / 2)):
            pts = []
            for j, y in enumerate(ys):
                sh = (Pt / 2) * (j % 2) if layout == 30 else 0.0
                if b.has_vertical_lane:
                    xs = []
                    k = 0
                    while xc + sh + k * Pt <= r_max + 1e-9:
                        xs += [xc + sh + k * Pt, -(xc + sh + k * Pt)]
                        k += 1
                else:
                    n = int(r_max / Pt) + 2
                    xs = [k * Pt + off + sh for k in range(-n, n + 1)]
                pts += [(x, y) for x in xs if math.hypot(x, y) <= r_max + 1e-9]
            if not pts:
                continue
            pts = np.array(pts)
            pid = _assign_passes(pts, passes, n_mid, Pp, ys)
            counts = np.bincount(pid, minlength=passes + 1)[1:]
            score = len(pts) - 0.5 * (counts.max() - counts.min())
            if best is None or score > best[0]:
                best = (score, pts, pid)
    b.xy, b.pass_id = best[1], best[2]
    return b


def _assign_passes(pts, passes, n_mid, Pp, ys):
    x, y = pts[:, 0], pts[:, 1]
    pid = np.zeros(len(pts), dtype=int)
    if passes == 2:
        pid[y > 0] = 1
        pid[y < 0] = 2
    elif passes == 4:
        pid[(y > 0) & (x < 0)] = 1
        pid[(y > 0) & (x > 0)] = 2
        pid[(y < 0) & (x > 0)] = 3
        pid[(y < 0) & (x < 0)] = 4
    else:
        half = (n_mid - 1) / 2 * Pp + 1e-9
        top, bot = y > half, y < -half
        mid = ~top & ~bot
        pid[top & (x < 0)] = 1
        pid[top & (x > 0)] = 2
        pid[mid & (x > 0)] = 3
        pid[mid & (x < 0)] = 4
        pid[bot & (x < 0)] = 5
        pid[bot & (x > 0)] = 6
    return pid


def tubes_per_pass(b: Bundle):
    return np.bincount(b.pass_id, minlength=b.passes + 1)[1:].tolist()


# ---------------------------------------------------------------------------
# Bell-Delaware geometric parameters (Taborek, HEDH 3.3.2 / Serth & Lestina ch. 6)
# ---------------------------------------------------------------------------
@dataclass
class BDGeom:
    Bc: float        # baffle cut (fraction of Ds)
    Lbc: float       # central baffle spacing, m
    Lbi: float       # inlet spacing, m
    Lbo: float       # outlet spacing, m
    Nb: int          # number of baffles
    Lsb: float       # shell-to-baffle diametral clearance, m
    Ltb: float       # tube-to-baffle-hole diametral clearance, m
    Nss: int         # sealing-strip pairs
    # derived
    theta_ds: float = 0.0
    theta_ctl: float = 0.0
    Fw: float = 0.0
    Fc: float = 0.0
    Sm: float = 0.0
    Sw: float = 0.0
    Ssb: float = 0.0
    Stb: float = 0.0
    Sb: float = 0.0
    Nc: float = 0.0
    Ntcw: float = 0.0
    Dw: float = 0.0


def bell_geometry(b: Bundle, Bc, Lbc, Lbi, Lbo, Nb, Lsb, Ltb, Nss) -> BDGeom:
    g = BDGeom(Bc, Lbc, Lbi, Lbo, Nb, Lsb, Ltb, Nss)
    Ds, do, Pt, Dctl = b.Ds, b.do, b.Pt, b.Dctl
    g.theta_ds = 2 * math.acos(1 - 2 * Bc)
    arg = min(1.0, max(-1.0, Ds * (1 - 2 * Bc) / Dctl))
    g.theta_ctl = 2 * math.acos(arg)
    g.Fw = g.theta_ctl / (2 * math.pi) - math.sin(g.theta_ctl) / (2 * math.pi)
    g.Fc = 1 - 2 * g.Fw
    # crossflow area at the bundle centreline (30 and 90 deg layouts)
    g.Sm = Lbc * (b.Lbb + Dctl / Pt * (Pt - do))
    # window flow area
    Swg = Ds ** 2 / 8 * (g.theta_ds - math.sin(g.theta_ds))
    Swt = b.N * g.Fw * math.pi * do ** 2 / 4
    g.Sw = Swg - Swt
    g.Dw = 4 * g.Sw / (math.pi * do * b.N * g.Fw + Ds * g.theta_ds)
    # leakage areas
    g.Ssb = math.pi * Ds * Lsb / 2 * (1 - g.theta_ds / (2 * math.pi))
    g.Stb = math.pi / 4 * ((do + Ltb) ** 2 - do ** 2) * b.N * (1 - g.Fw)
    # bypass area: vertical pass lane is parallel to the vertical crossflow
    Lpl = (b.lane / 2) if b.has_vertical_lane else 0.0
    g.Sb = Lbc * (b.Lbb + Lpl)
    g.Nc = Ds * (1 - 2 * Bc) / b.Pp
    g.Ntcw = 0.8 / b.Pp * (Ds * Bc - (Ds - Dctl) / 2)
    return g


def baffle_layout(L_tube, t_ts, Lbc, Lb_end_min):
    """Number of baffles and end spacings for a given central spacing.

    Baffled length = L_tube - 2 t_ts. End spaces are equal and at least Lb_end_min
    (room for the shell nozzle) and at least Lbc."""
    Lb = L_tube - 2 * t_ts
    end_min = max(Lbc, Lb_end_min)
    Nb = int(math.floor((Lb - 2 * end_min) / Lbc)) + 1
    Nb = max(Nb, 1)
    end = (Lb - (Nb - 1) * Lbc) / 2
    return Nb, end, end
