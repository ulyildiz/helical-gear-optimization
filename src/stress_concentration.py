"""stress_concentration.py -- fatigue stress-concentration factors of shaft shoulders, Shigley 10th ed.

    (1)  K_t, K_ts     Figs. A-15-9 (bending) and A-15-8 (torsion), read at (D/d, r/d). The curves of the figures are
                       kept in Kt_sekil_A15_9.csv and Kts_sekil_A15_8.csv (digitized from the vector drawing of the book).
                       Linear interpolation in r/d and in D/d. Below the smallest D/d curve or above the largest one
                       the nearest curve is used (no extrapolation). Outside the r/d range of a curve an error is raised.
    (2)  sqrt(a)       Neuber constant of steel, S_ut in kpsi, sqrt(a) in sqrt(in)                    Eqs. 6-35a, 6-35b
    (3)  q             q = 1 / (1 + sqrt(a) / sqrt(r))                                                        Eq. 6-34
    (4)  K_f, K_fs     K_f = 1 + q (K_t - 1),  K_fs = 1 + q_s (K_ts - 1)                                      Eq. 6-32

A section without a shoulder has K_f = K_fs = 1 (Eq. 6-30: no notch, no concentration).

A row of mil_kesitleri.csv may give K_t and K_ts itself (given_notch): retaining-ring grooves, read from
Figs. A-15-16 (bending) and A-15-17 (torsion), which are not digitized into CSV curves; q and Eq. 6-32 are the same.
"""
import bisect
import csv
import math
from dataclasses import dataclass
from pathlib import Path

_MPA_PER_KPSI = 6.894757
_MM_PER_IN = 25.4


class KtChart:
    """Curves of one stress-concentration figure: K as a function of r/d for a few values of D/d."""

    def __init__(self, csv_path):
        with open(csv_path, newline="", encoding="utf-8-sig") as f:
            table = [row for row in csv.reader(f) if row]
        self.name = Path(csv_path).name
        self.D_d = tuple(float(x) for x in table[0][1:])
        if list(self.D_d) != sorted(set(self.D_d)):
            raise ValueError(f"{self.name}: D/d columns must increase")
        self.curves = []
        for j in range(len(self.D_d)):
            points = [(float(row[0]), float(row[j + 1])) for row in table[1:] if row[j + 1].strip()]
            if len(points) < 2:
                raise ValueError(f"{self.name}: the curve D/d = {self.D_d[j]:g} has no data")
            self.curves.append((tuple(p[0] for p in points), tuple(p[1] for p in points)))

    def _on_curve(self, j, r_d):
        axis, values = self.curves[j]
        if not axis[0] - 1e-12 <= r_d <= axis[-1] + 1e-12:
            raise ValueError(f"{self.name}: r/d = {r_d:.4f} is outside the curve D/d = {self.D_d[j]:g} "
                             f"({axis[0]:g} .. {axis[-1]:g})")
        k = max(0, min(bisect.bisect_right(axis, r_d) - 1, len(axis) - 2))
        t = (r_d - axis[k]) / (axis[k + 1] - axis[k])
        return values[k] + (values[k + 1] - values[k]) * t

    def __call__(self, D_d, r_d):
        """K at (D/d, r/d), linear between the two neighbouring D/d curves (nearest curve outside them)."""
        if D_d <= self.D_d[0]:
            return self._on_curve(0, r_d)
        if D_d >= self.D_d[-1]:
            return self._on_curve(len(self.D_d) - 1, r_d)
        j = bisect.bisect_right(self.D_d, D_d) - 1
        if D_d == self.D_d[j]:                     # on a curve: do not ask the neighbour for this r/d
            return self._on_curve(j, r_d)
        low, high = self._on_curve(j, r_d), self._on_curve(j + 1, r_d)
        return low + (high - low) * (D_d - self.D_d[j]) / (self.D_d[j + 1] - self.D_d[j])


def neuber_sqrt_a(S_ut, torsion=False):
    """(2) sqrt(a) in sqrt(mm) for steel of ultimate strength S_ut [MPa] (Eqs. 6-35a / 6-35b)."""
    s = S_ut / _MPA_PER_KPSI
    if torsion:
        root_in = 0.190 - 2.51e-3 * s + 1.35e-5 * s ** 2 - 2.67e-8 * s ** 3
    else:
        root_in = 0.246 - 3.08e-3 * s + 1.51e-5 * s ** 2 - 2.67e-8 * s ** 3
    return root_in * math.sqrt(_MM_PER_IN)


def notch_sensitivity(r, S_ut, torsion=False):
    """(3) q for the notch radius r [mm] (Eq. 6-34)."""
    return 1 / (1 + neuber_sqrt_a(S_ut, torsion) / math.sqrt(r))


@dataclass(frozen=True)
class Notch:
    """Stress concentration of one shaft section. r, D in mm; all zero / one for a section without a shoulder."""
    d: float
    D: float
    r: float
    K_t: float
    q: float
    K_f: float
    K_ts: float
    q_s: float
    K_fs: float


def given_notch(d, D, r, K_t, K_ts, S_ut):
    """Notch with K_t, K_ts read from a chart outside this module; r [mm] gives q. K_t = K_ts = 1: no concentration."""
    D = d if D is None else D
    if K_t == 1 and K_ts == 1:
        return Notch(d, D, 0.0, 1.0, 0.0, 1.0, 1.0, 0.0, 1.0)
    if not r > 0:
        raise ValueError(f"a section with K_t = {K_t:g}, K_ts = {K_ts:g} needs a positive radius, got {r}")
    q, q_s = notch_sensitivity(r, S_ut), notch_sensitivity(r, S_ut, torsion=True)
    return Notch(d, D, r, K_t, q, 1 + q * (K_t - 1), K_ts, q_s, 1 + q_s * (K_ts - 1))


def shoulder(d, D, r_max, S_ut, kt_bending, kt_torsion):
    """Notch of a shoulder from d up to D. The fillet radius is r = min(r_max, shoulder height (D - d) / 2).

    D = None, or D not larger than d, means there is no shoulder: K_f = K_fs = 1."""
    if D is None or D <= d:
        return Notch(d, d, 0.0, 1.0, 0.0, 1.0, 1.0, 0.0, 1.0)
    r = min(r_max, (D - d) / 2)
    if not r > 0:
        raise ValueError(f"fillet radius must be positive, got {r}")
    K_t, K_ts = kt_bending(D / d, r / d), kt_torsion(D / d, r / d)
    q, q_s = notch_sensitivity(r, S_ut), notch_sensitivity(r, S_ut, torsion=True)
    return Notch(d, D, r, K_t, q, 1 + q * (K_t - 1), K_ts, q_s, 1 + q_s * (K_ts - 1))
