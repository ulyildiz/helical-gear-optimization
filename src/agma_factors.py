"""agma_factors.py -- AGMA factors that are calculated, not looked up (Shigley SI notation).

Pure functions; they import nothing from the other modules.

(1) Stress-cycle factors Y_N and Z_N  (Shigley Figs. 14-14 and 14-15, ANSI/AGMA 2001-D04)

    The strength numbers S_t and S_c are for 10^7 load cycles. Y_N and Z_N scale them to the
    design life N. At N = 10^7 both are returned as exactly 1.

    Y_N, bending, case-carburized steel (dashed curve in Fig. 14-14):
        N <= 10^3                : Y_N = 6.1514 (10^3)^-0.1192   (flat part of the curve, = 2.70)
        10^3 <= N <= 3 x 10^6    : Y_N = 6.1514 N^-0.1192
        3 x 10^6 < N <= 10^10    : shaded zone, between
                                     lower curve  Y_N = 1.6831 N^-0.0323   (= 1.000 at 10^7)
                                     upper curve  Y_N = 1.3558 N^-0.0178

    Z_N, pitting, all steels except nitrided (Fig. 14-15):
        N <= 10^4                : Z_N = 2.466 (10^4)^-0.056     (flat part of the curve, = 1.47)
        10^4 <= N <= 10^7        : Z_N = 2.466 N^-0.056
        10^7 < N <= 10^10        : shaded zone, between
                                     lower curve  Z_N = 2.466 N^-0.056     (the same curve, continued)
                                     upper curve  Z_N = 1.4488 N^-0.023

    The shaded zone is the designer's choice (pitchline velocity, material cleanliness, residual
    stress, ductility, lubrication ...). `zone="lower"` is the conservative curve and the default;
    `zone="upper"` is the one Shigley uses in Examples 14-4 and 14-5.

    Cycle count of each gear: N is the number of cycles of THAT gear. If N_L is the pinion life,
    the gear turns N_L / m_G times, so evaluate the gear with N = N_L / m_G (Shigley, Sec. 14-13).

(2) Mesh alignment factor C_ma  (Shigley Eq. 14-34, Table 14-9)

    C_ma = A + B F + C F^2, with F the face width in INCHES (Table 14-9 is inch based).
    The function takes b in mm and converts.

(3) Dynamic factor K_v  (Shigley Eqs. 14-27 to 14-29, SI form)

    B = 0.25 (12 - Q_v)^(2/3)          A = 50 + 56 (1 - B)
    K_v = ((A + sqrt(200 V)) / A)^B    V = pitch-line velocity in m/s            (14-28)
    V_max = (A + (Q_v - 3))^2 / 200    highest V the equation is meant for [m/s] (14-29)

    V = pi d_P n_P / 60000 with d_P in mm and n_P in rev/min. K_v depends only on the geometry
    (through d_P), not on the face width.

(4) Size factor K_s  (Shigley Sec. 14-10, Eq. (a))

    K_s = 1.192 (F sqrt(Y) / P)^0.0535, but not less than 1.

    The equation comes from the Marin size factor, so it is INCH based: F in inches and P in teeth
    per inch (the normal diametral pitch, P = 25.4 / m_n). Y is the Lewis form factor of Table 14-2
    at N teeth, interpolated linearly in N. The functions take mm and convert.
    (Shigley's Example 14-4 puts mm straight into the equation and gets 1.47; Example 14-5, which is
    the helical pair, converts to inches and gets 1.043. The inch form is the one used here.)

(5) Load-distribution factor K_H = K_m  (Shigley Eqs. 14-30 to 14-35)

    K_H = 1 + C_mc (C_pf C_pm + C_ma C_e)                                        (14-30)

    C_pf is Eq. 14-32 in its SI form (b and d_P in mm). F/(10 d_P) is never taken below 0.05.
        b <= 25 mm            : C_pf = b/(10 d_P) - 0.025
        25 < b <= 425 mm      : C_pf = b/(10 d_P) - 0.0375 + 4.92e-4 b
        425 < b <= 1000 mm    : C_pf = b/(10 d_P) - 0.1109 + 8.15e-4 b - 3.53e-7 b^2
    C_mc, C_pm, C_e are constants of the AGMA class; C_ma is function (2).
    The procedure holds for b / d_P <= 2 (Sec. 14-11); outside that the function raises ValueError.

(6) Bending geometry factor Y_J (Shigley's J), helical gears  (Figs. 14-7 and 14-8)

    Y_J = J_olcek * J'(psi, N) * M(psi, N_m)

    J'  Fig. 14-7: factor of the gear with N teeth when it meshes with a 75-tooth gear.
    M   Fig. 14-8: multiplier for a mating gear other than 75 teeth (M = 1 at 75 teeth). With the
        switch J_carpan_es = 1 it is read at the MATING gear's tooth count, with 0 at the gear's own
        (Shigley's Example 14-5 does the latter).
    J_olcek  scale factor for sensitivity checks (1 = chart value).

    The charts are tables (GeometryFactorTables in constants.py), not values per candidate. Reading a
    value at helix angle psi [deg] and tooth count N: linear in psi along every tooth-count row,
    then linear in 1/N across the rows. The tooth count is the REAL count (Example 14-5).
    psi outside the chart raises OutsideChartError; so does N outside it, unless J_uzat = 1, which
    continues the last segment in 1/N (the charts start at 20 teeth).
"""

import math

MM_PER_INCH = 25.4

REFERENCE_LIFE = 1.0e7          # cycles at which S_t and S_c are defined, Y_N = Z_N = 1
N_CHART_MIN = 1.0e2             # range of Figs. 14-14 and 14-15
N_CHART_MAX = 1.0e10

# Y_N, case carburized
_YN_CURVE = (6.1514, -0.1192)   # coefficient, exponent
_YN_FLAT_BELOW = 1.0e3          # Y_N is constant below this N
_YN_CORNER = 3.0e6              # the curve ends here; the shaded zone starts
_YN_ZONE = {"lower": (1.6831, -0.0323), "upper": (1.3558, -0.0178)}

# Z_N, steels other than nitrided
_ZN_CURVE = (2.466, -0.056)
_ZN_FLAT_BELOW = 1.0e4
_ZN_CORNER = REFERENCE_LIFE
_ZN_ZONE = {"lower": _ZN_CURVE, "upper": (1.4488, -0.023)}

# Lewis form factor Y, Table 14-2 (20 deg full-depth teeth, diametral pitch 1): (teeth, Y)
_LEWIS_TABLE = (
    (12, 0.245), (13, 0.261), (14, 0.277), (15, 0.290), (16, 0.296), (17, 0.303),
    (18, 0.309), (19, 0.314), (20, 0.322), (21, 0.328), (22, 0.331), (24, 0.337),
    (26, 0.346), (28, 0.353), (30, 0.359), (34, 0.371), (38, 0.384), (43, 0.397),
    (50, 0.409), (60, 0.422), (75, 0.435), (100, 0.447), (150, 0.460), (300, 0.472),
    (400, 0.480),
)
_LEWIS_RACK = 0.485             # last row of Table 14-2 (infinite tooth count)

# Eq. 14-32, SI form: (largest b of the range [mm], constant, coefficient of b, coefficient of b^2)
_CPF_RANGES = (
    (25.0, -0.025, 0.0, 0.0),
    (425.0, -0.0375, 4.92e-4, 0.0),
    (1000.0, -0.1109, 8.15e-4, -3.53e-7),
)
_CPF_MIN_RATIO = 0.05           # F/(10 d_P) is not taken below this
_MAX_FACE_TO_DIAMETER = 2.0     # b / d_P limit of the K_H procedure (Sec. 14-11)


def _check(N, zone):
    if zone not in ("lower", "upper"):
        raise ValueError(f"zone must be 'lower' or 'upper', got {zone!r}")
    if not N_CHART_MIN <= N <= N_CHART_MAX:
        raise ValueError(f"N = {N:g} is outside the range of the stress-cycle charts "
                         f"({N_CHART_MIN:g} to {N_CHART_MAX:g} cycles)")


def bending_cycle_factor(N, zone="lower"):
    """Y_N for case-carburized steel at N load cycles of the gear (Fig. 14-14). Exactly 1 at N = 10^7."""
    _check(N, zone)
    if N == REFERENCE_LIFE:
        return 1.0
    if N <= _YN_CORNER:
        coeff, exponent = _YN_CURVE
        return coeff * max(N, _YN_FLAT_BELOW) ** exponent
    coeff, exponent = _YN_ZONE[zone]
    return coeff * N ** exponent


def pitting_cycle_factor(N, zone="lower"):
    """Z_N for steel other than nitrided at N load cycles of the gear (Fig. 14-15). Exactly 1 at N = 10^7."""
    _check(N, zone)
    if N == REFERENCE_LIFE:
        return 1.0
    if N <= _ZN_CORNER:
        coeff, exponent = _ZN_CURVE
        return coeff * max(N, _ZN_FLAT_BELOW) ** exponent
    coeff, exponent = _ZN_ZONE[zone]
    return coeff * N ** exponent


def mesh_alignment_factor(b, agma):
    """C_ma = A + B F + C F^2 for the face width b [mm]; F = b / 25.4 [in].

    `agma` is any object with the attributes C_ma_A, C_ma_B and C_ma_C (the AGMA class of constants.py).
    """
    F = b / MM_PER_INCH
    return agma.C_ma_A + agma.C_ma_B * F + agma.C_ma_C * F ** 2


# ------------------------------------------------------------------ dynamic factor K_v

def pitch_line_velocity(d_P, n_P):
    """V = pi d_P n_P / 60000 [m/s] for the pitch diameter d_P [mm] and the speed n_P [rev/min]."""
    return math.pi * d_P * n_P / 60000.0


def dynamic_factor_constants(Q_v):
    """(A, B) of Eqs. 14-27/14-28 for the quality number Q_v (3 to 12)."""
    if not 3 <= Q_v <= 12:
        raise ValueError(f"quality number Q_v must be between 3 and 12, got {Q_v}")
    B = 0.25 * (12 - Q_v) ** (2.0 / 3.0)
    A = 50 + 56 * (1 - B)
    return A, B


def max_pitch_line_velocity(Q_v):
    """Highest pitch-line velocity [m/s] for which the K_v curve of quality Q_v holds (Eq. 14-29)."""
    A, _ = dynamic_factor_constants(Q_v)
    return (A + (Q_v - 3)) ** 2 / 200.0


def dynamic_factor(V, Q_v):
    """K_v for the pitch-line velocity V [m/s] and quality number Q_v (Eq. 14-28).

    Raises ValueError above V_max (Eq. 14-29): Shigley gives no K_v for faster gears of that quality.
    """
    if V < 0:
        raise ValueError(f"pitch-line velocity must not be negative, got {V:g} m/s")
    V_max = max_pitch_line_velocity(Q_v)
    if V > V_max:
        raise ValueError(f"V = {V:.2f} m/s is above the limit {V_max:.2f} m/s of quality number {Q_v} (Eq. 14-29)")
    A, B = dynamic_factor_constants(Q_v)
    return ((A + math.sqrt(200.0 * V)) / A) ** B


# ------------------------------------------------------------------ size factor K_s

def lewis_form_factor(N):
    """Lewis form factor Y for N teeth: Table 14-2, linear interpolation in N.

    Above 400 teeth the rack value (0.485) is returned. Below 12 teeth the table has no value.
    """
    if N < _LEWIS_TABLE[0][0]:
        raise ValueError(f"Table 14-2 starts at {_LEWIS_TABLE[0][0]} teeth, got N = {N:g}")
    if N > _LEWIS_TABLE[-1][0]:
        return _LEWIS_RACK
    for (n0, y0), (n1, y1) in zip(_LEWIS_TABLE, _LEWIS_TABLE[1:]):
        if N <= n1:
            return y0 + (y1 - y0) * (N - n0) / (n1 - n0)


def size_factor(b, m_n, N):
    """K_s = 1.192 (F sqrt(Y) / P)^0.0535, at least 1 (Sec. 14-10, Eq. (a)).

    b: face width [mm]; m_n: normal module [mm]; N: tooth count used for the Lewis factor Y of this gear
    (the real count, or the virtual count N' when the K_s_sanal switch is 1). Inch units inside:
    F = b / 25.4 and P = 25.4 / m_n.
    """
    F = b / MM_PER_INCH
    P = MM_PER_INCH / m_n
    K_s = 1.192 * (F * math.sqrt(lewis_form_factor(N)) / P) ** 0.0535
    return max(K_s, 1.0)


# ------------------------------------------------------------------ load-distribution factor K_H

def pinion_proportion_factor(b, d_P):
    """C_pf of Eq. 14-32 (SI form). b: face width [mm]; d_P: pinion pitch diameter [mm]."""
    ratio = max(b / (10.0 * d_P), _CPF_MIN_RATIO)
    for b_top, const, coeff1, coeff2 in _CPF_RANGES:
        if b <= b_top:
            return ratio + const + coeff1 * b + coeff2 * b ** 2
    raise ValueError(f"Eq. 14-32 holds up to b = {_CPF_RANGES[-1][0]:g} mm, got b = {b:g} mm")


def load_distribution_factor(b, d_P, agma):
    """K_H (= K_m) = 1 + C_mc (C_pf C_pm + C_ma C_e) for the face width b [mm] (Eq. 14-30).

    d_P: pinion pitch diameter [mm]. `agma` supplies C_mc, C_pm, C_e and the C_ma constants.
    """
    if b / d_P > _MAX_FACE_TO_DIAMETER:
        raise ValueError(f"b / d_P = {b / d_P:.2f} is above {_MAX_FACE_TO_DIAMETER:g}: "
                         "outside the range of the K_H procedure (Sec. 14-11)")
    C_pf = pinion_proportion_factor(b, d_P)
    C_ma = mesh_alignment_factor(b, agma)
    return 1 + agma.C_mc * (C_pf * agma.C_pm + C_ma * agma.C_e)


# ------------------------------------------------------------------ bending geometry factor Y_J

class OutsideChartError(ValueError):
    """The helix angle or tooth count is outside the J charts: there is no Y_J for this gear."""


def _lerp(x, xs, ys):
    """Piecewise linear interpolation on increasing xs; beyond the ends the end segment is continued."""
    i = 0
    while i < len(xs) - 2 and x > xs[i + 1]:
        i += 1
    return ys[i] + (ys[i + 1] - ys[i]) * (x - xs[i]) / (xs[i + 1] - xs[i])


def _chart_value(psi, N, psi_axis, N_axis, grid, extend):
    """Value of a chart grid at helix angle psi [deg] and tooth count N: linear in psi, then in 1/N."""
    if not psi_axis[0] - 1e-9 <= psi <= psi_axis[-1] + 1e-9:
        raise OutsideChartError(f"helix angle {psi:.3f} deg is outside the chart "
                                f"({psi_axis[0]:g} to {psi_axis[-1]:g} deg)")
    inverse_N = [1.0 / n for n in reversed(N_axis)]                  # increasing
    at_psi = [_lerp(psi, psi_axis, row) for row in reversed(grid)]   # one value per tooth-count row
    x = 1.0 / N
    if not extend and not inverse_N[0] - 1e-12 <= x <= inverse_N[-1] + 1e-12:
        raise OutsideChartError(f"{N:g} teeth is outside the chart ({N_axis[0]:g} to {N_axis[-1]:g} teeth)")
    return _lerp(x, inverse_N, at_psi)


def bending_geometry_factor_parts(psi, N, N_m, tables, extend):
    """(J', M) of one gear: J' at its own N teeth (Fig. 14-7), multiplier M at N_m teeth (Fig. 14-8).

    psi: helix angle [deg]; tables: GeometryFactorTables; extend: the J_uzat switch (1 or 0).
    """
    J_prime = _chart_value(psi, N, tables.psi_J_prime, tables.N_J_prime, tables.J_prime, extend)
    multiplier = _chart_value(psi, N_m, tables.psi_J_mult, tables.N_J_mult, tables.J_mult, extend)
    return J_prime, multiplier


def bending_geometry_factor(psi, N, N_m, tables, agma):
    """Y_J = J_olcek * J'(psi, N) * M(psi, N_m) of one gear (see section 6 of the module docstring)."""
    J_prime, multiplier = bending_geometry_factor_parts(psi, N, N_m, tables, agma.J_uzat)
    return agma.J_olcek * J_prime * multiplier


def pair_bending_geometry_factors(geometry, tables, agma):
    """(Y_J_P, Y_J_G) of a GearGeometry. Applies the J_carpan_es switch to choose the tooth count of M.

    Raises OutsideChartError if either gear has no Y_J (helix angle or tooth count outside the charts).
    """
    N_P, N_G = geometry.N_P, geometry.N_G
    N_m_P, N_m_G = (N_G, N_P) if agma.J_carpan_es else (N_P, N_G)
    return (bending_geometry_factor(geometry.psi, N_P, N_m_P, tables, agma),
            bending_geometry_factor(geometry.psi, N_G, N_m_G, tables, agma))
