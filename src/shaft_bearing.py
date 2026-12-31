"""shaft_bearing.py -- shaft and bearing loads of one candidate pair, the shaft safety factors and the bearing ratings needed.

The loads W_t, W_r, W_a of the C1-M1 pair do not depend on the face width b. Only the two shaft sections at the faces
of C1 move with b (x_C1 -/+ b/2), so the shaft check is made once per candidate, at the b that face_width.py chose.
A wider face (the Pareto points) moves both sections away from the moment peak, so keeping that result is conservative.

Layout (all lengths in mm, torques in N*mm inside this module, stresses in MPa):

    input shaft --- z_A / z_B (input pair, helical) --- countershaft (B front, A rear; carries z_B and C1)
                                                          C1 / M1 (the pair being optimised)
    output shaft (D front, C rear; carries M1)

x is measured from the front bearing toward the rear, z is up. A force is the tuple (x, r_z, F_x, F_y, F_z):
the position along the shaft, the height of its point of application above the shaft axis, and its three components.

Equations:

    Input pair, on the countershaft gear z_B                        (T_P is the torque at z_B and at C1)
    (1)  d_B   = m_n,A N_B / cos(psi_A)                              pitch diameter [mm]
    (2)  W_tB  = 2000 T_P / d_B,  W_rB = W_tB tan(phi_n)/cos(psi_A),  W_aB = W_tB tan(psi_A)      [N]

    Support reactions (bearings at x = 0 and x = L)
    (3)  M_y = sum(r_z F_x - x F_z),   M_z = sum(x F_y)
    (4)  A_z = M_y / L,   A_y = -M_z / L                             rear bearing
    (5)  B_z = -sum(F_z) - A_z,   B_y = -sum(F_y) - A_y              front bearing

    Shaft sections (bending fully reversed, torque steady)
    (6)  sigma_a = 32 K_f M / (pi d^3)                               bending amplitude [MPa]
    (7)  sigma_m = sqrt(3) 16 K_fs T / (pi d^3)                      von Mises of the steady torsion [MPa]
    (8)  1/n_f = sigma_a / S_e + sigma_m / S_ut                      DE-Goodman fatigue (Shigley Eq. 7-7, M_m = T_a = 0)
    (9)  n_y   = S_y / sqrt(sigma_a^2 + sigma_m^2)                   von Mises yield (Eq. 7-15 stress, n_y = S_y / s'_max as in Example 7-2)
    The sections are every shoulder of the two CAD shafts plus the M1 seat (mil_kesitleri.csv). Rows with kisit = 0
    (ring grooves, spline roots, chart limit) are computed and reported but are no constraint. K_f and K_fs of a
    shoulder come from stress_concentration.py (Figs. A-15-9 / A-15-8, Eqs. 6-32, 6-34, 6-35) with the fillet radius
    min(r_max of the section or r_omuz, shoulder height); a section without a shoulder has K_f = K_fs = 1. M is the
    bending moment at the section (zero outside the bearing span), T the first-gear torque where the section carries it,
    else zero.

    Bearings
    (10) F_i = 0.47 F_r / K                                          induced thrust of a tapered roller bearing (Eq. 11-18),
                                                                     K = K of that bearing (K_taper_A, K_taper_B)
    (11) Eq. 11-19 / 11-20: the bearing that carries the net thrust gets F_e = 0.4 F_r + K (F_i,other + F_ae)
         (or F_i,other - F_ae); the other keeps F_e = F_r; F_e is never less than F_r
    (12) F_e = X_i V F_r + Y_i F_a                                   deep-groove ball bearing C (Eq. 11-12);
         i = 1 if F_a / (V F_r) <= e, else i = 2; e, X1, Y1, X2, Y2 come from Table 11-1 at F_a / C0
         (linear interpolation, Example 11-4; first row below F_a / C0 = 0.014; nothing above 0.56: the candidate is rejected).
         With Bearings.Y_C_tablo = 0 the provisional form F_e = max(F_r, X_C F_r + Y_C F_a) is used instead.
    (13) C10 = F_e (L_D / L_R)^(1/a)                                 catalog rating needed (Eq. 11-3 form)

    Static check against brinelling (launch load; Shigley gives the definition of C0 but no P0 formula, so ISO 76)
    (14) P0 = max(F_r, X0 F_r + Y0 F_a)                              equivalent static load [N]
         tapered pair A, B: X0 = 0.5, Y0 from the catalog, F_a = the axial load of Eqs. 11-19 / 11-20
         (carrier: F_i,other + F_ae or F_i,other - F_ae; the other bearing: its own induced thrust);
         ball bearing C: X0 = 0.6, Y0 = 0.5, F_a = W_a of M1; needle bearing D carries no axial load: P0 = F_r
    (15) s0 = C0 / P0 >= s0_min                                      static safety factor, one limit per bearing (s0_min_A ... s0_min_D)

The loads come from the team's tooth model. Both directions of rotation are
evaluated when Shafts.rot_both = 1, and for every result the worst value is kept.

The bearing constraints compare C10 (needed) with the catalog dynamic rating and s0_min P0 with the catalog static
rating C0, both given in mil_ve_rulman_sabitleri.csv. A rating left empty (nan, status BOS) cannot be checked: that
bearing is listed by unchecked_bearings() / unchecked_static_bearings() and does not reject a candidate.

Usage:
    analysis = ShaftBearingAnalysis(geometry, system, load, shafts, bearings)
    r = analysis.evaluate()
    problems = (unmet_shaft_constraints(r, constraints) + unmet_bearing_constraints(r, bearings)
                + unmet_static_constraints(r, bearings, constraints))
"""
import bisect
import math

from stress_concentration import given_notch, shoulder
from stresses import axial_load, radial_load, tangential_load

BEARING_NAMES = ("A", "B", "C", "D")


# --------------------------------------------------------------------------- pure functions

def input_pair_loads(system, load):
    """(1), (2): (d_B, W_tB, W_rB, W_aB) of the input-pair gear z_B on the countershaft [mm, N, N, N]."""
    psi = math.radians(system.psi_A)
    d_B = system.m_n_A * system.N_B / math.cos(psi)
    W_tB = tangential_load(load.T_P, d_B)
    phi_t = math.atan(math.tan(math.radians(system.phi_n)) / math.cos(psi))
    return d_B, W_tB, radial_load(W_tB, phi_t), axial_load(W_tB, psi)


def support_reactions(forces, span):
    """(3), (4), (5): ((B_y, B_z), (A_y, A_z)), the reactions of the front and the rear bearing [N]."""
    M_y = sum(r_z * F_x - x * F_z for x, r_z, F_x, F_y, F_z in forces)
    M_z = sum(x * F_y for x, r_z, F_x, F_y, F_z in forces)
    A_z, A_y = M_y / span, -M_z / span
    B_z = -sum(f[4] for f in forces) - A_z
    B_y = -sum(f[3] for f in forces) - A_y
    return (B_y, B_z), (A_y, A_z)


def bending_moment_at(x0, forces, front_reaction):
    """Largest resultant bending moment at the section x0 [N*mm].

    An axial force with an offset (W_a r_z) is a couple, so the moment jumps at the gear; both sides of the
    jump are evaluated and the larger one is kept. `front_reaction` is (B_y, B_z) from support_reactions.
    """
    B_y, B_z = front_reaction
    largest = 0.0
    for right_side in (False, True):
        M_y, M_z = x0 * B_z, -x0 * B_y
        for x, r_z, F_x, F_y, F_z in forces:
            if x < x0 - 1e-9 or (right_side and abs(x - x0) <= 1e-9):
                M_y += r_z * F_x - (x - x0) * F_z
                M_z += (x - x0) * F_y
        largest = max(largest, math.hypot(M_y, M_z))
    return largest


def shaft_stresses(M, T, d, K_f, K_fs):
    """(6), (7): (sigma_a, sigma_m) of the shaft at a section, M and T in N*mm, d in mm [MPa]."""
    _require_positive(d=d)
    sigma_a = 32 * K_f * M / (math.pi * d ** 3)
    sigma_m = math.sqrt(3) * 16 * K_fs * T / (math.pi * d ** 3)
    return sigma_a, sigma_m


def shaft_safety_factors(shafts, M, T, d, K_f, K_fs):
    """(8), (9): (n_f, n_y), DE-Goodman fatigue and von Mises yield safety factors; inf for an unloaded section."""
    sigma_a, sigma_m = shaft_stresses(M, T, d, K_f, K_fs)
    if sigma_a == 0 and sigma_m == 0:
        return math.inf, math.inf
    n_f = 1 / (sigma_a / shafts.S_e + sigma_m / shafts.S_ut)
    n_y = shafts.S_y / math.hypot(sigma_a, sigma_m)
    return n_f, n_y


def allowable_concentration(shafts, M, T, d, n_f_min, n_y_min):
    """Largest common factor K_f = K_fs = K with n_f >= n_f_min and n_y >= n_y_min (both fall as 1 / K)."""
    n_f, n_y = shaft_safety_factors(shafts, M, T, d, 1.0, 1.0)
    return min(n_f / n_f_min, n_y / n_y_min)


def induced_thrust(F_r, K):
    """(10) F_i = 0.47 F_r / K [N]."""
    _require_positive(K=K)
    return 0.47 * F_r / K


def tapered_pair_equivalent_loads(F_rA, F_rB, F_ae, K_A, K_B):
    """(10), (11): (F_eA, F_eB), equivalent radial loads of the tapered roller pair [N].

    A is the rear bearing and B the front one. F_ae > 0 pushes the shaft toward the rear, so A is the bearing
    squeezed by the thrust; F_ae < 0 reverses the roles. Shigley Section 11-9, Eqs. 11-18 to 11-20: each bearing has its own K (K_A, K_B), both for its induced
    thrust and, when it carries the net thrust, as the axial factor of its equivalent load.
    """
    F_r = {"A": F_rA, "B": F_rB}
    K = {"A": K_A, "B": K_B}
    F_i = {name: induced_thrust(value, K[name]) for name, value in F_r.items()}
    squeezed, other = ("A", "B") if F_ae >= 0 else ("B", "A")
    thrust = abs(F_ae)
    if F_i[squeezed] <= F_i[other] + thrust:
        F_e = {squeezed: 0.4 * F_r[squeezed] + K[squeezed] * (F_i[other] + thrust), other: F_r[other]}
    else:
        F_e = {other: 0.4 * F_r[other] + K[other] * (F_i[squeezed] - thrust), squeezed: F_r[squeezed]}
    return max(F_e["A"], F_rA), max(F_e["B"], F_rB)


def ball_bearing_equivalent_load(F_r, F_a, X, Y):
    """(12), provisional form: F_e = max(F_r, X F_r + Y F_a) [N], rotating inner ring (V = 1). Used if Y_C_tablo = 0."""
    return max(F_r, X * F_r + Y * F_a)


class OutsideTableError(ValueError):
    """F_a / C0 is above the last row of Shigley Table 11-1 (0.56): the table does not cover this load."""


def ball_bearing_factors(table, Fa_C0):
    """(e, X1, Y1, X2, Y2) of Shigley Table 11-1 at the ratio F_a / C0, linearly interpolated between the rows.

    `table` is a constants.BallBearingTable. Below its first row (0.014) the first row is used, as the table's
    footnote says. Above its last row (0.56) the book gives nothing; extrapolating would hide a bearing that is
    overloaded in thrust, so this raises OutsideTableError (a ValueError); FaceWidthSearch turns it into a rejected
    candidate.
    """
    if Fa_C0 < 0:
        raise ValueError(f"F_a / C0 must not be negative, got {Fa_C0!r}")
    axis = table.Fa_C0
    if Fa_C0 > axis[-1]:
        raise OutsideTableError(f"F_a / C0 = {Fa_C0:.3f} is above the last row of Table 11-1 ({axis[-1]:g}): "
                                "the bearing is overloaded in thrust, or C0 is wrong")
    x = max(Fa_C0, axis[0])
    k = min(bisect.bisect_right(axis, x) - 1, len(axis) - 2)
    t = (x - axis[k]) / (axis[k + 1] - axis[k])
    return tuple(column[k] + (column[k + 1] - column[k]) * t
                 for column in (table.e, table.X1, table.Y1, table.X2, table.Y2))


def ball_bearing_equivalent_load_table(F_r, F_a, C0, table, V=1.0):
    """(12) F_e = X_i V F_r + Y_i F_a [N] (Eq. 11-12) with e, X, Y from Table 11-1 at F_a / C0.

    i = 1 if F_a / (V F_r) <= e, else i = 2. At F_a / (V F_r) = e the two branches differ by at most 1.2 % in
    the table's rows (the book's rounding), and no "never below V F_r" clamp is added, so the result is the book's.
    """
    _require_positive(C0=C0, V=V)
    F_a = abs(F_a)
    e, X1, Y1, X2, Y2 = ball_bearing_factors(table, F_a / C0)
    if F_a <= e * V * F_r:
        return X1 * V * F_r + Y1 * F_a
    return X2 * V * F_r + Y2 * F_a


def tapered_pair_axial_loads(F_rA, F_rB, F_ae, K_A, K_B):
    """(14) (F_aA, F_aB): axial load carried by each bearing of the tapered roller pair [N] (Shigley Eqs. 11-19 / 11-20).

    Same case split as tapered_pair_equivalent_loads(). The bearing that carries the thrust has F_i,other + |F_ae|
    (or F_i,other - |F_ae| when the other bearing's induced thrust wins, Eq. 11-20); the remaining bearing carries
    only its own induced thrust F_i = 0.47 F_r / K.
    """
    F_r = {"A": F_rA, "B": F_rB}
    K = {"A": K_A, "B": K_B}
    F_i = {name: induced_thrust(value, K[name]) for name, value in F_r.items()}
    squeezed, other = ("A", "B") if F_ae >= 0 else ("B", "A")
    thrust = abs(F_ae)
    if F_i[squeezed] <= F_i[other] + thrust:
        F_a = {squeezed: F_i[other] + thrust, other: F_i[other]}
    else:
        F_a = {other: F_i[squeezed] - thrust, squeezed: F_i[squeezed]}
    return F_a["A"], F_a["B"]


def static_equivalent_load(F_r, F_a, X0, Y0):
    """(14) P0 = max(F_r, X0 F_r + Y0 |F_a|) [N]: the equivalent static load of a single-row bearing (ISO 76)."""
    return max(F_r, X0 * F_r + Y0 * abs(F_a))


def required_C10(F_e, a, L_D, L_R):
    """(13) C10 = F_e (L_D / L_R)^(1/a) [N]: the catalog dynamic rating that gives life L_D."""
    _require_positive(L_D=L_D, L_R=L_R, a=a)
    return F_e * (L_D / L_R) ** (1 / a)


def _require_positive(**values):
    for name, value in values.items():
        if not value > 0:
            raise ValueError(f"{name} must be positive, got {value!r}")


# --------------------------------------------------------------------------- one candidate

class ShaftBearingResult:
    """Worst case over the rotation directions. Moments and torques in N*mm, loads in N.

    n_f_cs, n_y_cs     smallest fatigue and yield safety factors over the sections of the countershaft
    n_f_os, n_y_os     the same for the output shaft
    sections           one dict per section (constraint model only): name, shaft, x, notch, M, T, n_f, n_y
    check_sections     the same for the rows with kisit = 0: reported only, not part of n_f, n_y
    M_cs, M_os         bending moment at C1 and at M1
    T_cs, T_os         torque at C1 (T_P) and at M1 (T_P m_G)
    F_r                {'A'..'D': radial reaction}
    C10_required       {'A'..'D': catalog dynamic rating needed for L_D}
    P0                 {'A'..'D': equivalent static load; D carries no axial load, its value is F_r}
    F_a_net            net axial load on the countershaft |W_aB - W_a|
    """

    def __init__(self):
        self.n_f_cs = self.n_y_cs = self.n_f_os = self.n_y_os = math.inf
        self.M_cs = self.M_os = self.T_cs = self.T_os = 0.0
        self.F_r = dict.fromkeys(BEARING_NAMES, 0.0)
        self.C10_required = dict.fromkeys(BEARING_NAMES, 0.0)
        self.P0 = dict.fromkeys(BEARING_NAMES, 0.0)
        self.F_a_net = 0.0
        self.sections = []
        self.check_sections = []

    def governing(self, shaft, key="n_f"):
        """The section of `shaft` ("cs" or "os") with the smallest n_f (or n_y)."""
        return min((s for s in self.sections if s["shaft"] == shaft), key=lambda s: s[key])

    @property
    def n_f(self):
        """Smaller fatigue safety factor of the two shafts."""
        return min(self.n_f_cs, self.n_f_os)

    @property
    def n_y(self):
        """Smaller yield safety factor of the two shafts."""
        return min(self.n_y_cs, self.n_y_os)

    def __repr__(self):
        c10 = ", ".join(f"{n} {v / 1000:.1f}" for n, v in self.C10_required.items())
        return f"ShaftBearingResult(n_f = {self.n_f:.2f}, n_y = {self.n_y:.2f}, C10 [kN]: {c10})"


class ShaftBearingAnalysis:
    """Shaft and bearing loads of one GearGeometry. Takes the constants of System, LoadConstants, Shafts, Bearings."""

    def __init__(self, geometry, system, load, shafts, bearings, b=None):
        """b = face width of C1 [mm]; None puts both C1 face sections at x_C1 (the highest moment)."""
        self.b = b
        self.geometry, self.system, self.load = geometry, system, load
        self.shafts, self.bearings = shafts, bearings

        # C1-M1 tooth loads (the same equations as stresses.StressAnalysis)
        self.W_t = tangential_load(load.T_P, geometry.d_P)
        self.W_r = radial_load(self.W_t, geometry.phi_t_rad)
        self.W_a = axial_load(self.W_t, geometry.psi_rad)
        # input-pair loads on the countershaft
        self.d_B, self.W_tB, self.W_rB, self.W_aB = input_pair_loads(system, load)
        # torques [N*mm]
        self.T_cs = load.T_P * 1000
        self.T_os = self.T_cs * geometry.m_G

    def directions(self):
        """Rotation-direction signs to evaluate: (1, -1) if rot_both, else (rot_dir,)."""
        return (1, -1) if self.shafts.rot_both else (self.shafts.rot_dir,)

    def forces(self, s, input_pair=True):
        """(countershaft forces, output-shaft forces) for the rotation sign s, as lists of (x, r_z, F_x, F_y, F_z).

        With input_pair = False the input-pair gear z_B is left out of the countershaft (the interim report's model).
        """
        sh, g = self.shafts, self.geometry
        countershaft = [(sh.x_C1, g.d_P / 2, s * self.W_a, s * self.W_t, -self.W_r)]
        if input_pair:
            countershaft.insert(0, (sh.x_zB, self.d_B / 2, -s * self.W_aB, -s * self.W_tB, -self.W_rB))
        output_shaft = [(sh.x_M1, -g.d_G / 2, -s * self.W_a, -s * self.W_t, self.W_r)]
        return countershaft, output_shaft

    def c1_root_diameter(self):
        """Root diameter of C1 [mm]: d_P - 2 h_f with h_f = 1.25 m_n (ISO 53 basic rack)."""
        return self.geometry.d_P - 2 * 1.25 * self.geometry.m_n

    def section_position(self, section):
        """(x, D) of one section with the candidate dependent entries resolved."""
        sh = self.shafts
        half = 0 if self.b is None else self.b / 2
        x = {"x_M1": sh.x_M1, "x_C1-b/2": sh.x_C1 - half, "x_C1+b/2": sh.x_C1 + half}.get(section.x, section.x)
        D = self.c1_root_diameter() if section.D == "C1kok" else section.D
        return x, D

    def section_results(self, countershaft, front_cs, output_shaft, front_os):
        """(8), (9) at every section of mil_kesitleri.csv for one set of forces."""
        sh = self.shafts
        rows = []
        for section in sh.sections:
            x, D = self.section_position(section)
            forces, front, span = ((countershaft, front_cs, sh.L_cs) if section.shaft == "cs"
                                   else (output_shaft, front_os, sh.L_os))
            M = bending_moment_at(x, forces, front) if 0 < x < span else 0.0
            T = (self.T_cs if section.shaft == "cs" else self.T_os) if section.torque else 0.0
            r_max = sh.r_omuz if section.r_max is None else section.r_max
            notch = (shoulder(section.d, D, r_max, sh.S_ut, sh.kt_bending, sh.kt_torsion) if section.K_t is None
                     else given_notch(section.d, D, r_max, section.K_t, section.K_ts, sh.S_ut))
            n_f, n_y = shaft_safety_factors(sh, M, T, section.d, notch.K_f, notch.K_fs)
            rows.append({"name": section.name, "shaft": section.shaft, "x": x, "notch": notch,
                         "M": M, "T": T, "n_f": n_f, "n_y": n_y, "constraint": section.constraint})
        return rows

    def evaluate_direction(self, s, input_pair=True):
        """ShaftBearingResult for one rotation sign s (+1 or -1).

        input_pair = False is the interim report's simplification (see evaluate_pair_only).
        """
        sh, br = self.shafts, self.bearings
        countershaft, output_shaft = self.forces(s, input_pair)
        front_cs, rear_cs = support_reactions(countershaft, sh.L_cs)      # front = B, rear = A
        front_os, rear_os = support_reactions(output_shaft, sh.L_os)      # front = D, rear = C

        r = ShaftBearingResult()
        r.T_cs, r.T_os = self.T_cs, self.T_os
        r.M_cs = bending_moment_at(sh.x_C1, countershaft, front_cs)
        r.M_os = bending_moment_at(sh.x_M1, output_shaft, front_os)
        if input_pair:                                                    # constraint model: every section
            rows = self.section_results(countershaft, front_cs, output_shaft, front_os)
            r.sections = [row for row in rows if row["constraint"]]
            r.check_sections = [row for row in rows if not row["constraint"]]
            for shaft in ("cs", "os"):
                setattr(r, "n_f_" + shaft, r.governing(shaft, "n_f")["n_f"])
                setattr(r, "n_y_" + shaft, r.governing(shaft, "n_y")["n_y"])
        else:                                                             # interim: two gear seats, K_f, K_fs
            r.n_f_cs, r.n_y_cs = shaft_safety_factors(sh, r.M_cs, self.T_cs, sh.d_cs, sh.K_f, sh.K_fs)
            r.n_f_os, r.n_y_os = shaft_safety_factors(sh, r.M_os, self.T_os, sh.d_os, sh.K_f, sh.K_fs)

        r.F_r = {"A": math.hypot(*rear_cs), "B": math.hypot(*front_cs),
                 "C": math.hypot(*rear_os), "D": math.hypot(*front_os)}
        if input_pair:
            F_ae = sum(f[2] for f in countershaft)                        # net axial force on the countershaft
            F_eA, F_eB = tapered_pair_equivalent_loads(r.F_r["A"], r.F_r["B"], F_ae, br.K_taper_A, br.K_taper_B)
            if br.Y_C_tablo:
                F_eC = ball_bearing_equivalent_load_table(r.F_r["C"], self.W_a, br.C0_C, br.ball_table, br.V_C)
            else:
                F_eC = ball_bearing_equivalent_load(r.F_r["C"], self.W_a, br.X_C, br.Y_C)
            F_e = {"A": F_eA, "B": F_eB, "C": F_eC, "D": r.F_r["D"]}
            F_aA, F_aB = tapered_pair_axial_loads(r.F_r["A"], r.F_r["B"], F_ae, br.K_taper_A, br.K_taper_B)
            r.P0 = {"A": static_equivalent_load(r.F_r["A"], F_aA, br.X0_taper, br.Y0_A),
                    "B": static_equivalent_load(r.F_r["B"], F_aB, br.X0_taper, br.Y0_B),
                    "C": static_equivalent_load(r.F_r["C"], self.W_a, br.X0_C, br.Y0_C),
                    "D": r.F_r["D"]}
        else:
            F_e = dict(r.F_r)                                             # interim: F_e = F_r (X = 1, Y = 0)
            r.P0 = dict(r.F_r)                                            # interim: C0 >= F_r
        exponent = {"A": br.a_roller, "B": br.a_roller, "C": br.a_ball, "D": br.a_roller}
        r.C10_required = {n: required_C10(F_e[n], exponent[n], br.L_D, br.L_R) for n in BEARING_NAMES}
        r.F_a_net = abs((self.W_aB if input_pair else 0.0) - self.W_a)
        return r

    def evaluate_pair_only(self):
        """The interim report's model (Tables 3.9 and 3.10), for comparison only; it is not used as a constraint.

        Only the C1 / M1 force acts on each shaft (the input-pair gear z_B is left out) and F_e = F_r for all four
        bearings. For the spur reference this reproduces the interim values. evaluate() includes z_B and the
        tapered-bearing induced thrust, so its bearing A and B requirements are higher.
        """
        return self.evaluate_direction(1, input_pair=False)

    def evaluate(self):
        """ShaftBearingResult: the worst value over the rotation directions (smallest n, largest loads)."""
        worst = None
        for s in self.directions():
            r = self.evaluate_direction(s)
            if worst is None:
                worst = r
                continue
            for name in ("n_f_cs", "n_y_cs", "n_f_os", "n_y_os"):
                setattr(worst, name, min(getattr(worst, name), getattr(r, name)))
            for kept, other in zip(worst.sections + worst.check_sections,
                                   r.sections + r.check_sections):   # same order: keep the worse direction
                for key in ("M", "T"):
                    kept[key] = max(kept[key], other[key])
                for key in ("n_f", "n_y"):
                    kept[key] = min(kept[key], other[key])
            worst.M_cs, worst.M_os = max(worst.M_cs, r.M_cs), max(worst.M_os, r.M_os)
            for n in BEARING_NAMES:
                worst.F_r[n] = max(worst.F_r[n], r.F_r[n])
                worst.C10_required[n] = max(worst.C10_required[n], r.C10_required[n])
                worst.P0[n] = max(worst.P0[n], r.P0[n])
        return worst


# --------------------------------------------------------------------------- constraints

def unmet_shaft_constraints(result, constraints):
    """Reasons (strings) why the shaft check fails; an empty list if it holds."""
    reasons = []
    for key, value, limit, label in (("n_f", result.n_f, constraints.n_f_min, "fatigue"),
                                     ("n_y", result.n_y, constraints.n_y_min, "yield")):
        if value < limit:
            where = min(result.sections, key=lambda s: s[key])["name"] if result.sections else ""
            reasons.append(f"shaft {label} {key} = {value:.2f} < {limit:g}" + (f" at {where}" if where else ""))
    return reasons


def catalog_ratings(bearings):
    """{'A'..'D': catalog C10 [N] (nan if not given)}."""
    return {"A": bearings.C_A, "B": bearings.C_B, "C": bearings.C_C, "D": bearings.C_D}


def unchecked_bearings(bearings):
    """Names of the bearings whose catalog rating is not given, so the bearing constraint cannot be applied to them."""
    return [name for name, C in catalog_ratings(bearings).items() if math.isnan(C)]


def unmet_bearing_constraints(result, bearings):
    """Reasons why a bearing with a given catalog rating is too small: C10 needed > catalog C10."""
    reasons = []
    for name, C in catalog_ratings(bearings).items():
        needed = result.C10_required[name]
        if not math.isnan(C) and needed > C:
            reasons.append(f"bearing {name}: C10 needed {needed / 1000:.1f} kN > catalog {C / 1000:.1f} kN")
    return reasons


def catalog_static_ratings(bearings):
    """{'A'..'D': catalog static rating C0 [N] (nan if not given)}."""
    return {"A": bearings.C0_A, "B": bearings.C0_B, "C": bearings.C0_C, "D": bearings.C0_D}


def unchecked_static_bearings(bearings):
    """Names of the bearings whose static rating C0 is not given, so the static constraint cannot be applied to them."""
    return [name for name, C0 in catalog_static_ratings(bearings).items() if math.isnan(C0)]


def static_safety_factors(result, bearings):
    """(15) {'A'..'D': s0 = C0 / P0}; nan where C0 is not given."""
    return {name: (C0 / result.P0[name] if not math.isnan(C0) else math.nan)
            for name, C0 in catalog_static_ratings(bearings).items()}


def static_limits(constraints):
    """{'A'..'D': lower limit s0_min of the static safety factor (nan if not decided)}."""
    return {"A": constraints.s0_min_A, "B": constraints.s0_min_B, "C": constraints.s0_min_C, "D": constraints.s0_min_D}


def unmet_static_constraints(result, bearings, constraints):
    """Reasons why a bearing with a given static rating is too small: s0_min P0 > catalog C0 (limit of that bearing).

    A bearing that has a C0 but no limit is a data gap and raises ValueError instead of passing silently."""
    reasons = []
    limits = static_limits(constraints)
    for name, C0 in catalog_static_ratings(bearings).items():
        if math.isnan(C0):
            continue
        if math.isnan(limits[name]):
            raise ValueError(f"bearing {name} has a static rating C0_{name} but no limit s0_min_{name} in kisitlar_ve_arama_uzayi.csv")
        needed = limits[name] * result.P0[name]
        if needed > C0:
            reasons.append(f"bearing {name}: static C0 needed {needed / 1000:.1f} kN > catalog {C0 / 1000:.1f} kN")
    return reasons
