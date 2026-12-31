"""geometry.py -- geometry of the C1-M1 helical gear pair (Shigley SI notation).

Everything here depends only on the pair (m_n, N_P, N_G) and the fixed system data
(C, phi_n, N_A, N_B, x = 0). Loads, material and AGMA factors are NOT used here.
Only the two methods that take the face width b as an argument look at b.

Equations, in the order they are evaluated:

  Gear ratio
    (1)  m_G       = N_G / N_P
    (2)  m_G_total = (N_B / N_A) * m_G                      overall 1st-gear ratio

  Helix angle and transverse plane
    (3)  cos(psi)  = m_n (N_P + N_G) / (2 C)                psi is not free: C is fixed
    (4)  tan(phi_t) = tan(phi_n) / cos(psi)                 transverse pressure angle
    (5)  m_t       = m_n / cos(psi)                         transverse module

  Diameters and radii
    (6)  d_P = m_t N_P ,  d_G = m_t N_G                     pitch diameters (d_P + d_G = 2 C)
    (7)  r_bP = (d_P / 2) cos(phi_t) ,  r_bG = (d_G / 2) cos(phi_t)     base radii
    (8)  a = m_n                                            addendum (standard teeth, x = 0)
    (9)  N'_P = N_P / cos^3(psi) ,  N'_G = N_G / cos^3(psi)             virtual tooth counts

  Pitches
   (10)  p_x = pi m_n / sin(psi)                            axial pitch (spur: infinite)
   (11)  p_N = pi m_n cos(phi_n)                            normal base pitch
   (12)  p_b = pi m_t cos(phi_t)                            transverse base pitch

  Line of action and contact
   (13)  Z   = min( sqrt((d_P/2 + a)^2 - r_bP^2), C sin(phi_t) )
             + min( sqrt((d_G/2 + a)^2 - r_bG^2), C sin(phi_t) )
             - C sin(phi_t)                                 length of the line of action
   (14)  m_c = Z / p_b                                      transverse contact ratio
   (15)  m_N = p_N / (0.95 Z)                               load-sharing ratio (spur: 1)
   (16)  Z_I = cos(phi_t) sin(phi_t) / (2 m_N) * m_G / (m_G + 1)      pitting geometry factor

  Depend on the face width b (methods of GearGeometry)
   (17)  m_F = b / p_x                                      face contact ratio (spur: 0)
   (18)  m_c + m_F                                          total contact ratio

Angles are stored in degrees (psi, phi_t) and also in radians (psi_rad, phi_t_rad).
Lengths are in mm.

Usage:
    from constants import System, Constraints
    from geometry import GearGeometry, generate_candidates

    system, constraints = System(), Constraints()
    g = GearGeometry(system, m_n=3.5, N_P=19, N_G=39)
    print(g.report())
    candidates = generate_candidates(system, constraints)   # geometrically feasible (m_n, N_P, N_G)
"""
import math

_SPUR_LIMIT_DEG = 1e-3      # below this helix angle the pair is treated as a spur pair
_COS_TOL = 1e-9             # numerical slack when cos(psi) is a hair above 1


# --------------------------------------------------------------------------- one function per equation

def cos_helix_angle(m_n, N_P, N_G, C):
    """(3) cos(psi) = m_n (N_P + N_G) / (2 C). Values above 1 mean the pair does not fit the center distance."""
    return m_n * (N_P + N_G) / (2 * C)


def transverse_pressure_angle(phi_n, cos_psi):
    """(4) phi_t [rad] from phi_n [rad] and cos(psi)."""
    return math.atan(math.tan(phi_n) / cos_psi)


def base_radius(d, phi_t):
    """(7) r_b = (d / 2) cos(phi_t)."""
    return d / 2 * math.cos(phi_t)


def virtual_tooth_count(N, cos_psi):
    """(9) N' = N / cos^3(psi)."""
    return N / cos_psi ** 3


def line_of_action_length(d_P, d_G, r_bP, r_bG, a, C, phi_t):
    """(13) Z. Each half is capped at the tangent point C sin(phi_t) (interference limit)."""
    cap = C * math.sin(phi_t)
    approach = min(math.sqrt((d_P / 2 + a) ** 2 - r_bP ** 2), cap)
    recess = min(math.sqrt((d_G / 2 + a) ** 2 - r_bG ** 2), cap)
    return approach + recess - cap


def load_sharing_ratio(p_N, Z, is_spur):
    """(15) m_N = p_N / (0.95 Z); 1 for a spur pair."""
    return 1.0 if is_spur else p_N / (0.95 * Z)


def pitting_geometry_factor(phi_t, m_N, m_G):
    """(16) Z_I = cos(phi_t) sin(phi_t) / (2 m_N) * m_G / (m_G + 1)."""
    return math.cos(phi_t) * math.sin(phi_t) / (2 * m_N) * m_G / (m_G + 1)


# --------------------------------------------------------------------------- one candidate pair

# (symbol, unit, description) for report()
_QUANTITIES = [
    ("m_n", "mm", "normal module (input)"),
    ("N_P", "-", "pinion C1 tooth count (input)"),
    ("N_G", "-", "gear M1 tooth count (input)"),
    ("m_G", "-", "(1) gear ratio N_G/N_P"),
    ("m_G_total", "-", "(2) overall 1st-gear ratio (N_B/N_A) m_G"),
    ("cos_psi", "-", "(3) cos(psi) = m_n (N_P+N_G)/(2C)"),
    ("psi", "deg", "helix angle"),
    ("phi_t", "deg", "(4) transverse pressure angle"),
    ("m_t", "mm", "(5) transverse module m_n/cos(psi)"),
    ("d_P", "mm", "(6) pinion pitch diameter"),
    ("d_G", "mm", "(6) gear pitch diameter"),
    ("r_bP", "mm", "(7) pinion base radius"),
    ("r_bG", "mm", "(7) gear base radius"),
    ("a", "mm", "(8) addendum"),
    ("N_v_P", "-", "(9) pinion virtual tooth count N'_P"),
    ("N_v_G", "-", "(9) gear virtual tooth count N'_G"),
    ("p_x", "mm", "(10) axial pitch"),
    ("p_N", "mm", "(11) normal base pitch"),
    ("p_b", "mm", "(12) transverse base pitch"),
    ("Z", "mm", "(13) length of the line of action"),
    ("m_c", "-", "(14) transverse contact ratio Z/p_b"),
    ("m_N", "-", "(15) load-sharing ratio"),
    ("Z_I", "-", "(16) pitting geometry factor"),
]


class GearGeometry:
    """All face-width-independent geometry of one candidate pair (m_n, N_P, N_G)."""

    def __init__(self, system, m_n, N_P, N_G):
        if system.x != 0:
            raise NotImplementedError("Profile shift x != 0 is not modelled; the equations assume standard teeth")

        C = system.C
        phi_n = math.radians(system.phi_n)

        # inputs
        self.m_n, self.N_P, self.N_G = m_n, N_P, N_G

        # (1), (2) ratios
        self.m_G = N_G / N_P
        self.m_G_total = system.N_B / system.N_A * self.m_G

        # (3) helix angle
        cos_psi = cos_helix_angle(m_n, N_P, N_G, C)
        if cos_psi > 1 + _COS_TOL:
            raise ValueError(f"m_n={m_n}, N_P={N_P}, N_G={N_G} does not fit the center distance C={C} mm "
                             f"(cos(psi) = {cos_psi:.6f} > 1)")
        cos_psi = min(cos_psi, 1.0)
        psi = math.degrees(math.acos(cos_psi))
        self.is_spur = psi < _SPUR_LIMIT_DEG
        if self.is_spur:
            cos_psi, psi = 1.0, 0.0
        self.cos_psi, self.psi = cos_psi, psi
        self.psi_rad = math.radians(psi)

        # (4), (5) transverse plane
        self.phi_t_rad = transverse_pressure_angle(phi_n, cos_psi)
        self.phi_t = math.degrees(self.phi_t_rad)
        self.m_t = m_n / cos_psi

        # (6)-(9) diameters, radii, addendum, virtual teeth
        self.d_P = self.m_t * N_P
        self.d_G = self.m_t * N_G
        self.r_bP = base_radius(self.d_P, self.phi_t_rad)
        self.r_bG = base_radius(self.d_G, self.phi_t_rad)
        self.a = m_n
        self.N_v_P = virtual_tooth_count(N_P, cos_psi)
        self.N_v_G = virtual_tooth_count(N_G, cos_psi)

        # (10)-(12) pitches
        self.p_x = math.inf if self.is_spur else math.pi * m_n / math.sin(self.psi_rad)
        self.p_N = math.pi * m_n * math.cos(phi_n)
        self.p_b = math.pi * self.m_t * math.cos(self.phi_t_rad)

        # (13)-(16) line of action and contact
        self.Z = line_of_action_length(self.d_P, self.d_G, self.r_bP, self.r_bG, self.a, C, self.phi_t_rad)
        self.m_c = self.Z / self.p_b
        self.m_N = load_sharing_ratio(self.p_N, self.Z, self.is_spur)
        self.Z_I = pitting_geometry_factor(self.phi_t_rad, self.m_N, self.m_G)

    # --- depend on the face width b ---

    def face_contact_ratio(self, b):
        """(17) m_F = b / p_x (0 for a spur pair)."""
        return 0.0 if self.is_spur else b / self.p_x

    def total_contact_ratio(self, b):
        """(18) m_c + m_F."""
        return self.m_c + self.face_contact_ratio(b)

    # --- output ---

    def as_dict(self):
        """{symbol: value} for every quantity in the report."""
        return {symbol: getattr(self, symbol) for symbol, _, _ in _QUANTITIES}

    def __repr__(self):
        return f"GearGeometry(m_n={self.m_n:g}, N_P={self.N_P}, N_G={self.N_G}, psi={self.psi:.4f} deg)"

    def report(self):
        """Table of symbol, value, unit and meaning (numbers in brackets refer to the equations in this file)."""
        lines = [repr(self), f"{'symbol':<12}{'value':>14}  {'unit':<6}description"]
        for symbol, unit, text in _QUANTITIES:
            lines.append(f"{symbol:<12}{getattr(self, symbol):>14.8g}  {unit:<6}{text}")
        return "\n".join(lines)


# --------------------------------------------------------------------------- candidate pre-screening

def screen_candidate(system, constraints, m_n, N_P, N_G):
    """Geometric pre-screening of one triple. Returns None if it passes, else the reason as a string."""
    cos_psi = cos_helix_angle(m_n, N_P, N_G, system.C)
    cos_psi_min = math.cos(math.radians(constraints.psi_max))
    if cos_psi > 1:
        return "does not fit the center distance (cos psi > 1)"
    if cos_psi < cos_psi_min - 1e-12:
        return "psi above psi_max"
    if math.degrees(math.acos(cos_psi)) < constraints.psi_min - 1e-9:
        return "psi below psi_min"
    if abs(system.N_B / system.N_A * N_G / N_P / system.m_G_tot - 1) > system.m_G_tot_tol:
        return "overall ratio outside the tolerance"
    if N_P / cos_psi ** 3 < constraints.N_v_min:
        return "pinion virtual tooth count below N_v_min"
    return None


def generate_candidates(system, constraints):
    """Every (m_n, N_P, N_G) in the search space that passes screen_candidate, as a list of GearGeometry."""
    candidates = []
    for m_n in constraints.m_n_list:
        for N_P in range(constraints.N_P_min, constraints.N_P_max + 1):
            for N_G in range(constraints.N_G_min, constraints.N_G_max + 1):
                if screen_candidate(system, constraints, m_n, N_P, N_G) is None:
                    candidates.append(GearGeometry(system, m_n, N_P, N_G))
    return candidates
