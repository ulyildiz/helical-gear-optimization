"""stresses.py -- tooth loads, stresses and safety factors of one C1-M1 candidate (Shigley SI notation).

Equations, in the order they are evaluated (numbers in square brackets are Shigley's):

  Tooth loads (do not depend on the face width b)
    (1)  W_t = 2000 T_P / d_P                               tangential load [N]  (T_P in N*m, d_P in mm)
    (2)  W_r = W_t tan(phi_t)                               radial load [N]
    (3)  W_a = W_t tan(psi)                                 axial load [N]
    (4)  W   = W_t / (cos(phi_n) cos(psi))                  total tooth load [N]
    Only W_t enters the stresses. W_r, W_a and W are for the shaft and bearing checks.

  Stresses (depend on b)
    (5)  sigma   = W_t K_o K_v K_s * K_H K_B / (b m_t Y_J)                       bending      [Eq. 14-15, SI]
    (6)  sigma_c = Z_E sqrt( W_t K_o K_v K_s * K_H / (d_P b) * Z_R / Z_I )       contact      [Eq. 14-16, SI]
         m_t is the transverse module. K_v and K_H are the same for pinion and gear. In (5) K_s and Y_J are
         each gear's own. In (6) only K_s differs between pinion and gear (d_P is the pinion pitch diameter
         for both, and Z_I belongs to the pair).

  Strengths (Eqs. 14-17 and 14-18, solved for the strength that has to cover the stress)
    (7)  S_t Y_N / (Y_theta Y_Z)                            fully corrected bending strength [MPa]
    (8)  S_c Z_N Z_W / (Y_theta Y_Z)                        fully corrected contact strength [MPa]
         Z_W (Shigley's C_H) belongs to the gear only; the pinion uses 1.

  Safety factors (Eqs. 14-41 and 14-42)
    (9)  S_F = (7) / sigma
   (10)  S_H = (8) / sigma_c
         Bending stress is linear in W_t, contact stress goes with sqrt(W_t) (Eq. 14-43). To see which failure
         threatens a gear, compare S_F with S_H^2, not with S_H.

Stress-cycle factors Y_N and Z_N: the team uses the design life N_L for both gears, so by default both gears get
agma.Y_N and agma.Z_N. Shigley's Examples 14-4 and 14-5 use N_L / m_G for the gear; to follow them, pass the gear's
own Y_N_G and Z_N_G (agma.cycle_factors(agma.N_L / m_G)) to StressAnalysis.

Lengths are in mm, forces in N, stresses in MPa (N/mm^2). Angles of the pure functions are in radians.

Usage:
    from stresses import StressAnalysis

    factors = LoadFactors(geometry, load, agma)
    analysis = StressAnalysis(factors, load, material, Y_J_P, Y_J_G)
    result = analysis.at(b)             # dict: sigma_P, sigma_G, sigma_c_P, sigma_c_G, S_F_P, S_F_G, S_H_P, S_H_G ...
"""
import math


# --------------------------------------------------------------------------- one function per equation

def tangential_load(T_P, d_P):
    """(1) W_t = 2000 T_P / d_P [N], for T_P in N*m and d_P in mm."""
    return 2000.0 * T_P / d_P


def radial_load(W_t, phi_t):
    """(2) W_r = W_t tan(phi_t) [N], phi_t in rad."""
    return W_t * math.tan(phi_t)


def axial_load(W_t, psi):
    """(3) W_a = W_t tan(psi) [N], psi in rad."""
    return W_t * math.tan(psi)


def total_tooth_load(W_t, phi_n, psi):
    """(4) W = W_t / (cos(phi_n) cos(psi)) [N], angles in rad."""
    return W_t / (math.cos(phi_n) * math.cos(psi))


def _require_positive(**values):
    for name, value in values.items():
        if not value > 0:
            raise ValueError(f"{name} must be positive, got {value!r}")


def bending_stress(W_t, K_o, K_v, K_s, K_H, K_B, b, m_t, Y_J):
    """(5) Bending stress sigma [MPa] of one gear (Eq. 14-15, SI). b and m_t in mm, W_t in N."""
    _require_positive(b=b, m_t=m_t, Y_J=Y_J)
    return W_t * K_o * K_v * K_s * K_H * K_B / (b * m_t * Y_J)


def contact_stress(W_t, K_o, K_v, K_s, K_H, Z_R, Z_E, d_P, b, Z_I):
    """(6) Contact stress sigma_c [MPa] of one gear (Eq. 14-16, SI). d_P and b in mm, W_t in N, Z_E in sqrt(MPa)."""
    _require_positive(d_P=d_P, b=b, Z_I=Z_I)
    return Z_E * math.sqrt(W_t * K_o * K_v * K_s * K_H * Z_R / (d_P * b * Z_I))


def bending_strength(S_t, Y_N, Y_theta, Y_Z):
    """(7) Fully corrected bending strength S_t Y_N / (Y_theta Y_Z) [MPa]."""
    return S_t * Y_N / (Y_theta * Y_Z)


def contact_strength(S_c, Z_N, Z_W, Y_theta, Y_Z):
    """(8) Fully corrected contact strength S_c Z_N Z_W / (Y_theta Y_Z) [MPa]. Z_W = 1 for the pinion."""
    return S_c * Z_N * Z_W / (Y_theta * Y_Z)


def safety_factor(strength, stress):
    """(9), (10) S_F or S_H = fully corrected strength / stress (Eqs. 14-41 and 14-42)."""
    return strength / stress


# --------------------------------------------------------------------------- one candidate pair

class StressAnalysis:
    """Loads, stresses and safety factors of one candidate pair.

    factors  : LoadFactors of the pair (supplies the geometry, the AGMA constants, K_v, K_s(b) and K_H(b))
    load     : LoadConstants (needs T_P)
    material : Material (needs S_t and S_c)
    Y_J_P, Y_J_G : bending geometry factors of pinion and gear (see agma_factors.pair_bending_geometry_factors;
               they are passed in so the caller decides what to do when the chart has no value)
    Y_N_P, Y_N_G, Z_N_P, Z_N_G : stress-cycle factors per gear; default agma.Y_N and agma.Z_N (N_L for both gears)

    The tooth loads are numbers. Everything that depends on the face width b comes from at(b).
    """

    def __init__(self, factors, load, material, Y_J_P, Y_J_G, Y_N_P=None, Y_N_G=None, Z_N_P=None, Z_N_G=None):
        _require_positive(Y_J_P=Y_J_P, Y_J_G=Y_J_G)
        self.factors = factors
        self.geometry = g = factors.geometry
        self.agma = a = factors.agma
        self.Y_J_P, self.Y_J_G = Y_J_P, Y_J_G

        # stress-cycle factors: team rule is N_L for both gears
        self.Y_N_P = a.Y_N if Y_N_P is None else Y_N_P
        self.Y_N_G = a.Y_N if Y_N_G is None else Y_N_G
        self.Z_N_P = a.Z_N if Z_N_P is None else Z_N_P
        self.Z_N_G = a.Z_N if Z_N_G is None else Z_N_G

        # (1)-(4) tooth loads. phi_n follows from tan(phi_n) = tan(phi_t) cos(psi), the inverse of geometry (4)
        phi_n = math.atan(math.tan(g.phi_t_rad) * math.cos(g.psi_rad))
        self.W_t = tangential_load(load.T_P, g.d_P)
        self.W_r = radial_load(self.W_t, g.phi_t_rad)
        self.W_a = axial_load(self.W_t, g.psi_rad)
        self.W = total_tooth_load(self.W_t, phi_n, g.psi_rad)

        # (7), (8) fully corrected strengths [MPa]; Z_W only for the gear
        self.bending_strength_P = bending_strength(material.S_t, self.Y_N_P, a.Y_theta, a.Y_Z)
        self.bending_strength_G = bending_strength(material.S_t, self.Y_N_G, a.Y_theta, a.Y_Z)
        self.contact_strength_P = contact_strength(material.S_c, self.Z_N_P, 1.0, a.Y_theta, a.Y_Z)
        self.contact_strength_G = contact_strength(material.S_c, self.Z_N_G, a.Z_W, a.Y_theta, a.Y_Z)

    def at(self, b):
        """Factors, stresses [MPa] and safety factors for the face width b [mm] as a dict."""
        _require_positive(b=b)
        g, a, f = self.geometry, self.agma, self.factors
        K_s_P, K_s_G, K_H = f.K_s_P(b), f.K_s_G(b), f.K_H(b)

        sigma_P = bending_stress(self.W_t, a.K_o, f.K_v, K_s_P, K_H, a.K_B, b, g.m_t, self.Y_J_P)
        sigma_G = bending_stress(self.W_t, a.K_o, f.K_v, K_s_G, K_H, a.K_B, b, g.m_t, self.Y_J_G)
        sigma_c_P = contact_stress(self.W_t, a.K_o, f.K_v, K_s_P, K_H, a.Z_R, a.Z_E, g.d_P, b, g.Z_I)
        sigma_c_G = contact_stress(self.W_t, a.K_o, f.K_v, K_s_G, K_H, a.Z_R, a.Z_E, g.d_P, b, g.Z_I)

        return {"b": b, "W_t": self.W_t, "K_v": f.K_v, "K_s_P": K_s_P, "K_s_G": K_s_G, "K_H": K_H,
                "sigma_P": sigma_P, "sigma_G": sigma_G,
                # root stresses at the nominal torque (K_o = 1), for the static tooth-root check n_s = S_y / sigma
                "sigma_P_nom": sigma_P / a.K_o, "sigma_G_nom": sigma_G / a.K_o,
                "sigma_c_P": sigma_c_P, "sigma_c_G": sigma_c_G,
                "S_F_P": safety_factor(self.bending_strength_P, sigma_P),
                "S_F_G": safety_factor(self.bending_strength_G, sigma_G),
                "S_H_P": safety_factor(self.contact_strength_P, sigma_c_P),
                "S_H_G": safety_factor(self.contact_strength_G, sigma_c_G)}

    def __repr__(self):
        return f"StressAnalysis({self.geometry!r}, W_t={self.W_t:.1f} N, Y_J=({self.Y_J_P:.3f}, {self.Y_J_G:.3f}))"
