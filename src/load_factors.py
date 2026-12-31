"""load_factors.py -- K_v, K_s and K_H (= K_m) of one geometry candidate.

K_v depends only on the geometry (through the pitch-line velocity), so it is a number.
K_s and K_H depend on the face width b, which is the unknown of the optimisation, so they are
methods of b. The equations are in agma_factors.py (Shigley Secs. 14-7, 14-10, 14-11).
"""
from agma_factors import (
    dynamic_factor,
    load_distribution_factor,
    max_pitch_line_velocity,
    pitch_line_velocity,
    size_factor,
)


class LoadFactors:
    """Load factors of one GearGeometry.

    geometry : GearGeometry (needs d_P, m_n, N_P, N_G, N_v_P, N_v_G)
    load     : LoadConstants (needs n_P)
    agma     : AGMA (needs Q_v, K_s_sanal, C_mc, C_pm, C_e and the C_ma constants)
    """

    def __init__(self, geometry, load, agma):
        self.geometry = geometry
        self.agma = agma

        self.V = pitch_line_velocity(geometry.d_P, load.n_P)        # pitch-line velocity [m/s]
        self.V_max = max_pitch_line_velocity(agma.Q_v)              # limit of the K_v equation [m/s]
        self.K_v = dynamic_factor(self.V, agma.Q_v)                 # dynamic factor [-]

    def _size_factor(self, b, N_real, N_virtual):
        N = N_virtual if self.agma.K_s_sanal else N_real
        return size_factor(b, self.geometry.m_n, N)

    def K_s_P(self, b):
        """Size factor of the pinion for the face width b [mm]."""
        return self._size_factor(b, self.geometry.N_P, self.geometry.N_v_P)

    def K_s_G(self, b):
        """Size factor of the gear for the face width b [mm]."""
        return self._size_factor(b, self.geometry.N_G, self.geometry.N_v_G)

    def K_H(self, b):
        """Load-distribution factor (Shigley's K_m) for the face width b [mm]."""
        return load_distribution_factor(b, self.geometry.d_P, self.agma)

    def at(self, b):
        """All factors for the face width b [mm] as a dict."""
        return {"b": b, "V": self.V, "K_v": self.K_v,
                "K_s_P": self.K_s_P(b), "K_s_G": self.K_s_G(b), "K_H": self.K_H(b)}
