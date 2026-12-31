"""mass.py -- mass of the C1-M1 pair, the objective of the optimisation.

The pair is modelled by its pitch cylinders (the team's convention, also used in the interim report):

    (1)  body  = (d_P^2 + d_G^2 - d_M1_bore^2) b             pinion solid, M1 with its bore
    (2)  hub   = (d_M1_hub^2 - d_M1_bore^2) max(0, b_M1_hub_min - b)
                                                            M1 hub, only when the face is narrower than the hub
    (3)  mass  = rho pi / 4 (body + hub) 1e-9               [kg]  (lengths in mm, rho in kg/m^3)
"""
import math


def gear_mass(geometry, b, system, material):
    """Mass [kg] of pinion and gear for the face width b [mm].

    geometry : GearGeometry (needs d_P and d_G)
    system   : System (needs d_M1_bore, d_M1_hub, b_M1_hub_min)
    material : Material (needs rho)
    """
    body = (geometry.d_P ** 2 + geometry.d_G ** 2 - system.d_M1_bore ** 2) * b
    hub = (system.d_M1_hub ** 2 - system.d_M1_bore ** 2) * max(0.0, system.b_M1_hub_min - b)
    return material.rho * math.pi / 4 * (body + hub) * 1e-9
