"""main.py -- entry point of the C1-M1 helical gear optimisation.

Run (from any folder; the inputs are found relative to this file, see constants.py):
    python src/main.py
"""
import math
import sys

from agma_factors import OutsideChartError, bending_geometry_factor_parts, pair_bending_geometry_factors
from constants import (AGMA, Bearings, Constraints, GeometryFactorTables, LoadConstants, Material, Shafts, System,
                       check_derived_values)
from geometry import GearGeometry, generate_candidates
from face_width import CONSTRAINT_NAMES, FaceWidthSearch
from load_factors import LoadFactors
from mass import gear_mass
from pareto import (axial_force_front, axial_force_points, design_point, lightest_with_margin, load_margin,
                    mass_margin_front, mass_margin_points)
from shaft_bearing import (BEARING_NAMES, ShaftBearingAnalysis, allowable_concentration, static_limits,
                           static_safety_factors, unchecked_bearings, unchecked_static_bearings)
from stresses import StressAnalysis


def print_result_table(results):
    """One line per candidate, feasible and lightest first: the b each constraint asks for, the b chosen, mass."""
    print("\nFace width search (b in mm, bisection per constraint; the largest b decides; b rounded up)")
    print("{:>5} {:>4} {:>4} {:>7} | {:>7} {:>7} {:>7} {:>7} {:>7} | {:>7} {:>6} {:>5} {:>7} | {:>6} {:>6} {:>6} {:>6}".format(
        "m_n", "N_P", "N_G", "psi", "S_F_P", "S_F_G", "S_H", "m_F", "m_tot", "b_min", "active", "b", "mass",
        "S_F_P", "S_F_G", "S_H_P", "S_H_G"))
    for r in results:
        g = r.geometry
        head = f"{g.m_n:5.2f} {g.N_P:4d} {g.N_G:4d} {g.psi:7.3f}"
        if not r.b_required:
            print(f"{head} | {r.reason}")
            continue
        needed = " ".join(f"{r.b_required[name]:7.2f}" if name in r.b_required else f"{'-':>7}" for name in CONSTRAINT_NAMES)
        if math.isnan(r.b):
            print(f"{head} | {needed} | {r.reason}")
            continue
        s = r.at
        print(f"{head} | {needed} | {r.b_min:7.2f} {r.active:>6} {r.b:5g} {r.mass:7.3f} | "
              f"{s['S_F_P']:6.2f} {s['S_F_G']:6.2f} {s['S_H_P']:6.2f} {s['S_H_G']:6.2f}"
              + ("" if r.feasible else f"   <- {r.reason}"))


def print_shaft_bearing_header():
    print("{:>5} {:>4} {:>4} {:>7} | {:>6} {:>6} {:>6} {:>6} | {:>7} | {:>6} {:>6} {:>6} {:>6}".format(
        "m_n", "N_P", "N_G", "psi", "n_f_cs", "n_f_os", "n_y_cs", "n_y_os", "F_a_net",
        *(f"C10_{n}" for n in BEARING_NAMES)))


def print_shaft_bearing_row(head, r):
    """Tail of one shaft and bearing line: safety factors of both shafts, net axial load [N], C10 needed [kN]."""
    print(f"{head} | {r.n_f_cs:6.2f} {r.n_f_os:6.2f} {r.n_y_cs:6.2f} {r.n_y_os:6.2f} | {r.F_a_net:7.0f} | "
          + " ".join(f"{r.C10_required[n] / 1000:6.1f}" for n in BEARING_NAMES))


def print_shaft_bearing_table(results, constraints, bearings):
    """One line per candidate: shaft safety factors, net axial load on the countershaft, C10 needed [kN] of A to D."""
    print(f"\nShaft safety factors (limit n_f >= {constraints.n_f_min:g}, n_y >= {constraints.n_y_min:g}; "
          "cs = countershaft, os = output shaft, smallest value over its sections; rotation as stated with the shaft sections above) "
          "and C10 needed [kN]")
    if bearings.Y_C_tablo:
        print(f"Bearing C equivalent load: Shigley Table 11-1 (C0_C = {bearings.C0_C / 1000:g} kN, V = {bearings.V_C:g}); "
              "bearings A, B: Eqs. 11-18 to 11-20, " f"K_A = {bearings.K_taper_A:g}, K_B = {bearings.K_taper_B:g}; D: F_e = F_r")
    else:
        print(f"Bearing C equivalent load: provisional X = {bearings.X_C:g}, Y = {bearings.Y_C:g} (Y_C_tablo = 0); "
              "bearings A, B: Eqs. 11-18 to 11-20, " f"K_A = {bearings.K_taper_A:g}, K_B = {bearings.K_taper_B:g}; D: F_e = F_r")
    print_shaft_bearing_header()
    for r in results:
        g = r.geometry
        head = f"{g.m_n:5.2f} {g.N_P:4d} {g.N_G:4d} {g.psi:7.3f}"
        sb = r.shaft_bearing
        if sb is None:                                   # rejected before the shaft and bearing result existed
            print(f"{head} | {r.reason}")
            continue
        marks = [] if sb.n_f >= constraints.n_f_min else ["n_f"]
        marks += [] if sb.n_y >= constraints.n_y_min else ["n_y"]
        print_shaft_bearing_row(head, sb)
        if marks:
            print(f"{'':>24}   ^ below the limit: {', '.join(marks)}")


def print_section_table(title, result):
    """Every shaft section of one candidate: geometry, K_t, q, K_f (Figs. A-15-9 / A-15-8, Eqs. 6-32, 6-34, 6-35),
    loads and safety factors (worst over the rotation directions set by Shafts.rot_both / rot_dir)."""
    print(f"\nShaft sections of {title} (d, D, r in mm; M, T in N*m; q from Eq. 6-34; r = 0: no shoulder)")
    print("{:<34} {:>7} {:>6} {:>7} {:>4} {:>6} {:>5} {:>5} {:>5} {:>5} {:>5} {:>5} {:>6} {:>6} {:>6} {:>6}".format(
        "section (shaft, CAD x)", "x", "d", "D", "r", "D/d", "r/d", "K_t", "q", "K_f", "K_ts", "K_fs", "M", "T",
        "n_f", "n_y"))
    for s in result.sections:
        n = s["notch"]
        name = ("cs " if s["shaft"] == "cs" else "os ") + s["name"]
        shoulder = (f"{n.r:4.1f} {n.D / n.d:6.3f} {n.r / n.d:5.3f}" if n.r else f"{'-':>4} {'-':>6} {'-':>5}")
        print(f"{name:<34} {s['x']:7.1f} {n.d:6.2f} {n.D:7.2f} {shoulder} {n.K_t:5.2f} {n.q:5.2f} {n.K_f:5.2f} "
              f"{n.K_ts:5.2f} {n.K_fs:5.2f} {s['M'] / 1000:6.0f} {s['T'] / 1000:6.0f} "
              + " ".join(f"{v:6.2f}" if v < 100 else f"{'>100':>6}" for v in (s["n_f"], s["n_y"])))
    print("  governing sections: " + "; ".join(
        f"{shaft} n_f = {result.governing(shaft)['n_f']:.2f} at {result.governing(shaft)['name']}, "
        f"n_y = {result.governing(shaft, 'n_y')['n_y']:.2f} at {result.governing(shaft, 'n_y')['name']}"
        for shaft in ("cs", "os")))


def print_check_sections(title, result, shafts, constraints):
    """Sections with kisit = 0 (mil_kesitleri.csv): computed like the others, but no constraint of the search.
    K_max = the largest K_f = K_fs that still meets both limits."""
    if not result.check_sections:
        return
    print(f"\nSections reported only (kisit = 0, NOT part of the candidate selection), {title}")
    print("{:<58} {:>7} {:>6} {:>6} {:>5} {:>5} {:>5} {:>6} {:>6} {:>6} {:>6} {:>5}".format(
        "section (shaft, CAD x)", "x", "d", "r", "K_t", "K_f", "K_fs", "M", "T", "n_f", "n_y", "K_max"))
    for s in result.check_sections:
        n = s["notch"]
        K_max = allowable_concentration(shafts, s["M"], s["T"], n.d, constraints.n_f_min, constraints.n_y_min)
        low = s["n_f"] < constraints.n_f_min or s["n_y"] < constraints.n_y_min
        print(f"{('cs ' if s['shaft'] == 'cs' else 'os ') + s['name']:<58} {s['x']:7.1f} {n.d:6.2f} {n.r:6.3f} "
              f"{n.K_t:5.2f} {n.K_f:5.2f} {n.K_fs:5.2f} {s['M'] / 1000:6.0f} {s['T'] / 1000:6.0f} {s['n_f']:6.2f} "
              f"{s['n_y']:6.2f} {K_max:5.2f}" + ("   <- BELOW THE LIMIT" if low else ""))


def print_check_warning(result, constraints):
    """One warning next to the feasibility count if a reported-only section is below a limit."""
    low = [s for s in result.check_sections
           if s["n_f"] < constraints.n_f_min or s["n_y"] < constraints.n_y_min]
    if not low:
        return
    print("WARNING: the CAD shafts do NOT meet the shaft limits at sections that the candidate selection leaves out "
          "(kisit = 0): " + "; ".join(f"{s['name']} n_f = {s['n_f']:.2f}" for s in low)
          + ". 'Feasible' above and below does not cover them.")


def print_static_summary(feasible, bearings, constraints):
    """Static safety factor s0 = C0 / P0 (limit s0_min): the smallest value over the feasible candidates, per bearing."""
    if not feasible:
        return
    limits = static_limits(constraints)
    print("\nStatic check (P0 = max(F_r, X0 F_r + Y0 F_a); s0 = C0 / P0 against the limit of each bearing); "
          "smallest s0 over the feasible candidates")
    s0 = [static_safety_factors(r.shaft_bearing, bearings) for r in feasible]
    for name in BEARING_NAMES:
        values = [x[name] for x in s0]
        if all(v != v for v in values):                           # nan: no static rating for this bearing
            print(f"  {name}: no catalog C0, not checked")
            continue
        k = min(range(len(values)), key=lambda i: values[i])
        g = feasible[k].geometry
        print(f"  {name}: s0 = {values[k]:.2f} (limit {limits[name]:g}; P0 = {feasible[k].shaft_bearing.P0[name] / 1000:.1f} kN) at "
              f"{g.m_n:g} mm {g.N_P}/{g.N_G}; lightest candidate: s0 = {values[0]:.2f}")


def print_pareto(search, results, reference_mass, reference_lambda, targets=(1.0, 1.1, 1.2, 1.3, 1.4, 1.5)):
    """The two Pareto fronts (pareto.py): mass against the load margin lambda, and mass against the axial force W_a."""
    points = mass_margin_points(search, results)
    if not points:
        return
    front = mass_margin_front(points)
    print(f"\nPareto front 1: mass against load margin lambda (minimise mass, maximise lambda). {len(front)} of {len(points)} points "
          f"(every feasible candidate at b = its own b ... b_max = {search.constraints.b_max:g} mm)")
    print("lambda = factor by which the torque can rise before a gear constraint is reached (S_F, S_H); "
          "lambda_shaft = the same for the shaft n_f and n_y (smallest over the shaft sections)")
    print(f"Spur reference at b = {search.system.b_ref:g} mm: {reference_mass:.3f} kg, lambda = {reference_lambda:.3f}")
    print("{:>5} {:>4} {:>4} {:>7} {:>4} {:>7} {:>7} {:>8} {:>10}".format("m_n", "N_P", "N_G", "psi", "b", "mass", "lambda", "set by", "lambda_shaft"))
    for p in front:
        print(f"{p.m_n:5.2f} {p.N_P:4d} {p.N_G:4d} {p.psi:7.3f} {p.b:4g} {p.mass:7.3f} {p.lam:7.3f} {p.limiting:>8} {p.lam_shaft:10.3f}")

    print("\nWhat extra margin costs (epsilon-constraint on front 1): the lightest design with lambda >= target")
    print("{:>8} | {:>5} {:>4} {:>4} {:>4} {:>7} {:>7} {:>10}".format("lambda >=", "m_n", "N_P", "N_G", "b", "mass", "lambda", "lambda_shaft"))
    for target, p in lightest_with_margin(points, targets):
        if p is None:
            print(f"{target:8.2f} | no design reaches it")
        else:
            print(f"{target:8.2f} | {p.m_n:5.2f} {p.N_P:4d} {p.N_G:4d} {p.b:4g} {p.mass:7.3f} {p.lam:7.3f} {p.lam_shaft:10.3f}")

    axial = axial_force_points(search, results)
    front_2 = axial_force_front(axial)
    print(f"\nPareto front 2: mass against the axial force W_a of C1 (minimise both). {len(front_2)} of {len(axial)} feasible candidates "
          "(each at its own b)")
    print("{:>5} {:>4} {:>4} {:>7} {:>4} {:>7} {:>8} {:>8} {:>7} {:>10}".format(
        "m_n", "N_P", "N_G", "psi", "b", "mass", "W_a [N]", "C10_C [kN]", "lambda", "lam_shaft"))
    for p in front_2:
        print(f"{p.m_n:5.2f} {p.N_P:4d} {p.N_G:4d} {p.psi:7.3f} {p.b:4g} {p.mass:7.3f} {p.W_a:8.0f} {p.C10_C / 1000:8.1f} "
              f"{p.lam:7.3f} {p.lam_shaft:10.3f}")


def print_candidate_margins(search, results, reference_lambda):
    """One line per feasible candidate at its own b: the load margin lambda (pareto.py, eq. 1), the shaft margin
    lambda_shaft (eq. 2), the mass, the axial force W_a of C1 and the C10 needed of bearing C. These are the values
    the candidate selection in the final report (Section 3.5) reads."""
    feasible = [r for r in results if r.feasible]
    if not feasible:
        return
    print(f"\nLoad margin of every feasible candidate at its own b (lambda: gear S_F, S_H; lambda_shaft: shaft n_f, n_y). "
          f"Spur reference lambda = {reference_lambda:.3f}")
    print("{:>5} {:>4} {:>4} {:>7} {:>4} {:>7} {:>7} {:>8} {:>10} {:>8} {:>10} {:>6}  {}".format(
        "m_n", "N_P", "N_G", "psi", "b", "mass", "lambda", "set by", "lam_shaft", "W_a [N]", "C10_C [kN]", "n_f_cs",
        "lam_shaft set by"))
    c = search.constraints
    for r in feasible:
        p = design_point(search, r, r.b)
        sb = r.shaft_bearing
        key, limit = ("n_f", c.n_f_min) if sb.n_f / c.n_f_min <= sb.n_y / c.n_y_min else ("n_y", c.n_y_min)
        section = min(sb.sections, key=lambda s: s[key])
        print(f"{p.m_n:5.2f} {p.N_P:4d} {p.N_G:4d} {p.psi:7.3f} {p.b:4g} {p.mass:7.3f} {p.lam:7.3f} {p.limiting:>8} "
              f"{p.lam_shaft:10.3f} {p.W_a:8.0f} {p.C10_C / 1000:10.1f} {sb.n_f_cs:6.2f}  "
              f"{key} at {section['shaft']} {section['name']}")


def print_tooth_static(reference_at, reference, b_ref, results, load, shafts, n_s_min):
    """Static tooth-root check at the nominal torque T_P (interim Sec. 3.7 calls it peak launch torque): the root stress of
    Eq. 14-15 at b (same K factors as S_F, K_o = 1) against the core yield strength S_y of AISI 9310,
    n_s = S_y / sigma. n_s >= 1 means no yield (team limit n_s_min); n_s * T_P is the pinion torque at which the root reaches S_y."""
    print(f"\nStatic tooth-root check at nominal torque T_P = {load.T_P:.1f} N*m (no shock torque): n_s = S_y / sigma, "
          f"S_y = {shafts.S_y:g} MPa (core yield); n_s is the multiple of T_P the root takes before S_y. Team criterion n_s >= {n_s_min:g}.")
    print("With the same K factors n_s is proportional to S_F, so it is checked at b but does not set b.")
    print("{:>5} {:>4} {:>4} {:>7} {:>4} {:>8} {:>8} {:>6} {:>6} {:>12}  {}".format(
        "m_n", "N_P", "N_G", "psi", "b", "sig_P", "sig_G", "n_s_P", "n_s_G", "T_yield[Nm]", "result"))

    def row(g, b, at, note=""):
        n_P, n_G = shafts.S_y / at["sigma_P_nom"], shafts.S_y / at["sigma_G_nom"]
        print(f"{g.m_n:5.2f} {g.N_P:4d} {g.N_G:4d} {g.psi:7.3f} {b:4g} {at['sigma_P_nom']:8.1f} {at['sigma_G_nom']:8.1f} "
              f"{n_P:6.2f} {n_G:6.2f} {min(n_P, n_G) * load.T_P:12.0f}  "
              f"{'ok' if min(n_P, n_G) >= n_s_min else 'FAIL'}{note}")
        return min(n_P, n_G)

    row(reference, b_ref, reference_at, "  (spur reference)")
    lowest = [row(r.geometry, r.b, r.at) for r in results if r.feasible]
    if lowest:
        print(f"Lowest n_s of the {len(lowest)} feasible candidates: {min(lowest):.2f}")


def print_stress_header():
    columns = ["m_n", "N_P", "N_G", "psi", "W_t", "sig_P", "sig_G", "sigc_P", "sigc_G", "S_F_P", "S_F_G", "S_H_P", "S_H_G"]
    print("{:>5} {:>4} {:>4} {:>7} {:>8} {:>8} {:>8} {:>8} {:>8} {:>6} {:>6} {:>6} {:>6}".format(*columns))


def print_stress_row(head, r):
    """Tail of one stress-table line: W_t [N], the four stresses [MPa] and the four safety factors."""
    print(f"{head} {r['W_t']:8.0f} {r['sigma_P']:8.1f} {r['sigma_G']:8.1f} {r['sigma_c_P']:8.1f} "
          f"{r['sigma_c_G']:8.1f} {r['S_F_P']:6.2f} {r['S_F_G']:6.2f} {r['S_H_P']:6.2f} {r['S_H_G']:6.2f}")


def print_stress_table(factors, tables, load, material, agma, b):
    """One line per candidate: tooth load, stresses and safety factors at the face width b [mm]."""
    print(f"\nStresses [MPa] and safety factors at b = {b:g} mm (Y_N, Z_N at N_L = {agma.N_L:g} for both gears)")
    print_stress_header()
    for f in factors:
        g = f.geometry
        head = f"{g.m_n:5.2f} {g.N_P:4d} {g.N_G:4d} {g.psi:7.3f}"
        try:
            Y_J_P, Y_J_G = pair_bending_geometry_factors(g, tables, agma)
        except OutsideChartError as error:
            print(f"{head}   no Y_J: {error}")
            continue
        print_stress_row(head, StressAnalysis(f, load, material, Y_J_P, Y_J_G).at(b))


def print_factor_table(factors, b):
    """One line per candidate: velocity and the load factors at the face width b [mm]."""
    print(f"\nLoad factors at b = {b:g} mm (V and K_v do not depend on b)")
    print(f"{'m_n':>5} {'N_P':>4} {'N_G':>4} {'psi':>7} {'V':>7} {'K_v':>6} {'K_s_P':>6} {'K_s_G':>6} {'K_H':>6}")
    for f in factors:
        g, r = f.geometry, f.at(b)
        print(f"{g.m_n:5.2f} {g.N_P:4d} {g.N_G:4d} {g.psi:7.3f} {r['V']:7.3f} "
              f"{r['K_v']:6.3f} {r['K_s_P']:6.3f} {r['K_s_G']:6.3f} {r['K_H']:6.3f}")


def print_bending_geometry_table(candidates, tables, agma):
    """One line per candidate: J' and the Fig. 14-8 multiplier of each gear, and Y_J of both."""
    print("\nBending geometry factor Y_J (Figs. 14-7 and 14-8, J_uzat = {}, J_carpan_es = {})"
          .format(agma.J_uzat, agma.J_carpan_es))
    columns = ["m_n", "N_P", "N_G", "psi", "J'_P", "M_P", "J'_G", "M_G", "Y_J_P", "Y_J_G"]
    print("{:>5} {:>4} {:>4} {:>7} {:>6} {:>6} {:>6} {:>6} {:>6} {:>6}".format(*columns))
    for g in candidates:
        head = f"{g.m_n:5.2f} {g.N_P:4d} {g.N_G:4d} {g.psi:7.3f}"
        try:
            Y_J_P, Y_J_G = pair_bending_geometry_factors(g, tables, agma)
        except OutsideChartError as error:
            print(f"{head}   no Y_J: {error}")
            continue
        N_m_P, N_m_G = (g.N_G, g.N_P) if agma.J_carpan_es else (g.N_P, g.N_G)
        J_P, M_P = bending_geometry_factor_parts(g.psi, g.N_P, N_m_P, tables, agma.J_uzat)
        J_G, M_G = bending_geometry_factor_parts(g.psi, g.N_G, N_m_G, tables, agma.J_uzat)
        print(f"{head} {J_P:6.3f} {M_P:6.3f} {J_G:6.3f} {M_G:6.3f} {Y_J_P:6.3f} {Y_J_G:6.3f}")


def main():
    # Load every constant from the CSV files
    system = System()
    load = LoadConstants()
    material = Material()
    agma = AGMA()
    tables = GeometryFactorTables()
    shafts = Shafts()
    bearings = Bearings()
    constraints = Constraints()

    # Stop early if a derived value (T_P, n_P, psi_A, S_e) is out of date in the CSV
    check_derived_values(system, load, shafts)

    # Geometric pre-screening: fits C, psi range, ratio tolerance, pinion virtual tooth count
    candidates = generate_candidates(system, constraints)
    print(f"{len(candidates)} geometrically feasible candidates (m_n, N_P, N_G)")

    # Load factors K_v, K_s, K_H (Shigley Secs. 14-7, 14-10, 14-11).
    # K_v depends only on the geometry. K_s and K_H depend on the face width b, which is the unknown
    # of the optimisation, so a LoadFactors object keeps them as functions of b.
    reference = GearGeometry(system, system.m_ref, system.N_P_ref, system.N_G_ref)
    ref_load_factors = LoadFactors(reference, load, agma)
    ref_factors = ref_load_factors.at(system.b_ref)
    print("\nReference spur design at b = {b:g} mm: V = {V:.3f} m/s, K_v = {K_v:.3f}, "
          "K_s_P = {K_s_P:.3f}, K_s_G = {K_s_G:.3f}, K_H = {K_H:.3f}".format(**ref_factors))

    factors = [LoadFactors(g, load, agma) for g in candidates]
    print_factor_table(factors, constraints.b_max)

    # Bending geometry factor Y_J: read from the chart tables at each candidate's own helix angle
    print_bending_geometry_table(candidates, tables, agma)

    # Tooth loads, stresses and safety factors (Eqs. 14-15, 14-16, 14-41, 14-42).
    # The spur reference has psi = 0, outside the helical Y_J charts, so it uses its own Y_J values from the CSV.
    reference_stress = StressAnalysis(ref_load_factors, load, material, system.Y_J_P_ref, system.Y_J_G_ref)
    print(f"\nReference spur design at b = {system.b_ref:g} mm (Y_J = {system.Y_J_P_ref:g} / {system.Y_J_G_ref:g}):")
    print_stress_header()
    print_stress_row(f"{reference.m_n:5.2f} {reference.N_P:4d} {reference.N_G:4d} {reference.psi:7.3f}",
                     reference_stress.at(system.b_ref))
    print_stress_table(factors, tables, load, material, agma, constraints.b_max)

    # Face width search: for every candidate the smallest b of each constraint (bisection), the largest of them
    # rounded up to a whole step, then the mass at that b. The shaft and bearing checks are applied to the
    # same candidates (their loads do not depend on b).
    print(f"\nReference spur design: mass {gear_mass(reference, system.b_ref, system, material):.3f} kg at b = {system.b_ref:g} mm")
    search = FaceWidthSearch(system, load, material, agma, tables, constraints, shafts, bearings)
    results = search.evaluate_all(candidates)
    print_result_table(results)

    # Shafts and bearings. The interim report (Tables 3.9 and 3.10) leaves the input-pair gear z_B out and takes
    # F_e = F_r; the first reference line reproduces it, the second is the model the constraints use.
    own_radii = ", ".join(f"{s.shaft} {s.name.split('(')[-1].rstrip(')')} = {s.r_max:g} mm"
                          for s in shafts.sections if s.r_max is not None and s.constraint)
    print(f"\nShaft sections: K_f, K_fs by Shigley Eq. 6-32 at every shoulder (K_t from Figs. A-15-9 and A-15-8, "
          f"q from Eqs. 6-34 and 6-35), r = min({shafts.r_omuz:g} mm, shoulder height); own r at "
          f"{own_radii} (CAD values, shaft STEP files of 23.12.2026); "
          f"rotation: {'both directions, worst case' if shafts.rot_both else ('real engine direction only (clockwise from the front)' if shafts.rot_dir == -1 else 'one direction, rot_dir = 1')}")
    print(f"The interim line below keeps the report's K_f = {shafts.K_f:g}, K_fs = {shafts.K_fs:g} at the two gear seats.")
    print("Reference spur design:")
    print_shaft_bearing_header()
    reference_shafts = ShaftBearingAnalysis(reference, system, load, shafts, bearings, system.b_ref)
    reference_head = f"{reference.m_n:5.2f} {reference.N_P:4d} {reference.N_G:4d} {reference.psi:7.3f}"
    print_shaft_bearing_row(reference_head, reference_shafts.evaluate_pair_only())
    print(f"{'':>24}   ^ interim model: only the C1 / M1 force, F_e = F_r (Tables 3.9 and 3.10: n_f 1.91 / 1.82, "
          "n_y 5.16 / 4.58, C10 31.8 / 15.0 / 32.5 / 16.6 kN)")
    print_shaft_bearing_row(reference_head, reference_shafts.evaluate())
    print(f"{'':>24}   ^ constraint model: with the input-pair gear z_B (W_a = {reference_shafts.W_aB:.0f} N on the "
          "countershaft) and the tapered-bearing induced thrust")
    print_shaft_bearing_table(results, constraints, bearings)
    missing = unchecked_bearings(bearings)
    if missing:
        print(f"\nBearing constraint NOT applied to bearing {', '.join(missing)}: catalog C10 is empty in "
              f"mil_ve_rulman_sabitleri.csv ({', '.join('C_' + n for n in missing)}). Fill the values and the check starts working.")

    missing_static = unchecked_static_bearings(bearings)
    if missing_static:
        print(f"Static constraint NOT applied to bearing {', '.join(missing_static)}: catalog C0 is empty in "
              f"mil_ve_rulman_sabitleri.csv ({', '.join('C0_' + n for n in missing_static)}).")

    feasible = [r for r in results if r.feasible]
    print_section_table(f"the reference spur design ({reference.m_n:g} mm {reference.N_P}/{reference.N_G}, "
                        f"b = {system.b_ref:g} mm)", reference_shafts.evaluate())
    if feasible:
        g = feasible[0].geometry
        print_section_table(f"the lightest candidate ({g.m_n:g} mm {g.N_P}/{g.N_G}, b = {feasible[0].b:g} mm)",
                            feasible[0].shaft_bearing)
        print_check_sections(f"lightest candidate ({g.m_n:g} mm {g.N_P}/{g.N_G})", feasible[0].shaft_bearing,
                             shafts, constraints)
    print_static_summary(feasible, bearings, constraints)
    print(f"\n{len(feasible)} of {len(results)} candidates feasible "
          f"(S_F, S_H, m_F >= {constraints.m_F_min:g}, m_tot, b <= b_max = {constraints.b_max:g} mm, shaft n_f and n_y >= {constraints.n_f_min:g})")
    if feasible:
        print_check_warning(feasible[0].shaft_bearing, constraints)
    if feasible:
        best = feasible[0]
        g = best.geometry
        print(f"Lightest: m_n = {g.m_n:g} mm, {g.N_P}/{g.N_G} teeth, psi = {g.psi:.2f} deg, b = {best.b:g} mm "
              f"(set by {best.active}), {best.mass:.3f} kg, m_F = {best.m_F:.2f}")
        print(f"          C10 needed [kN]: " + ", ".join(f"{n} {best.shaft_bearing.C10_required[n] / 1000:.1f}" for n in BEARING_NAMES))

    # Pareto fronts: mass against the load margin and against the axial force (pareto.py)
    reference_lambda = load_margin(reference_stress.at(system.b_ref), constraints)[0]
    print_pareto(search, results, gear_mass(reference, system.b_ref, system, material), reference_lambda)
    print_candidate_margins(search, results, reference_lambda)
    print_tooth_static(reference_stress.at(system.b_ref), reference, system.b_ref, results, load, shafts, constraints.n_s_min)


if __name__ == "__main__":
    sys.stdout.reconfigure(encoding="utf-8")    # section names of mil_kesitleri.csv are Turkish
    main()
