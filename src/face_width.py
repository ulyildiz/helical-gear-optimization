"""face_width.py -- the smallest face width b of each candidate pair, its mass, and whether it is feasible.

The unknown of the optimisation is the face width b. For one candidate (m_n, N_P, N_G), in this order:

  1. Y_J of both gears from the charts (agma_factors). If the chart has no value the candidate is dropped.
  2. Five constraints depend on b. Each is "feasible from some b on", because the stresses fall as b grows
     and the face contact ratio grows with b:
        S_F_P   S_F,P >= S_F_P_min                        bending, pinion
        S_F_G   S_F,G >= S_F_G_min                        bending, gear
        S_H     min(S_H,P, S_H,G) >= S_H_min              pitting, both gears
        m_F     m_F >= m_F_min                            face contact ratio       (helical pairs only)
        m_tot   m_c + m_F > m_tot_min                     total contact ratio      (helical pairs only)
     The smallest b of each one is found by bisection (smallest_b).
  3. The largest of the five is the required face width b_min; the constraint that asks for it is the "active" one.
  4. b is b_min rounded up to a multiple of b_step, then all five are checked again at that b; if one fails, b is
     raised by b_step until all hold.
  5. The mass of the pair at that b (mass.py).
  6. The candidate is feasible if b <= b_max and, when the shaft and bearing constants are given, the shaft and
     bearing checks of shaft_bearing.py hold. They are checked once per candidate, at the b of step 4 (the two
     sections at the faces of C1 sit at x_C1 -/+ b/2): n_f >= n_f_min and n_y >= n_y_min at every section of mil_kesitleri.csv, and, for each bearing whose catalog
     rating is given, C10 needed <= C10 catalog (dynamic) and s0_min P0 <= C0 catalog (static, limit per bearing). A bearing
     without the rating is not checked against it. With the same constants the tooth-root static check is applied at
     the b of step 4: n_s = S_y / sigma >= n_s_min for pinion and gear (S_y = core yield in shafts). sigma is the
     bending stress of S_F with K_o = 1 (nominal torque), so n_s is proportional to K_o S_F and never sets b; it is
     not one of the five constraints.

The search runs between 1 mm and 2 d_P. 2 d_P is where b/d_P = 2, the limit of the C_ma equation (Table 14-9),
so K_H is not defined above it. A constraint that is still unmet there gets b = inf.

The Pareto fronts built on these results are in pareto.py.

Usage:
    search = FaceWidthSearch(system, load, material, agma, tables, constraints, shafts, bearings)
    results = search.evaluate_all(candidates)         # lightest feasible first
    best = results[0]
    print(best.b, best.active, best.mass)
"""
import math

from agma_factors import OutsideChartError, pair_bending_geometry_factors
from load_factors import LoadFactors
from mass import gear_mass
from shaft_bearing import (OutsideTableError, ShaftBearingAnalysis, unmet_bearing_constraints,
                           unmet_shaft_constraints, unmet_static_constraints)
from stresses import StressAnalysis

CONSTRAINT_NAMES = ("S_F_P", "S_F_G", "S_H", "m_F", "m_tot")
_B_LOWEST = 1.0         # lowest face width tried [mm]
_B_TOLERANCE = 1e-4     # bisection stops when the bracket is this narrow [mm]
_ROUND_SLACK = 1e-3     # b_min is the feasible end of the bracket; this much below it still rounds to the same step [mm]


# --------------------------------------------------------------------------- bisection

def smallest_b(is_feasible, b_lo, b_hi, tol=_B_TOLERANCE, trace=None):
    """Smallest b in [b_lo, b_hi] for which is_feasible(b) is True, found by bisection [mm].

    is_feasible must be False below some limit and True from there on. Returns b_lo if it is already feasible
    and inf if even b_hi is not. The result is the feasible end of the final bracket, within tol of the limit.
    If `trace` is a list, every step is appended as (lower end, upper end, middle, feasible at the middle).
    """
    if is_feasible(b_lo):
        return b_lo
    if not is_feasible(b_hi):
        return math.inf
    while b_hi - b_lo > tol:
        middle = (b_lo + b_hi) / 2
        ok = is_feasible(middle)
        if trace is not None:
            trace.append((b_lo, b_hi, middle, ok))
        if ok:
            b_hi = middle
        else:
            b_lo = middle
    return b_hi


def constraint_checks(geometry, analysis, constraints):
    """{name: function of b -> True if the constraint holds} for one candidate (names in CONSTRAINT_NAMES)."""
    def lowest_S_H(b):
        r = analysis.at(b)
        return min(r["S_H_P"], r["S_H_G"])

    checks = {
        "S_F_P": lambda b: analysis.at(b)["S_F_P"] >= constraints.S_F_P_min,
        "S_F_G": lambda b: analysis.at(b)["S_F_G"] >= constraints.S_F_G_min,
        "S_H": lambda b: lowest_S_H(b) >= constraints.S_H_min,
    }
    if not geometry.is_spur:
        checks["m_F"] = lambda b: geometry.face_contact_ratio(b) >= constraints.m_F_min - 1e-12
        checks["m_tot"] = lambda b: geometry.total_contact_ratio(b) > constraints.m_tot_min
    return checks


# --------------------------------------------------------------------------- one candidate

class CandidateResult:
    """Outcome for one candidate. Fields that could not be found stay nan (or None / empty).

    geometry    GearGeometry
    Y_J_P, Y_J_G  bending geometry factors
    b_required  {constraint: smallest b [mm]} (inf if not reachable below 2 d_P)
    active      constraint that asks for the largest b
    b_min       that largest b before rounding [mm]
    b           face width after rounding up to a multiple of b_step [mm]
    at          StressAnalysis.at(b): stresses and safety factors at b
    m_F, m_tot  face contact ratio and total contact ratio at b
    mass        mass of the pair at b [kg]
    analysis    StressAnalysis of the candidate (stresses at any b: analysis.at(b)); None if Y_J or b was not found
    shaft_bearing  ShaftBearingResult (None if the shaft and bearing constants were not given, or if bearing C
                   is above Table 11-1 and the candidate was rejected for that)
    feasible    True if b was found, b <= b_max and the shaft and bearing checks hold
    reason      why not feasible ('' if feasible), reasons joined by '; '
    """

    def __init__(self, geometry):
        self.geometry = geometry
        self.Y_J_P = self.Y_J_G = math.nan
        self.b_required = {}
        self.active = None
        self.b_min = self.b = self.m_F = self.m_tot = self.mass = math.nan
        self.at = None
        self.analysis = None
        self.shaft_bearing = None
        self.feasible = False
        self.reason = ""

    def __repr__(self):
        g = self.geometry
        state = f"b = {self.b:g} mm, {self.mass:.3f} kg" if self.feasible else f"infeasible: {self.reason}"
        return f"CandidateResult({g.m_n:g}, {g.N_P}/{g.N_G}, {state})"


class FaceWidthSearch:
    """Finds b, the mass and the feasibility of candidates with the constants it is given."""

    def __init__(self, system, load, material, agma, tables, constraints, shafts=None, bearings=None):
        """shafts and bearings (constants.Shafts, constants.Bearings) switch on the shaft and bearing checks;
        without them only the gear constraints and b_max are applied."""
        if (shafts is None) != (bearings is None):
            raise ValueError("give both shafts and bearings, or neither")
        self.system, self.load, self.material = system, load, material
        self.agma, self.tables, self.constraints = agma, tables, constraints
        self.shafts, self.bearings = shafts, bearings

    def evaluate(self, geometry):
        """CandidateResult of one GearGeometry."""
        result = CandidateResult(geometry)
        constraints = self.constraints

        # 0. shaft and bearing loads (loads independent of b and of Y_J; redone at the chosen b in step 5)
        shaft_reasons = []
        if self.shafts is not None:
            try:
                result.shaft_bearing = ShaftBearingAnalysis(geometry, self.system, self.load,
                                                            self.shafts, self.bearings).evaluate()
            except OutsideTableError as error:        # F_a / C0 of bearing C is above Table 11-1: reject, do not stop
                result.reason = f"bearing C: {error}"
                return result
            shaft_reasons = (unmet_shaft_constraints(result.shaft_bearing, constraints)
                             + unmet_bearing_constraints(result.shaft_bearing, self.bearings)
                             + unmet_static_constraints(result.shaft_bearing, self.bearings, constraints))

        # 1. Y_J
        try:
            result.Y_J_P, result.Y_J_G = pair_bending_geometry_factors(geometry, self.tables, self.agma)
        except OutsideChartError as error:
            result.reason = f"no Y_J: {error}"
            return result

        analysis = StressAnalysis(LoadFactors(geometry, self.load, self.agma), self.load, self.material,
                                  result.Y_J_P, result.Y_J_G)
        checks = constraint_checks(geometry, analysis, constraints)

        # 2. smallest b of every constraint
        b_highest = 2 * geometry.d_P
        result.b_required = {name: smallest_b(check, _B_LOWEST, b_highest) for name, check in checks.items()}

        # 3. the largest decides
        result.active = max(result.b_required, key=result.b_required.get)
        result.b_min = result.b_required[result.active]
        if math.isinf(result.b_min):
            unmet = [name for name, b in result.b_required.items() if math.isinf(b)]
            result.reason = f"b not found below 2 d_P = {b_highest:.1f} mm ({', '.join(unmet)})"
            return result

        # 4. round up to a multiple of b_step, check again
        step = constraints.b_step
        b = math.ceil((result.b_min - _ROUND_SLACK) / step) * step
        while b <= b_highest and not all(check(b) for check in checks.values()):
            b += step
        if b > b_highest:
            result.reason = f"rounded b exceeds 2 d_P = {b_highest:.1f} mm"
            return result

        # 5. results at b
        result.analysis = analysis
        result.b = b
        result.at = analysis.at(b)
        result.m_F = geometry.face_contact_ratio(b)
        result.m_tot = geometry.total_contact_ratio(b)
        result.mass = gear_mass(geometry, b, self.system, self.material)
        if self.shafts is not None:               # the C1 face sections are at x_C1 -/+ b/2
            result.shaft_bearing = ShaftBearingAnalysis(geometry, self.system, self.load,
                                                        self.shafts, self.bearings, b).evaluate()
            shaft_reasons = (unmet_shaft_constraints(result.shaft_bearing, constraints)
                             + unmet_bearing_constraints(result.shaft_bearing, self.bearings)
                             + unmet_static_constraints(result.shaft_bearing, self.bearings, constraints))
        reasons = []
        if b > constraints.b_max:
            reasons.append(f"b = {b:g} mm > b_max = {constraints.b_max:g} mm")
        if self.shafts is not None:               # tooth-root static check at T_P
            n_s = self.shafts.S_y / max(result.at["sigma_P_nom"], result.at["sigma_G_nom"])
            if n_s < constraints.n_s_min:
                reasons.append(f"tooth static n_s = {n_s:.2f} < {constraints.n_s_min:g}")
        reasons += shaft_reasons
        result.feasible = not reasons
        result.reason = "; ".join(reasons)
        return result

    def evaluate_all(self, candidates):
        """Results of all candidates, feasible first, then lightest first (ties: smaller b_min)."""
        results = [self.evaluate(geometry) for geometry in candidates]
        return sorted(results, key=lambda r: (not r.feasible, _inf_if_nan(r.mass), _inf_if_nan(r.b_min)))


def _inf_if_nan(x):
    return math.inf if math.isnan(x) else x
