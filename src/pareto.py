"""pareto.py -- the two Pareto fronts of the project, built on the feasible candidates of face_width.py.

The single-objective search gives every candidate its smallest face width b and its mass. Two more quantities pull
against the mass, and the team wants them as Pareto fronts instead of one number:

  front 1   mass [kg]   vs   load margin lambda          (minimise the mass, maximise lambda)
  front 2   mass [kg]   vs   axial force W_a of C1 [N]   (minimise both)

A design A dominates B if A is at least as good in both objectives and strictly better in one. The Pareto front is the
set of designs nobody dominates. Choosing a point on it is an engineering decision, not a calculation.

Load margin (front 1). lambda is the factor by which the torque can rise before a gear constraint is reached:

    (1)  lambda = min( S_F,P / S_F,P,min,  S_F,G / S_F,G,min,  (S_H,P / S_H,min)^2,  (S_H,G / S_H,min)^2 )

  Bending stress is linear in the tooth load W_t (Eq. 14-15) and contact stress goes with sqrt(W_t) (Eq. 14-16), so at
  the torque lambda T_P the safety factors are S_F / lambda and S_H / sqrt(lambda). K_o, K_v, K_s, K_H, K_B, Y_J and Z_I
  do not depend on W_t, so the scaling is exact. lambda = 1 means a constraint is exactly at its limit.
  Every feasible candidate gives one point per face width b = b_own ... b_max (b_step apart): a wider face is heavier
  and has a larger lambda.

Shaft margin (information, not an objective). lambda counts the gear constraints only. The shaft constraints scale the
same way (sigma_a and sigma_m are linear in the torque, so n_f and n_y are proportional to 1/T):

    (2)  lambda_shaft = min( n_f / n_f,min,  n_y / n_y,min )

  A point with lambda > lambda_shaft carries a gear margin that the shaft cannot use. The bearings are not scaled here.

Axial force (front 2). W_a = W_t tan(psi) does not depend on b, so each candidate is one point (at its own b).

Usage:
    results = search.evaluate_all(candidates)
    points = mass_margin_points(search, results)
    front_1 = pareto_front(points, cost=lambda p: p.mass, benefit=lambda p: p.lam)
    front_2 = axial_force_front(axial_force_points(search, results))
    for target, p in lightest_with_margin(points, (1.0, 1.1, 1.2)): ...
"""
import math
from dataclasses import dataclass


def load_margin(at, constraints):
    """(1) lambda and the term that sets it, from the dict of StressAnalysis.at(b).

    Returns (lambda, name) with name one of 'S_F_P', 'S_F_G', 'S_H_P', 'S_H_G'."""
    terms = {"S_F_P": at["S_F_P"] / constraints.S_F_P_min,
             "S_F_G": at["S_F_G"] / constraints.S_F_G_min,
             "S_H_P": (at["S_H_P"] / constraints.S_H_min) ** 2,
             "S_H_G": (at["S_H_G"] / constraints.S_H_min) ** 2}
    name = min(terms, key=terms.get)
    return terms[name], name


def shaft_load_margin(shaft_bearing, constraints):
    """(2) lambda_shaft of one ShaftBearingResult; nan if there is none."""
    if shaft_bearing is None:
        return math.nan
    return min(shaft_bearing.n_f / constraints.n_f_min, shaft_bearing.n_y / constraints.n_y_min)


@dataclass(frozen=True)
class DesignPoint:
    """One design: a candidate at one face width.

    m_n, N_P, N_G, psi   the pair (psi in deg)
    b                    face width [mm]
    mass                 mass of the pair at b [kg]
    lam, limiting        load margin (1) and the safety factor that sets it
    lam_shaft            shaft load margin (2), nan if the shaft constants were not given
    W_a                  axial force of C1 [N]
    C10_C                C10 needed of bearing C [N], nan if not given
    """
    m_n: float
    N_P: int
    N_G: int
    psi: float
    b: float
    mass: float
    lam: float
    limiting: str
    lam_shaft: float
    W_a: float
    C10_C: float

    @property
    def label(self):
        return f"{self.m_n:g} {self.N_P}/{self.N_G}"


def design_point(search, result, b):
    """DesignPoint of a feasible CandidateResult at the face width b [mm] (b of the result or wider)."""
    from mass import gear_mass                                   # local: keeps the module importable on its own
    g = result.geometry
    lam, limiting = load_margin(result.analysis.at(b), search.constraints)
    sb = result.shaft_bearing
    return DesignPoint(m_n=g.m_n, N_P=g.N_P, N_G=g.N_G, psi=g.psi, b=b,
                       mass=gear_mass(g, b, search.system, search.material),
                       lam=lam, limiting=limiting,
                       lam_shaft=shaft_load_margin(sb, search.constraints),
                       W_a=result.analysis.W_a,
                       C10_C=math.nan if sb is None else sb.C10_required["C"])


def mass_margin_points(search, results):
    """All designs of front 1: every feasible candidate at b = b_own, b_own + b_step, ... up to b_max."""
    c = search.constraints
    points = []
    for r in results:
        if not r.feasible:
            continue
        steps = int(math.floor((c.b_max - r.b) / c.b_step + 1e-9))
        for k in range(steps + 1):
            points.append(design_point(search, r, r.b + k * c.b_step))
    return points


def axial_force_points(search, results):
    """All designs of front 2: every feasible candidate at its own b."""
    return [design_point(search, r, r.b) for r in results if r.feasible]


def pareto_front(points, cost, benefit, tol=1e-9):
    """Non-dominated points when `cost` is to be minimised and `benefit` maximised, lightest cost first.

    Sorted by cost (ties: larger benefit first); a point stays only if its benefit is larger than that of every point
    with a smaller cost, by more than tol. The result therefore has strictly rising cost and strictly rising benefit."""
    front, best = [], -math.inf
    for p in sorted(points, key=lambda p: (cost(p), -benefit(p))):
        if benefit(p) > best + tol:
            front.append(p)
            best = benefit(p)
    return front


def mass_margin_front(points):
    """Front 1: minimum mass, maximum load margin lambda."""
    return pareto_front(points, cost=lambda p: p.mass, benefit=lambda p: p.lam)


def axial_force_front(points):
    """Front 2: minimum mass, minimum axial force W_a (tolerance 1e-6 N)."""
    return pareto_front(points, cost=lambda p: p.mass, benefit=lambda p: -p.W_a, tol=1e-6)


def lightest_with_margin(points, targets):
    """The epsilon-constraint view of front 1: for each target lambda the lightest design with lambda >= target.

    Returns [(target, DesignPoint or None)]; None if no design reaches the target."""
    rows = []
    for target in targets:
        enough = [p for p in points if p.lam >= target - 1e-9]
        rows.append((target, min(enough, key=lambda p: (p.mass, -p.lam)) if enough else None))
    return rows


def dominates(a, b, cost, benefit):
    """True if a is at least as good as b in both objectives and strictly better in one (cost down, benefit up)."""
    return cost(a) <= cost(b) and benefit(a) >= benefit(b) and (cost(a) < cost(b) or benefit(a) > benefit(b))
