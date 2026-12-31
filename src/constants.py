"""constants.py -- constant containers for the C1-M1 helical gear optimisation (ME323 term project).

Nine classes, grouped by variable type:

    System                 geometry and gear-train data (C1-M1 pair, input pair, reference spur design)
    LoadConstants          engine torque / speed and the pinion torque / speed derived from them
    Material               gear material properties
    AGMA                   AGMA (Shigley, SI) factors and constants
    GeometryFactorTables   chart data of the bending geometry factor J (Shigley Figs. 14-7 and 14-8)
    Shafts                 shaft material, fatigue data, shaft layout, shoulder sections and their K_t charts,
                           rotation direction
    Bearings               bearing life, load-life exponents, equivalent-load factors, catalog ratings (C10, C0)
    BallBearingTable       equivalent-load factors of ball bearings (Shigley Table 11-1), read by Bearings
    Constraints           design limits and the search space of the optimisation

Every value is read from the CSV files in data/inputs and data/charts; nothing is typed in by hand.
To change a value, edit the CSV, not this file.

Symbols follow Shigley (SI): lengths in mm, forces in N, torque in N*m, stress in MPa.
Each attribute has the same name as its "sembol" column in the CSV.

Usage:
    from constants import System, LoadConstants, Material, AGMA, Constraints

    system = System()
    load = LoadConstants()
    print(system.C, load.T_P)
    print(system.report())
"""
import csv
import math
from dataclasses import dataclass
from pathlib import Path

from agma_factors import bending_cycle_factor, pitting_cycle_factor
from stress_concentration import KtChart

_DATA = Path(__file__).resolve().parent.parent / "data"
_INPUTS = _DATA / "inputs"      # design inputs, limits, shaft sections: edit these to change the design
_CHARTS = _DATA / "charts"      # Shigley figures and tables as grids
SYSTEM_LOAD_CSV = _INPUTS / "sistem_ve_yuk_sabitleri.csv"
MATERIAL_AGMA_CSV = _INPUTS / "malzeme_ve_agma_sabitleri.csv"
CONSTRAINTS_CSV = _INPUTS / "kisitlar_ve_arama_uzayi.csv"
SHAFT_BEARING_CSV = _INPUTS / "mil_ve_rulman_sabitleri.csv"
J_PRIME_CSV = _CHARTS / "J_prime_sekil_14_7.csv"
J_MULTIPLIER_CSV = _CHARTS / "J_carpan_sekil_14_8.csv"
BALL_BEARING_CSV = _CHARTS / "kure_bilya_tablo_11_1.csv"
SHAFT_SECTIONS_CSV = _INPUTS / "mil_kesitleri.csv"
KT_BENDING_CSV = _CHARTS / "Kt_sekil_A15_9.csv"
KT_TORSION_CSV = _CHARTS / "Kts_sekil_A15_8.csv"


# --------------------------------------------------------------------------- helpers

def _read_rows(path):
    """Read a constants CSV into {symbol: row}. 'utf-8-sig' also accepts files saved by Excel."""
    with open(path, newline="", encoding="utf-8-sig") as f:
        return {row["sembol"]: row for row in csv.DictReader(f)}


def _float(rows, symbol):
    """Value of `symbol` as a float."""
    try:
        return float(rows[symbol]["deger"])
    except KeyError:
        raise KeyError(f"Symbol '{symbol}' is not in the CSV file") from None


def _float_or_nan(rows, symbol):
    """Value of `symbol` as a float, or nan if the cell is empty (status BOS: the value does not exist yet)."""
    try:
        text = rows[symbol]["deger"].strip()
    except KeyError:
        raise KeyError(f"Symbol '{symbol}' is not in the CSV file") from None
    return float(text) if text else math.nan


def _int(rows, symbol):
    """Value of `symbol` as an int; raises if the CSV holds a non-integer number."""
    value = _float(rows, symbol)
    if value != int(value):
        raise ValueError(f"Symbol '{symbol}' must be an integer, got {value}")
    return int(value)


def _float_list(rows, symbol):
    """Value of `symbol` as a tuple of floats; the CSV cell holds the numbers separated by ';'."""
    try:
        return tuple(float(x) for x in rows[symbol]["deger"].split(";"))
    except KeyError:
        raise KeyError(f"Symbol '{symbol}' is not in the CSV file") from None


def _read_grid(path):
    """Read a chart CSV: the first row holds the helix angles [deg] (after a label cell), the first
    column holds the tooth counts. Returns (psi_axis, N_axis, grid) as tuples; grid[i][j] belongs to
    N_axis[i] and psi_axis[j]."""
    with open(path, newline="", encoding="utf-8-sig") as f:
        table = [row for row in csv.reader(f) if row]
    psi_axis = tuple(float(x) for x in table[0][1:])
    N_axis = tuple(float(row[0]) for row in table[1:])
    grid = tuple(tuple(float(x) for x in row[1:]) for row in table[1:])
    if any(len(row) != len(psi_axis) for row in grid):
        raise ValueError(f"{Path(path).name}: every row must have {len(psi_axis)} values")
    if list(psi_axis) != sorted(set(psi_axis)) or list(N_axis) != sorted(set(N_axis)):
        raise ValueError(f"{Path(path).name}: helix angles and tooth counts must increase")
    return psi_axis, N_axis, grid


class _Reportable:
    """Shared printing for the classes below (not meant to be used directly)."""

    _computed = {}      # {symbol: (unit, description)} for attributes calculated in code, not read from the CSV

    def _symbols(self):
        return [name for name in vars(self) if not name.startswith("_")]

    def __repr__(self):
        items = ", ".join(f"{name}={getattr(self, name)!r}" for name in self._symbols())
        return f"{type(self).__name__}({items})"

    def report(self):
        """Table of symbol, value, unit, status (KESIN = final, GECICI = provisional, TURETILEN = derived in the CSV,
        HESAPLANAN = calculated in code)."""
        lines = [f"{type(self).__name__}", f"{'symbol':<14}{'value':>16}  {'unit':<10}{'status':<12}description"]
        for name in self._symbols():
            row = self._rows.get(name)
            if row is None:
                unit, description = self._computed[name]
                row = {"birim": unit, "durum": "HESAPLANAN", "aciklama": description}
            value = getattr(self, name)
            text = ";".join(f"{v:g}" for v in value) if isinstance(value, tuple) else f"{value:.10g}"
            lines.append(f"{name:<14}{text:>16}  {row['birim']:<10}{row['durum']:<12}{row['aciklama']}")
        return "\n".join(lines)


# --------------------------------------------------------------------------- classes

class System(_Reportable):
    """Geometry and gear-train data. Source: sistem_ve_yuk_sabitleri.csv."""

    def __init__(self, csv_path=SYSTEM_LOAD_CSV):
        self._rows = rows = _read_rows(csv_path)

        # C1-M1 pair (the pair being optimised)
        self.C = _float(rows, "C")                      # center distance [mm]
        self.m_G_tot = _float(rows, "m_G_tot")          # target overall 1st-gear ratio (N_B/N_A)(N_G/N_P) [-]
        self.m_G_tot_tol = _float(rows, "m_G_tot_tol")  # allowed relative deviation of the ratio [-]
        self.phi_n = _float(rows, "phi_n")              # normal pressure angle [deg]
        self.x = _float(rows, "x")                      # profile shift coefficient [-]

        # Input pair (fixed, already designed)
        self.N_A = _int(rows, "N_A")                    # input-shaft gear tooth count [-]
        self.N_B = _int(rows, "N_B")                    # countershaft driving gear tooth count [-]
        self.m_n_A = _float(rows, "m_n_A")              # input-pair normal module [mm]
        self.b_A = _float(rows, "b_A")                  # input-pair face width [mm] (info only)
        self.psi_A = _float(rows, "psi_A")              # input-pair helix angle [deg] (derived)

        # Reference spur design (Design 2), used only for checks and comparison
        self.m_ref = _float(rows, "m_ref")              # module [mm]
        self.N_P_ref = _int(rows, "N_P_ref")            # pinion tooth count [-]
        self.N_G_ref = _int(rows, "N_G_ref")            # gear tooth count [-]
        self.b_ref = _float(rows, "b_ref")              # face width [mm]
        self.Y_J_P_ref = _float(rows, "Y_J_P_ref")      # pinion bending geometry factor [-]
        self.Y_J_G_ref = _float(rows, "Y_J_G_ref")      # gear bending geometry factor [-]

        # Gear M1 body, used only for the mass (see mass.py)
        self.d_M1_bore = _float(rows, "d_M1_bore")      # inner bore of M1 (needle bearing) [mm]
        self.d_M1_hub = _float(rows, "d_M1_hub")        # outer diameter of the M1 hub [mm]
        self.b_M1_hub_min = _float(rows, "b_M1_hub_min")  # the M1 hub is never narrower than this [mm]


class LoadConstants(_Reportable):
    """Engine and pinion load data. Source: sistem_ve_yuk_sabitleri.csv."""

    def __init__(self, csv_path=SYSTEM_LOAD_CSV):
        self._rows = rows = _read_rows(csv_path)

        self.T_e = _float(rows, "T_e")                  # engine peak torque [N*m]
        self.n_e = _float(rows, "n_e")                  # engine speed at launch [rev/min]
        self.T_P = _float(rows, "T_P")                  # design torque on pinion C1 = T_e*N_B/N_A [N*m] (derived)
        self.n_P = _float(rows, "n_P")                  # pinion C1 speed = n_e*N_A/N_B [rev/min] (derived)


class Material(_Reportable):
    """Gear material properties (AISI 9310, carburised). Source: malzeme_ve_agma_sabitleri.csv."""

    def __init__(self, csv_path=MATERIAL_AGMA_CSV):
        self._rows = rows = _read_rows(csv_path)

        self.S_t = _float(rows, "S_t")                  # allowable bending stress number [MPa]
        self.S_c = _float(rows, "S_c")                  # allowable contact stress number [MPa]
        self.E = _float(rows, "E")                      # modulus of elasticity [MPa]
        self.nu = _float(rows, "nu")                    # Poisson's ratio [-]
        self.rho = _float(rows, "rho")                  # density [kg/m^3]


class AGMA(_Reportable):
    """AGMA factors and constants (Shigley notation). Source: malzeme_ve_agma_sabitleri.csv.

    Y_N and Z_N are not in the CSV: they are calculated from the design life N_L
    (see agma_factors.py). Change N_L in the CSV and they follow; at N_L = 10^7 both are exactly 1.
    """

    _computed = {
        "Y_N": ("-", "Eğilme çevrim faktörü: N_L'den hesaplanır (Shigley Şek. 14-14, sementasyonlu çelik)"),
        "Z_N": ("-", "Pitting çevrim faktörü: N_L'den hesaplanır (Shigley Şek. 14-15)"),
    }

    def __init__(self, csv_path=MATERIAL_AGMA_CSV):
        self._rows = rows = _read_rows(csv_path)

        # Load and life
        self.K_o = _float(rows, "K_o")                  # overload factor [-]
        self.Q_v = _int(rows, "Q_v")                    # quality number, used in the dynamic factor K_v [-]
        self.N_L = _int(rows, "N_L")                    # design life, load cycles [cycles]

        # Stress-cycle factors, calculated at N_L. For the gear Shigley uses N_L / m_G: see cycle_factors().
        self.Y_N = bending_cycle_factor(self.N_L)       # bending [-]
        self.Z_N = pitting_cycle_factor(self.N_L)       # pitting [-]

        # Reliability, temperature, surface, hardness, rim
        self.Y_Z = _float(rows, "Y_Z")                  # reliability factor (99 %) [-]
        self.Y_theta = _float(rows, "Y_theta")          # temperature factor [-]
        self.Z_R = _float(rows, "Z_R")                  # surface-condition factor [-]
        self.Z_W = _float(rows, "Z_W")                  # hardness-ratio factor [-]
        self.K_B = _float(rows, "K_B")                  # rim-thickness factor [-]

        # Load-distribution factor K_H
        self.C_mc = _float(rows, "C_mc")                # lead correction (uncrowned teeth) [-]
        self.C_pm = _float(rows, "C_pm")                # pinion proportion modifier [-]
        self.C_e = _float(rows, "C_e")                  # mesh alignment correction [-]
        self.C_ma_A = _float(rows, "C_ma_A")            # C_ma = A + B*F + C*F^2, F in inch [-]
        self.C_ma_B = _float(rows, "C_ma_B")            # B [1/in]
        self.C_ma_C = _float(rows, "C_ma_C")            # C [1/in^2]

        # Size factor switch and elastic coefficient
        self.K_s_sanal = _int(rows, "K_s_sanal")        # K_s tooth count: 0 = real N, 1 = virtual N' [-]
        self.Z_E = _float(rows, "Z_E")                  # elastic coefficient, steel on steel [sqrt(MPa)]

        # Bending geometry factor Y_J: switches (the chart data is in GeometryFactorTables)
        self.J_uzat = _int(rows, "J_uzat")              # 1 = extend J' below 20 teeth, 0 = no J there [-]
        self.J_olcek = _float(rows, "J_olcek")          # scale on Y_J for sensitivity checks [-]
        self.J_carpan_es = _int(rows, "J_carpan_es")    # Fig. 14-8 multiplier read at: 1 = mating gear's N, 0 = own N [-]

    def cycle_factors(self, N, zone="lower"):
        """(Y_N, Z_N) for N load cycles of one gear, e.g. the gear: agma.cycle_factors(agma.N_L / m_G)."""
        return bending_cycle_factor(N, zone), pitting_cycle_factor(N, zone)


class GeometryFactorTables:
    """Chart data of the bending geometry factor J for helical gears (phi_n = 20 deg, full-fillet tip).

    Source: J_prime_sekil_14_7.csv and J_carpan_sekil_14_8.csv, which hold the curves of Shigley
    Figs. 14-7 and 14-8 as grids (digitised from the figures, reading accuracy about +-0.001).
    They are tables of the CHART, not of the candidates: any helix angle and
    tooth count in range is interpolated by agma_factors.bending_geometry_factor().

        J_prime : Fig. 14-7, J' of the gear whose factor is wanted, mated with a 75-tooth gear
        J_mult  : Fig. 14-8, multiplier for a mating gear other than 75 teeth (= 1 at 75 teeth)

    Each grid is indexed as grid[i][j] with N[i] teeth and helix angle psi[j] in degrees.
    """

    def __init__(self, prime_csv=J_PRIME_CSV, multiplier_csv=J_MULTIPLIER_CSV):
        self.psi_J_prime, self.N_J_prime, self.J_prime = _read_grid(prime_csv)
        self.psi_J_mult, self.N_J_mult, self.J_mult = _read_grid(multiplier_csv)

    def report(self):
        def line(name, psi, N):
            return (f"{name:<8} N = {N[0]:g}..{N[-1]:g} ({len(N)} rows), "
                    f"psi = {psi[0]:g}..{psi[-1]:g} deg ({len(psi)} columns)")
        return "\n".join(["GeometryFactorTables",
                          line("J_prime", self.psi_J_prime, self.N_J_prime),
                          line("J_mult", self.psi_J_mult, self.N_J_mult)])

    def __repr__(self):
        return f"GeometryFactorTables(J_prime {len(self.N_J_prime)}x{len(self.psi_J_prime)}, " \
               f"J_mult {len(self.N_J_mult)}x{len(self.psi_J_mult)})"


@dataclass(frozen=True)
class ShaftSection:
    """One row of mil_kesitleri.csv.

    shaft    "cs" (countershaft, "ara") or "os" (output shaft, "cikis")
    name     label of the section
    x        distance from the front bearing [mm], or "x_M1", "x_C1-b/2", "x_C1+b/2" (the faces of C1)
    d        smaller diameter at the section [mm]
    D        larger diameter [mm]; None = no shoulder; "C1kok" = root diameter of the candidate's C1
    torque   True if the section carries the first-gear torque
    r_max    largest fillet radius of this shoulder [mm]; None = use Shafts.r_omuz
    K_t, K_ts    given concentration factors (ring grooves, chart limits); None = Figs. A-15-9 / A-15-8 at (D/d, r/d).
                 With K_t given, r_max is the notch radius itself.
    constraint   False = the section is only reported (column kisit = 0); it does not take part in n_f, n_y
    """
    shaft: str
    name: str
    x: object
    d: float
    D: object
    torque: bool
    r_max: object
    K_t: object = None
    K_ts: object = None
    constraint: bool = True


def _read_sections(path):
    with open(path, newline="", encoding="utf-8-sig") as f:
        rows = list(csv.DictReader(f))
    shafts = {"ara": "cs", "cikis": "os"}
    sections = []
    for row in rows:
        x = row["x"].strip()
        D = row["D"].strip()
        if row["tork"].strip() not in ("0", "1"):
            raise ValueError(f"{Path(path).name}: tork must be 0 or 1 ({row['kesit']})")
        K_t, K_ts, kisit = ((row.get(column) or "").strip() for column in ("K_t", "K_ts", "kisit"))
        if bool(K_t) != bool(K_ts):
            raise ValueError(f"{Path(path).name}: give both K_t and K_ts or neither ({row['kesit']})")
        if kisit not in ("", "0", "1"):
            raise ValueError(f"{Path(path).name}: kisit must be empty, 0 or 1 ({row['kesit']})")
        sections.append(ShaftSection(shaft=shafts[row["mil"].strip()], name=row["kesit"].strip(),
                                     x=x if x in ("x_M1", "x_C1-b/2", "x_C1+b/2") else float(x), d=float(row["d"]),
                                     D=None if not D else D if D == "C1kok" else float(D),
                                     torque=row["tork"].strip() == "1",
                                     r_max=float(row["r_max"]) if row["r_max"].strip() else None,
                                     K_t=float(K_t) if K_t else None, K_ts=float(K_ts) if K_ts else None,
                                     constraint=kisit != "0"))
    if {s.shaft for s in sections} != {"cs", "os"}:
        raise ValueError(f"{Path(path).name}: both shafts need at least one section")
    return tuple(sections)


class Shafts(_Reportable):
    """Shaft data of the countershaft (cs, carries C1 and z_B) and the output shaft (os, carries M1).

    Source: mil_ve_rulman_sabitleri.csv. Both shafts are AISI 9310 (core values). x is measured from the front
    bearing (B on the countershaft, D on the output shaft).

    sections (mil_kesitleri.csv) lists the sections of the constraint model: every shoulder of the CAD shafts plus
    the M1 seat. K_f and K_fs of a shoulder are computed from the charts kt_bending / kt_torsion with the fillet
    radius min(r_max of the row, or r_omuz if empty; shoulder height), unless the row gives K_t and K_ts. A row
    with kisit = 0 is reported but is no constraint. The CSV values K_f and K_fs serve only the
    interim-report comparison.
    """

    def __init__(self, csv_path=SHAFT_BEARING_CSV, sections_csv=SHAFT_SECTIONS_CSV,
                 kt_bending_csv=KT_BENDING_CSV, kt_torsion_csv=KT_TORSION_CSV):
        self._rows = rows = _read_rows(csv_path)

        # Material and fatigue
        self.S_ut = _float(rows, "S_ut")                # ultimate tensile strength [MPa]
        self.S_y = _float(rows, "S_y")                  # yield strength [MPa]
        self.S_e_prime = _float(rows, "S_e_prime")      # rotating-beam endurance limit [MPa]
        self.k_a = _float(rows, "k_a")                  # Marin surface factor [-]
        self.k_b = _float(rows, "k_b")                  # Marin size factor [-]
        self.k_c = _float(rows, "k_c")                  # Marin load factor [-]
        self.k_d = _float(rows, "k_d")                  # Marin temperature factor [-]
        self.k_e = _float(rows, "k_e")                  # Marin reliability factor [-]
        self.S_e = _float(rows, "S_e")                  # corrected endurance limit [MPa] (derived, checked in check_derived_values)
        self.K_f = _float(rows, "K_f")                  # interim-report K_f, comparison line only [-]
        self.K_fs = _float(rows, "K_fs")                # interim-report K_fs, comparison line only [-]
        self.r_omuz = _float(rows, "r_omuz")            # largest shoulder fillet radius [mm]

        # Shoulder sections and the charts of Figs. A-15-9 (bending) and A-15-8 (torsion)
        self.sections = _read_sections(sections_csv)
        self.kt_bending = KtChart(kt_bending_csv)
        self.kt_torsion = KtChart(kt_torsion_csv)

        # Layout
        self.L_cs = _float(rows, "L_cs")                # countershaft bearing span B-A [mm]
        self.x_zB = _float(rows, "x_zB")                # z_B gear position from bearing B [mm]
        self.x_C1 = _float(rows, "x_C1")                # C1 position from bearing B [mm]
        self.d_cs = _float(rows, "d_cs")                # countershaft gear-seat diameter [mm]
        self.L_os = _float(rows, "L_os")                # output-shaft bearing span D-C [mm]
        self.x_M1 = _float(rows, "x_M1")                # M1 position from bearing D [mm]
        self.d_os = _float(rows, "d_os")                # output-shaft gear-seat diameter [mm]

        # Rotation direction
        self.rot_dir = _int(rows, "rot_dir")            # +1 or -1 [-]
        if self.rot_dir not in (1, -1):
            raise ValueError(f"rot_dir must be 1 or -1, got {self.rot_dir}")
        self.rot_both = _int(rows, "rot_both")          # 1 = worst of both directions [-]

    def _symbols(self):
        return [name for name in super()._symbols() if name not in ("sections", "kt_bending", "kt_torsion")]


class BallBearingTable:
    """Equivalent-load factors of a deep-groove ball bearing: Shigley Table 11-1 (10th ed., SI), as a table of the book.

    Source: kure_bilya_tablo_11_1.csv. Row k holds, for the ratio Fa_C0[k] = F_a / C0 (C0 = basic static load rating),
    the limit e[k] and the factors X1, Y1 (used when F_a / (V F_r) <= e) and X2, Y2 (used when it is larger).
    The ratio axis increases. The book says to use the first row when F_a / C0 is below 0.014; above the last row
    (0.56) the table says nothing, see shaft_bearing.ball_bearing_factors().
    """

    def __init__(self, csv_path=BALL_BEARING_CSV):
        with open(csv_path, newline="", encoding="utf-8-sig") as f:
            rows = list(csv.DictReader(f))
        if len(rows) < 2:
            raise ValueError(f"{Path(csv_path).name}: at least two rows are needed")
        self.Fa_C0 = tuple(float(r["Fa_C0"]) for r in rows)
        self.e = tuple(float(r["e"]) for r in rows)
        self.X1 = tuple(float(r["X1"]) for r in rows)
        self.Y1 = tuple(float(r["Y1"]) for r in rows)
        self.X2 = tuple(float(r["X2"]) for r in rows)
        self.Y2 = tuple(float(r["Y2"]) for r in rows)
        if list(self.Fa_C0) != sorted(set(self.Fa_C0)):
            raise ValueError(f"{Path(csv_path).name}: Fa_C0 must increase")

    def report(self):
        return (f"BallBearingTable (Shigley Table 11-1): {len(self.Fa_C0)} rows, "
                f"Fa/C0 = {self.Fa_C0[0]:g}..{self.Fa_C0[-1]:g}, e = {self.e[0]:g}..{self.e[-1]:g}, "
                f"Y2 = {self.Y2[0]:g}..{self.Y2[-1]:g}")

    def __repr__(self):
        return f"BallBearingTable({len(self.Fa_C0)} rows, Fa/C0 = {self.Fa_C0[0]:g}..{self.Fa_C0[-1]:g})"


class Bearings(_Reportable):
    """Bearings A (30308, countershaft rear), B (30307, countershaft front), C (6310, output rear) and
    D (needle pilot, output front). Source: mil_ve_rulman_sabitleri.csv (and kure_bilya_tablo_11_1.csv).

    The catalog ratings C_A..C_D (dynamic) and C0_A..C0_D (static) are in the CSV; a rating left empty there
    (status BOS) is nan until it is chosen. Bearing C takes its equivalent load from Table 11-1 (ball_table) when
    Y_C_tablo = 1, which needs C0_C; with Y_C_tablo = 0 it uses the provisional X_C and Y_C. The static check uses
    P0 = max(F_r, X0 F_r + Y0 F_a) with X0_taper, Y0_A, Y0_B, X0_C, Y0_C and the limits Constraints.s0_min_A..s0_min_D.
    """

    def __init__(self, csv_path=SHAFT_BEARING_CSV, table_csv=BALL_BEARING_CSV):
        self._rows = rows = _read_rows(csv_path)

        self.L_D = _float(rows, "L_D")                  # design life [rev]
        self.L_R = _float(rows, "L_R")                  # catalog rating life [rev]
        self.a_roller = _float(rows, "a_roller")        # load-life exponent, roller bearings [-]
        self.a_ball = _float(rows, "a_ball")            # load-life exponent, ball bearings [-]
        self.K_taper_A = _float(rows, "K_taper_A")      # K factor of the tapered roller bearing A (30308) [-]
        self.K_taper_B = _float(rows, "K_taper_B")      # K factor of the tapered roller bearing B (30307) [-]
        self.X_C = _float(rows, "X_C")                  # radial-load factor of bearing C [-] (GECICI, used if Y_C_tablo = 0)
        self.Y_C = _float(rows, "Y_C")                  # axial-load factor of bearing C [-] (GECICI, used if Y_C_tablo = 0)
        self.V_C = _float(rows, "V_C")                  # rotation factor of bearing C: 1 inner ring rotates, 1.2 outer ring [-]
        self.Y_C_tablo = _int(rows, "Y_C_tablo")        # 1 = bearing C factors from Table 11-1, 0 = X_C and Y_C [-]
        self.C_A = _float_or_nan(rows, "C_A")           # catalog dynamic rating C10 of A [N], nan = not chosen yet
        self.C_B = _float_or_nan(rows, "C_B")           # ... of B [N]
        self.C_C = _float_or_nan(rows, "C_C")           # ... of C [N]
        self.C_D = _float_or_nan(rows, "C_D")           # ... of D [N]
        self.C0_A = _float_or_nan(rows, "C0_A")         # catalog static rating C0 of A [N], nan = not chosen yet
        self.C0_B = _float_or_nan(rows, "C0_B")         # ... of B [N]
        self.C0_C = _float_or_nan(rows, "C0_C")         # ... of C [N]
        self.C0_D = _float_or_nan(rows, "C0_D")         # ... of D [N]
        self.ball_table = BallBearingTable(table_csv)   # Shigley Table 11-1

        # Static equivalent load P0 = max(F_r, X0 F_r + Y0 F_a) (ISO 76), used with the static ratings C0_A..C0_D
        self.X0_taper = _float(rows, "X0_taper")        # radial factor of the tapered roller bearings A and B [-] (GECICI)
        self.Y0_A = _float(rows, "Y0_A")                # axial factor of A (30308) [-]
        self.Y0_B = _float(rows, "Y0_B")                # axial factor of B (30307) [-]
        self.X0_C = _float(rows, "X0_C")                # radial factor of the ball bearing C [-] (GECICI)
        self.Y0_C = _float(rows, "Y0_C")                # axial factor of the ball bearing C [-] (GECICI)

        if self.Y_C_tablo not in (0, 1):
            raise ValueError(f"Y_C_tablo must be 0 or 1, got {self.Y_C_tablo}")
        if self.Y_C_tablo == 1 and not self.C0_C > 0:
            raise ValueError("Y_C_tablo = 1 needs the static rating C0_C of bearing C in mil_ve_rulman_sabitleri.csv "
                             "(or set Y_C_tablo = 0 to use X_C and Y_C)")
        if not self.V_C > 0:
            raise ValueError(f"V_C must be positive, got {self.V_C}")

    def _symbols(self):
        return [name for name in super()._symbols() if name != "ball_table"]     # the table is not one CSV symbol


class Constraints(_Reportable):
    """Design limits and optimisation search space. Source: kisitlar_ve_arama_uzayi.csv."""

    def __init__(self, csv_path=CONSTRAINTS_CSV):
        self._rows = rows = _read_rows(csv_path)

        # Strength and contact limits
        self.S_F_P_min = _float(rows, "S_F_P_min")      # pinion bending safety factor, lower limit [-]
        self.S_F_G_min = _float(rows, "S_F_G_min")      # gear bending safety factor, lower limit [-]
        self.S_H_min = _float(rows, "S_H_min")          # contact (pitting) safety factor, lower limit, P and G [-]
        self.n_s_min = _float(rows, "n_s_min")          # tooth-root static factor S_y / sigma at T_P, lower limit [-]
        self.m_F_min = _float(rows, "m_F_min")          # face contact ratio, lower limit: m_F >= m_F_min [-]
        self.m_tot_min = _float(rows, "m_tot_min")      # total contact ratio m_c + m_F must exceed this [-]
        self.n_y_min = _float(rows, "n_y_min")          # shaft yield safety factor, lower limit [-]
        self.n_f_min = _float(rows, "n_f_min")          # shaft fatigue safety factor, lower limit [-]
        self.s0_min_A = _float(rows, "s0_min_A")        # static safety factor s0 = C0 / P0 of bearing A, lower limit [-]
        self.s0_min_B = _float(rows, "s0_min_B")        # ... of bearing B [-]
        self.s0_min_C = _float(rows, "s0_min_C")        # ... of bearing C [-]
        self.s0_min_D = _float_or_nan(rows, "s0_min_D")  # ... of bearing D [-], nan = not decided (D has no C0 yet)

        # Geometric limits
        self.psi_min = _float(rows, "psi_min")          # helix angle, lower limit [deg]
        self.psi_max = _float(rows, "psi_max")          # helix angle, upper limit [deg]
        self.b_max = _float(rows, "b_max")              # face width, upper limit [mm]
        self.b_step = _float(rows, "b_step")            # the face width is rounded up to a multiple of this [mm]
        self.N_v_min = _float(rows, "N_v_min")          # pinion virtual tooth count N'_P, lower limit [-]

        # Search space
        self.m_n_list = _float_list(rows, "m_n_list")   # standard normal modules to try [mm]
        self.N_P_min = _int(rows, "N_P_min")            # pinion tooth count scanned from [-]
        self.N_P_max = _int(rows, "N_P_max")            # pinion tooth count scanned up to [-]
        self.N_G_min = _int(rows, "N_G_min")            # gear tooth count scanned from [-]
        self.N_G_max = _int(rows, "N_G_max")            # gear tooth count scanned up to [-]


# --------------------------------------------------------------------------- consistency check

def check_derived_values(system, load, shafts=None, rel_tol=1e-9, S_e_rel_tol=1e-3):
    """Raise ValueError if a derived CSV value (T_P, n_P, psi_A, and S_e if `shafts` is given) no longer matches its formula.

    Call this after changing T_e, n_e, N_A, N_B, m_n_A or C in the CSV (or the Marin factors of the shafts),
    so a stale derived value cannot slip into the optimisation. The interim report rounds S_e to three
    digits (294 MPa), so S_e is compared with the tolerance S_e_rel_tol, not rel_tol.
    """
    expected = {
        "T_P": (load.T_P, load.T_e * system.N_B / system.N_A, rel_tol),
        "n_P": (load.n_P, load.n_e * system.N_A / system.N_B, rel_tol),
        "psi_A": (system.psi_A, math.degrees(
            math.acos(system.m_n_A * (system.N_A + system.N_B) / (2 * system.C))), rel_tol),
    }
    if shafts is not None:
        expected["S_e"] = (shafts.S_e, shafts.k_a * shafts.k_b * shafts.k_c * shafts.k_d * shafts.k_e * shafts.S_e_prime,
                           S_e_rel_tol)
    stale = [f"{name}: CSV {csv_value!r}, formula {formula_value!r}"
             for name, (csv_value, formula_value, tol) in expected.items()
             if not math.isclose(csv_value, formula_value, rel_tol=tol)]
    if stale:
        raise ValueError("Derived values are out of date, update the CSV:\n  " + "\n  ".join(stale))
