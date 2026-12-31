# Helical first-gear optimization

Finds the lightest helical gear pair that can replace the spur first gear of a drag-race transmission, without changing the center distance (112 mm) or making the face wider than the spur pair's (54 mm).

Made by Team Tekgül for the ME323 Design of Machine Elements term project (Gebze Technical University, December 2026). Most of the code was written with Claude; see [Use of AI](#use-of-ai). The equations follow *Shigley's Mechanical Engineering Design*, 10th ed., in SI units; the static bearing check follows ISO 76.

## Result

| | Spur reference | Lightest helical pair |
|---|---|---|
| Normal module | 3.07 mm | 3 mm |
| Teeth (pinion / gear) | 24 / 49 | 21 / 43 |
| Helix angle | 0° | 31.00° |
| Face width | 54 mm | 37 mm |
| Mass (pitch-cylinder model) | 7.882 kg | 5.496 kg (30 % less) |

35 pairs fit the geometry and 24 of them meet every constraint of the search. The full program output is in [`results/main_cikti.txt`](results/main_cikti.txt).

### Known limitations

The selected pair is not ready for manufacture:

- **Pinion fatigue:** the search uses the AGMA hand-calculation formulas. A later finite element analysis (not in this repository) gave the 3 mm 21/43 pinion a fatigue safety factor of 0.80 at 10⁷ cycles, below the limit of 1.00, and the gear 1.08, below its limit of 1.11.
- **Gear tilt:** the axial force tilts the output gear on its needle bearing, which lowers its bending safety. The code does not model this.
- **Output shaft grooves:** the two retaining-ring grooves next to the 1–2 shift hub (S12) have fatigue safety factors of 1.41 and 0.99, below the 1.5 limit. This assumes a groove-root radius of one tenth of the groove width, because the CAD model has sharp corners there. These sections are reported but do not take part in the selection (`kisit = 0` in `mil_kesitleri.csv`), so "feasible" does not cover them.

## Run

Python only, no packages to install. Tested with Python 3.14.

```
python src/main.py
```

To save the output in Windows PowerShell, go through `cmd` so the file stays UTF-8:

```powershell
cmd /c "python src\main.py > results\main_cikti.txt"
```

To try another design, edit the `deger` column of a file in `data/inputs/` and run again. If a derived value (`T_P`, `n_P`, `psi_A`, `S_e`) no longer matches its formula, the program stops and prints the value it expected.

## How it works

1. List every (module, pinion teeth, gear teeth) combination that fits the center distance, the ratio tolerance and the helix-angle range.
2. For each pair, find by bisection the smallest face width that meets the bending, pitting and contact-ratio limits, then round it up to a whole millimeter.
3. Check the shafts (fatigue and yield), the bearings (dynamic and static rating) and the static strength of the tooth root.
4. Rank the feasible pairs by mass, and list the trade-offs of mass against load margin and against axial force.

## Structure

```
src/
  main.py                   runs the search and prints every table
  constants.py              reads and checks the CSV inputs
  geometry.py               pair geometry, contact ratios, geometric screening
  agma_factors.py           AGMA factors: Kv, Ks, KH, YJ, YN, ZN
  load_factors.py           Kv, Ks and KH of one pair as functions of the face width
  stresses.py               tooth loads, stresses, safety factors
  face_width.py             smallest face width, feasibility of each pair
  mass.py                   mass of the pair
  stress_concentration.py   Kf and Kfs at the shaft shoulders
  shaft_bearing.py          shaft safety factors, bearing loads and ratings
  pareto.py                 trade-off lists (Pareto fronts)
data/inputs/                design inputs, limits, shaft sections
data/charts/                Shigley charts and tables as grids
results/main_cikti.txt      output of the current inputs
docs/                       static check of the bearings (Turkish)
```

## Data files

File names, column names and notes in the CSV files are in Turkish.

| File | Contents |
|---|---|
| `inputs/sistem_ve_yuk_sabitleri.csv` | gear train, engine torque and speed, spur reference |
| `inputs/malzeme_ve_agma_sabitleri.csv` | gear material, AGMA factors |
| `inputs/kisitlar_ve_arama_uzayi.csv` | design limits, search range |
| `inputs/mil_ve_rulman_sabitleri.csv` | shaft material and layout, bearing data |
| `inputs/mil_kesitleri.csv` | shaft sections to check |
| `charts/J_prime_sekil_14_7.csv`, `charts/J_carpan_sekil_14_8.csv` | bending geometry factor, Figs. 14-7 and 14-8 |
| `charts/Kt_sekil_A15_9.csv`, `charts/Kts_sekil_A15_8.csv` | shoulder stress concentration, Figs. A-15-9 and A-15-8 |
| `charts/kure_bilya_tablo_11_1.csv` | ball-bearing load factors, Table 11-1 |

Columns of the constant files:

| Column | Meaning |
|---|---|
| `sembol`, `deger`, `birim` | symbol, value, unit |
| `aciklama`, `kaynak` | description, source |
| `tur` | `girdi` input, `turetilen` derived, `referans` spur reference |
| `durum` | `KESIN` final, `TURETILEN` derived, `PASIF` not used with the current switches |

Columns of `mil_kesitleri.csv`:

| Column | Meaning |
|---|---|
| `mil` | shaft: `ara` countershaft, `cikis` output shaft |
| `kesit` | section name |
| `x_cad`, `x` | position in the CAD model, position from the front bearing [mm] |
| `d`, `D`, `r_max` | smaller diameter, larger diameter, largest fillet radius [mm] |
| `tork` | 1 if the section carries the first-gear torque |
| `K_t`, `K_ts` | given stress-concentration factors; empty means read from the charts |
| `kisit` | 0 means reported only, not a constraint |
| `r_kaynak`, `aciklama` | source of the radius, description |

Sources in the notes: `SH` is Shigley, 10th ed.; `INT` is the team's interim report (not in this repository); `Takım kararı` is a team decision; `CAD` is the team's SolidWorks model.

## Use of AI

The team used Claude (Anthropic) in this project:

- **Code:** Claude wrote most of the Python code and its comments under the team's direction.
- **Input values:** two inputs started as Claude's suggestions and were approved by the team: the 2 mm fillet radius at the shaft shoulders where no bearing or CAD dimension sets it (`r_omuz`), and the K factors of the tapered roller bearings (`K_taper_A`, `K_taper_B`), which are derived from SKF data and are not catalog values.
- **This repository:** Claude arranged the folders, edited the notes in the CSV files and wrote this README.

The design limits, the input data and the final gear selection are the team's decisions, and the team is responsible for the results. As a check, the program reproduces the shaft safety factors and bearing ratings of the team's earlier spur-gear calculation; both are printed in `results/main_cikti.txt`.
