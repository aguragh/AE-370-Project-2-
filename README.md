# Maneuver-Induced Vibration and Bending Stress in a Tapered Spacecraft Boom

**AE 370 · Group Project 2 · Fall 2026**  
Evan Lewis · Agastya Raghavan · Chris Stukel

[Read the report (Sections 1–4)](report/AE370_Project_2.pdf) · [LaTeX source](report/main.tex) · [Design summary](data/design_summary.csv) · [Full sweep](data/sweep.csv)

How quickly can a spacecraft translate 2 mm while keeping the residual tip
excursion of a two-meter instrument boom below 0.20 mm? We compare 25 equal-mass
thickness profiles and 301 move durations, then refine threshold crossings
and low-vibration candidates. The model uses an undamped Euler–Bernoulli
cantilever, prescribed base translation and negligible tip inertia. Cubic
Hermite elements discretize space; an implicit trapezoidal update advances time.

![Residual vibration versus maneuver duration and timing intervals](figures/quiet.png)

In this model, reducing the tip-to-root thickness ratio from 1.00 to 0.40
shortened the first resolved acceptable move from about 0.666 s to 0.422 s.
All 5,350 sampled moves meeting the vibration limit still had more than
10% peak-stress underprediction under the quasi-static approximation.
The thresholds are study criteria, not hardware specifications.

## Quick start

Extract or clone the repository and open a terminal in the folder containing
this README. Use Python 3.12 and a fresh virtual environment. On Windows,
use `py` in place of `python` if needed. No compiler is required.

```bash
python -m pip install -r requirements.txt
python summarize_checks.py
python summarize_results.py
python verification_figures.py
python results_figures.py
```

These commands use the included data. They regenerate the nine plotted
figures as PDF and PNG without rerunning the simulations. Figures 1–2 are
drawn directly in LaTeX. To check a small set of actual solves, run
`python verification.py --quick`. The tapered spatial orders should be
about 3.97 (displacement) and 1.98 (curvature); the free-mode time order is 2.00.

## Repository guide

| Purpose | Files |
|---|---|
| Physical inputs, assembly and time update | `params.py`, `beam.py`, `integrator.py`, `simulate.py` |
| Independent references and verification | `reference.py`, `verification.py`, `grid_checks.py`, `peak_check.py` |
| Sweep, refinement and sensitivity | `sweep_solver.py`, `results.py`, `refine.py`, `results_checks.py`, `timing_checks.py`, `paired_checks.py` |
| Optional compiled time loop | `fast.c` |
| Summaries and plotting | `summarize_checks.py`, `summarize_results.py`, `design_summary.py`, `plot_data.py`, `verification_figures.py`, `results_figures.py` |
| Numerical outputs | [data/](data/) — verification, sweep and refinement records |
| Plots | [figures/](figures/) — vector PDFs and PNG previews |
| Technical report | [report/](report/) — current 23-page PDF and editable source |

## Reproduce from scratch

Run from the repository root in the order below. Use a separate copy if you
want to preserve the original outputs: the scripts overwrite their own files.
Do not enable Python's `-O` option because the verification uses assertions.
Tested with Python 3.12.16, NumPy 2.3.5, SciPy 1.17.0 and Matplotlib 3.10.8.

### 1. Verify the implementation

```bash
python verification.py
python peak_check.py
python summarize_checks.py
python verification_figures.py
```

This sequence tests the spatial fields, time convergence, work balance,
competing stress peaks and 14 representative grid cases. The sweep checks
its solver against the base cases in `data/grid.csv`.

### 2. Choose the sweep implementation

The default is Python. To reproduce the faster runs used in Section 4,
optionally compile the supplied C loop before running the next commands.
On Linux or Windows Subsystem for Linux with GCC:

```bash
gcc -O3 -fPIC -shared fast.c -o fast.so
export OPENBLAS_NUM_THREADS=1
```

On macOS use `clang -O3 -dynamiclib fast.c -o fast.so`. On native Windows,
use Python without compiling. The sweep uses `fast.so` automatically when
present; remove it to return to Python. Rebuild after editing the C source.
Do not enable fast-math. The compiled file is platform-specific and is
excluded from version control. Seven workers are used by default.
The original accelerated run took about 51 s for the main sweep and 23 s
for the first refinement pass, excluding subsequent checks. The portable
Python path takes longer.

### 3. Run the parameter study

```bash
python results.py
python refine.py
python results_checks.py
python timing_checks.py
python paired_checks.py
python design_summary.py
python summarize_results.py
python results_figures.py
```

The solver comparison checks all 14 verification inputs before the sweep.
Small numerical differences may change the last digits of narrow brackets
or which of two nearly equal peaks is reported first. Avoid mixing outputs
from different parameter sets. The tables in the report are typeset manually.

### 4. Build the report

Run twice from the repository root with a LaTeX installation including TikZ:

```bash
pdflatex -output-directory=report report/main.tex
pdflatex -output-directory=report report/main.tex
```

The build produces `report/main.pdf`. The tracked snapshot is
`report/AE370_Project_2.pdf`. For Overleaf, copy `report/main.tex` to the
Overleaf project root alongside the `figures/` folder.

## One simulation

```python
from simulate import run

case = run(n=24, r=0.4, duration=1.2, resolution=4096)
print(case["R"], case["S"])  # approximately 0.03101 and 0.09013 MPa
```

Duration is normalized by the uniform fundamental period. Resolution is
the number of steps per period of the selected design. With `history=True`
the return is `(metrics, times, states, M, K, g)`. Each state contains
free-node displacement/slope pairs followed by their rates.

## Data guide

| File in data/ | Contents |
|---|---|
| spectrum.csv, pulse.csv | Frequency limits and modal errors at the stop |
| spatial.csv, profile.csv | Static errors and the four-element field |
| temporal.csv, energy.csv | Free-mode state error, energy and accumulated work |
| verification_metrics.json | Observed rates, rest, energy drift and work checks |
| grid.csv, peak_check.csv | Resolution trials and independent competing-peak checks |
| solver_comparison.csv | Differences between the sweep and verification solvers |
| sweep.csv | 7,525 primary cases |
| crossings.csv, minima.csv | Crossing endpoints and candidate minima, including search endpoints |
| sensitivity.csv | 241 inputs on four grids plus 40 extended windows |
| boundaries.csv, margins.csv | Base and fine brackets, then expanded endpoints checked on all grids |
| timing.csv, paired_checks.csv | Duration perturbations and repeated close or unfavorable comparisons |
| design_summary.csv | One row per taper with onset brackets, widths and selected minima |

Times are seconds except `offset_ms` (milliseconds). Lengths are meters
except `best_nm` (nanometers). The dimensionless ratio `r` is tip/root
thickness; `u` is move duration divided by the uniform period. The counts
`n`, `P`, `nm` and `no` denote elements, steps per design period, move steps
and observation steps, respectively. The field `R` is the peak free tip
excursion divided by 2 mm. Stresses `S`, `S_move`, `S_free` and `S_qs`
are MPa. The signed discrepancy is `e_qs = 1 - S_qs/S`.

In grid.csv, dR and de are absolute changes and dS is an absolute fractional
change. In sensitivity.csv the changes retain their signs. The design summary
reports the first quiet interval through the upper search limit, with width
measured from the passing bracket endpoint. The selected minima are numerical
candidates within the investigated range, not global guarantees.
