# Maneuver-Induced Vibration and Bending Stress in a Tapered Spacecraft Boom

**AE 370 — Aerospace Numerical Methods**  
**Group Project 2 — Fall 2026**  
University of Illinois Urbana-Champaign

**Authors:** Evan Lewis · Agastya Raghavan · Chris Stukel · Adam Essa

[Design Summary](data/design_summary.csv) | [Full Parameter Sweep](data/sweep.csv) | [Simulation Data](data/) | [Figures](figures/)

## Project Overview

This project investigates the influence of spacecraft maneuver duration
and structural taper on the dynamic response of a flexible spacecraft
boom. The primary objective is to determine how quickly a spacecraft
can translate 2 mm while maintaining residual tip displacement below
0.20 mm and evaluating the associated bending stresses.

The boom is modeled as an undamped Euler–Bernoulli cantilever subjected
to prescribed base translation. A linear thickness distribution allows
the structural geometry to vary while maintaining constant total mass.

The governing initial-boundary value problem (IBVP) is discretized in
space using cubic Hermite finite elements and integrated in time using
the implicit trapezoidal method.

## Research Questions

1. How does maneuver duration influence residual tip vibration, and
   which maneuver durations satisfy the prescribed displacement limit?

2. How does redistributing material along the boom through structural
   taper affect residual vibration and peak bending stress while
   maintaining constant mass?

3. Under what conditions does a quasi-static approximation underestimate
   the dynamic peak bending stress by more than 10%?

## Numerical Methods

The numerical implementation consists of:

- Euler–Bernoulli beam theory with spatially varying structural properties.
- Cubic Hermite finite elements for spatial discretization.
- Consistent mass and stiffness matrix assembly.
- Implicit trapezoidal time integration.
- Spatial and temporal convergence studies.
- Independent analytical and numerical verification.
- Parameter sweeps and threshold refinement.
- Numerical sensitivity analysis.

The primary parameter study evaluates 25 equal-mass thickness profiles
and 301 maneuver durations, resulting in 7,525 primary simulations
before additional refinement and sensitivity studies.

## Key Results

![Residual vibration versus maneuver duration and timing intervals](figures/quiet.png)

Reducing the tip-to-root thickness ratio from 1.00 to 0.40 shortened
the first resolved acceptable maneuver duration from approximately
0.666 s to 0.422 s.

All 5,350 sampled maneuvers satisfying the residual vibration limit
exhibited more than 10% peak-stress underprediction under the
quasi-static approximation.

These results demonstrate that satisfying a residual vibration
constraint does not necessarily justify neglecting structural dynamics
when evaluating peak bending stress.

The displacement and stress thresholds represent study criteria
rather than spacecraft hardware specifications.

## Software Requirements

The implementation uses Python and the following scientific computing
packages:

- NumPy
- SciPy
- Matplotlib

The numerical implementation was tested using the following environment:

| Software | Version |
|---|---|
| Python | 3.12.16 |
| NumPy | 2.3.5 |
| SciPy | 1.17.0 |
| Matplotlib | 3.10.8 |

All required Python packages are listed in `requirements.txt`.
No external compiler is required.

## Quick Start

Download or clone the repository and open a terminal in the repository
root directory containing this README.

Using Python 3.12 and a fresh virtual environment is recommended.
Windows users may substitute `py` for `python` if necessary.

Install the required dependencies:

```bash
python -m pip install -r requirements.txt
```

To reproduce the numerical summaries and figures using the included
simulation data, run:

```bash
python summarize_checks.py
python summarize_results.py
python verification_figures.py
python results_figures.py
```

These commands regenerate the nine numerical figures in PDF and PNG
formats without requiring the complete parameter study to be repeated.

To perform a reduced verification study using the numerical solver,
run:

```bash
python verification.py --quick
```

The expected convergence orders for the tapered beam configuration
are approximately:

| Verification Test | Expected Order | Observed Order |
|---|---:|---:|
| Spatial displacement | 4 | 3.97 |
| Spatial curvature | 2 | 1.98 |
| Temporal integration | 2 | 2.00 |

## Repository Structure

| Purpose | Files |
|---|---|
| Physical parameters | `params.py` |
| Finite element formulation | `beam.py` |
| Time integration | `integrator.py` |
| Numerical simulation | `simulate.py` |
| Independent reference solutions | `reference.py` |
| Implementation verification | `verification.py` |
| Grid refinement studies | `grid_checks.py` |
| Peak stress verification | `peak_check.py` |
| Parameter sweep solver | `sweep_solver.py` |
| Parameter study | `results.py` |
| Threshold refinement | `refine.py` |
| Results sensitivity analysis | `results_checks.py` |
| Maneuver timing sensitivity | `timing_checks.py` |
| Paired comparison studies | `paired_checks.py` |
| Structural design summaries | `design_summary.py` |
| Verification summaries | `summarize_checks.py` |
| Results summaries | `summarize_results.py` |
| Plotting utilities | `plot_data.py` |
| Verification figures | `verification_figures.py` |
| Results figures | `results_figures.py` |
| Numerical outputs | [data/](data/) |
| Generated figures | [figures/](figures/) |
| Python dependencies | `requirements.txt` |

## Reproducing the Complete Study

The following instructions reproduce the numerical verification,
parameter study, refinement studies, sensitivity analyses, and figures
from the source code.

Run all commands from the repository root directory in the order
provided below.

A separate copy of the repository is recommended when reproducing the
complete study because the scripts overwrite existing numerical output
files.

Do not enable Python's `-O` optimization option, as the verification
scripts use assertions to evaluate numerical correctness.

### 1. Verify the Numerical Implementation

```bash
python verification.py
python peak_check.py
python summarize_checks.py
python verification_figures.py
```

This sequence evaluates:

- Spatial displacement and curvature convergence.
- Temporal convergence.
- Static reference solutions.
- Free-vibration energy conservation.
- External work and mechanical energy balance.
- Competing peak stress predictions.
- Spatial and temporal resolution sensitivity.

The verification study includes 14 representative grid cases.
The resulting reference cases are stored in `data/grid.csv`
and are subsequently used to evaluate the parameter sweep solver.

### 2. Parameter Sweep Implementation

The parameter study uses the Python implementation of the finite
element solver and implicit trapezoidal time integration.

The default configuration uses seven parallel workers to evaluate
the parameter combinations.

| Parameter | Value |
|---|---:|
| Boom length | 2.0 m |
| Prescribed translation | 2.0 mm |
| Residual displacement limit | 0.20 mm |
| Tip-to-root thickness ratio | 0.40–1.00 |
| Number of thickness profiles | 25 |
| Normalized maneuver duration | 0.25–4.00 |
| Number of maneuver durations | 301 |
| Primary simulations | 7,525 |
| Baseline finite elements | 24 |
| Baseline time steps per design period | 4,096 |
| Post-maneuver observation periods | 5 |

Execution time depends on the available hardware and computational
resources. The included numerical data allows the results and figures
to be reproduced without repeating the complete parameter sweep.

### 3. Run the Parameter Study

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

The parameter sweep solver is compared against all 14 verification
inputs before generating the primary simulation results.

Subsequent calculations refine threshold crossings, identify
low-vibration maneuver candidates, evaluate sensitivity to numerical
resolution, and investigate maneuver timing perturbations.

Small floating-point differences between computing environments may
affect the final digits of narrow threshold brackets or the ordering
of nearly identical stress peaks.

Numerical outputs from different parameter configurations should not
be combined.

## Running an Individual Simulation

An individual simulation can be performed directly using the `run`
function from `simulate.py`.

```python
from simulate import run

case = run(
    n=24,
    r=0.4,
    duration=1.2,
    resolution=4096
)

print("Normalized residual vibration:", case["R"])
print("Peak bending stress (MPa):", case["S"])
```

Expected approximate output:

```text
Normalized residual vibration: 0.03101
Peak bending stress (MPa): 0.09013
```

### Input Parameters

| Parameter | Description |
|---|---|
| `n` | Number of finite elements |
| `r` | Tip-to-root thickness ratio |
| `duration` | Maneuver duration normalized by the uniform boom's fundamental period |
| `resolution` | Number of time steps per fundamental period of the selected design |
| `history` | Boolean option for returning the complete simulation history |

Setting `history=True` returns:

```python
metrics, times, states, M, K, g
```

Each state contains the free-node displacement and slope degrees
of freedom followed by their corresponding time derivatives.

## Numerical Data

The [data](data/) directory contains the numerical outputs used for
verification, convergence analysis, parameter studies, and engineering
comparisons.

| File | Description |
|---|---|
| `spectrum.csv` | Natural frequency and spectral information |
| `pulse.csv` | Modal errors at the end of the maneuver |
| `spatial.csv` | Spatial convergence errors |
| `profile.csv` | Static displacement and curvature profiles |
| `temporal.csv` | Temporal convergence errors |
| `energy.csv` | Mechanical energy and accumulated external work |
| `verification_metrics.json` | Convergence rates, energy drift, rest and work-balance checks |
| `grid.csv` | Spatial and temporal resolution studies |
| `peak_check.csv` | Independent competing-peak verification |
| `solver_comparison.csv` | Differences between verification and parameter sweep solvers |
| `sweep.csv` | Complete set of 7,525 primary simulations |
| `crossings.csv` | Refined threshold crossing endpoints |
| `minima.csv` | Candidate vibration minima and search endpoints |
| `sensitivity.csv` | 241 inputs evaluated on four grids and 40 extended observation cases |
| `boundaries.csv` | Base and refined threshold brackets |
| `margins.csv` | Expanded threshold endpoints evaluated across multiple resolutions |
| `timing.csv` | Maneuver duration perturbation studies |
| `paired_checks.csv` | Repeated comparisons of close or unfavorable design cases |
| `design_summary.csv` | Refined maneuver intervals and selected minima for each taper |

## Numerical Figures

The [figures](figures/) directory contains the generated numerical
figures in both PDF and PNG formats.

### Verification and Convergence

- [Static beam solution](figures/static.pdf)
- [Static solution error](figures/static_error.pdf)
- [Spatial convergence](figures/space.pdf)
- [Temporal convergence](figures/time.pdf)
- [Energy and work balance](figures/energy.pdf)

### Results and Discussion

- [Residual vibration and maneuver duration](figures/quiet.pdf)
- [Structural design trade-offs](figures/tradeoff.pdf)
- [Dynamic and quasi-static bending stress](figures/stress.pdf)
- [Maneuver timing sensitivity](figures/timing.pdf)

## Variable Definitions and Units

Unless otherwise specified, time is measured in seconds, length in
meters, and bending stress in megapascals (MPa).

| Variable | Description |
|---|---|
| `r` | Tip-to-root thickness ratio |
| `u` | Maneuver duration normalized by the uniform fundamental period |
| `n` | Number of finite elements |
| `P` | Number of time steps per design period |
| `nm` | Number of maneuver time steps |
| `no` | Number of observation time steps |
| `R` | Peak residual tip displacement normalized by the prescribed 2 mm translation |
| `S` | Maximum dynamic bending stress |
| `S_move` | Maximum bending stress during the maneuver |
| `S_free` | Maximum bending stress during free vibration |
| `S_qs` | Maximum quasi-static bending stress |
| `e_qs` | Relative quasi-static stress discrepancy, defined as `1 - S_qs/S` |
| `offset_ms` | Maneuver timing perturbation in milliseconds |
| `best_nm` | Selected minimum residual displacement in nanometers |

In `grid.csv`, `dR` and `de` represent absolute changes, while `dS`
represents an absolute fractional change. In `sensitivity.csv`, these
changes retain their signs.

## Interpretation and Limitations

The numerical model assumes small elastic deflections, linear material
behavior, Euler–Bernoulli beam kinematics, prescribed spacecraft
translation, negligible instrument inertia, and no structural damping.

Residual vibration is evaluated over a finite observation window of
five fundamental periods following the maneuver. Consequently, the
reported residual displacement represents a finite-window maximum
rather than a settling-time prediction.

The design summary identifies the first acceptable maneuver interval
for each thickness ratio within the investigated parameter range.
Interval widths are measured from the passing endpoint of the refined
threshold bracket.

The reported vibration minima represent numerically identified
candidates within the investigated parameter range. They do not
constitute guaranteed global optima.
