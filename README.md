![Snow Cornice Optimization](docs/sco_banner.png)

# Snow Cornice Optimization (SCO)

[![MATLAB](https://img.shields.io/badge/MATLAB-R2016b%2B-orange.svg)](https://www.mathworks.com/products/matlab.html)
[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](LICENSE)
[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.XXXXXXX.svg)](https://doi.org/10.5281/zenodo.XXXXXXX)

MATLAB implementation of **Snow Cornice Optimization (SCO)**, a physics-inspired metaheuristic for continuous optimization. SCO models three processes involved in the formation of snow cornices (saltation, deposition and vortex-induced redistribution) and builds them on the L-SHADE framework.

This is the implementation used in the experiments of the paper listed below. For the same random seed, it gives exactly the same results as the benchmark version used to produce the paper.

## From snow cornices to search mechanisms

![Natural processes and search mechanisms of SCO](docs/sco_mechanisms.png)

During a snowstorm, wind lifts snow grains and carries them over a ridge in short hops (saltation). Near the crest the grains settle (deposition), and the deposit grows into an overhanging cornice. Below the lip, a lee vortex redistributes part of the snow. As the storm weakens, the movements become shorter. SCO uses these processes as search mechanisms: each grain is a candidate solution, and the crest is the best region found so far.

## Files

| File | Description |
|---|---|
| `SCO.m` | The algorithm (single file, no toolboxes required) |
| `SCO_demo.m` | Example on the shifted sphere and Rastrigin functions |
| `CITATION.cff` | Citation information |
| `LICENSE` | Licence |

Place all files in the same folder and run `SCO_demo.m`. The script applies SCO to two shifted benchmark functions, checks the consistency of the outputs and plots the convergence curves.

## Usage

```matlab
[xbest, fbest, curve, info] = SCO(fobj, LB, UB, D, MaxFEs)
```

**Inputs**

| Argument | Description |
|---|---|
| `fobj` | Handle to the objective function; it receives a row vector of length `D` and returns a scalar (minimisation) |
| `LB`, `UB` | Lower and upper bounds (scalars or vectors of length `D`) |
| `D` | Number of decision variables |
| `MaxFEs` | Maximum number of function evaluations |

**Outputs**

| Output | Description |
|---|---|
| `xbest` | Best solution found |
| `fbest` | Objective value of `xbest` |
| `curve` | Best objective value after each function evaluation |
| `info` | Number of evaluations and iterations, number of vortex events and final population size |

**Example**

```matlab
fobj = @(x) sum(x .^ 2);
[xbest, fbest] = SCO(fobj, -100, 100, 30, 300000);
```

![Convergence of SCO on shifted test functions](docs/sco_convergence.png)

*Median error and interquartile range of 15 independent runs of SCO on four shifted functions (D = 10, 100,000 function evaluations).*

The algorithm stops exactly when `MaxFEs` evaluations have been used. Constraints can be handled through the objective function, for example with a penalty term.

## Default parameters

| Parameter | Value |
|---|---|
| Initial population size | 18D |
| Minimum population size | 4 |
| Memory size H | 10 |
| Initial M_F, M_CR | 0.3, 0.5 |
| Initial saltation probability | 0.6 |
| Archive size | round(1.4 N_P) |
| Lévy exponent | 1.5 |

The parameters are fixed inside `SCO.m`. They were used in all main experiments of the paper; the ablation and sensitivity studies changed them one at a time.

## Requirements

MATLAB R2016b or later; no toolboxes are required. The code was also tested in GNU Octave 8.4.

## Citation

If you use this code, please cite:

> Ghiaskar A, Bougherara H. Snow cornice optimization: A new physics-inspired metaheuristic algorithm. [Journal, year, volume, article number]. https://doi.org/[paper DOI]

and the software archive:

> Ghiaskar A. Snow Cornice Optimization (SCO): MATLAB implementation, version 1.0.0. Zenodo; 2026. https://doi.org/10.5281/zenodo.XXXXXXX

## Licence

Released under the MIT Licence (see `LICENSE`).
