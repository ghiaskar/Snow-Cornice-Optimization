![Snow Cornice Optimization](docs/sco_banner.png)

# Snow Cornice Optimization (SCO)

[![MATLAB](https://img.shields.io/badge/MATLAB-R2016b%2B-orange.svg)](https://www.mathworks.com/products/matlab.html)
[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](LICENSE)
![Version](https://img.shields.io/badge/Version-1.0.0-blue.svg)

## Overview

Snow Cornice Optimization (SCO) is a physics-inspired metaheuristic algorithm for continuous optimization. It is inspired by the transport and accumulation of snow particles under the influence of wind.

SCO incorporates three search mechanisms inspired by saltation, deposition and vortex-induced redistribution within the L-SHADE framework. The balance between the search mechanisms is adjusted according to the recent success of the search.

This repository provides a standalone MATLAB implementation of the algorithm described in the accompanying paper. For the same random seed, it gives the same results as the version used in the experiments of the paper.

## From snow cornices to search mechanisms

During a snowstorm, wind transports snow grains in short hops along the windward slope. Near the crest, the grains accumulate and may form an overhanging snow cornice. Vortices on the lee side redistribute snow particles, while their movement gradually decreases as the wind weakens.

In SCO, each snow grain represents a candidate solution, and the crest represents the best region found during the search.

![Natural processes and search mechanisms of SCO](docs/sco_mechanisms.png)

| Natural process | Search mechanism |
|---|---|
| Saltation | Guided differential moves with an external archive |
| Deposition | Directional Lévy steps toward the best solution |
| Lee vortex | Redistribution of the worst solutions after stagnation |
| Accumulation | Greedy selection and success-based switching |
| Weakening wind | Decaying step size and population size reduction |

## Files

| File | Description |
|---|---|
| `SCO.m` | Main MATLAB implementation of SCO |
| `SCO_demo.m` | Demonstration using the shifted Sphere and Rastrigin functions |
| `CITATION.cff` | Software citation information |
| `LICENSE` | MIT Licence |
| `docs/` | Figures used in this README |

## Getting started

Download the repository and place the MATLAB files in the same folder. Open MATLAB, navigate to the folder and run:

```matlab
SCO_demo
```

The demonstration script applies SCO to two shifted benchmark functions, checks the consistency of the outputs and plots the convergence curves.

## Usage

```matlab
[xbest, fbest, curve, info] = SCO(fobj, LB, UB, D, MaxFEs)
```

### Inputs

| Argument | Description |
|---|---|
| `fobj` | Objective function handle. It receives a row vector of length `D` and returns a scalar objective value to be minimised |
| `LB` | Lower bounds (scalar or vector of length `D`) |
| `UB` | Upper bounds (scalar or vector of length `D`) |
| `D` | Number of decision variables |
| `MaxFEs` | Maximum number of function evaluations |

### Outputs

| Output | Description |
|---|---|
| `xbest` | Best solution found |
| `fbest` | Objective value of the best solution |
| `curve` | Best-so-far objective value after each function evaluation |
| `info` | Run information: function evaluations, iterations, vortex events and final population size |

### Example

The following example minimises a shifted Sphere function in 30 dimensions with a budget of 300,000 function evaluations.

```matlab
rng(1);

D = 30;
LB = -100;
UB = 100;
MaxFEs = 300000;

fobj = @(x) sum((x - 10).^2);

[xbest, fbest, curve, info] = SCO(fobj, LB, UB, D, MaxFEs);

disp(fbest);
```

The algorithm stops when the prescribed function evaluation budget is exhausted. Constrained problems can be handled through the objective function with a suitable penalty method.

![Convergence of SCO on shifted test functions](docs/sco_convergence.png)

*Median error and interquartile range of 15 independent runs of SCO on four shifted functions (D = 10, 100,000 function evaluations).*

## Default parameters

| Parameter | Value |
|---|---:|
| Initial population size | 18D |
| Minimum population size | 4 |
| Memory size (H) | 10 |
| Initial M_F | 0.3 |
| Initial M_CR | 0.5 |
| Initial saltation probability | 0.6 |
| Archive capacity | round(1.4 N_P) |
| Lévy exponent | 1.5 |

The default parameter settings are those used in the main experiments reported in the paper. Modified configurations were examined in the ablation and sensitivity studies.

## Experimental evaluation

The performance of SCO was evaluated against 14 other optimization algorithms on:

- 24 classical benchmark functions
- 29 CEC 2017 benchmark functions
- 12 CEC 2022 benchmark functions
- 13 constrained engineering design problems

The main experimental programme comprises 35,100 independent runs. Additional experiments examine scalability, convergence behaviour, ablation, parameter sensitivity, optimum location and structural bias.

## Requirements

- MATLAB R2016b or later
- No additional MATLAB toolboxes required
- Also tested in GNU Octave 8.4

## Research data

The numerical results and experimental settings supporting the paper are archived separately in Zenodo. The dataset includes final results, convergence histories, best solutions and data from the additional numerical experiments.

The dataset DOI will be provided upon publication of the archive.

## Citation

If you use SCO in your research, please cite the accompanying paper:

> Ghiaskar A, Bougherara H. Snow cornice optimization: A new physics-inspired metaheuristic algorithm.

Please also cite the archived software release:

> Ghiaskar A. Snow Cornice Optimization (SCO): MATLAB implementation. Version 1.0.0. Zenodo; 2026.

The DOI links will be added upon publication of the corresponding records.

## Licence

The SCO implementation is released under the MIT Licence. See the [LICENSE](LICENSE) file for details.

## Contact

**Ahmad Ghiaskar**
Department of Mechanical, Industrial, and Mechatronics Engineering
Toronto Metropolitan University, Toronto, Canada
