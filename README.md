# OptiBalloonC

**Optimal trajectories for stratospheric balloons that steer only by choosing their altitude.**

![C++17](https://img.shields.io/badge/C%2B%2B-17-00599C?logo=cplusplus&logoColor=white)
![Solver](https://img.shields.io/badge/NLP-IPOPT-257de0)
![Derivatives](https://img.shields.io/badge/derivatives-CppAD%20(exact)-2ea44f)
[![License: PolyForm Noncommercial](https://img.shields.io/badge/license-PolyForm%20Noncommercial-yellow)](LICENSE)
![UPC](https://img.shields.io/badge/UPC-ESEIAAT-orange)

<p align="center">
  <img src="docs/img/cover.gif" width="100%" alt="A balloon climbs, rides a cyclonic gyre from A to B and descends, while its altitude and pump energy are plotted">
</p>
<p align="center"><sub>Case 06: the balloon climbs into a gyre, lets it carry it from A to B and descends. 1.93 h, against 5.87 h without the gyre.</sub></p>

A superpressure balloon has no horizontal propulsion. Its only control is a pump that makes it climb or sink. Since the wind blows in a different direction at each altitude, **choosing the altitude is choosing the heading**. OptiBalloonC finds the altitude profile that goes from A to B in minimum time, with minimum pump energy, or any trade-off between them.

> [!NOTE]
> **Foundation.** OptiBalloonC builds on the structure of the dynamics, the optimiser and the exact Hessian of OptiFlightC, a private aircraft trajectory optimiser I worked on for my Bachelor's thesis, and applies it to a different vehicle and a different problem. If you use this software, please credit OptiFlightC too.

## Highlights

- **Six scenarios solved,** from two wind layers to a maze of four no-fly zones and a 3-D gyre.
- **Exact derivatives:** sparse Jacobian and exact Hessian of the Lagrangian with CppAD, both checked against finite differences.
- **Fast:** 5 to 33 IPOPT iterations in every scenario but the maze.
- **23 tests** covering models, derivatives and complete scenarios.

## Gallery

| Combine two wind layers | Time against energy |
|:---:|:---:|
| <img src="docs/img/01_wind_shear_basic.png" alt="Case 01: ride the eastward layer, then the northward one"> | <img src="docs/img/02_pareto_time_energy.png" alt="Case 02: Pareto front between flight time and pump energy"> |
| **A maze of no-fly zones** | **A cyclonic gyre** |
| <img src="docs/img/05_nfz_maze_ascent.png" alt="Case 05: ascent through a maze of four no-fly zones"> | <img src="docs/img/06_vortex_gyre_3d.png" alt="Case 06: 3-D wind field with a gyre between A and B"> |

Also: [avoid a no-fly zone by swapping the order of the layers](docs/img/03_nfz_avoidance_3d.png) · [climb to the fast layer and come back down](docs/img/04_climb_and_descend.png)

## Results

| Scenario | IPOPT iterations | Flight time | Pump energy |
|---|---:|---:|---:|
| 01 Wind shear | 28 | 1.81 h | 4.72 MJ |
| 02 Pareto front, α = 0 / 0.5 / 1 | 12 / 10 / 5 | 1.63 / 1.89 / 3.34 h | 6.45 / 3.41 / 1.08 MJ |
| 03 No-fly zone | 29 | 1.99 h | 8.99 MJ |
| 04 Climb and descend | 13 | 1.76 h | 11.22 MJ |
| 05 Maze | 195–1584 | ≈ 4.7 h | ≈ 17.0 MJ |
| 06 Gyre | 33 | 1.93 h | 11.74 MJ |

Every case ends in `Solve_Succeeded` (IPOPT 3.11.9, Release build). α = 0 is minimum time and α = 1 minimum energy. The maze always reaches practically the same optimum, but its iteration count varies between runs, which is still an open point.

## Quick start

```bash
# Ubuntu / WSL
sudo apt install build-essential cmake pkg-config coinor-libipopt-dev liblapack-dev libblas-dev libqhull-dev cppad
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release && cmake --build build -j

./build/tests
./build/optiballoon --input_path cases/06_vortex_gyre_3d.json --output_dir results/case06

python3 -m venv .venv && .venv/bin/pip install -r viz/requirements.txt
.venv/bin/python viz/plot_balloon_3d.py results/case06 --show    # interactive 3-D view
```

If your distribution does not package CppAD, build it from [coin-or/CppAD](https://github.com/coin-or/CppAD). To write your own case, start from [`cases/my_case.json`](cases/my_case.json).

## How it works

1. **Model.** Position, altitude and energy as states; vertical speed as the only control; ISA atmosphere from 0 to 47 km.
2. **Initial guess.** A search over wind layers settles the combinatorial part: which layers to ride, and in what order.
3. **Transcription.** Trapezoidal direct collocation, with 3-D no-fly zones as constraints.
4. **Solution.** IPOPT with exact first and second derivatives. The iteration count barely depends on the number of nodes.

## Limitations

- **Synthetic winds only.** No reanalysis or radiosonde data.
- **Not validated against real flights.** The results are optimisations over test scenarios.

## Documentation

The detailed docs are in Spanish: [examples](docs/0.examples.md) · [input and output](docs/1.input_output.md) · [formulation](docs/2.use_cases.md) · [initial guess](docs/3.initial_guess.md) · [settings](docs/4.settings.md) · [physics](docs/5.physics_and_atmosphere.md) · [verification](docs/6.verification_system.md) · [master guide](docs/MASTER_GUIDE.md)

```
cases/   scenarios and settings      src/, include/   solver, models, optimal-control layer
data/    balloon model               tests/           models, derivatives, scenarios
viz/     plots and animation         docs/            documentation and figures
```

## Citation and license

Cite with [CITATION.cff](CITATION.cff). Free for noncommercial use, including study and research, under the [PolyForm Noncommercial License 1.0.0](LICENSE). Commercial use needs written permission. `include/nlohmann/json.hpp` keeps its own MIT license (© Niels Lohmann).

---

<sub>**Pablo Urioste** · Aerospace engineering, UPC-ESEIAAT · [GitHub](https://github.com/pablourioste) · [LinkedIn](https://www.linkedin.com/in/pablo-urioste-alarc%C3%B3n-239804235)<br>More projects: [uavtraj-opt](https://github.com/pablourioste/uavtraj-opt) · [NavierStokesSolver](https://github.com/pablourioste/NavierStokesSolver) · [SpaceAnalogs](https://github.com/pablourioste/SpaceAnalogs) · [atc-advisor](https://github.com/pablourioste/atc-advisor) · [Cubli](https://github.com/NiccoloTonetto/Cubli-Space-challenge-2026)</sub>
