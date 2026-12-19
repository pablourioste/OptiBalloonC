# OptiBalloonC

![C++17](https://img.shields.io/badge/C%2B%2B-17-00599C?logo=cplusplus&logoColor=white)
![Solver](https://img.shields.io/badge/NLP-IPOPT-blue)
![AD](https://img.shields.io/badge/derivadas-CppAD%20(exactas)-green)
![Tests](https://img.shields.io/badge/tests-23%2F23-brightgreen)
![Estado](https://img.shields.io/badge/estado-investigaci%C3%B3n-orange)
[![Licencia: MIT](https://img.shields.io/badge/licencia-MIT-yellow.svg)](LICENSE)
![UPC](https://img.shields.io/badge/UPC-ESEIAAT-orange)

**Optimizador de trayectorias de globos estratosféricos de superpresión.** Calcula cómo debe cambiar de altitud un globo para ir de A a B usando solo el viento, minimizando el tiempo, la energía de la bomba del *ballonet* o un compromiso entre ambos. Es el *stratospheric wind-surfing* de Loon formulado como un problema de control óptimo, pensado para misiones como la meteorología de gran altitud.

> **Agradecimientos.** OptiBalloonC es una extensión/particularización de OptiFlightC (repositorio privado, por eso no se enlaza).

<p align="center">
  <img src="docs/img/06_vortex_gyre_3d.png" width="70%" alt="Caso 06: el globo rodea en U un giro ciclónico 3D entre A y B">
</p>
<p align="center"><sub>Caso 06: viento 3D con un giro ciclónico. El globo sube y baja para rodearlo en U (1,93 h) en lugar de cruzarlo (5,87 h sin giro).</sub></p>

> [!IMPORTANT]
> **Qué modela y qué no.** La atmósfera es la **ISA estándar de 0 a 47 km** y los vientos son **sintéticos**: capas con cizalladura y un giro gaussiano definidos en los ficheros de `cases/`. **No se usan datos reales de viento ni de capas atmosféricas** (reanálisis, radiosondeos…). Los resultados son de optimización sobre escenarios de prueba, sin validación contra vuelos reales.

## Cómo funciona

- El globo no tiene propulsión horizontal: su único mando es la velocidad vertical, que consigue bombeando aire al *ballonet*.
- Como el viento cambia de dirección con la altitud, **elegir la altitud equivale a elegir el rumbo**.
- Colocación directa trapezoidal, diferenciación automática con **CppAD** (cintas con drivers dispersos coloreados), **Hessiana exacta del Lagrangiano** e **IPOPT** + MUMPS.
- Objetivo ponderado **tiempo ↔ energía** (α), zonas prohibidas (**NFZ**) 3D y *initial guess* que resuelve la combinatoria de capas antes de optimizar.

Usa una capa `ocp/` genérica (variables, bloques de restricciones, Hessiana exacta), IPOPT como solver y un sistema de verificación de derivadas, reutilizables para otros problemas de control óptimo.

## Galería

| | |
|---|---|
| <img src="docs/img/01_wind_shear_basic.png" alt="Caso 01"> **01** · combinar la capa Este (18 km) con la Norte (21 km) | <img src="docs/img/02_pareto_time_energy.png" alt="Caso 02"> **02** · frente de Pareto tiempo ↔ energía |
| <img src="docs/img/03_nfz_avoidance_3d.png" alt="Caso 03"> **03** · rodear una NFZ invirtiendo el orden de las capas | <img src="docs/img/04_climb_and_descend.png" alt="Caso 04"> **04** · subir a la capa rápida y volver a bajar |
| <img src="docs/img/05_nfz_maze_ascent.png" alt="Caso 05"> **05** · laberinto de 4 NFZ en un ascenso de 16,5 a 22,5 km | <img src="docs/img/06_vortex_gyre_3d.png" alt="Caso 06"> **06** · viento 3D: giro ciclónico entre A y B |

Todas las figuras se generan con `viz/plot_balloon_3d.py` a partir de los resultados reales de `./build/optiballoon` (la versión interactiva con plotly escribe `trajectory_3d.html`).

## Resultados

Medidos el 19 dic 2026 con `Release`, IPOPT 3.11.9, Linux (WSL2), N por defecto de cada caso.

| Escenario | Estado | Iter. | $t_f$ | $E_f$ |
|---|---|---|---|---|
| `01_wind_shear_basic` | Solve_Succeeded | 28 | 1,81 h | 4719 kJ |
| `02_pareto_time_energy` (α = 0 / 0,5 / 1) | Solve_Succeeded | 12 / 10 / 5 | 1,63 / 1,89 / 3,34 h | 6445 / 3406 / 1083 kJ |
| `03_nfz_avoidance_3d` | Solve_Succeeded | 29 | 1,99 h | 8987 kJ |
| `04_climb_and_descend` (α = 0) | Solve_Succeeded | 13 | 1,76 h | 11 221 kJ |
| `05_nfz_maze_ascent` | Solve_Succeeded | 195–1584 (*) | ≈ 4,7 h | ≈ 17 030 kJ |
| `06_vortex_gyre_3d` (3D wind) | Solve_Succeeded | 33 | 1,93 h (vs 5,87 h sin giro) | 11 739 kJ |

(*) El caso 05 llega siempre a un óptimo prácticamente igual (≈ 4,7 h, ≈ 17 030 kJ), pero el número de iteraciones **varía entre ejecuciones** (195 a 1584 en las pruebas de esta revisión). Es un punto abierto, ver issues.

Con la Hessiana exacta, el número de iteraciones apenas depende de N: en el caso 01, N = 40 → 320 da 21–31 iteraciones. L-BFGS necesita entre 4 y 5 veces más.

## Instalación

Requisitos: compilador C++17, CMake ≥ 3.14, pkg-config, **IPOPT**, **qhull** (`qhull_r`) y **CppAD**. Python 3 con `numpy`, `plotly` y `matplotlib` para el visualizador.

```bash
# Ubuntu / WSL
sudo apt install build-essential cmake pkg-config coinor-libipopt-dev libqhull-dev cppad
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release && cmake --build build -j
```

Más detalle en [docs/9.build_and_cli_reference.md](docs/9.build_and_cli_reference.md).

## Uso

```bash
./build/tests                                                       # 23 tests: modelos, derivadas y escenarios
./build/optiballoon --input_path cases/01_wind_shear_basic.json --output_dir results/case01
python3 -m venv .venv && .venv/bin/pip install -q -r viz/requirements.txt
.venv/bin/python viz/plot_balloon_3d.py results/case01 --show       # HTML interactivo
.venv/bin/python viz/plot_balloon_3d.py results/case01 --backend matplotlib   # PNG
bash scripts/run_pareto.sh                                          # barrido de Pareto α = 0 … 1
```

Cada ejecución escribe `trajectory.json` y `trajectory.csv`. Para definir tu propio caso, parte de `cases/mi_caso.json` y consulta [docs/1.input_output.md](docs/1.input_output.md).

## Validación

- **23 tests** (`./build/tests`): modelos, derivadas y escenarios.
- **Derivadas verificadas**: `checkJacobian` y `LagrangianHessian::check` comparan el Jacobiano y la Hessiana de CppAD con diferencias finitas ([docs/6.verification_system.md](docs/6.verification_system.md)).
- **Qué no está validado**: no hay comparación con vuelos reales ni con datos meteorológicos reales.

## Documentación

| Documento | Contenido |
|---|---|
| **[docs/MASTER_GUIDE.md](docs/MASTER_GUIDE.md)** | Manual maestro: mapa del repositorio, recorrido de `main()` a IPOPT, recetas y diagnóstico. |
| [docs/0.examples.md](docs/0.examples.md) | Los 6 escenarios con comandos, métricas e interpretación física. |
| [docs/1.input_output.md](docs/1.input_output.md) | Esquema de `input.json`, `data/*.json`, `trajectory.json` y `.csv`. |
| [docs/2.use_cases.md](docs/2.use_cases.md) | Formulación matemática del problema de control óptimo. |
| [docs/3.initial_guess.md](docs/3.initial_guess.md) | *Initial guess* por búsqueda de capas. |
| [docs/4.settings.md](docs/4.settings.md) | Referencia de `cases/settings.json`. |
| [docs/5.physics_and_atmosphere.md](docs/5.physics_and_atmosphere.md) | Física del globo, ISA de 0 a 47 km y viento $C^\infty$. |
| [docs/6.verification_system.md](docs/6.verification_system.md) | Verificación de derivadas y batería de tests. |
| [docs/7.guidelines.md](docs/7.guidelines.md) · [docs/8.optimizer_pipeline.md](docs/8.optimizer_pipeline.md) · [docs/9.build_and_cli_reference.md](docs/9.build_and_cli_reference.md) | Convenciones, pipeline y referencia de CLI. |
| [docs/PLAN_MAESTRO.md](docs/PLAN_MAESTRO.md) · [docs/CLAUDE_MASTER_PROMPT.md](docs/CLAUDE_MASTER_PROMPT.md) | Plan de arquitectura y especificación con la que se construyó el repositorio. |

## Estructura

```
cases/      escenarios + settings.json        src/        main, caso de uso, solver, ocp, modelos, io
data/       modelo del globo                  include/    cabeceras (balloon/…)
tests/      modelos · derivadas · escenarios  viz/        visualizador 3D (plotly / matplotlib)
scripts/    barrido de Pareto                 docs/       documentación y figuras (docs/img)
```

## Proyectos relacionados

- **[uavtraj-opt](https://github.com/pablourioste/uavtraj-opt)**: planificación óptima de trayectorias 3D de un UAV de ala fija (tiempo/combustible mínimos, arranque en caliente con Hybrid A\*, colocación directa e IPOPT). Comparte con OptiBalloonC el mismo núcleo de control óptimo.

## Agradecimientos

OptiBalloonC es una extensión/particularización de OptiFlightC (repositorio privado). Si usas este software, cita también OptiFlightC.

## Licencia

[MIT](LICENSE) © 2026 Pablo Urioste.

## Cita

Ver también [CITATION.cff](CITATION.cff) (el botón «Cite this repository» de GitHub lo usa).

```bibtex
@software{urioste_optiballoonc_2026,
  author = {Urioste, Pablo},
  title  = {OptiBalloonC: optimizador de trayectorias de globos estratosf{\'e}ricos},
  year   = {2026},
  url    = {https://github.com/pablourioste/OptiBalloonC}
}
```
