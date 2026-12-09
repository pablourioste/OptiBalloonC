# OptiBalloonC: optimizador de trayectorias de globos estratosféricos

**OptiBalloonC** calcula cómo debe cambiar de altitud un globo estratosférico de superpresión para llegar de A a B usando solo el viento. Es el *stratospheric wind-surfing* de Loon, formulado como un problema de control óptimo.

- El globo no tiene propulsión horizontal: su único mando es la velocidad vertical, que consigue bombeando aire al *ballonet*.
- Como el viento cambia de dirección con la altitud, elegir la altitud equivale a elegir el rumbo.

**Cómo lo resuelve**

- Colocación directa trapezoidal.
- Diferenciación automática con **CppAD** (cintas con drivers dispersos coloreados).
- **Hessiana exacta del Lagrangiano**.
- **IPOPT** + MUMPS.

**Qué incluye**

- Objetivo ponderado **tiempo ↔ energía** (α).
- Zonas prohibidas (**NFZ**) 3D.
- Atmósfera **ISA de 0 a 47 km**.
- Perfil de viento $C^\infty$.
- *Initial guess* que resuelve la combinatoria de capas antes de optimizar.

La arquitectura replica la de **OptiFlightC** (optimizador de trayectorias de aeronaves): la misma capa `ocp/`, el mismo solver, la misma CLI y el mismo sistema de verificación de derivadas.

| Escenario | Resultado | Iter. | CPU IPOPT | $t_f$ | $E_f$ |
|---|---|---|---|---|---|
| `01_wind_shear_basic`: combinar la capa Este (18 km) con la capa Norte (21 km) | Solve_Succeeded | 28 | 0,04 s | 1,81 h | 4719 kJ |
| `02_pareto_time_energy`: α = 0 / 0,5 / 1 | Solve_Succeeded | 12 / 10 / 5 | ≤ 0,02 s | 1,63 / 1,89 / 3,34 h | 6445 / 3406 / 1083 kJ |
| `03_nfz_avoidance_3d`: rodear una NFZ invirtiendo el orden de las capas | Solve_Succeeded | 29 | 0,05 s | 1,99 h | 8987 kJ |
| `04_climb_and_descend`: subir a la capa rápida y volver a bajar (α = 0) / quedarse abajo (α = 1) | Solve_Succeeded | 13 / 5 | ≤ 0,02 s | 1,76 / 5,6 h | 11 221 / 1806 kJ |
| `05_nfz_maze_ascent`: laberinto de 4 NFZ en un vuelo ascendente de 16,5 a 22,5 km | Solve_Succeeded | 41 | 0,08 s | 4,64 h | 16 773 kJ |
| `06_vortex_gyre_3d`: **viento 3D**, un giro ciclónico entre A y B; el globo lo rodea en U (α = 0) frente al vuelo directo sin giro | Solve_Succeeded | 33 | 0,08 s | 1,93 h (vs 5,87 h sin giro) | 11 739 kJ |

Con la Hessiana exacta, el número de iteraciones apenas depende de N: en el caso 01, N = 40 → 320 da 21–31 iteraciones. L-BFGS necesita entre 4 y 5 veces más iteraciones.

## Quickstart (3 comandos)

```bash
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release && cmake --build build -j && ./build/tests
./build/optiballoon --input_path cases/01_wind_shear_basic.json --output_dir results/case01
python3 -m venv .venv && .venv/bin/pip install -q -r viz/requirements.txt && .venv/bin/python viz/plot_balloon_3d.py results/case01 --show
```

1. Compila y pasa los 23 tests (modelos, derivadas y escenarios).
2. Resuelve el caso 01. Escribe `results/case01/trajectory.json` y `trajectory.csv`.
3. Genera `results/case01/trajectory_3d.html`: trayectoria 3D, capas de viento, NFZ, h(t), ḣ(t), E(t) y vista en planta.

Requisitos: compilador C++17, CMake, pkg-config, IPOPT, qhull y CppAD (las mismas dependencias que OptiFlightC). Ver [docs/9.build_and_cli_reference.md](docs/9.build_and_cli_reference.md).

## Documentación

| Documento | Contenido |
|---|---|
| **[docs/MASTER_GUIDE.md](docs/MASTER_GUIDE.md)** | **Manual Maestro**: mapa del repositorio y correspondencia con OptiFlightC, recorrido de `main()` a IPOPT, recetas para editar el código, experimentos para una charla y diagnóstico de problemas. |
| [docs/0.examples.md](docs/0.examples.md) | Los 6 escenarios con comandos, métricas reales e interpretación física. |
| [docs/1.input_output.md](docs/1.input_output.md) | Esquema de `input.json`, `data/*.json`, `trajectory.json` y `trajectory.csv`. |
| [docs/2.use_cases.md](docs/2.use_cases.md) | Formulación matemática del OCP y comparación con UC-OP-UF-07. |
| [docs/3.initial_guess.md](docs/3.initial_guess.md) | *Initial guess* por búsqueda de capas; por qué no se usa Hybrid A\*. |
| [docs/4.settings.md](docs/4.settings.md) | Referencia de `cases/settings.json`. |
| [docs/5.physics_and_atmosphere.md](docs/5.physics_and_atmosphere.md) | Física del globo, ISA de 0 a 47 km, viento $C^\infty$ y modelo de Nivel 2. |
| [docs/6.verification_system.md](docs/6.verification_system.md) | `checkJacobian`, `LagrangianHessian::check`, `MMS_SPARSE_AD` y la batería de tests. |
| [docs/7.guidelines.md](docs/7.guidelines.md) | Convenciones, reglas *CppAD-safe* y escalado. |
| [docs/8.optimizer_pipeline.md](docs/8.optimizer_pipeline.md) | Diagrama del pipeline `VarSpace → … → IPOPT → salida`. |
| [docs/9.build_and_cli_reference.md](docs/9.build_and_cli_reference.md) | Dependencias, compilación, CLI, variables de entorno y visualizador. |
| [docs/PLAN_MAESTRO.md](docs/PLAN_MAESTRO.md) | Plan de arquitectura y reutilización original. |
| [CLAUDE_MASTER_PROMPT.md](CLAUDE_MASTER_PROMPT.md) | Especificación con la que se construyó el repositorio. |

## Estructura

```
cases/      escenarios + settings.json          src/        main, caso de uso, solver, ocp, modelos, io
data/       modelo del globo                    include/    cabeceras (balloon/…)
tests/      modelos · derivadas · escenarios    viz/        visualizador 3D (plotly / matplotlib)
scripts/    barrido de Pareto                   docs/       documentación
```
