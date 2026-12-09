# OptiBalloonC — Manual Maestro

> Manual de referencia del repositorio. Explica qué hay en cada fichero, cómo viajan los datos desde `main()` hasta IPOPT, cómo modificar el código sin romper las derivadas y cómo usar el optimizador en una demostración en directo.
> Todas las cifras de este documento salen de ejecuciones reales del código actual: build Release, IPOPT con MUMPS, ordenador portátil con WSL2.

**Índice**

1. [Qué resuelve OptiBalloonC](#1-qué-resuelve-optiballoonc)
2. [Mapa del repositorio («Dónde está cada cosa»)](#2-mapa-del-repositorio-dónde-está-cada-cosa)
3. [Cómo funciona por dentro, paso a paso](#3-cómo-funciona-por-dentro-paso-a-paso)
4. [Cómo editar el código (recetas)](#4-cómo-editar-el-código-recetas)
5. [Cómo jugar con el optimizador (experimentos para la charla)](#5-cómo-jugar-con-el-optimizador-experimentos-para-la-charla)
6. [Diagnóstico rápido (*troubleshooting*)](#6-diagnóstico-rápido-troubleshooting)
7. [Índice de la documentación](#7-índice-de-la-documentación)

---

## 1. Qué resuelve OptiBalloonC

Un globo estratosférico de superpresión **no tiene propulsión horizontal**. Solo controla su altitud: una bomba mete aire en el *ballonet*, o lo deja salir, y el globo baja o sube. Como el viento estratosférico cambia de dirección con la altitud (cizalladura), elegir **a qué altitud estar en cada momento** equivale a elegir hacia dónde se mueve. Es el *stratospheric wind-surfing* que popularizó Loon.

OptiBalloonC plantea esto como un **problema de control óptimo** (OCP). Lo discretiza por **colocación directa trapezoidal** y lo resuelve con **IPOPT**, usando la **Hessiana exacta del Lagrangiano** calculada con CppAD:

$$
\min_{t_f,\,v_z(\cdot)}\; \alpha\,\frac{E(t_f)-E_0}{E_{\text{ref}}} + (1-\alpha)\,\frac{t_f}{T_{\text{ref}}} + \beta\text{-penalizaciones} + J_{\text{soft}}
$$

$$
\dot x = W_x(h),\quad \dot y = W_y(h),\quad \dot z = v_z + W_z(h),\quad \dot E = P_{av} + c_1\sqrt{v_z^2+\varepsilon^2} + c_2 v_z^2
$$

con $h=-z$ (ejes NED), $x(0)=A$ y $x(t_f)=B$ en el plano horizontal, zonas prohibidas (NFZ) 3D, envolvente de altitud y límite de potencia de la bomba.

La arquitectura copia la de **OptiFlightC**, el optimizador de aeronaves del que deriva. Las capas `ocp/` (VarSpace, ConstraintSet, CostModel, LagrangianHessian, SparseTape), el *solver*, la geometría de NFZ/GEO, el parser JSON y la CLI son las mismas. Cambian el modelo físico (globo en lugar de avión), la atmósfera (ISA de 0 a 47 km en lugar de solo troposfera) y el *initial guess*, que es una búsqueda de capas en lugar de Hybrid A\*.

**Resultados de referencia** (detalle en [0.examples.md](0.examples.md)):

| Caso | Estado IPOPT | Iter. | CPU IPOPT | $t_f$ | $E_f$ | Altitud |
|---|---|---|---|---|---|---|
| `01_wind_shear_basic` (α=0) | Solve_Succeeded | 28 | 0,04 s | 6509 s (1,81 h) | 4719 kJ | 17,9–21,2 km |
| `02_pareto_time_energy` (α=0,5) | Solve_Succeeded | 10 | 0,02 s | 6807 s (1,89 h) | 3406 kJ | 18,7–20,5 km |
| `03_nfz_avoidance_3d` (α=0) | Solve_Succeeded | 29 | 0,05 s | 7159 s (1,99 h) | 8987 kJ | 17,7–21,0 km |

---

## 2. Mapa del repositorio («Dónde está cada cosa»)

### 2.1 Árbol comentado

```
OptiBalloonC/
├── CMakeLists.txt                  # librería estática balloon_core + ejecutables optiballoon y tests (Release por defecto)
├── README.md                       # resumen ejecutivo + quickstart
├── CLAUDE_MASTER_PROMPT.md         # especificación original del proyecto
├── cases/                          # escenarios de entrada (input.json) + settings.json compartido
│   ├── settings.json               # IPOPT, penalizaciones, buffers, initial guess, checks
│   ├── 01_wind_shear_basic.json    # A→B con dos capas útiles (Este a 18 km, Norte a 21 km)
│   ├── 02_pareto_time_energy.json  # capa lenta pero directa a 19,5 km vs. capas rápidas → frente de Pareto
│   ├── 03_nfz_avoidance_3d.json    # caso 01 + NFZ prismática 15–23,5 km en la esquina de la ruta
│   ├── 04_climb_and_descend.json   # didáctico: subir a la capa rápida y volver a bajar (altitud final = inicial)
│   ├── 05_nfz_maze_ascent.json     # laberinto de 4 NFZ en un vuelo ascendente (guess por grafo)
│   └── 06_vortex_gyre_3d.json      # viento 3D: giro ciclónico entre A y B (wind_features), el globo lo rodea en U
├── data/
│   └── loon_superpressure.json     # modelo del globo (envolvente, coeficientes de energía, δ del viento)
├── include/
│   ├── nlohmann/json.hpp           # parser JSON (header-only, igual que OptiFlightC)
│   └── balloon/
│       ├── balloonDirectOCP.hpp    # clase BalloonOCP + función balloonDirectOCP() (el caso de uso)
│       ├── solver.hpp              # solve_problem(), SolverOutcome, HessianFn (interfaz IPOPT)
│       ├── constraints/            # geometría de volúmenes y waypoints (copiado de OptiFlightC)
│       │   ├── polyGrid.hpp        #   NFZ/GEO → semiespacios (qhull) + rejilla de aceleración
│       │   ├── polyUtils.hpp       #   distancia con signo, residuos y costes blandos de volúmenes
│       │   └── waypointUtils.hpp   #   residuos de waypoints intermedios (solo posición)
│       ├── io/
│       │   ├── inputData.hpp       # InputData (A, B, waypoints, NFZ, GEO, viento, α, β, E0, cotas de t_f)
│       │   ├── settings.hpp        # Settings (IPOPT, penalizaciones, β-mapping, buffers, guess, checks)
│       │   ├── checkInput.hpp      # validación previa: envolvente, alcanzabilidad (cono de vientos), NFZ
│       │   └── outputWriter.hpp    # TrajectoryNode, RunSummary, trajectory.json / trajectory.csv
│       ├── models/
│       │   ├── atmosphere.hpp      # ISA 0–47 km plantillada (double y CppAD::AD<double>)
│       │   ├── balloonModel.hpp    # BalloonModel (data/*.json), Nivel 1 + campos de Nivel 2
│       │   ├── dynamicsBalloon.hpp # f(z,u) del globo: kNz=4, kNu=1, dynBalloon_t<T>
│       │   ├── dynJacBalloon.hpp   # cinta CppAD de UN paso trapezoidal (Jacobiana + Hessiana)
│       │   ├── initialGuess.hpp    # initial guess "layer_mix" (búsqueda de capas) y "linear"
│       │   └── windParametrization.hpp # perfil de viento C∞ con suavizado hiperbólico (δ configurable)
│       ├── ocp/                    # capa OCP genérica (copiada de OptiFlightC)
│       │   ├── VarSpace.hpp        #   índices y escalas del vector de decisión
│       │   ├── TimeGrid.hpp        #   malla temporal multifase (waypoints duros en nodos fijos)
│       │   ├── ConstraintSet.hpp   #   ConstraintBlock, JacWriter, HessWriter, checkJacobian
│       │   ├── Blocks.hpp          #   PinBlock, DynamicsBlock, NfzBlock, GeoBlock, WpPosBlock
│       │   ├── PointwiseAD.hpp     #   PointwiseADBlock<F>: restricciones por nodo derivadas por CppAD
│       │   ├── Envelopes.hpp       #   PumpPowerEnvelope (límite de potencia de bomba)
│       │   ├── CostModel.hpp       #   coste α-ponderado energía/tiempo + penalizaciones + blando
│       │   ├── Hessian.hpp         #   LagrangianHessian (σ∇²f + Σλ∇²g) y su check
│       │   ├── SparseTape.hpp      #   drivers dispersos coloreados de CppAD (MMS_SPARSE_AD)
│       │   └── SetupUtils.hpp      #   fases de waypoints, powerGate (β → peso)
│       └── utils/
│           ├── adUtils.hpp         # condGt/condLt/condLe, maxT/minT/clampT, smoothAbs (CppAD-safe)
│           ├── geoUtils.hpp        # geodésico ↔ NED
│           ├── mathUtils.hpp       # Vec3 y utilidades
│           └── runLog.hpp          # verbosidad, cronometraje por etapas, perfilado
├── src/
│   ├── main.cpp                    # CLI optiballoon (misma interfaz que OptiFlightC + --N/--hessian/--alpha)
│   ├── use_cases/balloonDirectOCP.cpp  # declaración completa del OCP (≈350 líneas)
│   ├── solver/solver.cpp           # TNLP de IPOPT, opciones, MMS_DERIVATIVE_TEST, MUMPS
│   ├── ocp/{Blocks,ConstraintSet,CostModel,Hessian,SetupUtils}.cpp
│   ├── models/{balloonModel,initialGuess,windParametrization,geodetic}.cpp
│   ├── constraints/{polyGrid,polyUtils,waypointUtils}.cpp
│   └── io/{readInput,readSettings,checkInput,outputWriter}.cpp
├── tests/                          # ejecutable ./build/tests (23 tests, framework mínimo propio)
│   ├── testFramework.hpp           # OB_TEST, OB_CHECK, OB_CHECK_NEAR, repoPath
│   ├── testHelpers.hpp             # loadMission(): mismos pasos que main()
│   ├── test_models.cpp             # Fase 1: ISA, perfil de viento AD, modelo, cono de vientos
│   ├── test_derivatives.cpp        # Fase 2: checkJacobian = 0, LagrangianHessian::check = 0, sparse == dense
│   └── test_scenarios.cpp          # Fase 4: los 6 escenarios resueltos de punta a punta
├── scripts/run_pareto.sh           # barrido de α sobre un caso → results/<caso>_a<α>/
├── scripts/make_maze_case.py       # genera cases/05_nfz_maze_ascent.json (muros en km locales → lat/lon)
├── scripts/make_vortex_case.py     # genera cases/06_vortex_gyre_3d.json (B y el centro del giro en NED exacto)
├── viz/
│   ├── plot_balloon_3d.py          # visualizador 3D (plotly → HTML; matplotlib → PNG de respaldo)
│   └── requirements.txt
└── docs/                           # esta documentación (MASTER_GUIDE + 0..9 + PLAN_MAESTRO)
```

### 2.2 Correspondencia 1-a-1 OptiFlightC → OptiBalloonC

Leyenda: **=** copiado literalmente (solo se cambian `MMS::` → `OB::` y las rutas `mms/` → `balloon/`). **≈** copiado y simplificado. **★** nuevo o reescrito. **✗** eliminado.

| OptiFlightC | OptiBalloonC | | Motivo |
|---|---|---|---|
| `include/mms/ocp/VarSpace.hpp` | `include/balloon/ocp/VarSpace.hpp` | = | Capa OCP genérica. |
| `include/mms/ocp/TimeGrid.hpp` | `include/balloon/ocp/TimeGrid.hpp` | = | Malla multifase de waypoints duros. |
| `include/mms/ocp/SparseTape.hpp` | `include/balloon/ocp/SparseTape.hpp` | = | Drivers dispersos de CppAD. |
| `include/mms/ocp/ConstraintSet.hpp`, `src/ocp/ConstraintSet.cpp` | ídem en `balloon/` | = | Bloques, JacWriter/HessWriter, `checkJacobian`. |
| `include/mms/ocp/Hessian.hpp`, `src/ocp/Hessian.cpp` | ídem | = | `LagrangianHessian` y su `check`. |
| `include/mms/ocp/Blocks.hpp`, `src/ocp/Blocks.cpp` | ídem | ≈ | Se quedan `PinBlock`, `DynamicsBlock`, `NfzBlock`, `GeoBlock` y `WpPosBlock`. Se quitan `HeadingBlock`, `DemBlock`, `WpAttBlock`, `WpSpeedBlock` y `AttitudeCols`: un globo no tiene rumbo, actitud ni velocidad aerodinámica controlable, y vuela muy por encima del terreno. |
| `include/mms/ocp/PointwiseAD.hpp` | `include/balloon/ocp/PointwiseAD.hpp` | ≈ | `ad::rho` llama a la ISA completa (`atmosphere::density`) y `ad::wind` tiene δ configurable. Se quita `windBody`, que no tiene sentido sin ángulos de actitud. |
| `include/mms/ocp/Envelopes.hpp` (`EnvelopeUF07`…) | `include/balloon/ocp/Envelopes.hpp` (`PumpPowerEnvelope`) | ★ | Misma forma de functor; la envolvente nueva es física del globo. |
| `include/mms/ocp/CostModel.hpp`, `src/ocp/CostModel.cpp` | ídem | ≈ | `DomainSoftCost` es literal. `CostModel` sustituye combustible por energía: $J_E = E_{N-1}-E_0$ es lineal, así que no aporta Hessiana. Se añade `calibrateFixed` con referencias utopía–nadir. |
| `include/mms/ocp/SetupUtils.hpp`, `src/ocp/SetupUtils.cpp` | ídem | ≈ | Se queda `planWaypointPhases` y `powerGate`; se quita el contexto DEM, la ventana de rumbo y el resampleo de controles. |
| `include/mms/dynamicsTemplated.hpp` | `include/balloon/models/dynamicsBalloon.hpp` | ★ | 4 estados y 1 control en lugar de los estados de vuelo del avión. |
| `include/mms/dynJacUF07.hpp` (`DynJacCppAD`) | `include/balloon/models/dynJacBalloon.hpp` | ≈ | Gemelo estructural: misma cinta de un paso, mismos `jacobianPattern`/`hessianPattern`/`StepTapeDerivs`. Las columnas se pasan como vectores y `nz`/`nu` salen de `kNz`/`kNu`. |
| `include/mms/physics.hpp` (atmósfera troposférica) | `include/balloon/models/atmosphere.hpp` | ★ | El globo vuela a 15–35 km: hacen falta las 4 capas ISA, escritas *CppAD-safe*. |
| `include/mms/aircraft.hpp`, `src/models/aircraft.cpp`, `data/*.json` | `include/balloon/models/balloonModel.hpp`, `src/models/balloonModel.cpp`, `data/loon_superpressure.json` | ★ | El vehículo se describe con envolvente y coeficientes energéticos. |
| `include/mms/windParametrization.hpp`, `src/models/windParametrization.cpp` | `include/balloon/models/windParametrization.hpp`, `src/models/…` | ≈ | Se añade `setHalfWidth()`. OptiFlightC usa δ = 5 m fijo; en estratosfera las capas miden kilómetros y δ = 150 m. |
| `src/models/geodetic.cpp`, `include/mms/geoUtils.hpp`, `mathUtils.hpp`, `runLog.hpp` | `src/models/geodetic.cpp`, `include/balloon/utils/…` | = | Utilidades (solo se corrigen dos *warnings*). |
| `src/models/constraints/{polyGrid,polyUtils,waypointUtils}.cpp` | `src/constraints/…` | ≈ | `waypointUtils` conserva solo los residuos de posición. |
| `src/models/constraints/{DEMGrid,DEMUtils}.cpp` | — | ✗ | No hay terreno a 20 km. |
| `include/mms/inputData.hpp` (parser incluido) | `include/balloon/io/inputData.hpp`, `src/io/readInput.cpp` | ≈ | Mismas claves JSON donde existen (`boundaries`, `constraints_def`, `NFZ`, `Geo`, `atmospheric_wind`, `control_time_fuel`, `beta_*`). Se añaden `initial_energy_kj` y `time_bounds_s`. |
| `include/mms/settings.hpp`, `src/models/readSettings.cpp` | `include/balloon/io/settings.hpp`, `src/io/readSettings.cpp` | ≈ | El bloque `optimization.IPOPT.*` es idéntico. Las penalizaciones del avión se sustituyen por `w_dvz`, `w_vz2` y `w_dz`. |
| `src/preprocessing/checkInput.cpp` | `src/io/checkInput.cpp` | ★ | Nuevo test de alcanzabilidad: ¿está $\overrightarrow{AB}$ dentro del cono de vientos? |
| `src/preprocessing/warmStart/hybridAstar/*` | `src/models/initialGuess.cpp` | ★ | Hybrid A\* usa cinemática de Dubins (radio de giro), que no aplica a un globo. Lo sustituye una búsqueda de capas que resuelve sistemas 2×2; ver [3.initial_guess.md](3.initial_guess.md). |
| `src/use_cases/usecase7/useCase7direct_UF.cpp` | `src/use_cases/balloonDirectOCP.cpp` | ★ | Mismo esqueleto en 8 pasos: datos, guess, VarSpace, cotas, coste, bloques, Hessiana, solve/salida. |
| `src/use_cases/{analytic,dubins,orbit,usecase5}`, `useCase7single.cpp`, `*_FC.cpp` | — | ✗ | Sin equivalente: el globo tiene un único caso de uso. |
| `include/mms/solver.hpp`, `src/solver/solver.cpp` | `include/balloon/solver.hpp`, `src/solver/solver.cpp` | ≈ | Se quitan los parámetros `InputData`/`N` y las sobrecargas globales. `SolverOutcome` añade `solve_time_s` y `objective`. Opciones IPOPT y variables `MMS_*` sin cambios. |
| `include/mms/status/*`, `src/postprocessing/*` | `src/io/outputWriter.cpp` (`RunSummary`) | ★ | El sistema de *status* multimódulo se reduce a un resumen JSON por ejecución. |
| `src/main.cpp` | `src/main.cpp` | ≈ | Misma CLI (`--input_path`, `--output_dir`, `--verbose`) más `--N`, `--hessian`, `--alpha` y `--no_wind_features`. |
| `tests/main_tests.cpp`, `ad_microbench*.cpp`, scripts Python | `tests/test_{models,derivatives,scenarios}.cpp` | ★ | Batería mínima por fases con su propio *framework*, sin dependencias externas. |
| `viewer/` (servidor web) | `viz/plot_balloon_3d.py` | ★ | HTML autocontenido con plotly; no necesita servidor. |

### 2.3 Las cuatro capas del código

```
 io/        JSON ↔ estructuras C++ (InputData, Settings, BalloonModel, RunSummary)
 models/    física pura y plantillada: atmosphere, viento, dynBalloon_t, initial guess
 ocp/       maquinaria de optimización genérica: variables, bloques, coste, derivadas
 use_cases/ UNA declaración: qué variables, qué cotas, qué coste, qué bloques → IPOPT
```

La regla es la misma que en OptiFlightC. **El caso de uso declara y la capa `ocp/` calcula.** `balloonDirectOCP.cpp` no contiene bucles de filas, factores de escala repetidos ni derivadas escritas a mano.

---

## 3. Cómo funciona por dentro, paso a paso

### 3.1 Recorrido trazado: de `main()` a IPOPT

Ejemplo: `./build/optiballoon --input_path cases/03_nfz_avoidance_3d.json --output_dir results/case03`.

| # | Dónde | Qué ocurre |
|---|---|---|
| 1 | [main.cpp](../src/main.cpp) | Lee los flags. Lee `settings.json` **del mismo directorio que el input** con `readSettings`. |
| 2 | [readInput.cpp](../src/io/readInput.cpp) | `input.json` → `InputData`. El viento se ordena, se desduplica y recibe un ancla en el suelo (0 m → 0 m/s). La altitud final `null` se guarda como `nullopt`, es decir, libre. |
| 3 | [main.cpp](../src/main.cpp) | Lee `data/<model_name>.json` → `BalloonModel` y copia `wind_smooth_half_width_m` al perfil con `in.wind.setHalfWidth`. Así la evaluación `double` y la cinta AD usan el **mismo δ**. |
| 4 | `transformInputDataToNed` | Convierte A, B, waypoints y vértices de NFZ/GEO a NED con origen en A. Imprime la tabla START/END. |
| 5 | [checkInput.cpp](../src/io/checkInput.cpp) | Comprueba la envolvente, N ≥ 5, E0 y la **alcanzabilidad**: si $\overrightarrow{AB}$ no está en el cono de vientos, el programa termina con código 1 antes de llamar a IPOPT. También comprueba que A y B no estén dentro de una NFZ dura. |
| 6 | `balloonDirectOCP()` → constructor `BalloonOCP` | Declara el problema en los 7 pasos siguientes (3.2). |
| 7 | `BalloonOCP::solve` | `solve_problem(x0, lb, ub, gl, gu, cost, grad, cs.evalFn(), cs.jacobianFn(), …, &lag.fn(), nnz)`. |
| 8 | [solver.cpp](../src/solver/solver.cpp) | El `TNLP` de IPOPT redirige `eval_f`, `eval_grad_f`, `eval_g`, `eval_jac_g` y `eval_h` a CostModel, ConstraintSet y LagrangianHessian. |
| 9 | `trajectory()` / `summarize()` | Desescala la solución, calcula la tabla de nodos (lat/lon, viento, potencia, ρ, T, P) y el `RunSummary` con violación máxima, holgura a la NFZ y desglose del coste. |
| 10 | [outputWriter.cpp](../src/io/outputWriter.cpp) | Escribe `trajectory.json`, `trajectory.csv` y copia el input. Código de salida 0 si converge y 2 si no. |

### 3.2 La declaración del OCP (`balloonDirectOCP.cpp`)

```
 ┌───────────────┐   ┌────────────────────┐   ┌──────────────────────────────┐
 │ 1 Datos misión│──►│ 2 Initial guess    │──►│ 3 VarSpace                   │
 │ p0, pf, D,    │   │ buildInitialGuess  │   │ tf | v_z(N) | x | y | z | E  │
 │ polyGrid NFZ  │   │ (layer_mix)        │   │ escalas S_tf S_vz S_xy S_z S_E│
 └───────────────┘   └────────────────────┘   └──────────────┬───────────────┘
                                                             ▼
 ┌───────────────┐   ┌────────────────────┐   ┌──────────────────────────────┐
 │ 7 Lagrangian- │◄──│ 6 ConstraintSet    │◄──│ 4 Cotas + x0 (unidades       │
 │   Hessian     │   │ NFZ·GEO·WP·Dyn·Pin │   │   reales) → vs.toScaled      │
 │ (cs + cost)   │   │ ·PumpPower         │   │ 5 CostModel (α, refs, β)     │
 └───────────────┘   └────────────────────┘   └──────────────────────────────┘
```

**Paso 3: vector de decisión y escalado.** IPOPT ve $x_s = x_{\text{real}}/\text{escala}$:

| Bloque | Tamaño | Escala | Valor típico (caso 01) |
|---|---|---|---|
| `tf` (+ `tfx` por fase) | 1 (+P−1) | $S_{tf}$ = duración del guess | 6500 s |
| `vz` | N | $S_{vz}$ = `vz_max_mps` | 1,5 m/s |
| `x`, `y` | N + N | $S_{xy} = L_{\text{ref}} = \max(\lVert B-A\rVert, 1000)$ | 77,2 km |
| `z` | N | $S_z$ = 1000 m | km |
| `E` | N | $S_E = \max(E_{\text{utopía}}, 1)$ | energía mínima estimada por la búsqueda de capas |
| `s` | nº de waypoints | 1 | — |

Con N = 80 salen 401 variables: 1 + 5·80.

**Paso 4: cotas.**
- $t_f \in [\,t_{f,\min}$ o $0{,}05\,t_{f,\text{guess}},\; t_{f,\max}$ o $20\,t_{f,\text{guess}}\,]$.
- $|v_z| \le v_{z,\max}$.
- $x, y$ en una caja de $\pm 3L_{\text{ref}}$ alrededor de A y B.
- $z \in [-h_{\max}, -h_{\min}]$.
- $E \in [E_0, E_{\max}]$.

**Paso 5: coste** ([CostModel.cpp](../src/ocp/CostModel.cpp)):
- Las referencias $T_{\text{ref}}$ y $E_{\text{ref}}$ son los **rangos utopía–nadir** de la búsqueda de capas. No dependen de α ni de N (§5.2).
- Las penalizaciones de suavidad y magnitud (`dvz`, `vz2`, `dz`) se ponderan con $k\,\beta^\gamma$, donde $k = \text{share}/(1-\text{share})$. Es el mismo *mapping* que UC-OP-UF-07.

**Paso 6: bloques, en orden de filas.**

| Bloque | Filas (caso 03, N=100) | Derivadas |
|---|---|---|
| `NfzBlock` (NFZ duras) | 100 (una por nodo y NFZ) | analíticas (distancia con signo suave), copiadas de OptiFlightC |
| `GeoBlock`, `WpPosBlock` | 0 en los casos de ejemplo | analíticas |
| `DynamicsBlock` | 4·(N−1) = 396 | **CppAD**: `DynJacBalloon` + `SparseTape` |
| `PinBlock "Final"` | 2 (x, y), +1 si se fija $h_f$ | lineales |
| `PinBlock "Initial"` | 4 (x, y, z, E) | lineales |
| `PointwiseADBlock<PumpPowerEnvelope>` | N = 100 | **CppAD** |
| **Total** | **602** | Jacobiana: 2386 no nulos; Hessiana: 598 |

**Paso 7.** `LagrangianHessian` recorre el coste y cada bloque con el protocolo de dos pasadas de `HessWriter`: primero la estructura, después los valores. Fusiona los pares (fila, col) duplicados y entrega a IPOPT el triángulo inferior de $\sigma\nabla^2 f + \sum_i \lambda_i \nabla^2 g_i$.

### 3.3 Cómo fluyen los datos en una iteración de IPOPT

```
 IPOPT x_s ──► CostModel.value / gradient  (lineal en tf y E; cuadrático en penalizaciones)
          ├──► ConstraintSet.eval          ─► DynamicsBlock: defecto trapezoidal con dynBalloon_t<double>
          │                                 ─► PumpPower: PumpPowerEnvelope con double
          ├──► ConstraintSet.jacobian      ─► DynamicsBlock → DynJacBalloon.jacobianInto(xs, k, …)
          │                                       └─ StepTapeDerivs → SparseTape (coloreado, 1 barrido)
          │                                 ─► PointwiseADBlock → SparseTape de su propia cinta
          └──► LagrangianHessian.values     ─► CostModel.hessian (constantes de las penalizaciones)
                                            ─► DynamicsBlock.hessian → DynJacBalloon.hessianInto(w = λ_k)
                                            ─► PointwiseADBlock.hessian (λ del nodo)
                                            ─► NfzBlock.hessian (analítica)
```

Puntos clave:

1. **Una sola función física.** `dynBalloon_t<T>` se escribe una vez. Con `T = double` da el residuo que ve IPOPT y con `T = CppAD::AD<double>` da la cinta que se deriva. Las derivadas son **exactas para el mismo residuo**, sin desfase posible.
2. **Una cinta por paso, reutilizada N−1 veces.** `DynJacBalloon::build` graba **un** paso trapezoidal con 11 entradas `[tf | z_k(4) | u_k(1) | z_{k+1}(4) | u_{k+1}(1)]` y 4 salidas. Para cada k, `fillInputs` copia las 11 columnas escaladas y la cinta devuelve una Jacobiana de 4×11 y una Hessiana de 11×11.
3. **Patrones estructurales.** `ForSparseJac` y `RevSparseHes` calculan una sola vez qué entradas pueden ser no nulas. El número y el orden de las llamadas `add()` nunca dependen de x, que es lo que exige IPOPT.
4. **El escalado está en un solo sitio.** `VarSpace::real(xs, col)` y `vs.scale(col)` aplican la regla de la cadena. Ningún bloque repite factores de escala a mano.

### 3.4 Por qué con Hessiana exacta las iteraciones casi no dependen de N

Datos reales con `--N` en los casos 01 y 03 (α = 0):

| N | Variables | Iter. caso 01 | CPU caso 01 | Iter. caso 03 | CPU caso 03 |
|---|---|---|---|---|---|
| 40 | 201 | 21 | 0,020 s | 28 | 0,024 s |
| 80 | 401 | 28 | 0,041 s | 20 | 0,026 s |
| 160 | 801 | 31 | 0,076 s | 26 | 0,078 s |
| 320 | 1601 | 29 | 0,140 s | 14 | 0,066 s |

Las iteraciones se mantienen en el rango 14–31 aunque el problema crece 8 veces, y el tiempo crece de forma **aproximadamente lineal**. Hay tres razones:

1. **Independencia de malla del método de Newton.** El NLP discreto es una aproximación consistente de un problema continuo. Con la Hessiana exacta, el paso de Newton del problema discreto aproxima el paso de Newton del problema continuo, y la región de convergencia cuadrática no se encoge al refinar la malla (*mesh independence principle*, Allgower et al., 1986). Por eso el número de iteraciones lo fija la **física**: cuántas capas hay que visitar y qué restricciones están activas. La resolución no influye.
2. **El coste por iteración es O(N).** La Hessiana del Lagrangiano es **diagonal por bloques**: cada paso k solo acopla los nodos k y k+1, más la columna `tf`. `SparseTape` colorea las 11 columnas de la cinta de un paso y calcula su Hessiana en unos pocos barridos, siempre los mismos para cualquier N. MUMPS factoriza una KKT en banda en tiempo prácticamente lineal.
3. **Contraste con L-BFGS.** Una cuasi-Newton de memoria limitada (25 pares) solo captura una curvatura de rango bajo en un espacio de dimensión 5N. Con N = 80, caso 01: **102 iteraciones y 0,51 s**, frente a 28 iteraciones y 0,04 s con Hessiana exacta. En el caso 03 L-BFGS solo llega a `Solved_To_Acceptable_Level` tras 149 iteraciones (0,92 s). El experimento 5 (§5.3) lo muestra en directo.

La no linealidad del problema está en $W(h)$, el viento en función de la altitud, y en $\sqrt{v_z^2+\varepsilon^2}$. Ambas están dentro de la cinta. Por eso la Hessiana exacta es decisiva: la curvatura que importa (cómo cambia la deriva horizontal al cambiar de capa) es justo la que L-BFGS tarda decenas de iteraciones en aprender.

---

## 4. Cómo editar el código (recetas)

> Regla de oro: **después de cada cambio, `./build/tests derivatives`**. Si `checkJacobian` o `LagrangianHessian::check` dan algo distinto de 0, el cambio está mal aunque IPOPT llegue a converger.

### Receta 1: añadir un estado o un control (Nivel 1 → Nivel 2)

Objetivo: pasar del modelo cinemático (donde $v_z$ es el control) al modelo dinámico de [5.physics_and_atmosphere.md §5](5.physics_and_atmosphere.md). El nuevo estado es $w$, la velocidad vertical relativa al aire, y el nuevo control es la sustentación neta $u = \Delta L$ [N]:

$$
\dot z = w + W_z,\qquad \dot w = \frac{-u - \tfrac12\rho(h)\,C_DA\; w\sqrt{w^2+\varepsilon^2}}{m + \tfrac12\rho(h) V},\qquad \dot E = P_{av} + c_1\sqrt{w^2+\varepsilon^2} + c_2 w^2
$$

Ficheros y líneas que hay que tocar, en este orden:

1. **[dynamicsBalloon.hpp](../include/balloon/models/dynamicsBalloon.hpp)**:
   - Líneas 39–43: `kNz = 5`. Enum de estados `{ SX, SY, SZ, SW, SE }` (mueve E al final para no cambiar más índices) y enum de controles `{ UL = 0 }`.
   - Función `dynBalloon_t` (línea 61): calcula `rho = atmosphere::density(h)` (ya es plantilla y *CppAD-safe*), usa `ad::smoothAbs(w, b.eps_vz_mps)` y devuelve 5 componentes. Solo funciones plantilla, ningún `if` sobre valores T ([7.guidelines.md](7.guidelines.md)).
   - `balloonPower_t` y `pumpPower_t` reciben `w` en lugar de `v_z`.
2. **[balloonModel.cpp](../src/models/balloonModel.cpp)**, línea 34: acepta `level == 2`. `mass_kg`, `volume_m3` y `cd_area_m2` ya se leen de `data/*.json`.
3. **[dynJacBalloon.hpp](../include/balloon/models/dynJacBalloon.hpp)**: no requiere ningún cambio. `n = 1 + 2(kNz + kNu)` y los bucles salen de `kNz`/`kNu`. Revisa solo el punto de grabación (línea 64): debe dejar $h$ dentro del dominio de la ISA.
4. **[balloonDirectOCP.cpp](../src/use_cases/balloonDirectOCP.cpp)**:
   - Cabecera `Idx` ([balloonDirectOCP.hpp:53](../include/balloon/balloonDirectOCP.hpp#L53)): añade `w`. El control `vz` pasa a llamarse `u`.
   - Líneas 105–118 (VarSpace): `idx_.w = vs_.addBlock(N, S_w)` con `S_w = vz_max`, y el bloque del control con `S_u` ≈ $m g \cdot 10^{-2}$.
   - Líneas 136–141 (cotas): $|w| \le v_{z,\max}$ y $|u| \le u_{\max}$.
   - Líneas 146–153 (x0): `x0_[idx_.w+i]` = $v_z$ del guess; `x0_[idx_.u+i]` = 0, es decir, equilibrio.
   - Línea 200: `z_cols{idx_.x, idx_.y, idx_.z, idx_.w, idx_.E}`. Línea 202: escalas `{S_xy, S_xy, S_z, S_w, S_E}`.
   - Línea 227: añade `.pin(idx_.w, 0.0, S_w)` al pin inicial.
   - Líneas 172–174 (penalizaciones): cambia `"dvz"`/`"vz2"` por las equivalentes sobre `idx_.u` (o `idx_.w`).
   - Línea 233 (PumpPower): la entrada pasa a ser `idx_.w`.
   - `trajectory()` (líneas 250–273): rellena el nuevo campo del nodo.
5. **[outputWriter.hpp](../include/balloon/io/outputWriter.hpp)**, línea 19 (`TrajectoryNode`), y **[outputWriter.cpp](../src/io/outputWriter.cpp)**, líneas 58–61 (JSON) y 98–101 (cabecera y fila CSV): añade `w_mps` y `lift_n`.
6. **[initialGuess.cpp](../src/models/initialGuess.cpp)**, línea 149: el guess ya produce `vz`, que sirve como guess de `w`. Si quieres un guess de `u`, derívalo de $\dot w$.
7. **Verificación**: `cmake --build build -j && ./build/tests`. `test_derivatives` vuelve a comprobar los 3 casos con el nuevo modelo sin cambiar nada en los tests. `models.balloon_model_and_dynamics` fallará a propósito porque comprueba el Nivel 1: actualízalo.

Lo que **no** hay que tocar: `DynamicsBlock`, `ConstraintSet`, `LagrangianHessian`, `SparseTape` y `solver.cpp`. La Jacobiana y la Hessiana de la nueva dinámica salen solas de la cinta.

### Receta 2: añadir una restricción por nodo con `PointwiseADBlock<F>`

Ejemplo: mantener la **densidad del aire** dentro de un rango, una forma habitual de expresar la envolvente de flotación de un globo de superpresión: $\rho_{\min} \le \rho(h_k) \le \rho_{\max}$ en cada nodo.

1. Escribe el functor en [Envelopes.hpp](../include/balloon/ocp/Envelopes.hpp):

```cpp
// ρ_min ≤ ρ(h) ≤ ρ_max  [kg/m³].  Input: z [m] (NED, h = −z).
struct DensityEnvelope {
    static constexpr int n_in = 1, n_out = 1;
    double rho_min, rho_max;

    template <class T>
    void operator()(const T* in, T* out) const {
        out[0] = ad::rho(-in[0]);          // ISA 0–47 km, plantillada (PointwiseAD.hpp)
    }
    std::array<double, 1> lo() const { return {rho_min}; }
    std::array<double, 1> hi() const { return {rho_max}; }
};
```

2. Regístrala en [balloonDirectOCP.cpp](../src/use_cases/balloonDirectOCP.cpp), junto a `PumpPower` (≈ línea 234):

```cpp
const ocp::DensityEnvelope denv{0.05, 0.12};
cs_.add<ocp::PointwiseADBlock<ocp::DensityEnvelope>>(
    "Density", vs_, N, std::array<int, 1>{idx_.z}, denv, denv.lo(), denv.hi());
```

3. Ya está. El constructor de `PointwiseADBlock` graba la cinta y calcula los patrones de Jacobiana (`ForSparseJac`) y de Hessiana (`RevSparseHes`). `eval`, `jacobian` y `hessian` aplican las escalas de `VarSpace`, y `LagrangianHessian` recoge el bloque automáticamente.

Reglas del functor:
- Las entradas están en **unidades reales**.
- Con varias entradas, `n_in = k` y `in_cols = {idx_.z, idx_.vz, …}`. El nodo k lee `in_cols[j] + k`.
- Nada de `if` sobre valores: usa `ad::condGt`, `ad::maxT` o `ad::clampT`.
- `lo = -1e19` significa «sin cota» para IPOPT.

Verifica con `./build/tests derivatives`. El bloque aparece por nombre en los mensajes de `[JAC-CHECK]`.

### Receta 3: modificar la función objetivo en `CostModel`

**a) Cambiar el recurso minimizado (energía de ballonet → masa de lastre o de helio).** `CostModel` recibe la columna del recurso (`E_col`) y minimiza $J_R = R_{N-1} - R_0$. Para minimizar lastre:

1. Añade un estado $M_b$ (Receta 1) con su ley, por ejemplo $\dot M_b = k_b\,\text{softplus}(-v_z)$: el lastre se suelta para subir. Usa `ad::smoothAbs` en lugar de `max` para que la Hessiana exista en todas partes.
2. En [balloonDirectOCP.cpp:170](../src/use_cases/balloonDirectOCP.cpp#L170), construye el coste con esa columna: `cost_.emplace(N, idx_.tf, idx_.Mb, alpha, dt_nom)`.
3. Referencias: en la línea 175, `calibrateFixed(T_ref/S_tf, Mb_ref/S_Mb)`. Saca `Mb_ref` de la búsqueda de capas añadiendo su estimación en `energyOf` ([initialGuess.cpp](../src/models/initialGuess.cpp)), o usa `calibrate(x0, fallback)`, que normaliza con el valor en x0.
4. El gradiente y la Hessiana no cambian: el término sigue siendo **lineal** en el vector de decisión. La no linealidad está en la dinámica y la deriva CppAD.

Esta es la técnica general: **llevar cualquier coste integral $\int \ell(x,u)\,dt$ a un estado acumulado** (forma de Mayer). Así el coste sigue siendo lineal y la Hessiana la calcula la cinta.

**b) Añadir una penalización cuadrática** sobre un bloque de variables: una línea en [balloonDirectOCP.cpp:172-174](../src/use_cases/balloonDirectOCP.cpp#L172-L174).

```cpp
cost_->smoothness("dE", idx_.E, 1e-3, G::State);    // Σ (ΔE)²/dt_nom
cost_->magnitude ("h2", idx_.z, 1e-4, G::State);    // Σ z̄²·dt_nom
```

`value`, `gradient`, `hessian` y `breakdown` se generan de la misma lista de términos, así que el gradiente no se puede desincronizar. El peso efectivo es `w·k·β^γ` del grupo correspondiente.

**c) Un término no lineal que no admite forma de Mayer.** Hay que implementarlo en tres sitios coherentes: `CostModel::value`, `gradient` y `hessian`, este último con `HessWriter` y las mismas llamadas `add()` en ambas pasadas. Toma como plantilla `DomainSoftCost::hessian`. La Receta 4 es obligatoria en este caso.

### Receta 4: verificar los cambios con `checkJacobian()` y `LagrangianHessian::check()`

1. **Batería automática**: `./build/tests derivatives` hace lo siguiente.
   - Compara la cinta de la dinámica con diferencias finitas de `dynBalloon_t<double>`.
   - En los 3 casos (N = 12), en x0 y en un punto perturbado, comprueba que `cs.checkJacobian(x, 1e-6, 1e-4)` y `lag.check(x, σ=1, λ genérico)` devuelven **0**.
   - Comprueba que los drivers dispersos y densos coinciden hasta el redondeo.

   Salida esperada:
   ```
   [JAC-CHECK] OK (238 non-zeros, 61 columns)
   [HESS-CHECK] OK, mismatches: 0 (70 non-zeros, 61 columns)
   ```
2. **En un caso propio**: en `cases/settings.json` pon `"checks": {"jacobian": true, "hessian": true}` y ejecuta con `--N 12`. `balloonDirectOCP()` corre ambos checks en x0 antes de resolver. Con N grande también funciona, pero es lento: hay 2n evaluaciones.
3. **El check de IPOPT**: `MMS_DERIVATIVE_TEST=1 ./build/optiballoon …` activa `derivative_test = second-order` de IPOPT. Es útil como segunda opinión.
4. **Leer un fallo**:
   - `[JAC-CHECK] Dynamics[37] col 212 (MISSING from pattern)` significa que el patrón estructural no cubre una entrada no nula. Suele deberse a un `if` sobre un valor AD, que se graba solo con una rama.
   - Un valor erróneo **dentro** del patrón suele ser un factor de escala o una regla de la cadena.
   - Con `MMS_SPARSE_AD=0` se usan los drivers densos. Si así pasa y con los dispersos no, el patrón de Hessiana es demasiado pequeño y el coloreado mezcla columnas.
5. **Para un bloque nuevo, añade un test**: copia `checkCase()` de [test_derivatives.cpp](../tests/test_derivatives.cpp) y activa el bloque con un input que lo ejercite. Por ejemplo, `strictness = 0.7` en la NFZ ejercita `DomainSoftCost`.

---

## 5. Cómo jugar con el optimizador (experimentos para la charla)

### 5.1 Crear un escenario en 2 minutos

Copia `cases/01_wind_shear_basic.json` y edita solo estas claves (referencia completa en [1.input_output.md](1.input_output.md)):

```jsonc
{
  "case_name": "mi_caso",
  "model_name": "loon_superpressure",          // data/<model_name>.json
  "N": 80,
  "control_time_fuel": 0.0,                    // α: 0 = mínimo tiempo, 1 = mínima energía
  "beta_control": 0.5,                         // suavidad de v_z
  "boundaries": {
    "start": { "coord": { "lat": 41.40, "lon": 2.16, "alt": 18000.0 } },
    "end":   { "coord": { "lat": 41.90, "lon": 2.80, "alt": null } }   // null = altitud final libre
  },
  "atmospheric_wind": [                        // [W_Norte, W_Este, W_Abajo] en m/s
    { "alt": 17500.0, "wind_speed": [0.0, 18.0, 0.0] },
    { "alt": 18500.0, "wind_speed": [0.0, 18.0, 0.0] },
    { "alt": 20500.0, "wind_speed": [20.0, 0.0, 0.0] },
    { "alt": 21500.0, "wind_speed": [20.0, 0.0, 0.0] }
  ],
  "constraints_def": { "intermediate_points": [], "NFZ": [], "Geo": [] }
}
```

Reglas prácticas:
- **Las capas son mesetas**: pon dos puntos con el mismo viento separados ≥ 1 km. Entre mesetas el perfil se interpola y se suaviza con δ.
- **Alcanzabilidad**: B tiene que estar «entre» dos vientos disponibles, separados menos de 180°. Si no, `checkInput` aborta con un mensaje explícito.
- **NFZ**: un prisma son 8 vértices `[lat, lon, alt]` (4 abajo y 4 arriba). `strictness` 1 hace la zona dura (restricción) y un valor en (0, 1) la hace blanda (coste).
- `settings.json` se busca **junto al input**: guarda tus casos en `cases/` o copia `settings.json` a su carpeta.

Ejecuta y visualiza:

```bash
./build/optiballoon --input_path cases/mi_caso.json --output_dir results/mi_caso
.venv/bin/python viz/plot_balloon_3d.py results/mi_caso --show
```

### 5.2 Cinco experimentos para la charla

**Experimento 1: wind-surfing básico** (caso 01).

```bash
./build/optiballoon --input_path cases/01_wind_shear_basic.json --output_dir results/case01
.venv/bin/python viz/plot_balloon_3d.py results/case01
```

- B está al NE (55,9 km N y 53,3 km E). Ninguna capa sopla hacia el NE.
- El optimizador se queda en la capa Este de 18 km unos 0,5 h y sube a 1,33–1,35 m/s, el límite de la bomba, hasta la capa Norte de 21 km. Llega a B en **6509 s (1,81 h)** con **4719 kJ**.
- Resultado: 28 iteraciones, 0,04 s. La planta es una «L» casi perfecta.
- Mensaje para la charla: el único mando es la altitud, y aun así se llega a cualquier punto del cono de vientos.

**Experimento 2: frente de Pareto α ∈ [0, 1]** (caso 02).

```bash
scripts/run_pareto.sh                       # α = 0, 0.25, 0.5, 0.75, 1
.venv/bin/python viz/plot_balloon_3d.py --compare results/02_pareto_time_energy_a0 \
    results/02_pareto_time_energy_a0.5 results/02_pareto_time_energy_a1
```

| α | $t_f$ [s] | $E_f$ [kJ] | Iter. | Estrategia |
|---|---|---|---|---|
| 0 | 5872 | 6445 | 12 | baja a 18 km (Este, 22 m/s) y sube a 21 km (Norte, 22 m/s) a máxima velocidad |
| 0,25 | 6041 | 4501 | 15 | capas más cercanas (18,5 → 20,6 km), ascenso más lento |
| 0,5 | 6807 | 3406 | 10 | compromiso: 18,7 → 20,5 km a 0,82 m/s |
| 0,75 | 12013 | 1083 | 5 | se queda en la capa lenta y directa de 19,5 km (≈ 6,4 m/s hacia B) |
| 1 | 12013 | 1083 | 5 | ídem: no gasta energía de bomba |

- El frente es monótono: $t_f$ sube y $E_f$ baja al aumentar α.
- El reparto es uniforme gracias a la **normalización utopía–nadir**: $T_{\text{ref}} = T(\text{más barato}) - T_{\min}$ y $E_{\text{ref}} = E(\text{más rápido}) - E_{\min}$. Con la normalización ingenua ($T/T_{\min}$, $E/E_{\min}$), cualquier α ≥ 0,2 elegía ya la capa lenta.

**Experimento 3: evasión de NFZ cambiando el orden de las capas** (caso 03 frente al caso 01).

```bash
./build/optiballoon --input_path cases/03_nfz_avoidance_3d.json --output_dir results/case03
.venv/bin/python viz/plot_balloon_3d.py results/case03
```

- La NFZ (15–23,5 km de altura) tapa la esquina SE de la «L» del caso 01. La única forma de pasarla es rodearla.
- El *initial guess* lo detecta y lo imprime: `layer_mix: 21000 m for 1241 s -> 18000 m for 1392 s … [30 better schedules crossed a hard NFZ]`. Es decir, **primero Norte y luego Este**.
- IPOPT converge en 29 iteraciones: $t_f$ = 7159 s, solo un 10 % más que sin NFZ, y una holgura mínima a la NFZ de 24,2 km.
- Con α = 0,5, la solución más barata pasa **rozando** la NFZ: holgura de 500 m, exactamente el `avoidance_buffer_m`, con la restricción activa. Son 13 iteraciones, 14656 s y 3218 kJ.

**Experimento 4: efecto de la suavidad del viento** (`wind_smooth_half_width_m`, es decir, el `max_half_width_m` de `evalSmoothWindProfile`).

Edita `data/loon_superpressure.json` (o una copia en otro directorio de trabajo) y repite los casos 01 y 03:

| δ (fichero) | δ efectivo | Iter. 01 | $t_f$ 01 | Iter. 03 | $t_f$ 03 |
|---|---|---|---|---|---|
| 5 m (valor de OptiFlightC) | 5 m | 36 | 6420 s | **104** | 7089 s |
| 50 m | 50 m | 25 | 6435 s | 15 | 7101 s |
| 150 m (por defecto) | 150 m | 28 | 6509 s | 29 | 7159 s |
| 300 m | 150 m | 21 | 6509 s | 28 | 7159 s |
| 450 m | 150 m | 31 | 6509 s | 14 | 7159 s |

- Con δ pequeño el perfil es casi lineal a trozos y su curvatura está concentrada en ±5 m alrededor de cada nudo. Los pasos de Newton «rebotan» entre capas: 104 iteraciones en el caso 03.
- Con δ = 50–150 m la convergencia es rápida y la física apenas cambia: $t_f$ varía un 1,4 %. El valor por defecto de 150 m sesga ligeramente las mesetas (unos 0,26 m/s en una meseta de 1 km).
- El δ efectivo se **satura** en $0{,}15 \cdot \min(\text{tramo})$ = 150 m para tramos de 1000 m. Por encima de ese valor el fichero no cambia nada, como muestran las filas de 300 y 450 m.
- Mensaje para la charla: el suavizado $C^\infty$ es un compromiso numérico entre fidelidad al perfil y convergencia de Newton.

**Experimento 5: Hessiana exacta frente a L-BFGS.**

```bash
for h in exact lbfgs; do for N in 40 80 160 320; do
  ./build/optiballoon --input_path cases/01_wind_shear_basic.json --output_dir results/h_${h}_$N --N $N --hessian $h | grep "iterations /"
done; done
```

| Caso (N = 80) | Hessiana | Estado | Iter. | CPU |
|---|---|---|---|---|
| 01 | exacta | Solve_Succeeded | 28 | 0,04 s |
| 01 | L-BFGS | Solve_Succeeded | 102 | 0,51 s |
| 03 | exacta | Solve_Succeeded | 29 | 0,05 s |
| 03 | L-BFGS | Solved_To_Acceptable_Level | 149 | 0,92 s |

Con la tabla de §3.4 se ve que las iteraciones con Hessiana exacta son casi constantes en N. L-BFGS es 4–5 veces más lento en iteraciones y unas 13–18 veces en tiempo, y en el caso 03 no alcanza la tolerancia estricta.

---

## 6. Diagnóstico rápido (*troubleshooting*)

| Síntoma | Causa probable | Qué hacer |
|---|---|---|
| `checkInput ERROR: target direction A->B is NOT inside the cone of the winds…` | Ningún par de vientos de la envolvente «abraza» la dirección de B. | Añade una capa con viento hacia el otro lado de $\overrightarrow{AB}$, amplía `alt_min_m`/`alt_max_m` o mueve B. Sin esto IPOPT terminaría en `Infeasible_Problem_Detected`. |
| `Infeasible_Problem_Detected` con el cono correcto | `tf_max` demasiado pequeño; una NFZ que bloquea todas las capas útiles; altitud final fijada fuera de la capa. | Quita `time_bounds_s`, deja `alt` final en `null` y comprueba en el log del guess si dice `[every schedule crosses a hard NFZ…]`. |
| `Infeasible_Problem_Detected` con `strategy: linear` | El arranque en línea recta A→B a altitud constante no está cerca de ninguna solución con varias capas. Ejemplo: caso 03 con `linear`, 522 iteraciones y fallo. | Usa `layer_mix`, que es el valor por defecto. |
| Muchas iteraciones (> 100) o oscilaciones entre capas | δ del viento muy pequeño (experimento 4); α = 1 con mesetas largas (caso 01, α = 1: 146 iteraciones, porque el coste es casi plano en $t_f$). | Sube `wind_smooth_half_width_m` a 50–150 m, sube `beta_control` (más suavidad) o baja `tol` a 1e-5. |
| `Solved_To_Acceptable_Level` | Se cumplió `acceptable_tol` pero no `tol`. Habitual con L-BFGS. | Usa `hessian_approximation: "exact"`; revisa el escalado si has añadido variables. |
| `Maximum_CpuTime_Exceeded` | N muy grande con L-BFGS, o checks activados con N grande. | `max_cpu_time` en settings; `checks` solo con N ≈ 12. |
| La trayectoria «tiembla» en las mesetas | Penalización de suavidad baja. | `beta_control` → 0,8–1,0, o `w_dvz` más alto. |
| `checkJacobian` o `check` ≠ 0 tras un cambio | Un `if` sobre valores AD, un factor de escala o un patrón incompleto. | Receta 4, punto 4. |
| Energía final > 0 aunque el globo «no se mueva» | El suelo $c_1\varepsilon$ de $\sqrt{v_z^2+\varepsilon^2}$ cuesta 0,04 kW **siempre**: unos 480 kJ en 12 000 s. | Es el modelo, no un error. Ver [5.physics_and_atmosphere.md](5.physics_and_atmosphere.md) para la variante $\sqrt{v_z^2+\varepsilon^2}-\varepsilon$. |
| `Cannot open balloon model file: data/…` | `optiballoon` busca `data/` relativo al **directorio actual**. | Ejecuta desde la raíz del repositorio. |
| Los tests de escenarios fallan solo en Debug | Criterios de iteraciones/tiempo; Debug es bastante más lento (sin `-O3`), aunque converge igual. | Los criterios de iteraciones están calibrados para Release (`CMAKE_BUILD_TYPE=Release`). |

---

## 7. Índice de la documentación

| Documento | Contenido |
|---|---|
| [0.examples.md](0.examples.md) | Los 6 escenarios: comandos, métricas reales e interpretación física. |
| [1.input_output.md](1.input_output.md) | Esquema de `input.json`, `data/*.json`, `trajectory.json` y `trajectory.csv`. |
| [2.use_cases.md](2.use_cases.md) | Formulación matemática del OCP y comparación con UC-OP-UF-07. |
| [3.initial_guess.md](3.initial_guess.md) | Búsqueda de capas `layer_mix`, por qué no Hybrid A\* y mínimos locales. |
| [4.settings.md](4.settings.md) | Referencia de `cases/settings.json`. |
| [5.physics_and_atmosphere.md](5.physics_and_atmosphere.md) | Física del globo, ISA 0–47 km, viento $C^\infty$, Nivel 2. |
| [6.verification_system.md](6.verification_system.md) | `checkJacobian`, `LagrangianHessian::check`, `MMS_SPARSE_AD`, tests. |
| [7.guidelines.md](7.guidelines.md) | Convenciones, functores *CppAD-safe*, escalado. |
| [8.optimizer_pipeline.md](8.optimizer_pipeline.md) | Diagrama del pipeline completo. |
| [9.build_and_cli_reference.md](9.build_and_cli_reference.md) | Dependencias, compilación, CLI, variables de entorno, visualizador. |
| [PLAN_MAESTRO.md](PLAN_MAESTRO.md) | Plan de arquitectura y reciclaje original. |
