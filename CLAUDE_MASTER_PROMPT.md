# SUPER PROMPT MAESTRO PARA CLAUDE — Construcción completa de `OptiBalloonC`

> **Cómo usar este fichero**: Abre Claude Code dentro de `/home/pablo_urioste/projects/OptiBalloonC` y dile simplemente:
> *"Lee y ejecuta íntegramente `CLAUDE_MASTER_PROMPT.md` paso a paso, verificando cada fase antes de pasar a la siguiente, hasta dejar el repositorio compilando, los tests en verde, la visualización lista y toda la documentación profesional en `docs/` generada."*

---

## 0. Contexto, objetivo y filosofía del proyecto

Vas a construir **`OptiBalloonC`**, un optimizador de trayectorias 3D en C++17 para **globos estratosféricos navegables** (tipo *Project Loon / Aerostar / globos sonda de gran altitud*, operando en la estratosfera entre **15 km y 35 km** de altitud).

Este repositorio nace como **hermano paralelo, limpio y simplificado** de **`/home/pablo_urioste/projects/OptiFlightC`**.

### Regla de oro de arquitectura
**NO reinventes la rueda.** Debes **reutilizar y espejar la arquitectura exacta** de `OptiFlightC` (especialmente su capa `MMS::ocp`: `VarSpace`, `TimeGrid`, `SparseTape`, `ConstraintSet`, `LagrangianHessian`, `PointwiseADBlock`, `Blocks`, `CostModel`, `windParametrization`, `polyGrid`, `geoUtils` y `solver.cpp` con IPOPT + CppAD + Qhull).

El objetivo es que cualquier persona que conozca `OptiFlightC` se sienta inmediatamente en casa en `OptiBalloonC`, pero disfrutando de:
- Un código 100 % limpio (cero referencias a aviones, BADA, actitud, alerones, Dubins ni Hybrid A*).
- Una dinámica mucho más sencilla y elegante que demuestra un fenómeno fascinante para charlas técnicas: **un globo sin propulsión horizontal que solo controla su altitud para «surfear» capas de viento con cizalladura (*stratospheric wind-surfing*)**, logrando ir de un punto $A$ a un punto $B$ y esquivar NFZs en **mínimo tiempo** y/o **mínimo consumo energético**.
- **Documentación profesional de primer nivel** en `docs/`, con el mismo paralelismo estructural que `OptiFlightC/docs/` más un **Manual Maestro (`docs/MASTER_GUIDE.md`)** exhaustivo que explique dónde está cada cosa, cómo funciona el código internamente, cómo editarlo y cómo jugar con él.

---

## 1. Rutas y entorno

- **Repositorio origen (SOLO LECTURA, NO MODIFICAR NUNCA)**: `/home/pablo_urioste/projects/OptiFlightC`
- **Repositorio destino (tu espacio de trabajo)**: `/home/pablo_urioste/projects/OptiBalloonC`
- **Dependencias del sistema ya instaladas** (idénticas a `OptiFlightC/CMakeLists.txt`):
  - C++17, CMake $\ge 3.14$, `pkg-config`
  - `ipopt` (`pkg_check_modules(IPOPT REQUIRED ipopt)`)
  - `qhull_r` (`pkg_check_modules(QHULL REQUIRED qhull_r)`)
  - `cppad` (`pkg_check_modules(CPPAD REQUIRED cppad)`)
  - `nlohmann/json.hpp` (copiar desde `/home/pablo_urioste/projects/OptiFlightC/include/nlohmann/json.hpp`)

---

## 2. Física y formulación matemática exacta

### 2.1 Convención de coordenadas
Idéntica a `OptiFlightC`:
- Marco local **NED** *(North-East-Down)*: $x$ = Norte [m], $y$ = Este [m], $z$ = Abajo [m].
- **Altitud MSL (positiva hacia arriba)**: $h = -z$ [m].
- El viento `WindDataPoint` se expresa en NED $[W_x(h), W_y(h), W_z(h)]$ [m/s] en función de la altitud $h = -z$ [m MSL].

### 2.2 Atmósfera ISA estratosférica (`include/balloon/models/atmosphere.hpp`)
`OptiFlightC/include/mms/physics.hpp` solo cubre la troposfera ($h < 11\text{ km}$). Debes implementar la **ISA estándar multi-capa hasta 47 km**, *templated* para `T = double` y `T = CppAD::AD<double>` usando `ad::condLt` / `ad::condLe` (sin `if` sobre valores AD):
1. **Troposfera** ($0 \le h \le 11\,000\text{ m}$): $T(h) = 288.15 - 0.0065\,h$, $P(h) = P_0 (T/T_0)^{g/(R \cdot 0.0065)}$.
2. **Tropopausa isoterma** ($11\,000 < h \le 20\,000\text{ m}$): $T(h) = 216.65\text{ K}$, $P(h) = P_{11} \exp\left(-\frac{g(h - 11000)}{R \cdot 216.65}\right)$.
3. **Estratosfera inferior** ($20\,000 < h \le 32\,000\text{ m}$): $L_2 = -0.001\text{ K/m}$, $T(h) = 216.65 + 0.001(h - 20000)$, $P(h) = P_{20} (T/216.65)^{g/(R \cdot L_2)}$.
4. **Estratosfera superior** ($32\,000 < h \le 47\,000\text{ m}$): $L_3 = -0.0028\text{ K/m}$, $T(h) = 228.65 + 0.0028(h - 32000)$, $P(h) = P_{32} (T/228.65)^{g/(R \cdot L_3)}$.
5. **Densidad**: $\rho(h) = P(h) / (R \cdot T(h))$.

### 2.3 Perfil de viento $C^\infty$ por capas de altitud
Copiar **exactamente** `evalSmoothWindProfile<T>` y `WindProfile` de `/home/pablo_urioste/projects/OptiFlightC/include/mms/windParametrization.hpp` y `src/models/windParametrization.cpp`.
- Permitir configurar `max_half_width_m` (por defecto p.ej. `150.0` m para capas estratosféricas de varios kilómetros, en lugar de `5.0` m, para que las transiciones entre capas tengan derivadas muy suaves y bien condicionadas para la Hessiana exacta de IPOPT).

### 2.4 Dinámica del globo (`include/balloon/models/dynamicsBalloon.hpp`)
Implementar **Nivel 1 (por defecto, 4 estados, 1 control)** — globo de sobrepresión con *ballonet* (tipo Loon):
- **Vector de estados** $\mathbf{z} = [x,\; y,\; z,\; E]^T$ (`nz = 4`):
  - $x, y$: posición horizontal NED [m].
  - $z$: posición vertical NED [m] (altitud $h = -z \in [h_{\min}, h_{\max}]$).
  - $E$: energía acumulada consumida [Wh o kJ, usar kJ en SI para consistencia con W y s].
- **Vector de control** $\mathbf{u} = [v_z]^T$ (`nu = 1`):
  - $v_z$: velocidad vertical comandada en NED [m/s] ($v_z < 0$ asciende, $v_z > 0$ desciende), acotada en $[-v_{z,\max}, +v_{z,\max}]$.
- **Ecuaciones diferenciales** `dynBalloon_t<T>(zk, uk, balloon, wind_pts)`:
  $$\dot{x} = W_x(-z)$$
  $$\dot{y} = W_y(-z)$$
  $$\dot{z} = v_z + W_z(-z)$$
  $$\dot{E} = P_{\text{avionics}} + c_1 \sqrt{v_z^2 + \varepsilon^2} + c_2 v_z^2$$
  donde $\varepsilon = 0.05\text{ m/s}$ suaviza $|v_z|$ en $v_z = 0$ para que el tape sea $C^\infty$ (sin singularidades en la Hessiana exacta).
  *(Nota: guardar $\dot{E}$ en kJ/s = kW si $E$ está en kJ, o en W si $E$ está en J; documentar las unidades explícitamente.)*

*(Opcional / bonus limpio)*: Dejar preparada la estructura de `BalloonModel` (masa, volumen, $C_D A$, $v_{z,\max}$, $h_{\min}, h_{\max}$, $E_{\max}$, $P_{\text{avionics}}, c_1, c_2$) para que un lector pueda ampliar fácilmente a Nivel 2 (5 estados con $\dot{v}_z$ y flotabilidad) siguiendo la guía en `docs/`.

### 2.5 Discretización y derivadas automáticas (`dynJacBalloon.hpp`)
- Colocación directa **trapezoidal** idéntica a `OptiFlightC/include/mms/dynJacUF07.hpp`:
  $$r_k = \frac{\mathbf{z}_{k+1} - \mathbf{z}_k - \frac{\Delta t}{2}\left(f(\mathbf{z}_k, \mathbf{u}_k) + f(\mathbf{z}_{k+1}, \mathbf{u}_{k+1})\right)}{\mathbf{r}_{\text{scale}}} = 0$$
- Entradas del tape CppAD (`n = 1 + 2*(4 + 1) = 11`, salidas `m = 4`):
  `[tf | z_k(4) | u_k(1) | z_{k+1}(4) | u_{k+1}(1)]`
- Usar **`StepTapeDerivs` y `SparseTape`** exactamente igual que en `dynJacUF07.hpp` (`ForSparseJac`, `RevSparseHes`, `jacobianInto`, `hessianInto`), alimentando directamente a `DynamicsBlock` y `LagrangianHessian`.

### 2.6 Función objetivo (`CostModel`)
Misma arquitectura que `OptiFlightC/include/mms/ocp/CostModel.hpp`:
$$J = \alpha \frac{J_{\text{energy}}}{J_{\text{energy,ref}}} + (1 - \alpha) \frac{t_f}{t_{f,\text{ref}}} + \beta_u \sum_{k=0}^{N-2} w_{\Delta u}\frac{(u_{k+1} - u_k)^2}{\Delta t_{\text{nom}}} + \beta_x P_{\text{state}} + J_{\text{soft}}$$
donde:
- $J_{\text{energy}} = E_{N-1} - E_0$ (o integral trapezoidal de $\dot{E}$, con su gradiente y Hessiana exactos en `CostModel`; usar $E_{N-1} - E_0$ es **lineal** en el vector de decisión porque la no-linealidad ya está dentro de `DynamicsBlock` y su Hessiana exacta la calcula CppAD automáticamente — ¡limpísimo y 100 % exacto!).
- $\alpha \in [0, 1]$ (`control_time_fuel` en `input.json`):
  - $\alpha = 0$: **tiempo mínimo**.
  - $\alpha = 1$: **energía mínima**.
  - $\alpha \in (0, 1)$: compromiso Pareto.
- Mantener `calibrateFixed(tf_ref, energy_ref)` y `DomainSoftCost` (NFZ/GEO/waypoints suaves).

### 2.7 Restricciones (`ConstraintSet`)
Bloques de `OptiFlightC/include/mms/ocp/Blocks.hpp` reutilizados:
1. `PinBlock("Initial")`: fija $x_0, y_0, z_0, E_0 = 0$.
2. `PinBlock("Final")`: fija $x_{N-1}, y_{N-1}$ (y $z_{N-1}$ solo si `end.coord.alt` está presente en `input.json`; si es `null`, la altitud final queda libre dentro de $[h_{\min}, h_{\max}]$).
3. `DynamicsBlock`: defectos trapezoidales de los 4 estados + Jacobiano/Hessiana vía `DynJacBalloon`.
4. `NfzBlock`: zonas prohibidas 3D (usando `polyGrid` + Qhull, copiadas de `OptiFlightC`).
5. `GeoBlock`: geocerca 3D opcional.
6. `WpPosBlock`: waypoints intermedios duros opcionales (con soporte multifase de `TimeGrid`).
7. Cotas de caja (`lb`, `ub`): $h = -z \in [h_{\min}, h_{\max}]$, $v_z \in [-v_{z,\max}, v_{z,\max}]$, $E \in [0, E_{\max}]$, $t_f \in [t_{f,\min}, t_{f,\max}]$.

---

## 3. Mapa exacto de migración desde `OptiFlightC`

### Copiar directamente (adaptando namespace `MMS` → `OptiBalloon` o manteniendo `OB::ocp` limpio)
1. `include/mms/ocp/VarSpace.hpp` → `include/balloon/ocp/VarSpace.hpp`
2. `include/mms/ocp/TimeGrid.hpp` → `include/balloon/ocp/TimeGrid.hpp`
3. `include/mms/ocp/SparseTape.hpp` → `include/balloon/ocp/SparseTape.hpp`
4. `include/mms/ocp/ConstraintSet.hpp` + `src/ocp/ConstraintSet.cpp`
5. `include/mms/ocp/Hessian.hpp` + `src/ocp/Hessian.cpp`
6. `include/mms/windParametrization.hpp` + `src/models/windParametrization.cpp`
7. `include/mms/constraints/polyGrid.hpp`, `polyUtils.hpp`, `waypointUtils.hpp` + sus `.cpp` en `src/models/constraints/`
8. `include/mms/geoUtils.hpp` + `src/models/geodetic.cpp`
9. `include/mms/mathUtils.hpp`, `include/mms/runLog.hpp`, `include/nlohmann/json.hpp`
10. `include/mms/solver.hpp` + `src/solver/solver.cpp` (desacoplar de `InputData` específico de avión si hace falta)

### Adaptar manteniendo estructura paralela
1. `include/mms/ocp/Blocks.hpp` + `src/ocp/Blocks.cpp` → conservar `TrajCol`, `PositionCols`, `PinBlock`, `DynamicsBlock`, `NfzBlock`, `GeoBlock`, `WpPosBlock`; quitar `HeadingBlock`, `WpAttBlock`, `WpSpeedBlock`, `DemBlock`.
2. `include/mms/ocp/CostModel.hpp` + `src/ocp/CostModel.cpp` → cambiar `J_fuel` por `J_energy` ($E_{N-1} - E_0$), manteniendo `smoothness`, `magnitude`, `DomainSoftCost`, `Breakdown`, `calibrateFixed`.
3. `include/mms/ocp/PointwiseAD.hpp` → usar `atmosphere.hpp` en lugar de `physics.hpp` y quitar `windBody`.
4. `include/mms/dynJacUF07.hpp` → crear `include/balloon/models/dynJacBalloon.hpp`.
5. `src/use_cases/usecase7/useCase7direct_UF.cpp` → crear `src/use_cases/balloonDirectOCP.cpp` (limpio, bien comentado, ~200 líneas).
6. `include/mms/inputData.hpp`, `src/preprocessing/checkInput.cpp`, `include/mms/settings.hpp`, `src/models/readSettings.cpp`, `src/main.cpp` → versiones limpias en `include/balloon/io/` y `src/io/`.

### NO copiar (descartar)
`aircraft.*`, `dynamics.*`, `dynamicsTemplated.hpp`, `dynJac{UF,FC}*`, `trimSolver.*`, `analyticControl*`, `dubins*`, `orbit*`, `HybridAstar/*`, `ufFcConverters.*`, `warmstartInverseDynamics.*`, `constraints{UF,FC}.*`, `Envelopes.hpp`, `status/*`, `DEM*`.

---

## 4. Plan de ejecución obligatorio (fase a fase con puertas de verificación)

Ejecuta las fases **en orden estricto**. No pases a la siguiente fase hasta que la puerta de verificación de la fase actual pase al 100 %.

### Fase 0 — Estructura de directorios y build base
- Crear la estructura:
  ```text
  OptiBalloonC/
  ├── CMakeLists.txt
  ├── README.md
  ├── data/
  ├── cases/
  ├── docs/
  ├── include/balloon/{ocp,models,constraints,io,utils}/
  ├── include/nlohmann/
  ├── src/{ocp,models,constraints,io,solver,use_cases}/
  ├── tests/
  └── viz/
  ```
- Copiar los ficheros base y configurar `CMakeLists.txt` con targets `optiballoon` y `tests` (C++17, Release por defecto con `-O3`).
- **Puerta 0**: `cmake -B build && cmake --build build -j` compila sin errores ni warnings graves.

### Fase 1 — Atmósfera estratosférica, viento y modelo de globo
- Implementar `atmosphere.hpp` (ISA 0–47 km templated), `windParametrization.hpp/cpp`, `balloonModel.hpp/cpp`.
- Crear `data/loon_superpressure.json` con parámetros realistas (p.ej. `alt_min_m: 16000`, `alt_max_m: 25000`, `vz_max_mps: 1.5`, `energy_max_kj: 50000`, `p_avionics_kw: 0.05`, `c1_pump_kj_per_m: 0.8`, `c2_pump_kj_s_per_m2: 0.5`, `wind_smooth_half_width_m: 150.0`).
- **Puerta 1**: Test unitario en `tests/test_models.cpp` verifica valores ISA a 0, 11, 20, 32 km y derivadas suaves de `evalSmoothWindProfile<AD<double>>`.

### Fase 2 — Dinámica y CppAD (`dynamicsBalloon.hpp` + `dynJacBalloon.hpp`)
- Implementar `dynBalloon_t<T>` y `DynJacBalloon` (con `StepTapeDerivs` + `SparseTape`).
- **Puerta 2**: `tests/test_derivatives.cpp` construye un problema pequeño ($N = 12$) y ejecuta:
  - `cs.checkJacobian(x0s, 1e-6, 1e-4, true)` → **0 errores**.
  - `lag.check(x0s, 1.0, lambda, 1e-6, 1e-4, true)` → **0 errores**.
  - Verificar que `MMS_SPARSE_AD=0` y `MMS_SPARSE_AD=1` dan resultados idénticos a precisión de máquina.

### Fase 3 — CostModel, I/O y `balloonDirectOCP.cpp`
- Implementar `CostModel`, `readInput`, `readSettings`, `outputWriter` (exportando `trajectory.json` y `trajectory.csv` con `t, x, y, z, alt_m, lat, lon, E_kj, vz_cmd, wx, wy, wz`) y `balloonDirectOCP.cpp`.
- Implementar `main.cpp` con CLI idéntica a `OptiFlightC`:
  `./build/optiballoon --input_path cases/01_wind_shear_basic.json --output_dir results/case01 [--verbose]`
- Crear `cases/settings.json` y `cases/01_wind_shear_basic.json`:
  - Ejemplo sugerido: vuelo de ~60–100 km hacia el Noreste (p.ej. desde `lat=41.40, lon=2.16, alt=18000` hasta `lat=41.90, lon=2.80`), con perfil de viento por capas:
    - 16 000 m: viento hacia el Oeste `[-12, 0, 0]` (o Sur)
    - 18 000 m: viento hacia el Este `[0, +18, 0]`
    - 21 000 m: viento hacia el Norte `[+20, 0, 0]`
    - 24 000 m: viento hacia el Suroeste `[-10, -10, 0]`
  - De este modo, **ninguna capa única apunta directo al destino**, obligando al optimizador a permanecer en ~18 km para avanzar al Este y luego subir a ~21 km para avanzar al Norte (o viceversa).
- **Puerta 3**: Ejecutar `01_wind_shear_basic.json` con Hessiana exacta. Debe converger con `Solve_Succeeded` (idealmente < 40 iteraciones, violación de restricciones < `1e-5`), y el perfil $h(t)$ debe cambiar claramente entre las capas de 18 km y 21 km.

### Fase 4 — Escenarios de Pareto y NFZ 3D + Tests de regresión
- Crear `cases/02_pareto_time_energy.json` (y un script o test que ejecute $\alpha \in \{0.0, 0.5, 1.0\}$ demostrando el trade-off real entre tiempo $t_f$ y energía $E_f$: si en una capa intermedia el viento es más lento pero ya está cerca de la altitud inicial, $\alpha=1$ evita cambiar tanto de altitud mientras $\alpha=0$ sube/baja más agresivamente a la corriente rápida).
- Crear `cases/03_nfz_avoidance_3d.json`: añadir una NFZ poligonal 3D (prismática, p.ej. cubriendo un bloque de espacio aéreo en la trayectoria directa) y verificar que `NfzBlock` hace que el globo la esquive limpiamente cambiando de capa de viento antes o pasándola por encima/debajo.
- Implementar `tests/test_scenarios.cpp` que valide los 3 casos automáticamente.
- **Puerta 4**: `./build/tests` pasa al 100 % en Release.

### Fase 5 — Visualización 3D interactiva para la charla (`viz/plot_balloon_3d.py`)
- Crear un script Python limpio (usando `plotly` con fallback a `matplotlib` si no está instalado) que lea el `input.json` y el `trajectory.json` generados y produzca un HTML interactivo (`trajectory_3d.html`) con:
  1. Trayectoria 3D $(x, y, h)$ coloreada por altitud o tasa de consumo.
  2. Campo de viento por capas (flechas/planos semitransparentes a cada altitud de capa).
  3. Poliedros NFZ en rojo semitransparente (si existen).
  4. Subgráficas 2D: altitud $h(t)$ con bandas de viento, control $v_z(t)$, energía acumulada $E(t)$ y proyección en planta $(x, y)$.
  5. Modo comparación `--compare dir1 dir2 dir3` para superponer el frente de Pareto ($\alpha = 0$ vs $0.5$ vs $1.0$) en una sola gráfica de impacto para la charla.
- **Puerta 5**: Ejecutar `viz/plot_balloon_3d.py` sobre los resultados de los 3 casos y verificar que genera los ficheros sin errores.

---

## 5. Fase 6 — Documentación profesional completa en `docs/` (REQUISITO CRÍTICO)

Al terminar el código y verificar que todo compila y pasa los tests, debes generar en `/home/pablo_urioste/projects/OptiBalloonC/docs/` una **suite documental completa y profesional**, siguiendo **exactamente el mismo paralelismo estructural** que `/home/pablo_urioste/projects/OptiFlightC/docs/`, más un **Manual Maestro integral (`docs/MASTER_GUIDE.md`)**.

### 5.1 Ficheros obligatorios en `docs/` (paralelismo exacto con `OptiFlightC/docs/`)

| Fichero en `OptiBalloonC/docs/` | Paralelo en `OptiFlightC/docs/` | Contenido obligatorio |
| :--- | :--- | :--- |
| **`docs/MASTER_GUIDE.md`** | *(Nuevo — Manual Maestro)* | **Guía profesional completa (el manual definitivo del repositorio)**: ver sección 5.2 abajo. |
| `docs/0.examples.md` | `0.examples.md` | Recorrido detallado de los 3 escenarios (`01_wind_shear_basic`, `02_pareto_time_energy`, `03_nfz_avoidance_3d`), comandos exactos, tablas de resultados reales obtenidos (iteraciones, CPU, $t_f$, $E_f$) e interpretación física. |
| `docs/1.input_output.md` | `1.input_output.md` | Esquema completo campo por campo de `input.json`, `balloon.json` (`data/*.json`), y `trajectory.json` / `trajectory.csv`, con unidades, valores por defecto y ejemplos válidos. |
| `docs/2.use_cases.md` | `2.use_cases.md` | Formulación matemática completa del OCP (`balloonDirectOCP`), estados, controles, cotas, escalado `VarSpace`, función objetivo, restricciones y comparación lado a lado con `UC-OP-UF-07` de `OptiFlightC`. |
| `docs/3.initial_guess.md` | `3.warm_start.md` | Cómo se construye el *initial guess* $x_0$ del globo, por qué no se usa Hybrid A* aquí, cómo evitar mínimos locales con múltiples capas de viento y cómo añadir un warm-start multi-altitud. |
| `docs/4.settings.md` | `4.settings.md` | Referencia completa de `cases/settings.json` (parámetros de IPOPT, `hessian_approximation`, `mu_strategy`, pesos `beta_control`/`beta_state`, buffer NFZ, tolerancias). |
| `docs/5.physics_and_atmosphere.md` | *(sustituye a `5.status.md`)* | Física de globos estratosféricos, por qué estratosfera y no exosfera, atmósfera ISA multi-capa 0–47 km, perfil de viento $C^\infty$ hiperbólico, y guía para pasar de Nivel 1 (4 estados) a Nivel 2 (5 estados con flotabilidad/arrastre). |
| `docs/6.verification_system.md` | `6.verification_system.md` | Cómo funciona el sistema de verificación: `ConstraintSet::checkJacobian()`, `LagrangianHessian::check()`, `MMS_SPARSE_AD=0/1`, `MMS_DERIVATIVE_TEST=1` y batería `tests/`. |
| `docs/7.guidelines.md` | `7.guidelines.md` | Convenciones de código, reglas para escribir functores CppAD-safe (prohibido `if` sobre valores AD, uso de `ad::condGt`, suavizado de $|u|$), buenas prácticas de escalado. |
| `docs/8.optimizer_pipeline.md` | `8.optimizer_pipeline.md` | Diagrama ASCII/Mermaid completo del pipeline `VarSpace → CostModel → ConstraintSet → DynamicsBlock/SparseTape → LagrangianHessian → IPOPT → Output`, paralelo al de `OptiFlightC`. |
| `docs/9.build_and_cli_reference.md` | `9.build_and_cli_reference.md` | Instalación de dependencias, compilación Release/Debug, variables de entorno, flags CLI de `optiballoon`, `tests` y `viz/plot_balloon_3d.py`. |

### 5.2 Requisitos específicos del Manual Maestro (`docs/MASTER_GUIDE.md`)

`docs/MASTER_GUIDE.md` debe ser un **manual técnico profesional, autocontenido y accionable**, escrito en español técnico claro, que incluya obligatoriamente:

1. **Mapa completo del repositorio («Dónde está cada cosa»)**:
   - Árbol comentado fichero por fichero.
   - Tabla de correspondencia **1-a-1** entre `OptiFlightC` y `OptiBalloonC` (qué se copió igual, qué se simplificó y por qué).
2. **Cómo funciona internamente paso a paso**:
   - Recorrido trazado desde `main()` hasta el resultado final de IPOPT, explicando cómo fluyen los datos por `VarSpace`, `DynJacBalloon`, `SparseTape`, `DynamicsBlock`, `CostModel`, `ConstraintSet` y `LagrangianHessian`.
   - Explicación clara de por qué la Hessiana exacta con `SparseTape` hace que el número de iteraciones sea casi independiente de $N$.
3. **Guía práctica: «Cómo editar el código» (recetas paso a paso)**:
   - **Receta 1**: Cómo añadir un nuevo estado o control (p.ej. pasar de Nivel 1 a Nivel 2 con $v_z$ y arrastre aerodinámico): lista exacta de ficheros y líneas que tocar (`dynamicsBalloon.hpp`, `dynJacBalloon.hpp`, `balloonDirectOCP.cpp`, `outputWriter.cpp`).
   - **Receta 2**: Cómo añadir una nueva restricción algebraica por nodo usando `PointwiseADBlock<F>` (sin derivar Jacobianos ni Hessianas a mano).
   - **Receta 3**: Cómo modificar la función objetivo en `CostModel` (p.ej. cambiar de energía de *ballonet* a masa de lastre/helio).
   - **Receta 4**: Cómo verificar siempre tus cambios con `checkJacobian()` y `LagrangianHessian::check()`.
4. **Guía práctica: «Cómo jugar con el optimizador» (experimentos para la charla)**:
   - Cómo crear tus propios escenarios JSON en 2 minutos (cambiando capas de viento, puntos $A$ y $B$, NFZs y $\alpha$).
   - 5 experimentos listos para enseñar en directo durante la charla (wind-surfing básico, frente de Pareto $\alpha \in [0, 1]$, evasión de NFZ cambiando de capa, efecto de la suavidad del viento `max_half_width_m`, y comparativa Hessiana exacta vs. L-BFGS).
   - Guía de diagnóstico rápido (*Troubleshooting*): qué hacer si IPOPT dice `Infeasible_Problem_Detected` (p.ej. cono de vientos que no cubre $\overrightarrow{AB}$), si oscila, o si tarda demasiado.
5. **README.md raíz**:
   - Resumen ejecutivo atractivo, quickstart en 3 comandos y tabla de enlaces directos a `docs/MASTER_GUIDE.md` y a toda la serie `docs/0..9`.

---

## 6. Criterios de finalización (Checklist final)

Antes de dar la tarea por terminada, verifica y reporta al usuario:
- [ ] `cmake -B build && cmake --build build -j` compila sin errores.
- [ ] `./build/tests` pasa al 100 % (incluyendo `checkJacobian` = 0 errores y `LagrangianHessian::check` = 0 errores).
- [ ] Los 3 escenarios (`01`, `02`, `03`) convergen con `Solve_Succeeded` y se muestran sus métricas reales (iteraciones, tiempo CPU, $t_f$, $E_f$, rango de altitud).
- [ ] `viz/plot_balloon_3d.py` genera los gráficos 3D sin errores.
- [ ] Todos los documentos `docs/MASTER_GUIDE.md` y `docs/0..9*.md` + `README.md` están escritos con rigor, basados en el código real compilado (sin placeholders ni secciones vacías).
- [ ] Hacer un commit inicial limpio en git (o dejar el repo listo sin archivos basura/temporales; añadir `.gitignore` ignorando `build/` y `results/`).
