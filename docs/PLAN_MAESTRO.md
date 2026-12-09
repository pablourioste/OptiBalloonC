# Plan Maestro: Optimizador de Trayectorias de Globos Estratosféricos (`OptiBalloonC`)

Este documento define la arquitectura, la física del problema, la auditoría exacta de qué código de `OptiFlightC` se recicla (y qué se descarta), la estructura del nuevo repositorio paralelo y la hoja de ruta paso a paso para construirlo aprovechando al máximo el motor `MMS::ocp` (colocación directa + CppAD + `SparseTape` + Hessiana exacta + IPOPT).

---

## 1. Aclaración física y modelado del problema

> [!IMPORTANT]
> **Estratosfera vs. Exosfera**: En la *exosfera* (>500 km) existe prácticamente vacío y no hay empuje aerostático ni vientos. Los globos sonda y globos navegables (como **Project Loon**, **Aerostar** o **World View**) operan en la **estratosfera** (**15–35 km** de altitud). En la charla conviene presentarlo como *"optimización de trayectorias de globos estratosféricos / de gran altitud"*.

### ¿Cómo se desplaza lateralmente un globo si no puede maniobrar?

Un globo **no tiene propulsión horizontal ni superficies de control aerodinámico**: su movimiento lateral es 100 % pasivo, arrastrado por el viento local. Sin embargo, en la atmósfera real existe **cizalladura vertical del viento (*wind shear*)**: a distintas altitudes el viento sopla en direcciones y velocidades muy diferentes (por ejemplo, hacia el Este a 12 km en el *jet stream* y hacia el Oeste o Norte a 22 km).

La «inteligencia» del optimizador consiste en **controlar únicamente la altitud $z(t)$** para «surfear» las corrientes de aire (*stratospheric wind-surfing*): subir o bajar a la capa de viento adecuada para llegar del punto $A$ al punto $B$ (e incluso esquivar una NFZ) minimizando **tiempo** y **consumo**.

### Mecanismo de control y «combustible»

Existen dos variantes físicas reales; ambas encajan en el mismo esquema de control óptimo:

| Variante | Cómo sube / baja | Qué es el «combustible» | Uso típico |
| :--- | :--- | :--- | :--- |
| **A. Globo de sobrepresión con *ballonet* (tipo Loon)** *(recomendada para demo)* | Una bomba eléctrica introduce o expulsa aire de una cámara interna cambiando la densidad media del globo sin perder helio. | **Energía eléctrica** $E(t)$ consumida por la bomba para cambiar de altitud (función de $\|u\|$ o $u^2$). | Vuelos de larga duración; puede subir y bajar múltiples veces. |
| **B. Globo sonda clásico (lastre + válvula)** | Suelta lastre ($u_{\text{bal}} \ge 0$) para subir; ventea helio ($u_{\text{vent}} \ge 0$) para bajar. | **Masa consumible** (lastre + gas) con límite finito. | Globos sonda meteorológicos / misiones cortas. |

### Dinámica propuesta (dos niveles de fidelidad)

Se recomienda empezar por el **Nivel 1** (ultra-limpio, 4 estados, 1 control) y, una vez validado el pipeline completo, subir opcionalmente al **Nivel 2** (5 estados con inercia vertical, flotabilidad y arrastre aerodinámico estratosférico).

#### Nivel 1 — Modelo cinemático-energético (4 estados, 1 control)
* **Estados** $\mathbf{z} = [x,\; y,\; z,\; E]^T$ en marco NED ($z < 0$ es altitud $h = -z$ MSL; $E$ es energía acumulada o consumo).
* **Control** $u = v_z$ (velocidad vertical comandada, en NED, acotada en $[-v_{z,\max}, v_{z,\max}]$).
* **Ecuaciones de estado** (con viento $C^\infty$ dependiente de la altitud $h = -z$):

$$\dot{x} = W_x(h), \qquad \dot{y} = W_y(h), \qquad \dot{z} = u + W_z(h), \qquad \dot{E} = c_0 + c_1 \sqrt{u^2 + \varepsilon^2} + c_2 u^2$$

> [!TIP]
> **Por qué funciona tan bien en `OptiFlightC`**: El término $\sqrt{u^2 + \varepsilon^2}$ es una aproximación $C^\infty$ de $|u|$ (evita picos no diferenciables en $u=0$ para la Hessiana exacta), y `evalSmoothWindProfile<T>(h, pts)` **ya existe en `OptiFlightC`** como función $C^\infty$ compatible con `CppAD::AD<double>`. Al diferenciar $\dot{x} = W_x(-z)$, CppAD calcula automáticamente $\partial W_x/\partial z$ y $\partial^2 W_x/\partial z^2$, guiando a IPOPT directamente hacia las capas de viento óptimas.

#### Nivel 2 — Modelo dinámico vertical con flotabilidad y arrastre (5 estados, 1 control)
* **Estados** $\mathbf{z} = [x,\; y,\; z,\; v_z,\; E]^T$ (o $m_{\text{ballast}}$).
* **Control** $u = \Delta B$ (exceso de flotabilidad / fuerza vertical neta de bombeo).
* **Ecuaciones de estado**:

$$\dot{x} = W_x(h), \qquad \dot{y} = W_y(h), \qquad \dot{z} = v_z, \qquad \dot{v}_z = \frac{1}{m_{\text{eff}}}\left(u - \tfrac{1}{2}\rho(h)\,C_D A\, (v_z - W_z)\sqrt{(v_z - W_z)^2 + \varepsilon^2}\right)$$

*(Requiere extender `Physics::getRho(h)` a la atmósfera ISA estratosférica hasta ~47 km.)*

### Función de coste (mínimo tiempo + mínimo consumo)

Misma estructura exacta que `CostModel` en `OptiFlightC`:

$$J = \alpha \frac{J_{\text{consumo}}}{J_{\text{consumo,ref}}} + (1 - \alpha) \frac{t_f}{t_{f,\text{ref}}} + \beta_u P_{\text{smooth}}(u) + \beta_x P_{\text{state}} + J_{\text{soft}}$$

* $\alpha = 0$: **Tiempo mínimo** (el globo cambia agresivamente de altitud para cazar la corriente más rápida).
* $\alpha = 1$: **Consumo mínimo** (el globo busca una altitud con viento favorable y minimiza cambios de altitud).
* $\alpha \in (0, 1)$: **Frente de Pareto** tiempo vs. energía (ideal para mostrar una gráfica comparativa en la charla).

---

## 2. Arquitectura y flujo del optimizador

El flujo de datos será **idéntico** al pipeline `MMS::ocp` documentado en [8.optimizer_pipeline.md](file:///home/pablo_urioste/projects/OptiFlightC/docs/8.optimizer_pipeline.md), pero simplificado a un único caso de uso limpio:

```mermaid
flowchart TD
    A["Inputs: input.json, settings.json, balloon.json"] --> B["Setup: GeoUtils (WGS84->NED) + WindProfile + polyGrid (NFZ/GEO)"]
    B --> C["VarSpace: tf + x, y, z, E + u (escalado automatico)"]
    C --> D["CostModel: alpha*J_energy + (1-alpha)*tf + smoothness + DomainSoftCost"]
    C --> E["ConstraintSet"]
    E --> E1["PinBlock (Inicio y Fin)"]
    E --> E2["DynamicsBlock (Colocacion trapezoidal + DynJacBalloon CppAD + SparseTape)"]
    E --> E3["NfzBlock / GeoBlock (Opcional 3D con Qhull)"]
    E --> E4["PointwiseADBlock (Envolvente opcional: techo, bateria, tasa vertical)"]
    D --> F["LagrangianHessian (Hessiana exacta ensamblada)"]
    E --> F
    F --> G["solve_problem (IPOPT + MUMPS)"]
    G --> H["Postproceso + Check::jacobian/hessian + Export JSON/CSV -> Viewer 3D"]
```

---

## 3. Auditoría de reciclaje: qué se copia, qué se adapta y qué se descarta

### 🟢 A. Reciclable al 100 % (copia directa desde `OptiFlightC`)

Estos módulos son completamente agnósticos al vehículo y constituyen el ~70 % del esfuerzo de ingeniería:

| Módulo en `OptiFlightC` | Qué hace | Notas de migración |
| :--- | :--- | :--- |
| [VarSpace.hpp](file:///home/pablo_urioste/projects/OptiFlightC/include/mms/ocp/VarSpace.hpp) | Gestión de columnas del vector de decisión y escalado real ↔ escalado. | Copia directa. |
| [ConstraintSet.hpp](file:///home/pablo_urioste/projects/OptiFlightC/include/mms/ocp/ConstraintSet.hpp) + `.cpp` | Contenedor de bloques de restricciones, `JacWriter`, `HessWriter`, `checkJacobian()`. | Copia directa. |
| [SparseTape.hpp](file:///home/pablo_urioste/projects/OptiFlightC/include/mms/ocp/SparseTape.hpp) | Drivers dispersos de CppAD con coloreado de columnas (`StepTapeDerivs`). | Copia directa. |
| [TimeGrid.hpp](file:///home/pablo_urioste/projects/OptiFlightC/include/mms/ocp/TimeGrid.hpp) | Malla temporal (soporta 1 fase o multifase si metemos waypoints duros). | Copia directa. |
| [Hessian.hpp](file:///home/pablo_urioste/projects/OptiFlightC/include/mms/ocp/Hessian.hpp) + `.cpp` | Ensamblado de la Hessiana exacta del Lagrangiano + `check()` contra diferencias finitas. | Copia directa. |
| [windParametrization.hpp](file:///home/pablo_urioste/projects/OptiFlightC/include/mms/windParametrization.hpp) + `.cpp` | **Pieza estrella**: `WindProfile` y `evalSmoothWindProfile<T>()` ($C^\infty$, CppAD-safe). | Copia directa. Ajustar `max_half_width_m` (p.ej. 100–300 m para capas estratosféricas de varios km). |
| [polyGrid.hpp](file:///home/pablo_urioste/projects/OptiFlightC/include/mms/constraints/polyGrid.hpp), [polyUtils.hpp](file:///home/pablo_urioste/projects/OptiFlightC/include/mms/constraints/polyUtils.hpp) + `.cpp` | Geometría 3D de NFZ y GEO (distancias con signo vía Qhull). | Copia directa (permite NFZs 3D en un clic). |
| [geoUtils.hpp](file:///home/pablo_urioste/projects/OptiFlightC/include/mms/geoUtils.hpp) + `geodetic.cpp` | Conversión WGS84 (lat/lon/alt) ↔ NED local. | Copia directa. |
| [mathUtils.hpp](file:///home/pablo_urioste/projects/OptiFlightC/include/mms/mathUtils.hpp), [runLog.hpp](file:///home/pablo_urioste/projects/OptiFlightC/include/mms/runLog.hpp), `nlohmann/json.hpp` | `Vec3`, helpers matemáticos, logging compacto y JSON. | Copia directa. |
| [solver.hpp](file:///home/pablo_urioste/projects/OptiFlightC/include/mms/solver.hpp) + `solver.cpp` | Wrapper de IPOPT (`solve_problem`, `HessianFn`, `SolverOutcome`). | Copia casi directa (limpiar referencia a `InputData` si se simplifica). |
| [CMakeLists.txt](file:///home/pablo_urioste/projects/OptiFlightC/CMakeLists.txt) | Build C++17 con `ipopt`, `qhull_r`, `cppad`. | Copia directa renombrando el target (p.ej. `optiballoon`). |

---

### 🟡 B. Reciclable con adaptación (misma estructura, cuerpo nuevo o simplificado)

| Módulo en `OptiFlightC` | Qué cambia en `OptiBalloonC` | Esfuerzo |
| :--- | :--- | :--- |
| [Blocks.hpp](file:///home/pablo_urioste/projects/OptiFlightC/include/mms/ocp/Blocks.hpp) + `Blocks.cpp` | Conservar `PinBlock`, `DynamicsBlock`, `NfzBlock`, `GeoBlock`, `WpPosBlock`. Eliminar `HeadingBlock`, `WpAttBlock`, `WpSpeedBlock` (un globo no tiene actitud ni rumbo propio) y `DemBlock` (opcional). | Bajo |
| [CostModel.hpp](file:///home/pablo_urioste/projects/OptiFlightC/include/mms/ocp/CostModel.hpp) + `CostModel.cpp` | Reemplazar el término `J_fuel = Σ dt·T̄·V̄` por el consumo del globo (`J_energy = Σ dt·(c1·sqrt(u²+ε²) + c2·u²)` o `E(N-1) - E(0)`), actualizando `value()`, `gradient()` y `hessian()`. Conservar `smoothness()`, `magnitude()`, `DomainSoftCost` y calibración. | Bajo-Medio |
| [PointwiseAD.hpp](file:///home/pablo_urioste/projects/OptiFlightC/include/mms/ocp/PointwiseAD.hpp) | Conservar `PointwiseADBlock<F>` intacto. Actualizar `ad::rho(altitude)` para atmósfera estratosférica y eliminar `ad::windBody()`. | Bajo |
| [physics.hpp](file:///home/pablo_urioste/projects/OptiFlightC/include/mms/physics.hpp) | **Importante**: hoy solo cubre troposfera (<11 km). Extender a ISA multi-capa: Troposfera (0–11 km), Tropopausa isoterma (11–20 km, $T=216.65\text{ K}$), Estratosfera inferior (20–32 km, $L=-0.001\text{ K/m}$) y Estratosfera superior (32–47 km, $L=-0.0028\text{ K/m}$), templated para `double` y `AD<double>`. | Bajo |
| [dynJacUF07.hpp](file:///home/pablo_urioste/projects/OptiFlightC/include/mms/dynJacUF07.hpp) | Usarlo como **plantilla estructural exacta** para crear `dynJacBalloon.hpp`. En lugar de 9 estados y 3 controles (25 entradas al tape), tendrá **4 estados y 1 control (11 entradas)** en Nivel 1 (o 5+1 = 13 en Nivel 2). | Bajo |
| [inputData.hpp](file:///home/pablo_urioste/projects/OptiFlightC/include/mms/inputData.hpp), `checkInput.cpp`, `settings.hpp`, `main.cpp` | Limpiar campos aeronáuticos (`attitude`, `angular_speed`, `orbit`, `UF/FC`, `fuel` de avión). Dejar `start`, `end`, `wind_layers`, `NFZs`, `GEO`, `N`, `alpha` (`control_time_fuel`), `beta_control`, `beta_state`. | Bajo-Medio |
| `viewer/` o `utils/dashboards/` | Adaptar un script Python (Plotly 3D / Matplotlib) que pinte la trayectoria 3D $(x,y,h)$, el perfil vectorial de viento por capas de altitud, las zonas NFZ y el consumo de energía/tiempo. | Medio |

---

### 🔴 C. Se descarta por completo (no migrar)

* **Modelo de avión**: `aircraft.hpp/cpp`, `data/*.json`, `trimSolver.hpp/cpp`, `Envelopes.hpp`.
* **Dinámica aeronáutica**: `dynamics.hpp/cpp`, `dynamicsTemplated.hpp`, `dynJac{UF,FC}{05,07}.hpp`, `constraintsUF/FC.hpp/cpp`.
* **Casos de uso y controles analíticos**: `analyticControlv4.hpp`, `src/use_cases/analytic/*`, `dubinsAircraft.*`, `orbitDiscretization.*`, `src/use_cases/{dubins,orbit,usecase5}/*`.
* **Warm-start aeronáutico**: `warmStart/HybridAstar/*` (asume cinemática de Dubins 2D con radio de giro), `ufFcConverters.*`, `warmstartInverseDynamics.*`.
  * *Alternativa para el globo*: Inicialización lineal en $(x, y, z)$ + integración forward simple o una búsqueda rápida de capas de viento (*layer-heuristic*) para el guess inicial de $z(t)$.
* **Infraestructura pesada opcional**: `status/*`, `tests/legacy/*`, `discretization_waypoints.cpp` (se pueden reintroducir más adelante si el proyecto crece).

---

## 4. Estructura propuesta del nuevo repositorio (`OptiBalloonC`)

Un repositorio limpio, paralelo a `OptiFlightC` (por ejemplo en `/home/pablo_urioste/projects/OptiBalloonC`), manteniendo la misma organización mental para moverse entre ambos sin fricción:

```text
OptiBalloonC/
├── CMakeLists.txt
├── README.md
├── data/
│   ├── loon_superpressure.json      # Parámetros del globo (alt_min, alt_max, vz_max, potencia bomba, masa, Cd*A)
│   └── hab_sounding.json            # Variante opcional de globo sonda
├── cases/
│   ├── 01_wind_shear_basic.json     # Caso base: 2 capas de viento opuestas, A -> B (sin NFZ)
│   ├── 02_pareto_time_energy.json   # Barrido alpha = 0.0, 0.5, 1.0
│   ├── 03_nfz_avoidance_3d.json     # Evasión de NFZ aprovechando cambio de capa de viento
│   └── settings.json                # Parámetros IPOPT, pesos de suavizado, límites
├── include/balloon/
│   ├── ocp/                         # 🟢 COPIA EXACTA de include/mms/ocp/
│   │   ├── VarSpace.hpp
│   │   ├── TimeGrid.hpp
│   │   ├── SparseTape.hpp
│   │   ├── ConstraintSet.hpp
│   │   ├── Hessian.hpp
│   │   ├── PointwiseAD.hpp
│   │   ├── Blocks.hpp               # 🟡 Recortado (Pin, Dynamics, Nfz, Geo, WpPos)
│   │   └── CostModel.hpp            # 🟡 Adaptado a energía/tiempo de globo
│   ├── models/
│   │   ├── balloonModel.hpp         # 🆕 Parámetros físicos del globo (from_json)
│   │   ├── atmosphere.hpp           # 🟡 ISA extendida hasta 47 km (templated double/AD)
│   │   ├── windParametrization.hpp  # 🟢 COPIA EXACTA de mms/windParametrization.hpp
│   │   ├── dynamicsBalloon.hpp      # 🆕 Dinámica templated<T> Nivel 1 y Nivel 2
│   │   └── dynJacBalloon.hpp        # 🟡 Misma estructura que dynJacUF07.hpp (CppAD + SparseTape)
│   ├── constraints/                 # 🟢 COPIA EXACTA de include/mms/constraints/
│   │   ├── polyGrid.hpp
│   │   ├── polyUtils.hpp
│   │   └── waypointUtils.hpp
│   ├── io/
│   │   ├── inputData.hpp            # 🟡 Versión limpia para globos
│   │   ├── settings.hpp             # 🟡 Versión limpia
│   │   └── outputWriter.hpp         # 🆕 Exportación JSON/CSV de trayectoria + capas de viento
│   ├── utils/                       # 🟢 COPIA EXACTA de utilidades base
│   │   ├── geoUtils.hpp
│   │   ├── mathUtils.hpp
│   │   └── runLog.hpp
│   └── solver.hpp                   # 🟢 COPIA EXACTA de mms/solver.hpp
├── src/
│   ├── main.cpp                     # 🟡 CLI limpio (--input_path, --output_dir, --verbose)
│   ├── ocp/                         # Blocks.cpp, ConstraintSet.cpp, CostModel.cpp, Hessian.cpp
│   ├── models/                      # atmosphere, windParametrization.cpp, geodetic.cpp, balloonModel.cpp
│   ├── constraints/                 # polyGrid.cpp, polyUtils.cpp, waypointUtils.cpp
│   ├── io/                          # readInput.cpp, readSettings.cpp, outputWriter.cpp
│   ├── solver/                      # solver.cpp (IPOPT)
│   └── use_cases/
│       └── balloonDirectOCP.cpp     # 🆕 Declaración limpia del OCP (~180 líneas, estilo UC7)
├── tests/
│   ├── test_derivatives.cpp         # 🆕 Verifica checkJacobian() y LagrangianHessian::check()
│   └── test_scenarios.cpp           # 🆕 Regresión rápida de los 3 casos de la charla
└── viz/
    └── plot_balloon_3d.py           # 🆕 Dashboard 3D interactivo (trayectoria + perfil de viento + NFZ)
```

---

## 5. Hoja de ruta paso a paso (bloque a bloque)

Cada fase termina con un entregable **compilable y verificable** antes de pasar a la siguiente:

### Fase 0 — Esqueleto del repositorio y compilación base
1. Crear el repo `OptiBalloonC` e inicializar `git`.
2. Copiar `CMakeLists.txt` (simplificado a 2 targets: `optiballoon` y `tests`) y las dependencias base (`nlohmann/json.hpp`, `mathUtils.hpp`, `geoUtils.hpp`, `geodetic.cpp`, `runLog.hpp`, `solver.hpp/cpp`).
3. Copiar el núcleo `ocp/` intacto (`VarSpace`, `TimeGrid`, `SparseTape`, `ConstraintSet`, `Hessian`, `PointwiseAD`).
4. **Criterio de éxito**: `cmake -B build && cmake --build build` compila limpio con IPOPT, CppAD y Qhull enlazados.

### Fase 1 — Atmósfera estratosférica, viento $C^\infty$ y modelo del globo
1. Copiar `windParametrization.hpp/cpp` tal cual.
2. Implementar `atmosphere.hpp` (ISA multi-capa 0–47 km templated para `double` y `CppAD::AD<double>`).
3. Crear `balloonModel.hpp` + `data/loon_superpressure.json` (rango de altitud p.ej. 16–24 km, $|v_z| \le 1.5\text{ m/s}$, coeficientes de consumo).
4. **Criterio de éxito**: Test unitario verifica continuidad de $\rho(h)$ y derivadas de `evalSmoothWindProfile<AD<double>>` en las transiciones de capa.

### Fase 2 — Dinámica del globo y Tape CppAD (`dynJacBalloon.hpp`)
1. Escribir `dynamicsBalloon.hpp` (Nivel 1: 4 estados $[x, y, z, E]$, 1 control $[u]$) como función templated `dynBalloon_t<T>`.
2. Crear `dynJacBalloon.hpp` siguiendo exactamente el patrón de `dynJacUF07.hpp` (residuo trapezoidal + `ForSparseJac` + `RevSparseHes` + `StepTapeDerivs`).
3. **Criterio de éxito**: `test_derivatives` ejecuta `ConstraintSet::checkJacobian()` y `LagrangianHessian::check()` sobre `DynamicsBlock` con error relativo $< 10^{-6}$ (0 discrepancias).

### Fase 3 — Coste, I/O y primer caso de uso (`balloonDirectOCP.cpp`)
1. Adaptar `CostModel` al consumo del globo (`J_energy` + `J_time` + `smoothness(u)`).
2. Implementar `inputData.hpp`, `readInput.cpp`, `readSettings.cpp` y `outputWriter.cpp` (JSON con trayectoria fina, controles, viento evaluado en cada nodo y métricas de tiempo/energía).
3. Ensamblar `balloonDirectOCP.cpp` con `VarSpace`, `CostModel`, `PinBlock` (inicio/fin) y `DynamicsBlock`.
4. **Criterio de éxito**: Resolver `01_wind_shear_basic.json` (p.ej., punto $A \to B$ al Noreste con viento del Este a 18 km y viento del Norte a 21 km). IPOPT debe converger en **~15–30 iteraciones** con Hessiana exacta, demostrando que el globo **cambia de altitud espontáneamente** para aprovechar ambas corrientes.

### Fase 4 — Frente de Pareto (tiempo vs. consumo) y NFZ 3D
1. Probar `02_pareto_time_energy.json` variando `control_time_fuel` ($\alpha \in \{0.0, 0.25, 0.5, 0.75, 1.0\}$) y verificar que $\alpha=0$ llega más rápido gastando más energía y $\alpha=1$ ahorra energía tardando más.
2. Copiar `polyGrid.*`, `polyUtils.*` y activar `NfzBlock` (y `DomainSoftCost` si se desea evasión suave).
3. Crear `03_nfz_avoidance_3d.json`: colocar una NFZ en el camino directo y comprobar que el globo **cambia de capa de viento antes** para rodearla lateralmente o **sube/baja por encima/debajo** de ella.
4. *(Opcional)* Añadir soporte de **Nivel 2** (dinámica vertical con $v_z$, flotabilidad y arrastre $\frac{1}{2}\rho C_D A v_z |v_z|$) si se quiere mayor realismo físico.

### Fase 5 — Visualización de impacto para la charla
1. Script `viz/plot_balloon_3d.py` (Plotly HTML interactivo) que muestre:
   * Trayectoria 3D $(x, y, \text{altitud})$ coloreada por velocidad o consumo.
   * Capas de viento representadas con vectores/planos semitransparentes a distintas altitudes.
   * Poliedros NFZ en rojo.
   * Panel lateral con perfil $h(t)$, control $u(t)$ y comparación de la curva de Pareto ($\alpha=0$ vs $\alpha=0.5$ vs $\alpha=1$).

---

## 6. Riesgos técnicos conocidos y cómo mitigarlos

| Riesgo | Por qué ocurre | Mitigación |
| :--- | :--- | :--- |
| **Infactibilidad si no hay viento hacia el destino** | Si ninguna capa de altitud tiene componente de viento en la dirección $\overrightarrow{AB}$, ningún globo sin propulsión puede llegar a $B$. | Diseñar escenarios donde el cono convexo de los vectores de viento $W(h)$ cubra la dirección $\overrightarrow{AB}$ (p.ej. 2 o 3 capas con ángulos separados $> 90^\circ$). |
| **Mínimos locales por múltiples capas de viento** | Con un perfil de viento muy complejo, un guess lineal a altitud constante puede quedarse atrapado en una capa subóptima. | Empezar con 3–5 capas bien definidas y, si hace falta, añadir un warm-start sencillo multi-altitud (probar 2–3 altitudes medias o un pequeño barrido). |
| **Escalas temporales largas** | Un globo tarda **horas** ($t_f \sim 10^4\text{ s}$) y recorre decenas de km, mientras $u \sim 1\text{ m/s}$. | `VarSpace` ya resuelve esto nativamente: fijar `S_tf ~ 3600`, `S_xy ~ 10000`, `S_z ~ 2000`, `S_u ~ 1.0` para que todas las variables escaladas vivan en $\mathcal{O}(1)$. |
