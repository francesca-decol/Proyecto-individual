# Modelo: uptake de vanadio en la membrana de una HVRFB y su efecto en la conductividad iónica

<!--
Documento técnico del proyecto. Los títulos llevan el número del criterio de la rúbrica:
3 (modelo físico), 4 (esquema), 5 (modelo matemático), 6 (métodos numéricos),
9 (análisis de resultados) y 10 (conclusiones). Los criterios 1, 2 y 8 están en README.md.
Los comentarios como este no se ven en GitHub: son una guía para escribir y se pueden borrar al terminar.
Mantener la MISMA nomenclatura en el esquema, en las ecuaciones y en la tabla de la sección 5.3.
-->

**Contenido:** [3. Modelo físico](#3-descripción-del-modelo-físico) ·
[4. Esquema físico](#4-esquema-físico) ·
[5. Modelo matemático](#5-descripción-del-modelo-matemático) ·
[6. Métodos numéricos](#6-métodos-numéricos) ·
[9. Resultados](#9-análisis-e-interpretación-de-resultados) ·
[10. Conclusiones](#10-conclusiones-limitaciones-y-trabajo-futuro) ·
[Referencias](#referencias) · [Volver al README](README.md)

## 3. Descripción del modelo físico

### 3.1 Sistema

<!--
Describir la celda HVRFB y el dominio 1D que resuelve rfbmodel1D:
tanque de catolito → cátodo poroso (fieltro) → membrana tipo Nafion → ánodo (capa catalítica + GDL, H2).
Condiciones de operación usadas: descarga galvanostática a 500 A/m², 32 °C, SoC 0,2 / 0,5 / 0,9,
300 s. Electrolito: c_V = 1000 mol/m³, c_H = 4963 mol/m³, c_HSO4 = 2978 mol/m³ (tanque).
Membrana: espesor 127 µm, c_f = 1390 mol/m³.
-->

### 3.2 Fenómenos considerados

<!--
Del modelo original (citar rfbmodel1D):
- Transporte de especies en el cátodo (difusión, migración, convección) y reacción VO2+/VO2+ (Butler–Volmer).
- Conducción iónica y electrónica; conductividad del electrolito por Nernst–Einstein.
- Transporte de agua en la membrana (λ): difusión y arrastre electroosmótico; κ de la membrana κ(λ).
- Ánodo de hidrógeno: transporte de agua/H2 y reacción.
- Balance del tanque.
De la modificación (este proyecto):
- Absorción de vanadio en la membrana por equilibrio Donnan en la cara cátodo/membrana.
- Desplazamiento de protones por el vanadio absorbido → caída de κ de la membrana.
-->

### 3.3 Supuestos

<!--
La rúbrica pide supuestos JUSTIFICADOS y al menos 2 referencias en este archivo.
Los números de la columna "Efecto" salen de docs/revision_resultados.md.
-->

| Supuesto | Justificación | Efecto en el resultado (1 − f, SoC 0,2 / 0,5 / 0,9) |
| --- | --- | --- |
| Carga fija contada por volumen de líquido de poro: c_f,poro = c_f/ε = 5902 mol/m³, con ε = 0,2355 obtenido de c_f, V_m y V_w del modelo | El equilibrio Donnan relaciona la solución con el líquido de los poros | Con c_f por volumen hidratado (1390 mol/m³) el efecto sería ~5 veces menor |
| Actividades iguales a concentraciones (Donnan ideal) | <!-- justificar --> | Corrección de Güntelberg: +6 / +5 / +5 % |
| D_SO₄²⁻ en la membrana = D_HSO₄⁻ (no hay dato en `MembraneParams`) | <!-- justificar --> | ±2 % (D_SO₄ entre 0 y 2·D_HSO₄) |
| D_i,m independientes de λ; se usa el cociente f y no κ_D absoluto | κ_D absoluto (85–103 S/m) es mayor que la κ(λ) del modelo (≈ 4,6 S/m) porque D_i,m no incluye el efecto de λ | — |
| Factor f uniforme en toda la membrana, con la composición de la cara del cátodo | El modelo trata la membrana como pared sin flujo de vanadio: en estado estacionario el V absorbido es uniforme | Cota superior: con un perfil lineal de V, 1 − f bajaría ~40 % |
| Estado cuasiestacionario a 300 s | ΔΦ_m cambia < 0,05 % en la 2.ª mitad de la corrida | — |

<!--
Limitación a declarar (no es supuesto del Donnan, es una observación del código original):
update_vanadium usa coeficientes de reparto ≈ 0,1 para el vanadio, y un Donnan ideal siempre
da coeficientes > 1 para cationes (1,88 para VO2+ en base poro).
-->

## 4. Esquema físico

<!--
Criterio 4: esquema detallado y estético con los flujos de MASA, ENERGÍA y MOMENTUM, con la misma
nomenclatura de la sección 5.3. Ideas de flujos a mostrar:
- Masa: V(IV)/V(V), H+, HSO4-, SO4 2- en el cátodo; reparto Donnan en la cara cátodo/membrana
  (c_i,s → c_i,m); H+ y agua (λ, arrastre electroosmótico) en la membrana; H2 y agua en el ánodo;
  recirculación tanque–cátodo.
- Carga/energía: corriente iónica i = −500 A/m² a través de la membrana, caída óhmica ΔΦ_m,
  potencial Donnan Δφ_D, sobrepotenciales, calor si se considera (el modelo es isotérmico: declararlo).
- Momentum: flujo del electrolito en el fieltro (Darcy / Kozeny–Carman en el modelo).
Guardar la imagen en una carpeta (por ejemplo figuras/esquema.png) e insertarla aquí:
![Esquema físico](figuras/esquema.png)
La rúbrica pide declarar si se usó IA para el esquema y para qué.
-->

*Declaración de uso de IA en el esquema:* <!-- completar -->

## 5. Descripción del modelo matemático

### 5.1 Ecuaciones del modelo original (rfbmodel1D)

<!--
Criterio 5: TODAS las ecuaciones de conservación y constitutivas relevantes del modelo original:
conservación de especies en el cátodo, conservación de carga (iónica y electrónica), cinética
Butler–Volmer, balance del tanque, transporte de agua en la membrana (λ), Ohm en la membrana con
κ(λ), ánodo. Fuente: código en rfbmodel1D-master/rfbmodel1D/ (residuo en
cells/DAE/dae_residual_full_cell.py) y sus referencias.
-->

### 5.2 Modificación: equilibrio Donnan y conductividad de la membrana

Composición de la solución en la cara cátodo/membrana (último nodo del cátodo), con SO₄²⁻ por
electroneutralidad, igual que en el modelo original:

```math
c_{\mathrm{SO_4^{2-}},s} = \frac{2\,c_{\mathrm{VO^{2+}},s} + c_{\mathrm{VO_2^{+}},s} + c_{\mathrm{H^+},s} - c_{\mathrm{HSO_4^-},s}}{2}
```

Reparto Donnan de cada ion i ∈ {H⁺, VO²⁺, VO₂⁺, HSO₄⁻, SO₄²⁻}:

```math
c_{i,m} = c_{i,s}\,\exp\!\left(-\frac{z_i F\,\Delta\varphi_D}{RT}\right)
```

Electroneutralidad dentro de la membrana (carga fija negativa, por volumen de poro):

```math
\sum_i z_i\,c_{i,m} - c_{f,\mathrm{poro}} = 0,
\qquad
c_{f,\mathrm{poro}} = \frac{c_f}{\varepsilon},
\qquad
\varepsilon = \frac{\lambda_f V_w}{\lambda_f V_w + V_m},
\qquad
\lambda_f = \frac{1/c_f - V_m}{V_w}
```

Conductividad por Nernst–Einstein:

```math
\kappa_D = \frac{F^2}{RT}\sum_i z_i^2\,D_{i,m}\,c_{i,m}
```

Factor de corrección y acople con el modelo original:

```math
f = \frac{\kappa_D(\text{con vanadio})}{\kappa_D(\text{sin vanadio})},
\qquad
\kappa_m = f \cdot \kappa_m(\lambda)
```

<!--
Explicar cada ecuación en palabras: qué representa, por qué "sin vanadio" recalcula el SO4 2-,
y por qué se usa el cociente f y no κ_D absoluto. Δφ_D se resuelve con brentq (eso va en la sección 6).
-->

### 5.3 Nomenclatura y parámetros

| Símbolo | Descripción | Valor | Unidad | Fuente |
| --- | --- | --- | --- | --- |
| c_i,s | Concentración del ion i en la solución | — | mol/m³ | estado del modelo |
| c_i,m | Concentración del ion i en el líquido de poro de la membrana | — | mol/m³ | Donnan |
| z_i | Carga del ion (H⁺, VO²⁺, VO₂⁺, HSO₄⁻, SO₄²⁻) | +1, +2, +1, −1, −2 | — | — |
| Δφ_D | Potencial Donnan (membrana − solución) | −8,3 a −10,7 | mV | resultado |
| c_f | Carga fija por volumen de membrana hidratada | 1390 | mol/m³ | `MembraneParams` |
| V_m | Volumen molar de membrana seca (EW/ρ = 1,1/2000) | 5,5×10⁻⁴ | m³/mol | `MembraneParams` |
| V_w | Volumen molar del agua | 1,809×10⁻⁵ | m³/mol | `MembraneParams` |
| λ_f | Aguas por sitio que implica c_f | 9,37 | — | calculado |
| ε | Fracción de volumen de agua en la membrana | 0,2355 | — | calculado |
| c_f,poro | Carga fija por volumen de poro | 5902 | mol/m³ | calculado |
| D_H⁺,m | Difusividad de H⁺ en la membrana | 3,35×10⁻⁹ | m²/s | `MembraneParams` |
| D_VO²⁺,m | Difusividad de VO²⁺ en la membrana | 5×10⁻¹² | m²/s | `MembraneParams` |
| D_VO₂⁺,m | Difusividad de VO₂⁺ en la membrana | 1,17×10⁻¹² | m²/s | `MembraneParams` |
| D_HSO₄⁻,m | Difusividad de HSO₄⁻ en la membrana | 4×10⁻¹¹ | m²/s | `MembraneParams` |
| D_SO₄²⁻,m | Difusividad de SO₄²⁻ en la membrana | 4×10⁻¹¹ | m²/s | supuesto (= D_HSO₄⁻) |
| κ_D | Conductividad Donnan (Nernst–Einstein) | 85–103 | S/m | calculado |
| κ_m(λ) | Conductividad de la membrana del modelo original | ≈ 4,6 | S/m | rfbmodel1D |
| f | Factor de corrección por vanadio | 0,82–0,89 | — | resultado |
| ΔΦ_m | Caída óhmica en la membrana | 13,5–16,4 | mV | resultado |
| F | Constante de Faraday | 96485,33 | C/mol | `cellparams` |
| R | Constante de los gases | 8,314 | J/(mol·K) | `cellparams` |
| T | Temperatura | 305,15 | K | 32 °C |
| i | Densidad de corriente (descarga) | −500 | A/m² | condición de operación |
| L_m | Espesor de la membrana | 127 | µm | `MembraneParams` |

<!-- Agregar aquí los símbolos de las ecuaciones del modelo original (sección 5.1). -->

## 6. Métodos numéricos

<!--
Criterio 6: explicar TODOS los métodos numéricos. Como se trabajó sobre un código existente:
(a) explicar brevemente cómo resuelve cada ecuación el código original y citar la fuente completa
del código sin modificar; (b) detallar cómo se implementó la modificación; (c) decir si generó
problemas de estabilidad, precisión u otros, o si hubo que cambiar el método existente.
Lo que sigue sale del código y de las corridas: revisarlo y redactarlo con palabras propias.
-->

### 6.1 Código original y cómo resuelve las ecuaciones

<!--
CITA DEL CÓDIGO SIN MODIFICAR (obligatoria). El README de rfbmodel1D-master no trae la cita
completa: el artículo asociado figura como "TODO" y solo se nombra al autor del código
(Joaquín Barros). Confirmar con el supervisor cómo citarlo (autor, año, versión del curso IIQ3843,
repositorio o enlace) antes de escribir esta parte.

Puntos a explicar (revisar contra el código antes de afirmarlos):
- Discretización espacial 1D por volúmenes finitos centrados en celda en cada dominio
  (rfbmodel1D/meshes/grid_creation/submesh.py). Malla usada: NC = 100 en el cátodo y NM = 60 en
  la membrana (uniforme).
- El sistema completo (tanque, cátodo, membrana, ánodo y una variable de acople c_H*) se escribe
  como un sistema de ecuaciones diferenciales-algebraicas (DAE) F(t, y, y') = 0
  (cells/DAE/dae_residual_full_cell.py).
- Integración en el tiempo con BDF (paquete solve_dae 0.2.4), rtol = 1e-6 y atol por variable
  (función tolerancias de tutoriales/iiq3843_utils.py).
- Condición inicial consistente: se resuelven primero las variables algebraicas y luego las
  derivadas iniciales (cells/methods/initialize_dae_state.py).
- Parche del curso en submesh.py (commit 4d70ba3): factor 1/dx_face en el operador de difusión
  uniforme y distancias entre centros en el no uniforme. No es parte de la modificación del proyecto.
-->

### 6.2 Implementación numérica de la modificación

- **Dónde está:** `rfbmodel1D-master/src/donnan_membrana.py` (equilibrio Donnan y κ_D) y la
  subclase `CeldaDonnan` en `rfbmodel1D-master/tutoriales/P01_inicio.py`. No se modificó nada
  dentro de `rfbmodel1D/`.
- **Cómo se engancha:** el residuo del DAE llama a `update_kappa_io_m` en cada evaluación.
  `CeldaDonnan` redefine ese método: calcula κ_m(λ) con el método original y lo multiplica por f.
- **Ecuación no lineal del Donnan:** g(Δφ_D) = Σ z_i c_i,s exp(−z_i F Δφ_D/RT) − c_f,poro = 0 se
  resuelve con `scipy.optimize.brentq` en el intervalo [−0,3; +0,3] V, con xtol = rtol = 10⁻¹⁵.
  g es estrictamente decreciente (dg/dΔφ_D = −F/(RT)·Σ z_i² c_i,m < 0), así que la raíz es única.
  Se resuelve dos veces por evaluación del residuo: con y sin vanadio.
- **Precisión del Donnan:** residuo de electroneutralidad relativo ≤ 9×10⁻¹⁴; error frente a la
  solución analítica del caso 1:1 (c_H,m = c_f/2 + √(c_f²/4 + c_s²)) de 9×10⁻¹⁵.

### 6.3 Estabilidad: problema encontrado y solución

<!-- Redactar con palabras propias. Los hechos son estos: -->

- **Problema:** en la primera versión, f se calculaba con el H⁺ de la cara (c_H\*) leído de
  `cell.bc`. Ese valor lo escribe `update_BC_cathode_membrane` *después* de `update_kappa_io_m`
  dentro del mismo residuo, así que f usaba el c_H\* de la evaluación **anterior** (en la primera
  evaluación, c_H\* = 0). El residuo dejaba de ser una función solo del estado y, y el integrador
  BDF no convergía: la corrida terminaba con i_io = −736 A/m² en vez de −500 A/m².
- **Solución:** usar H⁺ y HSO₄⁻ del último nodo del cátodo, que vienen en y (las mismas
  concentraciones del nodo de donde el modelo saca c_V4 y c_V5). La diferencia de H⁺ entre ese
  nodo y c_H\* es de ~1 mol/m³ (4983 frente a 4984).
- **Prueba:** `tutoriales/test_acople_donnan.py` evalúa el residuo en y0, luego en otro estado y
  otra vez en y0. Con la solución la diferencia es 0; con la versión vieja es 0,32.
- **No hubo que cambiar el método existente:** las 9 corridas convergen con las mismas
  tolerancias y la misma malla del código original.

### 6.4 Precisión: estudio de malla y de tolerancia

Caso a SoC 0,2 (donde el efecto es mayor); en cada configuración se corren el caso base y el
caso nuevo. Script: `tutoriales/P01_convergencia.py`; datos: `resultados/P01_convergencia.csv`.

![Estudio de malla y tolerancia](rfbmodel1D-master/resultados/P01_fig_convergencia.png)

**Malla** (error relativo respecto de la malla 200/120):

| (NC, NM) | ΔΦ_m nuevo [mV] | ΔΦ_m nuevo, espesor completo [mV] | ΔΦ_m nuevo / ΔΦ_m base | f | ΔV [mV] | ΔP [W/m²] |
| --- | --- | --- | --- | --- | --- | --- |
| (50, 30) | 16,170 (2,4 %) | 16,728 (0,16 %) | 1,2203 (0,045 %) | 0,81949 (0,045 %) | −3,266 (0,38 %) | 1,633 (0,38 %) |
| **(100, 60), usada** | 16,431 (0,79 %) | 16,710 (0,055 %) | 1,2199 (0,016 %) | 0,81973 (0,016 %) | −3,258 (0,13 %) | 1,629 (0,13 %) |
| (200, 120) | 16,562 | 16,701 | 1,2197 | 0,81986 | −3,254 | 1,627 |

**Tolerancia** (rtol = 10⁻⁶·factor y atol = atol_guía·factor; error relativo respecto del factor 0,01):

| Factor | rtol | Pasos (caso nuevo) | ΔΦ_m nuevo | f | ΔV | ΔP |
| --- | --- | --- | --- | --- | --- | --- |
| 10 | 10⁻⁵ | 21 | 8×10⁻⁵ % | 9×10⁻⁶ % | 9×10⁻⁵ % | 9×10⁻⁵ % |
| **1, usada** | 10⁻⁶ | 37 | 5×10⁻⁴ % | 5×10⁻⁷ % | 5×10⁻⁴ % | 5×10⁻⁴ % |
| 0,1 | 10⁻⁷ | 67 | 3×10⁻⁵ % | 9×10⁻⁷ % | 3×10⁻⁵ % | 3×10⁻⁵ % |
| 0,01 | 10⁻⁸ | 116 | — | — | — | — |

<!--
Ideas para la redacción:
- Con la malla y la tolerancia usadas, f, el cociente ΔΦ_m nuevo/base, ΔV y ΔP dependen de la
  discretización en ≤ 0,13 %, y de la tolerancia en < 0,001 %.
- ΔΦ_m (definición de la guía: Φ del último centro de celda − Φ del primero) converge con orden 1
  porque cubre solo (NM − 1)/NM del espesor (98,3 % con NM = 60). Llevada al espesor completo
  cambia < 0,06 %. El sesgo es igual en el caso base y en el nuevo, por eso no afecta la comparación.
-->

## 9. Análisis e interpretación de resultados

<!--
Criterio 9: comparación CUANTITATIVA caso base vs. caso nuevo (tablas o figuras con diferencias
relativas), interpretada con los fenómenos físicos y con la métrica de rendimiento.
Caso base = rfbmodel1D original sin modificar (clase Cell). Caso nuevo = CeldaDonnan, c_f por
volumen de poro. La base hidratada se muestra como sensibilidad.
Script: tutoriales/P01_comparacion.py; datos: resultados/P01_comparacion_base_vs_nuevo.csv.
-->

![Figura principal](rfbmodel1D-master/resultados/P01_fig_principal.png)

Descarga galvanostática a 500 A/m², 32 °C, 300 s. Δ = nuevo − base; ΔP = |i|·(V_base − V_nuevo)
es la potencia perdida extra por unidad de área.

| SoC | Caso | f | κ_m [S/m] (Δ%) | ΔΦ_m [mV] (Δ%) | V [V] | ΔV [mV] (Δ%) | ΔP [W/m²] (% de P_base) |
| --- | --- | --- | --- | --- | --- | --- | --- |
| 0,2 | **Base** | 1 | 4,646 | 13,47 | 1,0574 | — | — (P = 528,7) |
| 0,2 | **Nuevo (poro)** | 0,8197 | 3,809 (−18,0 %) | 16,43 (+22,0 %) | 1,0542 | −3,26 (−0,31 %) | **1,63 (0,31 %)** |
| 0,2 | Sensibilidad (hidratada) | 0,9646 | 4,482 (−3,5 %) | 13,96 (+3,7 %) | 1,0569 | −0,55 (−0,05 %) | 0,27 (0,05 %) |
| 0,5 | **Base** | 1 | 4,617 | 13,56 | 1,0967 | — | — (P = 548,4) |
| 0,5 | **Nuevo (poro)** | 0,8438 | 3,896 (−15,6 %) | 16,07 (+18,5 %) | 1,0940 | −2,76 (−0,25 %) | **1,38 (0,25 %)** |
| 0,5 | Sensibilidad (hidratada) | 0,9691 | 4,474 (−3,1 %) | 13,99 (+3,2 %) | 1,0963 | −0,48 (−0,04 %) | 0,24 (0,04 %) |
| 0,9 | **Base** | 1 | 4,578 | 13,68 | 1,1494 | — | — (P = 574,7) |
| 0,9 | **Nuevo (poro)** | 0,8907 | 4,078 (−10,9 %) | 15,35 (+12,3 %) | 1,1475 | −1,85 (−0,16 %) | **0,92 (0,16 %)** |
| 0,9 | Sensibilidad (hidratada) | 0,9774 | 4,475 (−2,3 %) | 13,99 (+2,3 %) | 1,1490 | −0,35 (−0,03 %) | 0,17 (0,03 %) |

<!--
Interpretación: hechos que salen del código, para redactar con palabras propias.
- El vanadio baja κ porque DESPLAZA protones de la membrana, no porque conduzca: el H+ aporta
  98,8–99,6 % de κ_D y el vanadio < 0,2 %. A SoC 0,2 el H+ en la membrana baja de 8367 a
  6805 mol/m³ (−19 %). Ver resultados/P01_rev_aportes_kappa.csv.
- El efecto es mayor a SoC bajo porque domina el VO2+ (z = 2): el reparto Donnan es exp(−z·u),
  así que se concentra más en la membrana y desplaza más protones que el VO2+ dioxo (z = 1).
  Ver la Fig. 1 (resultados/P01_fig1_cm_vs_soc.png) y la Fig. 2 (resultados/P01_fig2_kappa_f.png).
- ΔΦ_m sube exactamente como 1/f porque la corriente es fija (ΔΦ_m = i·L/κ_m): 13,47/0,8197 = 16,43 mV.
  Por eso la fracción de la caída óhmica atribuible al vanadio es igual a 1 − f.
- La pérdida de voltaje (3,26 mV) es algo mayor que el aumento de ΔΦ_m (2,96 mV) porque κ_m también
  entra en el sobrepotencial protónico del ánodo.
- Métrica de rendimiento: ΔP ≤ 1,63 W/m² (≤ 0,31 %). Es pequeña porque la membrana es solo ~1,3 %
  del voltaje de celda en este modelo (13,5 mV de ~1,06 V), aunque su resistencia sube 12–22 %.
- Con c_f por volumen hidratado el efecto sería ~5 veces menor (sensibilidad en gris en la figura).
-->

## 10. Conclusiones, limitaciones y trabajo futuro

### 10.1 Conclusiones

<!--
Conclusiones RESPALDADAS por los resultados de la sección 9 (con sus números). Responder la
pregunta del proyecto: cuánto baja κ de la membrana entre SoC 0,2 y 0,9 por el vanadio absorbido
según Donnan, y cuánto cambia la caída óhmica y el voltaje a 500 A/m².
-->

### 10.2 Limitaciones

<!--
Cuantificadas con resultados/P01_rev_sensibilidad.csv (cambio relativo de 1 − f, base poro,
SoC 0,2 / 0,5 / 0,9). Redactar cada una en una o dos líneas.
-->

| Limitación | Efecto en 1 − f (SoC 0,2 / 0,5 / 0,9) |
| --- | --- |
| Actividades iguales a concentraciones (corrección de Güntelberg) | +6 / +5 / +5 % |
| Actividades con γ_s/γ_m entre 0,8^z² y 1,25^z² | entre −12 % y +20 % |
| D_SO₄²⁻ = D_HSO₄⁻ (probado entre 0 y 2·D_HSO₄⁻) | ±2 % |
| f uniforme en la membrana (si el V bajara linealmente hacia el ánodo) | −37 / −40 / −44 % → el resultado es una cota superior |
| ε obtenido de c_f en vez del λ local del modelo (10,03) | −5 % |
| D_V de la rama `vanadium_uptake` del código original | −30 / −27 / −22 % |
| Donnan ideal: coeficientes de reparto > 1 (1,88 para VO²⁺), mientras `update_vanadium` usa ≈ 0,1 | no cuantificado |
| Membrana sin cruce de vanadio (pared sin flujo en el modelo) | no cuantificado |

### 10.3 Trabajo futuro

<!--
Ideas que salen de las limitaciones (elegir y redactar): coeficientes de actividad en ambas fases;
perfil de vanadio en la membrana con cruce (crossover); difusividades de vanadio medidas en la
membrana; dependencia de c_f,poro con λ local; ciclo completo de carga y descarga con CeldaDonnan
(la guía P01 lo propone como "ampliado"; su script 02_ciclo_carga_descarga.py no está en este repositorio).
-->

## Referencias

<!-- Al menos 2 referencias para el modelo físico (criterio 3) y la cita completa del código
rfbmodel1D sin modificar (criterio 6). -->
