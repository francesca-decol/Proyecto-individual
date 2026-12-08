# Revisión de los resultados numéricos del caso nuevo (Donnan)

Proyecto individual IIQ3843, P01: uptake de vanadio en la membrana de una HVRFB.
Fase 1 de la entrega final: revisar que el equilibrio Donnan esté bien planteado e implementado,
antes de redactar `modelo.md` y el README. Fecha: 07-12-2026.

> **Decisión (07-12-2026):** el caso nuevo principal pasa a la **base de poro**
> (c_f,poro = 5902 mol/m³). Es la constante `BASE_PRINCIPAL = "poro"` en
> `tutoriales/P01_inicio.py`. La base hidratada sigue disponible con `base="hidratada"`, como
> sensibilidad. El caso base (código original) no cambia.

**Pregunta:** el caso nuevo baja la conductividad de la membrana solo 3,5 % (SoC 0,2) y 2,3 %
(SoC 0,9). ¿Es un error de código o una consecuencia de cómo está planteado el Donnan?

**Respuesta corta:** no se encontraron errores de código que cambien f. El resultado es bajo por
un **supuesto**: la carga fija se cuenta por volumen de membrana hidratada (c_f = 1390 mol/m³)
y no por volumen del líquido de los poros, que es la base en que se plantea el Donnan. Con
c_f por volumen de poro (5902 mol/m³, con ε = 0,2355 obtenido del propio c_f y de V_m y V_w del
modelo), la caída de κ sube a 18,0 / 15,6 / 10,9 % y la potencia perdida extra pasa de
0,27 a 1,63 W/m² a SoC 0,2.

## Tabla resumen

| Punto | Qué se revisó | Resultado | ¿Error o supuesto? | Propuesta |
| --- | --- | --- | --- | --- |
| 1. Base de volumen de c_f | En qué volumen se cuenta c_f; si el modelo define λ, EW, densidad o ε | El modelo no tiene EW ni densidad, pero V_m = 5,5×10⁻⁴ m³/mol (= EW/ρ = 1,1/2000) y V_w = 1,809×10⁻⁵ m³/mol. Con ellos: λ = 9,366, ε = 0,2355, c_f,poro = 5902 mol/m³. 1 − f pasa de 3,5/3,1/2,2 % a 18,0/15,5/10,6 % (composición de tanque). | **Supuesto** (base inconsistente con el Donnan) | Base poro como caso principal: **aplicado el 07-12-2026**. La hidratada queda como opción `base="hidratada"`. |
| 2. Actividades = concentraciones | Cuánto cambia f con una corrección simple de actividad | Güntelberg en ambas fases: (1 − f) +10 a +17 % relativo (hidratada), +5 % (poro). Con γ_s/γ_m = 0,8^z² o 1,25^z², (1 − f) cambia hasta ±100 % (hidratada) y ±20 % (poro). | **Supuesto** | Dejar como limitación, sin implementar. La base poro es mucho menos sensible a este supuesto. |
| 3. Composición de la solución | Fórmula de SO₄²⁻, c_HSO4 = 3/5 c_H, valencias, caso sin V | Todo correcto. La solución es electroneutra (residuo < 10⁻⁹) y sin V, SO₄ = (c_H − c_HSO4)/2. El Donnan ideal conserva el equilibrio HSO₄⁻/SO₄²⁻ dentro de la membrana. | Sin error | Ninguno. Se agregaron 2 pruebas. |
| 4. Nernst–Einstein | Unidades, F²/(RT), T, D_i, D_SO4, aporte por ion | Unidades correctas (S/m) y T = 305,15 K (`cell.T`). El H⁺ aporta 98–99,6 % de κ_D, así que f ≈ cociente de H⁺ en la membrana. D_SO4 entre 0 y 2·D_HSO4: (1 − f) ±20 % (hidratada), ±2 % (poro). Con las D_V del propio código original (rama `vanadium_uptake`, 2,44×10⁻¹⁰ y 3,28×10⁻¹⁰ m²/s), f > 1 en hidratada y (1 − f) −22 a −30 % en poro. | **Supuesto** (D_SO4 = D_HSO4; D_V de `MembraneParams`) | Mantener las D de `MembraneParams` y declarar ambos supuestos. Las D_V del código original son de otra rama del modelo, que no se usa. |
| 5. Acople y verificación | Convergencia, estado estacionario, i_io, balance, f uniforme, f = 1 | 9 de 9 corridas convergen; i_io = −500,000 A/m²; balance de Faraday con error 5×10⁻⁶ %; ΔΦ_m cambia < 0,05 % en la 2.ª mitad. f = 1 reproduce el Paso 1 bit a bit. El desfase de c_H\* (**error de código**, ya corregido) ahora tiene una prueba. Con un perfil lineal de V en la membrana, (1 − f) bajaría ~40 %. | Desfase c_H\*: **error** (corregido). f uniforme: **supuesto**. | Mantener f uniforme: es coherente con la pared sin flujo de V del modelo y da la cota superior del efecto. Declararlo. |

## 1. Base de volumen de la carga fija

**Qué se revisó.** El Donnan iguala potenciales electroquímicos entre la solución y el
*líquido de los poros* de la membrana. Entonces c_f y las c_i,m deben estar por volumen de
líquido de poro. `MembraneParams.c_f = 1390 mol/m³` está por volumen de membrana hidratada
(polímero + agua): es la misma c_H = c_f que usa `update_kappa_io_m` para κ(λ).

**¿El modelo define λ, EW, densidad o ε?** No hay EW ni densidad explícitos. Sí define:

- `V_m = 5,5e-4 m³/mol`, volumen molar de membrana seca, que equivale exactamente a
  EW/ρ_seca = 1,1 kg/mol / 2000 kg/m³ (tus valores);
- `V_w = 1,809e-5 m³/mol`, volumen molar del agua (tú usaste 1,8×10⁻⁵);
- la fracción de agua f_v = λV_w/(λV_w + V_m), en `update_kappa_io_m`;
- λ como variable de estado de la membrana: en las corridas vale 10,0 en la cara del cátodo y
  11,3 en la del ánodo (SoC 0,2).

Con los valores del modelo, c_f = 1/(V_m + λV_w) da **λ = 9,366**, de ahí
**ε = λV_w·c_f = 0,2355** y **c_f,poro = c_f/ε = 1/(λV_w) = 5902 mol/m³**. Es lo mismo que tu
cálculo (la diferencia por usar 18 en vez de 18,09 cm³/mol está en la 4.ª cifra).

**Reproducción de tu tabla** (1 − f en %, composición de tanque):

| Base | c_f [mol/m³] | SoC 0,2 | SoC 0,5 | SoC 0,9 | Δφ_D a SoC 0,2 | V por sitio fijo (SoC 0,2) |
| --- | --- | --- | --- | --- | --- | --- |
| hidratada | 1390 | 3,5 | 3,1 | 2,2 | −2,0 mV | 0,82 |
| poro, ε = 0,4 | 3475 | 10,5 | 9,0 | 6,4 | −4,9 mV | 0,40 |
| poro, ε = 0,3 | 4633 | 14,2 | 12,2 | 8,5 | −6,5 mV | 0,34 |
| poro, ε = 0,2355 (del modelo) | 5902 | 18,0 | 15,5 | 10,6 | −8,3 mV | 0,30 |
| poro, ε desde λ de la cara (10,03) | 5602 | 17,2 | 14,8 | 10,2 | — | — |

Los números coinciden con los tuyos (prueba `test_base_poro`).

**Por qué la base cambia tanto el resultado.** Con c_f = 1390 frente a ~5000 mol/m³ de H⁺ en la
solución, el potencial Donnan es de apenas −2 mV: la membrana casi no excluye ácido y el
vanadio entra junto con él (0,82 V por sitio fijo). Con c_f,poro = 5902 el potencial es −8,3 mV.
Como el reparto es exp(−z·u), un ion con z = 2 (VO²⁺) se concentra el doble, en el exponente,
que uno con z = 1. El VO²⁺ desplaza entonces más H⁺: en la membrana sin vanadio hay
8367 mol/m³ de H⁺, y con vanadio a SoC 0,2 hay 6805 (−19 %). En base hidratada la caída es
5594 → 5346 (−4 %).

**Clasificación:** supuesto. El código hace lo que se le pide; la inconsistencia está en la base
de volumen.

**Cambio hecho:** `c_f_base(base)` en `src/donnan_membrana.py` y `BASE_CF` en
`tutoriales/P01_inicio.py`. Desde el 07-12-2026, el caso principal es `"poro"`
(`BASE_PRINCIPAL`).

**Recomendación:** base poro con ε desde c_f (0,2355). Así ε no depende del agua, que no es el
tema del proyecto, y se usan solo parámetros del modelo. Usar el λ local cambiaría (1 − f) en
−5 %, lo que puede ir como sensibilidad.

**Observación interna del código (no es una comparación con literatura).** `update_vanadium`
fija en la membrana c_V4,m = 0,1229·c_V4,s y c_V5,m = 0,0952·c_V5,s, es decir, coeficientes de
reparto ≈ 0,1. Un Donnan ideal siempre da coeficientes de reparto > 1 para cationes con carga
fija negativa: 1,16 (hidratada) o 1,88 (poro) para VO²⁺. Solo efectos no ideales (actividades,
exclusión por tamaño o hidratación) podrían dar un coeficiente < 1. Esto conviene declararlo como
limitación del Donnan ideal en `modelo.md`. Esos coeficientes no se usan para calcular f.

## 2. Actividades iguales a concentraciones

**Qué se revisó.** Con actividades, el Donnan es γ_i,m c_i,m = γ_i,s c_i,s exp(−z_i u). Eso
equivale a resolver el Donnan ideal con una solución efectiva c_i,s·γ_i,s/γ_i,m. Se evaluaron
dos correcciones simples, sin implementarlas en el modelo (`tutoriales/P01_revision_sensibilidad.py`):

- **Güntelberg** (log₁₀γ = −A z² √I/(1+√I), A = 0,514) en ambas fases, con I de la membrana
  autoconsistente (la carga fija cuenta como ion monovalente);
- **razón genérica** γ_s/γ_m = r^(z²), con r = 0,8 y 1,25.

| Variante | Base | 1 − f [%] SoC 0,2 / 0,5 / 0,9 | Cambio relativo de (1 − f) |
| --- | --- | --- | --- |
| Ideal (actual) | hidratada | 3,55 / 3,07 / 2,22 | — |
| Güntelberg | hidratada | 3,91 / 3,42 / 2,59 | +10 / +11 / +17 % |
| γ_s/γ_m = 0,8^z² | hidratada | 2,30 / 3,21 / 4,56 | −35 / +5 / +106 % |
| γ_s/γ_m = 1,25^z² | hidratada | 7,35 / 5,26 / 0,79 | +107 / +71 / −64 % |
| Ideal (actual) | poro | 18,05 / 15,51 / 10,65 | — |
| Güntelberg | poro | 19,08 / 16,36 / 11,16 | +6 / +5 / +5 % |
| γ_s/γ_m = 0,8^z² | poro | 15,96 / 14,74 / 12,72 | −12 / −5 / +20 % |
| γ_s/γ_m = 1,25^z² | poro | 20,12 / 16,58 / 8,36 | +12 / +7 / −22 % |

**Lectura.** Si los coeficientes de actividad son parecidos en ambas fases (Güntelberg), el
efecto es moderado. Si difieren entre fases, la base hidratada se vuelve muy sensible, porque
su potencial Donnan es tan pequeño que cualquier factor de reparto lo domina. La base poro
es mucho más robusta.

**Clasificación:** supuesto. **Propuesta:** dejarlo como limitación en `modelo.md`.

## 3. Composición de la solución

- **SO₄²⁻ por electroneutralidad:** c_H + 2c_V4 + c_V5 = c_HSO4 + 2c_SO4 ⇒
  c_SO4 = (2c_V4 + c_V5 + c_H − c_HSO4)/2. Es la misma fórmula de `update_kappa_io_cathode`. ✅
- **c_HSO4 = 3/5·c_H:** es la condición inicial del tanque en `construir_celda`
  (`iiq3843_utils.py`). Solo se usa en las curvas con composición de tanque. En la simulación
  acoplada se usa el HSO₄⁻ del último nodo del cátodo (≈ 2992 mol/m³, frente a 2978 en el
  tanque). ✅
- **Valencias:** H⁺ +1, VO²⁺ (V(IV)) +2, VO₂⁺ (V(V)) +1, HSO₄⁻ −1, SO₄²⁻ −2. ✅
- **Caso sin vanadio:** `sin_vanadio()` pone c_V4 = c_V5 = 0 y recalcula SO₄ = (c_H − c_HSO4)/2.
  Esto equivale a quitar las sales VOSO₄ y (VO₂)₂SO₄, manteniendo el ácido. ✅
- **Extra:** el Donnan ideal respeta el equilibrio HSO₄⁻ ⇌ H⁺ + SO₄²⁻ dentro de la membrana,
  porque el cociente c_H·c_SO4/c_HSO4 queda igual (exp(−u)·exp(2u)/exp(u) = 1). ✅

**Clasificación:** sin errores. **Pruebas nuevas:** `test_composicion_solucion` y
`test_equilibrio_bisulfato_se_conserva`.

## 4. Conductividad (Nernst–Einstein)

**Unidades.** F²/(RT)·D·c → [C²/mol²]/[J/mol]·[m²/s]·[mol/m³] = C²/(J·s·m) = A/(V·m) = S/m. ✅
F = 96485,33 C/mol y R = 8,314 J/(mol·K), los mismos de `cellparams`. T = 305,15 K: en la
simulación se usa `cell.T` (32 °C, desde `configurar`). ✅
D_i,m de `MembraneParams`: H⁺ 3,35×10⁻⁹, VO²⁺ 5×10⁻¹², VO₂⁺ 1,17×10⁻¹², HSO₄⁻ 4×10⁻¹¹ m²/s.
SO₄²⁻: no hay dato, se supone igual a HSO₄⁻.

**Aporte de cada ion a κ_D** (composición de tanque):

| Base | SoC | Caso | Δφ_D [mV] | H⁺ | VO²⁺ | VO₂⁺ | HSO₄⁻ | SO₄²⁻ | κ_D [S/m] |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| hidratada | 0,2 | con V | −1,95 | 65,71 (97,9 %) | 0,07 (0,1 %) | 0,00 | 0,41 (0,6 %) | 0,96 (1,4 %) | 67,14 |
| hidratada | — | sin V | −3,15 | 68,77 (98,8 %) | — | — | 0,39 (0,6 %) | 0,46 (0,7 %) | 69,61 |
| hidratada | 0,9 | con V | −2,43 | 66,91 (98,3 %) | 0,01 | 0,00 | 0,40 (0,6 %) | 0,75 (1,1 %) | 68,07 |
| poro | 0,2 | con V | −8,30 | 83,65 (98,8 %) | 0,11 (0,1 %) | 0,00 | 0,32 (0,4 %) | 0,59 (0,7 %) | 84,67 |
| poro | — | sin V | −13,73 | 102,85 (99,6 %) | — | — | 0,26 (0,3 %) | 0,21 (0,2 %) | 103,32 |
| poro | 0,9 | con V | −10,69 | 91,60 (99,2 %) | 0,02 | 0,01 | 0,29 (0,3 %) | 0,40 (0,4 %) | 92,32 |

(Columnas de iones en S/m. El caso sin V es el mismo para todos los SoC, porque la solución sin
V no depende del SoC.)

**Lectura.** El H⁺ lleva casi toda la corriente. El vanadio baja κ porque desplaza H⁺ de la
membrana, no porque conduzca: su aporte es < 0,2 %. Por eso f ≈ c_H,m(con V)/c_H,m(sin V).
κ_D absoluto (67–103 S/m) es mayor que la κ(λ) del modelo (≈ 4,6 S/m), porque las D_i,m no
incluyen el efecto de λ. Por eso se usa el cociente f, como indica la guía.

**Sensibilidad a las D supuestas** (cambio relativo de 1 − f, SoC 0,2 / 0,5 / 0,9):

| Variante | hidratada | poro |
| --- | --- | --- |
| D_SO4 = 0 | +21 / +20 / +20 % | +2 / +2 / +2 % |
| D_SO4 = D_HSO4/2 | +11 / +10 / +10 % | +1 / +1 / +1 % |
| D_SO4 = 2·D_HSO4 | −21 / −20 / −20 % | −2 / −2 / −2 % |
| D_V = 0 | +3 / +2 / +1 % | +1 / +1 / +0 % |
| D_V del código original (2,44×10⁻¹⁰, 3,28×10⁻¹⁰) | f > 1 (1 − f = −1,5 / −0,8 / −0,1 %) | −30 / −27 / −22 % |

**Clasificación:** supuestos (D_SO4 = D_HSO4; D_V de `MembraneParams`). El código original tiene
dos juegos de D_V: `MembraneParams` (5×10⁻¹², 1,17×10⁻¹²) y los valores escritos a mano en la
rama `vanadium_uptake` de `update_kappa_io_m` (2,44×10⁻¹⁰, 3,28×10⁻¹⁰), que no se usa y falla
al inicializar. **Propuesta:** mantener `MembraneParams` y declarar los dos supuestos. En base
poro, la incertidumbre por D_SO4 es despreciable (±2 %).

## 5. Acople y verificación

| Verificación | Criterio | Resultado (9 corridas: base, hidratada y poro × 3 SoC) |
| --- | --- | --- |
| Convergencia de `solve_dae` | `sol.success` | 9/9 ✅ |
| Corriente iónica en la membrana | \|i_io − (−500)\|/500 < 1 % | i_io = −500,000 A/m² en todas ✅ |
| **Balance de carga (Faraday)** | V(IV) formado en tanque + cátodo vs. \|i\|·A·t/F, error < 1 % | error = −5×10⁻⁶ % (3,8866×10⁻³ mol en 300 s) ✅ |
| Conservación del vanadio total | — | 2×10⁻¹⁰ relativo ✅ |
| Estado (cuasi)estacionario | cambio de ΔΦ_m en la 2.ª mitad de la corrida | < 0,05 % en todas ✅ |
| f = 1 reproduce el caso base | Paso 1 de la guía | bit a bit (proceso nuevo) ✅ |
| Caso base con `Cell` original | igual al Paso 1 | bit a bit en proceso nuevo; 1×10⁻¹¹ si corre después de otras corridas (*) ✅ |
| Residuo sin memoria (arreglo c_H\*) | r(y0) igual antes y después de evaluar otro y | diferencia 0 (versión vieja: 0,32) ✅ |

**Sobre el estado estacionario.** El voltaje sigue bajando ~0,75 mV entre t = 150 y 300 s,
pero eso es lo que debe bajar el OCV porque el tanque se descarga (SoC −0,4 % en 150 s ⇒
≈ 0,64 mV). La celda está en estado cuasiestacionario, y la deriva viene solo del tanque. El caso
base y el nuevo terminan con el mismo SoC (la carga pasada es la misma), así que la comparación
es justa.

(*) El modelo original guarda las condiciones de borde en un diccionario de módulo compartido
entre celdas (`bcs` en `params.py`). Una corrida previa cambia el punto de partida de la
inicialización en ~10⁻¹³ relativo. Es despreciable, pero por eso la comparación usa una
tolerancia de 10⁻⁹ y `P01_inicio.py base` corre en un proceso nuevo.

**El error de código del acople (desfase de c_H\*).** `factor_kappa` leía c_H\* de `cell.bc`,
pero ese valor lo escribe `update_BC_cathode_membrane` después de `update_kappa_io_m`. Así el
residuo dependía de la evaluación anterior (en la primera, c_H\* = 0). Se corrigió usando H⁺ y
HSO₄⁻ del último nodo del cátodo, que vienen en el estado y. La prueba
`tutoriales/test_acople_donnan.py` lo demuestra.

**f uniforme con la composición de la cara del cátodo.** El modelo trata la membrana como una
pared sin flujo de vanadio (no hay cruce). En estado estacionario, sin flujo, la concentración
de V en la membrana es uniforme e igual a la de equilibrio con la cara del cátodo. Usar el mismo
f en todos los nodos es coherente con esa premisa y da la cota superior del efecto. Si en cambio
el vanadio cayera linealmente hasta cero en la cara del ánodo (resistencias en serie), (1 − f)
bajaría ~40 % (hidratada: 2,2 / 1,8 / 1,2 %; poro: 11,3 / 9,3 / 6,0 %).
**Clasificación:** supuesto. **Propuesta:** mantenerlo y declararlo.

## Comparación CASO BASE vs. CASO NUEVO (criterio 9)

Descarga galvanostática a 500 A/m², 32 °C, 300 s. Caso base = `Cell` original sin modificar.
Δ = nuevo − base. ΔP = |i|·(V_base − V_nuevo) es la potencia perdida extra por unidad de área.
Archivo: `rfbmodel1D-master/resultados/P01_comparacion_base_vs_nuevo.csv`.

| SoC | Caso | f | κ_m [S/m] | Δκ_m | ΔΦ_m [mV] | Δ(ΔΦ_m) | V [V] | ΔV | P [W/m²] | ΔP [W/m²] |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| 0,2 | base | 1 | 4,646 | — | 13,47 | — | 1,0574 | — | 528,7 | — |
| 0,2 | nuevo, hidratada | 0,9646 | 4,482 | −0,164 (−3,54 %) | 13,96 | +0,49 (+3,67 %) | 1,0569 | −0,55 mV (−0,052 %) | 528,4 | 0,27 (0,052 %) |
| 0,2 | nuevo, poro | 0,8197 | 3,809 | −0,838 (−18,03 %) | 16,43 | +2,96 (+21,99 %) | 1,0542 | −3,26 mV (−0,308 %) | 527,1 | 1,63 (0,308 %) |
| 0,5 | base | 1 | 4,617 | — | 13,56 | — | 1,0967 | — | 548,4 | — |
| 0,5 | nuevo, hidratada | 0,9691 | 4,474 | −0,143 (−3,09 %) | 13,99 | +0,43 (+3,19 %) | 1,0963 | −0,48 mV (−0,043 %) | 548,1 | 0,24 (0,043 %) |
| 0,5 | nuevo, poro | 0,8438 | 3,896 | −0,721 (−15,62 %) | 16,07 | +2,51 (+18,51 %) | 1,0940 | −2,76 mV (−0,252 %) | 547,0 | 1,38 (0,252 %) |
| 0,9 | base | 1 | 4,578 | — | 13,68 | — | 1,1494 | — | 574,7 | — |
| 0,9 | nuevo, hidratada | 0,9774 | 4,475 | −0,103 (−2,26 %) | 13,99 | +0,32 (+2,31 %) | 1,1490 | −0,35 mV (−0,030 %) | 574,5 | 0,17 (0,030 %) |
| 0,9 | nuevo, poro | 0,8907 | 4,078 | −0,501 (−10,93 %) | 15,35 | +1,68 (+12,28 %) | 1,1475 | −1,85 mV (−0,161 %) | 573,8 | 0,92 (0,161 %) |

**Interpretación física.**

- La caída óhmica de la membrana sube exactamente como 1/f, porque ΔΦ_m = i·L/κ_m con i fija.
  Por ejemplo, 13,47/0,8197 = 16,43 mV.
- La pérdida de voltaje (3,26 mV) es algo mayor que el aumento de ΔΦ_m (2,96 mV): κ_m también
  entra en el sobrepotencial protónico del ánodo (`update_BC_membrane_anode`).
- El efecto es mayor a SoC bajo, porque domina el VO²⁺ (z = 2), que se absorbe más y desplaza
  más protones que el VO₂⁺ (z = 1).
- En la métrica de rendimiento, la pérdida es pequeña en potencia: ≤ 0,31 % a 500 A/m² con base
  poro. La razón es que la membrana es solo ~1,3 % del voltaje de celda en este modelo
  (13,5 mV de ~1,1 V). El efecto relativo sobre la resistencia de la membrana, en cambio, es
  grande (+12 a +22 %).

**Figura principal:** `rfbmodel1D-master/resultados/P01_fig_principal.png` (rehecha el
08-12-2026 con el caso de poro como protagonista). (a) 1 − f vs. SoC: caso nuevo (poro) en azul,
con su valor en cada SoC simulado; base hidratada en gris punteado como sensibilidad. (b) ΔP
[W/m²] y su % respecto del caso base a SoC 0,2 / 0,5 / 0,9 (poro en azul y con etiqueta,
hidratada en gris). El título resume el resultado: κ −11 a −18 % y 0,9–1,6 W/m² perdidos.

## Estudio de malla y de tolerancia (criterio 6)

Script: `tutoriales/P01_convergencia.py`. Datos: `resultados/P01_convergencia.csv`. Figura:
`resultados/P01_fig_convergencia.png`. Se hizo a SoC 0,2, donde el efecto es mayor. En cada
configuración se corren el caso base (`Cell` original) y el caso nuevo (poro). Todas convergen
con i_io = −500,000 A/m².

**Malla** (con la tolerancia de la guía). Entre paréntesis, el error relativo respecto de la malla 200/120:

| (NC, NM) | ΔΦ_m base [mV] | ΔΦ_m nuevo [mV] | ΔΦ_m nuevo, espesor completo [mV] | ΔΦ_m nuevo/base | f | ΔV [mV] | ΔP [W/m²] |
| --- | --- | --- | --- | --- | --- | --- | --- |
| (50, 30) | 13,251 (2,4 %) | 16,170 (2,4 %) | 16,728 (0,16 %) | 1,2203 (0,045 %) | 0,81949 (0,045 %) | −3,266 (0,38 %) | 1,633 (0,38 %) |
| **(100, 60), guía** | 13,469 (0,80 %) | 16,431 (0,79 %) | 16,710 (0,055 %) | 1,2199 (0,016 %) | 0,81973 (0,016 %) | −3,258 (0,13 %) | 1,629 (0,13 %) |
| (200, 120) | 13,578 | 16,562 | 16,701 | 1,2197 | 0,81986 | −3,254 | 1,627 |

**Hallazgo de precisión.** ΔΦ_m converge con orden 1 (p = 1,00). La razón es que su definición
en la guía (Φ del último centro de celda − Φ del primero) cubre solo (NM − 1)/NM del espesor: con
NM = 60, el 98,3 %. No es un error del modelo, sino de cómo se mide. Llevada al espesor completo
(× NM/(NM − 1)), ΔΦ_m cambia < 0,06 % con la malla de la guía. No se cambió la definición, porque
la tabla del Paso 1 depende de ella. Además, el sesgo es el mismo para el caso base y el nuevo:
el cociente nuevo/base (+22,0 %), f, ΔV y ΔP cambian ≤ 0,13 % con la malla de la guía.

**Tolerancia** (con la malla de la guía; rtol = 10⁻⁶·factor y atol = atol_guía·factor). Error
relativo respecto del factor 0,01:

| Factor | rtol | Pasos (nuevo) | ΔΦ_m nuevo | f | ΔV | ΔP |
| --- | --- | --- | --- | --- | --- | --- |
| 10 | 10⁻⁵ | 21 | 8×10⁻⁵ % | 9×10⁻⁶ % | 9×10⁻⁵ % | 9×10⁻⁵ % |
| **1, guía** | 10⁻⁶ | 37 | 5×10⁻⁴ % | 5×10⁻⁷ % | 5×10⁻⁴ % | 5×10⁻⁴ % |
| 0,1 | 10⁻⁷ | 67 | 3×10⁻⁵ % | 9×10⁻⁷ % | 3×10⁻⁵ % | 3×10⁻⁵ % |
| 0,01 | 10⁻⁸ | 116 | — | — | — | — |

**Conclusión.** Con la malla y la tolerancia de la guía, los resultados del caso nuevo y su
comparación con el caso base dependen de la discretización en menos de 0,2 %. La tolerancia del
integrador no influye (< 0,001 %). La modificación no generó problemas de estabilidad: todas las
corridas convergen con las mismas tolerancias que el código original.

## Recomendación de supuestos

1. **Cambiar** la base de c_f a volumen de poro (ε = 0,2355 desde c_f, V_m y V_w del modelo).
   **Hecho el 07-12-2026** (`BASE_PRINCIPAL = "poro"`). Es el único punto que cambia el
   resultado de forma importante (×5), es una corrección de planteamiento sin agregar
   fenómenos, y además vuelve el resultado menos sensible a los supuestos 2 y 4.
2. **Mantener y declarar** como limitaciones en `modelo.md`: actividades = concentraciones,
   D_SO4 = D_HSO4, D_i,m independientes de λ, f uniforme en la membrana (cota superior), y la
   observación de que un Donnan ideal no puede dar coeficientes de reparto < 1 como los de
   `update_vanadium`.
3. **No cambiar** las D_V a las de la rama `vanadium_uptake`: son de otra parte del modelo, que
   no se usa.

## Cómo reproducir

Desde `rfbmodel1D-master/`:

```bash
.venv/bin/python src/test_donnan_membrana.py               # pruebas del Donnan (7)
.venv/bin/python tutoriales/test_acople_donnan.py          # prueba del arreglo de c_H*
.venv/bin/python tutoriales/P01_inicio.py base             # caso base = Paso 1, bit a bit
.venv/bin/python tutoriales/P01_revision_sensibilidad.py   # puntos 1, 2, 4 y 5 (sin simular)
.venv/bin/python tutoriales/P01_comparacion.py             # caso base vs. nuevo + figura principal
.venv/bin/python tutoriales/P01_convergencia.py            # estudio de malla y tolerancia (~2 min)
```
