# Modelo: uptake de vanadio en la membrana de una HVRFB y su efecto en la conductividad iónica

<!--
Este archivo cubre los criterios 3 (modelo físico), 4 (esquema) y 5 (modelo matemático) de la
rúbrica, que valen 30 % de la nota. Los comentarios como este no se ven en GitHub: son una guía
para escribir y se pueden borrar al terminar.
Mantener la MISMA nomenclatura en el esquema, en las ecuaciones y en la tabla de la sección 4.
-->

## 1. Descripción del modelo físico

### 1.1 Sistema

<!--
Describir la celda HVRFB y el dominio 1D que resuelve rfbmodel1D:
tanque de catolito → cátodo poroso (fieltro) → membrana tipo Nafion → ánodo (capa catalítica + GDL, H2).
Condiciones de operación usadas: descarga galvanostática a 500 A/m², 32 °C, SoC 0,2 / 0,5 / 0,9,
300 s. Electrolito: c_V = 1000 mol/m³, c_H = 4963 mol/m³, c_HSO4 = 2978 mol/m³ (tanque).
Membrana: espesor 127 µm, c_f = 1390 mol/m³.
-->

### 1.2 Fenómenos considerados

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

### 1.3 Supuestos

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

## 2. Esquema físico

<!--
Criterio 4: esquema detallado y estético con los flujos de MASA, ENERGÍA y MOMENTUM, con la misma
nomenclatura de la sección 4. Ideas de flujos a mostrar:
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

## 3. Modelo matemático

### 3.1 Ecuaciones del modelo original (rfbmodel1D)

<!--
Criterio 5: TODAS las ecuaciones de conservación y constitutivas relevantes del modelo original:
conservación de especies en el cátodo, conservación de carga (iónica y electrónica), cinética
Butler–Volmer, balance del tanque, transporte de agua en la membrana (λ), Ohm en la membrana con
κ(λ), ánodo. Fuente: código en rfbmodel1D-master/rfbmodel1D/ (residuo en
cells/DAE/dae_residual_full_cell.py) y sus referencias.
-->

### 3.2 Modificación: equilibrio Donnan y conductividad de la membrana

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
y por qué se usa el cociente f y no κ_D absoluto. Δφ_D se resuelve con brentq (eso va en métodos numéricos).
-->

## 4. Nomenclatura y parámetros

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

<!-- Agregar aquí los símbolos de las ecuaciones del modelo original (sección 3.1). -->

## Referencias

<!-- Al menos 2 referencias para el modelo físico (criterio 3). Incluir la cita completa de rfbmodel1D. -->
