# Modelación del uptake de vanadio en membrana y análisis de conductividad iónica

**IIQ3843** · Francesca De Col · Diciembre 2026

<!--
Los títulos llevan el número del criterio de la rúbrica: 1 (tecnología), 2 (brecha, modificación
y resultado), 7 (estructura del código), 8 (reproducibilidad y verificación) y 10 (resumen de
conclusiones). Los criterios 3, 4, 5, 6, 9 y 10 completos están en modelo.md. Los comentarios
como este no se ven en GitHub: son una guía para escribir y se pueden borrar al terminar.
Si quieres, agrega el nombre completo del curso en la línea de arriba.
-->

En una batería de flujo híbrida hidrógeno–vanadio (HVRFB), la membrana de Nafion absorbe parte
del vanadio del electrolito. Este proyecto agrega ese efecto al modelo 1D rfbmodel1D mediante un
equilibrio Donnan: el vanadio absorbido baja la conductividad iónica de la membrana entre 11 y
18 % y, a 500 A/m², la celda pierde 0,9–1,6 W/m² respecto del modelo original. El modelo completo
está en [modelo.md](modelo.md).

<!-- Frase de introducción: reescríbela con tus palabras si quieres; los números salen de la figura. -->

![Figura principal: caída de conductividad de la membrana y pérdida de potencia por vanadio absorbido](rfbmodel1D-master/resultados/P01_fig_principal.png)

*Figura principal. Efecto del vanadio absorbido por la membrana en una HVRFB descargando a
500 A/m² y 32 °C. (a) Caída de la conductividad iónica de la membrana, 1 − f, en función del
estado de carga (SoC); la línea es el equilibrio Donnan con la composición del tanque y los puntos
son la simulación acoplada. (b) Potencia perdida respecto del caso base (rfbmodel1D sin
modificar). En azul, el caso nuevo con la carga fija por volumen de poro (5902 mol/m³); en gris,
la sensibilidad con la carga fija por volumen hidratado (1390 mol/m³). Generada con
`tutoriales/P01_comparacion.py`.*

## 1. Tecnología e impacto en la transición energética

<!--
Criterio 1: explicar la tecnología (batería de flujo híbrida hidrógeno–vanadio, HVRFB) y su
impacto en la transición energética. Al menos 3 referencias bibliográficas y 1 referencia
industrial o de prensa.
-->

## 2. Brecha, modificación y resultado principal

### 2.1 Brecha

<!--
Brecha en la literatura (con referencias). Desde el código: el modelo original calcula κ de la
membrana solo con el contenido de agua, κ(λ), suponiendo que todos los sitios fijos están ocupados
por protones (c_H = c_f), e ignora el vanadio absorbido. La opción vanadium_uptake=True del código
falla al inicializar y usa coeficientes de reparto empíricos ≈ 0,1.
-->

### 2.2 Modificación al código

<!--
Explicar con palabras propias. Hechos:
- Equilibrio Donnan en la cara cátodo/membrana para H+, VO2+ (z = 2), VO2+ (z = 1), HSO4- y SO4 2-.
- Conductividad por Nernst–Einstein; factor f = κ_D(con vanadio)/κ_D(sin vanadio) que multiplica
  la κ(λ) original en cada evaluación del modelo.
- Carga fija por volumen de líquido de poro: c_f,poro = c_f/ε = 5902 mol/m³ (ε = 0,2355).
- Implementado sin tocar rfbmodel1D/: módulo src/donnan_membrana.py y subclase CeldaDonnan
  (ver sección 7). Ecuaciones en modelo.md, sección 5.2.
-->

### 2.3 Resultado principal

<!-- Explicar la figura de arriba. Números (caso nuevo vs. caso base, 500 A/m²): -->

| SoC | Caída de κ de la membrana | Caída óhmica de la membrana, ΔΦ_m | Pérdida de voltaje | Potencia perdida extra |
| --- | --- | --- | --- | --- |
| 0,2 | −18,0 % | 13,47 → 16,43 mV (+22,0 %) | −3,26 mV | 1,63 W/m² (0,31 %) |
| 0,5 | −15,6 % | 13,56 → 16,07 mV (+18,5 %) | −2,76 mV | 1,38 W/m² (0,25 %) |
| 0,9 | −10,9 % | 13,68 → 15,35 mV (+12,3 %) | −1,85 mV | 0,92 W/m² (0,16 %) |

Comparación completa e interpretación: [modelo.md, sección 9](modelo.md#9-análisis-e-interpretación-de-resultados).

## 7. Estructura del código

El código original del curso está en `rfbmodel1D-master/rfbmodel1D/` y **no se modificó** (salvo
el parche del curso en `meshes/grid_creation/submesh.py`, commit `4d70ba3`). La modificación del
proyecto está en:

| Archivo | Qué contiene |
| --- | --- |
| `rfbmodel1D-master/src/donnan_membrana.py` | Equilibrio Donnan, κ por Nernst–Einstein, factor f, base de volumen de c_f |
| `rfbmodel1D-master/tutoriales/P01_inicio.py` | Subclase `CeldaDonnan` (acople con el modelo) y función `correr()` |
| `rfbmodel1D-master/src/test_donnan_membrana.py` | Pruebas del Donnan |
| `rfbmodel1D-master/tutoriales/test_acople_donnan.py` | Prueba del acople (residuo sin memoria) |
| `rfbmodel1D-master/tutoriales/P01_comparacion.py` | Caso base vs. caso nuevo y figura principal |
| `rfbmodel1D-master/tutoriales/P01_convergencia.py` | Estudio de malla y de tolerancia |
| `rfbmodel1D-master/tutoriales/P01_figuras_donnan.py` | Fig. 1 y Fig. 2 (Donnan sin simular la celda) |
| `rfbmodel1D-master/tutoriales/P01_revision_sensibilidad.py` | Sensibilidad de los supuestos |

## 8. Reproducibilidad y verificación

### 8.1 Entorno

Python 3.10.6. Dependencias con versiones fijas en
[`rfbmodel1D-master/requirements.txt`](rfbmodel1D-master/requirements.txt) (numpy 2.2.6,
scipy 1.15.3, matplotlib 3.10.9, solve_dae 0.2.4, entre otras). Instalación, desde
`rfbmodel1D-master/`:

```bash
python3.10 -m venv .venv
.venv/bin/pip install -r requirements.txt
```

### 8.2 Ejecutar el caso base y el caso nuevo

Todos los comandos se corren desde `rfbmodel1D-master/`.

Caso base (rfbmodel1D sin modificar), que reproduce la tabla de referencia `resultados/P01_base.csv`:

```bash
.venv/bin/python tutoriales/P01_inicio.py base
```

Caso nuevo (Donnan, base poro) a SoC 0,2 / 0,5 / 0,9 (Tabla 1 de la guía):

```bash
.venv/bin/python tutoriales/P01_inicio.py donnan
```

Comparación caso base vs. caso nuevo, con figura principal (~2 min):

```bash
.venv/bin/python tutoriales/P01_comparacion.py
```

Pruebas:

```bash
.venv/bin/python src/test_donnan_membrana.py
```

```bash
.venv/bin/python tutoriales/test_acople_donnan.py
```

### 8.3 Reproducir cada figura

| Figura | Script |
| --- | --- |
| `resultados/P01_fig_principal.png` (figura principal) | `tutoriales/P01_comparacion.py` |
| `resultados/P01_fig_convergencia.png` (malla y tolerancia) | `tutoriales/P01_convergencia.py` (~2 min) |
| `resultados/P01_fig1_cm_vs_soc.png` (concentraciones en la membrana) | `tutoriales/P01_figuras_donnan.py` |
| `resultados/P01_fig2_kappa_f.png` (κ_D con y sin vanadio, y f) | `tutoriales/P01_figuras_donnan.py` |
| `resultados/P01_tabla1.png` (Tabla 1 de la guía) | `tutoriales/P01_inicio.py donnan` |

### 8.4 Verificación del código

<!-- Redactar en una o dos líneas qué demuestra cada verificación. -->

| Verificación | Criterio | Resultado |
| --- | --- | --- |
| Balance de carga (Faraday): V(IV) formado en tanque + cátodo frente a \|i\|·A·t/F | error < 1 % | 5×10⁻⁶ % |
| Conservación del vanadio total | — | 2×10⁻¹⁰ relativo |
| Corriente iónica en la membrana | \|i_io − (−500)\|/500 < 1 % | −500,000 A/m² en las 9 corridas |
| Electroneutralidad en la membrana (Donnan) | residuo relativo < 10⁻⁸ | ≤ 9×10⁻¹⁴ |
| Caso base reproducible | igual a la tabla de referencia | idéntico bit a bit (también desde un clon del repositorio) |
| Malla y tolerancia | — | f, ΔV y ΔP cambian ≤ 0,13 % (detalle en [modelo.md, sección 6.4](modelo.md#64-precisión-estudio-de-malla-y-de-tolerancia)) |

Revisión detallada de los resultados y de la verificación: [docs/revision_resultados.md](docs/revision_resultados.md).

## 10. Conclusiones (resumen)

<!--
Resumen de dos a cuatro líneas de las conclusiones respaldadas por los resultados. Lo completo
(conclusiones, limitaciones y trabajo futuro) va en modelo.md, sección 10.
-->

Conclusiones completas, limitaciones y trabajo futuro: [modelo.md, sección 10](modelo.md#10-conclusiones-limitaciones-y-trabajo-futuro).

## Declaración de uso de IA

<!--
Obligatoria al final del README (ver la última página de la rúbrica). Registro de qué se hizo con
IA en docs/registro_uso_IA.md. Formato de referencia, el mismo que usa el profesor en la rúbrica:
herramienta y versión, fechas, para qué se usó y qué fue decisión propia y revisión propia.
-->
