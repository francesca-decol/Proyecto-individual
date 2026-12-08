# Registro de uso de IA

Registro breve para la declaración de uso de IA al final del README (exigida por la rúbrica).
Herramienta: Claude Opus 5.5 (Anthropic), usado a través de Claude Code (app de escritorio).
La estudiante definió las tareas, las reglas y los supuestos a revisar, y revisó los resultados.

| Fecha | Qué se hizo con IA | Para qué | Archivos / commits |
| --- | --- | --- | --- |
| 16-11-2026 | Leer el código del modelo (`update_kappa_io_m`, `update_kappa_io_cathode`, `MembraneParams`, residuo) para ubicar de dónde sale c_HSO4 en la cara cátodo/membrana | Entender el acople antes de programar | — |
| 16-11-2026 | Escribir `src/donnan_membrana.py` (Donnan con `brentq`, κ de Nernst–Einstein) y sus pruebas | Paso 5 de la guía P01 | `4ce63af` |
| 16-11-2026 | Script de las Fig. 1 y 2 (c_i,m y κ_D vs. SoC) | Paso 5 | `666880c` |
| 16-11-2026 | Implementar `factor_kappa` en `CeldaDonnan`; detectar y corregir el desfase de c_H\* (el residuo dependía de la evaluación anterior) | Pasos 6 y 7; Tabla 1 | `6ee854c`, `904bacf` |
| 07-12-2026 | Revisión de los resultados en 5 puntos (base de c_f, actividades, composición, Nernst–Einstein, acople) | Saber si el resultado bajo era un error o un supuesto | `docs/revision_resultados.md` |
| 07-12-2026 | Agregar la opción de base de volumen de c_f (hidratada / poro), sin cambiar el caso principal | Punto 1 de la revisión | `c1afa42` |
| 07-12-2026 | Script de sensibilidad de supuestos (actividades, D_SO4, D_V, perfil de V) y aporte de cada ion a κ | Puntos 2, 4 y 5 | `4eb20c5` |
| 07-12-2026 | Diagnósticos de verificación en cada corrida (balance de Faraday, deriva, convergencia) y opción de correr el `Cell` original | Criterio 8 | `d027de1` |
| 07-12-2026 | Comparación caso base vs. caso nuevo con diferencias relativas, ΔP y figura principal | Criterio 9 | `25f6f65` |
| 07-12-2026 | Prueba que demuestra el arreglo del desfase de c_H\* | Regla: error de código ⇒ prueba | `e253551` |
| 07-12-2026 | Redactar este registro y `docs/revision_resultados.md` | Documentar la revisión | `aaa3923` |
| 07-12-2026 | Cambiar el caso principal a base de poro (a pedido de la estudiante) y regenerar Fig. 1, Fig. 2 y Tabla 1 | Aplicar la recomendación del punto 1 | `57f8555` |
| 08-12-2026 | Rehacer la figura principal con el caso de poro como protagonista | Criterio 2 | ver `git log` |
| 08-12-2026 | Estudio de malla y de tolerancia; detectar que ΔΦ_m de la guía cubre (NM − 1)/NM del espesor | Criterio 6 | ver `git log` |

Decisión de la estudiante (07-12-2026): la base de poro pasa a ser el caso principal.
Todo lo escrito por la IA debe ser revisado antes de pasar al README y a `modelo.md`.
