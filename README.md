# Modelación del uptake de vanadio en membrana y análisis de conductividad iónica

## Proyecto Individual Procesamiento de Hidrogeno para Energías Sostenibles IIQ3843 · Francesca De Col · 9 de diciembre 2026

En el presente proyecto se modeló la incorporación del equilibrio de Donnan al modelo rfbmodel 1D (Barros et al., 2026b) de una bateria de flujo hidrógeno-vanadio (HVRFB), con el objetivo de predecir como el vanadio que se absorbe en la membrana de Nafión reduce la conductividad iónica de la batería. Los resultados demuestran que la conductividad baja entre 11 y 18 % y, a 500 A/m², según su estado de carga (SoC). El modelo completo
está en [modelo.md](modelo.md).

Este README contiene los siguientes incisos:
- **Figura Principal**
- **1. Tecnología e impacto en la transición energética**
- **2. Brecha, modificación y resultado principal**
- **7. Estructura del código**
- **8. Reproducibilidad y verificación**
- **Referencias**
- **Declaración de uso de IA**



## Figura principal:
![Figura principal: caída de conductividad de la membrana y pérdida de potencia por vanadio absorbido](rfbmodel1D-master/resultados/P01_fig_principal.png)

*Efecto del vanadio absorbido en la membrana en una HVRFB en proceso de descarga a
500 A/m² y 32 °C. (a) Caída de  conductividad iónica de la membrana en función del
estado de carga (SoC). (b) Potencia perdida respecto al caso base (rfbmodel1D sin
agregar Donnan). En azul, está el caso  con la carga fija por volumen de poro (5902 mol/m³) y en gris, la carga fija por volumen hidratado (1390 mol/m³). La figuta se generó con el codifo en al archivo `tutoriales/P01_comparacion.py`.*

## 1. Tecnología e impacto en la transición energética

Durante el 2025, Chile desperdició 6084 GWh de energía renovable, 7,8 % más que el año anterior (Asociación Chilena de Energías Renovables y Almacenamiento [ACERA], 2026). Este fenómeno se conoce como vertimiento y ocurre cuando se genera más energía de la que se alcanza a consumir, almacenar o transportar, por lo que se detiene la producción de plantas que podrían seguir funcionando. Entre 2022 y mayo de 2025, esto significó 562 millones de dólares en ingresos perdidos (Suárez, 2025).

Pese a que el almacenamiento energético se duplicó a 2071 MW entre junio del 2025 y marzo del 2026 (Neira, 2026), en enero del 2026 se perdió el 22,9 % de la energía solar y eólica generada (Rifo, 2026). La limitación actual de la transición energética no está en la generación sino en el almacenamiento, que debe ser de larga duración para estabilizar la red (Barros et al., 2026a), como el que ofrecen las baterías de flujo.

La ventaja de usar una batería de flujo es que el tamaño del tanque, que determina la cantidad de energía, y el tamaño de la celda, que determina la potencia, se escalan por separado, lo que sirve para almacenamientos de larga duración, que es lo que se necesita para el problema del vertimiento. Las baterías de flujo híbridas, como la de hidrógeno-vanadio (HVRFB), reemplazan una de las mitades de electrolitos líquidos por un electrodo de gas, lo que facilita el balance del electrolito (Barros et al., 2026a). Además, como usan vanadio solo en un lado, necesitan la mitad del electrolito de vanadio que una batería de todo vanadio, lo que representa entre el 30 y el 50% del costo (Nichols, 2024), por lo que se abarata la batería.

La HVRFB funciona con tres componentes principales: el cátodo con VO²⁺/VO₂⁺ en ácido sulfúrico, el ánodo de H₂ gaseoso sobre Pt y una membrana de intercambio catiónico de Nafion (Barros et al., 2026a). Cuando la batería se descarga, los protones H⁺ cruzan la membrana desde el ánodo hacia el cátodo, y los electrones van del ánodo al cátodo por un circuito externo. El rol de la membrana es conducir los H⁺, y en esta batería es la principal fuente de pérdida de voltaje (Ye et al., 2025). Además, tiene un problema. La membrana tiene cargas negativas fijas, que permiten la conducción de protones, pero que también atraen iones de vanadio (VO²⁺ y VO₂⁺) del cátodo, que ocupan el lugar de los protones y reducen su conductividad (Tang et al., 2013; Elgammal et al., 2017). Si la membrana conduce menos, se pierde voltaje, baja la eficiencia y sube el costo por kWh.

## 2. Brecha, modificación y resultado principal

### 2.1 Brecha

En la literatura, las celdas HVRFB tienen su conductividad ajustada pero no predicha a partir de la composición del electrolito. Esto es un problema porque la conductividad cambia con el SoC y una conductividad ajustada no puede reflejar cómo cambia la membrana con el SoC en condiciones distintas a la cual se ajustó. Sí se ha demostrado el efecto de que el vanadio absorbido en la membrana baja la conductividad del Nafion (Tang et al., 2013; Elgammal et al., 2017). Otros estudios modelan la HVRFB y toman esa pérdida como una resistencia ajustada (Ye et al., 2025) o usan el equilibrio de Donnan pero para el cruce de vanadio, no para la conductividad (Lei et al., 2015). Esto indica que el método existe pero aún no se ha conectado en un modelo para la HVRFB, la composición del electrolito para predecir la conductividad según el SoC.

Adicionalmente, el código base (rfbmodel1D; Barros et al., 2026b) también presentó limitaciones respecto al cálculo de conductividad. En primer lugar, la conductividad se calcula usando solo el agua como parámetro y también supone que todos los sitios fijos están ocupados por protones. Además, el código tiene una opción para considerar el vanadio en la membrana (vanadium_uptake=True), pero esta falla al inicializar y, además, calcula el vanadio absorbido con coeficientes fijos medidos experimentalmente (0,12 para V(IV) y 0,10 para V(V)), que no dependen de la composición del electrolito.

### 2.2 Modificación al código

Para solucionar las brechas descritas anteriormente se optó por implementar el equilibrio de Donnan en la interfaz entre la membrana y el cátodo. Este funciona de la siguiente manera: las cargas negativas fijas de la membrana crean una diferencia de potencial en la interfaz (Δφ_D) que atrae cationes y repele aniones con mayor fuerza mientras mayor sea su carga (se favorece VO²⁺). Δφ_D está fijado por electroneutralidad, lo que significa que las cargas de los iones compensan las cargas fijas. Luego, se aplica la ecuación de Nernst-Einstein para encontrar el aporte de cada ion según su carga a la conductividad. Debido a esto el equilibrio Donnan permite predecir la conductividad, que cambia según cada SoC ya que ahí cambia la composición del electrolito.

El código base tomaba la conductividad como κ(λ), luego aplicaba la Ley de Ohm en la membrana, y con eso calculaba la caída óhmica. Los cambios realizados al código consideran el estado de carga. El SoC fija la composición del electrolito (proporción VO²⁺/VO₂⁺), y el modelo de celda calcula cómo queda esa composición en la interfaz. Primero se calcula κ(λ) con el código base, luego se lee la composición del electrolito (VO²⁺, VO₂⁺, H⁺ y HSO₄⁻), lo que depende del SoC, luego se resuelve el equilibrio de Donnan para obtener la composición dentro de la membrana, luego se calcula κ_D con vanadio y sin vanadio, y su cociente f, y por último se corrige la conductividad como κ = κ(λ) · f. El parámetro f conserva el efecto del agua del modelo original.

Para esto, al código base también se le modificó la forma en que se cuantifican las cargas fijas (c_f) que son las cargas negativas de la membrana. El código base usa 1390 mol/m³ pero eso considera el volumen total del Nafion que incluye el polímero de su estructura donde no hay iones, y el agua que llena sus poros, por donde pasa la corriente. Esto es relevante porque Donnan compara el líquido de adentro con el líquido de afuera por lo que se debe ser consistente y contar las cargas fijas por volumen de líquido. Para esto se debió encontrar la fracción de agua (ε). Dividiendo las cargas fijas originales por la fracción de agua se obtuvo c_f,poro = 5902 mol/m³, lo que significa que la carga fija por volumen de líquido es unas 4 veces mayor de lo que se estaba considerando.

La modificación principal al código se encuentra en un nuevo archivo: `src/donnan_membrana.py`. Este incluye dos nuevas funciones. La primera es donnan(), que recibe la composición del electrolito y devuelve la composición dentro de la membrana, y la segunda es kappa_donnan(), que recibe la composición y aplica Nernst-Einstein para retornar la conductividad. Luego, la subclase CeldaDonnan recibe la celda original y reescribe el método "update_kappa_io_m", que el resto del modelo llama en cada evaluación para obtener la conductividad en la membrana. Luego, cuando el código busca κ, llama primero al código original para obtener κ(λ) y luego lo multiplica por f. Cuando f = 1, CeldaDonnan reproduce lo mismo que el caso base. Esto se encuentra más detallado en [modelo.md](modelo.md).

### 2.3 Resultado principal
Como se evidencia en la figura principal, el vanadio absorbido baja la conductividad de la membrana entre 11 y 18% y la celda pierde entre 0,9 y 1,6 W/m² de potencia. Ambos gráficos muestran los resultados usando el volumen de poro y, en gris, la sensibilidad usando el volumen hidratado, con la que el efecto sería unas 5 veces menor; el gráfico de la derecha compara la potencia con el caso base.

El vanadio que se absorbe desplaza a los protones de la membrana, en concreto a SoC 0,2 el H⁺ dentro de la membrana baja de 8367 a 6805 mol/m³. Los protones conducen casi toda la corriente por lo que menos protones significa menos conductividad. El efecto es mayor con la batería descargada (−18 % a SoC 0,2) que cargada (−10,9 % a 0,9). Cuando la batería se descarga domina el VO²⁺, y por Donnan se concentra más en la membrana y desplaza más protones.

El análisis completo se encuentra en [modelo.md, sección 9](modelo.md#9-análisis-e-interpretación-de-resultados).

## 7. Estructura del código

El código base original está en `rfbmodel1D-master/rfbmodel1D/` y este no se modificó (a excepción del parche en `meshes/grid_creation/submesh.py`, commit `4d70ba3`). Todas las modificaciones implementadas en el proyecto están en archivos nuevos, ordenados de la siguiente forma:

**Modificación:**
- `rfbmodel1D-master/src/donnan_membrana.py`: Equilibrio Donnan, conductividad κ_D por Nernst-Einstein, factor f y base de volumen de la carga fija c_f.
- `rfbmodel1D-master/tutoriales/P01_inicio.py`: Subclase `CeldaDonnan`, conecta Donnan con el modelo original, y función `correr()`, que ejecuta una simulación.

**Pruebas:**
- `rfbmodel1D-master/src/test_donnan_membrana.py`: Pruebas del equilibrio Donnan.
- `rfbmodel1D-master/tutoriales/test_acople_donnan.py`: Prueba del acople, comprueba que el residuo no dependa de la iteración anterior.

**Scripts que generan los resultados:**
- `rfbmodel1D-master/tutoriales/P01_comparacion.py`: Comparación caso base vs caso nuevo y figura principal.
- `rfbmodel1D-master/tutoriales/P01_convergencia.py`: Estudio de malla y tolerancia.
- `rfbmodel1D-master/tutoriales/P01_figuras_donnan.py`: Fig. 1 y Fig. 2, calculadas solo con Donnan, sin simular la celda.
- `rfbmodel1D-master/tutoriales/P01_revision_sensibilidad.py`: Sensibilidad de los supuestos.

**Resultados y documentación:**
- `rfbmodel1D-master/resultados/`: figuras y tablas (CSV) generadas por los scripts anteriores.
- `modelo.md`: Descripción del modelo físico, ecuaciones, métodos numéricos, resultados y conclusiones.


## 8. Reproducibilidad y verificación

### 8.1 Entorno y dependencias

Para la ejecución de este proyecto, todos los resultados se obtuvieron usando Python 3.10.6 en macOS. 

Las dependencias se extraen desde lo que fija el código base en [`rfbmodel1D-master/requirements.txt`](rfbmodel1D-master/requirements.txt):

- `numpy==2.2.6`, `scipy==1.15.3` y `pandas==2.3.3`: Para cálculos numéricos y datos.
- `matplotlib==3.10.9`: Para figuras.
- `scikit-learn==1.7.2`: Lo requiere el código base.
- `solve_dae==0.2.4`: Integrador BDF para el sistema de ecuaciones diferenciales-algebraicas.
- `-e .`: instala el paquete `rfbmodel1D` desde la carpeta del repositorio, en modo editable. Así se usa la versión de este repositorio, que incluye el parche del curso en `submesh.py`. La instalación debe hacerse desde el `rfbmodel1D-master/`.

**Instalación paso a paso:**

1. Clonar el repositorio y entrar a la carpeta de el código:

    ```bash
    git clone https://github.com/francesca-decol/Proyecto-individual.git
    cd Proyecto-individual/rfbmodel1D-master
    ```

2. Crear un entorno con Python 3.10:

    ```bash
    python3.10 -m venv .venv
    ```

3. Instalar las dependencias dentro del entorno:

    ```bash
    .venv/bin/pip install -r requirements.txt
    ```

4. Comprobar que la instalación quedó bien (imprime `3.10.6` y `ok`):

    ```bash
    .venv/bin/python -c "import sys, rfbmodel1D, solve_dae; print(sys.version.split()[0]); print('ok')"
    ```

### 8.2 Ejecutar el caso base y el caso nuevo

Todos los comandos se corren desde `rfbmodel1D-master/`. Los resultados (tablas CSV y figuras) quedan guardados en `rfbmodel1D-master/resultados/`.

- **Caso base:** (rfbmodel1D sin modificar). `resultados/P01_base.csv`:

    ```bash
    .venv/bin/python tutoriales/P01_inicio.py base
    ```

- **Caso nuevo:** (Donnan, base de poro) para SoC 0,2, 0,5 y 0,9:

    ```bash
    .venv/bin/python tutoriales/P01_inicio.py donnan
    ```

- **Comparación caso base vs caso nuevo:** Con la figura principal:

    ```bash
    .venv/bin/python tutoriales/P01_comparacion.py
    ```

- **Sensibilidad de los supuestos:** 

    ```bash
    .venv/bin/python tutoriales/P01_revision_sensibilidad.py
    ```

- **Pruebas del código:**

    ```bash
    .venv/bin/python src/test_donnan_membrana.py
    .venv/bin/python tutoriales/test_acople_donnan.py
    ```

### 8.3 Reproducir cada figura

- `resultados/P01_fig_principal.png` (figura principal): `tutoriales/P01_comparacion.py`
- `resultados/P01_fig_convergencia.png` (malla y tolerancia): `tutoriales/P01_convergencia.py`
- `resultados/P01_fig1_cm_vs_soc.png` (concentraciones en la membrana): `tutoriales/P01_figuras_donnan.py`
- `resultados/P01_fig2_kappa_f.png` (κ_D con y sin vanadio y f): `tutoriales/P01_figuras_donnan.py`
- `resultados/P01_tabla1.png`: `tutoriales/P01_inicio.py donnan`

### 8.4 Verificación del código

Cada verificación comprueba una propiedad que el modelo cumple. Todas se cumplen con un error menor al 1 % exigido.

- **Balance de carga:** El V(IV) que se forma en el tanque y en el cátodo debe ser exactamente igual a la carga que pasó por la celda (|i|·A·t/F). Error: 5×10⁻⁶ %. Eso demuestra que la reacción y la corriente están bien acopladas.
  - Donde: se calcula en cada corrida en `tutoriales/P01_inicio.py` (función `correr`). `tutoriales/P01_comparacion.py` lo imprime y se detiene si supera 1 %.

- **Corriente en la membrana:** En modo galvanostático, la corriente iónica debe ser −500 A/m². Resultado: −500,000 A/m² en las 9 corridas. Demuestra que la modificación mantiene la condición de operación.
  - Donde: `tutoriales/P01_comparacion.py` comprueba que |i_io − (−500)|/500 < 1 % en cada corrida e imprime "Todas las corridas: convergen, |i_io − (−500)|/500 < 1 % y balance de Faraday < 1 %".

- **Estado cuasiestacionario:** Al final de la simulación, la caída en la membrana no debe seguir cambiando. Variación de ΔΦ_m en la segunda mitad de la corrida: < 0,05 %.
  - Donde: se calcula en `correr` (`tutoriales/P01_inicio.py`).

- **Electroneutralidad en la membrana:** La carga de los iones dentro de la membrana debe compensar la carga fija. Hay un residuo relativo ≤ 9×10⁻¹⁴ (exigido: < 10⁻⁸).
  - Donde: `src/test_donnan_membrana.py`, prueba 1.

- **Caso analítico.** Para un electrolito simple con un catión y un anión de carga 1, el Donnan tiene solución exacta. El error frente a esa solución es de 9×10⁻¹⁵. Demuestra que la implementación de Donnan es correcta.
  - Donde: `src/test_donnan_membrana.py`, prueba 2. 

- **Caso base reproducible.** Con f = 1, el modelo modificado debe dar igual que el código base. Corriendo el caso base en un proceso nuevo, el resultado es idéntico. Demuestra que toda diferencia viene de Donnan.
  - Donde: `tutoriales/P01_inicio.py base` compara su resultado con `resultados/P01_base.csv` e imprime "idéntico bit a bit = True".

- **Malla y tolerancia.** f, ΔV y ΔP cambian como máximo 0,13 % con la malla y menos de 0,001 % con la tolerancia. Demuestra que los resultados no dependen de la discretización.
  - Donde: `tutoriales/P01_convergencia.py` guarda los errores en `resultados/P01_convergencia.csv` y genera `resultados/P01_fig_convergencia.png`.

## Referencias

Asociación Chilena de Energías Renovables y Almacenamiento. (2026, 7 de enero). *ACERA presenta balance 2025 del sistema eléctrico: de los récords renovables al desafío de la ejecución*. https://www.acera.cl/acera-presenta-balance-2025-del-sistema-electrico-de-los-records-renovables-al-desafio-de-la-ejecucion/

Barros, J., Huerta, F., y Pino-Muñoz, C. A. (2026a). *Dynamic water transport and the impact of membrane structural changes in H₂-X flow batteries* . Departamento de Ingeniería Química y Bioprocesos, Pontificia Universidad Católica de Chile.

Barros, J., Huerta, F., y Pino-Muñoz, C. A. (2026b). *rfbmodel1D* [Software]. Código que acompaña a Barros et al. (2026a), entregado en el curso IIQ3843, Pontificia Universidad Católica de Chile.

Elgammal, R. A., Tang, Z., Sun, C.-N., Lawton, J., y Zawodzinski, T. A., Jr. (2017). Species uptake and mass transport in membranes for vanadium redox flow batteries. *Electrochimica Acta, 237*, 1–11. https://doi.org/10.1016/j.electacta.2017.03.131

Lei, Y., Zhang, B. W., Bai, B. F., y Zhao, T. S. (2015). A transient electrochemical model incorporating the Donnan effect for all-vanadium redox flow batteries. *Journal of Power Sources, 299*, 202–211. https://doi.org/10.1016/j.jpowsour.2015.08.100

Neira, C. (2026, 3 de septiembre). Chile enfrenta récord de vertimientos renovables y busca aprovechar mejor la energía solar. *El Desconcierto*. https://eldesconcierto.cl/hoja-ruta/chile-enfrenta-record-vertimientos-renovables-y-busca-aprovechar-mejor-la-energia-solar-n5461952

Nichols, C. (2024, 25 de abril). *IDTechEx discusses future market penetration of the redox flow battery*. IDTechEx. https://www.idtechex.com/es/research-article/idtechex-discusses-future-market-penetration-of-the-redox-flow-battery/30954

Pino-Muñoz, C. A., Hewa Dewage, H., Yufit, V., y Brandon, N. P. (2017). A unit cell model of a regenerative hydrogen-vanadium fuel cell. *Journal of The Electrochemical Society, 164*(14), F1717–F1732. https://doi.org/10.1149/2.1431714jes

Rifo, M. (2026, 2 de marzo). Renovables alcanzan 71% de la generación del SEN en enero de 2026 y marcan peak de 93,6%. *Reporte Minero*. https://www.reporteminero.cl/noticia/noticias/2026/03/generacion-renovable-sen-enero-2026-71-por-ciento-generadoras

Suárez, W. (2025). *Reducir los vertimientos en Chile: una clave para aprovechar al máximo las energías renovables*. Ember. https://ember-energy.org/app/uploads/2025/09/ES-Reporte-Reducir-los-vertimientos-en-Chile-una-clave-para-aprovechar-al-maximo-las-energias-renovables-6.pdf

Tang, Z., Svoboda, R., Lawton, J. S., Aaron, D. S., Papandrew, A. B., y Zawodzinski, T. A. (2013). Composition and conductivity of membranes equilibrated with solutions of sulfuric acid and vanadyl sulfate. *Journal of The Electrochemical Society, 160*(9), F1040–F1047. https://doi.org/10.1149/2.083309jes

Weber, A. Z., y Newman, J. (2004). Transport in polymer-electrolyte membranes: II. Mathematical model. *Journal of The Electrochemical Society, 151*(2), A311–A325. https://www.researchgate.net/publication/267725779_Transport_in_Polymer-Electrolyte_Membranes_II_Mathematical_Model

Ye, M., Pino-Muñoz, C. A., Cannon, C. G., Sun, Y., Kucernak, A. R., Klusener, P. A. A., y Brandon, N. P. (2025). Understanding H₂-X redox flow battery performance through modeling and design of experiments. *Journal of Energy Storage, 132*, Artículo 117765. https://doi.org/10.1016/j.est.2025.117765

## Declaración de uso de IA

**Nombre:** Francesca De Col Velarde  **Proyecto:** Proyecto Individual  **Fecha:** 9 de diciembre de 2026

- [ ] No usé IA en este proyecto.
- [x] Usé IA para escribir, depurar o modificar el código.
- [x] Usé IA para documentar el código (comentarios, docstrings, instrucciones de ejecución).
- [x] Usé IA para elaborar o mejorar figuras o el esquema físico.
- [ ] Usé IA para mejorar la estructura o la redacción del texto (detalle abajo).
- [x] Otro uso (detalle abajo).

| Herramienta (nombre y versión) | Para qué se usó | Archivos o secciones afectadas | Cómo verifiqué el resultado |
| --- | --- | --- | --- |
| Claude Opus 5.5 (Anthropic), Claude Code, 1-11 al 08-12-2026 | Escribir y depurar el código de la modificación (equilibrio Donnan, subclase `CeldaDonnan`), las pruebas, los scripts de comparación, convergencia y sensibilidad, y las figuras de resultados. Detectar y corregir el error de acople de c_H*. | `src/`, `tutoriales/`, `resultados/` | Con las pruebas de `test_donnan_membrana.py` y `test_acople_donnan.py` y las verificaciones de la sección 8.4 (Faraday, corriente, caso base bit a bit, malla) y revisión de que las tendencias tuvieran sentido físico. Además, el prompt estuvo hecho de tal forma que se detuviera y me avisara si algo no convergía y me explicará en que etapa ocurrió un error, eso facilitó la detección de problemas. |
| Claude Opus 5.5 (Anthropic), Claude (chat, con plugin Claude Science) | A partir de un dibujo a mano del esquema para el inciso 4 y las nomenclaturas ya hechas en el inciso 5.3 le pedi que perfeccionara mi dibujo y lo ordenara con toda la información necesaria para que se entendiera por si solo. La herramienta misma sugirió que instalara "Claude Science", lo cual hice y bajo ese plugin realizó el esquema. | `docs/figuras/esquema_fisico.svg`, `modelo.md` sección 4 | Revisé que los dominios, los flujos y los símbolos coincidieran con las ecuaciones y la nomenclatura de la sección 5. Le pedí que hiciera un cambio concreto: En vez del ánodo había considerado una separación de la capa catalítica con la capa de difusión de gas, le pedí que tomara esos dos como un solo dominio, el ánodo. |
| Claude Opus 5.5 (Anthropic), en Claude (chat) | Para generar tablas en lenguaje Python para la sección de nomenclatura, a partir de los datos que yo le subi mediante capturas de pantalla | `modelo.md`: sección 5.3 (nomenclatura y parámetros) | Yo le subi capturas de pantalla solo de todos los parametros que quería incluir en la tabal, le dije las columnas que quería que generara, y me generó la tabla vacía y luego yo la rellene manualmente. |

**a) Prompts y conversaciones.** 

- Para el código, use Claude Code, modelo Opus 5.5 (Anthropic) entre 1-11 al 08-12-2026 primero para correr el caso baso, generar los resultados de este y luego implementar la modificación según los objetivos planteados. Claude si escribió, depur+o, comento codigó y luego se encargó de subirlos a Github más adelante.

- Para el esquema detallado le subi la siguiente imagen del esquema hecho a mano junto con el prompt "A partir del siguiente esquema y el inciso 4 de la rubrica quiero que lo perfecciones para entregar un esquema digital mas prolijo y ordenado que se entienda por si solo, usa la nomenclatura que te subo acá y como contexto lee lo que levo del informe. No cambies nada de lo que escribi, pero avisame si hay algo incorrecto". Le adjunté también lo que llevaba hasta el momento del README.md y modelo.md para que tuviera más contexto. Luego, la herramiento me sugirió instalar "Claude Science" diciendo que haría un mejor trabajo con el esquema bajo este plugin as que lo instalé y cuando me entregó el esquema lo revise, le pedí un cambio que detallaré en el siguiente inciso y luego me quede con la segunda versión. No hubo más conversación.

  ![Dibujo a mano del esquema físico, entregado a la IA como punto de partida](docs/figuras/esquema_dibujo_a_mano.png)

  *Dibujo a mano del esquema físico que entregué a la IA como punto de partida. El resultado final está en `modelo.md`, sección 4.*

- Luego, para la tabla de nomenclatura le subi caoturas de pantalla de todo CellParams, CathodeParams, MembraneParams, AnodeParams, AGDLParams, initialize_cathode_viscosity y toda la parte de modificación y resultados junto con el prompt "hazme una tabla con todos los parámetros distintos que encuentres en estas fotos separados por el lugar en donde actuan en el código, quiero que las tablas tengan las columnas: símbolo, descripción, valor, unidad, fuente. rellena solo símbolo y fuente diciendo de donde lo sacaste."

**b) Cómo usé la información entregada por la IA.** 

- Sobre el esquema, revise el diagrama atentamente comparándolo con el mio hehco a mano e identifiqué un aspecto que quería cambiar, en realidad no era un error pero era otra forma de considerar el ánodo que difería a la que había usado en el resto del proyecto. EN concreto, en el diagrama en vez de hacer un dominio para el ánodo hizo dos, uno para la capa catalítica y otro parala capa de difusión de gas. Decidí que quería que tuviera un anodo visible y le pedi ese cambio. Esto demuestra que no podemos tomar las respuestas de la IA sin revisarlas ya que pueden no hacer sentido en el contexto del proyecto.
- Sobre las tablas de nomenclatura el resultado fue exactamente lo que buscaba, me ordeno todas las variables que le subí de la manera correct y luego yo rellené los valores revisando manualmente de donde venpia cada parámetro para asegurarme que la información que me entregó era correcta, y lo era. También me sugirió marcar como "variable" las incógnitas o resultados del modelo, lo que me parecio buenasugerencia y lo mantuve.

**c) Reflexión sobre la calidad de lo que entregó la IA.** 

En términos de la calidad de las respuestas entregadas por la IA, creo que esto depende de el uso que se le dió. En terminos del codigo, considero que este código en particular era de alta complejidad y la IA fue una gran ayuda no solo para poder entenderlo sino para poder trabajarlo paso a paso. Personalmente, no deje que la IA hiciera todo el código "solo" o "sin supervisión" sino que en cada entrada le pedía que se enfocara en una tarea en específico y me generara un resultado específico, explicandome paso por paso con palabras que estaba pasando por dentras. Eso me ayudo en gran manera para luego poder explicar en mis propias palabras el modelo. EN resumen, creo que en relación al código, la IA fue un gran aporte para este proyecto ya que me permitió ampliar mi aprendizaje. Por otro lado, la utilización de IA para tarewas complementarias al código viene siempre con limitaciones y debe usarse con precaución. En mi caso, le pedí que retocará mi esquema hecho a mano a uno más prolijo y virtual y la IA decidió reemplazar el ánodo de la bateria. Esto demuestra que no se puede confiar en la IA a ciegas, se debe verificar toda respuesta y pedirle correcciones hasta obtener exacto lo que buscamos. Ese fue mi caso, le pedí que en el esquema mostrara el ánodo en vez de la capa catalítica y la capa de difusión de gas e hizo el cambio para llegar a un esquema correcto. Con esto concluyo que la calidad de las respuestas entregadas por la IA dependen del uso que se le quiera dar pero definitivamente no han llegado a un nivel que permita reemplazar el criterio humano. Aseguro que en la realización de este proyecto no se hizo uso indebido de ninguna herramienta de IA, solo se utilizó de la forma detallada anteriormente, y en ningún caso reemplazo mi juicio personal a la hora de tomar decisiónes, analizar o concluir cosas sobre el proyecto.

**Firma:** Francesca De Col Velarde
