# Modelo: 
En este documento se detalla el modelo físico y numerico del sistema. Se toma como punto de partida el rfbmodel 1D (Barros et al., 2026), donde hay un modelo 1D/0D de una batería de flujo hírbrida hidrógeno-vanadio y se resuelve el transporte de especies en el cátodo, la hidratación y la conducción de la membrana haciendo distintos balances. En el código base la conductivvidad es un parámetro que depende solo del contenido de agua, el código se modifico agregando el equilibrio de Donnan en la interfaz membrana/cátodo para corregir la conductividad según los sitios de carga fijos que ocupa el vanadio.

Este documento contiene los siguientes incisos:

- **3. Descripción del modelo físico** 
- **4. Esquema físico** 
- **5. Descripción del modelo matemático** 
- **6. Métodos numéricos** 
- **9. Análisis e interpretación de resultados** 
- **10. Conclusiones, limitaciones y trabajo futuro**
- **Referencias**

## 3. Descripción del modelo físico

### 3.1 Sistema

El sistema consiste en una celda unitaria HVRFB durante su proceso de descarga, modelada en 1-D a través de todo su espesor, más un tanque 0-D. La celda tiene cuatro componenetes conectados en serie: el tanque, el cátodo poroso, la membrana y el ánodo. Durante la descarga, los protones y los electrones se generan en el ánodo y se consumen en el cátodo. El cátodo es un electrodo poroso de fieltro de carbono, los electrones se conducen por sus fibras y en su superficie ocurre la reacción, mientras el electrolito fluye por sus poros, y los electrones viajan por un circuito externo.

En el ánodo, el hidrógeno se oxida mediante la siguiente reacción: H₂ → 2H⁺ + 2e⁻. El ánodo está formado por una capa catalítica de Pt y una capa de difusión de gas, cada una es un volumen 0-D. Ambas capas intercambian H₂ y agua (como vapor y como líquido) con el canal de gas. Sus incógnitas son las concentraciones de vapor de agua y de H₂, la saturación de líquido (la fracción del poro ocupada por agua líquida) y el sobrepotencial de la reacción.

Los protones generados en el ánodo cruzan la membrana de Nafion 115, de 127 µm de espesor, hacia el cátodo. Al cruzar, llevan también moléculas de agua, lo que se conoce como arrastre electroosmótico, mientras que el agua también se difunde según su gradiente de concentración. Por eso las incógnitas de la membrana son el contenido de agua λ(x) y el potencial iónico Φ_m(x). La conductividad de la membrana depende de λ, por lo que el contenido de agua determina cuánto potencial se pierde al conducir los protones.

En el cátodo, los protones que llegan desde la membrana y los electrones que llegan por el circuito externo generan la reducción de vanadio que da lugar a la siguiente reación: VO₂⁺ + 2H⁺ + e⁻ → VO²⁺ + H₂O. Sus incógnitas son las concentraciones c_V4 (VO²⁺), c_V5 (VO₂⁺), c_H (H⁺) y c_HSO4 (HSO₄⁻), el potencial de la fase sólida (fieltro de carbono) Φ_el y el potencial del electrolito Φ_io. Para la nomenclatura del vanadio se usan los estados de oxidación: V4 corresponde a V(IV) y V5 a V(V).

El cátodo se alimenta con un tanque 0-D que contiene el catolito de vanadio (V(IV)/V(V)) en H₂SO₄, con 1000 mol/m³ de vanadio total, c_H ≈ 4963 mol/m³ y c_HSO4 ≈ 2978 mol/m³. Su volumen es constante y el electrolito recircula hacia el cátodo.

Toda la operación ocurre en modo galvanostático a 500 A/m² y 32 °C (305,15 K) durante 300 s, y se simula para SoC 0,2, 0,5 y 0,9. La modificación al código se realiza solo en la interfaz cátodo/membrana y actúa sobre la conductividad de la membrana. Es el punto donde el catolito, con su vanadio, entra en contacto con el Nafion.

### 3.2 Fenómenos considerados

Este modelo considera una amplia cantidad de fenómenos, para su estudio primero se listaraán los fenómenos presentes en el código base original (Barros et al., 2026), y luego los que se adicionaron con las modificaciones realizadas en este proyecto

**Fenómenos del modelo base**
- **Transporte de especies en el cátodo.** Las especies presentes en el cátodo (VO²⁺, VO₂⁺, H⁺ y HSO₄⁻) se mueven por diusión, migración en el camo eléctrico y por convección del electrolito (ecuación de Nernst-Planck). La difusividad se corrige por la porosidad con la relación de Bruggeman.
- **Recirculación entre el tanque y el cátodo.** El electrolito fluye en el mismo plano del electrodo y renueva la composición del cátodo con la del tanque 0D. Esto en el código se representa como una convección en el plano.
- **Disociación del ácido.** El HSO₄⁻ se disocia en H⁺ y SO₄²⁻, lo que nos da la cantidad de protones disponibles en el cátodo.
- **Reacción en el cátodo.** La reacción de reducción de VO₂⁺ a VO²⁺ se describe con la ecuación de Butler-Volmer, que toma las concentraciones de la superficie del electrodo (Pino-Muñoz et al., 2017).
- **Conducción de carga en el cátodo.** Los electrones se conducen por el Nafion y los iones por el electrolito, ambos siguen la ley de Ohm. La conductividad del electrolito se calcula con la concentración y movilidad de cada ión, según la relación de Nernst-Einstein.
- **Transporte de agua en la membrana.** El agua se difunde según su gradiente de concentración, su difusividad depende de λ, y es arrastrada por los protonoes hacia e cátodo por el arrastre electroosmótico (Weber y Newman, 2004)
- **Sorción y desorción de agua en las caras de la membrana.** La membrana intercambia agua con el electrolito líquido en el lado del cátodo, y con ek vapor y el líquido en el ánodo. Tienen distintas velocidades de entrada y salida.
- **Conducción de protones en la membrana.** La caída de potencial en la membrana se rige por la ley de Ohm, y su conductividad  depende solo del contenido de agua, κ(λ). Esto supone que los únicos cationes dentro de la membrana son protones.
- **Procesos en el ánodo.** La oxidación de H₂ en la capa catalítica de Pt se describe por la ecución de Butler-Volmer linealizado (Ye et al., 2025). El H₂ y el vapor de agua difunden entre el canal y la capa catalítica, el agua líquida fluye por diferencia de presión y el agua se puede condensar o evaporar.
- **Distribución del caudal.** Al inicio de la simulación, el caudal total se reparte entre el canal y el fieltro del cátodo igualando sus caídas de presión. Se usa la ecuación de Kozeny-Carman en el fieltro para calcular cuanto caudal pasa por el fieltro.

**Fenómenos agregados con la modificación**

- **Reparto Donnan de iones en la interfaz membrana/cátodo.** Los grupos sulfonato del Nafion tienen cargas negativas fijas. Cuando la membrana entra en contacto con el catolito, hay una diferencia de potencial en la interfaz (potencial Donnan: Δφ_D) que atrae cationes hacia la membrana y repele aniones. La fuerza de esta atracción depende de la carga de cada ion, por lo que el VO²⁺ (z = 2) se atrae con más fuerza que el H⁺ y el VO₂⁺ (z = 1), se favorece un mayor z.
- **Desplazamiento de protones por vanadio.** Dentro de la membrana, la carga positiva total tiene que igualar la carga fija de los sulfonatos, para lograr la electroneutralidad. Cada sitio que ocupa el vanadio es un sitio menos que pueden ocupar los protones, y como el vanadio se mueve mucho más lento que el H⁺, la conductividad de la membrana disminuye. Este efecto se incorpora con el factor f, que corrige la conductividad κ(λ) del modelo original.

### 3.3 Supuestos
Los supuestos también se clasificaron según los que vienen del modelo base (Barros et al., 2026) y los que se incorporan con la modificación.

**Supuestos del modelo original**

- **Operación isotérmica (T = 305,15 K).** Es razonable porque la simulación dura 300s a una corriente moderada de 500 A/m², y el modelo original fue calibrado a una temperatura fija (Barros et al., 2026).
- **Modelo 1-D a través del espesor.** Solo se resuelven gradientes que son perpendiculares a la membrana. Las variaciones que ocurren a lo largo del canal se representan únicamente con el término de recirculación entre el tanque y el cátodo.
- **Ánodo dimensionado en 0-D.** La capa catalítica y la capa de difusión de gas se representan cada una como un único volumen, porque son mucho más delgadas que el cátodo y la membrana.
- **Velocidad del electrolito fija.** La división del caudal entre el canal y el fieltro se calcula una sola vez al inicio y se mantiene constante durante la simulación.
- **Sin saltos de potencial en la interfaz membrana/cátodo.** El código original no incluye un potencial de interfaz entre el electrolito del cátodo y la membrana.
- **La conductividad de la membrana depende solo de su contenido de agua, κ(λ)** (Weber y Newman, 2004). Esto corresponde a suponer que los únicos cationes dentro de la membrana son protones. Este es el supuesto principal que se corrige con la modificación.

**Supuestos de la modificación**

- **La carga fija se cuenta por volumen de poro (c_f,poro = c_f/ε = 5902 mol/m³).** El equilibrio Donnan relaciona la solución externa con el líquido interno que llena los poros de la membrana, no con el volumen total que es el polímero más agua. Es el supuesto que más afecta el resultado ya que con la carga fija por volumen de membrana hidratada, la caída de conductividad era de −3,5 % en vez de −18 % (SoC 0,2), es decir unas cinco veces menor.
- **Donnan ideal (actividades iguales a concentraciones).** A concentraciones cercanas a 5 M los coeficientes de actividad no son 1, pero en el equilibrio Donnan aparece el cociente entre los coeficientes dentro y fuera de la membrana, que se cancela.
- **Difusividades dentro de la membrana constantes.** Se usan los valores del código original (Barros et al., 2026) sin dependencia de λ. Por eso la conductividad Donnan absoluta (85 a 103 S/m) no se compara con la del modelo (≈ 4,6 S/m), y solo se usa el cociente f, donde un efecto de λ que afecte por igual a todos los iones se cancela. Ya que ahora se busca ver el efecto de f.
- **D_SO₄ igual a D_HSO₄.** El modelo no tiene un valor de difusividad del SO₄²⁻ en Nafion. El SO₄²⁻ aporta solo entre 1 y 2 % de la conductividad.
- **Factor f uniforme en toda la membrana.** Se usa la composición de la cara del cátodo, donde hay más vanadio, para toda la membrana. Esto entrega el límite superior del efecto. Si la concentración de vanadio disminuyera linealmente hacia el ánodo, la caída de conductividad sería menor.
- **Composición de la interfaz igual a la del último nodo del cátodo.** Se supone que el electrolito en contacto con la membrana tiene la misma composición que el último volumen del cátodo, calculada en la misma iteración del modelo.
- **El potencial Donnan no se suma al voltaje de la celda.** Δφ_D se usa solo para calcular como se reparten los iones. En el equilibrio, este potencial queda incluido en el potencial de circuito abierto, y lo que cambia la modificación es la caída óhmica en la membrana.
- **Sin cruce de vanadio.** El vanadio que entra a la membrana solo modifica su conductividad; no se transporta hacia el ánodo ni se quita del catolito.
- **Estado cuasiestacionario a 300 s.** Al final de la simulación, la caída de potencial en la membrana varía menos de 0,05 %, por lo que el resultado no depende del tiempo de simulación elegido.

## 4. Esquema físico

![Esquema físico del modelo: tanque, cátodo poroso, membrana Nafion con la interfaz Donnan y ánodo, con los flujos de masa, cargas, energía y momentum](docs/figuras/esquema_fisico.svg)

*Esquema físico del modelo (archivo: `docs/figuras/esquema_fisico.svg`). En verde están los flujos de
masa, en rojo, la carga de electrones por el circuito externo y corriente iónica de H⁺, en gris los flujos de momentum y energía y en naranja, la modificación del proyecto, el equilibrio Donnan en la cara
membrana/cátodo y el factor f que multiplica κ_m(λ).*

El siguiente esquema modela la totalidad del sistema de la celda HVRFB. Toda la nomenclatura se encuentra detallada en la sección 5.3 del presente documento. De izquierda a derecha está el tanque (0-D), el cátodo poroso de fieltro de carbono (1-D), la interfaz de Donnan, la membrana Nafion 115 (1-D), el ánodo (0-D, capa catalítica y capa de difusión de gas) y el canal de gas. Adentro de cada bloque están indicadas sus variables incógnitas. 

Los flujos de masa, que son de color verde son el flujo de electrolito que recircula entre el tanque y el cátodo (u_ip) e intercambia especies (N_i,T); en el cátodo, los flujos de difusión, migración y convección (N_i) que mueven a las especies; en la membrana, el agua se mueve por arrastre electroosmótico hacia el cátodo (ξ(λ)) y por difusión (D_λ(λ)) y se intercambia con el ánodo (J_iw,v, J_iw,l); y en el ánodo, el H₂ y el vapor de agua se intercambian con el canal (J_H₂, J_vw).

Los flujos de cargas, que se encuentran en rojo son los protones H⁺ que se generan en el ánodo y cruzan la membrana hacia el cátodo como corriente i, y los electrones que llegan al cátodo por el circuito externo. 

Los flujos de momentum se indican con una línea punteada gris y corresponde al inicio de la simulación, donde el caudal total Q se reparte entre el canal y el fieltro según Kozeny-Carman, lo que fija u_ip. En el ánodo, el agua líquida fluye por diferencia de presión según la ley de Darcy (J_lw).

En términos de energía, el modelo es isotérmico (T = 305,15 K), y se resuelve para los potenciales y las pérdidas: sobrepotencial del cátodo (η), la caída óhmica en la membrana (ΔΦ_m) y el sobrepotencial del ánodo (η_a).

Los rectángulos grises corresponden al modelo original y el rectángulo naranjo corresponde a la modificación, esta es la interfaz membrana/cátodo donde se resuelve el equilibrio Donnan con la composición del último nodo del cátodo (c_i,s). El factor f resulta de corregir la conductividad de la membrana, κ_m = f·κ_m(λ).

La declaración de IA para el retoque de este esquema se encuentra en el archivo README.md

## 5. Descripción del modelo matemático

### 5.1 Ecuaciones del modelo original (rfbmodel1D)

Las ecuaciones del modelo original se encuentran en `dae_residual_full_cell.p` y se detallan los métodos que llaman:

**Tanque (0-D) i ∈ {V4, V5, H, HSO4}** Conserva los moles de cada especie i ∈ {V4, V5, H, HSO4} en el tanque. La concentración cambia por el intercambio con el cátodo a través de su cara (flujo N_i,T) y por la recirculación en el plano; el volumen del tanque es constante.

$$V_T\frac{dc_{i,T}}{dt} = -A_{tp}N_{i,T} - A_{ip}\,u_{ip}\,(c_{i,T}-c_{i})$$

**Cátodo: Conservación de especies** Conserva los moles de cada especie en el electrolito que llenan los poros del fieltro del cátodo. La acumulación es igual a lo que entra por transporte más lo que se genera por reacción, por disociación del ácido y por recirculación desde el tanque.

$$\varepsilon_c\frac{\partial c_i}{\partial t} + \frac{\partial N_i}{\partial x} = R_i + \frac{u_{ip}}{H}(c_{i,T}-c_i)$$

El flujo de cada especie suma la difusión, migración y convección (por Nernst-Planck), con la difusividad corregida por la porosidad (Bruggeman) y la movilidad dada por Nernst-Einstein:

$$N_i = -D_i^{eff}\frac{\partial c_i}{\partial x} - z_i u_i F c_i\frac{\partial \Phi_{io}}{\partial x} + v\,c_i, \qquad D_i^{eff}=D_i\,\varepsilon_c^{1.5}, \qquad u_i=\frac{D_i}{RT}$$

Los términos de generación vienen de la estequiometría de la reacción (j_n es negativo en descarga) y de la disociación del HSO₄⁻:

$$R_{V4}=-\frac{j_n}{F},\quad R_{V5}=+\frac{j_n}{F},\quad R_{H}=\frac{2j_n}{F}+b_{dis},\quad R_{HSO4}=-b_{dis}$$
$$b_{dis} = -k_d\left(\frac{c_H-c_{HSO4}}{c_H+c_{HSO4}}-\beta\right)$$

**Cátodo: Conservación de carga** Conserva la carga en la fase sólida (fieltro) y en el electrolito. La corriente que sale de una fase entra a la otra. Ambas conducciones se rigen por la ley de Ohm.

$$\frac{\partial}{\partial x}\left(\sigma^{eff}\frac{\partial \Phi_{el}}{\partial x}\right) = j_n, \qquad \frac{\partial}{\partial x}\left(\kappa_{c}\frac{\partial \Phi_{io}}{\partial x}\right) = -j_n$$

La conductividad electrónica se corrige por la fracción sólida y la iónica se calcula con Nernst-Einstein a partir de la composición local. El SO₄²⁻ se obtiene por electroneutralidad:

$$\sigma^{eff}=\sigma(1-\varepsilon_c)^{1.5}, \qquad \kappa_c = F^2\,\varepsilon_c^{1.5}\sum_i z_i^2 u_i c_i, \qquad c_{SO4}=\tfrac{1}{2}(2c_{V4}+c_{V5}+c_H-c_{HSO4})$$

**Cátodo: Cinética** Relación entre la corriente de la reacción y el sobrepotencial según Butler-Volmer con concentraciones en la superficie (Pino-Muñoz et al., 2017). E_OCP es el potencial de equilibrio de V(V)/V(IV), calculado con la ecuación de Nernst y un parámetro de ajuste por actividades.

$$j_n = a\,i_0\left[\frac{c^s_{V4}}{c_{V4}}e^{(1-\alpha)f\eta}-\frac{c^s_{V5}}{c_{V5}}e^{-\alpha f\eta}\right],\quad i_0=Fk\,c_{V5}^{1-\alpha}c_{V4}^{\alpha}c_H^{2-2\alpha},\quad \eta=\Phi_{el}-\Phi_{io}-E_{OCP}$$

**Membrana: Agua** Conserva el agua dentro de la membrana, expresada como contenido de agua λ. El flujo suma la difusión, con una difusividad que depende de λ, y el arrastre electroosmótico (Weber y Newman, 2004).

$$\frac{\partial \lambda}{\partial t}+\frac{\partial N_\lambda}{\partial x}=0,\qquad N_\lambda=-D_\lambda(\lambda)\frac{\partial\lambda}{\partial x}+\xi(\lambda)\frac{i}{F c_f}$$
$$\xi(\lambda)=2.5\,\frac{\lambda}{22}\exp\left[\frac{4000}{R}\left(\frac{1}{303.15}-\frac{1}{T}\right)\right]$$

En los bordes, el intercambio de agua es proporcional a la diferencia entre λ y su valor de equilibrio con el electrolito líquido en el cátodo o vapor y líquido en el ánodo. Tienen velocidades distintas para la sorción y la desorción:

$N_\lambda = k_{ca} f_v(\lambda_{eq,c}-\lambda)$ en el cátodo y $N_\lambda=(k_{vw}+k_{lw})(\lambda-\lambda_{eq,a})$ en el ánodo.

**Membrana: Carga** Conserva la carga dentro de la membrana: toda la corriente pasa como corriente iónica y sigue la ley de Ohm. La conductividad depende solo del contenido de agua, mediante la fracción de volumen de agua f_v.

$$\frac{\partial}{\partial x}\left(\kappa_m\frac{\partial \Phi_m}{\partial x}\right)=0,\qquad -\kappa_m\frac{\partial\Phi_m}{\partial x}=i$$
$$\kappa_m(\lambda)=50\,(f_v-0.06)^{1.5}\exp\left[\frac{15000}{R}\left(\frac{1}{303.15}-\frac{1}{T}\right)\right],\qquad f_v=\frac{\lambda V_w}{\lambda V_w+V_m}$$

**Acople membrana/cátodo** Conserva la carga en la interfaz, el flujo de protones que sale del cátodo es igual a la corriente que entra a la membrana. No se incluye un salto de potencial en la interfaz.

$$N_{H}\big|_{interfaz}=\frac{i}{F},\qquad \Delta\phi_{interfaz}=0$$

**Ánodo (0-D): Capa catalítica.** Conserva el vapor de agua, el H₂ y el agua líquida en la capa catalítica, y la carga mediante la reacción de H₂. En cada balance se iguala la acumulación con lo que se intercambia con la membrana (J_iw), con la capa de difusión de gas (J) y por condensación o evaporación (R_w).

```math
\varepsilon_a(1-s)\,L_a\,\frac{dc_{vw}}{dt} = J_{iw,v} - J_{vw} + R_w
```
```math
\varepsilon_a(1-s)\,L_a\,\frac{dc_{H_2}}{dt} = -J_{H_2} - \frac{j_a}{2F}
```
```math
\frac{\varepsilon_a\,L_a\,\rho_w}{M_w}\,\frac{ds}{dt} = J_{iw,l} - J_{lw} - R_w
```
```math
j_a + i = 0,
\qquad
j_a = i_{0,a}\,\frac{2F\,\eta_a}{RT}
```
La reacción de H₂ se describe con Butler-Volmer linealizado (Ye et al., 2025). El vapor y el H₂ se transportan por difusión, con la difusividad corregida por porosidad y saturación, y el agua líquida fluye por diferencia de presión.

```math
J_{lw} = -\frac{\rho_w}{M_w}\,\frac{K\,s_r^3}{\mu_w}\,\frac{\Delta p_l}{\Delta x},
\qquad
p_l = p_g - p_c(s)
```

La capa de difusión de gas tiene los mismos tres balances (vapor, H₂ y líquido), con flujos hacia la capa catalítica y hacia el canal y sin reacción.

**Hidrodinámica (solo al inicio)** Para conservar el caudal total se reparte entre el canal y el fieltro de modo que ambos tengan la misma caída de presión. La permeabilidad del fieltro se obtiene con Kozeny-Carman y la velocidad resultante u_ip queda fija durante toda la simulación.

$$\frac{\mu H Q_{ca}}{K A}=\Delta P_{canal}(Q-Q_{ca}),\qquad K=\frac{\varepsilon_c d_f^2}{K_{KC}(1-\varepsilon_c)^2},\qquad u_{ip}=\frac{Q_{ca}}{w\,t}$$


### 5.2 Modificación: equilibrio Donnan y conductividad de la membrana

Las modificaciones realizadas agregas cuatro pasos que se realizan cada vez que el modelo evalua la conductividad. Primero, se lee la composición del electrolito en la interfaz memebrana/cátodo, luego se reparten los iones entre el electrolito y la membrana usando el equilibrio Donnan, luego se calcula cuanto conducen esos iones dentro de la membrana y por último se usa ese resultado para corregir la conductividad del modelo base.

**1. Composición de la solución en la cara cátodo/membrana.** Las concentraciones c_i,s se toman del último nodo del cátodo el que está en contacto con la membrana, en la misma iteración del modelo. De esta forma, la composición que entra a Donnan cambia con el SoC y con el avance de la descarga. El SO₄²⁻ se calcula por electroneutralidad, igual que en el código original:

```math
c_{\mathrm{SO_4^{2-}},s} = \frac{2\,c_{\mathrm{VO^{2+}},s} + c_{\mathrm{VO_2^{+}},s} + c_{\mathrm{H^+},s} - c_{\mathrm{HSO_4^-},s}}{2}
```

**2. Reparto Donnan.** La carga fija negativa de los sulfonatos genera una diferencia de potencial Δφ_D entre la membrana y la solución. Cada ion i ∈ {H⁺, VO²⁺, VO₂⁺, HSO₄⁻, SO₄²⁻} entra a la membrana proporcionalmente a su carga. Como Δφ_D es negativo, los cationes se concentran dentro de la membrana y los aniones quedan parcialmente fuera. El VO²⁺ (z = 2) es el que más atrae:

```math
c_{i,m} = c_{i,s}\,\exp\!\left(-\frac{z_i F\,\Delta\varphi_D}{RT}\right)
```

Δφ_D es la incógnita de este paso, y se obtiene fijando que la carga de los iones dentro de la membrana compense exactamente la carga fija (electroneutralidad). La carga fija se cuenta por volumen de poro. La fracción de poro ε se obtiene del propio c_f del modelo original:

```math
\sum_i z_i\,c_{i,m} - c_{f,\mathrm{poro}} = 0,
\qquad
c_{f,\mathrm{poro}} = \frac{c_f}{\varepsilon},
\qquad
\varepsilon = \frac{\lambda_f V_w}{\lambda_f V_w + V_m},
\qquad
\lambda_f = \frac{1/c_f - V_m}{V_w}
```

**3. Conductividad de los iones dentro de la membrana.** Con las concentraciones c_i,m se calcula la conductividad iónica sumando el aporte de cada ion, según su carga, su difusividad dentro de la membrana y su concentración (relación de Nernst-Einstein). Como el H⁺ difunde más rápido que el VO²⁺, cada protón que el vanadio desplaza reduce mucho la conductividad total de la batería:

```math
\kappa_D = \frac{F^2}{RT}\sum_i z_i^2\,D_{i,m}\,c_{i,m}
```

**4. Factor de corrección y acople con el modelo original.** El valor absoluto de κ_D no se usa porque las difusividades son constantes y no dependen de λ. Primero, se calcula el cociente f entre la conductividad con la composición real y la conductividad con la misma solución pero sin vanadio (c_V4 = c_V5 = 0, con el SO₄²⁻ recalculado por electroneutralidad). Así, f mide solo el efecto del vanadio. Ese factor multiplica la conductividad κ_m(λ) del modelo original en cada nodo:

```math
f = \frac{\kappa_D(\text{con vanadio})}{\kappa_D(\text{sin vanadio})},
\qquad
\kappa_m = f \cdot \kappa_m(\lambda)
```
Como f se recalcula en cada evaluación, queda acoplado al resto del modelo: si la composición del cátodo cambia, cambia f, cambia κ_m y cambia la caída de potencial en la membrana.

### 5.3 Nomenclatura y parámetros

A continuación se encuentran todos los parámetros y sus nomenclaturas usadas en el codigo base (Barros et al., 2026)y el codigo implementado con sus valores correspondientes. Las variables marcadas como "variable" son incógnitas o resultados del modelo.

**Constantes y condiciones de operación**

| Símbolo | Descripción | Valor | Unidad | Fuente |
| --- | --- | --- | --- | --- |
| F | Constante de Faraday | 96485,33 | C/mol | `CellParams` |
| R | Constante de los gases | 8,314 | J/(mol·K) | `CellParams` |
| T | Temperatura | 305,15 | K | condición de operación (32 °C) |
| i | Densidad de corriente (descarga) | −500 | A/m² | condición de operación |
| Q | Caudal total de catolito | 7,5×10⁻⁷ | m³/s | condición de operación (45 mL/min) |
| V_T | Volumen del tanque | 5×10⁻⁴ | m³ | `construir_celda` (0,5 L) |
| x | Coordenada a través del espesor | variable | m | |
| t | Tiempo | 0 a 300 | s | |

**Tanque y cátodo**

| Símbolo | Descripción | Valor | Unidad | Fuente |
| --- | --- | --- | --- | --- |
| c_V4, c_V5 | Concentración de VO²⁺ (V(IV)) y de VO₂⁺ (V(V)) | variable | mol/m³ | incógnita |
| c_H, c_HSO4 | Concentración de H⁺ y de HSO₄⁻ | variable | mol/m³ | incógnita |
| c_SO4 | Concentración de SO₄²⁻ (por electroneutralidad) | calculado | mol/m³ | |
| c_i,T | Concentración de la especie i en el tanque | variable | mol/m³ | incógnita |
| ⟨c_i⟩ | Concentración de i promediada en el cátodo | calculado | mol/m³ | |
| c_i^s | Concentración de i en la superficie de las fibras | calculado | mol/m³ | |
| z_i | Carga de la especie i (V4, V5, H, HSO4, SO4) | +2, +1, +1, −1, −2 | adim. | |
| N_i | Flujo molar de la especie i en el cátodo | variable | mol/(m²·s) | |
| N_i,T | Flujo de la especie i entre el tanque y el cátodo | variable | mol/(m²·s) | |
| R_i | Generación de i por reacción y disociación | variable | mol/(m³·s) | |
| D_i | Difusividad de i en el electrolito libre (V4, V5, H, HSO4, SO4) | 3,9×10⁻¹⁰; 3,9×10⁻¹⁰; 9,3×10⁻⁹; 1,3×10⁻⁹; 1,1×10⁻⁹ | m²/s | `CellParams` |
| D_i^eff | Difusividad efectiva en el fieltro | D_i·ε_c^1,5 | m²/s | Bruggeman |
| u_i | Movilidad de i (Nernst-Einstein) | D_i/RT | mol·m²/(J·s) | |
| ε_c | Porosidad del fieltro | 0,94 | adim. | `CathodeParams` |
| L_c | Espesor del cátodo | 4,6 | mm | `CathodeParams` |
| H | Altura del cátodo | 0,05 | m | `CathodeParams` |
| w | Ancho del cátodo | 0,05 | m | `CathodeParams` |
| A_tp | Área de la cara tanque/cátodo (H·w) | 2,5×10⁻³ | m² | calculado |
| A_ip | Sección para el flujo en el plano (w·L_c) | 2,3×10⁻⁴ | m² | calculado |
| v | Velocidad a través del espesor | 0 | m/s | `CathodeParams` |
| u_ip | Velocidad superficial en el plano | calculado | m/s | Kozeny-Carman |
| b_dis | Velocidad de disociación del HSO₄⁻ | variable | mol/(m³·s) | |
| k_d | Constante de disociación | 1×10⁴ | mol/(m³·s) | `CellParams` |
| β | Fracción de disociación de equilibrio | 0,25 | adim. | `CellParams` |
| Φ_el | Potencial de la fase sólida (fieltro) | variable | V | incógnita |
| Φ_io | Potencial del electrolito | variable | V | incógnita |
| σ | Conductividad electrónica del fieltro | 4400 | S/m | `CathodeParams` |
| σ^eff | Conductividad electrónica efectiva | σ(1−ε_c)^1,5 | S/m | Bruggeman |
| κ_c | Conductividad iónica del electrolito en el fieltro | calculado | S/m | Nernst-Einstein |
| j_n | Corriente de reacción por volumen (negativa en descarga) | variable | A/m³ | |
| a | Área específica del fieltro | 3×10⁴ | m²/m³ | `CathodeParams` |
| k | Constante cinética del cátodo | 4,48×10⁻¹⁰ | m/s | `CathodeParams` |
| α | Coeficiente de transferencia | 0,5 | adim. | `CellParams` |
| i_0 | Densidad de corriente de intercambio | calculado | A/m² | |
| η | Sobrepotencial del cátodo | variable | V | |
| E_OCP | Potencial de equilibrio V(V)/V(IV) (Nernst) | calculado | V | Pino-Muñoz et al. (2017) |

**Membrana**

| Símbolo | Descripción | Valor | Unidad | Fuente |
| --- | --- | --- | --- | --- |
| L_m | Espesor de la membrana (Nafion 115) | 127 | µm | `MembraneParams` |
| λ | Contenido de agua (moléculas de agua por grupo sulfónico) | variable | adim. | incógnita |
| Φ_m | Potencial iónico en la membrana | variable | V | incógnita |
| N_λ | Flujo de agua expresado en λ | variable | m/s | |
| D_λ(λ) | Difusividad del agua en la membrana | función de λ | m²/s | modelo de Hwang (`MembraneParams`) |
| ξ(λ) | Coeficiente de arrastre electroosmótico | función de λ | adim. | Weber y Newman (2004) |
| f_v | Fracción de volumen de agua | calculado | adim. | |
| λ_eq,c, λ_eq,a | λ de equilibrio con el cátodo y con el ánodo | calculado | adim. | |
| k_ca | Coeficiente de intercambio de agua líquida, cara del cátodo | 1×10⁻³ | m/s | `MembraneParams` |
| k_vw | Coeficiente de sorción / desorción de vapor, cara del ánodo | 1,90×10⁻⁵ / 9,87×10⁻⁵ | m/s | `MembraneParams` |
| k_lw | Coeficiente de sorción / desorción de líquido, cara del ánodo | 5×10⁻⁵ / 5×10⁻⁴ | m/s | `MembraneParams` |
| c_f | Carga fija por volumen de membrana hidratada | 1390 | mol/m³ | `MembraneParams` |
| V_m | Volumen molar de membrana seca (EW/ρ = 1,1/2000) | 5,5×10⁻⁴ | m³/mol | `MembraneParams` |
| V_w | Volumen molar del agua | 1,809×10⁻⁵ | m³/mol | `MembraneParams` |
| κ_m(λ) | Conductividad de la membrana del modelo original | ≈ 4,6 | S/m | Weber y Newman (2004) |
| κ_m | Conductividad de la membrana corregida (f·κ_m(λ)) | ≈ 3,8 a 4,1 | S/m | resultado |
| ΔΦ_m | Caída óhmica en la membrana | 13,5 a 16,4 | mV | resultado |
| ΔΦ_interfaz | Salto de potencial en la interfaz cátodo/membrana (original) | 0 | V | supuesto del código original |

**Modificación: Equilibrio Donnan**

| Símbolo | Descripción | Valor | Unidad | Fuente |
| --- | --- | --- | --- | --- |
| c_i,s | Concentración de i en la solución, último nodo del cátodo | variable | mol/m³ | estado del modelo |
| c_i,m | Concentración de i en el líquido de poro de la membrana | calculado | mol/m³ | Donnan |
| Δφ_D | Potencial Donnan (membrana − solución) | −8,3 a −10,7 | mV | resultado |
| λ_f | Aguas por sitio que implica c_f | 9,37 | adim. | calculado |
| ε | Fracción de volumen de agua (poro) en la membrana | 0,2355 | adim. | calculado |
| c_f,poro | Carga fija por volumen de poro | 5902 | mol/m³ | calculado |
| D_H⁺,m | Difusividad de H⁺ en la membrana | 3,35×10⁻⁹ | m²/s | `MembraneParams` |
| D_VO²⁺,m | Difusividad de VO²⁺ en la membrana | 5×10⁻¹² | m²/s | `MembraneParams` |
| D_VO₂⁺,m | Difusividad de VO₂⁺ en la membrana | 1,17×10⁻¹² | m²/s | `MembraneParams` |
| D_HSO₄⁻,m | Difusividad de HSO₄⁻ en la membrana | 4×10⁻¹¹ | m²/s | `MembraneParams` |
| D_SO₄²⁻,m | Difusividad de SO₄²⁻ en la membrana | 4×10⁻¹¹ | m²/s | supuesto (= D_HSO₄⁻,m) |
| κ_D | Conductividad Donnan (Nernst-Einstein) | 85 a 103 | S/m | calculado |
| f | Factor de corrección por vanadio | 0,82 a 0,89 | adim. | resultado |

**Ánodo**

| Símbolo | Descripción | Valor | Unidad | Fuente |
| --- | --- | --- | --- | --- |
| c_vw, c_H₂ | Concentración de vapor de agua y de H₂ | variable | mol/m³ | incógnita |
| s | Saturación de agua líquida (fracción del poro con líquido) | variable | adim. | incógnita |
| s_r | Saturación reducida (descuenta el agua inmóvil, s_im = 0,12) | calculado | adim. | `AnodeParams` |
| η_a | Sobrepotencial del ánodo | variable | V | incógnita |
| j_a | Corriente de la reacción de H₂ | variable | A/m² | |
| i_0,a | Densidad de corriente de intercambio del ánodo (32 °C) | 12615 | A/m² | `AnodeParams` |
| L_a | Espesor de la capa catalítica | 19 | µm | `AnodeParams` |
| ε_a | Porosidad de la capa catalítica | 0,4 | adim. | `AnodeParams` |
| L_GDL, ε_GDL | Espesor y porosidad de la capa de difusión de gas | 171 µm; 0,6 | µm; adim. | `AGDLParams` |
| J_iw,v, J_iw,l | Intercambio de agua (vapor, líquido) entre la membrana y la capa catalítica | variable | mol/(m²·s) | |
| J_vw, J_H₂ | Flujo difusivo de vapor y de H₂ hacia la capa de difusión de gas | variable | mol/(m²·s) | |
| J_lw | Flujo de agua líquida (Darcy) | variable | mol/(m²·s) | |
| R_w | Velocidad de condensación (+) o evaporación (−) | variable | mol/(m²·s) | |
| K | Permeabilidad (capa catalítica, capa de difusión de gas) | 1×10⁻¹³; 1×10⁻¹² | m² | `AnodeParams`, `AGDLParams` |
| p_l, p_g, p_c | Presión del líquido, del gas y capilar | variable | Pa | |
| ρ_w | Densidad del agua líquida | 1000 | kg/m³ | `AnodeParams` |
| M_w | Masa molar del agua | 0,018 | kg/mol | `AnodeParams` |
| μ_w | Viscosidad del agua líquida | 1×10⁻³ | Pa·s | código |

**Hidrodinámica del cátodo**

| Símbolo | Descripción | Valor | Unidad | Fuente |
| --- | --- | --- | --- | --- |
| Q_ca | Caudal que pasa por el fieltro | calculado | m³/s | |
| ΔP_canal | Caída de presión en el canal | calculado | Pa | correlación del código |
| μ | Viscosidad del catolito | calculado | Pa·s | `initialize_cathode_viscosity` |
| K | Permeabilidad del fieltro (Kozeny-Carman) | calculado | m² | |
| K_KC | Constante de Kozeny-Carman | 49,5 | adim. | `CellParams` |
| d_f | Diámetro de fibra | 17,6 | µm | `CellParams` |

## 6. Métodos numéricos

En esta sección se detallarán todos los métodos numéricos utilizados, tanto en el código original, como lo que se implementó en la modificación.


### 6.1 Código original y cómo resuelve las ecuaciones

El modelo base es el código rfbmodel1D (Barros, Huerta y Pino-Muñoz, 2026), que acompaña el artículo de Barros et al. (2026). Este se trabajó sin modificaciones mayores, a excepción del parche descrito al final de esta sección.

- **Discretización espacial (volúmenes finitos)** Cada dominio 1-D se dividió en volúmenes de control, y en cada uno de ellos se plantea el balance detallado en la sección 5.1: la acumulación es igual a lo que entra menos lo que sale por sus caras, más lo que se genera adentro. Las incógnitas se guardan en el centro del volumen.
  - Cátodo: 100 volúmenes (NC = 100) en una malla que es no uniforme, más fina cerca del tanque y de la membrana, ahí los gradientes son mayores.
  - Membrana: 60 volúmenes (NM = 60) en una malla uniforme.
  - Tanque y ánodo: un solo volumen cada uno (0-D).
- **Cómo se calcula cada término en las caras.**
  - Difusión: es la diferencia entre los centros de sus vecinos dividida por la distancia entre ellos.
  - Convección: es el valor promedio entre los vecinos si el número de Péclet de la celda es menor que 2, y valor aguas arriba si es mayor. Con la configuración elegida, la velocidad a través del espesor es v = 0, por lo que este término no tiene efecto.
  - Migración y ley de Ohm: es el gradiente de potencial entre los centros vecinos. En la membrana, la conductividad en cada cara es la media de los dos volúmenes vecinos.
  - Reacción, potencial de equilibrio y conductividades: se evalúan en cada volumen con el estado instantáneo.
- **Acople entre dominios.** Los dominios se conectan por sus caras con condiciones de flujo. En la interfaz membrana/cátodo, el código agrega una incógnita extra (la concentración de H⁺ en la cara, c_H*) que fija que el flujo de protones sea igual a la corriente, N_H = i/F.
- **Funciones que se quiebran.** Los procesos que cambian de forma según sorción o desorción de agua, condensación o evaporación, se suavizan con funciones tanh y logaddexp. Así el sistema no tiene saltos que dificulten la convergencia.
- **Sistema de ecuaciones diferenciales-algebraicas (DAE).** Todas las ecuaciones se escriben juntas como F(t, y, y') = 0, con 733 incógnitas: 5 del tanque, 6 por volumen del cátodo, 2 por volumen de la membrana, 7 del ánodo y 1 de acople.
  - Las concentraciones, λ y las variables del ánodo tienen derivada en el tiempo (ecuaciones diferenciales).
  - Los potenciales (Φ_el, Φ_io, Φ_m), el sobrepotencial del ánodo y c_H* son ecuaciones algebraicas.
  - Cada bloque de residuos se escala por una magnitud característica para que todos los bloques sean de orden 1.
- **Integración en el tiempo.** Se usa el método BDF del paquete solve_dae 0.2.4, con orden y paso de tiempo variables, rtol = 10⁻⁶ y una tolerancia absoluta por variable. Se usa este método porque el sistema tiene ecuaciones algebraicas y procesos con escalas de tiempo muy distintas, que un método explícito no resolvería de forma estable.
- **Condición inicial.** Antes de integrar nada, el código resuelve las ecuaciones algebraicas y las derivadas iniciales para que las ecuaciones se cumplan en t = 0.
- **Reparto de caudal.** Al inicio, el caudal que pasa por el fieltro (Q_ca) se obtiene por bisección, lo que iguala la caída de presión en el fieltro y el canal.
- **Parche.** En `submesh.py` (commit 4d70ba3) se corrigió el operador de difusión: el factor 1/dx_face en la malla uniforme y las distancias entre centros en la no uniforme. Este cambio no es parte de la modificación del proyecto, solo se hizo porque sin él el código base entregado no convergía.

### 6.2 Implementación numérica de la modificación

- **Dónde está la modificación:** Toda la modificación al código base está en dos archivos nuevos: `rfbmodel1D-master/src/donnan_membrana.py` (equilibrio Donnan y conductividad κ_D) y la subclase `CeldaDonnan` en `rfbmodel1D-master/tutoriales/P01_inicio.py`. No se modificó nada dentro de `rfbmodel1D/`, que es donde está el código original.

- **Cómo se conecta con el código original:** El código original calcula la conductividad de la membrana en el método  `update_kappa_io_m`, que se ejecuta cada vez que el integrador evalúa el sistema de ecuaciones. `CeldaDonnan` es una copia del modelo original que reemplaza solo ese método (y `update_kappa_io_cathode`, ver paso 1). Primero se calcula κ_m(λ) igual que el original y después lo multiplica por f. Todo lo demás se mantiene sin cambios.

- **Qué hace el sistema en cada evaluación:**
  1. Lee la composición del electrolito en el último nodo del cátodo(c_i,s). `CeldaDonnan` y la guarda al redefinir `update_kappa_io_cathode`.
  2. Resuelve el equilibrio Donnan con esa composición para obtener Δφ_D y las concentraciones dentro de la membrana (c_i,m).
  3. Repite el paso 2 con la misma solución pero sin vanadio (c_V4 = c_V5 = 0, con el SO₄²⁻ recalculado por la electroneutralidad).
  4. Con cada resultado se calcula κ_D por Nernst-Einstein, que es una suma directa y no requiere un método numérico, y se obtiene f como el cociente entre ambos.
  5. Se multiplica κ_m(λ) por f en cada nodo de la membrana y el integrador sigue con ese valor.

- **Ecuación no lineal de Donnan:** El paso que requiere un método numérico es encontrar Δφ_D. Al reemplazar la repartición de cada ion en la electroneutralidad, queda una ecuación con una incógnita:

  g(Δφ_D) = Σ z_i c_i,s exp(−z_i F Δφ_D/RT) − c_f,poro = 0

  No tiene solución analítica cuando hay iones de distinta carga (z = +2, +1, −1 y −2), así que se resuelve numéricamente con el método `scipy.optimize.brentq`.
  - **Cómo funciona el método:** Parte de un intervalo donde g cambia de signo y se achica en cada iteración. Si g cambia de signo en el intervalo, el método garantiza que se encuentra la raíz.
  - **Por qué el intervalo [−0,3; +0,3] V:** En −0,3 V los cationes se concentran mucho en la membrana y g es positiva; en +0,3 V dominan los aniones y g es negativa. La raíz (Δφ_D entre −8 y −11 mV) está dentro del intervalo.
  - **Por qué la raíz es única:** g es siempre decreciente (dg/dΔφ_D = −F/(RT)·Σ z_i² c_i,m < 0), así que cruza el cero una sola vez.
  - **Tolerancia:** Se pide que xtol = rtol = 10⁻¹⁵, el límite de precisión del computador, porque cada resolución toma muy poco tiempo y así el error del Donnan no se suma al del integrador.

- **Precisión del Donnan.** Se verificó de dos formas:
  - **Electroneutralidad:** al reemplazar la solución en g, el error relativo es ≤ 9×10⁻¹⁴, es decir, la carga dentro de la membrana compensa la carga fija casi exactamente.
  - **Caso analítico:** para un electrolito simple con un solo catión y un solo anión de carga 1 (caso 1:1), la ecuación tiene solución exacta, c_H,m = c_f/2 + √(c_f²/4 + c_s²). El código reproduce ese valor con un error de 9×10⁻¹⁵.

- **Acople:** Como f se recalcula dentro de cada evaluación, queda acoplado al resto del sistema, si cambia la composición del cátodo, cambia f en la misma iteración. El integrador BDF trabaja siempre con la conductividad corregida, sin un paso de tiempo aparte.

### 6.3 Estabilidad: problema encontrado y solución

- **Problema:** En la primera versión de la modificación al código, la corrida terminaba con una corriente de −736 A/m², aunque la celda opera a −500 A/m². El modelo no cumplía la condición galvanostática.

- **Causa:** Para calcular f se usa la concentración de H⁺ en la cara membrana/cátodo (c_H*). Se identificó que el código estaba calculando cosas en un orden erróneo, en concreto calculaba la conductividad antes de actualizar el c_H*. Por eso, f se calculaba con el c_H* de la evaluación anterior, no con el de la actual (y en la primera evaluación, con c_H* = 0).

- **Por qué esto afecta:** El método BDF evalúa el sistema muchas veces en cada paso de tiempo, probando distintos estados para encontrar la solución. Para que eso funcione, el mismo estado tiene que dar siempre el mismo resultado. Con un valor atrasado, el resultado dependía también de la evaluación anterior.

- **Solución:** Se usan las concentraciones de H⁺ y HSO₄⁻ siempre del último nodo del cátodo, que son parte del estado actual. Es el mismo nodo de donde se toman c_V4 y c_V5, así que toda la composición que entra al Donnan corresponde al mismo punto en el mismo instante. La diferencia con c_H* era de solo 1 mol/m³ (4983 frente a 4984 mol/m³), por lo que el cambio no alteró la física.

- **Cómo se comprobó:** La prueba `tutoriales/test_acople_donnan.py` evalúa el sistema en un estado inicial, luego en otro y después otra vez en el estado inicial. Si el cálculo depende solo del estado, la primera y la tercera evaluación deben ser iguales. Con la solución la diferencia es 0; antes era 0,32.

- **Resultado.** Con la solución, las 9 corridas (caso base, caso nuevo y sensibilidad, a SoC 0,2, 0,5 y 0,9) cumplen i = −500,000 A/m² y convergen con las mismas tolerancias del código original.

### 6.4 Precisión: Estudio de convergencia y de tolerancia

Para comprobar que los resultados no dependen de la discretización, se tomó el caso a SoC 0,2 (ya que es a donde el efecto es mayor) y se repitió con mallas (cantidad de volumenes que dividen el cátodo y la memebrana) más grandes, y con tolerancias del integrador más relajadas y más estrictas. Para cada configuración se corrió el caso base y el caso nuevo en `tutoriales/P01_convergencia.py`. Los datos se encuentran en: `resultados/P01_convergencia.csv`.

![Estudio de malla y tolerancia](rfbmodel1D-master/resultados/P01_fig_convergencia.png)

| Resultado | Error por la malla usada (100, 60) | Error por la tolerancia usada (rtol = 10⁻⁶) |
| --- | --- | --- |
| f | 0,016 % | 5×10⁻⁷ % |
| ΔΦ_m nuevo / ΔΦ_m base | 0,016 % | < 10⁻⁶ % |
| ΔV | 0,13 % | 5×10⁻⁴ % |
| ΔP | 0,13 % | 5×10⁻⁴ % |

Los errores de malla se midieron respecto a una nueva malla de (200, 120) y los de tolerancia respecto a un nuevo rtol = 10⁻⁸.

- **Malla:** Con la malla actual usada, los resultados d cambian como máximo un 0,13 % respecto de una malla cuatro veces más fina, lo que es menos del 1 % exigido.
- **Tolerancia:** El efecto de la tolerancia es menos de 0,001 %, por lo que no influye en los resultados.

## 9. Análisis e interpretación de resultados

Para analizar las modificaciones alcodigo se compara el caso base (rfbmodel1D sin modificar) y el caso nuevo (conductividad de la membrana corregida con el equilibrio Donnan, carga fija por volumen de poro), en descarga galvanostática a 500 A/m² y 32 °C durante 300 s, en SoC 0,2, 0,5 y 0,9.

![Figura principal](rfbmodel1D-master/resultados/P01_fig_principal.png)

| SoC | κ_m [S/m]: base → nuevo (Δ %) | ΔΦ_m [mV]: base → nuevo (Δ %) | V [V]: base → nuevo (ΔV) | ΔP [W/m²] (% de P_base) |
| --- | --- | --- | --- | --- |
| 0,2 | 4,646 → 3,809 (−18,0 %) | 13,47 → 16,43 (+22,0 %) | 1,0574 → 1,0542 (−3,26 mV) | 1,63 (0,31 %) |
| 0,5 | 4,617 → 3,896 (−15,6 %) | 13,56 → 16,07 (+18,5 %) | 1,0967 → 1,0940 (−2,76 mV) | 1,38 (0,25 %) |
| 0,9 | 4,578 → 4,078 (−10,9 %) | 13,68 → 15,35 (+12,3 %) | 1,1494 → 1,1475 (−1,85 mV) | 0,92 (0,16 %) |

ΔP = |i|·(V_base − V_nuevo) es la potencia que se pierde por unidad de área por el efecto del vanadio. Los datos se extraen de `resultados/P01_comparacion_base_vs_nuevo.csv`, generados con `tutoriales/P01_comparacion.py`.

- **Qué cambió:** En el caso modificado, que ahora incluye el vanadio absorbido, la conductividad de la membrana bajó entre 10,9 y 18,0%, y la caída de potencial en la membrana subió entre 12,3 y 22,0 %. El efecto es mayor a bajo SoC.

- **Por qué bajó la conductividad:** El vanadio no baja la conductividad por ser mal conductor, sino porque desplaza a los protones de la membrana que son los principales conductores. Los protones aportan entre 98,8 y 99,6 % de la conductividad calculada con el Donnan, y el vanadio menos de 0,2 %. A SoC 0,2, la concentración de H⁺ dentro de la membrana baja de 8367 a 6805 mol/m³ (−19 %), porque parte de los sitios de carga fija pasan ahora a estar ocupados por vanadio, que se mueve mucho más lento (`resultados/P01_rev_aportes_kappa.csv`).

- **Por qué el efecto es mayor a bajo SoC:** A SoC bajo domina el VO²⁺ (z = 2) y a SoC alto el VO₂⁺ (z = 1). Como el reparto para Donnan depende de la carga del ion, el VO²⁺ entra en mayor cantidad a la membrana y cada uno ocupa dos sitios de carga fija, así que desplaza más protones. En otras palabras, se favorece a mayor z.

- **Por qué la caída en la membrana sube:** La caída óhmica es inversamente proporcional a la conductividad (ΔΦ_m = |i|·L_m/κ_m). Por eso ΔΦ_m aumenta en un factor 1/f. A SoC 0,2, 13,47/0,8197 = 16,43 mV. Una caída de 18 % en κ_m se traduce en un aumento de 22 % en ΔΦ_m.

- **Efecto en voltaje:** El voltaje de la celda baja entre 1,85 y 3,26 mV. El aumento de ΔΦ_m explica cerca del 90 % de esa pérdida (2,96 de 3,26 mV a SoC 0,2), así que casi todo el efecto sobre la celda viene de la membrana.

- **Rendimiento:** La potencia perdida es máximo 1,63 W/m², un 0,31 % de la potencia de la celda. Este valor es pequeño aunque la resistencia de la membrana suba a 22 %, porque en esta celda la membrana representa solo ~1,3 % del voltaje (13,5 mV de ~1,06 V).

- **Sensibilidad a la base de volumen:** Si la carga fija se cuenta por volumen de membrana hidratada en vez de volumen de poro, la caída de conductividad es cerca de cinco veces menor (−3,5 % a SoC 0,2: en gris en el gráfico). Es el supuesto que más influye en el resultado (sección 3.3).


## 10. Conclusiones, limitaciones y trabajo futuro

### 10.1 Conclusiones

A modo de conclusión, es posible establecer que el equilibrio de Donnan permitió predecir la conductividad de la membrana a partir de la composición del electrolito. Con esto, se resuelve la brecha principal encontrada en la literatura, donde la conductividad era ajustada al contenido de agua, y no predicha. El vanadio absorbido por la membrana redujo la conductividad de esta entre 10,9 y 18% (SoC 0,9 y 0,2) en el proceso de descarga de la batería a 500 A/m². COmo consecuencia de esto, la caída óhmica de la membrana aumentó entre 12,3 y 22,0 %, y el voltaje de la celda baja entre 1,85 y 3,26 mV. Esto se debe a que el vanadio desplaza protones de la membrana, y el efecto es mayor a un bajo SoC, porque ahí domina el VO²⁺ (z = 2), que Donnan favorece para ocupar más cargas fijas de la membrana. El impacto que tiene esto sobre la potencia de la batería es bajo (máximo 0,31 %), porque en esta celda específica, la membrana solo ocupada 1,3 % del voltaje total. Adicionalmente, el resultado depende en gran parte de sobre qué volumen se cuentan las cargas fijas, ya que contando todo el columen de membrana hidratada, el efecto es cinco veces menor.

### 10.2 Limitaciones

A pesar de los buenos resultados obtenidos, el modelo presenta algunas limitaciones que no se consideran, estas se detallan a continuación:

- **El resultado es solo un máximo:** El modelo toma como supuesto que toda la membrana tiene la misma cantidad de vanadio que en su interfaz con el cátodo, y no considera que el vanadio cruce hacia el ánodo. En realidad, el vanadio disminuye a lo largo de la membrana, por lo que la caída de conductividad real sería menor que la calculada.
- **El equilibrio Donnan se resolvió como si la solución fuera ideal:** En soluciones tan concentradas como el catolito (~5 M), los iones interactúan entre sí y su concentración efectiva no es igual a la real. Corregir esto cambia el resultado con una corrección simple, y podría cambiarlo más con un modelo que considere las actividades.
- **El resultado depende de parámetros de la membrana que no fueron medidos:** La carga fija por volumen de poro y las difusividades del vanadio vienen de los valores del modelo original, no de mediciones. Estos además son los parámetros que más influyen. Contar la carga fija por volumen de membrana hidratada reduce el efecto cerca de cinco veces.
- **No hay validación experimental:** Los resultados son predicciones del modelo, no hay una comparación con mediciones de conductividad o de resistencia de una bateria real.
- **El alcance de la simulación es acotado:** Solo se simuló la descarga a una corriente (500 A/m²), a una temperatura constante y durante 300s. El modelo no muestra cómo cambia el efecto a lo largo de un ciclo completo ni a otras corrientes u otros tiempos.

### 10.3 Trabajo futuro

Con el objetivo de abordar estas limitaciones, hay ciertas cosas que se pueden tomar en consideración para futuras mejores. En primer lugar se debería resolver el perfil de vanadio dentro de la memebrana e incluir su cruce hacia el ánodo, esto permitiría tener el efecto real en vez de un máximo. Otra mejora que se podría hacer es incluir los coeficientes de actividad en la solución, para no trabajar con el catolito como una solución ideal. También, se deberían usar parámetros medidos de la membranam como la carga fija por volumen de pori y las difusividades del vanadio en el Nafion, esto mejoraría los resultados. Además, se pdrían validar los resultados con mediciones de experimentos reales. Por último, también recomendaría en un futuro simular un ciclo completo de esta bateria, es decir la carga y la descarga, para ver el efecto del vanadio en el tiempo, y a distintas corrientes.


## Referencias

Asociación Chilena de Energías Renovables y Almacenamiento. (2026, 7 de enero). *ACERA presenta balance 2025 del sistema eléctrico: de los récords renovables al desafío de la ejecución*. https://www.acera.cl/acera-presenta-balance-2025-del-sistema-electrico-de-los-records-renovables-al-desafio-de-la-ejecucion/

Barros, J., Huerta, F., y Pino-Muñoz, C. A. (2026a). *Dynamic water transport and the impact of membrane structural changes in H₂-X flow batteries* [Manuscrito enviado para publicación]. Departamento de Ingeniería Química y Bioprocesos, Pontificia Universidad Católica de Chile.

Barros, J., Huerta, F., y Pino-Muñoz, C. A. (2026b). *rfbmodel1D* [Software]. Código que acompaña a Barros et al. (2026a), entregado en el curso IIQ3843, Pontificia Universidad Católica de Chile.

Elgammal, R. A., Tang, Z., Sun, C.-N., Lawton, J., y Zawodzinski, T. A., Jr. (2017). Species uptake and mass transport in membranes for vanadium redox flow batteries. *Electrochimica Acta, 237*, 1–11. https://doi.org/10.1016/j.electacta.2017.03.131

Lei, Y., Zhang, B. W., Bai, B. F., y Zhao, T. S. (2015). A transient electrochemical model incorporating the Donnan effect for all-vanadium redox flow batteries. *Journal of Power Sources, 299*, 202–211. https://doi.org/10.1016/j.jpowsour.2015.08.100

Neira, C. (2026, 3 de septiembre). Chile enfrenta récord de vertimientos renovables y busca aprovechar mejor la energía solar. *El Desconcierto*. https://eldesconcierto.cl/hoja-ruta/chile-enfrenta-record-vertimientos-renovables-y-busca-aprovechar-mejor-la-energia-solar-n5461952

Nichols, C. (2024, 25 de abril). *IDTechEx discusses future market penetration of the redox flow battery*. IDTechEx. https://www.idtechex.com/es/research-article/idtechex-discusses-future-market-penetration-of-the-redox-flow-battery/30954

Pino-Muñoz, C. A., Hewa Dewage, H., Yufit, V., y Brandon, N. P. (2017). A unit cell model of a regenerative hydrogen-vanadium fuel cell. *Journal of The Electrochemical Society, 164*(14), F1717–F1732. https://doi.org/10.1149/2.1431714jes

Rifo, M. (2026, 2 de marzo). Renovables alcanzan 71% de la generación del SEN en enero de 2026 y marcan peak de 93,6%. *Reporte Minero*. https://www.reporteminero.cl/noticia/noticias/2026/03/generacion-renovable-sen-enero-2026-71-por-ciento-generadoras

Suárez, W. (2025). *Reducir los vertimientos en Chile: una clave para aprovechar al máximo las energías renovables*. Ember. https://ember-energy.org/app/uploads/2025/09/ES-Reporte-Reducir-los-vertimientos-en-Chile-una-clave-para-aprovechar-al-maximo-las-energias-renovables-6.pdf

Tang, Z., Svoboda, R., Lawton, J. S., Aaron, D. S., Papandrew, A. B., y Zawodzinski, T. A. (2013). Composition and conductivity of membranes equilibrated with solutions of sulfuric acid and vanadyl sulfate. *Journal of The Electrochemical Society, 160*(9), F1040–F1047. https://doi.org/10.1149/2.083309jes

Weber, A. Z., y Newman, J. (2004). Transport in polymer-electrolyte membranes: II. Mathematical model. *Journal of The Electrochemical Society, 151*(2), A311–A325. https://doi.org/10.1149/1.1639157

Ye, M., Pino-Muñoz, C. A., Cannon, C. G., Sun, Y., Kucernak, A. R., Klusener, P. A. A., y Brandon, N. P. (2025). Understanding H₂-X redox flow battery performance through modeling and design of experiments. *Journal of Energy Storage, 132*, Artículo 117765. https://doi.org/10.1016/j.est.2025.117765

