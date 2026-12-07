"""
P01 — Comparación CASO BASE vs. CASO NUEVO (criterio 9) y verificación (criterio 8)
===================================================================================
CASO BASE : rfbmodel1D original, clase Cell sin ninguna modificación.
CASO NUEVO: CeldaDonnan, κ_m(λ) · f, con f del equilibrio Donnan en la cara cátodo/membrana.
            Se corre con las dos bases de volumen de la carga fija: "hidratada" y "poro".
Galvanostático, descarga a 500 A/m2, T = 32 °C, 300 s, SoC inicial 0,2 / 0,5 / 0,9.

    python tutoriales/P01_comparacion.py        (desde rfbmodel1D-master/)

Salidas en resultados/:
  P01_comparacion_base_vs_nuevo.csv   tabla con diferencias absolutas y relativas y ΔP
  P01_fig_principal.png               figura principal
"""
import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
from P01_inicio import J, SALIDA, correr
from rfbmodel1D.cells.cell import Cell
from donnan_membrana import c_f_base, factor_f, solucion_tanque

SOCS = (0.2, 0.5, 0.9)
I = abs(J)                                   # |i| [A/m2]

# ---- Corridas ---------------------------------------------------------------------------------
res = {}
for soc in SOCS:
    res[soc, "base"] = correr(soc, 1.0, clase=Cell)                     # código original
    for b in ("hidratada", "poro"):
        res[soc, b] = correr(soc, "donnan", base=b)
    for k in ("base", "hidratada", "poro"):
        r = res[soc, k]
        print(f"SoC {soc} {k:9s}: f={r['f']:.4f}  κ_m={r['kappa_m']:.4f} S/m  ΔΦ_m={r['dphi_m']*1e3:.3f} mV  "
              f"V={r['V']:.5f} V  i_io={r['i_io']:.3f}  éxito={r['exito']}  "
              f"err Faraday={r['err_faraday']:.1e}  deriva ΔΦ_m={r['deriva_dphi']:.1e}")

# ---- Verificaciones (criterio 8) --------------------------------------------------------------
ref = SALIDA / "P01_base.csv"                # tabla del Paso 1 de la guía
if ref.exists():
    g = np.loadtxt(ref, delimiter=",", skiprows=1)
    b = np.array([[s, res[s, "base"]["V"], res[s, "base"]["dphi_m"], res[s, "base"]["kappa_m"]] for s in SOCS])
    # Bit a bit solo si cada SoC corre en un proceso nuevo (ver `P01_inicio.py base`): el modelo
    # original guarda las condiciones de borde en un diccionario compartido entre celdas, y la
    # corrida anterior cambia el punto de partida de la inicialización (~1e-13 relativo).
    dif = np.max(np.abs(b[:, 1:] / g[:, 1:4] - 1))
    print(f"Caso base (Cell original) vs. tabla del Paso 1: máx. diferencia relativa = {dif:.1e}")
    assert dif < 1e-9
for r in res.values():
    assert r["exito"], "solve_dae no convergió"
    assert abs(r["i_io"] - J) / abs(J) < 1e-2, f"i_io = {r['i_io']}"
    assert abs(r["err_faraday"]) < 1e-2, f"balance de Faraday = {r['err_faraday']}"
print("Todas las corridas: convergen, |i_io − (−500)|/500 < 1 % y balance de Faraday < 1 %.")

# ---- Tabla CASO BASE vs. CASO NUEVO -----------------------------------------------------------
cab = ["soc", "caso", "base_cf", "f", "kappa_m_Sm", "d_kappa_Sm", "d_kappa_pct",
       "dPhi_m_mV", "d_dPhi_m_mV", "d_dPhi_m_pct", "V_V", "dV_mV", "dV_pct",
       "P_Wm2", "dP_perdida_Wm2", "dP_perdida_pct", "i_io_Am2", "err_faraday_pct", "deriva_dPhi_m_pct"]
filas = []
for soc in SOCS:
    rb = res[soc, "base"]
    P_b = I * rb["V"]
    for k in ("base", "hidratada", "poro"):
        r = res[soc, k]
        P = I * r["V"]
        dP = I * (rb["V"] - r["V"])          # potencia perdida extra [W/m2] (> 0: se pierde potencia)
        filas.append([soc, "base" if k == "base" else "nuevo", "-" if k == "base" else k, r["f"],
                      r["kappa_m"], r["kappa_m"] - rb["kappa_m"], 100 * (r["kappa_m"] / rb["kappa_m"] - 1),
                      r["dphi_m"] * 1e3, (r["dphi_m"] - rb["dphi_m"]) * 1e3, 100 * (r["dphi_m"] / rb["dphi_m"] - 1),
                      r["V"], (r["V"] - rb["V"]) * 1e3, 100 * (r["V"] / rb["V"] - 1),
                      P, dP, 100 * dP / P_b, r["i_io"], 100 * r["err_faraday"], 100 * r["deriva_dphi"]])
with open(SALIDA / "P01_comparacion_base_vs_nuevo.csv", "w") as fh:
    fh.write(",".join(cab) + "\n")
    for f in filas:
        fh.write(",".join(x if isinstance(x, str) else f"{x:.10g}" for x in f) + "\n")
print("\nSoC | caso      | f      | κ_m [S/m] (Δ%)    | ΔΦ_m [mV] (Δ%)     | V [V] (ΔV mV)       | ΔP [W/m2] (%)")
for f in filas:
    print(f"{f[0]:.1f} | {f[2] if f[1]=='nuevo' else 'BASE':9s} | {f[3]:.4f} | {f[4]:.3f} ({f[6]:+6.2f} %) | "
          f"{f[7]:6.2f} ({f[9]:+6.2f} %) | {f[10]:.4f} ({f[11]:+6.2f}) | {f[14]:.3f} ({f[15]:.3f} %)")

# ---- Figura principal -------------------------------------------------------------------------
plt.rcParams.update({"axes.spines.top": False, "axes.spines.right": False, "axes.grid": True,
                     "grid.color": "#e4e3dd", "grid.linewidth": 0.8, "axes.edgecolor": "#8a897f",
                     "font.size": 10, "lines.linewidth": 2})
COL = {"hidratada": "#2a78d6", "poro": "#eb6834"}
ETQ = {"hidratada": "c$_f$ por volumen hidratado (1390 mol/m$^3$)",
       "poro": f"c$_f$ por volumen de poro ({c_f_base('poro'):.0f} mol/m$^3$)"}
fig, ax = plt.subplots(1, 2, figsize=(11, 4.3))
s_fino = np.linspace(0.1, 0.9, 81)
for b in ("hidratada", "poro"):
    curva = [100 * (1 - factor_f(solucion_tanque(s), c_f_base(b))) for s in s_fino]
    ax[0].plot(s_fino, curva, color=COL[b], label=ETQ[b])
    ax[0].plot(SOCS, [100 * (1 - res[s, b]["f"]) for s in SOCS], "o", ms=7, color=COL[b],
               mec="white", mew=1.5)
ax[0].set(xlabel="SoC [-]", ylabel="Caída de conductividad de la membrana, 1 − f [%]",
          title="(a) Vanadio absorbido (Donnan) vs. SoC", ylim=(0, None))
ax[0].legend(frameon=False, fontsize=8, loc="upper right")
ax[0].text(0.02, 0.03, "línea: composición de tanque · punto: simulación acoplada",
           transform=ax[0].transAxes, fontsize=7.5, color="#5e5d56")
w = 0.12
for j, b in enumerate(("hidratada", "poro")):
    dP = [I * (res[s, "base"]["V"] - res[s, b]["V"]) for s in SOCS]
    pct = [100 * d / (I * res[s, "base"]["V"]) for s, d in zip(SOCS, dP)]
    x = np.array(SOCS) + (j - 0.5) * (w + 0.01)
    ax[1].bar(x, dP, width=w, color=COL[b], label=ETQ[b])
    for xi, d, p in zip(x, dP, pct):
        ax[1].annotate(f"{d:.2f}\n({p:.2f} %)", (xi, d), xytext=(0, 3), textcoords="offset points",
                       ha="center", fontsize=7.5)
ax[1].set(xlabel="SoC [-]", ylabel="Potencia perdida extra, ΔP [W/m$^2$]", xticks=SOCS,
          title="(b) Pérdida de potencia vs. caso base a 500 A/m$^2$")
ax[1].set_ylim(0, 1.3 * max(I * (res[s, "base"]["V"] - res[s, "poro"]["V"]) for s in SOCS))
ax[1].legend(frameon=False, fontsize=8, loc="upper right")
fig.suptitle("El vanadio absorbido baja la conductividad de la membrana y la potencia de la celda "
             "(HVRFB, descarga 500 A/m$^2$, 32 °C)", fontsize=10.5)
fig.tight_layout(); fig.savefig(SALIDA / "P01_fig_principal.png", dpi=150)
print("Listo: resultados/P01_comparacion_base_vs_nuevo.csv y P01_fig_principal.png")
