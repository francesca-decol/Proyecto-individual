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

# ---- Figura principal (caso principal: base poro; base hidratada como sensibilidad) -----------
plt.rcParams.update({"axes.spines.top": False, "axes.spines.right": False, "axes.grid": True,
                     "grid.color": "#e4e3dd", "grid.linewidth": 0.8, "axes.edgecolor": "#8a897f",
                     "font.size": 10, "lines.linewidth": 2})
AZUL, GRIS, TINTA = "#2a78d6", "#a9a89f", "#3d3d3a"
coma = lambda x, n: f"{x:.{n}f}".replace(".", ",")
ETQ_P = f"Caso nuevo: c$_f$ por volumen de poro ({c_f_base('poro'):.0f} mol/m$^3$)"
ETQ_H = "Sensibilidad: c$_f$ por volumen hidratado (1390 mol/m$^3$)"
fig, ax = plt.subplots(1, 2, figsize=(11.5, 4.6))

# (a) caída de conductividad de la membrana, 1 − f
s_fino = np.linspace(0.1, 0.9, 81)
for b, col, lw, ls, etq in (("hidratada", GRIS, 1.5, "--", ETQ_H), ("poro", AZUL, 2.5, "-", ETQ_P)):
    curva = [100 * (1 - factor_f(solucion_tanque(s), c_f_base(b))) for s in s_fino]
    ax[0].plot(s_fino, curva, color=col, lw=lw, ls=ls, label=etq)
    ax[0].plot(SOCS, [100 * (1 - res[s, b]["f"]) for s in SOCS], "o", ms=8 if b == "poro" else 6,
               color=col, mec="white", mew=1.5, zorder=3)
for s in SOCS:
    y = 100 * (1 - res[s, "poro"]["f"])
    ax[0].annotate(f"{coma(y, 1)} %", (s, y), xytext=(0, 9), textcoords="offset points",
                   ha="center", fontsize=9, color=TINTA, fontweight="bold")
ax[0].set(xlabel="SoC [-]", ylabel="Caída de la conductividad de la membrana, 1 − f [%]",
          title="(a) κ de la membrana: caída por vanadio absorbido", ylim=(0, 22), xlim=(0.05, 0.95))
h, l = ax[0].get_legend_handles_labels()
ax[0].legend(h[::-1], l[::-1], frameon=False, fontsize=8, loc="upper right")   # caso nuevo primero
ax[0].text(0.02, 0.03, "línea: Donnan con composición de tanque · punto: simulación acoplada",
           transform=ax[0].transAxes, fontsize=7.5, color="#5e5d56")

# (b) potencia perdida extra respecto del caso base (código original)
x = np.arange(len(SOCS))
dP = {b: np.array([I * (res[s, "base"]["V"] - res[s, b]["V"]) for s in SOCS]) for b in ("poro", "hidratada")}
pct = {b: 100 * dP[b] / np.array([I * res[s, "base"]["V"] for s in SOCS]) for b in dP}
ax[1].bar(x - 0.17, dP["poro"], width=0.34, color=AZUL, label=ETQ_P)
ax[1].bar(x + 0.17, dP["hidratada"], width=0.34, color=GRIS, label=ETQ_H)
for xi, d, p in zip(x - 0.17, dP["poro"], pct["poro"]):
    ax[1].annotate(f"{coma(d, 2)} W/m$^2$\n({coma(p, 2)} %)", (xi, d), xytext=(0, 3),
                   textcoords="offset points", ha="center", fontsize=8.5, color=TINTA, fontweight="bold")
for xi, d in zip(x + 0.17, dP["hidratada"]):
    ax[1].annotate(coma(d, 2), (xi, d), xytext=(0, 3), textcoords="offset points",
                   ha="center", fontsize=7.5, color="#5e5d56")
ax[1].set_xticks(x, [coma(s, 1) for s in SOCS])
ax[1].set(xlabel="SoC [-]", ylabel="Potencia perdida extra, ΔP = |i|(V$_{base}$ − V) [W/m$^2$]",
          title="(b) Pérdida de potencia respecto del caso base", ylim=(0, 1.35 * dP["poro"].max()))
ax[1].grid(axis="x", visible=False)
ax[1].legend(frameon=False, fontsize=8, loc="upper right")

lo, hi = 100 * (1 - res[0.9, "poro"]["f"]), 100 * (1 - res[0.2, "poro"]["f"])
fig.suptitle(f"El vanadio absorbido (Donnan) baja κ de la membrana entre {coma(lo, 0)} y {coma(hi, 0)} % y la celda pierde "
             f"{coma(dP['poro'].min(), 1)}–{coma(dP['poro'].max(), 1)} W/m$^2$\n"
             "HVRFB, descarga a 500 A/m$^2$, 32 °C · caso base: rfbmodel1D original sin modificar",
             fontsize=10.5)
fig.tight_layout(); fig.savefig(SALIDA / "P01_fig_principal.png", dpi=150)
print("Listo: resultados/P01_comparacion_base_vs_nuevo.csv y P01_fig_principal.png")
