"""
P01 — Estudio de malla y de tolerancia (criterio 6: estabilidad y precisión)
============================================================================
¿Dependen ΔΦ_m, f, ΔV y ΔP de la discretización espacial o de la tolerancia del integrador?
Se corre a SoC 0,2 (donde el efecto del vanadio es mayor) el CASO BASE (Cell original) y el
CASO NUEVO (CeldaDonnan, base poro):

  Malla      (NC, NM) = (50, 30), (100, 60) [guía], (200, 120)        con tolerancia de la guía
  Tolerancia tol = 10, 1 [guía], 0,1, 0,01  (rtol = 1e-6·tol, atol = atol_guía·tol)  con malla de la guía

Error relativo de cada caso respecto del más fino de su serie. Con las tres mallas (razón 2) se
estima el orden observado p = log2(|q50 − q100| / |q100 − q200|).

    python tutoriales/P01_convergencia.py      (desde rfbmodel1D-master/)

Salidas: resultados/P01_convergencia.csv y P01_fig_convergencia.png
"""
import sys
import time
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
from P01_inicio import J, SALIDA, correr
from rfbmodel1D.cells.cell import Cell

SOC = 0.2
I = abs(J)
MALLAS = [(50, 30), (100, 60), (200, 120)]
TOLS = [10.0, 1.0, 0.1, 0.01]


def par(nc=100, nm=60, tol=1.0):
    """Corre base y nuevo con la misma malla y tolerancia; devuelve las cantidades a comparar."""
    t0 = time.perf_counter()
    rb = correr(SOC, 1.0, clase=Cell, nc=nc, nm=nm, tol=tol)
    rn = correr(SOC, "donnan", base="poro", nc=nc, nm=nm, tol=tol)
    for r in (rb, rn):
        assert r["exito"] and abs(r["i_io"] - J) < 5e-3, (nc, nm, tol, r["i_io"])
    # ΔΦ_m de la guía = Φ(último centro) − Φ(primer centro): cubre (NM − 1)/NM del espesor.
    # "corr" la lleva al espesor completo (×NM/(NM − 1)); el cociente nuevo/base no depende de esto.
    k_esp = nm / (nm - 1)
    return {"dphi_base_mV": rb["dphi_m"] * 1e3, "dphi_nuevo_mV": rn["dphi_m"] * 1e3,
            "dphi_nuevo_corr_mV": rn["dphi_m"] * 1e3 * k_esp, "razon_dphi": rn["dphi_m"] / rb["dphi_m"],
            "f": rn["f"],
            "V_base_V": rb["V"], "dV_mV": (rn["V"] - rb["V"]) * 1e3,
            "dP_Wm2": I * (rb["V"] - rn["V"]),
            "pasos_base": rb["n_pasos"], "pasos_nuevo": rn["n_pasos"],
            "err_faraday_max": max(abs(rb["err_faraday"]), abs(rn["err_faraday"])),
            "tiempo_s": time.perf_counter() - t0}


CANT = ["dphi_base_mV", "dphi_nuevo_mV", "dphi_nuevo_corr_mV", "razon_dphi", "f", "V_base_V", "dV_mV", "dP_Wm2"]
filas = []
for nc, nm in MALLAS:
    r = par(nc, nm); filas.append(("malla", nc, nm, 1.0, r))
    print(f"malla NC={nc:3d} NM={nm:3d}: " + "  ".join(f"{k}={r[k]:.6g}" for k in CANT) + f"  ({r['tiempo_s']:.0f} s)")
for tol in TOLS:
    if tol == 1.0:
        r = next(x[4] for x in filas if x[1:3] == (100, 60))       # ya corrida
    else:
        r = par(tol=tol)
    filas.append(("tolerancia", 100, 60, tol, r))
    print(f"tol ×{tol:<5g}: " + "  ".join(f"{k}={r[k]:.6g}" for k in CANT) + f"  pasos={r['pasos_nuevo']}")

# ---- Errores relativos respecto del caso más fino de cada serie ------------------------------
ref = {"malla": filas[2][4], "tolerancia": filas[-1][4]}
with open(SALIDA / "P01_convergencia.csv", "w") as fh:
    fh.write("serie,NC,NM,factor_tol,rtol," + ",".join(CANT) + ","
             + ",".join(f"err_rel_{k}" for k in CANT) + ",pasos_base,pasos_nuevo,err_faraday_max,tiempo_s\n")
    for serie, nc, nm, tol, r in filas:
        err = [abs(r[k] / ref[serie][k] - 1) for k in CANT]
        fh.write(f"{serie},{nc},{nm},{tol:g},{1e-6*tol:.0e}," + ",".join(f"{r[k]:.10g}" for k in CANT) + ","
                 + ",".join(f"{e:.3e}" for e in err)
                 + f",{r['pasos_base']},{r['pasos_nuevo']},{r['err_faraday_max']:.2e},{r['tiempo_s']:.1f}\n")

print("\nError relativo respecto del caso más fino [%]:")
print(f"{'caso':22s}" + "".join(f"{k:>15s}" for k in CANT))
for serie, nc, nm, tol, r in filas:
    nombre = f"malla {nc}/{nm}" if serie == "malla" else f"tol ×{tol:g}"
    print(f"{nombre:22s}" + "".join(f"{100*abs(r[k]/ref[serie][k]-1):15.2e}" for k in CANT))

orden = {}
q = [f[4] for f in filas[:3]]
for k in CANT:
    d1, d2 = abs(q[0][k] - q[1][k]), abs(q[1][k] - q[2][k])
    orden[k] = np.log2(d1 / d2) if d2 > 0 and d1 > 0 else np.nan
print("Orden observado en malla: " + "  ".join(f"{k}: p={v:.2f}" for k, v in orden.items()))

# ---- Figura ----------------------------------------------------------------------------------
plt.rcParams.update({"axes.spines.top": False, "axes.spines.right": False, "axes.grid": True,
                     "grid.color": "#e4e3dd", "grid.linewidth": 0.8, "axes.edgecolor": "#8a897f",
                     "font.size": 10, "lines.linewidth": 2})
SERIES = [("dphi_nuevo_mV", "ΔΦ$_m$ nuevo (definición de la guía, entre centros)", "#2a78d6"),
          ("dphi_nuevo_corr_mV", "ΔΦ$_m$ nuevo, espesor completo", "#e87ba4"),
          ("razon_dphi", "ΔΦ$_m$ nuevo / ΔΦ$_m$ base", "#eda100"),
          ("f", "f (factor Donnan)", "#eb6834"), ("dV_mV", "ΔV = V$_{nuevo}$ − V$_{base}$", "#1baf7a")]
fig, ax = plt.subplots(1, 2, figsize=(11, 5.0))
nm_ = [f[2] for f in filas[:2]]
for k, etq, col in SERIES:
    e = [max(100 * abs(f[4][k] / ref["malla"][k] - 1), 1e-12) for f in filas[:2]]
    ax[0].loglog(nm_, e, "o-", color=col, label=etq, ms=7, mec="white", mew=1.5)
ax[0].set(xlabel="Volúmenes de control en la membrana, NM (NC = 5/3·NM)",
          ylabel="Error relativo vs. malla 200/120 [%]", title="(a) Malla")
ax[0].set_xticks(nm_, [str(n) for n in nm_]); ax[0].minorticks_off()
tl = [f[3] for f in filas[3:-1]]
for k, etq, col in SERIES:
    e = [max(100 * abs(f[4][k] / ref["tolerancia"][k] - 1), 1e-12) for f in filas[3:-1]]
    ax[1].loglog(tl, e, "o-", color=col, label=etq, ms=7, mec="white", mew=1.5)
ax[1].set(xlabel="Factor de tolerancia (rtol = 10$^{-6}$·factor)",
          ylabel="Error relativo vs. factor 0,01 [%]", title="(b) Tolerancia del integrador BDF")
ax[1].set_xticks(tl, [f"{t:g}".replace(".", ",") for t in tl]); ax[1].minorticks_off()
ax[1].invert_xaxis()
for a in ax:
    a.axhline(1.0, color="#8a897f", lw=1, ls="--")
    a.text(a.get_xlim()[0], 1.15, " 1 %", fontsize=8, color="#5e5d56")
h, l = ax[0].get_legend_handles_labels()
fig.legend(h, l, loc="lower center", ncol=3, frameon=False, fontsize=8.5)
fig.suptitle("Convergencia de malla y de tolerancia: SoC 0,2, descarga a 500 A/m$^2$, caso nuevo en base poro\n"
             "(la guía usa NM = 60 y factor de tolerancia 1)", fontsize=10)
fig.tight_layout(rect=(0, 0.1, 1, 1)); fig.savefig(SALIDA / "P01_fig_convergencia.png", dpi=150)
print("Listo: resultados/P01_convergencia.csv y P01_fig_convergencia.png")
