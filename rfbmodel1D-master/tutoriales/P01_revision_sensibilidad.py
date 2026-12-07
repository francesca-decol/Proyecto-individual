"""
P01 — Revisión del Donnan: sensibilidades de los supuestos (sin simular la celda)
=================================================================================
NO cambia el modelo: solo evalúa cuánto se mueve f si se cambia cada supuesto.
Composición de la solución = tanque (guía, Paso 5), T = 305,15 K.

    python tutoriales/P01_revision_sensibilidad.py      (desde rfbmodel1D-master/)

Salidas en resultados/:
  P01_rev_aportes_kappa.csv   punto 4: aporte de cada ion a κ_D, con y sin vanadio
  P01_rev_sensibilidad.csv    puntos 1, 2, 4 y 5: f bajo cada variante de supuesto
"""
import sys
from pathlib import Path

import numpy as np
from scipy.integrate import trapezoid

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
from donnan_membrana import (D_M, F, R, Z, c_f_base, donnan, kappa_donnan, sin_vanadio,
                             solucion, solucion_tanque)

SALIDA = Path("resultados"); SALIDA.mkdir(exist_ok=True)
T = 305.15
SOCS = (0.2, 0.5, 0.9)
BASES = ("hidratada", "poro")


def f_de(c_s, c_f, D=D_M, ajuste=None):
    """f = κ_D(con V)/κ_D(sin V). `ajuste(c_s, c_f)` puede devolver una solución 'efectiva'
    (se usa para la corrección de actividad)."""
    def kappa(sol):
        sol_ef = ajuste(sol, c_f) if ajuste else sol
        _, c_m = donnan(sol_ef, c_f, T)
        return kappa_donnan(c_m, T, D)
    return kappa(c_s) / kappa(sin_vanadio(c_s))


# ---- Punto 2: actividades (corrección simple, solo para evaluar) ------------------------------
# Donnan con actividades: γ_i,m c_i,m = γ_i,s c_i,s exp(−z_i u)  ⇒  equivale a resolver el Donnan
# ideal con una solución "efectiva" c_i,s · γ_i,s/γ_i,m.
# Güntelberg (Debye–Hückel extendido): log10 γ_i = −A z_i² √I / (1 + √I), I en mol/L.
A_DH = 0.514          # [√(L/mol)] a ~32 °C


def gamma(z, I_molL):
    return 10 ** (-A_DH * z**2 * np.sqrt(I_molL) / (1 + np.sqrt(I_molL)))


def fuerza_ionica(c, c_f=0.0):
    """I = ½ Σ z² c  [mol/L]; en la membrana se suma la carga fija como ion monovalente."""
    return 0.5 * (sum(Z[i] ** 2 * v for i, v in c.items()) + c_f) / 1000


def ajuste_guntelberg(c_s, c_f, iter_max=50):
    """Solución efectiva con γ_s y γ_m de Güntelberg, autoconsistente en la membrana."""
    I_s = fuerza_ionica(c_s)
    I_m = I_s
    for _ in range(iter_max):
        ef = {i: v * gamma(Z[i], I_s) / gamma(Z[i], I_m) for i, v in c_s.items()}
        _, c_m = donnan(ef, c_f, T)
        I_nuevo = fuerza_ionica(c_m, c_f)
        if abs(I_nuevo - I_m) < 1e-12:
            break
        I_m = I_nuevo
    return ef


def ajuste_razon(r):
    """Sensibilidad genérica: γ_s/γ_m = r^(z²) (r < 1: la membrana 'favorece' menos a los iones)."""
    return lambda c_s, c_f: {i: v * r ** (Z[i] ** 2) for i, v in c_s.items()}


# ---- Punto 5: f uniforme vs. perfil de vanadio en la membrana --------------------------------
def f_perfil_lineal(c_s, c_f, n=401):
    """Si el vanadio de la solución equivalente cae linealmente de la cara del cátodo (s = 1) a
    la del ánodo (s = 0), las resistencias están en serie: 1/f_ef = ∫₀¹ ds / f(s)."""
    s = np.linspace(0, 1, n)
    f_s = np.array([f_de(solucion(si * c_s["V4"], si * c_s["V5"], c_s["H"], c_s["HSO4"]), c_f)
                    for si in s])
    return 1 / trapezoid(1 / f_s, s)


# ---- Tabla de sensibilidades ----------------------------------------------------------------
variantes = {
    "referencia (supuestos actuales)": dict(),
    "p1: ε desde λ del modelo en la cara (10,03)": dict(cf=lambda b: 1390 / (10.033 * 1.809e-5 / (10.033 * 1.809e-5 + 5.5e-4)) if b == "poro" else 1390),
    "p2: actividades Güntelberg (ambas fases)": dict(ajuste=ajuste_guntelberg),
    "p2: γ_s/γ_m = 0,8^(z²)": dict(ajuste=ajuste_razon(0.8)),
    "p2: γ_s/γ_m = 1,25^(z²)": dict(ajuste=ajuste_razon(1.25)),
    "p4: D_SO4 = 0": dict(D={**D_M, "SO4": 0.0}),
    "p4: D_SO4 = 2·D_HSO4": dict(D={**D_M, "SO4": 2 * D_M["HSO4"]}),
    "p4: D_SO4 = D_HSO4/2": dict(D={**D_M, "SO4": 0.5 * D_M["HSO4"]}),
    "p4: D_V del código original (vanadium_uptake)": dict(D={**D_M, "V4": 2.44e-10, "V5": 3.28e-10}),
    "p4: D_V = 0 (vanadio inmóvil)": dict(D={**D_M, "V4": 0.0, "V5": 0.0}),
    "p5: perfil lineal de V en la membrana": dict(perfil=True),
}

filas = []
for nombre, v in variantes.items():
    for base in BASES:
        c_f = v["cf"](base) if "cf" in v else c_f_base(base)
        fs = []
        for soc in SOCS:
            c_s = solucion_tanque(soc)
            if v.get("perfil"):
                fs.append(f_perfil_lineal(c_s, c_f))
            else:
                fs.append(f_de(c_s, c_f, v.get("D", D_M), v.get("ajuste")))
        filas.append((nombre, base, c_f, *fs))

ref = {b: next(r for r in filas if r[0].startswith("referencia") and r[1] == b) for b in BASES}
with open(SALIDA / "P01_rev_sensibilidad.csv", "w") as fh:
    fh.write("variante,base_cf,c_f_mol_m3,f_soc02,f_soc05,f_soc09,"
             "caida_kappa_pct_soc02,caida_kappa_pct_soc05,caida_kappa_pct_soc09,"
             "cambio_1mf_vs_ref_pct_soc02,cambio_1mf_vs_ref_pct_soc05,cambio_1mf_vs_ref_pct_soc09\n")
    print(f"{'variante':48s} {'base':9s}  1−f [%] SoC 0,2 / 0,5 / 0,9    cambio de (1−f) vs. ref.")
    for nombre, base, c_f, *fs in filas:
        caida = [100 * (1 - f) for f in fs]
        cambio = [100 * ((1 - f) / (1 - fr) - 1) for f, fr in zip(fs, ref[base][3:])]
        fh.write(f'"{nombre}",{base},{c_f:.1f},' + ",".join(f"{x:.6f}" for x in fs) + ","
                 + ",".join(f"{x:.3f}" for x in caida) + "," + ",".join(f"{x:.1f}" for x in cambio) + "\n")
        print(f"{nombre:48s} {base:9s}  " + " / ".join(f"{x:5.2f}" for x in caida)
              + "      " + " / ".join(f"{x:+6.1f}%" for x in cambio))

# ---- Punto 4: aporte de cada ion a κ_D -------------------------------------------------------
pref = F**2 / (R * T)
with open(SALIDA / "P01_rev_aportes_kappa.csv", "w") as fh:
    fh.write("base_cf,soc,caso,dphi_D_mV,ion,z,D_m2s,c_m_mol_m3,aporte_S_m,aporte_pct\n")
    for base in BASES:
        for soc in (0.2, 0.9):
            for caso, c_s in (("con V", solucion_tanque(soc)), ("sin V", sin_vanadio(solucion_tanque(soc)))):
                dphi, c_m = donnan(c_s, c_f_base(base), T)
                k_tot = kappa_donnan(c_m, T)
                print(f"\n[{base}, SoC {soc}, {caso}] Δφ_D = {dphi*1e3:.2f} mV, κ_D = {k_tot:.2f} S/m")
                for i in ("H", "V4", "V5", "HSO4", "SO4"):
                    c = c_m.get(i, 0.0)
                    k_i = pref * Z[i] ** 2 * D_M[i] * c
                    print(f"   {i:5s} c_m = {c:7.1f} mol/m3   aporte = {k_i:7.3f} S/m  ({100*k_i/k_tot:5.2f} %)")
                    fh.write(f"{base},{soc},{caso},{dphi*1e3:.4f},{i},{Z[i]},{D_M[i]:.3e},{c:.3f},{k_i:.5f},{100*k_i/k_tot:.4f}\n")
print("\nListo: resultados/P01_rev_sensibilidad.csv y P01_rev_aportes_kappa.csv")
