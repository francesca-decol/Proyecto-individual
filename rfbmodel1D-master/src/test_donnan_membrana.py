"""
Pruebas de src/donnan_membrana.py (guía P01, Paso 5 y tabla 'Verificación').

    .venv/bin/python src/test_donnan_membrana.py      (o: pytest src/)
"""
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
from donnan_membrana import (C_F, D_M, F, R, Z, c_f_base, donnan, epsilon_agua, factor_f,
                             kappa_donnan, lambda_desde_cf, residuo_electroneutralidad,
                             sin_vanadio, solucion, solucion_tanque)

T = 305.15


def test_electroneutralidad():
    """Residuo relativo < 1e-8 en todo el rango de SoC de la guía."""
    peor = 0.0
    for soc in np.linspace(0.1, 0.9, 81):
        _, c_m = donnan(solucion_tanque(soc), C_F, T)
        peor = max(peor, abs(residuo_electroneutralidad(c_m, C_F)) / C_F)
    assert peor < 1e-8, peor
    return peor


def test_analitico_1a1():
    """Solución 1:1 de solo H+ y HSO4-: c_H,m = c_f/2 + sqrt(c_f²/4 + c_s²)."""
    peor = 0.0
    for c_s in (10.0, 500.0, 1390.0, 4963.0, 10000.0):
        _, c_m = donnan({"H": c_s, "HSO4": c_s}, C_F, T)
        c_H_an = C_F / 2 + np.sqrt(C_F**2 / 4 + c_s**2)
        c_A_an = c_s**2 / c_H_an
        err = max(abs(c_m["H"] - c_H_an) / c_H_an, abs(c_m["HSO4"] - c_A_an) / c_A_an)
        peor = max(peor, err)
    assert peor < 1e-10, peor
    return peor


def test_kappa_solo_H():
    """Solo H+ (c_H,m = c_f): κ_D = F²/(RT)·D_H·c_f ≈ 17 S/m a 305 K."""
    k = kappa_donnan({"H": C_F}, T)
    assert 16.5 < k < 17.5, k
    assert np.isclose(k, F**2 / (R * T) * D_M["H"] * C_F, rtol=1e-14)
    return k


def test_f_tiende_a_1():
    """c_V → 0 ⇒ f → 1 (y 0 < f ≤ 1 siempre)."""
    fs = []
    for cV in (1000.0, 100.0, 10.0, 1.0, 1e-3, 1e-6):
        fs.append(factor_f(solucion(0.5 * cV, 0.5 * cV, 4963.0, 4963.0 * 3 / 5), C_F, T))
    assert all(0 < f <= 1 for f in fs), fs
    assert np.all(np.diff(fs) > 0), fs          # crece al bajar el vanadio
    assert abs(fs[-1] - 1) < 1e-8, fs[-1]
    return fs


def test_composicion_solucion():
    """Punto 3: la solución es electroneutra, y sin vanadio el SO4 se recalcula a (c_H − c_HSO4)/2."""
    for soc in (0.1, 0.5, 0.9):
        c_s = solucion_tanque(soc)
        assert abs(sum(Z[i] * c for i, c in c_s.items())) < 1e-9
        assert np.isclose(c_s["HSO4"], 4963.0 * 3 / 5)
        c0 = sin_vanadio(c_s)
        assert c0["V4"] == 0 and c0["V5"] == 0
        assert np.isclose(c0["SO4"], (c_s["H"] - c_s["HSO4"]) / 2)
        assert abs(sum(Z[i] * c for i, c in c0.items())) < 1e-9
    assert (Z["V4"], Z["V5"], Z["H"], Z["HSO4"], Z["SO4"]) == (2, 1, 1, -1, -2)


def test_equilibrio_bisulfato_se_conserva():
    """Punto 3: el Donnan ideal respeta HSO4- ⇌ H+ + SO4 2- (el cociente c_H·c_SO4/c_HSO4 no cambia)."""
    for base in ("hidratada", "poro"):
        c_s = solucion_tanque(0.3)
        _, c_m = donnan(c_s, c_f_base(base), T)
        Q_s = c_s["H"] * c_s["SO4"] / c_s["HSO4"]
        Q_m = c_m["H"] * c_m["SO4"] / c_m["HSO4"]
        assert np.isclose(Q_s, Q_m, rtol=1e-12), (base, Q_s, Q_m)


def test_base_poro():
    """Punto 1: ε desde c_f con V_m y V_w del modelo, y la tabla de 1 − f de la estudiante."""
    lam = lambda_desde_cf(C_F)
    eps = epsilon_agua(lam)
    assert np.isclose(lam, 9.3656, atol=1e-3) and np.isclose(eps, 0.2355, atol=1e-4)
    assert np.isclose(c_f_base("poro"), 1 / (lam * 1.809e-5), rtol=1e-12)
    assert c_f_base("hidratada") == C_F
    ref = {0.4: (10.5, 9.0, 6.4), 0.3: (14.2, 12.2, 8.5), None: (18.0, 15.5, 10.6)}
    for eps_i, esperado in ref.items():
        c_f = c_f_base("poro", eps=eps_i)
        obt = [100 * (1 - factor_f(solucion_tanque(s), c_f, T)) for s in (0.2, 0.5, 0.9)]
        assert np.allclose(obt, esperado, atol=0.05), (eps_i, obt)
        _, c_m = donnan(solucion_tanque(0.5), c_f, T)
        assert abs(residuo_electroneutralidad(c_m, c_f)) / c_f < 1e-8
    return eps


if __name__ == "__main__":
    print(f"1) Electroneutralidad: peor residuo relativo = {test_electroneutralidad():.2e}  (< 1e-8)  OK")
    print(f"2) Caso 1:1 vs. analítico: peor error relativo = {test_analitico_1a1():.2e}  OK")
    print(f"3) κ_D solo H+ a {T} K = {test_kappa_solo_H():.3f} S/m  (≈ 17)  OK")
    fs = test_f_tiende_a_1()
    print("4) f con c_V = 1000 → 1e-6 mol/m3: " + ", ".join(f"{f:.6f}" for f in fs) + "  OK")
    test_composicion_solucion(); print("5) Composición: solución electroneutra, SO4 sin V = (c_H − c_HSO4)/2  OK")
    test_equilibrio_bisulfato_se_conserva(); print("6) Equilibrio HSO4-/SO4 2- conservado dentro de la membrana  OK")
    print(f"7) Base poro: ε = {test_base_poro():.4f}, c_f,poro = {c_f_base('poro'):.0f} mol/m3, tabla 1 − f reproducida  OK")
    print("Todas las pruebas pasaron.")
