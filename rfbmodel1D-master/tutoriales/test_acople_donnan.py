"""
Prueba del acople Donnan (arreglo del desfase de c_H*).

Error original: factor_kappa leía c_H* de cell.bc, pero ese valor lo escribe
update_BC_cathode_membrane DESPUÉS de update_kappa_io_m. Así el residuo dependía de la evaluación
ANTERIOR (y no solo del estado y), y solve_dae no convergía.
Arreglo: usar H+ y HSO4- del último nodo del cátodo, que vienen en y.

Prueba: evaluar el residuo en y0, luego en otro estado y1, y otra vez en y0. Debe dar exactamente
lo mismo. La versión vieja (c_H*) se incluye para mostrar que NO lo cumple.

    .venv/bin/python tutoriales/test_acople_donnan.py      (desde rfbmodel1D-master/)
"""
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import P01_inicio as P
from iiq3843_utils import configurar, construir_celda
from donnan_membrana import donnan, kappa_donnan, sin_vanadio, solucion


class CeldaDonnanVieja(P.CeldaDonnan):
    """Versión con el error: usa c_H* de cell.bc (valor de la evaluación anterior)."""
    def update_kappa_io_m(self, lambda_w, Phi_io_membrane):
        P.Cell.update_kappa_io_m(self, lambda_w, Phi_io_membrane)
        comp = P.composicion_interfaz(self)
        c_s = solucion(comp["c_V4"], comp["c_V5"], comp["c_H"], comp["c_HSO4"])  # c_H* (atrasado)
        _, c_m = donnan(c_s, self.membrane.c_f, self.T)
        _, c_m0 = donnan(sin_vanadio(c_s), self.membrane.c_f, self.T)
        self.membrane.kappa_io = self.membrane.kappa_io * kappa_donnan(c_m, self.T) / kappa_donnan(c_m0, self.T)


def residuo_sin_memoria(clase, base="hidratada"):
    """Devuelve max|r(y0) antes − r(y0) después| habiendo evaluado entre medio en otro estado y1."""
    P.MODO_FACTOR, P.BASE_CF = "donnan", base
    configurar(T_C=32.0, NC=100, NM=60)
    cell, y0, yp0 = construir_celda(0.2, "galvanostatico", P.J, clase=clase)
    y1 = y0 * 1.01                                        # otro estado: todo 1 % distinto (incl. c_H*)
    r_a = cell.dae_residual_full_cell(0.0, y0, yp0)
    cell.dae_residual_full_cell(0.0, y1, yp0)
    r_b = cell.dae_residual_full_cell(0.0, y0, yp0)
    return float(np.max(np.abs(r_a - r_b)))


def test_residuo_no_depende_de_la_evaluacion_anterior():
    for base in ("hidratada", "poro"):
        d = residuo_sin_memoria(P.CeldaDonnan, base)
        assert d == 0.0, (base, d)
    return d


def test_version_vieja_si_tenia_memoria():
    d = residuo_sin_memoria(CeldaDonnanVieja)
    assert d > 0.0, d
    return d


if __name__ == "__main__":
    print(f"Arreglo (nodo del cátodo): diferencia del residuo en y0 = {test_residuo_no_depende_de_la_evaluacion_anterior():.1e}  OK")
    print(f"Versión vieja (c_H* atrasado): diferencia del residuo en y0 = {test_version_vieja_si_tenia_memoria():.1e}  (≠ 0: el error)")
