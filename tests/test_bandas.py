import os
import sys

import numpy as np
import pytest

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

import bandas as bd  # noqa: E402
import simulacion as sim  # noqa: E402
from referencias import niveles_welch  # noqa: E402


def test_tabla3_componentes():
    assert [r["componentes"] for r in bd.tabla_bandas()] == \
        [4, 8, 15, 30, 60, 121, 241, 483]


def test_limites_banda_250():
    r = bd.tabla_bandas()[2]
    assert r["fl"] == pytest.approx(176.78, abs=0.01)
    assert r["fu"] == pytest.approx(353.55, abs=0.01)
    k = bd.indices_banda()[2]
    assert (k[0], k[-1]) == (16, 30)


def test_senoidal_escala_completa_da_menos_3_01_dbfs():
    t = np.arange(48000) / bd.FS
    f = 1000.0                       # centro de la banda 5
    x = np.sin(2 * np.pi * f * t)
    L = bd.niveles_bandas(x, ventana_="rectangular")
    assert L.max() == pytest.approx(-3.01, abs=0.15)


def test_ejemplo_a_mano_N8():
    """Sección 1.4: N = 8, x[n] = cos(pi n / 4)."""
    n = np.arange(8)
    x = np.cos(np.pi * n / 4)
    # ventana rectangular: |X[1]| = 4, potencia 0,5 FS² (-3,01 dBFS)
    X = np.abs(np.fft.rfft(x))
    assert X[1] == pytest.approx(4) and X[[0, 2, 3, 4]] == pytest.approx(0, abs=1e-12)
    P = bd.espectro_potencia(x, bd.ventana("rectangular", 8))
    assert P[1] == pytest.approx(0.5)
    assert bd.a_dbfs(P[1]) == pytest.approx(-3.01, abs=0.01)
    # Hann: |Y| = 2, 2, 1 y Parseval (14 = 8 * 1,75)
    w = bd.ventana("hann", 8)
    Y = np.abs(np.fft.fft(x * w))
    assert Y[:3] == pytest.approx([2, 2, 1])
    assert np.sum(Y ** 2) == pytest.approx(8 * 1.75)
    assert 20 * np.log10(1 / 2) == pytest.approx(-6.02, abs=0.01)


def test_hann_periodica_suma_1_con_50_por_ciento():
    w = bd.ventana("hann")
    h = bd.N // 2
    assert (w[:h] + w[h:]) == pytest.approx(np.ones(h))


def test_40_tonos_en_su_banda():
    filas = sim.prueba_tonos()
    assert len(filas) == 40
    for v in sim.VENTANAS:
        ok = sum(f[f"banda_detectada_{v}"] == f["banda_real"] for f in filas)
        assert ok / 40 >= 0.95


def test_hann_reduce_fuga_mas_de_15_db():
    lob = {v: sim.primer_lobulo_lateral(v)[0] for v in sim.VENTANAS}
    assert lob["rectangular"] == pytest.approx(-13.3, abs=0.1)
    assert lob["hann"] == pytest.approx(-31.5, abs=0.1)
    assert lob["rectangular"] - lob["hann"] >= 15


def test_welch_coincide_con_fft_por_bloques():
    x = sim.ruido("rosa", dur=5)
    assert np.abs(bd.niveles_bandas(x) - niveles_welch(x)).max() < 1e-9


def test_pico_dominante_1khz():
    x = sim.tono(1000.0, dur=3)
    f_comp, f_int = bd.pico_dominante(x)
    assert abs(f_comp - 1000) <= bd.resolucion()          # ±1 componente
    assert abs(f_int - 1000) < 1.0                        # interpolación
