"""Pruebas de la Fase 3: grabaciones reales (estéreo) y las dos mediciones."""
import os
import sys

import numpy as np
import pytest
from scipy.io import wavfile

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

import bandas as bd  # noqa: E402
import fase3 as f3  # noqa: E402
from referencias import niveles_butterworth  # noqa: E402


@pytest.fixture(scope="module")
def grabaciones():
    return {g["nombre"]: g for g in f3.cargar_grabaciones(f3.cargar_config())}


def test_config_apunta_a_audios_existentes():
    for c in f3.cargar_config():
        for ruta in [c["archivo"], *c["silencio"]]:
            assert os.path.exists(os.path.join(f3.DIR, ruta)), ruta


def test_estereo_se_pasa_a_mono_y_48k(tmp_path):
    t = np.arange(48000) / 48000
    s = (0.5 * np.sin(2 * np.pi * 1000 * t) * 32767).astype(np.int16)
    ruta = tmp_path / "estereo.wav"
    wavfile.write(ruta, 48000, np.stack([s, s], axis=1))
    x, fs = bd.leer_wav(str(ruta))
    assert x.ndim == 1 and fs == 48000
    assert np.abs(x).max() == pytest.approx(0.5, abs=1e-3)


def test_remuestreo_de_44k1_a_48k(tmp_path):
    t = np.arange(44100) / 44100
    s = (0.5 * np.sin(2 * np.pi * 1000 * t) * 32767).astype(np.int16)
    ruta = tmp_path / "44k.wav"
    wavfile.write(ruta, 44100, s)
    x, fs = bd.leer_wav(str(ruta))
    assert fs == 48000 and len(x) == 48000
    f_comp, _ = bd.pico_dominante(x, fs)
    assert abs(f_comp - 1000) <= bd.resolucion()


def test_audios_sin_saturacion(grabaciones):
    for g in grabaciones.values():
        assert np.abs(g["x"]).max() < 0.99, g["nombre"]


def test_medicion1_tono_cumple(grabaciones):
    g = grabaciones["S3_1khz"]
    m = f3.medir1(g)
    assert m["valida"][4]                      # la banda de 1 kHz supera el piso
    assert abs(m["dif_butter"][4]) < f3.UMBRAL_DB
    assert m["fallan"] == []


def test_medicion1_musica_cumple(grabaciones):
    m = f3.medir1(grabaciones["S5_musica"])
    assert m["valida"].sum() >= 4
    assert m["max_dif"] < f3.UMBRAL_DB


def test_welch_coincide_con_fft_en_audio_real(grabaciones):
    for g in grabaciones.values():
        m = f3.medir1(g)
        assert np.abs(m["fft"] - m["welch"]).max() < 1e-6


def test_hann_reduce_fuga_en_audio_real(grabaciones):
    """Con el tono de 1 kHz, la rectangular suma energía a las bandas lejanas
    (4 y 8 kHz) y Hann coincide con el banco de filtros."""
    m = f3.medir1(grabaciones["S3_1khz"])
    for i in (6, 7):                           # 4000 y 8000 Hz
        assert abs(m["dif_butter"][i]) < f3.UMBRAL_DB
        assert m["dif_rect_butter"][i] > 3 * f3.UMBRAL_DB


def test_orden_del_butterworth_acerca_la_referencia(grabaciones):
    """La diferencia en la banda de 8 kHz del tráfico viene de las faldas
    del filtro de referencia: baja al subir el orden."""
    g = grabaciones["S5_trafico"]
    L = bd.niveles_bandas(g["x"], g["fs"])
    dif = [abs(L[7] - niveles_butterworth(g["x"], g["fs"], orden=o)[7])
           for o in (4, 8, 12)]
    assert dif[0] > dif[1] > dif[2]
    assert dif[2] < f3.UMBRAL_DB


def test_medicion2_tono_1khz(grabaciones):
    r = f3.medir2(grabaciones["S3_1khz"])
    assert r["estado"] == "CUMPLE"
    assert abs(r["error_hz"]) <= bd.resolucion()
    assert abs(r["f_interpolada"] - 1000) < 1.0
    assert r["f_fina"] == pytest.approx(1000, abs=0.5)
    assert r["prominencia_db"] > 20


def test_medicion2_estados(grabaciones):
    g = dict(grabaciones["S4_zumbido"])
    assert f3.medir2(dict(g, audacity_hz=None))["estado"].startswith("PENDIENTE")
    r = f3.medir2(dict(g, audacity_hz=140.6))
    assert r["estado"] == "CUMPLE" and r["ok"] is True
    assert f3.medir2(dict(g, audacity_hz=300.0))["estado"] == "NO CUMPLE"
    banda_ancha = dict(grabaciones["S5_musica"], mide_pico=False)
    assert f3.medir2(banda_ancha)["estado"].startswith("NO APLICA")


def test_piso_de_ruido_toma_el_mas_alto(grabaciones):
    g = grabaciones["S5_musica"]
    pisos = [bd.niveles_bandas(x, fs) for x, fs in g["silencios"]]
    assert g["piso"] == pytest.approx(np.max(pisos, axis=0))
