"""Núcleo del analizador de espectro por bandas de octava (FFT por bloques).

Implementa lo descrito en la Sección 2.2 del artículo (Fase 2, TDS115):
    audio mono en [-1, 1] -> bloques de N muestras con traslape del 50 %
    -> ventana -> FFT real -> suma de |Xw[k]|^2 por banda (ec. 5)
    -> nivel en dBFS (ec. 6).

Convención: una senoidal de escala completa da -3,01 dBFS.
Los niveles son relativos a la escala completa, no son dB SPL calibrados.
"""
from __future__ import annotations

import numpy as np
from scipy.io import wavfile
from scipy.signal import resample_poly
from scipy.signal.windows import hann

# ----------------------------------------------------------------------------
# Parámetros de diseño (Sección 2.1)
# ----------------------------------------------------------------------------
FS = 48_000            # frecuencia de muestreo [Hz]
N = 4096               # tamaño de bloque (85,3 ms; Δf = 11,72 Hz)
TRASLAPE = 0.5         # 50 %
N_BANDAS = 8
FC_BASE = 62.5         # primera banda en el esquema de base 2 (nominal: 63 Hz)
FC_NOMINALES = (63, 125, 250, 500, 1000, 2000, 4000, 8000)
EPS = 1e-20            # evita log10(0)


# ----------------------------------------------------------------------------
# Bandas de octava (ec. 4)
# ----------------------------------------------------------------------------
def bandas_octava(n_bandas: int = N_BANDAS, fc_base: float = FC_BASE):
    """Devuelve (fc, fl, fu): centros y límites [fl, fu) de cada banda.

    fl = fc / sqrt(2),  fu = fc * sqrt(2)  (base 2).
    """
    fc = fc_base * 2.0 ** np.arange(n_bandas)
    return fc, fc / np.sqrt(2.0), fc * np.sqrt(2.0)


def resolucion(fs: float = FS, n: int = N) -> float:
    """Resolución en frecuencia Δf = fs / N (ec. 2)."""
    return fs / n


def indices_banda(fs: float = FS, n: int = N):
    """Lista con los índices k de la FFT de cada banda: fl <= f_k < fu."""
    f = np.fft.rfftfreq(n, d=1.0 / fs)
    _, fl, fu = bandas_octava()
    return [np.flatnonzero((f >= lo) & (f < hi)) for lo, hi in zip(fl, fu)]


def tabla_bandas(fs: float = FS, n: int = N):
    """Filas de la Tabla 3 del artículo."""
    fc, fl, fu = bandas_octava()
    idx = indices_banda(fs, n)
    return [
        dict(banda=i + 1, fc_nominal=FC_NOMINALES[i], fc_exacta=fc[i],
             fl=fl[i], fu=fu[i], componentes=len(idx[i]))
        for i in range(N_BANDAS)
    ]


# ----------------------------------------------------------------------------
# Ventanas (ec. 3)
# ----------------------------------------------------------------------------
def ventana(nombre: str, n: int = N) -> np.ndarray:
    """'rectangular' o 'hann' (periódica, para que los bloques con traslape
    del 50 % sumen 1)."""
    nombre = nombre.lower()
    if nombre in ("rectangular", "rect", "boxcar"):
        return np.ones(n)
    if nombre == "hann":
        return hann(n, sym=False)
    raise ValueError(f"Ventana desconocida: {nombre!r}")


# ----------------------------------------------------------------------------
# Entrada de audio
# ----------------------------------------------------------------------------
def cuantizar(x: np.ndarray, bits: int = 16) -> np.ndarray:
    """Cuantización uniforme a `bits` bits en [-1, 1)."""
    q = 2.0 ** (bits - 1)
    return np.clip(np.round(x * q), -q, q - 1) / q


def leer_wav(ruta: str, fs_objetivo: int | None = FS):
    """Lee un WAV, lo pasa a mono en [-1, 1] y (si hace falta) lo remuestrea.

    Devuelve (x, fs).
    """
    fs, datos = wavfile.read(ruta)
    if datos.dtype == np.int16:
        x = datos / 32768.0
    elif datos.dtype == np.int32:
        x = datos / 2147483648.0
    elif datos.dtype == np.uint8:
        x = (datos.astype(float) - 128.0) / 128.0
    else:                                  # float32 / float64
        x = datos.astype(float)
    if x.ndim == 2:                        # estéreo -> mono
        x = x.mean(axis=1)
    if fs_objetivo and fs != fs_objetivo:
        from math import gcd
        g = gcd(int(fs), int(fs_objetivo))
        x = resample_poly(x, fs_objetivo // g, int(fs) // g)
        fs = fs_objetivo
    return x, fs


# ----------------------------------------------------------------------------
# FFT por bloques
# ----------------------------------------------------------------------------
def bloques(x: np.ndarray, n: int = N, traslape: float = TRASLAPE) -> np.ndarray:
    """Matriz (n_bloques, n) con los bloques de la señal."""
    salto = int(round(n * (1.0 - traslape)))
    if len(x) < n:                         # señal corta: se completa con ceros
        x = np.pad(x, (0, n - len(x)))
    n_blq = 1 + (len(x) - n) // salto
    idx = np.arange(n)[None, :] + salto * np.arange(n_blq)[:, None]
    return x[idx]


def espectro_potencia(blq: np.ndarray, w: np.ndarray) -> np.ndarray:
    """Potencia media cuadrática por componente, P[k] = 2|Xw[k]|^2 / (N·Σw²).

    (Para señales reales se usa solo 0..fs/2, de ahí el factor 2.)
    La suma de P[k] sobre una banda es la ec. (5).
    """
    n = blq.shape[-1]
    X = np.fft.rfft(blq * w, axis=-1)
    return 2.0 * np.abs(X) ** 2 / (n * np.sum(w ** 2))


def potencia_bandas(x: np.ndarray, fs: float = FS, n: int = N,
                    ventana_: str = "hann", traslape: float = TRASLAPE):
    """Potencia por banda y por bloque, matriz (n_bloques, 8)  [FS²]."""
    w = ventana(ventana_, n)
    P = espectro_potencia(bloques(x, n, traslape), w)
    idx = indices_banda(fs, n)
    return np.stack([P[:, k].sum(axis=1) for k in idx], axis=1)


def a_dbfs(p) -> np.ndarray:
    """Ec. (6): L = 10·log10(P)."""
    return 10.0 * np.log10(np.maximum(p, EPS))


def niveles_bandas(x: np.ndarray, fs: float = FS, n: int = N,
                   ventana_: str = "hann", traslape: float = TRASLAPE):
    """Nivel por banda [dBFS], de todo el audio (potencia media de los bloques)."""
    return a_dbfs(potencia_bandas(x, fs, n, ventana_, traslape).mean(axis=0))


def niveles_por_bloque(x: np.ndarray, fs: float = FS, n: int = N,
                       ventana_: str = "hann", traslape: float = TRASLAPE):
    """Niveles por banda de cada bloque, matriz (n_bloques, 8) [dBFS]."""
    return a_dbfs(potencia_bandas(x, fs, n, ventana_, traslape))


def espectro_promedio(x: np.ndarray, fs: float = FS, n: int = N,
                      ventana_: str = "hann", traslape: float = TRASLAPE):
    """(frecuencias, potencia media por componente) del audio completo."""
    w = ventana(ventana_, n)
    P = espectro_potencia(bloques(x, n, traslape), w).mean(axis=0)
    return np.fft.rfftfreq(n, d=1.0 / fs), P


# ----------------------------------------------------------------------------
# Pico dominante (Medición 2)
# ----------------------------------------------------------------------------
def pico_dominante(x: np.ndarray, fs: float = FS, n: int = N,
                   ventana_: str = "hann", fmin: float = 20.0):
    """Frecuencia del pico más intenso.

    Devuelve (f_componente, f_interpolada): la del componente de mayor
    nivel y la refinada con interpolación parabólica sobre el nivel en dB
    de los tres componentes vecinos al pico.
    """
    f, P = espectro_promedio(x, fs, n, ventana_)
    P = P.copy()
    P[f < fmin] = 0.0
    k = int(np.argmax(P))
    f_comp = f[k]
    if 0 < k < len(P) - 1:
        a, b, c = a_dbfs(P[k - 1:k + 2])
        den = a - 2 * b + c
        delta = 0.5 * (a - c) / den if den != 0 else 0.0
        return f_comp, f[k] + delta * (fs / n)
    return f_comp, f_comp
