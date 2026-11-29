"""Referencias independientes para la Medición 1 (Sección 2.4):

* banco de ocho filtros Butterworth pasabanda de orden 4 (octavo orden por
  banda) en secciones de segundo orden (SOS)  -> método independiente.
* scipy.signal.welch integrado en las mismas bandas -> verifica la
  implementación (mismo principio que la FFT por bloques).
"""
from __future__ import annotations

import numpy as np
from scipy import signal

from bandas import FS, N, TRASLAPE, a_dbfs, bandas_octava, indices_banda


def niveles_butterworth(x: np.ndarray, fs: float = FS, orden: int = 4,
                        descartar: float = 0.5) -> np.ndarray:
    """Nivel por banda [dBFS] con un banco Butterworth.

    `descartar`: segundos iniciales que se ignoran (transitorio del filtro).
    """
    _, fl, fu = bandas_octava()
    niveles = []
    for lo, hi in zip(fl, fu):
        sos = signal.butter(orden, [lo, hi], btype="bandpass", fs=fs,
                            output="sos")
        y = signal.sosfilt(sos, x)[int(descartar * fs):]
        niveles.append(np.mean(y ** 2))
    return a_dbfs(np.array(niveles))


def niveles_welch(x: np.ndarray, fs: float = FS, n: int = N,
                  traslape: float = TRASLAPE) -> np.ndarray:
    """Nivel por banda [dBFS] integrando la densidad espectral de Welch."""
    f, psd = signal.welch(x, fs=fs, window="hann", nperseg=n,
                          noverlap=int(n * traslape), detrend=False,
                          scaling="density")
    df = fs / n
    return a_dbfs(np.array([psd[k].sum() * df for k in indices_banda(fs, n)]))
