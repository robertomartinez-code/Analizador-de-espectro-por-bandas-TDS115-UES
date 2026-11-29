"""Genera audios WAV de ejemplo (mono, 48 kHz, 16 bits) para probar
`medicion.py` y `animacion.py` sin tener grabaciones propias.

    python generar_demo.py
"""
import os

import numpy as np
from scipy.io import wavfile

import bandas as bd
import simulacion as sim

DIR = os.path.join(os.path.dirname(os.path.abspath(__file__)), "audio")


def guardar(nombre, x):
    wavfile.write(os.path.join(DIR, nombre), bd.FS,
                  (x * 32768).clip(-32768, 32767).astype(np.int16))
    print("Creado audio/" + nombre)


def main():
    os.makedirs(DIR, exist_ok=True)
    rng = np.random.default_rng(7)
    t = np.arange(30 * bd.FS) / bd.FS
    # "zumbido de equipo": 120 Hz + armónicos + ruido
    x = sum(a * np.sin(2 * np.pi * 120 * k * t) for k, a in
            enumerate((0.06, 0.04, 0.025, 0.015), start=1))
    x += sim.ruido("rosa", dur=30, rms=0.05)      # ruido de fondo
    guardar("demo_equipo.wav", bd.cuantizar(x))
    guardar("demo_silencio.wav",
            bd.cuantizar(0.0008 * rng.standard_normal(10 * bd.FS)))
    guardar("demo_tono_1k.wav",
            bd.cuantizar(0.8 * np.sin(2 * np.pi * 1000 * t[:10 * bd.FS])))


if __name__ == "__main__":
    main()
