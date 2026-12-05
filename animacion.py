"""Gráfica de barras animada (nivel esperado, ref. [13] matplotlib).

Muestra las ocho bandas de octava subiendo y bajando al ritmo del audio
(un cuadro por bloque; con N = 4096 y 50 % de traslape son ~23 cuadros/s).

    python animacion.py audio/ambiente.wav              # ventana interactiva
    python animacion.py audio/ambiente.wav --guardar figuras/animacion.gif
    python animacion.py --demo --guardar figuras/animacion_demo.gif
    python animacion.py audio/S5_musica.wav --inicio 5 --duracion 10 --cada 2 \\
                        --guardar figuras/animacion_musica.gif
"""
from __future__ import annotations

import argparse

import matplotlib
import numpy as np

import bandas as bd


def audio_demo(dur=8.0, fs=bd.FS):
    """Barrido de tono + ruido, para probar sin grabación."""
    t = np.arange(int(dur * fs)) / fs
    f = 60 * (8000 / 60) ** (t / dur)                # barrido exponencial
    x = 0.4 * np.sin(2 * np.pi * np.cumsum(f) / fs)
    x += 0.02 * np.random.default_rng(1).standard_normal(len(t))
    return bd.cuantizar(x), fs


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawTextHelpFormatter)
    ap.add_argument("audio", nargs="?", help="WAV de entrada")
    ap.add_argument("--demo", action="store_true", help="usa un barrido sintético")
    ap.add_argument("--ventana", default="hann", choices=["hann", "rectangular"])
    ap.add_argument("--guardar", help="archivo .gif o .mp4 de salida")
    ap.add_argument("--inicio", type=float, default=0.0,
                    help="segundo donde empieza la animación (por defecto 0)")
    ap.add_argument("--duracion", type=float,
                    help="segundos a animar (por defecto, hasta el final)")
    ap.add_argument("--cada", type=int, default=1,
                    help="usa 1 de cada K bloques (GIF más ligero; por defecto 1)")
    a = ap.parse_args()
    if not a.audio and not a.demo:
        ap.error("indique un WAV o use --demo")
    if a.guardar:
        matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.animation import FuncAnimation

    x, fs = audio_demo() if a.demo else bd.leer_wav(a.audio)
    i0 = int(a.inicio * fs)
    i1 = len(x) if a.duracion is None else i0 + int(a.duracion * fs)
    x = x[i0:i1]
    L = bd.niveles_por_bloque(x, fs, ventana_=a.ventana)[::max(a.cada, 1)]
    salto = (bd.N // 2) * max(a.cada, 1)
    dt_ms = 1000 * salto / fs

    fig, ax = plt.subplots(figsize=(7, 4))
    barras = ax.bar(range(8), L[0], color="#1f5fa8")
    ax.set_xticks(range(8), bd.FC_NOMINALES)
    ax.set(ylim=(-100, 0), xlabel="Banda de octava [Hz]", ylabel="Nivel [dBFS]")
    ax.grid(alpha=.3, axis="y")
    titulo = ax.set_title("t = 0.00 s")

    def actualizar(i):
        for b, h in zip(barras, L[i]):
            b.set_height(max(h, -100) + 100)                  # desde el piso
            b.set_y(-100)
        titulo.set_text(f"Ventana {a.ventana} - t = {a.inicio + i*salto/fs:.2f} s")
        return (*barras, titulo)

    ani = FuncAnimation(fig, actualizar, frames=len(L), interval=dt_ms,
                        blit=False)
    if a.guardar:
        writer = "pillow" if a.guardar.lower().endswith(".gif") else "ffmpeg"
        ani.save(a.guardar, writer=writer, fps=round(1000 / dt_ms), dpi=90)
        print("Guardado:", a.guardar)
    else:
        plt.show()


if __name__ == "__main__":
    main()
