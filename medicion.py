"""Procedimiento de las dos mediciones con audio real (Sección 2.4).

Medición 1: niveles por banda (FFT por bloques) frente a un banco Butterworth
            y a Welch. Se acepta |ΔL| < 1,5 dB en las bandas cuyo nivel supera
            en >= 10 dB el piso de ruido (medido con un audio de silencio).
Medición 2: frecuencia del pico dominante frente a Audacity / app del celular
            (error aceptado: ±1 componente = ±11,7 Hz).

Ejemplo:
    python medicion.py audio/equipo.wav --silencio audio/silencio.wav \\
                       --pico-ref 120.0 --nombre equipo
"""
from __future__ import annotations

import argparse
import csv
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

import bandas as bd
from referencias import niveles_butterworth, niveles_welch

DIR = os.path.dirname(os.path.abspath(__file__))
UMBRAL_DB = 1.5        # |ΔL| máximo aceptado
MARGEN_RUIDO_DB = 10.0 # la banda debe superar el piso de ruido en >= 10 dB


def medicion1(x, fs, piso=None):
    L_fft = bd.niveles_bandas(x, fs)
    L_but = niveles_butterworth(x, fs)
    L_wel = niveles_welch(x, fs)
    valida = (np.ones(8, bool) if piso is None
              else L_fft >= piso + MARGEN_RUIDO_DB)
    return dict(fft=L_fft, butter=L_but, welch=L_wel, piso=piso,
                dif_butter=L_fft - L_but, dif_welch=L_fft - L_wel,
                valida=valida)


def medicion2(x, fs, pico_ref=None):
    f_comp, f_int = bd.pico_dominante(x, fs)
    df = bd.resolucion(fs)
    out = dict(f_componente=f_comp, f_interpolada=f_int, df=df)
    if pico_ref is not None:
        out["error_hz"] = f_comp - pico_ref
        out["error_comp"] = (f_comp - pico_ref) / df
        out["ok"] = abs(f_comp - pico_ref) <= df
    return out


def graficar(m1, nombre, ruta):
    x = np.arange(8)
    fig, ax = plt.subplots(figsize=(7.5, 4))
    ax.bar(x - .27, m1["fft"], .27, label="FFT por bloques", color="#1f5fa8")
    ax.bar(x, m1["welch"], .27, label="Welch", color="#e08a1e")
    ax.bar(x + .27, m1["butter"], .27, label="Butterworth", color="#2e8b57")
    if m1["piso"] is not None:
        ax.plot(x, m1["piso"], "k--", marker="o", ms=3, label="Piso de ruido")
    ax.set_xticks(x, bd.FC_NOMINALES)
    ax.set(xlabel="Banda [Hz]", ylabel="Nivel [dBFS]",
           title=f"Niveles por banda - {nombre}")
    ax.grid(alpha=.3, axis="y")
    ax.legend(fontsize=8)
    fig.tight_layout()
    fig.savefig(ruta, dpi=200)
    plt.close(fig)


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawTextHelpFormatter)
    ap.add_argument("audio", help="WAV de la grabación (mono o estéreo; el estéreo se promedia a mono)")
    ap.add_argument("--silencio", help="WAV con ~10 s de silencio del lugar")
    ap.add_argument("--pico-ref", type=float,
                    help="frecuencia del pico medida con Audacity/celular [Hz]")
    ap.add_argument("--nombre", help="nombre para archivos de salida")
    a = ap.parse_args()

    nombre = a.nombre or os.path.splitext(os.path.basename(a.audio))[0]
    x, fs = bd.leer_wav(a.audio)
    piso = None
    if a.silencio:
        xs, fss = bd.leer_wav(a.silencio)
        piso = bd.niveles_bandas(xs, fss)
    print(f"{a.audio}: {len(x)/fs:.1f} s, fs = {fs} Hz, "
          f"pico = {20*np.log10(np.abs(x).max()+1e-12):.1f} dBFS")

    m1 = medicion1(x, fs, piso)
    print("\nMedición 1 - niveles por banda [dBFS]")
    print(" banda   FFT   Welch  Butter  ΔL(But)  Piso  válida  cumple")
    filas = []
    for i in range(8):
        cumple = abs(m1["dif_butter"][i]) < UMBRAL_DB
        p = "  --  " if piso is None else f"{piso[i]:6.1f}"
        print(f" {bd.FC_NOMINALES[i]:>5} {m1['fft'][i]:6.1f} {m1['welch'][i]:6.1f}"
              f" {m1['butter'][i]:6.1f}  {m1['dif_butter'][i]:+6.2f}  {p}"
              f"   {'sí' if m1['valida'][i] else 'no':>3}    "
              f"{'sí' if cumple else 'no' if m1['valida'][i] else '-'}")
        filas.append([bd.FC_NOMINALES[i], f"{m1['fft'][i]:.3f}",
                      f"{m1['welch'][i]:.3f}", f"{m1['butter'][i]:.3f}",
                      f"{m1['dif_butter'][i]:.3f}",
                      "" if piso is None else f"{piso[i]:.3f}",
                      int(m1["valida"][i])])
    v = m1["valida"]
    if v.any():
        mx = np.abs(m1["dif_butter"][v]).max()
        print(f"\n  Máx |ΔL| en bandas válidas = {mx:.2f} dB -> "
              f"{'CUMPLE' if mx < UMBRAL_DB else 'NO CUMPLE'} (< {UMBRAL_DB} dB)")
    else:
        print("\n  Ninguna banda supera el piso de ruido en 10 dB.")

    m2 = medicion2(x, fs, a.pico_ref)
    print("\nMedición 2 - pico dominante")
    print(f"  Componente de mayor nivel: {m2['f_componente']:.2f} Hz")
    print(f"  Con interpolación parabólica: {m2['f_interpolada']:.2f} Hz")
    if "ok" in m2:
        print(f"  Referencia: {a.pico_ref:.2f} Hz -> error "
              f"{m2['error_hz']:+.2f} Hz ({m2['error_comp']:+.2f} componentes) "
              f"-> {'CUMPLE' if m2['ok'] else 'NO CUMPLE'} (±{m2['df']:.1f} Hz)")

    os.makedirs(os.path.join(DIR, "tablas"), exist_ok=True)
    os.makedirs(os.path.join(DIR, "figuras"), exist_ok=True)
    with open(os.path.join(DIR, "tablas", f"medicion_{nombre}.csv"), "w",
              newline="", encoding="utf-8") as fh:
        w = csv.writer(fh)
        w.writerow(["banda_hz", "fft_dBFS", "welch_dBFS", "butterworth_dBFS",
                    "dif_butter_dB", "piso_dBFS", "valida"])
        w.writerows(filas)
    graficar(m1, nombre, os.path.join(DIR, "figuras", f"medicion_{nombre}.png"))
    print(f"\nGuardado: tablas/medicion_{nombre}.csv, figuras/medicion_{nombre}.png")


if __name__ == "__main__":
    main()
