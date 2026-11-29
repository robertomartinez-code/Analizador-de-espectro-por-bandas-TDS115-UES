"""Simulación y verificación del diseño (Sección 2.3 del artículo).

Un solo comando:

    python simulacion.py

Genera en `tablas/` y `figuras/` los resultados y las figuras 1 a 4,
y escribe un resumen en consola contrastado con las metas del artículo.
"""
from __future__ import annotations

import csv
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

import bandas as bd
from referencias import niveles_butterworth, niveles_welch

DIR = os.path.dirname(os.path.abspath(__file__))
FIG = os.path.join(DIR, "figuras")
TAB = os.path.join(DIR, "tablas")
SEMILLA = 2026
FS, N = bd.FS, bd.N
VENTANAS = ("rectangular", "hann")
ETIQ = {"rectangular": "Rectangular", "hann": "Hann"}
COL = {"rectangular": "#c0392b", "hann": "#1f5fa8"}


# ----------------------------------------------------------------------------
# Generación de señales
# ----------------------------------------------------------------------------
def tono(f: float, dur: float = 1.0, amp: float = 0.5, fs: float = FS):
    t = np.arange(int(dur * fs)) / fs
    return bd.cuantizar(amp * np.sin(2 * np.pi * f * t))


def tonos_de_prueba():
    """40 tonos: 5 por banda a 0,1; 0,3; 0,5; 0,7 y 0,9 de octava sobre fl."""
    _, fl, _ = bd.bandas_octava()
    out = []
    for b in range(bd.N_BANDAS):
        for p in (0.1, 0.3, 0.5, 0.7, 0.9):
            out.append((b, fl[b] * 2.0 ** p))
    return out


def ruido(tipo: str, dur: float = 30.0, rms: float = 0.1, fs: float = FS,
          semilla: int = SEMILLA):
    """Ruido blanco o rosa, de `dur` s, cuantificado a 16 bits."""
    rng = np.random.default_rng(semilla)
    n = int(dur * fs)
    x = rng.standard_normal(n)
    if tipo == "rosa":
        X = np.fft.rfft(x)
        f = np.fft.rfftfreq(n, 1 / fs)
        f[0] = f[1]
        x = np.fft.irfft(X / np.sqrt(f), n)
    x *= rms / np.sqrt(np.mean(x ** 2))
    return bd.cuantizar(x)


# ----------------------------------------------------------------------------
# Prueba 1: 40 tonos
# ----------------------------------------------------------------------------
def prueba_tonos():
    filas = []
    for b, f in tonos_de_prueba():
        fila = dict(banda_real=b + 1, f_hz=f)
        x = tono(f)
        for v in VENTANAS:
            P = bd.potencia_bandas(x, ventana_=v).mean(axis=0)
            L = bd.a_dbfs(P)
            fila[f"banda_detectada_{v}"] = int(np.argmax(L)) + 1
            fila[f"energia_banda_correcta_{v}"] = P[b] / P.sum()
            fila[f"niveles_{v}"] = L
            # fuga a bandas no adyacentes (>= 2 posiciones), relativa a la banda
            lejos = [i for i in range(bd.N_BANDAS) if abs(i - b) >= 2]
            fila[f"fuga_no_adyacente_{v}"] = (L[lejos] - L[b]).max()
        filas.append(fila)
    return filas


# ----------------------------------------------------------------------------
# Prueba 2: lóbulos laterales
# ----------------------------------------------------------------------------
def respuesta_ventana(nombre: str, n: int = N, zp: int = 64):
    """(frecuencia en componentes, |W| en dB normalizado al pico)."""
    w = bd.ventana(nombre, n)
    W = np.abs(np.fft.rfft(w, n * zp))
    f = np.arange(len(W)) / zp
    return f, 20 * np.log10(np.maximum(W / W.max(), 1e-12))


def primer_lobulo_lateral(nombre: str):
    """Nivel del primer lóbulo lateral [dB] y su posición (componentes)."""
    f, L = respuesta_ventana(nombre)
    # primer mínimo local (primer cero) -> el lóbulo lateral viene después
    d = np.diff(L)
    i0 = int(np.argmax((d[:-1] < 0) & (d[1:] > 0)))
    zona = slice(i0, i0 + 6 * 64)
    j = i0 + int(np.argmax(L[zona]))
    return L[j], f[j]


# ----------------------------------------------------------------------------
# Prueba 3: referencias con ruido
# ----------------------------------------------------------------------------
def prueba_ruido():
    res = {}
    for tipo in ("rosa", "blanco"):
        x = ruido(tipo)
        L_fft = bd.niveles_bandas(x)
        L_but = niveles_butterworth(x)
        L_wel = niveles_welch(x)
        res[tipo] = dict(fft=L_fft, butter=L_but, welch=L_wel)
    return res


# ----------------------------------------------------------------------------
# Figuras
# ----------------------------------------------------------------------------
def fig1():
    fig, ax = plt.subplots(1, 2, figsize=(10, 3.8))
    n = np.arange(N)
    for v in VENTANAS:
        ax[0].plot(n, bd.ventana(v), color=COL[v], label=ETIQ[v])
        f, L = respuesta_ventana(v)
        ax[1].plot(f, L, color=COL[v], label=ETIQ[v], lw=1)
        lob, pos = primer_lobulo_lateral(v)
        ax[1].annotate(f"{lob:.1f} dB", (pos, lob), xytext=(pos + 6, lob + 12),
                       color=COL[v], arrowprops=dict(arrowstyle="->",
                                                     color=COL[v]))
    ax[0].set(title="Ventanas (N = 4096)", xlabel="n", ylabel="w[n]")
    ax[1].set(title="Respuesta en frecuencia", xlabel="Frecuencia [componentes]",
              ylabel="Magnitud [dB]", xlim=(0, 20), ylim=(-80, 3))
    for a in ax:
        a.grid(alpha=.3)
        a.legend()
    fig.tight_layout()
    fig.savefig(os.path.join(FIG, "fig1_ventanas.png"), dpi=200)
    plt.close(fig)


def fig2():
    pasos = ["Audio\nmono\n[-1, 1]", "Bloques\nN = 4096\n50 % traslape",
             "Ventana\n(Hann /\nrectangular)", "FFT real\n(numpy.rfft)",
             "Σ|Xw|² por\nbanda\n(ec. 5)", "Nivel\ndBFS\n(ec. 6)"]
    fig, ax = plt.subplots(figsize=(10, 2.2))
    ax.axis("off")
    ancho, sep = 1.3, 0.35
    for i, t in enumerate(pasos):
        x0 = i * (ancho + sep)
        ax.add_patch(plt.Rectangle((x0, 0), ancho, 1, fc="#e8f0fa",
                                   ec="#1f5fa8", lw=1.5))
        ax.text(x0 + ancho / 2, .5, t, ha="center", va="center", fontsize=9)
        if i < len(pasos) - 1:
            ax.annotate("", (x0 + ancho + sep, .5), (x0 + ancho, .5),
                        arrowprops=dict(arrowstyle="->", lw=1.5))
    ax.set_xlim(-.1, len(pasos) * (ancho + sep))
    ax.set_ylim(-.1, 1.1)
    fig.tight_layout()
    fig.savefig(os.path.join(FIG, "fig2_diagrama.png"), dpi=200)
    plt.close(fig)


def fig3(filas):
    M = np.array([f["niveles_hann"] - f["niveles_hann"].max() for f in filas])
    fig, ax = plt.subplots(figsize=(7, 4.6))
    im = ax.imshow(M.T, aspect="auto", cmap="viridis", vmin=-80, vmax=0,
                   origin="lower")
    for i, f in enumerate(filas):
        ax.add_patch(plt.Rectangle((i - .5, f["banda_real"] - 1.5), 1, 1,
                                   fill=False, ec="red", lw=1.2))
    ax.set_yticks(range(8), bd.FC_NOMINALES)
    ax.set_xticks([0, 4, 9, 14, 19, 24, 29, 34, 39],
                  [1, 5, 10, 15, 20, 25, 30, 35, 40])
    ax.set(xlabel="Tono de prueba (1 a 40)", ylabel="Banda [Hz]",
           title="Nivel relativo por banda (ventana de Hann)")
    fig.colorbar(im, label="dB respecto al máximo")
    fig.tight_layout()
    fig.savefig(os.path.join(FIG, "fig3_tonos.png"), dpi=200)
    plt.close(fig)


def fig4(res):
    fig, ax = plt.subplots(1, 2, figsize=(10, 3.8), sharey=False)
    x = np.arange(8)
    for a, tipo in zip(ax, ("rosa", "blanco")):
        r = res[tipo]
        a.bar(x - .27, r["fft"], .27, label="FFT por bloques", color="#1f5fa8")
        a.bar(x, r["welch"], .27, label="Welch", color="#e08a1e")
        a.bar(x + .27, r["butter"], .27, label="Butterworth", color="#2e8b57")
        a.set_xticks(x, bd.FC_NOMINALES)
        a.set(title=f"Ruido {tipo}", xlabel="Banda [Hz]", ylabel="Nivel [dBFS]")
        lo = min(r["fft"].min(), r["butter"].min())
        a.set_ylim(lo - 3, max(r["fft"].max(), r["butter"].max()) + 3)
        a.grid(alpha=.3, axis="y")
        a.legend(fontsize=8)
    fig.tight_layout()
    fig.savefig(os.path.join(FIG, "fig4_ruido.png"), dpi=200)
    plt.close(fig)


# ----------------------------------------------------------------------------
# Tablas CSV
# ----------------------------------------------------------------------------
def guardar_csv(ruta, filas, campos):
    with open(ruta, "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=campos)
        w.writeheader()
        for f in filas:
            w.writerow({k: (f"{f[k]:.4f}" if isinstance(f[k], float) else f[k])
                        for k in campos})


# ----------------------------------------------------------------------------
def main():
    os.makedirs(FIG, exist_ok=True)
    os.makedirs(TAB, exist_ok=True)

    print("=" * 66)
    print("Analizador de espectro por bandas de octava - simulación (Fase 2)")
    print("=" * 66)
    print(f"fs = {FS} Hz, N = {N} ({1000*N/FS:.1f} ms), "
          f"Δf = {bd.resolucion():.5f} Hz\n")

    # Tabla 3
    t3 = bd.tabla_bandas()
    guardar_csv(os.path.join(TAB, "tabla3_bandas.csv"), t3,
                ["banda", "fc_nominal", "fc_exacta", "fl", "fu", "componentes"])
    print("Tabla 3 - bandas y componentes")
    for r in t3:
        print(f"  {r['banda']}  {r['fc_nominal']:>5} Hz  "
              f"[{r['fl']:8.1f}, {r['fu']:8.1f})  {r['componentes']:>4}")

    # Prueba 1
    filas = prueba_tonos()
    print("\nPrueba 1 - asignación de 40 tonos a su banda (meta >= 95 %)")
    for v in VENTANAS:
        ok = sum(f[f"banda_detectada_{v}"] == f["banda_real"] for f in filas)
        emin = min(f[f"energia_banda_correcta_{v}"] for f in filas)
        print(f"  {ETIQ[v]:<12} {ok}/40 correctos ({100*ok/40:.0f} %)  "
              f"energía mínima en la banda correcta: {100*emin:.1f} %")
    campos = ["banda_real", "f_hz"] + [
        f"{k}_{v}" for v in VENTANAS
        for k in ("banda_detectada", "energia_banda_correcta",
                  "fuga_no_adyacente")]
    guardar_csv(os.path.join(TAB, "tonos_40.csv"), filas, campos)

    # Prueba 2
    print("\nPrueba 2 - fuga espectral (meta: reducción >= 15 dB)")
    lob = {v: primer_lobulo_lateral(v)[0] for v in VENTANAS}
    fuga = {v: np.array([f[f"fuga_no_adyacente_{v}"] for f in filas])
            for v in VENTANAS}
    for v in VENTANAS:
        print(f"  {ETIQ[v]:<12} 1.er lóbulo lateral {lob[v]:6.1f} dB   "
              f"fuga a bandas no adyacentes (peor caso) {fuga[v].max():6.1f} dB")
    print(f"  Reducción del lóbulo lateral: {lob['rectangular']-lob['hann']:.1f} dB")
    mejora = fuga["rectangular"] - fuga["hann"]
    print(f"  Mejora en fuga no adyacente: peor caso "
          f"{fuga['rectangular'].max()-fuga['hann'].max():.1f} dB, "
          f"promedio {mejora.mean():.1f} dB")

    # Prueba 3
    res = prueba_ruido()
    print("\nPrueba 3 - FFT por bloques vs referencias (ruido de 30 s)")
    with open(os.path.join(TAB, "ruido_niveles.csv"), "w", newline="",
              encoding="utf-8") as fh:
        w = csv.writer(fh)
        w.writerow(["ruido", "banda_hz", "fft_dBFS", "welch_dBFS",
                    "butterworth_dBFS", "dif_butter_dB", "dif_welch_dB"])
        for tipo, r in res.items():
            d_b = r["fft"] - r["butter"]
            d_w = r["fft"] - r["welch"]
            print(f"  ruido {tipo:<7} máx |ΔL| vs Butterworth = "
                  f"{np.abs(d_b).max():.2f} dB (banda "
                  f"{bd.FC_NOMINALES[int(np.argmax(np.abs(d_b)))]} Hz);  "
                  f"vs Welch = {np.abs(d_w).max():.1e} dB")
            for i in range(8):
                w.writerow([tipo, bd.FC_NOMINALES[i], f"{r['fft'][i]:.3f}",
                            f"{r['welch'][i]:.3f}", f"{r['butter'][i]:.3f}",
                            f"{d_b[i]:.3f}", f"{d_w[i]:.2e}"])

    fig1(); fig2(); fig3(filas); fig4(res)
    print(f"\nFiguras en {FIG}\nTablas  en {TAB}")


if __name__ == "__main__":
    main()
