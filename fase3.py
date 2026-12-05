"""Fase 3: procesamiento de las grabaciones reales y las dos mediciones.

Un solo comando:

    python fase3.py

Lee `mediciones.json`, procesa cada WAV de `audio/` y genera:

    tablas/fase3_medicion1.csv      Medición 1: FFT (Hann y rectangular) vs Butterworth y Welch
    tablas/fase3_medicion2.csv      Medición 2: pico dominante vs referencias
    tablas/fase3_estudio_orden.csv  estudio: orden del filtro Butterworth de referencia
    tablas/fase3_estudio_N.csv      estudio: tamaño de bloque N
    figuras/fase3_*.png             figuras para el artículo, el video y las diapositivas
    docs/resultados_fase3.md        tablas listas para pegar en Resultados

Cada medición compara el resultado con una referencia independiente
(Sección 2.4 del artículo):
    Medición 1: |ΔL| < 1,5 dB frente a un banco Butterworth, en las bandas
                que superan en >= 10 dB el piso de ruido (grabación de silencio).
    Medición 2: el pico dominante coincide con la referencia dentro de
                ±1 componente (±11,7 Hz).
"""
from __future__ import annotations

import csv
import json
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy import signal

import bandas as bd
from medicion import MARGEN_RUIDO_DB, UMBRAL_DB, medicion1, medicion2
from referencias import niveles_butterworth

DIR = os.path.dirname(os.path.abspath(__file__))
FIG = os.path.join(DIR, "figuras")
TAB = os.path.join(DIR, "tablas")
DOC = os.path.join(DIR, "docs")
CONFIG = os.path.join(DIR, "mediciones.json")

ORDENES = (2, 4, 6, 8, 12)                 # orden Butterworth por banda (pasabanda: x2)
TAMANOS = (1024, 2048, 4096, 8192, 16384)  # tamaños de bloque N del estudio
ORDEN_ARTICULO = 4
COL = dict(fft="#1f5fa8", welch="#e08a1e", butter="#2e8b57",
           rect="#c0392b", hann="#1f5fa8", piso="#555555")
ETIQ = [str(f) for f in bd.FC_NOMINALES]
PISO_GRAF = -100                           # base de las barras en las figuras [dBFS]


# ----------------------------------------------------------------------------
# Carga
# ----------------------------------------------------------------------------
def cargar_config(ruta: str = CONFIG) -> list[dict]:
    with open(ruta, encoding="utf-8") as fh:
        return json.load(fh)["audios"]


def leer(ruta: str):
    return bd.leer_wav(os.path.join(DIR, ruta))


def piso_de_ruido(silencios: list, n: int = bd.N) -> np.ndarray:
    """Piso por banda [dBFS]: el más alto entre las grabaciones de silencio."""
    return np.max([bd.niveles_bandas(x, fs, n=n) for x, fs in silencios], axis=0)


def cargar_grabaciones(config: list[dict]) -> list[dict]:
    grabs = []
    for c in config:
        x, fs = leer(c["archivo"])
        sil = [leer(r) for r in c["silencio"]]
        grabs.append(dict(c, x=x, fs=fs, silencios=sil,
                          piso=piso_de_ruido(sil)))
    return grabs


# ----------------------------------------------------------------------------
# Medición 1
# ----------------------------------------------------------------------------
def medir1(g: dict) -> dict:
    """Medición 1 con ventana Hann (la del diseño), más la rectangular."""
    m = medicion1(g["x"], g["fs"], g["piso"])
    m["rect"] = bd.niveles_bandas(g["x"], g["fs"], ventana_="rectangular")
    m["dif_rect_butter"] = m["rect"] - m["butter"]
    v = m["valida"]
    m["max_dif"] = float(np.abs(m["dif_butter"][v]).max()) if v.any() else np.nan
    m["fallan"] = [bd.FC_NOMINALES[i] for i in range(8)
                   if v[i] and abs(m["dif_butter"][i]) >= UMBRAL_DB]
    return m


# ----------------------------------------------------------------------------
# Medición 2
# ----------------------------------------------------------------------------
def _pico_parabolico(f, p, fmin=20.0):
    p = p.copy()
    p[f < fmin] = 0.0
    k = int(np.argmax(p))
    a, b, c = bd.a_dbfs(p[k - 1:k + 2])
    den = a - 2 * b + c
    return float(f[k] + (0.5 * (a - c) / den if den else 0.0) * (f[1] - f[0]))


def pico_scipy(x, fs, nperseg: int = bd.N):
    """Pico del espectro de potencia de scipy.signal.welch (ventana Hann,
    escala 'spectrum', potencia por componente como P[k] de bandas.py).
    Con nperseg = N es la referencia de librería del mismo diseño; con
    nperseg = 65536 (Δf ≈ 0,73 Hz) da la frecuencia fina de la señal."""
    f, p = signal.welch(x, fs=fs, window="hann", nperseg=nperseg,
                        noverlap=nperseg // 2, scaling="spectrum")
    return _pico_parabolico(f, p)


def prominencia_db(x, fs, n: int = bd.N, excluir: int = 2) -> float:
    """Diferencia [dB] entre el componente más intenso y el más intenso fuera
    de ±`excluir` componentes: si es < 1 dB, el 'pico dominante' es ambiguo."""
    f, P = bd.espectro_promedio(x, fs, n)
    P = P.copy()
    P[f < 20] = 0.0
    k = int(np.argmax(P))
    pico = P[k]
    P[max(k - excluir, 0):k + excluir + 1] = 0.0
    return float(10 * np.log10(pico / P.max()))


def medir2(g: dict) -> dict:
    r = medicion2(g["x"], g["fs"])
    r["f_scipy_N"] = pico_scipy(g["x"], g["fs"])
    r["f_fina"] = pico_scipy(g["x"], g["fs"], 65536)
    r["prominencia_db"] = prominencia_db(g["x"], g["fs"])
    refs = []                       # referencias independientes, por prioridad
    if g.get("audacity_hz") is not None:
        refs.append(("Audacity", g["audacity_hz"]))
    if g.get("pico_ref_hz") is not None:
        refs.append(("valor conocido", g["pico_ref_hz"]))
    if refs:
        r["ref_nombre"], r["ref_hz"] = refs[0]
        r["error_hz"] = r["f_componente"] - r["ref_hz"]
        r["error_comp"] = r["error_hz"] / r["df"]
        r["ok"] = bool(abs(r["error_hz"]) <= r["df"])
        r["estado"] = "CUMPLE" if r["ok"] else "NO CUMPLE"
    else:
        r.update(ref_nombre="-", ref_hz=np.nan, error_hz=np.nan,
                 error_comp=np.nan, ok=None,
                 estado=("PENDIENTE (falta Audacity)" if g.get("mide_pico", True)
                         else "NO APLICA (banda ancha)"))
    return r


# ----------------------------------------------------------------------------
# Estudios de parámetros
# ----------------------------------------------------------------------------
def estudio_orden(grabs: list[dict], ms1: list[dict]) -> list[dict]:
    filas = []
    for g, m in zip(grabs, ms1):
        for orden in ORDENES:
            dif = m["fft"] - niveles_butterworth(g["x"], g["fs"], orden=orden)
            v = m["valida"]
            filas.append(dict(audio=g["nombre"], orden=orden,
                              max_dif_validas=float(np.abs(dif[v]).max()) if v.any() else np.nan,
                              dif_8000=float(dif[7]), dif=dif))
    return filas


def estudio_N(grabs: list[dict], ms1: list[dict]) -> list[dict]:
    refs = {g["nombre"]: niveles_butterworth(g["x"], g["fs"]) for g in grabs}
    filas = []
    for n in TAMANOS:
        fila = dict(N=n, df=bd.FS / n, t_bloque_ms=1000 * n / bd.FS,
                    comp_banda_63=len(bd.indices_banda(bd.FS, n)[0]))
        for g in grabs:
            L = bd.niveles_bandas(g["x"], g["fs"], n=n)
            piso = piso_de_ruido(g["silencios"], n=n)
            v = L >= piso + MARGEN_RUIDO_DB
            dif = L - refs[g["nombre"]]
            fila[g["nombre"]] = float(np.abs(dif[v]).max()) if v.any() else np.nan
        fila["error_pico_1khz_hz"] = np.nan
        for g in grabs:
            if g.get("pico_ref_hz"):
                f_c, _ = bd.pico_dominante(g["x"], g["fs"], n=n)
                fila["error_pico_1khz_hz"] = float(f_c - g["pico_ref_hz"])
                break
        filas.append(fila)
    return filas


# ----------------------------------------------------------------------------
# Figuras
# ----------------------------------------------------------------------------
def _sombrear_invalidas(ax, valida):
    for i, ok in enumerate(valida):
        if not ok:
            ax.axvspan(i - .5, i + .5, color="#000000", alpha=.07, lw=0)


def fig_m1(grabs, ms1):
    fig, axs = plt.subplots(2, 2, figsize=(10, 6.5), sharey=True)
    x = np.arange(8)
    for ax, g, m in zip(axs.flat, grabs, ms1):
        _sombrear_invalidas(ax, m["valida"])
        for dx, clave, etiq, col in ((-.27, "fft", "FFT por bloques (Hann)", COL["fft"]),
                                     (0, "welch", "Welch", COL["welch"]),
                                     (.27, "butter", "Butterworth", COL["butter"])):
            ax.bar(x + dx, m[clave] - PISO_GRAF, .27, bottom=PISO_GRAF,
                   label=etiq, color=col)
        ax.plot(x, g["piso"], "--o", ms=3, color=COL["piso"], label="Piso de ruido")
        for i in np.flatnonzero(m["valida"]):
            ax.text(i, max(m["fft"][i], m["butter"][i]) + 2.5,
                    f"{m['dif_butter'][i]:+.2f}", ha="center", fontsize=7)
        ax.set_xticks(x, ETIQ)
        ax.set_ylim(PISO_GRAF, 0)
        ax.set_title(f"{g['nombre']}  (máx |ΔL| válidas = {m['max_dif']:.2f} dB)",
                     fontsize=9)
        ax.grid(alpha=.3, axis="y")
    for ax in axs[:, 0]:
        ax.set_ylabel("Nivel [dBFS]")
    for ax in axs[1]:
        ax.set_xlabel("Banda de octava [Hz]")
    h, l = axs[0, 0].get_legend_handles_labels()
    fig.legend(h, l, loc="lower center", ncol=4, fontsize=8, frameon=False)
    fig.suptitle("Medición 1: niveles por banda (sombreado = banda no válida; "
                 "cifras = ΔL FFT − Butterworth en dB)", fontsize=10)
    fig.tight_layout(rect=(0, .05, 1, 1))
    fig.savefig(os.path.join(FIG, "fase3_m1_niveles.png"), dpi=200)
    plt.close(fig)


def fig_ventanas(grabs, ms1):
    fig, axs = plt.subplots(2, 2, figsize=(10, 6), sharey=True)
    x = np.arange(8)
    for ax, g, m in zip(axs.flat, grabs, ms1):
        _sombrear_invalidas(ax, m["valida"])
        ax.bar(x - .2, m["dif_rect_butter"], .4, color=COL["rect"], label="Rectangular")
        ax.bar(x + .2, m["dif_butter"], .4, color=COL["hann"], label="Hann")
        for s in (-UMBRAL_DB, UMBRAL_DB):
            ax.axhline(s, color="k", ls=":", lw=1)
        ax.set_xticks(x, ETIQ)
        ax.set_title(g["nombre"], fontsize=9)
        ax.set_ylim(-16, 16)
        ax.grid(alpha=.3, axis="y")
    for ax in axs[:, 0]:
        ax.set_ylabel("ΔL = FFT − Butterworth [dB]")
    for ax in axs[1]:
        ax.set_xlabel("Banda de octava [Hz]")
    axs[0, 0].legend(fontsize=8)
    fig.suptitle("Ventana rectangular frente a Hann con audio real "
                 "(punteadas: ±1,5 dB; sombreado: banda fuera del criterio)", fontsize=10)
    fig.tight_layout()
    fig.savefig(os.path.join(FIG, "fase3_ventanas.png"), dpi=200)
    plt.close(fig)


def fig_picos(grabs, m2s):
    fig, axs = plt.subplots(2, 2, figsize=(10, 6.2))
    for ax, g, r in zip(axs.flat, grabs, m2s):
        f, P = bd.espectro_promedio(g["x"], g["fs"])
        ax.semilogx(f[1:], bd.a_dbfs(P[1:]), lw=.8, color=COL["fft"])
        if not np.isnan(r["ref_hz"]):
            ax.axvline(r["ref_hz"], color=COL["rect"], ls="--", lw=1,
                       label=f"Ref. ({r['ref_nombre']}): {r['ref_hz']:.1f} Hz")
        ax.axvline(r["f_componente"], color=COL["butter"], ls=":", lw=1.4,
                   label=f"FFT N=4096: {r['f_componente']:.1f} Hz")
        ax.axvline(r["f_fina"], color=COL["welch"], ls="-.", lw=1,
                   label=f"scipy Δf=0,73 Hz: {r['f_fina']:.1f} Hz")
        ax.set_xlim(20, 20000)
        ax.set_title(g["nombre"], fontsize=9)
        ax.grid(alpha=.3, which="both")
        ax.legend(fontsize=7, loc="lower left")
    for ax in axs[:, 0]:
        ax.set_ylabel("Potencia por componente [dBFS]")
    for ax in axs[1]:
        ax.set_xlabel("Frecuencia [Hz]")
    fig.suptitle("Medición 2: espectro promedio y pico dominante", fontsize=10)
    fig.tight_layout()
    fig.savefig(os.path.join(FIG, "fase3_m2_picos.png"), dpi=200)
    plt.close(fig)


def fig_bandas_tiempo(grabs):
    fig, axs = plt.subplots(2, 2, figsize=(10, 6.2), sharey=True)
    for ax, g in zip(axs.flat, grabs):
        L = bd.niveles_por_bloque(g["x"], g["fs"])
        dur = len(g["x"]) / g["fs"]
        im = ax.imshow(L.T, origin="lower", aspect="auto", cmap="viridis", interpolation="nearest",
                       vmin=-90, vmax=-20, extent=[0, dur, -.5, 7.5])
        ax.set_yticks(range(8), ETIQ)
        ax.set_title(g["nombre"], fontsize=9)
    for ax in axs[:, 0]:
        ax.set_ylabel("Banda de octava [Hz]")
    for ax in axs[1]:
        ax.set_xlabel("Tiempo [s]")
    fig.colorbar(im, ax=axs, label="Nivel [dBFS]", shrink=.85)
    fig.suptitle("Nivel por banda y por bloque (ventana Hann, N = 4096)", fontsize=10)
    fig.savefig(os.path.join(FIG, "fase3_bandas_tiempo.png"), dpi=200,
                bbox_inches="tight")
    plt.close(fig)


def fig_estudios(f_orden, f_N, nombres):
    fig, (a1, a2) = plt.subplots(1, 2, figsize=(10, 3.8))
    for nom in nombres:
        fi = [f for f in f_orden if f["audio"] == nom]
        a1.plot([f["orden"] for f in fi], [f["max_dif_validas"] for f in fi],
                "o-", label=nom)
        a2.semilogx([f["N"] for f in f_N], [f[nom] for f in f_N], "o-", label=nom)
    for ax in (a1, a2):
        ax.axhline(UMBRAL_DB, color="k", ls=":", lw=1)
        ax.grid(alpha=.3, which="both")
    a1.set(xlabel="Orden del Butterworth por banda", ylabel="máx |ΔL| en bandas válidas [dB]",
           title="Referencia: orden del filtro")
    a2.set(xlabel="Tamaño de bloque N", title="Diseño: tamaño de bloque")
    a2.set_xticks(TAMANOS, [str(n) for n in TAMANOS], fontsize=7)
    a1.legend(fontsize=7)
    fig.tight_layout()
    fig.savefig(os.path.join(FIG, "fase3_estudios.png"), dpi=200)
    plt.close(fig)


# ----------------------------------------------------------------------------
# Salida: CSV y Markdown
# ----------------------------------------------------------------------------
def csv_(ruta, campos, filas):
    with open(ruta, "w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh)
        w.writerow(campos)
        w.writerows(filas)


def guardar_tablas(grabs, ms1, m2s, f_orden, f_N):
    f1 = []
    for g, m in zip(grabs, ms1):
        for i in range(8):
            f1.append([g["nombre"], bd.FC_NOMINALES[i], f"{m['fft'][i]:.2f}",
                       f"{m['rect'][i]:.2f}", f"{m['welch'][i]:.2f}",
                       f"{m['butter'][i]:.2f}", f"{m['dif_butter'][i]:.2f}",
                       f"{m['dif_rect_butter'][i]:.2f}", f"{g['piso'][i]:.2f}",
                       int(m["valida"][i]),
                       int(abs(m["dif_butter"][i]) < UMBRAL_DB) if m["valida"][i] else ""])
    csv_(os.path.join(TAB, "fase3_medicion1.csv"),
         ["audio", "banda_hz", "fft_hann_dBFS", "fft_rect_dBFS", "welch_dBFS",
          "butterworth_dBFS", "dif_hann_dB", "dif_rect_dB", "piso_dBFS",
          "valida", "cumple"], f1)
    csv_(os.path.join(TAB, "fase3_medicion2.csv"),
         ["audio", "f_componente_hz", "f_interpolada_hz", "f_scipy_mismo_N_hz",
          "f_scipy_fina_hz", "prominencia_dB", "referencia", "f_ref_hz",
          "error_hz", "error_componentes", "estado"],
         [[g["nombre"], f"{r['f_componente']:.2f}", f"{r['f_interpolada']:.2f}",
           f"{r['f_scipy_N']:.2f}", f"{r['f_fina']:.2f}",
           f"{r['prominencia_db']:.2f}", r["ref_nombre"], _f(r["ref_hz"]),
           _f(r["error_hz"], "+.2f"), _f(r["error_comp"], "+.2f"), r["estado"]]
          for g, r in zip(grabs, m2s)])
    csv_(os.path.join(TAB, "fase3_estudio_orden.csv"),
         ["audio", "orden", "max_dif_bandas_validas_dB", "dif_8000_dB"],
         [[f["audio"], f["orden"], f"{f['max_dif_validas']:.2f}",
           f"{f['dif_8000']:.2f}"] for f in f_orden])
    nombres = [g["nombre"] for g in grabs]
    csv_(os.path.join(TAB, "fase3_estudio_N.csv"),
         ["N", "df_Hz", "t_bloque_ms", "componentes_banda_63"] + nombres
         + ["error_pico_1khz_Hz"],
         [[f["N"], f"{f['df']:.2f}", f"{f['t_bloque_ms']:.1f}", f["comp_banda_63"]]
          + [f"{f[n]:.2f}" for n in nombres] + [f"{f['error_pico_1khz_hz']:+.2f}"]
          for f in f_N])


def _f(v, fmt=".2f"):
    return "-" if v is None or np.isnan(v) else format(v, fmt)


def tabla_md(cab, filas):
    s = "| " + " | ".join(cab) + " |\n|" + "---|" * len(cab) + "\n"
    return s + "".join("| " + " | ".join(map(str, f)) + " |\n" for f in filas)


def guardar_markdown(grabs, ms1, m2s, f_orden, f_N):
    o12 = {f["audio"]: f["max_dif_validas"] for f in f_orden if f["orden"] == max(ORDENES)}
    nombres = [g["nombre"] for g in grabs]
    o = ["# Resultados de la Fase 3 (generado por `fase3.py`)\n",
         "Todas las cifras salen de `python fase3.py`; vuelva a ejecutarlo si cambia "
         "`mediciones.json` o los audios.\n",
         "## Medición 1: niveles por banda frente a Butterworth\n",
         f"Criterio: |ΔL| < {UMBRAL_DB} dB en las bandas con nivel >= piso + "
         f"{MARGEN_RUIDO_DB:.0f} dB (válidas). Butterworth de orden {ORDEN_ARTICULO} "
         "por banda. ΔL = FFT con ventana Hann − Butterworth.\n"]
    for g, m in zip(grabs, ms1):
        o.append(f"### {g['nombre']}: {g['descripcion']}\n")
        o.append(tabla_md(
            ["Banda [Hz]", "FFT Hann", "FFT rect.", "Welch", "Butterworth",
             "ΔL Hann", "ΔL rect.", "Piso", "Válida", "Cumple"],
            [[bd.FC_NOMINALES[i], f"{m['fft'][i]:.1f}", f"{m['rect'][i]:.1f}",
              f"{m['welch'][i]:.1f}", f"{m['butter'][i]:.1f}",
              f"{m['dif_butter'][i]:+.2f}", f"{m['dif_rect_butter'][i]:+.2f}",
              f"{g['piso'][i]:.1f}", "sí" if m["valida"][i] else "no",
              ("sí" if abs(m['dif_butter'][i]) < UMBRAL_DB else "no")
              if m["valida"][i] else "-"] for i in range(8)]))
        o.append("")
    o.append("### Resumen de la Medición 1\n")
    o.append(tabla_md(
        ["Audio", "Bandas válidas", f"máx |ΔL| orden {ORDEN_ARTICULO} [dB]",
         "Bandas que no cumplen", f"máx |ΔL| orden {max(ORDENES)} [dB]"],
        [[g["nombre"], int(m["valida"].sum()), f"{m['max_dif']:.2f}",
          ", ".join(map(str, m["fallan"])) or "ninguna", f"{o12[g['nombre']]:.2f}"]
         for g, m in zip(grabs, ms1)]))
    o.append("\n### Ventana rectangular frente a Hann (L rect. − L Hann [dB])\n")
    o.append(tabla_md(["Audio"] + [str(f) for f in bd.FC_NOMINALES],
                      [[g["nombre"]] + [f"{m['rect'][i] - m['fft'][i]:+.2f}" for i in range(8)]
                       for g, m in zip(grabs, ms1)]))
    o.append("\nUn valor positivo es energía que la ventana rectangular suma a la banda "
             "por fuga espectral y que Hann elimina; se confirma con el banco Butterworth "
             "(columnas ΔL de las tablas anteriores).\n")
    o.append("\n## Medición 2: pico dominante\n")
    o.append(tabla_md(
        ["Audio", "FFT N=4096 [Hz]", "Interpolado [Hz]", "scipy mismo N [Hz]",
         "scipy Δf=0,73 Hz [Hz]", "Prominencia [dB]", "Referencia", "Ref. [Hz]",
         "Error [Hz]", "Error [comp.]", "Estado"],
        [[g["nombre"], f"{r['f_componente']:.1f}", f"{r['f_interpolada']:.2f}",
          f"{r['f_scipy_N']:.2f}", f"{r['f_fina']:.2f}",
          f"{r['prominencia_db']:.2f}", r["ref_nombre"], _f(r["ref_hz"]),
          _f(r["error_hz"], "+.2f"), _f(r["error_comp"], "+.2f"), r["estado"]]
         for g, r in zip(grabs, m2s)]))
    o.append("\nProminencia: diferencia entre el componente más intenso y el más "
             "intenso fuera de ±2 componentes. Con menos de 1 dB el pico dominante "
             "es ambiguo (varios componentes casi empatados) y cambia con la "
             "resolución, como ocurre con música y tráfico.\n")
    pend = [g["nombre"] for g in grabs
            if g.get("audacity_hz") is None and g.get("mide_pico", True)]
    if pend:
        o.append(f"> Pendiente: escribir en `mediciones.json` el pico que muestra "
                 f"Audacity para: {', '.join(pend)}.\n")
    o.append("\n## Estudio: orden del filtro Butterworth de referencia\n")
    o.append(tabla_md(["Audio", "Orden"] + ["máx |ΔL| válidas [dB]", "ΔL banda 8000 [dB]"],
                      [[f["audio"], f["orden"], f"{f['max_dif_validas']:.2f}",
                        f"{f['dif_8000']:+.2f}"] for f in f_orden]))
    o.append("\n## Estudio: tamaño de bloque N (máx |ΔL| en bandas válidas, dB)\n")
    o.append(tabla_md(["N", "Δf [Hz]", "Bloque [ms]", "Comp. banda 63"] + nombres
                      + ["Error pico 1 kHz [Hz]"],
                      [[f["N"], f"{f['df']:.2f}", f"{f['t_bloque_ms']:.1f}",
                        f["comp_banda_63"]] + [f"{f[n]:.2f}" for n in nombres]
                       + [f"{f['error_pico_1khz_hz']:+.2f}"] for f in f_N]))
    with open(os.path.join(DOC, "resultados_fase3.md"), "w", encoding="utf-8") as fh:
        fh.write("\n".join(o) + "\n")


# ----------------------------------------------------------------------------
# Principal
# ----------------------------------------------------------------------------
def main():
    for d in (FIG, TAB, DOC):
        os.makedirs(d, exist_ok=True)
    grabs = cargar_grabaciones(cargar_config())
    for g in grabs:
        pico = 20 * np.log10(np.abs(g["x"]).max() + 1e-12)
        print(f"{g['nombre']:<11} {len(g['x'])/g['fs']:5.1f} s  fs = {g['fs']} Hz  "
              f"pico = {pico:5.1f} dBFS")
    ms1 = [medir1(g) for g in grabs]
    m2s = [medir2(g) for g in grabs]
    f_orden = estudio_orden(grabs, ms1)
    f_N = estudio_N(grabs, ms1)

    print(f"\nMedición 1 (|ΔL| < {UMBRAL_DB} dB, Butterworth orden {ORDEN_ARTICULO})")
    for g, m in zip(grabs, ms1):
        est = "CUMPLE" if not m["fallan"] else "NO CUMPLE en " + ", ".join(map(str, m["fallan"])) + " Hz"
        print(f"  {g['nombre']:<11} válidas {int(m['valida'].sum())}/8  "
              f"máx |ΔL| = {m['max_dif']:.2f} dB  {est}")
    print("\nMedición 2 (±1 componente = ±%.1f Hz)" % bd.resolucion())
    for g, r in zip(grabs, m2s):
        ref = ("ref %s %.2f Hz, error %+.2f Hz" % (r["ref_nombre"], r["ref_hz"], r["error_hz"])
               if r["ok"] is not None else "sin referencia independiente")
        print(f"  {g['nombre']:<11} FFT {r['f_componente']:7.1f} Hz  "
              f"fina {r['f_fina']:7.1f} Hz  prominencia {r['prominencia_db']:4.1f} dB  "
              f"{ref}  -> {r['estado']}")
    pend = [g["nombre"] for g in grabs
            if g.get("audacity_hz") is None and g.get("mide_pico", True)]
    if pend:
        print("\n  Aviso: falta el valor de Audacity para " + ", ".join(pend)
              + " (edite audacity_hz en mediciones.json).")

    guardar_tablas(grabs, ms1, m2s, f_orden, f_N)
    guardar_markdown(grabs, ms1, m2s, f_orden, f_N)
    fig_m1(grabs, ms1)
    fig_ventanas(grabs, ms1)
    fig_picos(grabs, m2s)
    fig_bandas_tiempo(grabs)
    fig_estudios(f_orden, f_N, [g["nombre"] for g in grabs])
    print("\nGuardado: tablas/fase3_*.csv, figuras/fase3_*.png, docs/resultados_fase3.md")


if __name__ == "__main__":
    main()
