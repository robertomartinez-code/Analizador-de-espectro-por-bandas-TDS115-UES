# Analizador de espectro por bandas de octava mediante FFT por bloques

![pruebas](../../actions/workflows/tests.yml/badge.svg)

Proyecto de **Tratamiento Digital de la Señal (TDS115)**, Escuela de Ingeniería
Eléctrica, Universidad de El Salvador, ciclo II-2026. Avance Fase 2:
*Introducción y Métodos*.

**Autores:** Alex Francisco Deleon Reyes (DR20018) · José Roberto Martínez Perez
(MP21075) · Gerson Gustavo Escalante Garcia (EG21017)
**Catedrático:** Lic. José Antonio Fuentes Velásquez

La señal de audio se divide en bloques de N = 4096 muestras (85,3 ms, traslape
del 50 %), se multiplica por una ventana (Hann o rectangular), se calcula la
FFT real y la energía se agrupa en **ocho bandas de octava** (63 Hz a 8 kHz),
expresada en dBFS. Parámetros: fs = 48 kHz, 16 bits, Δf = 11,72 Hz.

## Instalación

Requiere Python 3.10 o superior.

```bash
git clone https://github.com/robertomartinez-code/Analizador-de-espectro-por-bandas-TDS115-UES.git
cd Analizador-de-espectro-por-bandas-TDS115-UES
python -m venv .venv
# Windows:  .venv\Scripts\activate        Linux/Mac:  source .venv/bin/activate
pip install -r requirements.txt
```

## Reproducir la simulación (un solo comando)

```bash
python simulacion.py
```

Ejecuta las tres pruebas de la Sección 2.3 y guarda en `figuras/` y `tablas/`:

| Salida | Contenido |
|---|---|
| `tablas/tabla3_bandas.csv` | Tabla 3: límites y componentes por banda |
| `tablas/tonos_40.csv` | 40 tonos: banda detectada, energía en la banda, fuga |
| `tablas/ruido_niveles.csv` | Ruido rosa/blanco: FFT vs Welch vs Butterworth |
| `figuras/fig1_ventanas.png` | Fig. 1: ventanas y respuesta en frecuencia |
| `figuras/fig2_diagrama.png` | Fig. 2: diagrama de bloques |
| `figuras/fig3_tonos.png` | Fig. 3: nivel relativo de los 40 tonos |
| `figuras/fig4_ruido.png` | Fig. 4: niveles por banda de ruido rosa y blanco |

Resultados de referencia (coinciden con el artículo): 40/40 tonos en su banda
con ambas ventanas; energía mínima en la banda correcta 95,7 % (rectangular) y
81,4 % (Hann); primeros lóbulos laterales −13,3 dB y −31,5 dB (reducción de
18,2 dB); fuga a bandas no adyacentes −21,8 dB y −70,3 dB en el peor caso;
diferencia frente a Welch ≈ 1e−14 dB.

Pruebas unitarias (incluyen el ejemplo resuelto a mano de la Sección 1.4):

```bash
python -m pytest -q
```

## Mediciones con audio real (Sección 2.4)

Coloque sus grabaciones en `audio/` (WAV mono, 48 kHz, 16 bits, sin
compresión; pico bajo −1 dBFS; 10 s de silencio del mismo lugar).

```bash
# Medición 1 (niveles por banda vs Butterworth y Welch) y Medición 2 (pico)
python medicion.py audio/equipo.wav --silencio audio/silencio.wav --pico-ref 120.0
```

`--pico-ref` es la frecuencia del pico que indica Audacity (*Analyze → Plot
Spectrum*, tamaño 4096, ventana Hann) o la aplicación del celular. El programa
indica si se cumple |ΔL| < 1,5 dB (bandas ≥ 10 dB sobre el piso de ruido) y
el error de ±1 componente (±11,7 Hz).

¿No tiene grabaciones todavía? `python generar_demo.py` crea audios de prueba
en `audio/`.

## Animación de las barras (nivel esperado)

```bash
python animacion.py audio/ambiente.wav                       # ventana interactiva
python animacion.py audio/ambiente.wav --guardar figuras/animacion.gif
python animacion.py --demo --guardar figuras/animacion_demo.gif
```

## Estructura

```
bandas.py        núcleo: bandas, ventanas, FFT por bloques, dBFS, pico dominante
referencias.py   banco Butterworth (SOS) y Welch, para validar
simulacion.py    pruebas de la Sección 2.3, figuras y tablas
medicion.py      Mediciones 1 y 2 con audio real
animacion.py     barras animadas con matplotlib (FuncAnimation)
generar_demo.py  audios de ejemplo
tests/           pruebas unitarias (pytest)
```

## Notas

Los niveles son relativos a la escala completa (dBFS), no son presiones sonoras
calibradas. Una senoidal de escala completa da −3,01 dBFS.
