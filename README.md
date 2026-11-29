# Analizador de espectro por bandas de octava en Python

![pruebas](../../actions/workflows/tests.yml/badge.svg)

Proyecto final de **Tratamiento Digital de Señales (TDS115)**, Escuela de Ingeniería Eléctrica, FIA, Universidad de El Salvador, ciclo II-2026.
Proyecto 8 de la guía: *Analizador de espectro por bandas*.
Catedrático: Lic. José Antonio Fuentes Velásquez.

| Integrante | Carné | Usuario de GitHub |
| --- | --- | --- |
| José Roberto Martínez Pérez | MP21075 | robertomartinez-code |
| Gerson Gustavo Escalante García | EG21017 | ggeg2711 |
| Alex Francisco Deleon Reyes | DR20018 | alexredeleon45-pixel |

## Qué hace

Divide una señal de audio en bloques de N = 4096 muestras (85,3 ms a 48 kHz) con traslape de 50 %, aplica una ventana (rectangular o Hann), calcula la FFT real de cada bloque y suma la energía de sus componentes en las **8 bandas de octava** de IEC 61260-1 (63 Hz a 8 kHz). El resultado son 8 niveles en dBFS por bloque, que se muestran como barras que suben y bajan al ritmo del sonido.

```
audio WAV (48 kHz, 16 bits, mono) → bloques N = 4096, 50 % → ventana → rfft → |X[k]|² por banda → L_b [dBFS] → barras
```

## Objetivos

1. Simular la FFT por bloques y la agrupación en 8 bandas: al menos 95 % de 40 tonos de prueba (5 por banda) asignados a la banda correcta.
2. Demostrar que la ventana de Hann reduce la fuga espectral en al menos 15 dB respecto a la rectangular.
3. Procesar al menos una grabación real y validarla con dos mediciones:
   - niveles por banda frente a un banco de filtros Butterworth de octava de scipy (diferencia menor a 1,5 dB);
   - frecuencia del pico dominante frente al analizador de espectro de Audacity (±1 componente, ±11,7 Hz).

## Especificaciones

| Parámetro | Valor |
| --- | --- |
| Frecuencia de muestreo | 48 kHz (Nyquist 24 kHz) |
| Cuantificación | 16 bits PCM, WAV mono sin compresión |
| Tamaño de bloque | N = 4096 (85,3 ms), traslape 50 % |
| Resolución | Δf = 11,72 Hz |
| Bandas | 63, 125, 250, 500, 1000, 2000, 4000 y 8000 Hz (44,2 Hz a 11,3 kHz) |
| Ventanas | rectangular y Hann |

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

Ejecuta las tres pruebas de la Sección 2.3 del artículo y guarda en `figuras/` y `tablas/`:

| Salida | Contenido |
| --- | --- |
| `tablas/tabla3_bandas.csv` | Tabla 3: límites y componentes por banda |
| `tablas/tonos_40.csv` | 40 tonos: banda detectada, energía en la banda, fuga |
| `tablas/ruido_niveles.csv` | Ruido rosa/blanco: FFT vs Welch vs Butterworth |
| `figuras/fig1_ventanas.png` | Fig. 1: ventanas y respuesta en frecuencia |
| `figuras/fig2_diagrama.png` | Fig. 2: diagrama de bloques |
| `figuras/fig3_tonos.png` | Fig. 3: nivel relativo de los 40 tonos |
| `figuras/fig4_ruido.png` | Fig. 4: niveles por banda de ruido rosa y blanco |

Resultados de referencia: 40/40 tonos en su banda con ambas ventanas; energía mínima en la banda correcta 95,7 % (rectangular) y 81,4 % (Hann); primeros lóbulos laterales −13,3 dB y −31,5 dB (reducción de 18,2 dB); fuga a bandas no adyacentes −21,8 dB y −70,3 dB en el peor caso; diferencia frente a Welch ≈ 1e−14 dB.

Pruebas unitarias (incluyen el ejemplo resuelto a mano de la Sección 1.4):

```bash
python -m pytest -q
```

## Mediciones con audio real

Coloque sus grabaciones en `audio/` (WAV mono, 48 kHz, 16 bits, sin compresión; pico bajo −1 dBFS; 10 s de silencio del mismo lugar).

```bash
python medicion.py audio/equipo.wav --silencio audio/silencio.wav --pico-ref 120.0
```

`--pico-ref` es la frecuencia del pico que indica Audacity (*Analyze → Plot Spectrum*, tamaño 4096, ventana Hann) o la aplicación del celular. El programa indica si se cumple |ΔL| < 1,5 dB (bandas a 10 dB o más sobre el piso de ruido) y el error de ±1 componente (±11,7 Hz). Si aún no hay grabaciones, `python generar_demo.py` crea audios de prueba en `audio/`.

## Animación de las barras

```bash
python animacion.py audio/ambiente.wav                       # ventana interactiva
python animacion.py audio/ambiente.wav --guardar figuras/animacion.gif
python animacion.py --demo --guardar figuras/animacion_demo.gif
```

## Estructura del repositorio

```
Analizador-de-espectro-por-bandas-TDS115-UES/
├── README.md
├── requirements.txt
├── bandas.py          módulo del analizador: bandas, ventanas, FFT por bloques, dBFS, pico dominante
├── referencias.py     banco Butterworth (SOS) y Welch, para validar
├── simulacion.py      pruebas de la Sección 2.3, figuras y tablas
├── medicion.py        mediciones 1 y 2 con audio real
├── animacion.py       barras animadas con matplotlib
├── generar_demo.py    audios de ejemplo
├── tests/             pruebas unitarias (pytest)
├── audio/             grabaciones WAV y señales sintéticas
├── figuras/           gráficas para el artículo
├── tablas/            resultados en CSV
├── docs/              propuesta, artículo y diapositivas en PDF
└── .github/workflows/ ejecución automática de pruebas y simulación
```

## Notas

Los niveles son relativos a la escala completa (dBFS), no son presiones sonoras calibradas. Una senoidal de escala completa da −3,01 dBFS.
