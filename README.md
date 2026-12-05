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
audio WAV (48 kHz, 16 bits) → mono → bloques N = 4096, 50 % → ventana → rfft → |X[k]|² por banda → L_b [dBFS] → barras
```

## Estado del proyecto

| Fase | Entregable | Estado |
| --- | --- | --- |
| 1 | Propuesta, objetivos e implicaciones | Entregada |
| 2 | Introducción, marco teórico, métodos y simulación (`simulacion.py`) | Entregada |
| 3 | Señales reales, dos mediciones, resultados y discusión (`fase3.py`) | Código y resultados listos en este repositorio |

## Objetivos

1. Simular la FFT por bloques y la agrupación en 8 bandas: al menos 95 % de 40 tonos de prueba (5 por banda) asignados a la banda correcta.
2. Demostrar que la ventana de Hann reduce la fuga espectral en al menos 15 dB respecto a la rectangular.
3. Procesar al menos una grabación real y validarla con dos mediciones:
   - **Medición 1:** niveles por banda frente a un banco Butterworth de octava de scipy (diferencia menor a 1,5 dB);
   - **Medición 2:** frecuencia del pico dominante frente al analizador de espectro de Audacity (±1 componente, ±11,7 Hz).

## Especificaciones

| Parámetro | Valor |
| --- | --- |
| Frecuencia de muestreo | 48 kHz (Nyquist 24 kHz) |
| Cuantificación | 16 bits PCM, WAV sin compresión (mono o estéreo; el estéreo se promedia) |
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

## Reproducir todo (tres comandos)

```bash
python simulacion.py    # Fase 2: 40 tonos, ventanas y ruido (figuras 1 a 4)
python fase3.py         # Fase 3: audios reales, Mediciones 1 y 2, estudios (≈ 7 s)
python -m pytest -q     # 21 pruebas unitarias y de las grabaciones reales
```

### Fase 2: simulación

`python simulacion.py` ejecuta las tres pruebas de la Sección 2.3 del artículo y guarda en `figuras/` y `tablas/`:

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

### Fase 3: mediciones con audio real

Las seis grabaciones están en [`audio/`](audio/README.md) y se describen en [`mediciones.json`](mediciones.json) (qué silencio fija el piso de ruido de cada una y qué referencia se usa en la Medición 2). `python fase3.py` genera:

| Salida | Contenido |
| --- | --- |
| `tablas/fase3_medicion1.csv` | Medición 1: FFT (Hann y rectangular), Welch, Butterworth, ΔL y piso, por banda |
| `tablas/fase3_medicion2.csv` | Medición 2: pico por FFT, interpolado, referencia, error y estado |
| `tablas/fase3_estudio_orden.csv` | Estudio: orden del filtro Butterworth de referencia |
| `tablas/fase3_estudio_N.csv` | Estudio: tamaño de bloque N |
| `figuras/fase3_m1_niveles.png` | Medición 1: barras por banda con piso de ruido |
| `figuras/fase3_ventanas.png` | Rectangular frente a Hann con audio real |
| `figuras/fase3_m2_picos.png` | Medición 2: espectro promedio y picos |
| `figuras/fase3_bandas_tiempo.png` | Nivel por banda en el tiempo (mapa de calor) |
| `figuras/fase3_estudios.png` | Estudio de orden del filtro y de N |
| `docs/resultados_fase3.md` | Todas las tablas anteriores en Markdown, listas para el artículo |

**Criterio de la Medición 1:** |ΔL| < 1,5 dB entre la FFT por bloques (Hann) y un banco Butterworth de orden 4 por banda, solo en las bandas **válidas**, es decir, las que superan en 10 dB o más el piso de ruido medido con la grabación de silencio. Las demás bandas están dominadas por el ruido del lugar y no cuentan.

**Criterio de la Medición 2:** el componente de mayor nivel de la FFT de 4096 puntos debe coincidir con la referencia dentro de ±1 componente (±11,7 Hz).

#### Cómo medir el pico con Audacity (Medición 2)

1. Abrir el WAV en Audacity y mezclar a mono: *Tracks → Mix → Mix Stereo Down to Mono*.
2. Seleccionar todo (`Ctrl+A`) y abrir *Analyze → Plot Spectrum*.
3. Configurar: *Algorithm* = Spectrum, *Size* = 4096, *Function* = Hann window, *Axis* = Log frequency.
4. Pasar el cursor sobre el pico más alto y leer **Peak** en la parte inferior de la ventana.
5. Escribir ese valor en `audacity_hz` del audio correspondiente en `mediciones.json` (por ejemplo `"audacity_hz": 140.6`) y volver a ejecutar `python fase3.py`.

Mientras `audacity_hz` sea `null`, el zumbido aparece como **PENDIENTE (falta Audacity)** en consola y en las tablas. El tono de 1 kHz usa como referencia su valor conocido (1000 Hz). Música y tráfico son señales de banda ancha sin un pico dominante claro (ver abajo) y se marcan **NO APLICA**, salvo que se escriba una referencia.

#### Resultados de la Fase 3

Medición 1 (Butterworth de orden 4, ΔL = FFT con Hann − Butterworth):

| Audio | Bandas válidas | máx \|ΔL\| (dB) | Banda que no cumple | máx \|ΔL\| con orden 12 (dB) |
| --- | --- | --- | --- | --- |
| `S3_1khz` | 1 de 8 (1 kHz) | 0,01 | ninguna | 0,01 |
| `S4_zumbido` | 6 de 8 | 2,89 | 8000 Hz | 0,93 |
| `S5_musica` | 5 de 8 | 0,34 | ninguna | 0,15 |
| `S5_trafico` | 5 de 8 | 3,56 | 8000 Hz | 0,88 |

- Con la FFT frente a Welch la diferencia es ≈ 1e−14 dB en las cuatro grabaciones (misma estimación, distinta implementación).
- En zumbido y tráfico, la banda de 8 kHz difiere más de 1,5 dB con el Butterworth de orden 4. La diferencia es negativa (el filtro mide **más** energía) y baja al subir el orden del filtro (tráfico: −8,98, −3,56, −2,21, −1,55 y −0,88 dB con órdenes 2, 4, 6, 8 y 12). La causa es la caída suave del Butterworth, que deja pasar energía de la banda vecina de 4 kHz, entre 17 y 21 dB más intensa en estas grabaciones; la FFT con ventana de Hann rechaza mejor la banda vecina. Es una limitación de la referencia, no de la FFT.
- **Rectangular frente a Hann:** con el tono de 1 kHz, la rectangular suma +8,8 dB y +14,5 dB de fuga espectral en las bandas de 4 y 8 kHz respecto al banco de filtros; con Hann la diferencia es +0,18 y −0,20 dB. En el tráfico, la rectangular se desvía +5,85 dB en la banda de 63 Hz (Hann: −0,33 dB).
- **Tamaño de bloque N:** el máximo \|ΔL\| prácticamente no cambia entre N = 1024 y 16384; N = 4096 da 4 componentes en la banda de 63 Hz (con N = 1024 solo hay uno) con bloques de 85 ms.

Medición 2:

| Audio | FFT (N = 4096) | Interpolado | Referencia | Error | Estado |
| --- | --- | --- | --- | --- | --- |
| `S3_1khz` | 996,1 Hz | 1000,18 Hz | 1000 Hz (valor conocido) | −3,91 Hz (−0,33 componentes) | CUMPLE |
| `S4_zumbido` | 140,6 Hz | 138,75 Hz | Audacity (por medir) | – | PENDIENTE |
| `S5_musica` | 1957,0 Hz | 1962,56 Hz | – | – | NO APLICA |
| `S5_trafico` | 1101,6 Hz | 1100,86 Hz | – | – | NO APLICA |

En música y tráfico, el componente más intenso supera al siguiente (fuera de ±2 componentes) por menos de 0,5 dB y el pico cambia con la resolución (a Δf = 0,73 Hz es 1128,6 Hz en la música y 3133,4 Hz en el tráfico), así que no tiene sentido compararlo con Audacity. En el zumbido la ventaja es de solo 0,7 dB: si Audacity marca el componente vecino de 128,9 Hz, el error respecto a 140,6 Hz quedaría justo en el límite de ±1 componente.

## Animación de las barras

```bash
python animacion.py audio/S5_musica.wav                         # ventana interactiva
python animacion.py audio/S5_musica.wav --inicio 5 --duracion 12 --cada 2 \
                    --guardar figuras/animacion_musica.gif      # GIF de 12 s
python animacion.py --demo --guardar figuras/animacion_demo.gif
```

`--inicio` y `--duracion` recortan el audio (en segundos) y `--cada K` usa un bloque de cada K para que el GIF pese menos. `--ventana rectangular` anima la ventana rectangular.

## Medir otra grabación

```bash
python medicion.py audio/otro.wav --silencio audio/silencio.wav --pico-ref 120.0
```

`--pico-ref` es el pico que indica Audacity. Si aún no hay grabaciones, `python generar_demo.py` crea audios de prueba (`audio/demo_*.wav`, no se suben a GitHub).

## Estructura del repositorio

```
Analizador-de-espectro-por-bandas-TDS115-UES/
├── README.md
├── requirements.txt
├── mediciones.json    configuración de la Fase 3 (audios, silencios, referencias)
├── bandas.py          módulo del analizador: bandas, ventanas, FFT por bloques, dBFS, pico dominante
├── referencias.py     banco Butterworth (SOS) y Welch, para validar
├── simulacion.py      Fase 2: pruebas de la Sección 2.3, figuras y tablas
├── fase3.py           Fase 3: audios reales, Mediciones 1 y 2, estudios, figuras y tablas
├── medicion.py        medición de una sola grabación (línea de comandos)
├── animacion.py       barras animadas con matplotlib
├── generar_demo.py    audios sintéticos de ejemplo
├── tests/             pruebas unitarias y de las grabaciones reales (pytest)
├── audio/             grabaciones WAV de la Fase 3 y su descripción
├── figuras/           gráficas para el artículo
├── tablas/            resultados en CSV
├── docs/              resultados_fase3.md, guion del video y la defensa, y los PDF entregados
└── .github/workflows/ ejecución automática de pruebas y simulaciones
```

## Notas

- Los niveles son relativos a la escala completa (dBFS), no son presiones sonoras calibradas. Una senoidal de escala completa da −3,01 dBFS.
- Las grabaciones son estéreo y se promedian a mono: el análisis, el banco Butterworth y Welch usan el mismo mono, así que la comparación es consistente. Con canales poco correlacionados (zumbido, música y tráfico) la potencia del mono queda entre 3,4 y 3,7 dB por debajo de la potencia media de los dos canales (≈ −3 dB es lo esperado al promediar canales no correlacionados); en el tono es −0,16 dB.
- La señal 5 (música y tráfico) no tiene silencio propio; el piso de ruido es el más alto de los silencios 3 y 4, por banda. Esto solo decide qué bandas son válidas.
- Proyecto educativo; no es un sonómetro certificado.
