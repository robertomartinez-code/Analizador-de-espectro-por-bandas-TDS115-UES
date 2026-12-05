# Grabaciones de la Fase 3

Formato: WAV estéreo, 48 kHz, 16 bits, sin compresión. `bandas.leer_wav` promedia
los dos canales a mono antes de analizar (equivale a *Tracks → Mix → Mix Stereo Down to Mono* en Audacity).

| Archivo | Contenido | Duración | Pico [dBFS] (canal más alto) |
| --- | --- | --- | --- |
| `S3_1khz.wav` | Tono de 1 kHz (señal 3) | 30,3 s | -25,7 |
| `S3_silencio.wav` | Silencio del lugar de la señal 3 (piso de ruido) | 10,3 s | -39,5 |
| `S4_zumbido.wav` | Zumbido de equipo (señal 4) | 30,2 s | -31,6 |
| `S4_silencio.wav` | Silencio del lugar de la señal 4 (piso de ruido) | 10,3 s | -50,0 |
| `S5_musica.wav` | Música (señal 5) | 30,3 s | -0,4 |
| `S5_trafico.wav` | Tráfico vehicular (señal 5) | 30,2 s | -2,2 |

La señal 5 no tiene un silencio propio: para el piso de ruido se usa, banda por
banda, el más alto de los dos silencios disponibles (criterio conservador).
Si existe un silencio grabado en el mismo lugar que `S5_*`, cámbielo en
`mediciones.json`.

Ninguna grabación está saturada (el pico más alto es -0,4 dBFS).

> Completar con el equipo: lugar, fecha, micrófono o celular usado y distancia a
> la fuente de cada grabación (se pide en la sección Métodos del artículo).
