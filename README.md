# Optimización de rutas durante el Black Friday

Experimento académico sobre rutas de reparto de un vehículo que sale del depósito, visita todos los clientes una vez y vuelve al depósito. El objetivo es minimizar el tiempo total de recorrido en un problema del viajante (TSP) con datos sintéticos.

Se compara la programación lineal entera mixta (MILP), con cortes iterativos para eliminar subciclos, frente al recocido simulado (SA) con movimientos 2-opt. Se evalúan instancias de 5, 10, 15 y 20 clientes con las semillas 42, 43 y 44, y cinco repeticiones de SA por instancia. El análisis de sensibilidad usa la semilla 42 y aplica penalizaciones adicionales del 0 %, 50 %, 100 % y 200 % a los cruces del corredor central.

## Reproducir los experimentos

Desde una terminal con Python 3.14 y Git:

```bash
git clone https://github.com/layomoreno/Optimizaci-n-de-rutas.git
cd Optimizaci-n-de-rutas
python3 -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements.txt
python experimento.py
```

En PowerShell, crea el entorno con `py -3.14 -m venv .venv` y actívalo con `.venv\Scripts\Activate.ps1`. El script genera los datos de manera reproducible y actualiza `resultados/`. Los tiempos de cálculo dependen del equipo y de las versiones de las bibliotecas.

## Datos y resultados

| Archivo | Contenido |
| --- | --- |
| [`resultados/coordenadas.csv`](resultados/coordenadas.csv) | Coordenadas sintéticas en kilómetros, organizadas por tamaño, semilla y nodo. El nodo 0 es el depósito. |
| [`resultados/corridas.csv`](resultados/corridas.csv) | Costos, tiempos, secuencias de visita y brechas por corrida frente al óptimo de la misma instancia. |
| [`resultados/sensibilidad.csv`](resultados/sensibilidad.csv) | Costos y cambios de ruta al variar la congestión. |
| [`resultados/resumen.csv`](resultados/resumen.csv) | Costos medios, tiempos medianos, brechas y número de óptimos de SA por tamaño. |
| [`resultados/entorno.txt`](resultados/entorno.txt) | Versiones y plataforma de la ejecución publicada. |
| [`matriz_literatura.csv`](matriz_literatura.csv) | Referencias y alcance de la consulta bibliográfica. |

SA alcanzó el óptimo en 38 de 60 corridas. Con 20 clientes, su brecha media fue de 1,29 % y la máxima fue de 7,94 %.

Gráficas de [brecha media](resultados/brechas.png), [tiempos de ejecución](resultados/tiempos.png), [sensibilidad a la congestión](resultados/sensibilidad.png), [ruta sin congestión](resultados/ruta_g0.png) y [ruta con congestión adicional del 200 %](resultados/ruta_g2.png).
