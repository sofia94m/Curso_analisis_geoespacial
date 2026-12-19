# Scripts del curso – piloto Cruz Verde – Sumapaz

Cada script reproduce el código de las diapositivas (347–390 y las demás) y del libro guía, con tus datos y tu universo S33. No agregan métodos nuevos.

| Script | Diapositivas | Capítulo | Qué entrega |
|---|---|---|---|
| `01_geoestadistica.py` | 347–390 | 14, 15 | variograma (nube, experimental, esférico/exponencial/gaussiano), kriging ordinario y con tendencia, mapa de varianza, IDW, GP con kernels RBF/Matérn, validación con celdas no usadas |
| `02_clustering.py` | 186–209 | 08 | jerárquico (cofenética, silhouette, dendrograma), K-means (codo, silhouette) sobre los complejos; Ward con y sin restricción espacial KNN15 en el piloto |
| `03_patron_puntos.py` | 151–190 | 03 | cuadrantes (chi²), KDE, funciones G y F con envolvente, DBSCAN con 3 combinaciones |
| `04_glm_comparacion.py` | 210–234 | 04 | logística/binomial (= M1), Poisson, binomial negativa, zero-inflated NB; AIC, AUC, sobredispersión, I de Moran de residuos |
| `05_gwr_mgwr.py` | 306–317 | 13 | OLS, GWR (ancho de banda único) y MGWR; mapas de coeficientes; R² local; número de condición |
| `06_regresion_espacial_SAR.py` | 277–287, 318–326 | 09, 10 | OLS con diagnóstico LM, SLX, SAR y SEM con W de 8 vecinos |
| `07_car_inla.R` | 328–345 | 11, 12_CAR | base, iid, ICAR (besag), BYM, Leroux (generic1) y tu BYM2; WAIC, DIC, Moran de residuos |

## Cómo correrlos

1. Copia esta carpeta a `E:\Análisis_geoespacial\1.MODELO_FINAL\scripts_curso\`.
2. Revisa las rutas al inicio de `comun.py`. Por defecto busca, dentro de `E:\Análisis_geoespacial\1.MODELO_FINAL`:
   `tabla_modelo_k17_grupos.csv.gz`, la carpeta `cicatrices\` y la carpeta `ventanas\` (con `indice.csv` y los `.wkt`). La salida va a `salida_curso\`.
3. Miniforge Prompt:
   ```
   conda activate paramo
   cd /d E:\Análisis_geoespacial\1.MODELO_FINAL\scripts_curso
   pip install -r requisitos.txt
   python correr_todo.py
   ```
   Corre los seis scripts de Python en orden (01, 02, 03, 04, 06, 05) y anota los tiempos en `salida_curso\tiempos.csv`. Si uno falla, sigue con el siguiente y deja el error en `salida_curso\errores.txt`.
   Cada script se puede correr solo, por ejemplo: `python 01_geoestadistica.py "Chingaza"`.
4. En RStudio, para CAR (ver cabecera de `07_car_inla.R`): primero `source()` de tus tres scripts, luego `comparar_car(r, "Cruz Verde - Sumapaz", "2000-2011")`. Si el tiempo apremia, `modelos = c("base","iid","icar")`.
5. Comprime la carpeta `salida_curso` y envíala (y el mensaje de error completo si algo falló).

## Parámetros que puedes cambiar
- Complejo: primer argumento de cada script (`python 03_patron_puntos.py "Chingaza" 99`).
- `03`: número de simulaciones (99 por defecto; la diapositiva usa el valor por defecto de pointpats, 9999, mucho más lento).
- `05`: tamaño de la muestra (800 por defecto, ≈5 min por periodo; 1500 puede tardar de 15 a 30 min por periodo). Variable de entorno `N_GWR` para `correr_todo.py`.
- `06`: tamaño de la muestra (3000 por defecto).
- `01`: `N_ENTRENA` (1500 celdas para el variograma y el kriging) y `N_GP` (800 para el GP exacto) al inicio del script.

## Decisiones tomadas (para decirlas con transparencia en la exposición)
- Variable de la geoestadística: `rec = quemas / T` por celda. Para GWR y SAR: `log(quemas + 1)` con respuesta gaussiana, como en los capítulos 13 y 10 del libro.
- Universo y estandarización: idénticos a `preparar_final.R` (S33, frac_natural ≥ 0,5, covariables estandarizadas con los dos periodos juntos).
- GWR, SAR y GP se ajustan con muestras de celdas (como el libro); el kriging se valida con las celdas no usadas.
- `rango_practico_equivalente_km` (GP) es una conversión mía (distancia a la que la correlación cae a 0,05) para comparar con el rango del variograma.
- `07_car_inla.R` no se pudo probar (sin R ni INLA en el entorno donde se escribió).

## Versiones con los 33 complejos
- `04b_glm_todos.py`: GLM (logística, Poisson, NB, ZINB) con los 33 complejos juntos, un modelo por periodo (como el cap. 04 del libro). La I de Moran usa vecinos solo dentro de cada complejo.
- `05b_gwr_mgwr_todos.py`: GWR/MGWR con una muestra repartida entre los 33 complejos (mínimo 10 celdas por complejo y el resto en proporción al tamaño; decisión mía, el libro no lo especifica). Responde cómo cambian los coeficientes ENTRE páramos.
- `correr_todos.py`: corre 04b, luego 04, 06, 01 y 03 por complejo (03 solo con >= 200 cicatrices en cada periodo), luego 05b y al final 05 por complejo. Se puede interrumpir y relanzar (salta lo ya hecho). `set INCLUIR_05=0` omite GWR/MGWR.
- 06 (SAR/SEM) queda por complejo: con 33 juntos la matriz W no es viable con el método usado.
