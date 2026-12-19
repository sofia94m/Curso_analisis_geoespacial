# -*- coding: utf-8 -*-
"""
01_geoestadistica.py   -  Diapositivas 347-390 (Geostatistics, Kriging, Gaussian Processes)  |  Libro: cap. 14 (Kriging con Python) y cap. 15 (GP con Python)

Sigue los pasos de la diapositiva 354 y las figuras de las diapositivas 356-363 y 380-389:
  1. (354, paso 1) quitar la tendencia            -> aquí: tendencia lineal con la elevación (actividad del cap. 14)
  2. (356-357) variograma experimental: nube de pares y promedios por intervalos de distancia
  3. (358-361) modelos de variograma (esférico, exponencial, gaussiano) y parámetros: rango, sill, nugget
  4. (362-363) kriging ordinario: superficie interpolada y MAPA DE VARIANZA de la predicción
  5. (353)     IDW (potencia 2, 15 vecinos) como línea base determinista
  6. (365, 380-389) proceso gaussiano: Y = mu + w(s) + e;  K = sigma^2 * RBF(l) + ruido;  hiperparámetros, predicción con incertidumbre
Variable: rec = quemas/T (proporción de años del periodo con área quemada), por celda.
Nota: rango_practico_equivalente_km = longitud de escala x factor (2,45 RBF; 2,74 Matern 1,5; 3,0 Matern 0,5), es decir la distancia a la que la correlación
cae a 0,05; sirve solo para comparar la escala del GP con el rango del variograma (equivalencia longitud de escala <-> rango del cap. 15).
Se ajusta con una MUESTRA de celdas (como el libro) y se valida con las celdas restantes.

Uso:   python 01_geoestadistica.py                       (complejo piloto, ambos periodos)
       python 01_geoestadistica.py "Chingaza"           (otro complejo)
Requiere: numpy pandas scipy matplotlib scikit-learn scikit-gstat   (pip install scikit-gstat)
"""
import sys, warnings
import numpy as np, pandas as pd
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy.spatial import cKDTree
from scipy.spatial.distance import pdist
from sklearn.gaussian_process import GaussianProcessRegressor
from sklearn.gaussian_process.kernels import RBF, Matern, WhiteKernel, ConstantKernel as C
import skgstat as skg
import comun as cm
warnings.filterwarnings("ignore")

TEMA = "01_geoestadistica"
N_ENTRENA = 1500      # celdas usadas para variograma y kriging (muestra)
N_GP = 800            # celdas usadas por el GP exacto (costo O(n^3), cap. 15)
N_LAGS = 15           # intervalos de distancia del variograma experimental
MAXLAG_KM = 30.0      # distancia máxima del variograma (km); se recorta a la mitad de la distancia máxima si el complejo es pequeño
MODELOS_VARIOGRAMA = ["spherical", "exponential", "gaussian"]   # diapositivas 358-359

def rmse(a, b): return float(np.sqrt(np.mean((a - b) ** 2)))
def mae(a, b):  return float(np.mean(np.abs(a - b)))

def idw(xy_tr, y_tr, xy_te, k=15, p=2):
    """Diapositiva 353: IDW con k vecinos y potencia p."""
    dist, ix = cKDTree(xy_tr).query(xy_te, k=k); dist = np.maximum(dist, 1e-9); w = 1.0 / dist ** p
    return (w * y_tr[ix]).sum(1) / w.sum(1)

def kriging_ordinario(V, xy_te):
    """Kriging ordinario local (15 vecinos dentro del rango). Donde no hay ningún vecino dentro del rango se usa la media y la varianza = sill."""
    ok = skg.OrdinaryKriging(V, min_points=1, max_points=15, mode="exact")
    z = np.asarray(ok.transform(xy_te[:, 0], xy_te[:, 1])); s2 = np.asarray(ok.sigma); falta = np.isnan(z)
    if falta.any():
        print(f"   aviso: {falta.sum()} celdas ({100*falta.mean():.1f} %) sin vecinos dentro del rango; se usa la media del entrenamiento")
        z[falta] = np.nanmean(V.values); s2[falta] = V.describe()["sill"]
    return z, s2

def variograma(xy, y, modelo="spherical", maxlag=None):
    return skg.Variogram(xy, y, model=modelo, n_lags=N_LAGS, maxlag=maxlag, normalize=False, fit_method="trf")

def parametros(V):
    d = V.describe()
    return dict(rango_km=float(d["effective_range"]), sill=float(d["sill"]), nugget=float(d["nugget"]),
                sill_parcial=float(d["sill"] - d["nugget"]), rmse_ajuste=float(V.rmse))

def fig_variograma(xy, y, Vs, titulo, nombre):
    """Diapositivas 356-361: nube de pares + promedios + modelos ajustados."""
    rng = np.random.default_rng(cm.SEMILLA); n = len(y); ia = rng.integers(0, n, 60000); ib = rng.integers(0, n, 60000); m = ia != ib
    dist = np.sqrt(((xy[ia[m]] - xy[ib[m]]) ** 2).sum(1)); sv = 0.5 * (y[ia[m]] - y[ib[m]]) ** 2
    maxlag = float(Vs["spherical"].bins.max())
    f, ax = plt.subplots(1, 3, figsize=(17, 4.8))
    ax[0].scatter(dist[dist < maxlag], sv[dist < maxlag], s=3, c="gray", alpha=.25); ax[0].set_ylim(0, np.quantile(sv, .995))
    ax[0].set_title("Nube de pares (semivarianza)"); ax[0].set_xlabel("Distancia entre pares de celdas (km)"); ax[0].set_ylabel("(z2 - z1)² / 2")
    V = Vs["spherical"]; ax[1].scatter(dist[dist < maxlag], sv[dist < maxlag], s=3, c="lightgray", alpha=.25)
    ax[1].plot(V.bins, V.experimental, "o", c="red"); ax[1].set_ylim(0, max(V.experimental) * 1.6)
    ax[1].set_title("Variograma experimental (promedios por intervalo)"); ax[1].set_xlabel("Distancia (km)")
    h = np.linspace(0, maxlag, 200)
    ax[2].plot(V.bins, V.experimental, "o", c="k", ms=4, label="experimental")
    for mod, col in zip(MODELOS_VARIOGRAMA, ["tab:red", "tab:green", "tab:blue"]):
        Vm = Vs[mod]; ax[2].plot(h, [Vm.fitted_model(t) for t in h], c=col, label=f"{mod} (RMSE {Vm.rmse:.4f})")
    p = parametros(V); ax[2].axhline(p["sill"], ls=":", c="gray"); ax[2].axvline(p["rango_km"], ls=":", c="gray")
    ax[2].set_title(f"Modelos | esférico: rango {p['rango_km']:.1f} km, sill {p['sill']:.4f}, nugget {p['nugget']:.4f}", fontsize=10)
    ax[2].set_xlabel("Distancia (km)"); ax[2].set_ylabel("Semivarianza"); ax[2].legend(fontsize=8)
    f.suptitle(titulo); cm.guardar_fig(f, TEMA, nombre)

def mapa(ax, xy, v, titulo, cmap="YlOrRd", vmin=None, vmax=None):
    s = ax.scatter(xy[:, 0], xy[:, 1], c=v, s=2.5, marker="s", cmap=cmap, vmin=vmin, vmax=vmax); ax.set_title(titulo, fontsize=10)
    ax.set_aspect("equal"); ax.set_xticks([]); ax.set_yticks([]); plt.colorbar(s, ax=ax, shrink=.7)

def correr(complejo, periodo, d):
    p = cm.piloto(d, periodo, complejo); rng = np.random.default_rng(cm.SEMILLA)
    xy = np.c_[p["x"].values, p["y"].values] / 1000.0; y = p["rec"].values; elev = p["elev_media_z"].values
    n = len(p); ix = rng.permutation(n); itr = ix[:min(N_ENTRENA, n // 2)]; ite = np.setdiff1d(np.arange(n), itr)
    print(f"\n=== {complejo} | {periodo} | {n} celdas | entrenamiento {len(itr)} | validación {len(ite)} | % celdas con quema = {100*(y>0).mean():.1f}")
    etiqueta = f"{complejo} {periodo}"; ruta = cm.seguro(complejo) + "_" + periodo
    out = {}
    # ---- pasos 2-3: variograma (sobre la variable original) y comparación de modelos
    with cm.Cronometro(f"variogramas {periodo}", TEMA):
        maxlag = min(MAXLAG_KM, float(pdist(xy[itr]).max()) / 2.0)
        Vs = {m: variograma(xy[itr], y[itr], m, maxlag) for m in MODELOS_VARIOGRAMA}
    fig_variograma(xy[itr], y[itr], Vs, f"Variograma de la recurrencia (quemas/T) | {etiqueta}", f"variograma_{ruta}.png")
    tp = pd.DataFrame([dict(complejo=complejo, periodo=periodo, variable="rec (original)", modelo=m, **parametros(Vs[m])) for m in MODELOS_VARIOGRAMA])
    # ---- paso 1 y 5: tendencia con elevación, variograma de los residuos
    A = np.c_[np.ones(len(itr)), elev[itr]]; beta = np.linalg.lstsq(A, y[itr], rcond=None)[0]
    tend = lambda e: beta[0] + beta[1] * e; res_tr = y[itr] - tend(elev[itr])
    with cm.Cronometro(f"variograma de residuos {periodo}", TEMA):
        VR = variograma(xy[itr], res_tr, "spherical")
    tp = pd.concat([tp, pd.DataFrame([dict(complejo=complejo, periodo=periodo, variable="residuo de la tendencia con elevación", modelo="spherical", **parametros(VR))])])
    tp.to_csv(f"{cm.carpeta_salida(TEMA)}/parametros_variograma_{ruta}.csv", index=False, encoding="utf-8-sig")
    # ---- predicciones en las celdas de validación
    with cm.Cronometro(f"kriging {periodo}", TEMA):
        z_ok, v_ok = kriging_ordinario(Vs["spherical"], xy[ite])
        z_rk_r, v_rk = kriging_ordinario(VR, xy[ite]); z_rk = tend(elev[ite]) + z_rk_r
        z_idw = idw(xy[itr], y[itr], xy[ite]); z_med = np.full(len(ite), y[itr].mean())
    clip = lambda z: np.clip(z, 0, 1)
    met = [dict(complejo=complejo, periodo=periodo, metodo=m, RMSE=rmse(clip(z), y[ite]), MAE=mae(clip(z), y[ite]),
                r_pearson=float(np.corrcoef(clip(z), y[ite])[0, 1]) if np.std(z) > 0 else np.nan, n_validacion=len(ite))
           for m, z in [("media (sin modelo)", z_med), ("IDW p=2, 15 vecinos", z_idw), ("Kriging ordinario (esférico)", z_ok), ("Kriging con tendencia (elevación)", z_rk)]]
    # ---- GP exacto (cap. 15) sobre una submuestra
    ig = itr[:N_GP]; ysd = y[ig].std(); Xg = (xy - xy.mean(0)); gp_res = []
    kernels = {"RBF (= variograma gaussiano)": C(1.0, (1e-3, 1e3)) * RBF(10.0, (0.5, 200)) + WhiteKernel(0.1, (1e-5, 1)),
               "Matern 1.5 (~ esférico)":      C(1.0, (1e-3, 1e3)) * Matern(10.0, (0.5, 200), nu=1.5) + WhiteKernel(0.1, (1e-5, 1)),
               "Matern 0.5 (= exponencial)":   C(1.0, (1e-3, 1e3)) * Matern(10.0, (0.5, 200), nu=0.5) + WhiteKernel(0.1, (1e-5, 1))}
    gps = {}
    for nom, k in kernels.items():
        with cm.Cronometro(f"GP {nom} {periodo}", TEMA):
            gp = GaussianProcessRegressor(k, normalize_y=True, n_restarts_optimizer=1, random_state=cm.SEMILLA).fit(Xg[ig], y[ig])
        mu, sd = gp.predict(Xg[ite], return_std=True); gps[nom] = (gp, mu, sd); kf = gp.kernel_
        k1, k2 = kf.k1, kf.k2   # k1 = C*kernel, k2 = White
        ls = float(k1.k2.length_scale); fac = {"RBF": 2.45, "Matern 1.5": 2.74, "Matern 0.5": 3.0}[nom.split(" (")[0]]
        gp_res.append(dict(complejo=complejo, periodo=periodo, kernel=nom, longitud_escala_km=ls, rango_practico_equivalente_km=ls * fac,
                           varianza_senal_normalizada=float(k1.k1.constant_value), varianza_ruido_normalizada=float(k2.noise_level),
                           sd_y_muestra=float(ysd), log_verosimilitud_marginal=float(gp.log_marginal_likelihood_value_), n_entrenamiento=len(ig)))
        met.append(dict(complejo=complejo, periodo=periodo, metodo=f"GP {nom}", RMSE=rmse(clip(mu), y[ite]), MAE=mae(clip(mu), y[ite]),
                        r_pearson=float(np.corrcoef(clip(mu), y[ite])[0, 1]) if np.std(mu) > 0 else np.nan, n_validacion=len(ite)))
    pd.DataFrame(gp_res).to_csv(f"{cm.carpeta_salida(TEMA)}/gp_hiperparametros_{ruta}.csv", index=False, encoding="utf-8-sig")
    pd.DataFrame(met).to_csv(f"{cm.carpeta_salida(TEMA)}/metricas_validacion_{ruta}.csv", index=False, encoding="utf-8-sig")
    # ---- figuras: superficie, varianza del kriging (diap. 362-363) y GP con incertidumbre (diap. 387-389)
    mejor = max(gps, key=lambda k: gps[k][0].log_marginal_likelihood_value_); gp, mu, sd = gps[mejor]
    f, ax = plt.subplots(2, 3, figsize=(17, 10)); vmax = float(np.quantile(y, .995)) or 1.0
    mapa(ax[0, 0], xy, y, "Observado (quemas/T)", vmax=vmax); mapa(ax[0, 1], xy[ite], clip(z_ok), "Kriging ordinario (validación)", vmax=vmax)
    mapa(ax[0, 2], xy[ite], v_ok, "Varianza de la predicción del kriging", cmap="Reds")
    mapa(ax[1, 0], xy[ite], clip(z_rk), "Kriging con tendencia (elevación)", vmax=vmax); mapa(ax[1, 1], xy[ite], clip(mu), f"GP: {mejor}", vmax=vmax)
    mapa(ax[1, 2], xy[ite], sd, "GP: desviación estándar predictiva", cmap="Reds"); f.suptitle(f"Superficies | {etiqueta}")
    cm.guardar_fig(f, TEMA, f"superficies_{ruta}.png")
    f, ax = plt.subplots(figsize=(6.5, 6)); ax.scatter(y[ite], clip(z_ok), s=3, alpha=.25, label="Kriging ordinario"); ax.scatter(y[ite], clip(mu), s=3, alpha=.25, label="GP")
    ax.plot([0, vmax], [0, vmax], "k--"); ax.set_xlabel("Observado"); ax.set_ylabel("Predicho"); ax.legend(); ax.set_title(f"Validación en celdas no usadas | {etiqueta}")
    cm.guardar_fig(f, TEMA, f"validacion_{ruta}.png")
    print(tp[["modelo", "variable", "rango_km", "sill", "nugget"]].round(4).to_string(index=False)); print(pd.DataFrame(met)[["metodo", "RMSE", "MAE", "r_pearson"]].round(4).to_string(index=False))
    print(pd.DataFrame(gp_res)[["kernel", "longitud_escala_km", "log_verosimilitud_marginal"]].round(3).to_string(index=False))

if __name__ == "__main__":
    complejo = sys.argv[1] if len(sys.argv) > 1 else cm.COMPLEJO_PILOTO
    with cm.Cronometro("lectura de la tabla", TEMA): d = cm.cargar_modelo()
    for per in cm.PERIODOS:
        with cm.Cronometro(f"TOTAL {complejo} {per}", TEMA): correr(complejo, per, d)
