# -*- coding: utf-8 -*-
"""
03_patron_puntos.py  -  Diapositivas 151-190 (Patrón de puntos) | Libro: cap. 03 (Point Pattern)

Reproduce el código de las diapositivas con los centroides de las cicatrices de quema del complejo piloto, por periodo:
  - Estadística de cuadrantes (diap. 170-171): QStatistic + prueba chi2
  - Densidad de kernel, KDE (diap. 174-176)
  - Función G de Ripley (diap. 183-184) y función F de Ripley (diap. 185): distance_statistics.g_test / f_test con envolvente de simulaciones
  - DBSCAN con tres combinaciones (eps, min_samples) (diap. 187-190; actividad del cap. 03), reportando grupos y % de ruido
La K/L de Ripley (diap. 182) ya está en tu patron_puntos.R: aquí no se repite.
Ventana de observación: el polígono del complejo (ventanas/*.wkt, EPSG:9377), simplificado a 100 m para que las simulaciones sean rápidas.
Uso:  python 03_patron_puntos.py [complejo] [n_simulaciones]      (por defecto 99 simulaciones; la diapositiva usa el valor por defecto de pointpats, 9999)
"""
import os, sys, warnings
import numpy as np, pandas as pd
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from shapely import wkt
from sklearn.cluster import DBSCAN
from pointpats import distance_statistics, QStatistic
import comun as cm
warnings.filterwarnings("ignore")
TEMA = "03_patron_puntos"
COMBOS_DBSCAN = [(500, 10), (1000, 20), (2000, 40)]      # (eps en metros, min_samples)

def leer_puntos(complejo):
    f = os.path.join(cm.RUTA_CICATRICES, cm.seguro(complejo) + ".csv.gz"); c = pd.read_csv(f)
    return c

def leer_ventana(complejo):
    idx = pd.read_csv(os.path.join(cm.RUTA_VENTANAS, "indice.csv"), encoding="utf-8-sig"); fila = idx[idx["complejo"] == complejo]
    if fila.empty: raise SystemExit(f"{complejo} no está en ventanas/indice.csv")
    g = wkt.loads(open(os.path.join(cm.RUTA_VENTANAS, fila["archivo"].iloc[0]), encoding="utf-8").read()); return g.simplify(100)

def correr(complejo, nsim):
    c = leer_puntos(complejo); ventana = leer_ventana(complejo); res = []
    for per in cm.PERIODOS:
        a, b = map(int, per.split("-")); p = c[(c["anio"] >= a) & (c["anio"] <= b)]; xy = p[["x", "y"]].values.astype(float); n = len(xy)
        print(f"\n=== {complejo} | {per} | {n} cicatrices | ventana {ventana.area/1e4:,.0f} ha"); nombre = f"{cm.seguro(complejo)}_{per}"
        if n < 30: print("   muy pocos puntos"); continue
        # --- cuadrantes (diap. 171)
        with cm.Cronometro(f"cuadrantes {per}", TEMA):
            q = QStatistic(xy, nx=10, ny=10); rnd = np.c_[np.random.default_rng(1).uniform(xy[:, 0].min(), xy[:, 0].max(), n), np.random.default_rng(2).uniform(xy[:, 1].min(), xy[:, 1].max(), n)]
            q0 = QStatistic(rnd, nx=10, ny=10)
        # --- KDE (diap. 176)
        f, ax = plt.subplots(figsize=(7, 9)); ax.plot(*ventana.geoms[0].exterior.xy, c="lightgray", lw=.5) if hasattr(ventana, "geoms") else None
        for g in getattr(ventana, "geoms", [ventana]): ax.plot(*g.exterior.xy, c="gray", lw=.6)
        try:
            import seaborn as sbn; sbn.kdeplot(x=xy[:, 0], y=xy[:, 1], n_levels=30, fill=True, alpha=.55, cmap="viridis_r", ax=ax)
        except ImportError: ax.hexbin(xy[:, 0], xy[:, 1], gridsize=60, cmap="viridis_r", mincnt=1)
        ax.scatter(xy[:, 0], xy[:, 1], s=1, c="k", alpha=.3); ax.set_aspect("equal"); ax.set_axis_off(); ax.set_title(f"KDE de cicatrices | {complejo} {per} | n = {n}")
        cm.guardar_fig(f, TEMA, f"kde_{nombre}.png")
        # --- G y F (diap. 183-185)
        with cm.Cronometro(f"G de Ripley {per} ({nsim} simulaciones)", TEMA):
            g_test = distance_statistics.g_test(xy, support=40, keep_simulations=True, hull=ventana, n_simulations=nsim)
        with cm.Cronometro(f"F de Ripley {per} ({nsim} simulaciones)", TEMA):
            f_test = distance_statistics.f_test(xy, support=40, keep_simulations=True, hull=ventana, n_simulations=nsim)
        f, axs = plt.subplots(1, 2, figsize=(13, 4.8))
        for ax, tst, nom, txt in [(axs[0], g_test, "G", "por encima de la envolvente → agrupado"), (axs[1], f_test, "F", "por debajo de la envolvente → agrupado")]:
            ax.plot(tst.support, tst.simulations.T, color="k", alpha=.01); ax.plot(tst.support, np.median(tst.simulations, axis=0), color="cyan", label="mediana simulada")
            lo, hi = np.percentile(tst.simulations, [2.5, 97.5], axis=0); ax.fill_between(tst.support, lo, hi, color="gray", alpha=.3, label="banda 95 % (CSR)")
            ax.plot(tst.support, tst.statistic, color="red", label="observada"); ax.set_xlabel("distancia (m)"); ax.set_title(f"Función {nom} | {txt}", fontsize=10); ax.legend()
        f.suptitle(f"{complejo} {per} | n = {n}"); cm.guardar_fig(f, TEMA, f"G_F_{nombre}.png")
        # --- DBSCAN (diap. 190)
        filas = []
        f, axs = plt.subplots(1, len(COMBOS_DBSCAN), figsize=(6 * len(COMBOS_DBSCAN), 7))
        for ax, (eps, ms) in zip(axs, COMBOS_DBSCAN):
            lab = DBSCAN(eps=eps, min_samples=ms).fit(xy).labels_; ng = len(set(lab)) - (1 if -1 in lab else 0); ruido = 100 * (lab == -1).mean()
            filas.append(dict(complejo=complejo, periodo=per, eps_m=eps, min_samples=ms, grupos=ng, pct_ruido=round(ruido, 1)))
            ax.scatter(xy[lab == -1, 0], xy[lab == -1, 1], s=1, c="lightgray"); ax.scatter(xy[lab >= 0, 0], xy[lab >= 0, 1], s=3, c=lab[lab >= 0], cmap="tab20")
            ax.set_aspect("equal"); ax.set_axis_off(); ax.set_title(f"eps = {eps} m, min_samples = {ms}\n{ng} grupos, {ruido:.1f} % ruido", fontsize=10)
        cm.guardar_fig(f, TEMA, f"dbscan_{nombre}.png"); db = pd.DataFrame(filas); db.to_csv(f"{cm.carpeta_salida(TEMA)}/dbscan_{nombre}.csv", index=False, encoding="utf-8-sig"); print(db.to_string(index=False))
        dG = g_test.statistic - np.median(g_test.simulations, axis=0); dF = f_test.statistic - np.median(f_test.simulations, axis=0)
        res.append(dict(complejo=complejo, periodo=per, n=n, quadrat_chi2_p_observado=q.chi2_pvalue, quadrat_chi2_p_aleatorio=q0.chi2_pvalue,
                        G_max_dif_sobre_mediana=float(dG.max()), G_distancia_max_dif_m=float(g_test.support[int(dG.argmax())]),
                        F_max_dif_bajo_mediana=float(dF.min()), F_distancia_max_dif_m=float(f_test.support[int(dF.argmin())]),
                        G_sobre_banda95_algun_soporte=bool((g_test.statistic > np.percentile(g_test.simulations, 97.5, axis=0)).any()),
                        F_bajo_banda95_algun_soporte=bool((f_test.statistic < np.percentile(f_test.simulations, 2.5, axis=0)).any()), n_simulaciones=nsim))
        print(pd.DataFrame(res).iloc[-1].to_string())
    pd.DataFrame(res).to_csv(f"{cm.carpeta_salida(TEMA)}/resumen_puntos_{cm.seguro(complejo)}.csv", index=False, encoding="utf-8-sig")

if __name__ == "__main__":
    complejo = sys.argv[1] if len(sys.argv) > 1 else cm.COMPLEJO_PILOTO; nsim = int(sys.argv[2]) if len(sys.argv) > 2 else 99
    correr(complejo, nsim)
