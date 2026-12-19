# -*- coding: utf-8 -*-
"""
05_gwr_mgwr.py  -  Diapositivas 306-317 (GWR) | Libro: cap. 13 (GWR y MGWR)

Sigue el cap. 13 tal como está: respuesta gaussiana log(conteo + 1) (el libro usa log(lands_rec + 1)), covariables estandarizadas, coordenadas en metros,
  - OLS global de referencia
  - GWR con ancho de banda ÚNICO, adaptativo (k vecinos), kernel bisquare, ancho de banda elegido minimizando AICc (Sel_BW)   [diap. 310, 315]
  - MGWR: un ancho de banda por covariable (diap. 310)
  - Diagnósticos del libro: R2 local, AICc, número de condición local (umbral 30), significancia de coeficientes con corrección por pruebas múltiples (filter_tvals)
Como el libro, se trabaja con una MUESTRA de celdas (GWR es O(n^2)): N_MUESTRA celdas al azar del complejo piloto.
Uso:  python 05_gwr_mgwr.py [complejo] [n_muestra]            (por defecto 800 ≈ 5 min por periodo; 1500 puede tardar 15-30 min por periodo)
Requiere: mgwr, statsmodels, matplotlib   (pip install mgwr)
"""
import sys, warnings
import numpy as np, pandas as pd
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
np.float = float   # parche de compatibilidad que usa el propio libro (cap. 13)
import statsmodels.api as sm
from mgwr.gwr import GWR, MGWR
from mgwr.sel_bw import Sel_BW
from mgwr.utils import compare_surfaces
import comun as cm
warnings.filterwarnings("ignore")
TEMA = "05_gwr_mgwr"
ZC = [v + "_z" for v in cm.PRED]

def correr(complejo, n_muestra):
    d = cm.cargar_modelo(); filas, coefs = [], []
    for per in cm.PERIODOS:
        p = cm.piloto(d, per, complejo); s = p.sample(n=min(n_muestra, len(p)), random_state=cm.SEMILLA).reset_index(drop=True)
        coords = s[["x", "y"]].values; y = np.log(s["quemas"].values + 1).reshape(-1, 1); X = s[ZC].values; nombres = ["Intercepto"] + [v for v in cm.PRED]
        print(f"\n=== {complejo} | {per} | muestra {len(s)} de {len(p)} celdas")
        ols = sm.OLS(y, sm.add_constant(X)).fit(); filas.append(dict(complejo=complejo, periodo=per, modelo="OLS", ancho_banda="global", AICc=float(ols.aic + 2 * (X.shape[1] + 1) * (X.shape[1] + 2) / (len(y) - X.shape[1] - 2)), R2=float(ols.rsquared), R2_aj=float(ols.rsquared_adj)))
        with cm.Cronometro(f"GWR ancho de banda único {per}", TEMA):
            bw = Sel_BW(coords, y, X, kernel="bisquare", fixed=False).search(criterion="AICc"); g = GWR(coords, y, X, bw, kernel="bisquare", fixed=False).fit()
        filas.append(dict(complejo=complejo, periodo=per, modelo="GWR (bisquare, adaptativo)", ancho_banda=f"{int(bw)} vecinos", AICc=float(g.aicc), R2=float(g.R2), R2_aj=float(g.adj_R2)))
        print(f"   GWR: {int(bw)} vecinos | AICc {g.aicc:.1f} (OLS {ols.aic:.1f} AIC) | R2 {g.R2:.3f}")
        # significancia con corrección por pruebas múltiples y número de condición local (cap. 13)
        filt = g.filter_tvals(); cn = g.local_collinearity()[0] if hasattr(g, "local_collinearity") else None
        # --- MGWR
        with cm.Cronometro(f"MGWR {per}", TEMA):
            sel = Sel_BW(coords, y, X, multi=True, kernel="bisquare", fixed=False); bws = sel.search(criterion="AICc"); mg = MGWR(coords, y, X, sel, kernel="bisquare", fixed=False).fit()
        filas.append(dict(complejo=complejo, periodo=per, modelo="MGWR (bisquare, adaptativo)", ancho_banda=", ".join(f"{n}:{int(b)}" for n, b in zip(nombres, bws)), AICc=float(mg.aicc), R2=float(mg.R2), R2_aj=float(mg.adj_R2)))
        print(f"   MGWR AICc {mg.aicc:.1f} | R2 {mg.R2:.3f} | ancho de banda por variable: {dict(zip(nombres, [int(b) for b in bws]))}")
        for modelo, res in [("GWR", g), ("MGWR", mg)]:
            for j, n in enumerate(nombres):
                b = res.params[:, j]; coefs.append(dict(complejo=complejo, periodo=per, modelo=modelo, variable=n, media=float(b.mean()), minimo=float(b.min()), maximo=float(b.max()), desv=float(b.std())))
        # --- mapas de los coeficientes (diap. 312-314; filter_tvals pinta en gris los no significativos)
        mg_f = mg.filter_tvals()
        for modelo, res, ft in [("GWR", g, filt), ("MGWR", mg, mg_f)]:
            f, axs = plt.subplots(2, 4, figsize=(20, 9)); axs = axs.ravel()
            for j, n in enumerate(nombres):
                b = res.params[:, j]; sig = ft[:, j] != 0; lim = np.max(np.abs(b)) or 1
                axs[j].scatter(coords[~sig, 0], coords[~sig, 1], c="lightgray", s=6); sc = axs[j].scatter(coords[sig, 0], coords[sig, 1], c=b[sig], cmap="coolwarm", vmin=-lim, vmax=lim, s=6)
                axs[j].set_title(f"{n} ({100*sig.mean():.0f} % significativo)", fontsize=10); axs[j].set_aspect("equal"); axs[j].set_xticks([]); axs[j].set_yticks([]); plt.colorbar(sc, ax=axs[j], shrink=.7)
            if modelo == "GWR":
                r2 = axs[len(nombres)].scatter(coords[:, 0], coords[:, 1], c=res.localR2, cmap="viridis", s=6); axs[len(nombres)].set_title("R² local (solo GWR)"); axs[len(nombres)].set_aspect("equal"); plt.colorbar(r2, ax=axs[len(nombres)], shrink=.7)
            else: axs[len(nombres)].axis("off")
            for k in range(len(nombres) + 1, 8): axs[k].axis("off")
            f.suptitle(f"{modelo} | {complejo} {per} | respuesta log(quemas + 1) | muestra {len(s)} celdas"); cm.guardar_fig(f, TEMA, f"mapas_{modelo}_{cm.seguro(complejo)}_{per}.png", dpi=150)
        # --- número de condición local (umbral 30)
        try:
            cnum = g.local_collinearity()[1]; print(f"   número de condición local > 30 en {100*(cnum>30).mean():.1f} % de las celdas"); filas[-2]["pct_condicion_gt30"] = float(100 * (cnum > 30).mean())
        except Exception as e: print("   (sin número de condición:", e, ")")
    out = cm.carpeta_salida(TEMA)
    pd.DataFrame(filas).to_csv(f"{out}/comparacion_{cm.seguro(complejo)}.csv", index=False, encoding="utf-8-sig"); pd.DataFrame(coefs).to_csv(f"{out}/coeficientes_locales_resumen_{cm.seguro(complejo)}.csv", index=False, encoding="utf-8-sig")
    print(pd.DataFrame(filas).round(3).to_string(index=False))

if __name__ == "__main__":
    correr(sys.argv[1] if len(sys.argv) > 1 else cm.COMPLEJO_PILOTO, int(sys.argv[2]) if len(sys.argv) > 2 else 800)
