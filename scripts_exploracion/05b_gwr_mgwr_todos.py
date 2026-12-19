# -*- coding: utf-8 -*-
"""
05b_gwr_mgwr_todos.py  -  Diapositivas 306-317 | Libro: cap. 13 (GWR y MGWR)
Igual que 05_gwr_mgwr.py, pero UNA SOLA MUESTRA que reparte las celdas entre LOS 33 COMPLEJOS (un ajuste por periodo), como el cap. 13 ajusta un solo GWR/MGWR a toda la región.
Qué pregunta responde: cómo cambian los coeficientes de las covariables de un páramo a otro (el 05 por complejo responde cómo cambian DENTRO de un páramo).
Muestreo (DECISIÓN MÍA, el libro no lo especifica): mínimo 10 celdas por complejo (o todas si tiene menos) y el resto de la muestra repartido en proporción al número de celdas de cada complejo.
Respuesta log(quemas + 1), bisquare adaptativo, AICc, filter_tvals, número de condición local (umbral 30), como en 05.
Uso:  python 05b_gwr_mgwr_todos.py [n_muestra]      (por defecto 800)
"""
import sys, warnings
import numpy as np, pandas as pd
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
np.float = float
import statsmodels.api as sm
from mgwr.gwr import GWR, MGWR
from mgwr.sel_bw import Sel_BW
import comun as cm
warnings.filterwarnings("ignore")
TEMA = "05b_gwr_mgwr_todos"
ZC = [v + "_z" for v in cm.PRED]

def muestra_repartida(p, n, minimo=10, semilla=cm.SEMILLA):
    tam = p.groupby("complejo").size(); base = tam.clip(upper=minimo); resto = max(n - int(base.sum()), 0)
    extra = ((tam - base) / max((tam - base).sum(), 1) * resto).round().astype(int); k = (base + extra).clip(upper=tam)
    return pd.concat([g.sample(n=int(k[c]), random_state=semilla) for c, g in p.groupby("complejo") if k[c] > 0]).reset_index(drop=True)

def correr(n_muestra):
    d = cm.cargar_modelo(); filas, coefs, tabla_c = [], [], []
    for per in cm.PERIODOS:
        p = d[d["periodo"] == per].reset_index(drop=True); s = muestra_repartida(p, n_muestra)
        coords = s[["x", "y"]].values; y = np.log(s["quemas"].values + 1).reshape(-1, 1); X = s[ZC].values; nombres = ["Intercepto"] + list(cm.PRED)
        print(f"\n=== 33 complejos | {per} | muestra {len(s)} de {len(p)} celdas ({s.complejo.nunique()} complejos)")
        tabla_c.append(s.groupby("complejo").size().rename("celdas_en_muestra").reset_index().assign(periodo=per))
        ols = sm.OLS(y, sm.add_constant(X)).fit(); filas.append(dict(complejo="TODOS (33)", periodo=per, modelo="OLS", ancho_banda="global", AICc=float(ols.aic + 2 * (X.shape[1] + 1) * (X.shape[1] + 2) / (len(y) - X.shape[1] - 2)), R2=float(ols.rsquared), R2_aj=float(ols.rsquared_adj)))
        with cm.Cronometro(f"GWR ancho de banda único {per}", TEMA):
            bw = Sel_BW(coords, y, X, kernel="bisquare", fixed=False).search(criterion="AICc"); g = GWR(coords, y, X, bw, kernel="bisquare", fixed=False).fit()
        filas.append(dict(complejo="TODOS (33)", periodo=per, modelo="GWR (bisquare, adaptativo)", ancho_banda=f"{int(bw)} vecinos", AICc=float(g.aicc), R2=float(g.R2), R2_aj=float(g.adj_R2)))
        print(f"   GWR: {int(bw)} vecinos | AICc {g.aicc:.1f} | R2 {g.R2:.3f}"); filt = g.filter_tvals()
        with cm.Cronometro(f"MGWR {per}", TEMA):
            sel = Sel_BW(coords, y, X, multi=True, kernel="bisquare", fixed=False); bws = sel.search(criterion="AICc"); mg = MGWR(coords, y, X, sel, kernel="bisquare", fixed=False).fit()
        filas.append(dict(complejo="TODOS (33)", periodo=per, modelo="MGWR (bisquare, adaptativo)", ancho_banda=", ".join(f"{n}:{int(b)}" for n, b in zip(nombres, bws)), AICc=float(mg.aicc), R2=float(mg.R2), R2_aj=float(mg.adj_R2)))
        print(f"   MGWR AICc {mg.aicc:.1f} | R2 {mg.R2:.3f} | ancho de banda por variable: {dict(zip(nombres, [int(b) for b in bws]))}")
        for modelo, res in [("GWR", g), ("MGWR", mg)]:
            for j, nme in enumerate(nombres):
                b = res.params[:, j]; coefs.append(dict(periodo=per, modelo=modelo, variable=nme, media=float(b.mean()), minimo=float(b.min()), maximo=float(b.max()), desv=float(b.std())))
        # coeficientes locales promedio por complejo (para comparar páramos)
        cl = pd.DataFrame(mg.params, columns=nombres).assign(complejo=s["complejo"].values, periodo=per); tabla_c.append(cl.groupby(["complejo", "periodo"]).mean().reset_index().assign(modelo="MGWR"))
        mg_f = mg.filter_tvals()
        for modelo, res, ft in [("GWR", g, filt), ("MGWR", mg, mg_f)]:
            f, axs = plt.subplots(2, 4, figsize=(20, 9)); axs = axs.ravel()
            for j, nme in enumerate(nombres):
                b = res.params[:, j]; sig = ft[:, j] != 0; lim = np.max(np.abs(b)) or 1
                axs[j].scatter(coords[~sig, 0], coords[~sig, 1], c="lightgray", s=10); sc = axs[j].scatter(coords[sig, 0], coords[sig, 1], c=b[sig], cmap="coolwarm", vmin=-lim, vmax=lim, s=10)
                axs[j].set_title(f"{nme} ({100*sig.mean():.0f} % significativo)", fontsize=10); axs[j].set_aspect("equal"); axs[j].set_xticks([]); axs[j].set_yticks([]); plt.colorbar(sc, ax=axs[j], shrink=.7)
            if modelo == "GWR":
                r2 = axs[len(nombres)].scatter(coords[:, 0], coords[:, 1], c=res.localR2, cmap="viridis", s=10); axs[len(nombres)].set_title("R² local (solo GWR)"); axs[len(nombres)].set_aspect("equal"); plt.colorbar(r2, ax=axs[len(nombres)], shrink=.7)
            else: axs[len(nombres)].axis("off")
            for k in range(len(nombres) + 1, 8): axs[k].axis("off")
            f.suptitle(f"{modelo} | 33 complejos juntos {per} | log(quemas + 1) | muestra {len(s)} celdas"); cm.guardar_fig(f, TEMA, f"mapas_{modelo}_todos_{per}.png", dpi=150)
        try:
            cnum = g.local_collinearity()[1]; print(f"   número de condición local > 30 en {100*(cnum>30).mean():.1f} % de las celdas"); filas[-2]["pct_condicion_gt30"] = float(100 * (cnum > 30).mean())
        except Exception as e: print("   (sin número de condición:", e, ")")
    out = cm.carpeta_salida(TEMA)
    pd.DataFrame(filas).to_csv(f"{out}/comparacion_todos.csv", index=False, encoding="utf-8-sig"); pd.DataFrame(coefs).to_csv(f"{out}/coeficientes_locales_resumen_todos.csv", index=False, encoding="utf-8-sig")
    pd.concat([t for t in tabla_c if "modelo" in t.columns]).to_csv(f"{out}/coeficientes_MGWR_promedio_por_complejo.csv", index=False, encoding="utf-8-sig")
    print(pd.DataFrame(filas).round(3).to_string(index=False))

if __name__ == "__main__":
    correr(int(sys.argv[1]) if len(sys.argv) > 1 else 800)
