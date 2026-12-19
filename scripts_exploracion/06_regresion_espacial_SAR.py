# -*- coding: utf-8 -*-
"""
06_regresion_espacial_SAR.py  -  Diapositivas 277-287 (OLS y diagnóstico) y 318-326 (familia SAR) | Libro: cap. 09 (Regresión espacial) y cap. 10 (SAR)

Con la MISMA respuesta gaussiana log(quemas + 1) y las 6 covariables estandarizadas, en el complejo piloto y por periodo, ajusta lo que muestra la diapositiva 321/326:
  OLS      y = Xb + e                          (diap. 282; supuestos; I de Moran de los residuos y pruebas LM de spreg)
  SLX      y = Xb + WXθ + e                    (OLS; diap. 324)
  SAR/SLM  y = ρWy + Xb + e                    (máxima verosimilitud; diap. 323)
  SEM      y = Xb + u,  u = λWu + e            (máxima verosimilitud; diap. 325)
W = 8 vecinos más cercanos, estandarizada por filas (diap. 255-256). Se compara con AIC y con la I de Moran de los residuos (como en los capítulos 09-11).
Uso:  python 06_regresion_espacial_SAR.py [complejo] [n_muestra]       (por defecto 3000 celdas al azar; 0 = todas)
Requiere: spreg, libpysal, esda   (pip install spreg esda)
"""
import sys, warnings
import numpy as np, pandas as pd
from libpysal import weights
from esda.moran import Moran
from spreg import OLS, ML_Lag, ML_Error
import comun as cm
warnings.filterwarnings("ignore")
TEMA = "06_regresion_espacial_SAR"
ZC = [v + "_z" for v in cm.PRED]

def moran_res(res, w):
    m = Moran(np.asarray(res).ravel(), w, permutations=199); return float(m.I), float(m.p_sim)

def correr(complejo, n_muestra):
    d = cm.cargar_modelo(); filas, coefs = [], []
    for per in cm.PERIODOS:
        p = cm.piloto(d, per, complejo)
        if n_muestra and n_muestra < len(p): p = p.sample(n=n_muestra, random_state=cm.SEMILLA).reset_index(drop=True)
        y = np.log(p["quemas"].values + 1).reshape(-1, 1); X = p[ZC].values; nombres = list(cm.PRED)
        w = weights.KNN.from_array(p[["x", "y"]].values, k=8); w.transform = "R"
        print(f"\n=== {complejo} | {per} | {len(p)} celdas | W: 8 vecinos, estandarizada por filas")
        with cm.Cronometro(f"OLS + diagnóstico {per}", TEMA):
            ols = OLS(y, X, w=w, spat_diag=True, moran=True, name_x=nombres, name_y="log(quemas+1)")
        I, pI = moran_res(ols.u, w); filas.append(dict(complejo=complejo, periodo=per, modelo="OLS", AIC=float(ols.aic), R2=float(ols.r2), rho_lambda=np.nan, Moran_I_residuos=I, Moran_p=pI, n=len(p)))
        diag = dict(LM_lag=ols.lm_lag[0], p_LM_lag=ols.lm_lag[1], LM_error=ols.lm_error[0], p_LM_error=ols.lm_error[1], RLM_lag=ols.rlm_lag[0], p_RLM_lag=ols.rlm_lag[1],
                    RLM_error=ols.rlm_error[0], p_RLM_error=ols.rlm_error[1], Moran_residuos_spreg=ols.moran_res[0], p_Moran_spreg=ols.moran_res[2])
        pd.DataFrame([dict(complejo=complejo, periodo=per, **diag)]).to_csv(f"{cm.carpeta_salida(TEMA)}/diagnostico_OLS_{cm.seguro(complejo)}_{per}.csv", index=False, encoding="utf-8-sig")
        print("   Diagnóstico OLS:", {k: round(float(v), 4) for k, v in diag.items()})
        with cm.Cronometro(f"SLX {per}", TEMA):
            WX = weights.lag_spatial(w, X); slx = OLS(y, np.c_[X, WX], w=w, name_x=nombres + ["W_" + n for n in nombres], name_y="log(quemas+1)")
        I, pI = moran_res(slx.u, w); filas.append(dict(complejo=complejo, periodo=per, modelo="SLX", AIC=float(slx.aic), R2=float(slx.r2), rho_lambda=np.nan, Moran_I_residuos=I, Moran_p=pI, n=len(p)))
        with cm.Cronometro(f"SAR (rezago en y) {per}", TEMA):
            sar = ML_Lag(y, X, w=w, name_x=nombres, name_y="log(quemas+1)")
        I, pI = moran_res(sar.u, w); filas.append(dict(complejo=complejo, periodo=per, modelo="SAR (lag, ML)", AIC=float(sar.aic), R2=float(sar.pr2), rho_lambda=float(sar.rho), Moran_I_residuos=I, Moran_p=pI, n=len(p)))
        with cm.Cronometro(f"SEM (error espacial) {per}", TEMA):
            sem = ML_Error(y, X, w=w, name_x=nombres, name_y="log(quemas+1)")
        I, pI = moran_res(getattr(sem, "e_filtered", sem.u), w); filas.append(dict(complejo=complejo, periodo=per, modelo="SEM (error, ML)", AIC=float(sem.aic), R2=float(sem.pr2), rho_lambda=float(sem.lam), Moran_I_residuos=I, Moran_p=pI, n=len(p)))
        for nom, m, nb in [("OLS", ols, ["const"] + nombres), ("SLX", slx, ["const"] + nombres + ["W_" + n for n in nombres]), ("SAR", sar, ["const"] + nombres + ["W_log(quemas+1)"]), ("SEM", sem, ["const"] + nombres + ["lambda"])]:
            b = np.asarray(m.betas).ravel(); z = np.asarray(m.z_stat if hasattr(m, "z_stat") else m.t_stat)
            for k in range(min(len(nb), len(b))): coefs.append(dict(complejo=complejo, periodo=per, modelo=nom, variable=nb[k], beta=float(b[k]), z=float(z[k][0]), p=float(z[k][1])))
        print(pd.DataFrame(filas)[lambda x: x.periodo == per][["modelo", "AIC", "rho_lambda", "Moran_I_residuos", "Moran_p"]].round(4).to_string(index=False))
    out = cm.carpeta_salida(TEMA); pd.DataFrame(filas).to_csv(f"{out}/comparacion_{cm.seguro(complejo)}.csv", index=False, encoding="utf-8-sig"); pd.DataFrame(coefs).to_csv(f"{out}/coeficientes_{cm.seguro(complejo)}.csv", index=False, encoding="utf-8-sig")

if __name__ == "__main__":
    correr(sys.argv[1] if len(sys.argv) > 1 else cm.COMPLEJO_PILOTO, int(sys.argv[2]) if len(sys.argv) > 2 else 3000)
