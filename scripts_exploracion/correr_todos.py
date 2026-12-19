# -*- coding: utf-8 -*-
"""
correr_todos.py - Corre los scripts del curso para TODOS los complejos del universo S33 (uno tras otro) y deja tablas resumen.
Uso (Miniforge Prompt, entorno 'paramo', carpeta de los scripts):
    python correr_todos.py
Variables opcionales (antes de correr, en Windows:  set NOMBRE=valor):
    INCLUIR_05=0   -> omite GWR/MGWR (es el más lento; por defecto se corre al final, cuando todo lo demás ya terminó)
    N_GWR=800      -> tamaño de muestra de GWR/MGWR
    SOLO="Chingaza;Sumapaz"  -> solo esos complejos (separados por ;)
Se puede interrumpir y volver a lanzar: lo que ya terminó (marcas en salida_curso\\_hecho) se salta.
Errores: salida_curso\\errores.txt. Tiempos: salida_curso\\tiempos_todos.csv. Resúmenes: salida_curso\\resumen_todos\\
"""
import sys, os, time, glob, subprocess
import pandas as pd
import comun as cm

aqui = os.path.dirname(os.path.abspath(__file__))
d = cm.cargar_modelo()
complejos = sorted(d.complejo.unique())
if os.environ.get("SOLO"): complejos = [c for c in complejos if c in os.environ["SOLO"].split(";")]
if os.environ.get("LIMITE"): complejos = complejos[:int(os.environ["LIMITE"])]
pasos = [("04_glm_comparacion.py", lambda c: [c]), ("06_regresion_espacial_SAR.py", lambda c: [c, "3000"]),
         ("01_geoestadistica.py", lambda c: [c]), ("03_patron_puntos.py", lambda c: [c, "99"])]
if os.environ.get("INCLUIR_05", "1") != "0": pasos.append(("05_gwr_mgwr.py", lambda c: [c, os.environ.get("N_GWR", "800")]))
marcas = os.path.join(cm.SALIDA, "_hecho"); os.makedirs(marcas, exist_ok=True)
log_t = os.path.join(cm.SALIDA, "tiempos_todos.csv")
if not os.path.exists(log_t): open(log_t, "w", encoding="utf-8-sig").write("script,complejo,minutos,estado,momento\n")

# El clustering de complejos (02) se corre una vez: ya trabaja con los 33 a la vez
if not os.path.exists(os.path.join(marcas, "02.ok")):
    t0 = time.time(); r = subprocess.run([sys.executable, os.path.join(aqui, "02_clustering.py"), cm.COMPLEJO_PILOTO])
    if r.returncode == 0: open(os.path.join(marcas, "02.ok"), "w").write("ok")

def n_cicatrices(c):
    """Cicatrices del complejo en cada periodo (criterio de tu patron_puntos.R: >= 200 en cada periodo)."""
    f = os.path.join(cm.RUTA_CICATRICES, cm.seguro(c).strip("_") + ".csv.gz")
    if not os.path.exists(f): return 0, 0
    a = pd.read_csv(f, usecols=["anio"])["anio"]; return int((a <= 2011).sum()), int((a >= 2012).sum())

def correr(script, args, c):
    marca = os.path.join(marcas, f"{script}__{cm.seguro(c)}.ok")
    if os.path.exists(marca): return
    t0 = time.time(); print(f"\n######## {script} | {c}", flush=True)
    r = subprocess.run([sys.executable, os.path.join(aqui, script)] + args)
    m = (time.time() - t0) / 60; est = "ok" if r.returncode == 0 else f"error {r.returncode}"
    if r.returncode == 0: open(marca, "w").write("ok")
    else:
        with open(os.path.join(cm.SALIDA, "errores.txt"), "a", encoding="utf-8") as f: f.write(f"{time.strftime('%Y-%m-%d %H:%M:%S')} | {script} | {c} | código {r.returncode}\n")
    with open(log_t, "a", encoding="utf-8-sig") as f: f.write(f"{script},{c},{m:.2f},{est},{time.strftime('%Y-%m-%d %H:%M:%S')}\n")
    print(f"######## {script} | {c}: {m:.1f} min ({est})", flush=True)

def resumir():
    out = os.path.join(cm.SALIDA, "resumen_todos"); os.makedirs(out, exist_ok=True)
    patrones = {"01_geoestadistica": ["parametros_variograma_*", "metricas_validacion_*", "gp_hiperparametros_*"],
                "03_patron_puntos": ["resumen_puntos_*"], "04_glm_comparacion": ["comparacion_modelos_*"],
                "05_gwr_mgwr": ["comparacion_*"], "06_regresion_espacial_SAR": ["comparacion_*"]}
    for carpeta, pats in patrones.items():
        for p in pats:
            fs = glob.glob(os.path.join(cm.SALIDA, carpeta, p + ".csv"))
            if not fs: continue
            partes = []
            for f in fs:
                try: partes.append(pd.read_csv(f, encoding="utf-8-sig"))
                except Exception as e: print("no se pudo leer", f, e)
            if partes: pd.concat(partes, ignore_index=True).to_csv(os.path.join(out, f"{carpeta}__{p.rstrip('_*')}.csv"), index=False, encoding="utf-8-sig")

# Modelos con los 33 complejos juntos (una sola corrida): GLM (04b) ahora; GWR/MGWR (05b) después de los scripts por complejo
def correr_unico(script, args=()):
    marca = os.path.join(marcas, f"{script}.ok")
    if os.path.exists(marca): return
    t0 = time.time(); print(f"\n######## {script} (33 complejos juntos)", flush=True)
    r = subprocess.run([sys.executable, os.path.join(aqui, script)] + list(args)); m = (time.time() - t0) / 60
    if r.returncode == 0: open(marca, "w").write("ok")
    else:
        with open(os.path.join(cm.SALIDA, "errores.txt"), "a", encoding="utf-8") as f: f.write(f"{time.strftime('%Y-%m-%d %H:%M:%S')} | {script} | código {r.returncode}\n")
    with open(log_t, "a", encoding="utf-8-sig") as f: f.write(f"{script},TODOS,{m:.2f},{'ok' if r.returncode == 0 else 'error'},{time.strftime('%Y-%m-%d %H:%M:%S')}\n")
correr_unico("04b_glm_todos.py")

for script, f_args in pasos:                # primero un script para todos los complejos, luego el siguiente (los lentos quedan al final)
    for c in complejos:
        if script.startswith("03"):                      # patrón de puntos: solo complejos con >= 200 cicatrices en cada periodo (como tu patron_puntos.R)
            a, b = n_cicatrices(c)
            if min(a, b) < 200: print(f"-- 03 omitido en {c}: {a} y {b} cicatrices (< 200 en algún periodo)", flush=True); continue
        correr(script, f_args(c), c)
    if script.startswith("06") and os.environ.get("INCLUIR_05", "1") != "0": correr_unico("05b_gwr_mgwr_todos.py", [os.environ.get("N_GWR", "800")])
    resumir()
print("\nListo. Resúmenes en", os.path.join(cm.SALIDA, "resumen_todos"))
