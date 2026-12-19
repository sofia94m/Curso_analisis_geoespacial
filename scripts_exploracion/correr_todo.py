# -*- coding: utf-8 -*-
"""
correr_todo.py  -  Ejecuta en orden los scripts de Python del piloto y deja los tiempos en salida_curso/tiempos.csv
Uso (Miniforge Prompt, entorno 'paramo', dentro de la carpeta de los scripts):
    python correr_todo.py                      # complejo piloto (Cruz Verde - Sumapaz), muestras por defecto
    python correr_todo.py "Chingaza"           # otro complejo
Cada script también se puede correr solo. Si uno falla, los demás continúan y el error queda en salida_curso/errores.txt
"""
import sys, subprocess, os, time
import comun as cm
complejo = sys.argv[1] if len(sys.argv) > 1 else cm.COMPLEJO_PILOTO
aqui = os.path.dirname(os.path.abspath(__file__))
pasos = [("01_geoestadistica.py", [complejo]), ("02_clustering.py", [complejo]), ("03_patron_puntos.py", [complejo, "99"]),
         ("04_glm_comparacion.py", [complejo]), ("06_regresion_espacial_SAR.py", [complejo, "3000"]), ("05_gwr_mgwr.py", [complejo, os.environ.get("N_GWR", "800")])]
os.makedirs(cm.SALIDA, exist_ok=True)
for script, args in pasos:
    t0 = time.time(); print(f"\n######## {script} {args}", flush=True)
    r = subprocess.run([sys.executable, os.path.join(aqui, script)] + args)
    if r.returncode != 0:
        with open(os.path.join(cm.SALIDA, "errores.txt"), "a", encoding="utf-8") as f: f.write(f"{time.strftime('%Y-%m-%d %H:%M:%S')} | {script} terminó con código {r.returncode}\n")
        print(f"!!! {script} falló (código {r.returncode}); se continúa con el siguiente", flush=True)
    print(f"######## {script}: {(time.time()-t0)/60:.1f} min", flush=True)
