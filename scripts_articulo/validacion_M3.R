# =====================================================================================================
# validacion_M3.R   (ETAPA 8: validación cruzada por bloques espaciales de M3, el modelo principal)
#
# Qué hace: completa la Tabla 5 del artículo con M3 (BYM2, INLA), usando EXACTAMENTE los mismos bloques de 10 km y los mismos 5 pliegues
# (misma semilla) que ya se usaron para M1 y M2. No vuelve a ajustar M1 ni M2: toma sus predicciones de
#   tablas/P_validacion_bloques_<periodo>_<forma_d>.csv.gz   (las guardó validar_cv; si no existe, la crea corriendo validar_cv sin M3).
# Para cada pliegue ajusta M3 con las celdas del pliegue en NA (INLA las predice con lo aprendido de las demás) y guarda la predicción de ese
# pliegue en tablas/rds/M3cv_<...>_pliegueK.rds. Si el proceso se interrumpe, al repetir la llamada SALTA los pliegues ya terminados.
# Al terminar los K pliegues calcula las mismas métricas que validar_cv (AUC, Brier skill, dLogLik, Spearman; global, por pliegue, por complejo y
# calibración por deciles) y las guarda con el sufijo _conM3 (no sobrescribe las tablas de M1 y M2).
#
# Uso (tras source de preparar_final.R, modelo_final.R, modelo_inla.R, modelo_comparacion.R, validacion.R y este archivo):
#   r <- crear_r_final()
#   # 1) piloto: un pliegue con un solo complejo, para medir tiempo y comprobar que funciona (minutos). No toca las tablas finales.
#   validar_M3_bloques(r, "2000-2011", piloto = "Chingaza")
#   # 2) corrida completa, un periodo por vez (cada llamada se puede interrumpir y repetir):
#   v1 <- validar_M3_bloques(r, "2000-2011")
#   v2 <- validar_M3_bloques(r, "2012-2022")
#   #   si INLA se cae en un pliegue: repite la llamada con ligero = TRUE (sin WAIC/DIC/CPO: menos memoria y tiempo, mismas predicciones) y, si hace falta, hilos = "4:1"
#   # opcional, solo si el tiempo no alcanza: rapido = TRUE (INLA strategy 'gaussian', int.strategy 'eb'; más rápido, algo menos exacto; se guarda aparte)
# Tiempo: cada ajuste de M3 con todo el periodo tardó del orden de 2 h (K = 5 pliegues x 2 periodos = 10 ajustes). Cierra otros programas pesados.
# =====================================================================================================
if (!exists("validar_cv") || !exists("ajustar_inla")) stop("Carga primero modelo_comparacion.R y validacion.R")

# Copia de ajustar_inla que NO calcula WAIC, DIC ni CPO (no hacen falta para predecir celdas ocultas, cuestan tiempo y memoria y no cambian la posterior
# ni las predicciones). Úsala con ligero = TRUE si INLA se cae por memoria o falla en algún pliegue.
.ajustar_inla_ligero <- function() {
  txt <- paste(deparse(body(ajustar_inla)), collapse = "\n"); pat <- "waic\\s*=\\s*TRUE,\\s*dic\\s*=\\s*TRUE,\\s*cpo\\s*=\\s*TRUE"
  if (!grepl(pat, txt)) stop("No se pudo preparar la versión ligera de ajustar_inla (cambió su código)")
  f <- ajustar_inla; body(f) <- parse(text = sub(pat, "waic = FALSE, dic = FALSE, cpo = FALSE", txt))[[1]]; f
}

validar_M3_bloques <- function(r, periodo, forma_d = "lineal", df = 4, lado_m = 10000, K = 5, semilla = 1, covs = COVARIABLES,
                               hilos = NULL, rapido = FALSE, piloto = NULL, pliegue_piloto = 1, ligero = FALSE) {
  AJ <- if (ligero) .ajustar_inla_ligero() else ajustar_inla
  td <- .tablas_dir(r); dir.create(file.path(td, "rds"), showWarnings = FALSE)
  et <- paste0("bloques_", periodo, "_", forma_d); sfx <- if (rapido) "_rapido" else ""
  d <- r$d; d$periodo <- as.character(d$periodo); s <- d[d$periodo == periodo, ]; s$complejo <- droplevels(factor(s$complejo))
  ab <- asignar_bloques(s, lado_m, K, semilla); fila <- rownames(s)

  # ---- piloto: un pliegue, un subconjunto de complejos; no escribe tablas finales ----
  if (!is.null(piloto)) {
    cat(sprintf("[PILOTO %s] M3 en %s, pliegue %d (celdas ocultas solo dentro del subconjunto)\n", periodo, paste(piloto, collapse = ", "), pliegue_piloto)); flush.console()
    sub <- fila[as.character(s$complejo) %in% piloto]; oc <- intersect(sub, fila[ab$fold == pliegue_piloto])
    if (length(oc) == 0) stop("el pliegue ", pliegue_piloto, " no tiene celdas del subconjunto; prueba otro pliegue_piloto u otro complejo")
    t0 <- Sys.time(); f3 <- AJ(r, periodo, "M3", forma_d, df, covs, complejos = piloto, ocultar = oc, hilos = hilos, rapido = rapido)
    o <- f3$datos$.oculto; p3 <- f3$m$summary.fitted.values$mean[o]; y <- f3$datos$quemas[o]; T <- f3$datos$Tper[o]
    cat(sprintf("   %d celdas ocultas | %.1f min | p predicha media %.4f vs tasa observada %.4f | NA en predicción: %d\n", sum(o), as.numeric(difftime(Sys.time(), t0, units = "mins")),
                mean(p3), sum(y) / sum(T), sum(is.na(p3))))
    return(invisible(list(p3 = p3, y = y, T = T)))
  }

  # ---- predicciones previas de M1 y M2 (mismos pliegues) ----
  fP <- file.path(td, paste0("P_validacion_", et, ".csv.gz"))
  if (!file.exists(fP)) { cat("No hay predicciones previas de M1/M2; se corre validar_cv sin M3 (minutos)...\n"); flush.console()
    validar_cv(r, periodo, "bloques", forma_d = forma_d, df = df, lado_m = lado_m, K = K, semilla = semilla) }
  P <- read.csv(gzfile(fP), stringsAsFactors = FALSE); P$fila <- as.character(P$fila)
  if (!all(P$fila %in% fila)) stop("Las filas de P_validacion no coinciden con r$d: ¿cambió la tabla de modelado?")
  if (any(P$fold != ab$fold[match(P$fila, fila)])) stop("Los pliegues no coinciden con los de M1 y M2 (revisa lado_m, K y semilla)")
  cat(sprintf("[%s] pliegues idénticos a los de M1 y M2 (%d celdas, K = %d, bloques de %.0f km)\n", periodo, nrow(P), K, lado_m / 1000)); flush.console()

  # ---- M3 por pliegue, con guardado y reanudación ----
  t00 <- Sys.time(); fx_pl <- list()
  for (k in seq_len(K)) {
    fk <- file.path(td, "rds", paste0("M3cv_", et, sfx, "_pliegue", k, ".rds"))
    if (file.exists(fk)) { cat(sprintf("   pliegue %d: ya calculado, se salta\n", k)); flush.console(); next }
    t0 <- Sys.time()
    f3 <- AJ(r, periodo, "M3", forma_d, df, covs, ocultar = fila[ab$fold == k], hilos = hilos, rapido = rapido)
    o <- f3$datos$.oculto
    saveRDS(list(pred = data.frame(fila = f3$datos$.fila[o], p3 = f3$m$summary.fitted.values$mean[o]), fixed = f3$m$summary.fixed, hiper = f3$m$summary.hyperpar,
                 minutos = as.numeric(difftime(Sys.time(), t0, units = "mins"))), fk)
    rm(f3); invisible(gc())
    cat(sprintf("   pliegue %d listo (%.1f min; %.1f min en total en esta sesión)\n", k, as.numeric(difftime(Sys.time(), t0, units = "mins")),
                as.numeric(difftime(Sys.time(), t00, units = "mins")))); flush.console()
  }

  # ---- ensamblar ----
  pl <- lapply(seq_len(K), function(k) readRDS(file.path(td, "rds", paste0("M3cv_", et, sfx, "_pliegue", k, ".rds"))))
  pr <- do.call(rbind, lapply(pl, `[[`, "pred")); P$p3 <- pr$p3[match(P$fila, pr$fila)]
  if (anyNA(P$p3)) warning(sum(is.na(P$p3)), " celdas sin predicción de M3: se excluyen de TODAS las comparaciones")
  P <- P[!is.na(P$p3), ]
  mods <- c(nulo_complejo = "pnc", M1 = "p1", M2 = "p2", M3 = "p3")
  pool <- do.call(rbind, lapply(names(mods), function(m) cbind(periodo = periodo, esquema = "bloques", forma_d = forma_d, modelo = m, .metricas(P$y, P$T, P[[mods[[m]]]], P$p0))))
  pf <- do.call(rbind, lapply(names(mods), function(m) do.call(rbind, lapply(split(P, P$fold), function(z) cbind(periodo = periodo, modelo = m, pliegue = z$fold[1], .metricas(z$y, z$T, z[[mods[[m]]]], z$p0))))))
  pcx <- do.call(rbind, lapply(names(mods), function(m) do.call(rbind, lapply(split(P, P$complejo), function(z) if (nrow(z) < 30) NULL else
           cbind(periodo = periodo, modelo = m, complejo = as.character(z$complejo[1]), celdas_con_quema = sum(z$y > 0), .metricas(z$y, z$T, z[[mods[[m]]]], z$p0))))))
  cal <- do.call(rbind, lapply(names(mods), function(m) { p <- P[[mods[[m]]]]; dec <- ceiling(10 * rank(p, ties.method = "first") / length(p))
    do.call(rbind, lapply(split(seq_along(p), dec), function(ix) data.frame(periodo = periodo, modelo = m, decil = dec[ix[1]], p_predicha = mean(p[ix]), p_observada = sum(P$y[ix]) / sum(P$T[ix]))))}))
  # estabilidad de los coeficientes de M3 entre pliegues (OR por 1 DE)
  est <- do.call(rbind, lapply(seq_len(K), function(k) { fx <- pl[[k]]$fixed; data.frame(periodo = periodo, pliegue = k, variable = sub("_z$", "", rownames(fx)), OR = exp(fx$mean), minutos = pl[[k]]$minutos, row.names = NULL) }))
  est <- est[est$variable != "(Intercept)", ]
  write.csv(pool, file.path(td, paste0("T_validacion_", et, sfx, "_conM3.csv")), row.names = FALSE)
  write.csv(pf, file.path(td, paste0("T_validacion_pliegues_", et, sfx, "_conM3.csv")), row.names = FALSE)
  write.csv(pcx, file.path(td, paste0("T_validacion_por_complejo_", et, sfx, "_conM3.csv")), row.names = FALSE)
  write.csv(cal, file.path(td, paste0("T_validacion_calibracion_", et, sfx, "_conM3.csv")), row.names = FALSE)
  write.csv(est, file.path(td, paste0("T_validacion_M3_estabilidad_OR_", et, sfx, ".csv")), row.names = FALSE)
  gz <- gzfile(file.path(td, paste0("P_validacion_", et, sfx, "_conM3.csv.gz")), "w"); write.csv(P, gz, row.names = FALSE); close(gz)
  cat(sprintf("\n[%s | bloques | %s] Predicción en celdas NO vistas, frente al modelo nulo (tasa global), con M3:\n", periodo, forma_d)); print(format(pool[, -c(1:3)], digits = 3), row.names = FALSE)
  cat("\nPor complejo (mediana de las métricas entre complejos con >= 30 celdas):\n")
  print(format(do.call(rbind, lapply(split(pcx, pcx$modelo), function(z) data.frame(modelo = z$modelo[1], complejos = nrow(z), AUC_mediano = median(z$AUC_alguna_quema, na.rm = TRUE),
        Brier_skill_mediano = median(z$Brier_skill, na.rm = TRUE), pct_complejos_mejor_que_nulo = 100 * mean(z$Brier_skill > 0, na.rm = TRUE)))), digits = 3), row.names = FALSE)
  cat("\nOR de M3 en cada pliegue (deben ser parecidos entre pliegues y a los del ajuste con todas las celdas):\n"); print(format(reshape(est[, c("variable", "pliegue", "OR")], idvar = "variable", timevar = "pliegue", direction = "wide"), digits = 3), row.names = FALSE)
  invisible(list(pooled = pool, pliegues = pf, por_complejo = pcx, calibracion = cal, estabilidad = est, pred = P))
}
