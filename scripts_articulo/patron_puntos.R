# =====================================================================================================
# patron_puntos.R   (ETAPA 7, Objetivo 2b: patrón de puntos de las cicatrices de quema)
#
# Para cada complejo con suficientes cicatrices en AMBOS periodos, y para cada periodo (2000-2011 y 2012-2022):
#   1) K/L de Ripley homogénea con envolventes de simulación bajo aleatoriedad espacial completa (CSR, n fijo).
#      Mide agrupamiento, pero mezcla agrupamiento real con heterogeneidad de la intensidad (1.er orden).
#   2) L inhomogénea (Linhom): corrige la heterogeneidad usando la intensidad estimada con un suavizado kernel de las
#      propias cicatrices; envolventes simulando un proceso de Poisson no homogéneo con esa intensidad.
#   + prueba global MAD (Maximum Absolute Deviation) de cada envolvente.
# Los puntos son los CENTROIDES de las cicatrices (parches de píxeles quemados conectados) de cicatrices_centroides.py.
# La ventana es el polígono del complejo (exportar_ventanas.py). Corrección de borde: "border".
# Resumen y prueba MAD solo para r >= rmin (30 m = tamaño del píxel): a distancias menores las posiciones no se resuelven y los
# pares a distancia 0 (cicatrices de años distintos en el mismo píxel) inflan K; se reportan aparte en n_ubic_repetidas.
#
# Es ANÁLISIS DE PATRONES (curso, Bloque V), complementario al Moran/LISA por celdas. La L(r) - r se compara entre periodos
# porque L está normalizada por la intensidad; aun así los dos periodos tienen distinto número de puntos.
#
# Uso:
#   source("E:/Análisis_geoespacial/1.MODELO_FINAL/patron_puntos.R", encoding = "UTF-8")
#   pp <- puntos_todos(solo = "Chingaza", nsim = 19)    # prueba rápida con un complejo
#   pp <- puntos_todos()                                # los complejos con >= 200 cicatrices en cada periodo, nsim = 99
# Salida: <carpeta>/resultados/patron_puntos/  (T_puntos_resumen.csv, T_puntos_curvas.csv, figuras PNG por complejo)
# Requiere: spatstat, sf
# =====================================================================================================
stopifnot("Instala spatstat y sf" = requireNamespace("spatstat", quietly = TRUE) && requireNamespace("sf", quietly = TRUE))
suppressPackageStartupMessages(library(spatstat))

CARPETA_FINAL <- "E:/Análisis_geoespacial/1.MODELO_FINAL"
PERIODOS_PP   <- list("2000-2011" = 2000:2011, "2012-2022" = 2012:2022)

cargar_cicatrices <- function(carpeta = CARPETA_FINAL, min_ha = 0) {
  fs <- list.files(file.path(carpeta, "cicatrices"), pattern = "\\.csv\\.gz$", full.names = TRUE)
  stopifnot("No hay archivos en cicatrices/: corre paso7_cicatrices()" = length(fs) > 0)
  d <- do.call(rbind, lapply(fs, function(f) read.csv(gzfile(f), stringsAsFactors = FALSE, encoding = "UTF-8")))
  d$periodo <- ifelse(d$anio <= 2011, "2000-2011", "2012-2022")
  d[d$area_ha >= min_ha, ]
}

leer_ventana <- function(complejo, carpeta = CARPETA_FINAL) {
  idx <- read.csv(file.path(carpeta, "ventanas", "indice.csv"), stringsAsFactors = FALSE, encoding = "UTF-8")
  f <- idx$archivo[idx$complejo == complejo]
  stopifnot("Ese complejo no está en ventanas/indice.csv: corre exportar_ventanas.correr()" = length(f) == 1)
  g <- sf::st_as_sfc(readLines(file.path(carpeta, "ventanas", f), warn = FALSE, encoding = "UTF-8"), crs = 9377)
  as.owin(sf::st_as_sf(g))
}

puntos_periodo <- function(d, complejo, periodo, W) {
  x <- d[d$complejo == complejo & d$periodo == periodo, ]
  X <- suppressWarnings(ppp(x$x, x$y, window = W))
  list(X = X, n_total = nrow(x), n_en_ventana = npoints(X))
}

.resumen_env <- function(E, rmax, rmin) {
  obs <- E[["obs"]] - E[["r"]]; hi <- E[["hi"]] - E[["r"]]; lo <- E[["lo"]] - E[["r"]]
  ok <- is.finite(obs) & is.finite(hi) & E[["r"]] >= rmin & E[["r"]] <= rmax
  data.frame(max_L_menos_r = max(obs[ok]), r_en_max = E[["r"]][ok][which.max(obs[ok])],
             pct_r_sobre_envolvente = 100 * mean(obs[ok] > hi[ok]), pct_r_bajo_envolvente = 100 * mean(obs[ok] < lo[ok]))
}

analizar_complejo <- function(d, complejo, carpeta = CARPETA_FINAL, nsim = 99, rmax = 3500, rmin = 30, sigma = NULL, semilla = 1, nrank = 5) {
  W <- leer_ventana(complejo, carpeta)
  rmax <- min(rmax, 0.25 * min(diff(W$xrange), diff(W$yrange)))
  res <- list(); curvas <- list(); envs <- list()
  for (per in names(PERIODOS_PP)) {
    pp <- puntos_periodo(d, complejo, per, W); X <- pp$X
    set.seed(semilla)
    n_dup <- pp$n_en_ventana - nrow(unique(data.frame(x = X$x, y = X$y)))     # cicatrices que repiten exactamente una ubicación
    cat(sprintf("   %-12s n = %d (en la ventana %d; %d en ubicaciones repetidas)\n", per, pp$n_total, pp$n_en_ventana, n_dup)); flush.console()
    # 1) homogénea
    Eh <- envelope(X, Lest, nsim = nsim, nrank = nrank, correction = "border", rmax = rmax, savefuns = TRUE, verbose = FALSE)
    ph <- tryCatch(mad.test(Eh, rinterval = c(rmin, rmax), verbose = FALSE)$p.value, error = function(e) NA_real_)
    # 2) inhomogénea: intensidad por kernel con ancho de banda por verosimilitud (bw.ppl) salvo que se fije sigma
    sg <- if (is.null(sigma)) as.numeric(bw.ppl(X)) else as.numeric(sigma)   # bw.ppl devuelve un objeto 'bw', no un número
    lam <- density(X, sigma = sg, positive = TRUE)
    sims <- replicate(nsim, rpoispp(lam), simplify = FALSE)
    Ei <- envelope(X, Linhom, nsim = nsim, nrank = nrank, simulate = sims, lambda = lam, correction = "border", rmax = rmax,
                   savefuns = TRUE, verbose = FALSE)
    pi_ <- tryCatch(mad.test(Ei, rinterval = c(rmin, rmax), verbose = FALSE)$p.value, error = function(e) NA_real_)
    for (tp in c("homogenea", "inhomogenea")) {
      E <- if (tp == "homogenea") Eh else Ei; p <- if (tp == "homogenea") ph else pi_
      res[[length(res) + 1]] <- cbind(data.frame(complejo = complejo, periodo = per, tipo = tp, n = pp$n_en_ventana,
                                                 n_ubic_repetidas = n_dup, area_ventana_ha = round(area.owin(W) / 1e4, 1), rmin_m = rmin, rmax_m = round(rmax),
                                                 sigma_m = if (tp == "inhomogenea") round(sg) else NA, p_MAD = as.numeric(p)[1]),
                                      .resumen_env(E, rmax, rmin))
      curvas[[length(curvas) + 1]] <- data.frame(complejo = complejo, periodo = per, tipo = tp, r = E[["r"]],
                                                 obs_menos_r = E[["obs"]] - E[["r"]], lo = E[["lo"]] - E[["r"]], hi = E[["hi"]] - E[["r"]])
      envs[[paste(per, tp)]] <- E
    }
  }
  list(resumen = do.call(rbind, res), curvas = do.call(rbind, curvas), envs = envs)
}

figura_complejo <- function(out, complejo, carpeta_png) {
  f <- file.path(carpeta_png, paste0(gsub("[^A-Za-z0-9_-]+", "_", complejo, perl = TRUE), "_L.png"))
  png(f, width = 2000, height = 1700, res = 220)
  op <- par(mfrow = c(2, 2), mar = c(4, 4.2, 3, 1))
  for (tp in c("homogenea", "inhomogenea")) for (per in names(PERIODOS_PP)) {
    E <- out$envs[[paste(per, tp)]]; r <- E[["r"]]
    plot(r, E[["obs"]] - r, type = "n", ylim = range(c(E[["lo"]] - r, E[["hi"]] - r, E[["obs"]] - r), finite = TRUE),
         xlab = "Distancia r (m)", ylab = "L(r) - r",
         main = sprintf("%s | %s | L %s", complejo, per, if (tp == "homogenea") "homogénea" else "inhomogénea"), cex.main = 0.8)
    polygon(c(r, rev(r)), c(E[["lo"]] - r, rev(E[["hi"]] - r)), col = "grey85", border = NA)
    abline(h = 0, lty = 2, col = "grey40"); lines(r, E[["obs"]] - r, lwd = 2, col = "#B2182B")
  }
  par(op); dev.off(); f
}

# Complejos con al menos `min_cicatrices` en cada periodo
elegibles <- function(d, min_cicatrices = 200) {
  t <- table(d$complejo, d$periodo)
  rownames(t)[apply(t, 1, min) >= min_cicatrices]
}

puntos_todos <- function(carpeta = CARPETA_FINAL, min_cicatrices = 200, min_ha = 0, nsim = 99, rmax = 3500, rmin = 30, sigma = NULL,
                         solo = NULL, semilla = 1, nrank = 5, sub = "patron_puntos") {
  d <- cargar_cicatrices(carpeta, min_ha)
  comps <- elegibles(d, min_cicatrices)
  if (!is.null(solo)) comps <- comps[grepl(paste(solo, collapse = "|"), comps, ignore.case = TRUE)]
  out_dir <- file.path(carpeta, "resultados", sub); dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
  stopifnot("nrank debe ser menor que nsim/2" = nrank < nsim / 2)
  dir.create(file.path(out_dir, "envolventes"), showWarnings = FALSE)
  cat(sprintf("%d complejos con >= %d cicatrices en cada periodo (min_ha = %g) | nsim = %d | nrank = %d (nivel puntual %.0f%%) | rmax = %g m\n",
              length(comps), min_cicatrices, min_ha, nsim, nrank, 200 * nrank / (nsim + 1), rmax))
  R <- list(); C <- list(); t0 <- Sys.time()
  for (i in seq_along(comps)) {
    cat(sprintf("[%d/%d] %s\n", i, length(comps), comps[i])); flush.console()
    o <- tryCatch(analizar_complejo(d, comps[i], carpeta, nsim, rmax, rmin, sigma, semilla, nrank), error = function(e) { cat("   *** ERROR:", conditionMessage(e), "\n"); NULL })
    if (is.null(o)) next
    figura_complejo(o, comps[i], out_dir)
    saveRDS(o$envs, file.path(out_dir, "envolventes", paste0(gsub("[^A-Za-z0-9_-]+", "_", comps[i], perl = TRUE), ".rds")))   # simulaciones guardadas
    R[[length(R) + 1]] <- o$resumen; C[[length(C) + 1]] <- o$curvas
    cat(sprintf("   %.1f min\n", as.numeric(difftime(Sys.time(), t0, units = "mins"))))
    write.csv(do.call(rbind, R), file.path(out_dir, "T_puntos_resumen.csv"), row.names = FALSE)        # guardado incremental
    write.csv(do.call(rbind, C), file.path(out_dir, "T_puntos_curvas.csv"), row.names = FALSE)
  }
  invisible(list(resumen = do.call(rbind, R), curvas = do.call(rbind, C)))
}

# Rehace figuras y resumen desde las envolventes guardadas (envolventes/*.rds), SIN volver a simular.
# Sirve para cambiar `nrank` (nivel puntual = 2*nrank/(nsim+1)); el p de la prueba MAD no depende de nrank.
# Uso: rehacer_desde_rds(nrank = 5)      # lee <carpeta>/resultados/patron_puntos/envolventes/
rehacer_desde_rds <- function(carpeta = CARPETA_FINAL, nrank = 5, rmin = 30, rmax = 3500, sub = "patron_puntos", sub_salida = paste0(sub, "_nrank", nrank)) {
  in_dir <- file.path(carpeta, "resultados", sub); out_dir <- file.path(carpeta, "resultados", sub_salida)
  dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
  fs <- list.files(file.path(in_dir, "envolventes"), pattern = "\\.rds$", full.names = TRUE)
  stopifnot("No hay envolventes guardadas: corre puntos_todos() con la versión actual" = length(fs) > 0)
  res0 <- read.csv(file.path(in_dir, "T_puntos_resumen.csv"), stringsAsFactors = FALSE, encoding = "UTF-8")
  filas <- list()
  for (f in fs) {
    envs <- readRDS(f); nom <- sub("\\.rds$", "", basename(f))
    envs2 <- lapply(envs, function(E) envelope(E, nrank = nrank, savefuns = TRUE, verbose = FALSE))
    comp <- res0$complejo[gsub("[^A-Za-z0-9_-]+", "_", res0$complejo, perl = TRUE) == nom][1]
    figura_complejo(list(envs = envs2), comp, out_dir)
    for (k in names(envs2)) {
      per <- strsplit(k, " ")[[1]][1]; tp <- strsplit(k, " ")[[1]][2]
      fila <- res0[res0$complejo == comp & res0$periodo == per & res0$tipo == tp, ]
      nuevo <- .resumen_env(envs2[[k]], rmax, rmin)
      fila[, names(nuevo)] <- nuevo; fila$nrank <- nrank
      filas[[length(filas) + 1]] <- fila
    }
  }
  R <- do.call(rbind, filas)
  write.csv(R, file.path(out_dir, "T_puntos_resumen.csv"), row.names = FALSE)
  invisible(R)
}

Rscript -e 'for(p in c("INLA","spdep","sf")) cat(p, requireNamespace(p, quietly=TRUE), "\n")'
