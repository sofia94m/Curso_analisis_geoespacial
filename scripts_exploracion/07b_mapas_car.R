# =====================================================================================================
# 07b_mapas_car.R  -  Mapas de los modelos CAR/INLA (cap. 11 del libro), con gráficos base de R (sin ggplot2)     ESTADO: NO PROBADO
# Usa los objetos que devuelve comparar_car() (res$ajustes y res$datos). NO vuelve a ajustar nada.
#   1) Mapa de residuos de Pearson por modelo      -> el cap. 11 hace este mapa en la sección INLA de las cuencas (escala divergente centrada en 0)
#   2) Mapa de valores ajustados (prob. de quema)  -> el cap. 11 mapea los valores ajustados del BYM (sección CARBayes)
#   3) Mapa del efecto espacial aleatorio          -> el cap. 11 lo propone en la Actividad 4 (summary.random$ID$mean) sin dar el código de graficarlo
# Uso:   source(".../07b_mapas_car.R", encoding = "UTF-8");  mapas_car(c2, "2012-2022");  mapas_car(cb2, "2000-2011")
# Escala común: los límites de color son iguales para todos los modelos del mismo periodo (se calculan dentro de la llamada). Para comparar periodos, el rango cambia.
# Salida: <CARPETA_FINAL>/salida_curso/07_car_inla/mapas/*.png
# =====================================================================================================
stopifnot(exists("SALIDA_CAR"), exists(".res_pearson"))
.mapa_png <- function(archivo, x, y, v, paleta, titulo, leyenda, centrar = FALSE, lim = NULL) {
  if (is.null(lim)) { lim <- quantile(v, c(0.01, 0.99), na.rm = TRUE); if (centrar) { a <- max(abs(lim)); lim <- c(-a, a) } }
  vv <- pmin(pmax(v, lim[1]), lim[2]); cols <- colorRampPalette(paleta)(100); k <- pmin(pmax(round((vv - lim[1]) / diff(lim) * 99) + 1, 1), 100)
  png(archivo, width = 1500, height = 1300, res = 200); layout(matrix(1:2, 1), widths = c(5, 1))
  par(mar = c(1, 1, 3, 0)); plot(x, y, col = cols[k], pch = 15, cex = 0.35, asp = 1, axes = FALSE, xlab = "", ylab = "", main = titulo, cex.main = 0.8)
  par(mar = c(4, 1, 3, 3)); barra <- seq(lim[1], lim[2], length.out = 100); image(1, barra, matrix(barra, 1), col = cols, axes = FALSE, xlab = "", ylab = ""); axis(4, las = 1, cex.axis = 0.8); mtext(leyenda, 3, 0.5, cex = 0.7)
  dev.off()
}
mapas_car <- function(res, periodo, complejo = "Cruz Verde - Sumapaz", modelos = NULL) {
  s <- res$datos; aj <- res$ajustes; if (is.null(modelos)) modelos <- names(aj)
  out <- file.path(SALIDA_CAR, "mapas"); dir.create(out, showWarnings = FALSE, recursive = TRUE); base <- gsub("[^A-Za-z0-9]+", "_", complejo); n <- nrow(s)
  # ESCALA COMÚN: los límites de color se calculan con TODOS los modelos del periodo, para que los mapas se puedan comparar entre sí
  L <- list(res = NULL, aju = NULL, efe = NULL)
  for (nm in modelos) { m <- aj[[nm]]
    L$res <- c(L$res, quantile(.res_pearson(m, s), c(0.01, 0.99), na.rm = TRUE)); L$aju <- c(L$aju, quantile(m$summary.fitted.values$mean[seq_len(n)], c(0.01, 0.99), na.rm = TRUE))
    if (!is.null(m$summary.random$id)) L$efe <- c(L$efe, quantile(m$summary.random$id$mean[seq_len(n)], c(0.01, 0.99), na.rm = TRUE)) }
  a_res <- max(abs(L$res)); lim_res <- c(-a_res, a_res); lim_aju <- c(0, max(L$aju)); a_efe <- if (is.null(L$efe)) 1 else max(abs(L$efe)); lim_efe <- c(-a_efe, a_efe)
  for (nm in modelos) {
    m <- aj[[nm]]; tt <- sprintf("%s | %s | %s", nm, complejo, periodo)
    .mapa_png(file.path(out, sprintf("residuos_%s_%s_%s.png", base, periodo, nm)), s$x, s$y, .res_pearson(m, s), c("#d8b365", "white", "#5e3c99"), paste("Residuos de Pearson |", tt), "residuo", TRUE, lim_res)
    .mapa_png(file.path(out, sprintf("ajustados_%s_%s_%s.png", base, periodo, nm)), s$x, s$y, m$summary.fitted.values$mean[seq_len(n)], c("white", "orange", "red"), paste("Probabilidad ajustada |", tt), "prob.", FALSE, lim_aju)
    if (!is.null(m$summary.random$id))
      .mapa_png(file.path(out, sprintf("efecto_espacial_%s_%s_%s.png", base, periodo, nm)), s$x, s$y, m$summary.random$id$mean[seq_len(n)], c("#2166ac", "white", "#b2182b"), paste("Efecto espacial aleatorio |", tt), "efecto", TRUE, lim_efe)
    cat("   mapas de", nm, "guardados en", out, "\n")
  }
  invisible(NULL)
}
