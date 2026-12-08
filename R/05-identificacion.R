suppressPackageStartupMessages({
  library(dplyr)
  library(ggplot2)
  library(patchwork)
})


fm <- function(x, d = 2) format(round(x, d), nsmall = d, decimal.mark = ",")


resumen_anual <- function(entrenamiento) {
  entrenamiento |>
    as.data.frame() |>
    transmute(anio = as.integer(format(as.Date(mes), "%Y")), y) |>
    group_by(anio) |>
    summarise(n = n(), media = mean(y), desv = sd(y), cv = desv / media,
              .groups = "drop") |>
    filter(n == 12)
}


graficar_variabilidad_nivel <- function(entrenamiento) {
  datos <- entrenamiento |> as.data.frame() |>
    transmute(mes = as.Date(mes), y)
  ra <- resumen_anual(entrenamiento)
  
  
  ajuste <- lm(log(desv) ~ log(media), data = ra)
  b  <- unname(coef(ajuste)[2])
  ic <- unname(confint(ajuste)[2, ])
  
  
  p_serie <- ggplot(datos, aes(mes, y)) +
    geom_line(colour = "#1b6ca8") +
    geom_point(data = ra |> mutate(mes = as.Date(sprintf("%d-07-01", anio))),
               aes(mes, media), colour = "#d95f02", size = 2) +
    labs(title = "Serie del tramo de entrenamiento",
         subtitle = "Puntos naranja: media de cada anio completo",
         x = "Mes", y = "Miles de viajes") +
    theme_minimal(base_size = 10)
  
  
  p_nivel <- ggplot(ra, aes(media, desv)) +
    geom_smooth(method = "lm", formula = y ~ x, se = FALSE, colour = "grey55", linewidth = 0.6) +
    geom_point(colour = "#1b6ca8", size = 2) +
    geom_text(aes(label = anio), vjust = -0.9, size = 3) +
    labs(title = "Desviacion estandar vs. nivel",
         subtitle = sprintf("Correlacion = %.2f", cor(ra$media, ra$desv)),
         x = "Media anual", y = "Desviacion estandar anual") +
    scale_y_continuous(expand = expansion(mult = c(0.05, 0.12))) +
    theme_minimal(base_size = 10)
  
  
  p_log <- ggplot(ra, aes(log(media), log(desv))) +
    geom_smooth(method = "lm", formula = y ~ x, se = TRUE, colour = "#d95f02",
                fill = "#fdd0a2", linewidth = 0.6) +
    geom_point(colour = "#1b6ca8", size = 2) +
    geom_text(aes(label = anio), vjust = -0.9, size = 3) +
    labs(title = "Escala logaritmica",
         subtitle = sprintf("Pendiente b = %.2f (IC 95 %%: %.2f a %.2f)", b, ic[1], ic[2]),
         x = "log(media anual)", y = "log(desv. estandar anual)") +
    scale_y_continuous(expand = expansion(mult = c(0.05, 0.12))) +
    theme_minimal(base_size = 10)
  
  
  fig <- p_serie / (p_nivel | p_log) + plot_layout(heights = c(1, 1.1))
  list(figura = fig, resumen = ra,
       pendiente = b, ic_pendiente = ic,
       correlacion = cor(ra$media, ra$desv))
}


G_lambda <- function(lambda, y, Xd) {
  z <- if (abs(lambda) < 1e-8) log(y) else (y^lambda - 1) / lambda
  rss <- sum(stats::lm.fit(Xd, z)$residuals^2)
  n <- length(y)
  -(n / 2) * log(rss / n) + (lambda - 1) * sum(log(y))
}


matriz_diseno <- function(entrenamiento, regresores = c("tendencia_mes", "tendencia", "media")) {
  regresores <- match.arg(regresores)
  n <- nrow(entrenamiento)
  t <- seq_len(n)
  mes <- factor(format(as.Date(entrenamiento$mes), "%m"))
  switch(regresores,
         tendencia_mes = stats::model.matrix(~ t + mes),
         tendencia     = stats::model.matrix(~ t),
         media         = matrix(1, n, 1))
}


perfil_boxcox <- function(entrenamiento, regresores = "tendencia_mes",
                          rejilla = seq(-2, 2, by = 0.005), nivel = 0.95) {
  if (any(entrenamiento$y <= 0)) stop("Box-Cox exige y > 0.")
  X <- matriz_diseno(entrenamiento, regresores)
  y <- entrenamiento$y
  
  
  opt <- stats::optimize(function(l) G_lambda(l, y, Xd = X), c(min(rejilla), max(rejilla)),
                         maximum = TRUE)
  lam_hat <- opt$maximum
  G_max   <- opt$objective
  
  
  corte <- G_max - stats::qchisq(nivel, df = 1) / 2
  perfil <- tibble::tibble(lambda = rejilla,
                           G = vapply(rejilla, G_lambda, numeric(1), y = y, Xd = X))
  dentro <- perfil$lambda[perfil$G >= corte]
  if (min(dentro) <= min(rejilla) || max(dentro) >= max(rejilla)) {
    warning("El IC toca el borde de la rejilla: ampliela.")
  }
  list(lambda = lam_hat, G_max = G_max, corte = corte,
       ic = c(inf = min(dentro), sup = max(dentro)),
       perfil = perfil, regresores = regresores, n = length(y))
}


graficar_perfil_boxcox <- function(pb, lambda_guerrero = NULL) {
  p <- ggplot(pb$perfil, aes(lambda, G)) +
    annotate("rect", xmin = pb$ic["inf"], xmax = pb$ic["sup"],
             ymin = -Inf, ymax = Inf, fill = "#9ecae1", alpha = 0.35) +
    geom_line(colour = "#1b6ca8", linewidth = 0.8) +
    geom_hline(yintercept = pb$corte, linetype = "dashed", colour = "grey40") +
    geom_vline(xintercept = pb$lambda, colour = "#d95f02") +
    geom_vline(xintercept = c(0, 1), linetype = "dotted", colour = "grey55") +
    annotate("text", x = pb$lambda, y = pb$G_max, vjust = -0.8, colour = "#d95f02",
             label = sprintf("lambda* = %.3f", pb$lambda), size = 3.4) +
    coord_cartesian(xlim = c(-1, 1.5),
                    ylim = c(pb$G_max - 12, pb$G_max + 1.5)) +
    labs(title = "Perfil G(lambda) de Box-Cox, tramo de entrenamiento",
         subtitle = sprintf("IC 95 %% = [%.3f, %.3f]; linea punteada horizontal: G* - 1,92",
                            pb$ic["inf"], pb$ic["sup"]),
         x = expression(lambda), y = expression(G(lambda)),
         caption = "Lineas verticales punteadas: lambda = 0 (logaritmo) y lambda = 1 (sin transformar).") +
    theme_minimal(base_size = 10)
  if (!is.null(lambda_guerrero)) {
    p <- p + geom_vline(xintercept = lambda_guerrero, colour = "#756bb1", linetype = "dashed") +
      annotate("text", x = lambda_guerrero, y = pb$G_max - 11, hjust = -0.1,
               colour = "#756bb1", size = 3.2,
               label = sprintf("Guerrero = %.3f", lambda_guerrero))
  }
  p
}


fp <- function(p, techo = 0.99) {
  if (is.na(p)) return("—")
  
  
  if (p <= 0.01) return("$\\leq 0{,}01$")
  if (p >= techo) return(paste0("$\\geq ", sub(",", "{,}", fm(techo), fixed = TRUE), "$"))
  fm(p, 3)
}


fm_mat <- function(x, d = 2) paste0("$", gsub(",", "{,}", trimws(fm(x, d)), fixed = TRUE), "$")


serie_ts <- function(entrenamiento, lambda) {
  y <- entrenamiento$y
  z <- if (abs(lambda) < 1e-8) log(y) else (y^lambda - 1) / lambda
  inicio <- as.Date(min(entrenamiento$mes))
  stats::ts(z, frequency = 12,
            start = c(as.integer(format(inicio, "%Y")), as.integer(format(inicio, "%m"))))
}


versiones_serie <- function(z) {
  list(
    list(nombre = "Niveles", d = 0, D = 0, x = z),
    list(nombre = "Diferencia regular", d = 1, D = 0, x = diff(z)),
    list(nombre = "Diferencia estacional", d = 0, D = 1, x = diff(z, lag = 12)),
    list(nombre = "Regular y estacional", d = 1, D = 1, x = diff(diff(z, lag = 12)))
  )
}


pruebas_estacionariedad <- function(z, alfa = 0.05) {
  purrr::map_dfr(versiones_serie(z), function(v) {
    nula <- if (v$d == 0 && v$D == 0) "Trend" else "Level"
    adf  <- suppressWarnings(tseries::adf.test(v$x))
    pp   <- suppressWarnings(tseries::pp.test(v$x))
    kpss <- suppressWarnings(tseries::kpss.test(v$x, null = nula))
    tibble::tibble(
      version = v$nombre, d = v$d, D = v$D, n = length(v$x),
      adf_est = unname(adf$statistic), adf_p = adf$p.value,
      pp_est = unname(pp$statistic), pp_p = pp$p.value,
      kpss_nula = if (nula == "Trend") "en tendencia" else "en nivel",
      kpss_est = unname(kpss$statistic), kpss_p = kpss$p.value,
      estacionaria = adf$p.value < alfa & pp$p.value < alfa & kpss$p.value >= alfa
    )
  })
}


decidir_diferencias <- function(tabla) {
  candidatas <- tabla |> filter(estacionaria) |> arrange(d + D, desc(d))
  if (nrow(candidatas) == 0) {
    warning("Ninguna version es estacionaria segun las tres pruebas.")
    return(tabla[nrow(tabla), ])
  }
  candidatas[1, ]
}


pruebas_raiz_estacional <- function(z) {
  tibble::tibble(
    Prueba = c("OCSB (Osborn, Chui, Smith y Birchenhall)", "Canova-Hansen"),
    "Hipótesis nula" = c("Hay raíz unitaria estacional", "La estacionalidad es estable (determinística)"),
    "D sugerido" = c(forecast::nsdiffs(z, test = "ocsb"), forecast::nsdiffs(z, test = "ch"))
  )
}


graficar_versiones <- function(z) {
  datos <- purrr::map_dfr(versiones_serie(z), function(v) {
    tibble::tibble(version = sprintf("%s (d = %d, D = %d)", v$nombre, v$d, v$D),
                   mes = fecha_ts(v$x), valor = as.numeric(v$x))
  })
  datos$version <- factor(datos$version, levels = unique(datos$version))
  
  
  ceros <- tibble::tibble(version = factor(levels(datos$version)[-1], levels = levels(datos$version)))
  ggplot(datos, aes(mes, valor)) +
    geom_hline(data = ceros, aes(yintercept = 0), colour = "grey55", linewidth = 0.3) +
    geom_line(colour = "#1b6ca8") +
    facet_wrap(~version, ncol = 2, scales = "free_y") +
    labs(title = "Serie transformada con cada combinación de diferencias",
         subtitle = "Tramo de entrenamiento",
         x = "Mes", y = "Valor") +
    theme_minimal(base_size = 10)
}


fecha_ts <- function(x) {
  tiempo <- as.numeric(stats::time(x))
  anio <- floor(tiempo + 1e-8)
  mes <- round((tiempo - anio) * 12) + 1
  as.Date(sprintf("%d-%02d-01", as.integer(anio), as.integer(mes)))
}


serie_estacionaria <- function(z, d, D) {
  x <- z
  if (D == 1) x <- diff(x, lag = 12)
  if (d == 1) x <- diff(x)
  if (d == 0 && D == 0) {
    t <- seq_along(x)
    x <- stats::ts(stats::residuals(stats::lm(x ~ t)), frequency = 12, start = stats::start(x))
  }
  x
}


acf_pacf_tabla <- function(x, rezago_max = 36) {
  n <- length(x)
  tibble::tibble(
    rezago = seq_len(rezago_max),
    acf  = stats::acf(x, lag.max = rezago_max, plot = FALSE)$acf[-1],
    pacf = as.numeric(stats::pacf(x, lag.max = rezago_max, plot = FALSE)$acf),
    banda = 1.96 / sqrt(n),
    estacional = rezago %% 12 == 0
  ) |>
    mutate(acf_sig = abs(acf) > banda, pacf_sig = abs(pacf) > banda)
}


graficar_acf_pacf <- function(x, titulo, rezago_max = 36) {
  tab <- acf_pacf_tabla(x, rezago_max)
  datos <- tibble::tibble(mes = fecha_ts(x), valor = as.numeric(x))
  
  
  panel <- function(columna, nombre) {
    ggplot(tab, aes(rezago, .data[[columna]])) +
      geom_hline(yintercept = 0, colour = "grey55", linewidth = 0.3) +
      geom_hline(yintercept = c(-1, 1) * tab$banda[1], linetype = "dashed", colour = "grey40") +
      geom_segment(aes(xend = rezago, yend = 0, colour = estacional), linewidth = 0.7) +
      geom_point(aes(colour = estacional), size = 1.3) +
      scale_colour_manual(values = c("FALSE" = "#1b6ca8", "TRUE" = "#d95f02"), guide = "none") +
      scale_x_continuous(breaks = seq(0, rezago_max, 6)) +
      labs(title = nombre, x = "Rezago (meses)", y = nombre) +
      theme_minimal(base_size = 10)
  }
  
  
  p_serie <- ggplot(datos, aes(mes, valor)) +
    geom_hline(yintercept = 0, colour = "grey55", linewidth = 0.3) +
    geom_line(colour = "#1b6ca8") +
    labs(title = titulo, subtitle = "Tramo de entrenamiento", x = "Mes", y = "Valor") +
    theme_minimal(base_size = 10)
  
  
  fig <- p_serie / (panel("acf", "ACF") | panel("pacf", "PACF")) +
    plot_layout(heights = c(1, 1.1))
  list(figura = fig, tabla = tab)
}


lista_rezagos <- function(r) {
  if (length(r) == 0) return("ninguno")
  if (length(r) == 1) return(as.character(r))
  paste(paste(r[-length(r)], collapse = ", "), "y", r[length(r)])
}


MESES <- c("Ene", "Feb", "Mar", "Abr", "May", "Jun", "Jul", "Ago", "Sep", "Oct", "Nov", "Dic")
MESES_LARGOS <- c("enero", "febrero", "marzo", "abril", "mayo", "junio", "julio",
                  "agosto", "septiembre", "octubre", "noviembre", "diciembre")


mes_texto <- function(x) {
  f <- as.Date(tsibble::yearmonth(x))
  paste(MESES_LARGOS[as.integer(format(f, "%m"))], "de", format(f, "%Y"))
}


meses_texto <- function(x) {
  f <- sort(as.Date(tsibble::yearmonth(x)))
  anios <- format(f, "%Y")
  if (length(unique(anios)) == 1) {
    paste(lista_rezagos(MESES_LARGOS[as.integer(format(f, "%m"))]), "de", anios[1])
  } else {
    lista_rezagos(vapply(f, mes_texto, ""))
  }
}


prueba_f_efectos_mensuales <- function(z, d, D) {
  x <- z
  if (D == 1) x <- diff(x, lag = 12)
  if (d == 1) x <- diff(x)
  if (stats::frequency(x) != 12) stop("z debe ser una serie ts mensual (frequency = 12).", call. = FALSE)
  tiempo <- seq_along(x)
  mes <- factor(stats::cycle(x), levels = 1:12, labels = MESES)
  y_mod <- as.numeric(x)
  f0 <- if (d == 0) stats::lm(y_mod ~ tiempo) else stats::lm(y_mod ~ 1)
  f1 <- if (d == 0) stats::lm(y_mod ~ tiempo + mes, contrasts = list(mes = "contr.sum"))
  else stats::lm(y_mod ~ mes, contrasts = list(mes = "contr.sum"))
  a <- stats::anova(f0, f1)
  
  
  cf  <- stats::coef(f1)
  idx <- grep("^mes", names(cf))
  b   <- matrix(cf[idx], ncol = 1)
  V   <- as.matrix(stats::vcov(f1))[idx, idx, drop = FALSE]
  k   <- length(idx)
  L   <- rbind(diag(k), rep(-1, k))
  ef  <- as.numeric(L %*% b)
  ee  <- sqrt(rowSums((L %*% V) * L))
  
  
  list(
    f = tibble::tibble(F = a$F[2], gl1 = a$Df[2], gl2 = a$Res.Df[2], p = a[["Pr(>F)"]][2]),
    residuos_lb = stats::Box.test(stats::residuals(f1), lag = 12, type = "Ljung-Box"),
    efectos = tibble::tibble(mes = factor(MESES, levels = MESES),
                             efecto = 100 * ef,
                             inf = 100 * (ef - 1.96 * ee),
                             sup = 100 * (ef + 1.96 * ee)),
    x = x, t = tiempo, mes = mes
  )
}


prueba_efectos_arma <- function(pe, d,
                                ordenes = list(c(0, 0, 0), c(1, 0, 0), c(0, 0, 1),
                                               c(1, 0, 1), c(2, 0, 0))) {
  M <- stats::model.matrix(~ pe$mes)[, -1]
  X0 <- if (d == 0) cbind(t = pe$t) else NULL
  X1 <- if (d == 0) cbind(t = pe$t, M) else M
  purrr::map_dfr(ordenes, function(o) {
    m0 <- forecast::Arima(pe$x, order = o, xreg = X0, method = "ML")
    m1 <- forecast::Arima(pe$x, order = o, xreg = X1, method = "ML")
    rv <- 2 * (m1$loglik - m0$loglik)
    tibble::tibble(
      "Errores" = sprintf("ARMA(%d, %d)", o[1], o[3]),
      "AICc sin meses" = m0$aicc, "AICc con meses" = m1$aicc,
      "Razón de verosimilitud" = rv,
      p = stats::pchisq(rv, df = ncol(M), lower.tail = FALSE)
    )
  })
}


graficar_efectos_mensuales <- function(efectos, p_valor) {
  ggplot(efectos, aes(mes, efecto)) +
    geom_hline(yintercept = 0, colour = "grey55", linewidth = 0.6) +
    geom_errorbar(aes(ymin = inf, ymax = sup), width = 0.25, colour = "#9ecae1", linewidth = 0.8) +
    geom_point(colour = "#1b6ca8", size = 2.2) +
    labs(title = "Efecto de cada mes sobre el nivel",
         subtitle = sprintf("Desviación respecto al mes promedio, con IC del 95 %%; prueba F conjunta: p = %s",
                            fm(p_valor, 3)),
         x = "Mes", y = "Efecto (% sobre el mes promedio)") +
    theme_minimal(base_size = 10)
}