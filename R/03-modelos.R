# R/03-modelos.R
# Estimacion y pronostico del SARIMA.

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(purrr)
  library(tibble)
  library(ggplot2)
  library(tsibble)
  library(fabletools)
  library(fable)
  library(patchwork)
})

especificacion_sarima <- function(p = 0, d = 0, q = 0, P = 0, D = 0, Q = 0,
                                  tendencia = FALSE,
                                  estacionalidad = c("estocastica", "deterministica"),
                                  constante = NULL, lambda = "guerrero") {
  estacionalidad <- match.arg(estacionalidad)
  if (is.null(constante)) {
    constante <- (d + D) <= 1
  }
  if (constante && (d + D) >= 2) {
    stop("Con d + D = 2 no se puede incluir constante.")
  }
  if (tendencia && d > 0) {
    stop("La tendencia deterministica solo se usa con d = 0.")
  }
  structure(
    list(orden = c(p = p, d = d, q = q, P = P, D = D, Q = Q),
         tendencia = tendencia, estacionalidad = estacionalidad,
         constante = constante, lambda = lambda),
    class = "especificacion_sarima"
  )
}

MODELO_ELEGIDO <- especificacion_sarima(
  p = 0, d = 0, q = 0, P = 0, D = 0, Q = 1,
  tendencia = TRUE, lambda = 0
)

describir_especificacion <- function(esp) {
  o <- esp$orden
  extra <- c(
    if (esp$tendencia) "tendencia",
    if (esp$estacionalidad == "deterministica") "efectos mensuales",
    if (esp$constante && (o["d"] + o["D"]) == 1) "deriva"
  )
  base <- sprintf("SARIMA(%d,%d,%d)(%d,%d,%d)[12]",
                  o["p"], o["d"], o["q"], o["P"], o["D"], o["Q"])
  if (length(extra) == 0) base else paste(base, "+", paste(extra, collapse = " + "))
}

estimar_lambda <- function(y, lambda = "guerrero", m = 12) {
  if (is.numeric(lambda)) {
    return(lambda)
  }
  forecast::BoxCox.lambda(stats::ts(y, frequency = m), method = "guerrero")
}

formula_sarima <- function(esp, lambda) {
  o <- as.integer(esp$orden)
  terminos <- c(
    as.character(as.integer(esp$constante)),
    if (esp$tendencia) "trend()",
    if (esp$estacionalidad == "deterministica") "season()",
    sprintf("pdq(%d, %d, %d)", o[1], o[2], o[3]),
    sprintf("PDQ(%d, %d, %d, period = 12)", o[4], o[5], o[6])
  )
  stats::as.formula(sprintf("box_cox(y, %s) ~ %s",
                            format(lambda, digits = 15),
                            paste(terminos, collapse = " + ")))
}

modelo_sarima <- function(esp, lambda) {
  f <- formula_sarima(esp, lambda)
  ARIMA(!!f, method = "ML")
}

serie_transformada <- function(serie, lambda) {
  inicio <- as.Date(min(serie$mes))
  stats::ts(forecast::BoxCox(serie$y, lambda), frequency = 12,
            start = c(as.integer(format(inicio, "%Y")),
                      as.integer(format(inicio, "%m"))))
}

pruebas_raiz_unitaria <- function(z) {
  versiones <- list(
    "Niveles"                       = z,
    "Diferencia regular"            = diff(z),
    "Diferencia estacional"         = diff(z, lag = 12),
    "Diferencia regular y estacional" = diff(diff(z, lag = 12))
  )
  callado <- function(expr) suppressWarnings(expr)
  
  imap_dfr(versiones, function(x, nombre) {
    nula_kpss <- if (nombre == "Niveles") "Trend" else "Level"
    adf  <- callado(tseries::adf.test(x))
    pp   <- callado(tseries::pp.test(x))
    kpss <- callado(tseries::kpss.test(x, null = nula_kpss))
    tibble(
      version = nombre,
      n = length(x),
      adf_estadistico = unname(adf$statistic),
      adf_p = adf$p.value,
      pp_p = pp$p.value,
      kpss_nula = if (nula_kpss == "Trend") "estacionaria en tendencia" else "estacionaria en nivel",
      kpss_p = kpss$p.value,
      lectura = case_when(
        adf$p.value < 0.05 & kpss$p.value >= 0.05 ~ "Estacionaria (ADF rechaza raiz unitaria, KPSS no rechaza estacionariedad)",
        adf$p.value >= 0.05 & kpss$p.value < 0.05 ~ "Raiz unitaria (ADF no rechaza, KPSS rechaza)",
        TRUE ~ "Resultado mixto entre pruebas"
      )
    )
  })
}

pruebas_estacionales <- function(z) {
  tibble(
    prueba = c("Fuerza estacional (seas)", "OCSB", "Canova-Hansen"),
    D_sugerido = c(
      forecast::nsdiffs(z, test = "seas"),
      forecast::nsdiffs(z, test = "ocsb"),
      forecast::nsdiffs(z, test = "ch")
    )
  )
}

prueba_efectos_mensuales <- function(z) {
  t <- seq_along(z)
  mes <- factor(stats::cycle(z))
  sin_meses <- stats::lm(z ~ t)
  con_meses <- stats::lm(z ~ t + mes)
  a <- stats::anova(sin_meses, con_meses)
  kpss_res <- suppressWarnings(tseries::kpss.test(stats::residuals(con_meses)))
  tibble(
    F = a$F[2],
    gl_num = a$Df[2],
    gl_den = a$Res.Df[2],
    p_valor = a[["Pr(>F)"]][2],
    r2_tendencia = summary(sin_meses)$r.squared,
    r2_tendencia_y_meses = summary(con_meses)$r.squared,
    amplitud_estacional = diff(range(c(0, stats::coef(con_meses)[grep("^mes", names(stats::coef(con_meses)))]))),
    kpss_residuos_p = kpss_res$p.value
  )
}

decidir_integracion <- function(raiz, estacionales, efectos, alfa = 0.05) {
  niveles <- filter(raiz, version == "Niveles")
  estacionaria_tendencia <- niveles$adf_p < alfa && niveles$kpss_p >= alfa
  d <- if (estacionaria_tendencia) 0L else 1L
  D <- if (sum(estacionales$D_sugerido >= 1) >= 2) 1L else 0L
  meses_significativos <- efectos$p_valor < alfa
  estacionalidad <- if (D == 0 && meses_significativos) "deterministica" else "estocastica"
  
  texto <- paste0(
    if (d == 0) {
      sprintf("En niveles, ADF rechaza la raiz unitaria (p = %.3f) y KPSS no rechaza la estacionariedad en tendencia (p = %.3f): d = 0 con tendencia deterministica. ",
              niveles$adf_p, niveles$kpss_p)
    } else {
      sprintf("En niveles no se sostiene la estacionariedad en tendencia (ADF p = %.3f, KPSS p = %.3f): d = 1. ",
              niveles$adf_p, niveles$kpss_p)
    },
    sprintf("%d de 3 pruebas estacionales sugieren D = 1: D = %d. ",
            sum(estacionales$D_sugerido >= 1), D),
    sprintf("La prueba F de efectos mensuales da F(%d, %d) = %.2f, p = %.4f",
            efectos$gl_num, efectos$gl_den, efectos$F, efectos$p_valor),
    if (estacionalidad == "deterministica") ": la estacionalidad se modela con efectos mensuales fijos." else "."
  )
  
  list(d = d, D = D, tendencia = d == 0, estacionalidad = estacionalidad,
       texto = texto)
}

graficar_serie_acf <- function(z, titulo, unidad) {
  datos <- tibble(mes = as.Date(stats::time(z) |> zoo_a_fecha()), valor = as.numeric(z))
  p_serie <- ggplot(datos, aes(mes, valor)) +
    geom_line(colour = "#1b6ca8") +
    labs(title = titulo, x = "Mes", y = unidad) +
    theme_minimal(base_size = 10)
  p_acf <- forecast::ggAcf(z, lag.max = 36) +
    labs(title = "ACF", x = "Rezago (meses)", y = "Autocorrelacion") +
    theme_minimal(base_size = 10)
  p_pacf <- forecast::ggPacf(z, lag.max = 36) +
    labs(title = "PACF", x = "Rezago (meses)", y = "Autocorrelacion parcial") +
    theme_minimal(base_size = 10)
  p_serie / (p_acf | p_pacf) + patchwork::plot_layout(heights = c(1.2, 1))
}

zoo_a_fecha <- function(tiempo) {
  anio <- floor(tiempo + 1e-8)
  mes <- round((tiempo - anio) * 12) + 1
  as.Date(sprintf("%d-%02d-01", as.integer(anio), as.integer(mes)))
}

analisis_oe1 <- function(entrenamiento, lambda = "guerrero") {
  lam <- estimar_lambda(entrenamiento$y, lambda)
  z <- serie_transformada(entrenamiento, lam)
  raiz <- pruebas_raiz_unitaria(z)
  estacionales <- pruebas_estacionales(z)
  efectos <- prueba_efectos_mensuales(z)
  decision <- decidir_integracion(raiz, estacionales, efectos)
  
  z_id <- z
  if (decision$D == 1) z_id <- diff(z_id, lag = 12)
  if (decision$d == 1) z_id <- diff(z_id)
  if (decision$d == 0) {
    t <- seq_along(z_id)
    mes <- factor(stats::cycle(z_id))
    reg <- if (decision$estacionalidad == "deterministica") stats::lm(z_id ~ t + mes) else stats::lm(z_id ~ t)
    z_id <- stats::ts(stats::residuals(reg), frequency = 12, start = stats::start(z_id))
  }
  
  
  unidad <- sprintf("Box-Cox (lambda = %.3f) de miles de viajes", lam)
  list(
    lambda = lam,
    raiz_unitaria = raiz,
    estacionales = estacionales,
    efectos_mensuales = efectos,
    decision = decision,
    figura_serie = graficar_serie_acf(z, "Serie transformada, tramo de entrenamiento", unidad),
    figura_identificacion = graficar_serie_acf(
      z_id,
      if (decision$d == 0) "Serie transformada sin tendencia ni efectos deterministicos" else "Serie transformada y diferenciada",
      "Componente a identificar"
    )
  )
}

rejilla_candidatos <- function(decision, p_max = 2, q_max = 2, P_max = 1,
                               Q_max = 1, lambda = "guerrero") {
  rejilla <- expand_grid(p = 0:p_max, q = 0:q_max, P = 0:P_max, Q = 0:Q_max)
  pmap(rejilla, function(p, q, P, Q) {
    especificacion_sarima(p = p, d = decision$d, q = q, P = P, D = decision$D,
                          Q = Q, tendencia = decision$tendencia,
                          estacionalidad = decision$estacionalidad,
                          lambda = lambda)
  })
}

raiz_ma_minima <- function(ajuste) {
  raices <- glance(ajuste)$ma_roots[[1]]
  if (length(raices) == 0) Inf else min(Mod(raices))
}

ljung_box <- function(ajuste, rezagos = 24, al_cuadrado = FALSE) {
  res <- augment(ajuste)$.innov
  res <- res[!is.na(res)]
  n_par <- if (al_cuadrado) 0 else nrow(tidy(ajuste) |> filter(grepl("^(ar|ma|sar|sma)", term)))
  x <- if (al_cuadrado) res^2 else res
  stats::Box.test(x, lag = rezagos, type = "Ljung-Box", fitdf = n_par)
}

ajustar_candidatos <- function(entrenamiento, candidatos, lambda) {
  map_dfr(seq_along(candidatos), function(i) {
    esp <- candidatos[[i]]
    ajuste <- tryCatch(
      suppressWarnings(model(entrenamiento, sarima = modelo_sarima(esp, lambda))),
      error = function(e) NULL
    )
    nulo <- is.null(ajuste) || inherits(ajuste$sarima[[1]]$fit, "null_mdl")
    if (nulo) {
      return(tibble(id = i, modelo = describir_especificacion(esp),
                    estimado = FALSE))
    }
    g <- glance(ajuste)
    lb <- ljung_box(ajuste)
    tibble(
      id = i,
      modelo = describir_especificacion(esp),
      estimado = TRUE,
      n_parametros = nrow(tidy(ajuste)),
      log_verosimilitud = g$log_lik,
      AIC = g$AIC,
      AICc = g$AICc,
      BIC = g$BIC,
      ljung_box_p = lb$p.value,
      raiz_ma_min = raiz_ma_minima(ajuste)
    )
  }) |>
    mutate(
      residuos_blancos = ljung_box_p >= 0.05,
      ma_casi_no_invertible = raiz_ma_min < 1.01,
      delta_AICc = AICc - min(AICc, na.rm = TRUE)
    ) |>
    arrange(AICc)
}

seleccionar_candidato <- function(tabla, candidatos) {
  validos <- filter(tabla, estimado, residuos_blancos, !ma_casi_no_invertible)
  if (nrow(validos) == 0) {
    warning("Ningun candidato pasa Ljung-Box con MA invertible; se elige el de menor AICc.")
    validos <- filter(tabla, estimado)
  }
  fila <- slice(validos, 1)
  texto <- sprintf(paste0(
    "Se exploraron %d especificaciones (%d estimadas), todas con los mismos ",
    "ordenes de integracion, transformacion y terminos deterministicos, sobre ",
    "el tramo de entrenamiento. Se eligio la de menor AICc entre las %d cuyos ",
    "residuos no rechazan la blancura (Ljung-Box, 24 rezagos, p >= 0,05) y ",
    "cuyo MA es invertible: %s (AICc = %.2f). La regla se aplico solo sobre el ",
    "entrenamiento; el error de prueba no intervino en la eleccion."),
    nrow(tabla), sum(tabla$estimado),
    nrow(filter(tabla, estimado, residuos_blancos, !ma_casi_no_invertible)),
    fila$modelo, fila$AICc)
  list(especificacion = candidatos[[fila$id]], fila = fila, texto = texto)
}

tabla_coeficientes <- function(ajuste) {
  tidy(ajuste) |>
    transmute(
      termino = term,
      estimacion = estimate,
      error_estandar = std.error,
      estadistico_z = statistic,
      p_valor = p.value,
      ic95_inferior = estimate - 1.96 * std.error,
      ic95_superior = estimate + 1.96 * std.error
    )
}

diagnostico_residuos <- function(ajuste) {
  res <- augment(ajuste)$.innov
  res <- res[!is.na(res)]
  lb12 <- ljung_box(ajuste, 12)
  lb24 <- ljung_box(ajuste, 24)
  ml <- ljung_box(ajuste, 12, al_cuadrado = TRUE)
  sw <- stats::shapiro.test(res)
  jb <- tseries::jarque.bera.test(res)
  tibble(
    prueba = c("Ljung-Box (12 rezagos)", "Ljung-Box (24 rezagos)",
               "McLeod-Li (12 rezagos)", "Shapiro-Wilk", "Jarque-Bera"),
    supuesto = c("Residuos incorrelados", "Residuos incorrelados",
                 "Varianza condicional constante", "Normalidad", "Normalidad"),
    estadistico = c(lb12$statistic, lb24$statistic, ml$statistic,
                    sw$statistic, jb$statistic),
    gl = c(lb12$parameter, lb24$parameter, ml$parameter, NA, jb$parameter),
    p_valor = c(lb12$p.value, lb24$p.value, ml$p.value, sw$p.value, jb$p.value)
  ) |>
    mutate(conclusion = if_else(p_valor >= 0.05, "No se rechaza", "Se rechaza"))
}

graficar_residuos <- function(ajuste, titulo) {
  datos <- augment(ajuste) |> as_tibble() |>
    transmute(mes = as.Date(mes), residuo = .innov) |>
    filter(!is.na(residuo))
  s <- stats::sd(datos$residuo)
  
  p_tiempo <- ggplot(datos, aes(mes, residuo)) +
    geom_hline(yintercept = c(-3, 3) * s, linetype = "dashed", colour = "grey60") +
    geom_line(colour = "#1b6ca8") +
    labs(title = "Residuos en el tiempo", x = "Mes", y = "Residuo (escala transformada)",
         caption = "Lineas punteadas: +-3 desviaciones estandar.") +
    theme_minimal(base_size = 10)
  p_acf <- forecast::ggAcf(datos$residuo, lag.max = 36) +
    labs(title = "ACF de los residuos", x = "Rezago (meses)", y = "Autocorrelacion") +
    theme_minimal(base_size = 10)
  p_hist <- ggplot(datos, aes(residuo)) +
    geom_histogram(aes(y = after_stat(density)), bins = 20, fill = "#9ecae1", colour = "white") +
    stat_function(fun = stats::dnorm, args = list(mean = 0, sd = s), colour = "#d95f02") +
    labs(title = "Histograma y densidad normal", x = "Residuo", y = "Densidad") +
    theme_minimal(base_size = 10)
  p_qq <- ggplot(datos, aes(sample = residuo)) +
    stat_qq(colour = "#1b6ca8", size = 1) +
    stat_qq_line(colour = "#d95f02") +
    labs(title = "QQ normal", x = "Cuantil teorico", y = "Cuantil observado") +
    theme_minimal(base_size = 10)
  
  (p_tiempo / (p_acf | p_hist | p_qq)) +
    patchwork::plot_annotation(title = titulo)
}

atipicos_residuos <- function(ajuste, umbral = 3) {
  augment(ajuste) |> as_tibble() |>
    filter(!is.na(.innov)) |>
    mutate(residuo_estandarizado = .innov / stats::sd(.innov)) |>
    filter(abs(residuo_estandarizado) > umbral) |>
    transmute(mes, y, residuo = .innov, residuo_estandarizado)
}

resumir_pronostico <- function(fc, tipo) {
  dist <- fc[["y"]]
  tibble(
    modelo = fc[[".model"]],
    tipo   = tipo,
    fecha  = fc[[index_var(fc)]],
    media  = fc[[".mean"]],
    l80    = quantile(dist, 0.100),
    u80    = quantile(dist, 0.900),
    l95    = quantile(dist, 0.025),
    u95    = quantile(dist, 0.975)
  ) |>
    group_by(modelo, tipo) |>
    mutate(h = row_number()) |>
    ungroup()
}

pronostico_bootstrap <- function(ajustes, h_max, B) {
  solo_sarima <- select(ajustes, sarima)
  if (exists("bootstrap_iid", envir = asNamespace("fabletools"))) {
    solo_sarima |>
      mutate(sarima = fabletools::bootstrap_iid(sarima, times = B)) |>
      forecast(h = h_max)
  } else {
    forecast(solo_sarima, h = h_max, bootstrap = TRUE, times = B)
  }
}

pronostico_final <- function(serie, esp, h_max = 3, B = 1000, semilla = 20261120) {
  lam <- estimar_lambda(serie$y, esp$lambda)
  ajuste <- model(serie, sarima = modelo_sarima(esp, lam))
  set.seed(semilla)
  tabla <- bind_rows(
    resumir_pronostico(forecast(ajuste, h = h_max), "parametrico"),
    resumir_pronostico(pronostico_bootstrap(ajuste, h_max, B), "bootstrap")
  ) |>
    mutate(ancho80 = u80 - l80, ancho95 = u95 - l95)
  list(tabla = tabla, ajuste = ajuste, lambda = lam)
}

graficar_pronostico <- function(serie, tabla, meses_historia = 36) {
  historia <- as_tibble(serie) |>
    slice_tail(n = meses_historia) |>
    transmute(mes = as.Date(mes), y)
  pron <- tabla |>
    mutate(mes = as.Date(fecha),
           tipo = recode(tipo, parametrico = "Gaussiana (parametrica)",
                         bootstrap = "Bootstrap de residuos"))
  
  ggplot() +
    geom_ribbon(data = pron, aes(mes, ymin = l95, ymax = u95, fill = tipo), alpha = 0.18) +
    geom_ribbon(data = pron, aes(mes, ymin = l80, ymax = u80, fill = tipo), alpha = 0.30) +
    geom_line(data = historia, aes(mes, y), colour = "grey25") +
    geom_line(data = pron, aes(mes, media, colour = tipo)) +
    geom_point(data = pron, aes(mes, media, colour = tipo), size = 1.8) +
    facet_wrap(~tipo, ncol = 2) +
    scale_fill_manual(values = c("#1b6ca8", "#d95f02")) +
    scale_colour_manual(values = c("#1b6ca8", "#d95f02")) +
    labs(title = "Pronostico a tres meses con bandas al 80 y al 95 %",
         x = "Mes", y = "Viajes completados (miles)") +
    theme_minimal(base_size = 11) +
    theme(legend.position = "none")
}

ejecutar_modelado <- function(serie, dir_salidas = "salidas",
                              fin = FIN_ENTRENAMIENTO, especificacion = NULL,
                              lambda = 0, h_max = 3, B = 1000,
                              semilla = 20261120) {
  dir.create(dir_salidas, showWarnings = FALSE, recursive = TRUE)
  entrenamiento <- tramo_entrenamiento(serie, fin)
  
  oe1 <- analisis_oe1(entrenamiento, lambda)
  message("OE1: ", oe1$decision$texto)
  
  candidatos <- rejilla_candidatos(oe1$decision, lambda = lambda)
  tabla_cand <- ajustar_candidatos(entrenamiento, candidatos, oe1$lambda)
  seleccion <- seleccionar_candidato(tabla_cand, candidatos)
  
  if (is.null(especificacion)) {
    especificacion <- seleccion$especificacion
    protocolo <- seleccion$texto
  } else {
    protocolo <- paste0(
      seleccion$texto, " El grupo fijo despues a mano la especificacion ",
      describir_especificacion(especificacion), "; el documento debe decir por que.")
  }
  message("OE2: ", describir_especificacion(especificacion))
  
  ajuste <- model(entrenamiento, sarima = modelo_sarima(especificacion, oe1$lambda))
  coeficientes <- tabla_coeficientes(ajuste)
  diagnostico <- diagnostico_residuos(ajuste)
  atipicos <- atipicos_residuos(ajuste)
  fig_residuos <- graficar_residuos(
    ajuste, paste("Diagnostico de residuos:", describir_especificacion(especificacion)))
  
  final <- pronostico_final(serie, especificacion, h_max, B, semilla)
  fig_pron <- graficar_pronostico(serie, final$tabla)
  
  dir_tablas  <- file.path(dir_salidas, "tablas")
  dir_figuras <- file.path(dir_salidas, "figuras")
  dir.create(dir_tablas,  showWarnings = FALSE, recursive = TRUE)
  dir.create(dir_figuras, showWarnings = FALSE, recursive = TRUE)
  
  guardar <- function(x, nombre) readr::write_csv(x, file.path(dir_tablas, nombre))
  guardar(oe1$raiz_unitaria, "tabla-raiz-unitaria.csv")
  guardar(oe1$estacionales, "tabla-pruebas-estacionales.csv")
  guardar(oe1$efectos_mensuales, "tabla-efectos-mensuales.csv")
  guardar(tabla_cand, "tabla-candidatos.csv")
  guardar(coeficientes, "tabla-coeficientes.csv")
  guardar(diagnostico, "tabla-diagnostico-residuos.csv")
  guardar(atipicos, "tabla-atipicos.csv")
  guardar(final$tabla, "tabla-pronostico.csv")
  ggsave(file.path(dir_figuras, "figura-serie-acf.png"), oe1$figura_serie, width = 8, height = 6, dpi = 300)
  ggsave(file.path(dir_figuras, "figura-identificacion.png"), oe1$figura_identificacion, width = 8, height = 6, dpi = 300)
  ggsave(file.path(dir_figuras, "figura-residuos.png"), fig_residuos, width = 9, height = 6, dpi = 300)
  ggsave(file.path(dir_figuras, "figura-pronostico.png"), fig_pron, width = 9, height = 4.5, dpi = 300)
  writeLines(c(oe1$decision$texto, "", protocolo),
             file.path(dir_tablas, "protocolo-especificacion.txt"))
  
  message("Modelado terminado. Resultados en ", normalizePath(dir_salidas))
  
  invisible(list(
    oe1 = oe1, candidatos = tabla_cand, protocolo = protocolo,
    especificacion = especificacion, ajuste = ajuste,
    coeficientes = coeficientes, diagnostico = diagnostico,
    atipicos = atipicos, pronostico = final$tabla,
    figuras = list(residuos = fig_residuos, pronostico = fig_pron)
  ))
}