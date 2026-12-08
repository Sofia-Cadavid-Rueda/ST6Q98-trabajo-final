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


#' especificacion_sarima()
#' Crea la especificación de un SARIMA: órdenes, términos determinísticos y lambda.
#' Impide combinaciones incoherentes (constante con d + D = 2, tendencia con d > 0).
#' @param p,d,q Órdenes AR, de diferenciación y MA no estacionales.
#' @param P,D,Q Órdenes AR, de diferenciación y MA estacionales (período 12).
#' @param tendencia Si TRUE incluye una tendencia lineal determinística (solo con d = 0).
#' @param estacionalidad "estocastica" (términos P, Q) o "deterministica" (efectos mensuales fijos).
#' @param constante Si se incluye constante; por defecto, cuando d + D <= 1.
#' @param lambda Lambda de Box-Cox: un número (0 = logaritmo) o "guerrero" para estimarlo.
#' @return Objeto de clase especificacion_sarima (lista).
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



#' MODELO_ELEGIDO
#' Modelo elegido en el OE2 (seccion 11.2 del documento): SARIMA(0,0,0)(0,0,1)[12]
#' con tendencia lineal, sobre el logaritmo de la serie (lambda = 0, decidido en el OE1).
#' Lo usan el informe, la validacion y la aplicacion, para que todos pronostiquen con
#' el mismo modelo. Si se cambia el modelo, se cambia solo aqui.
MODELO_ELEGIDO <- especificacion_sarima(
  p = 0, d = 0, q = 0, P = 0, D = 0, Q = 1,
  tendencia = TRUE, lambda = 0
)


#' describir_especificacion()
#' Escribe una especificación en texto legible, p. ej. "SARIMA(0,0,0)(0,0,1)[12] + tendencia".
#' @param esp Objeto especificacion_sarima.
#' @return Cadena de texto.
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


#' estimar_lambda()
#' Devuelve el lambda de Box-Cox: el valor dado si es numérico o el de Guerrero si se pide.
#' @param y Vector con la serie en la escala original.
#' @param lambda Número o "guerrero".
#' @param m Período estacional.
#' @return Lambda numérico.
estimar_lambda <- function(y, lambda = "guerrero", m = 12) {
  if (is.numeric(lambda)) {
    return(lambda)
  }
  forecast::BoxCox.lambda(stats::ts(y, frequency = m), method = "guerrero")
}


#' formula_sarima()
#' Construye la fórmula de fable para el SARIMA: transformación, constante, tendencia y órdenes.
#' @param esp Objeto especificacion_sarima.
#' @param lambda Lambda numérico de Box-Cox.
#' @return Fórmula de R, p. ej. box_cox(y, 0) ~ 1 + trend() + pdq(0,0,0) + PDQ(0,0,1, period = 12).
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


#' modelo_sarima()
#' Define el modelo ARIMA de fable con la especificación dada, estimado por máxima verosimilitud.
#' @param esp Objeto especificacion_sarima.
#' @param lambda Lambda numérico de Box-Cox.
#' @return Definición de modelo para usar dentro de fabletools::model().
modelo_sarima <- function(esp, lambda) {
  f <- formula_sarima(esp, lambda)
  ARIMA(!!f, method = "ML")
}


#' serie_transformada()
#' Aplica Box-Cox a la serie y la devuelve como objeto ts mensual.
#' @param serie tsibble con columnas mes e y.
#' @param lambda Lambda numérico de Box-Cox.
#' @return Objeto ts con frecuencia 12.
serie_transformada <- function(serie, lambda) {
  inicio <- as.Date(min(serie$mes))
  stats::ts(forecast::BoxCox(serie$y, lambda), frequency = 12,
            start = c(as.integer(format(inicio, "%Y")),
                      as.integer(format(inicio, "%m"))))
}


#' pruebas_raiz_unitaria()
#' Aplica ADF, PP y KPSS a la serie en niveles y con las diferencias regular,
#' estacional y ambas. En niveles la KPSS tiene como nula la estacionariedad en tendencia.
#' @param z Serie transformada (ts mensual).
#' @return tibble con una fila por versión de la serie, estadísticos, valores p y lectura.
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


#' pruebas_estacionales()
#' Calcula cuántas diferencias estacionales (D) sugieren tres pruebas: seas, OCSB y Canova-Hansen.
#' @param z Serie transformada (ts mensual).
#' @return tibble con la prueba y el D sugerido.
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


#' prueba_efectos_mensuales()
#' Prueba F de los once efectos mensuales sobre la serie con tendencia lineal.
#' @param z Serie transformada (ts mensual).
#' @return tibble con F, grados de libertad, valor p, R2 con y sin meses, amplitud estacional
#'   y el valor p de KPSS sobre los residuos.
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
    p_valor = a$`Pr(>F)`[2],
    r2_tendencia = summary(sin_meses)$r.squared,
    r2_tendencia_y_meses = summary(con_meses)$r.squared,
    amplitud_estacional = diff(range(c(0, stats::coef(con_meses)[grep("^mes", names(stats::coef(con_meses)))]))),
    kpss_residuos_p = kpss_res$p.value
  )
}


#' decidir_integracion()
#' Decide d, D, la tendencia y el tipo de estacionalidad a partir de las pruebas del OE1:
#' d = 0 si en niveles ADF rechaza y KPSS no rechaza; D = 1 si al menos dos de tres pruebas estacionales lo piden;
#' efectos mensuales fijos si D = 0 y la prueba F es significativa.
#' @param raiz Salida de pruebas_raiz_unitaria().
#' @param estacionales Salida de pruebas_estacionales().
#' @param efectos Salida de prueba_efectos_mensuales().
#' @param alfa Nivel de significancia.
#' @return Lista con d, D, tendencia, estacionalidad y un texto que justifica la decisión.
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


#' graficar_serie_acf()
#' Grafica una serie junto con su ACF y PACF hasta el rezago 36.
#' @param z Serie (ts mensual).
#' @param titulo Título del gráfico de la serie.
#' @param unidad Etiqueta del eje vertical.
#' @return Figura (patchwork).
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


#' zoo_a_fecha()
#' Convierte el tiempo decimal de un ts mensual (p. ej. 2014.083) en la fecha del primer día del mes.
#' @param tiempo Vector numérico de stats::time().
#' @return Vector Date.
zoo_a_fecha <- function(tiempo) {
  anio <- floor(tiempo + 1e-8)
  mes <- round((tiempo - anio) * 12) + 1
  as.Date(sprintf("%d-%02d-01", as.integer(anio), as.integer(mes)))
}


#' analisis_oe1()
#' Ejecuta el OE1 completo sobre el entrenamiento: lambda, pruebas de raíz unitaria,
#' pruebas estacionales, efectos mensuales, decisión de integración y figuras de identificación.
#' @param entrenamiento tsibble del tramo de entrenamiento.
#' @param lambda Número o "guerrero".
#' @return Lista con lambda, tablas de pruebas, decisión y dos figuras.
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


#' rejilla_candidatos()
#' Genera todas las especificaciones candidatas del OE2 con los órdenes de integración ya decididos.
#' @param decision Salida de decidir_integracion().
#' @param p_max,q_max Órdenes máximos AR y MA no estacionales.
#' @param P_max,Q_max Órdenes máximos AR y MA estacionales.
#' @param lambda Lambda de Box-Cox común a todos los candidatos.
#' @return Lista de objetos especificacion_sarima.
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


#' raiz_ma_minima()
#' Calcula el menor módulo de las raíces del polinomio MA de un ajuste.
#' Un valor cercano a 1 indica que el MA está en el borde de la invertibilidad.
#' @param ajuste Mable con un modelo ARIMA estimado.
#' @return Número; Inf si el modelo no tiene parte MA.
raiz_ma_minima <- function(ajuste) {
  raices <- glance(ajuste)$ma_roots[[1]]
  if (length(raices) == 0) Inf else min(Mod(raices))
}


#' ljung_box()
#' Prueba de Ljung-Box sobre los residuos (o sobre sus cuadrados, que es la prueba de McLeod-Li).
#' Los grados de libertad descuentan los parámetros ARMA estimados.
#' @param ajuste Mable con un modelo ARIMA estimado.
#' @param rezagos Número de rezagos de la prueba.
#' @param al_cuadrado Si TRUE usa los residuos al cuadrado (McLeod-Li).
#' @return Objeto htest de stats::Box.test().
ljung_box <- function(ajuste, rezagos = 24, al_cuadrado = FALSE) {
  res <- augment(ajuste)$.innov
  res <- res[!is.na(res)]
  n_par <- if (al_cuadrado) 0 else nrow(tidy(ajuste) |> filter(grepl("^(ar|ma|sar|sma)", term)))
  x <- if (al_cuadrado) res^2 else res
  stats::Box.test(x, lag = rezagos, type = "Ljung-Box", fitdf = n_par)
}


#' ajustar_candidatos()
#' Estima todos los candidatos sobre el entrenamiento y resume cada uno: AICc, Ljung-Box y raíz MA mínima.
#' @param entrenamiento tsibble del tramo de entrenamiento.
#' @param candidatos Lista de especificaciones (salida de rejilla_candidatos()).
#' @param lambda Lambda numérico de Box-Cox.
#' @return tibble ordenado por AICc, con las columnas residuos_blancos, ma_casi_no_invertible
#'   (raíz MA < 1,01) y delta_AICc.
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


#' seleccionar_candidato()
#' Aplica el protocolo de especificación: el menor AICc entre los candidatos con residuos
#' incorrelados (Ljung-Box, p >= 0,05) y MA invertible.
#' @param tabla Salida de ajustar_candidatos().
#' @param candidatos Lista de especificaciones usada en ajustar_candidatos().
#' @return Lista con la especificación elegida, su fila de la tabla y el texto del protocolo.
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


#' tabla_coeficientes()
#' Tabla de coeficientes con error estándar, estadístico z, valor p e IC del 95 % de Wald.
#' @param ajuste Mable con un modelo estimado.
#' @return tibble con una fila por coeficiente.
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


#' diagnostico_residuos()
#' Pruebas sobre los residuos: Ljung-Box (12 y 24 rezagos), McLeod-Li, Shapiro-Wilk y Jarque-Bera.
#' @param ajuste Mable con un modelo ARIMA estimado.
#' @return tibble con prueba, supuesto, estadístico, grados de libertad, valor p y conclusión al 5 %.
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


#' graficar_residuos()
#' Figura de diagnóstico de residuos: serie en el tiempo con bandas de +-3 desviaciones,
#' ACF, histograma con la densidad normal y gráfico QQ.
#' @param ajuste Mable con un modelo estimado.
#' @param titulo Título general de la figura.
#' @return Figura (patchwork).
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


#' atipicos_residuos()
#' Marca como atípicos los meses con residuo estandarizado mayor que `umbral` en valor absoluto.
#' @param ajuste Mable con un modelo estimado.
#' @param umbral Umbral en desviaciones estándar.
#' @return tibble con mes, valor observado, residuo y residuo estandarizado de los atípicos.
atipicos_residuos <- function(ajuste, umbral = 3) {
  augment(ajuste) |> as_tibble() |>
    filter(!is.na(.innov)) |>
    mutate(residuo_estandarizado = .innov / stats::sd(.innov)) |>
    filter(abs(residuo_estandarizado) > umbral) |>
    transmute(mes, y, residuo = .innov, residuo_estandarizado)
}


#' resumir_pronostico()
#' Convierte un pronóstico de fable en tabla: media e intervalos al 80 % y al 95 %, por horizonte.
#' @param fc Objeto fable (salida de forecast()).
#' @param tipo Etiqueta del tipo de intervalo ("parametrico" o "bootstrap").
#' @return tibble con modelo, tipo, fecha, media, l80, u80, l95, u95 y h.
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


#' pronostico_bootstrap()
#' Pronostica el SARIMA por bootstrap de residuos con B trayectorias.
#' @param ajustes Mable que contiene la columna sarima.
#' @param h_max Horizonte máximo.
#' @param B Número de trayectorias bootstrap.
#' @return Objeto fable con la distribución simulada.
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


#' pronostico_final()
#' Reestima el modelo con toda la serie y pronostica h_max meses, con intervalos gaussianos
#' y por bootstrap. Fija la semilla antes del bootstrap para que el resultado sea reproducible.
#' @param serie tsibble con la serie completa (o hasta la fecha de corte).
#' @param esp Especificación elegida en el OE2.
#' @param h_max Horizonte máximo.
#' @param B Número de trayectorias bootstrap.
#' @param semilla Semilla del generador aleatorio.
#' @return Lista con la tabla del pronóstico (incluye los anchos de banda), el ajuste y el lambda.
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


#' graficar_pronostico()
#' Grafica los últimos meses observados y el pronóstico con bandas al 80 % y al 95 %,
#' en un panel para el intervalo gaussiano y otro para el bootstrap.
#' @param serie tsibble con la serie observada.
#' @param tabla Tabla de pronóstico (salida de pronostico_final()$tabla).
#' @param meses_historia Número de meses observados que se muestran.
#' @return Figura de ggplot.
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


#' ejecutar_modelado()
#' Ejecuta el OE1 y el OE2 de principio a fin: análisis de identificación, selección del modelo,
#' coeficientes, diagnóstico, atípicos y pronóstico final; guarda tablas en salidas/tablas/
#' y figuras en salidas/figuras/.
#' @param serie tsibble con la serie completa.
#' @param dir_salidas Carpeta raíz de las salidas.
#' @param fin Último mes del entrenamiento (yearmonth).
#' @param especificacion Especificación fija opcional; si es NULL se selecciona por el protocolo.
#' @param lambda Número o "guerrero". Por defecto 0 (logaritmo), la transformación decidida en el OE1.
#' @param h_max Horizonte máximo del pronóstico final.
#' @param B Número de trayectorias bootstrap.
#' @param semilla Semilla del generador aleatorio.
#' @return Lista (invisible) con la especificación elegida, las tablas, el ajuste y las figuras.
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