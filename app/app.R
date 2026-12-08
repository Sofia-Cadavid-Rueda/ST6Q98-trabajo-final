# app/app.R
# Aplicación de consulta del pronóstico de viajes mensuales (capa 3 de la implementación).
#
# Recibe hasta qué mes se usan los datos (fecha de corte), el horizonte y el nivel del
# intervalo; reestima el modelo elegido en el trabajo y muestra el pronóstico con su
# intervalo, una tabla y la lectura para la gerencia de operaciones.
#
# Uso: con el proyecto ST6Q98-trabajo-final.Rproj abierto, correr en la consola
#   shiny::runApp("app")

library(shiny)
library(bslib)

source(here::here("R", "01-descarga.R"))
source(here::here("R", "03-modelos.R"))   # MODELO_ELEGIDO, modelo_sarima(), resumir_pronostico()

# -----------------------------------------------------------------------------
# Modelo fijo: el elegido en el trabajo (MODELO_ELEGIDO, definido en R/03-modelos.R).
# SARIMA(0,0,0)(0,0,1)[12] con tendencia lineal, sobre el logaritmo (lambda = 0).
# Se toma de R/03 para que la app y el informe usen siempre el mismo modelo;
# aquí solo se reestiman sus coeficientes con los datos hasta la fecha de corte.
# -----------------------------------------------------------------------------
ESP <- MODELO_ELEGIDO
H_VALIDADO <- 3   # horizonte máximo evaluado en la validación del trabajo

serie_completa <- cargar_serie()
MESES <- c("ene.", "feb.", "mar.", "abr.", "may.", "jun.",
           "jul.", "ago.", "sep.", "oct.", "nov.", "dic.")
MESES_LARGOS <- c("enero", "febrero", "marzo", "abril", "mayo", "junio", "julio",
                  "agosto", "septiembre", "octubre", "noviembre", "diciembre")

etiqueta_mes <- function(fecha, largo = FALSE) {
  d <- as.Date(fecha)
  m <- as.integer(format(d, "%m"))
  nombre <- if (largo) MESES_LARGOS[m] else MESES[m]
  paste(nombre, if (largo) "de" else "", format(d, "%Y")) |> gsub(pattern = "  ", replacement = " ")
}

# Número con coma decimal y punto de miles
fmt <- function(x, d = 1) formatC(x, format = "f", digits = d, big.mark = ".", decimal.mark = ",")

# Fechas de corte disponibles: desde diciembre de 2019 hasta el último dato
fechas_corte <- as.Date(serie_completa$mes[serie_completa$mes >= tsibble::yearmonth("2019 Dec")])
opciones_corte <- setNames(format(rev(fechas_corte)), etiqueta_mes(rev(fechas_corte)))

# -----------------------------------------------------------------------------
# Interfaz
# -----------------------------------------------------------------------------
# Paleta de la aplicación (tonos morados, magenta y azul noche)
PALETA <- c(
  noche    = "#180219",   # fondo
  berenjena = "#320E3B",  # tarjetas
  vino     = "#7A0150",
  magenta  = "#BC0088",
  rosa     = "#DF55B5",
  lavanda  = "#8858BE",
  violeta  = "#561D9F",
  indigo   = "#230F84",
  azul     = "#160055",
  texto    = "#F3E8F7"
)

# Tema oscuro de Bootstrap 5 construido con la paleta
tema <- bs_theme(
  version = 5,
  bg = PALETA[["noche"]], fg = PALETA[["texto"]],
  primary = PALETA[["magenta"]], secondary = PALETA[["lavanda"]],
  "card-bg" = PALETA[["berenjena"]],
  "card-border-color" = PALETA[["vino"]]
)

ui <- page_sidebar(
  title = "Pronóstico de viajes mensuales · Puerto Alondra",
  theme = tema,
  fillable = FALSE,   # el contenido no se encoge con la ventana: se baja con el scroll
  sidebar = sidebar(
    width = 280,
    selectInput("corte", "Datos hasta", choices = opciones_corte,
                selected = opciones_corte[1]),
    sliderInput("h", "Horizonte (meses)", min = 1, max = 12, value = 3, step = 1),
    radioButtons("nivel", "Nivel del intervalo",
                 choices = c("80 %" = "80", "95 %" = "95"), selected = "80", inline = TRUE),
    hr(),
    p(class = "small text-muted",
      "Modelo: SARIMA(0,0,0)(0,0,1)[12] con tendencia lineal, sobre el logaritmo de la serie. ",
      "Se reestima con los datos hasta el mes elegido. Intervalo gaussiano.")
  ),
  layout_columns(
    fill = FALSE,
    value_box(
      title = textOutput("titulo_pron"),
      value = textOutput("valor_pron"),
      textOutput("sub_pron"),
      showcase = icon("chart-line"),
      theme = value_box_theme(bg = PALETA[["violeta"]], fg = "#FFFFFF")
    ),
    value_box(
      title = "Capacitar conductores para",
      value = textOutput("valor_sup"),
      textOutput("sub_sup"),
      showcase = icon("users"),
      theme = value_box_theme(bg = PALETA[["magenta"]], fg = "#FFFFFF")
    ),
    value_box(
      title = "Crecimiento anual del modelo",
      value = textOutput("valor_crec"),
      "tendencia estimada con los datos elegidos",
      showcase = icon("arrow-trend-up"),
      theme = value_box_theme(bg = PALETA[["indigo"]], fg = "#FFFFFF")
    )
  ),
  card(
    card_header("Pronóstico con su intervalo"),
    full_screen = TRUE,
    plotOutput("grafico", height = "360px")
  ),
  layout_columns(
    col_widths = c(6, 6),
    card(card_header("Tabla del pronóstico (miles de viajes)"), tableOutput("tabla")),
    card(card_header("Lectura para la gerencia"), uiOutput("lectura"))
  )
)

# -----------------------------------------------------------------------------
# Servidor
# -----------------------------------------------------------------------------
server <- function(input, output, session) {
  
  # Reestima el modelo y pronostica cada vez que cambia la fecha de corte o el horizonte
  resultado <- reactive({
    serie  <- cargar_serie(hasta = input$corte)
    ajuste <- model(serie, sarima = modelo_sarima(ESP, ESP$lambda))
    tabla  <- resumir_pronostico(forecast(ajuste, h = input$h), "parametrico")
    pendiente <- tidy(ajuste) |> filter(grepl("trend", term)) |> pull(estimate)
    list(serie = serie, tabla = tabla, crecimiento = 100 * (exp(12 * pendiente) - 1))
  })
  
  # Límites del intervalo según el nivel elegido
  limites <- reactive({
    t <- resultado()$tabla
    if (input$nivel == "80") list(inf = t$l80, sup = t$u80) else list(inf = t$l95, sup = t$u95)
  })
  
  frecuencia <- reactive(if (input$nivel == "80") "1 de cada 10" else "1 de cada 40")
  
  # --- Tarjetas -------------------------------------------------------------
  output$titulo_pron <- renderText(sprintf("Pronóstico a %d %s", input$h,
                                           if (input$h == 1) "mes" else "meses"))
  output$valor_pron <- renderText({
    t <- resultado()$tabla
    paste(fmt(t$media[input$h], 0), "mil viajes")
  })
  output$sub_pron <- renderText(etiqueta_mes(resultado()$tabla$fecha[input$h], largo = TRUE))
  
  output$valor_sup <- renderText(paste(fmt(limites()$sup[input$h], 0), "mil viajes"))
  output$sub_sup <- renderText(sprintf("límite superior al %s %%: la demanda lo superaría en cerca de %s meses",
                                       input$nivel, frecuencia()))
  
  output$valor_crec <- renderText(paste(fmt(resultado()$crecimiento, 1), "%"))
  
  # --- Gráfico --------------------------------------------------------------
  output$grafico <- renderPlot({
    r <- resultado()
    historia <- tibble::as_tibble(r$serie) |>
      dplyr::slice_tail(n = 36) |>
      dplyr::transmute(mes = as.Date(mes), y)
    ultimo <- dplyr::slice_tail(historia, n = 1)
    pron <- tibble::tibble(mes = as.Date(r$tabla$fecha), media = r$tabla$media,
                           inf = limites()$inf, sup = limites()$sup)
    # Se une el último dato observado con el pronóstico para que la línea sea continua
    pron_linea <- dplyr::bind_rows(
      tibble::tibble(mes = ultimo$mes, media = ultimo$y, inf = ultimo$y, sup = ultimo$y), pron)
    
    ggplot() +
      geom_ribbon(data = pron_linea, aes(mes, ymin = inf, ymax = sup),
                  fill = PALETA[["rosa"]], alpha = 0.25) +
      geom_line(data = historia, aes(mes, y), colour = PALETA[["lavanda"]], linewidth = 0.8) +
      geom_line(data = pron_linea, aes(mes, media), colour = PALETA[["rosa"]], linewidth = 1) +
      geom_point(data = pron, aes(mes, media), colour = PALETA[["rosa"]], size = 2.4) +
      labs(x = NULL, y = "Viajes completados (miles)",
           caption = sprintf("Lavanda: últimos 36 meses observados. Rosa: pronóstico y banda al %s %%.",
                             input$nivel)) +
      theme_minimal(base_size = 13) +
      theme(
        plot.background  = element_rect(fill = PALETA[["berenjena"]], colour = NA),
        panel.background = element_rect(fill = PALETA[["berenjena"]], colour = NA),
        panel.grid.major = element_line(colour = "#4A2156"),
        panel.grid.minor = element_blank(),
        text       = element_text(colour = PALETA[["texto"]]),
        axis.text  = element_text(colour = "#CDB8D9"),
        plot.caption = element_text(colour = "#CDB8D9")
      )
  },
  # Tamaño fijo con mínimo: si la ventana es pequeña o el cuadro aún no se ha dibujado,
  # Shiny no recibe un ancho o alto de 0 (error "invalid 'width' or 'height'").
  width  = function() max(session$clientData[["output_grafico_width"]], 500, na.rm = TRUE),
  height = 360)
  
  # --- Tabla ----------------------------------------------------------------
  output$tabla <- renderTable({
    t <- resultado()$tabla
    data.frame(
      Mes = etiqueta_mes(t$fecha),
      "Pronóstico" = fmt(t$media),
      "Límite inferior" = fmt(limites()$inf),
      "Límite superior" = fmt(limites()$sup),
      check.names = FALSE
    )
  }, align = "lrrr", striped = TRUE, width = "100%")
  
  # --- Lectura --------------------------------------------------------------
  output$lectura <- renderUI({
    t <- resultado()$tabla
    h <- input$h
    tagList(
      p(sprintf("Con los datos hasta %s, para %s se esperan %s mil viajes completados.",
                etiqueta_mes(input$corte, largo = TRUE),
                etiqueta_mes(t$fecha[h], largo = TRUE), fmt(t$media[h], 0))),
      p(sprintf(paste0("Si la gerencia fija el ingreso de conductores para atender %s mil viajes ",
                       "(límite superior del intervalo al %s %%), la demanda superaría esa capacidad ",
                       "en cerca de %s meses."),
                fmt(limites()$sup[h], 0), input$nivel, frecuencia())),
      if (h > H_VALIDADO)
        p(class = "small", style = paste0("color:", PALETA[["rosa"]], ";"),
          sprintf(paste0("Atención: en el trabajo el modelo se validó hasta %d meses. ",
                         "A %d meses el pronóstico es solo orientativo."), H_VALIDADO, h)),
      p(class = "small text-muted",
        "En la validación del trabajo, los intervalos bilaterales cubrieron menos de lo prometido, ",
        "pero el límite superior fue compatible con su nivel nominal.")
    )
  })
}

shinyApp(ui, server)