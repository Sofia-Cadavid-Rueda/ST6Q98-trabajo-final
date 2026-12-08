# ejecutar-todo.R
# Script maestro: reproduce el trabajo completo de principio a fin.
#
# Uso:
#   1. Abrir ST6Q98-trabajo-final.Rproj en RStudio.
#   2. Instalar los paquetes del proyecto (solo la primera vez): renv::restore()
#   3. Correr este script: source("ejecutar-todo.R")
#      o desde la terminal, en la raíz del proyecto: Rscript ejecutar-todo.R
#
# Qué produce:
#   - datos/procesados/serie-procesada.csv   serie validada, en log y con su tramo
#   - salidas/tablas/ y salidas/figuras/      tablas y figuras del OE1 a OE4
#   - informe/trabajo_final.html              informe renderizado
#
# Tiempo: la primera ejecución tarda varios minutos (la validación de origen
# móvil usa 1000 trayectorias bootstrap en cada uno de los 27 orígenes).

inicio <- Sys.time()
here::i_am("ejecutar-todo.R")

# -----------------------------------------------------------------------------
# Parámetros del análisis
# -----------------------------------------------------------------------------
FIN_ENTRENAMIENTO <- tsibble::yearmonth("2023 Jul")  # primer origen de la validación
FECHA_CORTE       <- NULL                            # NULL = usar toda la serie
SEMILLA           <- 20261120                        # semilla del bootstrap

# -----------------------------------------------------------------------------
# 1. Funciones del proyecto
# -----------------------------------------------------------------------------
message("1/4 Cargando funciones de R/")
source(here::here("R", "01-descarga.R"))
source(here::here("R", "02-limpieza.R"))

# -----------------------------------------------------------------------------
# 2. Datos: lectura, validación y serie procesada
# -----------------------------------------------------------------------------
message("2/4 Leyendo y validando la serie")
serie <- cargar_serie(hasta = FECHA_CORTE)
validar_serie(serie)
verificar_particion(serie, fin = FIN_ENTRENAMIENTO)
guardar_serie_procesada(serie, fin = FIN_ENTRENAMIENTO)

# -----------------------------------------------------------------------------
# 3. Informe: el qmd corre el OE1, el OE2 y la validación (OE3 y OE4)
#    y guarda las tablas y figuras en salidas/
# -----------------------------------------------------------------------------
message("3/4 Renderizando el informe (incluye el modelado y la validación)")
qmd <- here::here("informe", "trabajo_final.qmd")

# Solo se genera el HTML: no requiere LaTeX y es la salida que se revisa.
# El PDF se genera aparte, cuando se necesite:
#   quarto::quarto_render("informe/trabajo_final.qmd", output_format = "pdf")
renderizar <- function(archivo) {
  if (requireNamespace("quarto", quietly = TRUE)) {
    quarto::quarto_render(archivo, output_format = "html")
  } else {
    estado <- system2("quarto", c("render", shQuote(archivo), "--to", "html"))
    if (!identical(estado, 0L)) stop("quarto render terminó con error")
  }
  TRUE
}

informe_ok <- tryCatch(
  renderizar(qmd),
  error = function(e) {
    message("No se pudo renderizar el informe: ", conditionMessage(e))
    FALSE
  }
)

# -----------------------------------------------------------------------------
# 4. Respaldo: si Quarto no está disponible, el análisis se corre directamente
#    en R para que las salidas se generen igual
# -----------------------------------------------------------------------------
if (!informe_ok) {
  message("4/4 Corriendo el modelado y la validación sin Quarto")
  source(here::here("R", "03-modelos.R"))
  source(here::here("R", "04-validacion.R"))
  mod <- ejecutar_modelado(serie, dir_salidas = here::here("salidas"),
                           fin = FIN_ENTRENAMIENTO, lambda = 0,
                           semilla = SEMILLA)
  val <- ejecutar_validacion(serie, mod$especificacion,
                             dir_salidas = here::here("salidas"),
                             semilla = SEMILLA)
} else {
  message("4/4 Informe renderizado en informe/trabajo_final.html")
}

message(sprintf("Listo en %.1f minutos. Resultados en salidas/ y datos/procesados/",
                as.numeric(difftime(Sys.time(), inicio, units = "mins"))))