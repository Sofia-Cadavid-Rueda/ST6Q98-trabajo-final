# R/01-descarga.R
# Carga de la serie 3 (viajes mensuales, miles) desde datos/crudos/.
# Devuelve un tsibble con indice `mes` y valor `y`.

cargar_serie <- function(ruta = here::here("datos", "crudos", "ST6Q98-serie-3.csv"),
                         hasta = NULL) {
  serie <- readr::read_csv(ruta, show_col_types = FALSE) |>
    dplyr::transmute(mes = tsibble::yearmonth(fecha), y = valor) |>
    tsibble::as_tsibble(index = mes)
  
  if (!is.null(hasta)) {
    serie <- dplyr::filter(serie, mes <= tsibble::yearmonth(hasta))
  }
  serie
}