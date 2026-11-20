# R/02-limpieza.R
# Particion de la serie: tramo de entrenamiento para las decisiones de OE1 y OE2

# El primer origen de la validacion es julio de 2023: lo que se conoce en ese
# momento (enero de 2014 a julio de 2023) es el unico tramo que se mira para decidir.
FIN_ENTRENAMIENTO <- tsibble::yearmonth("2023 Jul")

tramo_entrenamiento <- function(serie, fin = FIN_ENTRENAMIENTO) {
  dplyr::filter(serie, mes <= fin)
}