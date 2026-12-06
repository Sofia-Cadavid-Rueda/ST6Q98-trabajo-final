# ST6Q98: pronóstico de viajes mensuales en la plataforma de movilidad de Puerto Alondra

Trabajo final de Series de Tiempo (Pregrado en Estadística, UNAL Medellín).
Equipo: Mariana Castaño Celis, Sarah Catalina Criollo García y Sofía Cadavid Rueda.

## Estructura del repositorio

```
ST6Q98-trabajo-final/
├── R/                      Funciones del análisis
│   ├── 01-descarga.R       Lectura de la serie
│   ├── 02-limpieza.R       Validación y tramo de entrenamiento
│   ├── 03-modelos.R        OE1 y OE2: transformación, integración, selección y diagnóstico del SARIMA
│   └── 04-validacion.R     OE3 y OE4: origen móvil, MASE, Diebold-Mariano, sensibilidad y cobertura
├── datos/
│   ├── crudos/             Serie original (ST6Q98-serie-3.csv), no se modifica
│   └── procesados/
├── informe/
│   ├── trabajo_final.qmd   Informe en Quarto (fuente)
│   └── trabajo_final.html  Informe renderizado
├── documento/              Versión en LaTeX del trabajo escrito (main.tex y sus figuras)
├── salidas/
│   ├── figuras/            Figuras generadas por el código (PNG)
│   └── tablas/             Tablas (CSV), pronósticos de la validación (RDS) y protocolo
├── app/                    Producto de consulta (hito 6)
├── renv.lock               Versiones de los paquetes
└── ST6Q98-trabajo-final.Rproj
```

## Cómo reproducir

1. Abrir `ST6Q98-trabajo-final.Rproj` en RStudio.
2. Instalar los paquetes con las versiones del proyecto: `renv::restore()`.
3. Renderizar el informe: `quarto::quarto_render("informe/trabajo_final.qmd")`.
   La primera vez tarda varios minutos (validación con bootstrap); luego usa la caché.

Las figuras y tablas quedan en `salidas/`. Las rutas son relativas a la raíz del proyecto (paquete `here`).
