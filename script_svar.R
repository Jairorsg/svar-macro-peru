# ==============================================================================
#
#  TRANSMISIÓN DE SHOCKS INTERNACIONALES EN UNA ECONOMÍA PEQUEÑA Y ABIERTA
#  Estimación SVAR — Precio del cobre, tasa FED → PEN/USD, BCRP, IPC
#  Perú | Datos mensuales 2010–2024
#
#  Autor  : Jairo Roberto Sequeiros Gallegos
#  Fecha  : Abril 2026
#  Método : VAR estructural (SVAR) con identificación por restricciones de impacto
#           (descomposición de Cholesky recursiva)
#
#  Estructura del script:
#    §1  Gestión de paquetes
#    §2  Sistema visual "Titanium" — tema + paleta + utilidades
#    §3  Carga y validación de datos
#    §4  Análisis exploratorio (EDA)
#    §5  Pruebas de raíz unitaria (ADF, PP, KPSS)
#    §6  Selección de rezagos óptimos
#    §7  Estimación VAR reducida + diagnósticos
#    §8  Estimación SVAR (restricciones de impacto contemporáneo)
#    §9  Funciones impulso-respuesta (IRF)
#   §10  Descomposición de varianza del error de pronóstico (FEVD)
#   §11  Descomposición histórica de shocks (HD)
#   §12  Exportación de resultados
#
#  Reproducibilidad: set.seed(42) | R >= 4.2.0
#  Repositorio     : https://github.com/jsequeiros/svar-peru-shocks
#
# ==============================================================================


# §1  GESTIÓN DE PAQUETES ======================================================
# [FIX] Validación explícita
r_ver <- as.numeric(paste(R.version$major,
                          sub("\\..*", "", R.version$minor),
                          sep = "."))
if (r_ver < 4.2) stop("Se requiere R >= 4.2.0. Versión actual: ", R.version.string)

pkgs_core <- c(
  # Series de tiempo
  "readxl",       # Lectura de archivos Excel
  "vars",         # VAR/SVAR, IRF, FEVD
  "urca",         # Raíz unitaria: ADF, PP, KPSS, Johansen
  "tseries",      # Pruebas complementarias de series de tiempo
  "mFilter",      # Filtros HP y Baxter-King
  "tsDyn",        # Modelos no lineales de series de tiempo (TVAR, SETAR)
  # Manipulación de datos
  "tidyverse",    # Ecosistema tidyverse completo
  "lubridate",    # Manejo profesional de fechas
  "zoo",          # Series irregulares y rolling functions
  "xts",          # Series indexadas por fecha
  "slider",       # Rolling window con semántica tidyverse
  # Visualización avanzada
  "patchwork",    # Composición de múltiples paneles
  "ggtext",       # HTML/Markdown en títulos ggplot2
  "scales",       # Formateo de ejes
  "ggrepel",      # Etiquetas no superpuestas
  "RColorBrewer", # Paletas perceptualmente validadas
  "ggridges",     # Ridgeline plots para distribuciones
  "ggdist",       # Distribuciones e intervalos de incertidumbre
  "colorspace",   # Manipulación avanzada de espacios de color
  # Estadística complementaria
  "moments",      # Asimetría y curtosis
  "lmtest",       # Tests de diagnóstico para modelos lineales
  "sandwich",     # Errores estándar robustos (HAC)
  "strucchange",  # Pruebas de cambio estructural (CUSUM, Chow)
  # Tablas y reportes
  "knitr",        # Reportes reproducibles
  "kableExtra",   # Tablas HTML/LaTeX con estilos avanzados
  "stargazer",    # Tablas de regresión formato publicación
  "broom",        # Tidying de objetos estadísticos
  "gt",           # Grammar of Tables — tablas de publicación
  "gtExtras"      # Extensiones para gt (sparklines, íconos, colores)
)

pkgs_opcionales <- c("MTS")

missing_core <- pkgs_core[!(pkgs_core %in% rownames(installed.packages()))]
if (length(missing_core) > 0) {
  message(sprintf("\nInstalando %d paquete(s) principales: %s\n",
                  length(missing_core), paste(missing_core, collapse = ", ")))
  install.packages(missing_core, dependencies = TRUE,
                   repos = "https://cloud.r-project.org", quiet = TRUE)
}

invisible(lapply(pkgs_core, function(p)
  suppressMessages(library(p, character.only = TRUE))))

for (p_opt in pkgs_opcionales) {
  if (!requireNamespace(p_opt, quietly = TRUE)) {
    message(sprintf(
      "Paquete opcional '%s' no disponible. Funcionalidades asociadas omitidas.", p_opt))
  } else {
    suppressMessages(library(p_opt, character.only = TRUE))
  }
}

options(scipen = 999, digits = 6, warn = 0, stringsAsFactors = FALSE)
set.seed(42)

cat(sprintf(
  "\n%s\n  Sesión iniciada : %s\n  R version       : %s\n  Platform        : %s\n%s\n",
  strrep("─", 65),
  format(Sys.time(), "%Y-%m-%d %H:%M:%S"),
  paste(R.version$major, R.version$minor, sep = "."),
  R.version$platform,
  strrep("─", 65)
))


# §2  SISTEMA VISUAL "TITANIUM" ================================================
theme_titanium <- function(base_size   = 12,
                           base_family = "sans",
                           grid_x      = FALSE,
                           legend_pos  = "top") {
  
  theme_minimal(base_family = base_family, base_size = base_size) +
    theme(
      plot.title    = element_markdown(
        face = "bold", size = base_size * 1.35, color = "#1a242f",
        margin = margin(b = 6), lineheight = 1.2
      ),
      plot.subtitle = element_text(
        size = base_size * 1.0, color = "#546e7a",
        margin = margin(b = 14), lineheight = 1.3
      ),
      plot.caption  = element_text(
        size = base_size * 0.78, color = "#90a4ae",
        hjust = 0, margin = margin(t = 12), lineheight = 1.4
      ),
      plot.title.position   = "plot",
      plot.caption.position = "plot",
      axis.title            = element_text(face = "bold", size = base_size * 0.88,
                                           color = "#37474f"),
      axis.title.x          = element_text(margin = margin(t = 8)),
      axis.title.y          = element_text(margin = margin(r = 8)),
      axis.text             = element_text(size = base_size * 0.82, color = "#455a64"),
      axis.line.x           = element_line(color = "#b0bec5", linewidth = 0.6),
      axis.ticks.x          = element_line(color = "#b0bec5", linewidth = 0.5),
      axis.ticks.length     = unit(3, "pt"),
      panel.grid.major.y    = element_line(color = "#eceff1", linewidth = 0.45),
      panel.grid.minor.y    = element_blank(),
      panel.grid.major.x    = if (grid_x)
        element_line(color = "#eceff1", linewidth = 0.3)
      else element_blank(),
      panel.grid.minor.x    = element_blank(),
      legend.position       = legend_pos,
      legend.justification  = "left",
      legend.title          = element_blank(),
      legend.text           = element_text(size = base_size * 0.88, color = "#37474f"),
      legend.key.size       = unit(0.85, "lines"),
      legend.spacing.x      = unit(0.4, "cm"),
      legend.background     = element_blank(),
      strip.text            = element_text(face = "bold", size = base_size * 0.88,
                                           color = "#1a242f"),
      strip.background      = element_rect(fill = "#eceff1", color = NA),
      plot.margin           = margin(18, 18, 12, 18),
      plot.background       = element_rect(fill = "white", color = NA),
      panel.background      = element_rect(fill = "white", color = NA),
      panel.border          = element_blank()
    )
}

theme_titanium_dark <- function(base_size = 12, base_family = "sans") {
  theme_titanium(base_size = base_size, base_family = base_family) +
    theme(
      plot.title         = element_markdown(face = "bold", color = "#eceff1",
                                            size = base_size * 1.35),
      plot.subtitle      = element_text(color = "#90a4ae"),
      plot.caption       = element_text(color = "#546e7a"),
      axis.title         = element_text(color = "#b0bec5"),
      axis.text          = element_text(color = "#78909c"),
      axis.line.x        = element_line(color = "#37474f", linewidth = 0.6),
      axis.ticks.x       = element_line(color = "#37474f"),
      panel.grid.major.y = element_line(color = "#263238", linewidth = 0.45),
      strip.background   = element_rect(fill = "#263238"),
      strip.text         = element_text(color = "#cfd8dc"),
      legend.text        = element_text(color = "#b0bec5"),
      plot.background    = element_rect(fill = "#1a242f", color = NA),
      panel.background   = element_rect(fill = "#1a242f", color = NA)
    )
}

theme_set(theme_titanium())

colores_macro <- c(
  cobre      = "#d35400",
  tasa_fed   = "#1565c0",
  tc         = "#2e7d32",
  tasa_bcrp  = "#6a1b9a",
  ipc        = "#b71c1c",
  neutro     = "#546e7a",
  acento     = "#f57f17",
  positivo   = "#00695c",
  negativo   = "#c62828"
)

get_color <- function(variable) {
  color <- colores_macro[variable]
  if (is.na(color)) {
    warning(sprintf("Variable '%s' no encontrada en paleta. Devolviendo neutro.", variable))
    return(unname(colores_macro["neutro"]))
  }
  unname(color)
}

scale_color_macro <- function(...) scale_color_manual(values = colores_macro, ...)
scale_fill_macro  <- function(...) scale_fill_manual(values  = colores_macro, ...)

guardar_grafico <- function(grafico,
                            nombre_archivo,
                            directorio = "graficos",
                            ancho = 12, alto = 7,
                            dpi = 300, formato = "png") {
  if (!dir.exists(directorio)) dir.create(directorio, recursive = TRUE)
  ruta <- file.path(directorio, paste0(nombre_archivo, ".", formato))
  ggsave(filename = ruta, plot = grafico,
         width = ancho, height = alto, dpi = dpi, bg = "white")
  message(sprintf("Guardado: %s (%.0fx%.0f px @ %d DPI)",
                  ruta, ancho * dpi, alto * dpi, dpi))
  invisible(ruta)
}

agregar_evento <- function(fecha, etiqueta, color = "#78909c",
                           linetype = "dashed", alpha_linea = 0.7) {
  list(
    geom_vline(xintercept = as.numeric(as.Date(fecha)),
               color = color, linetype = linetype,
               linewidth = 0.45, alpha = alpha_linea),
    annotate("text", x = as.Date(fecha), y = Inf, label = etiqueta,
             color = color, size = 2.6, angle = 90,
             hjust = 1.15, vjust = 0.4, fontface = "italic")
  )
}

agregar_banda <- function(fecha_inicio, fecha_fin,
                          color = "#ef9a9a", alpha = 0.12, etiqueta = NULL) {
  capas <- list(
    annotate("rect",
             xmin = as.Date(fecha_inicio), xmax = as.Date(fecha_fin),
             ymin = -Inf, ymax = Inf, fill = color, alpha = alpha)
  )
  if (!is.null(etiqueta)) {
    mid <- as.Date(fecha_inicio) +
      as.numeric(as.Date(fecha_fin) - as.Date(fecha_inicio)) / 2
    capas <- c(capas, list(
      annotate("text", x = mid, y = Inf, label = etiqueta,
               color = "#b71c1c", size = 2.8, vjust = 1.5, fontface = "italic")
    ))
  }
  capas
}

tabla_descriptiva_gt <- function(datos,
                                 titulo    = "Estadísticas descriptivas",
                                 subtitulo = "Perú 2010–2024 | Frecuencia mensual") {
  datos |>
    pivot_longer(everything(), names_to = "Variable", values_to = "Valor") |>
    group_by(Variable) |>
    summarise(
      N          = sum(!is.na(Valor)),
      Media      = mean(Valor,   na.rm = TRUE),
      Mediana    = median(Valor, na.rm = TRUE),
      Desv_Std   = sd(Valor,     na.rm = TRUE),
      CV_pct     = (sd(Valor, na.rm = TRUE) / abs(mean(Valor, na.rm = TRUE))) * 100,
      Minimo     = min(Valor,    na.rm = TRUE),
      Maximo     = max(Valor,    na.rm = TRUE),
      Asimetria  = moments::skewness(Valor, na.rm = TRUE),
      Curtosis   = moments::kurtosis(Valor, na.rm = TRUE),
      .groups    = "drop"
    ) |>
    mutate(across(where(is.numeric), \(x) round(x, 4))) |>
    gt() |>
    tab_header(title = titulo, subtitle = subtitulo) |>
    fmt_number(columns = where(is.numeric), decimals = 4) |>
    tab_style(
      style     = list(cell_fill(color = "#eceff1"), cell_text(weight = "bold")),
      locations = cells_column_labels()
    ) |>
    opt_row_striping() |>
    tab_source_note("Fuente: BCRP, reserva federal, CME group. Elaboración propia.") |>
    opt_table_font(font = "Arial")
}

# §3  CARGA Y VALIDACIÓN DE DATOS ==============================================
VARIABLES_SVAR <- c("cobre", "tasa_fed", "tc", "tasa_bcrp", "ipc")
COLUMNAS_REQ   <- c("fecha", VARIABLES_SVAR)
FREQ           <- 12L
PERIODO_INICIO <- as.Date("2010-01-01")
PERIODO_FIN    <- as.Date("2024-12-31")

cat("Selecciona tu archivo Excel (.xlsx) en la ventana emergente...\n")
RUTA_DATOS <- file.choose()

if (!file.exists(RUTA_DATOS)) stop("No se pudo acceder al archivo seleccionado.")

datos_raw <- tryCatch(
  read_excel(RUTA_DATOS, sheet = 1),
  error = function(e) stop(sprintf("Error al leer Excel: %s", e$message))
)

message(sprintf("Datos cargados: %s | %d filas x %d columnas",
                basename(RUTA_DATOS), nrow(datos_raw), ncol(datos_raw)))

names(datos_raw) <- names(datos_raw) |>
  tolower() |>
  gsub(pattern = "[ /\\-]", replacement = "_") |>
  iconv(from = "UTF-8", to = "ASCII//TRANSLIT")

cols_faltantes <- setdiff(COLUMNAS_REQ, names(datos_raw))
if (length(cols_faltantes) > 0) {
  stop(sprintf("Columnas requeridas no encontradas: %s\nDisponibles: %s",
               paste(cols_faltantes, collapse = ", "),
               paste(names(datos_raw), collapse = ", ")))
}

# [FIX] Conversión de fecha
parsear_fecha <- function(x) {
  if (inherits(x, c("Date", "POSIXct", "POSIXlt"))) {
    return(as.Date(floor_date(as.POSIXct(x), "month")))
  }
  x_chr <- trimws(as.character(x))
  # Formato "YYYY-MM" o "YYYY/MM"
  if (all(grepl("^\\d{4}[/\\-]\\d{2}$", x_chr), na.rm = TRUE)) {
    return(ymd(paste0(sub("[/\\-]", "-", x_chr), "-01")))
  }
  # Formato
  parsed <- suppressWarnings(ymd(x_chr))
  if (any(!is.na(parsed))) return(floor_date(parsed, "month"))
  # Número de serie de Excel
  if (is.numeric(x)) return(as.Date(x, origin = "1899-12-30"))
  stop("Formato de fecha no reconocido en la columna 'fecha'. ",
       "Use 'YYYY-MM' o 'YYYY-MM-DD'.")
}

datos <- datos_raw |>
  select(all_of(COLUMNAS_REQ)) |>
  mutate(
    fecha = parsear_fecha(fecha),
    across(all_of(VARIABLES_SVAR), as.numeric)
  ) |>
  filter(!is.na(fecha),
         fecha >= PERIODO_INICIO,
         fecha <= PERIODO_FIN) |>
  arrange(fecha)

# [ADD] Validación de continuidad temporal
fechas_esperadas <- seq(min(datos$fecha), max(datos$fecha), by = "month")
fechas_faltantes <- setdiff(as.character(fechas_esperadas),
                            as.character(datos$fecha))
if (length(fechas_faltantes) > 0) {
  warning(sprintf("Se detectaron %d mes(es) faltante(s) en la secuencia temporal:\n  %s",
                  length(fechas_faltantes),
                  paste(head(fechas_faltantes, 6), collapse = ", ")))
}

reporte_na <- datos |>
  select(-fecha) |>
  summarise(across(everything(), \(x) sum(is.na(x)))) |>
  pivot_longer(everything(), names_to = "Variable", values_to = "NAs")

if (any(reporte_na$NAs > 0)) {
  warning("Valores faltantes detectados. Aplicando interpolación lineal (zoo::na.approx).")
  print(reporte_na |> filter(NAs > 0))
  datos <- datos |>
    mutate(across(all_of(VARIABLES_SVAR),
                  \(x) zoo::na.approx(x, na.rm = FALSE)))
} else {
  message("Sin valores faltantes en el período de análisis.")
}

# [ADD] Validación de mínimo de observaciones por variable
n_obs_total <- nrow(datos)
if (n_obs_total < 60) {
  stop(sprintf(
    "Insuficientes observaciones (%d). Se recomiendan ≥ 60 obs. mensuales para SVAR.",
    n_obs_total))
}

ts_macro <- ts(
  data      = datos |> select(all_of(VARIABLES_SVAR)),
  start     = c(year(min(datos$fecha)), month(min(datos$fecha))),
  frequency = FREQ
)

message(sprintf("Serie temporal: %d obs. | %s → %s | Frecuencia: mensual",
                nrow(datos),
                format(min(datos$fecha), "%b-%Y"),
                format(max(datos$fecha), "%b-%Y")))
glimpse(datos)

# §4  ANÁLISIS EXPLORATORIO DE DATOS (EDA) =====================================
cat(sprintf("\n%s\nESTADÍSTICAS DESCRIPTIVAS\n%s\n",
            strrep("─", 60), strrep("─", 60)))
tabla_descriptiva_gt(datos |> select(all_of(VARIABLES_SVAR))) |> print()

eventos_historicos <- list(
  list(fecha = "2013-05-01", label = "Taper\nTantrum"),
  list(fecha = "2015-12-01", label = "Alza FED"),
  list(fecha = "2020-03-01", label = "COVID-19"),
  list(fecha = "2022-02-01", label = "Guerra\nUcrania")
)

graficar_serie <- function(datos, variable, titulo_var, unidad_y,
                           color_linea, mostrar_eventos = TRUE) {
  
  p <- ggplot(datos, aes(x = fecha, y = .data[[variable]])) +
    geom_area(fill = color_linea, alpha = 0.07) +
    geom_line(color = color_linea, linewidth = 0.85) +
    scale_x_date(date_labels = "%Y", date_breaks = "2 years",
                 expand = expansion(mult = 0.01)) +
    scale_y_continuous(labels = comma_format(decimal.mark = ".", big.mark = ","),
                       expand = expansion(mult = c(0.05, 0.08))) +
    labs(
      title    = titulo_var,
      subtitle = sprintf("Perú, 2010–2024 | N = %d obs.", nrow(datos)),
      x = NULL, y = unidad_y,
      caption  = "Fuente: BCRP, CME group, reserva federal. Elaboración propia."
    )
  
  if (mostrar_eventos) {
    for (ev in eventos_historicos) {
      fd <- as.Date(ev$fecha)
      if (fd >= min(datos$fecha) && fd <= max(datos$fecha)) {
        p <- p + agregar_evento(ev$fecha, ev$label)
      }
    }
  }
  p
}

p_cobre <- graficar_serie(datos, "cobre",     "**Precio del cobre**",       "US$/TM",       get_color("cobre"))
p_fed   <- graficar_serie(datos, "tasa_fed",  "**Tasa de la FED**",         "% anual",      get_color("tasa_fed"))
p_tc    <- graficar_serie(datos, "tc",        "**Tipo de cambio** PEN/USD", "PEN/USD",      get_color("tc"))
p_bcrp  <- graficar_serie(datos, "tasa_bcrp", "**Tasa BCRP**",              "% anual",      get_color("tasa_bcrp"))
p_ipc   <- graficar_serie(datos, "ipc",       "**Inflación (IPC)**",        "Var. % anual", get_color("ipc"))

panel_series <- (p_cobre | p_fed | p_tc) / (p_bcrp | p_ipc) +
  plot_annotation(
    title    = "**Transmisión de shocks internacionales — Perú 2010–2024**",
    subtitle = "Variables en niveles | Líneas discontinuas: eventos económicos de referencia",
    caption  = "Estimación SVAR | Jairo Roberto Sequeiros Gallegos | Abril 2026",
    theme    = theme_titanium() +
      theme(plot.title    = element_markdown(size = 17, face = "bold", color = "#1a242f"),
            plot.subtitle = element_text(size = 11, color = "#546e7a"),
            plot.caption  = element_text(size = 9,  color = "#90a4ae"))
  )

print(panel_series)
guardar_grafico(panel_series, "01_series_en_niveles", ancho = 16, alto = 10)

mat_cor <- datos |>
  select(all_of(VARIABLES_SVAR)) |>
  cor(use = "complete.obs", method = "pearson")

df_cor <- mat_cor |>
  as.data.frame() |>
  rownames_to_column("var1") |>
  pivot_longer(-var1, names_to = "var2", values_to = "correlacion") |>
  mutate(
    var1 = factor(var1, levels = colnames(mat_cor)),
    var2 = factor(var2, levels = rev(colnames(mat_cor)))
  )

etiquetas_ejes <- c("Cobre", "Tasa FED", "Tipo Cambio", "Tasa BCRP", "IPC")

p_correlacion <- ggplot(df_cor, aes(x = var1, y = var2, fill = correlacion)) +
  geom_tile(color = "white", linewidth = 0.8) +
  geom_text(
    aes(label = sprintf("%.2f", correlacion),
        color = ifelse(abs(correlacion) > 0.5, "white", "#2c3e50")),
    size = 4, fontface = "bold", show.legend = FALSE
  ) +
  scale_fill_gradientn(
    colours = c("#1565c0", "#64b5f6", "white", "#ef9a9a", "#c62828"),
    limits  = c(-1, 1), name = "Pearson",
    breaks  = c(-1, -0.5, 0, 0.5, 1)
  ) +
  scale_color_identity() +
  scale_x_discrete(labels = etiquetas_ejes) +
  scale_y_discrete(labels = rev(etiquetas_ejes)) +
  coord_fixed() +
  labs(
    title    = "**Matriz de correlaciones** entre variables macroeconómicas",
    subtitle = "Coeficientes de Pearson | Perú 2010–2024 (niveles)",
    x = NULL, y = NULL,
    caption  = "Elaboración propia."
  ) +
  theme_titanium() +
  theme(axis.text.x      = element_text(angle = 30, hjust = 1),
        legend.position  = "right",
        legend.key.height = unit(1.8, "cm"))

print(p_correlacion)
guardar_grafico(p_correlacion, "02_matriz_correlaciones", ancho = 8, alto = 7)

p_distribuciones <- datos |>
  select(all_of(VARIABLES_SVAR)) |>
  pivot_longer(everything(), names_to = "variable", values_to = "valor") |>
  mutate(variable = factor(variable, levels = VARIABLES_SVAR)) |>
  ggplot(aes(x = valor, y = variable, fill = variable, color = variable)) +
  ggridges::geom_density_ridges(alpha = 0.5, scale = 1.2,
                                rel_min_height = 0.01) +
  scale_fill_macro() +
  scale_color_macro() +
  labs(
    title    = "**Distribución marginal** de variables macroeconómicas",
    subtitle = "Estimación de densidad kernel | Perú 2010–2024",
    x = "Valor", y = NULL,
    caption  = "Elaboración propia."
  ) +
  theme_titanium() +
  theme(legend.position = "none")

print(p_distribuciones)
guardar_grafico(p_distribuciones, "02b_distribuciones_marginales", ancho = 10, alto = 7)


# §5  PRUEBAS DE RAÍZ UNITARIA =================================================
# ADF  : H0 = raíz unitaria (no estacionaria)
# PP   : H0 = raíz unitaria (robusto a heteroscedasticidad)
# KPSS : H0 = estacionaria  ← hipótesis inversa; rechazar H0 → no estacionaria

prueba_raiz_unitaria <- function(serie, nombre_var) {
  
  adf  <- ur.df(serie,  type = "trend", selectlags = "AIC")
  pp   <- ur.pp(serie,  type = "Z-tau", model = "trend")
  kpss <- ur.kpss(serie, type = "tau",  lags = "short")
  
  est_adf  <- adf@teststat[1]
  crit_adf <- adf@cval[1, "5pct"]
  
  # [FIX]
  est_pp  <- as.numeric(pp@teststat)
  crit_pp <- pp@cval[1, "5pct"]
  
  # [FIX]
  est_kpss  <- as.numeric(kpss@teststat)
  crit_kpss <- as.numeric(kpss@cval[1, "5pct"])
  
  tibble(
    Variable        = toupper(nombre_var),
    `Est. ADF`      = round(est_adf,  3),
    `Crit. ADF 5%`  = round(crit_adf, 3),
    `ADF`           = if_else(est_adf  < crit_adf,  "I(0) ✓", "I(1) ✗"),
    `Est. PP`       = round(est_pp,   3),
    `PP`            = if_else(est_pp   < crit_pp,   "I(0) ✓", "I(1) ✗"),
    `Est. KPSS`     = round(est_kpss,  3),
    `Crit. KPSS 5%` = round(crit_kpss, 3),
    # KPSS: rechazar H0 (est > crit) implica no estacionariedad → I(1)
    `KPSS`          = if_else(est_kpss < crit_kpss, "I(0) ✓", "I(1) ✗")
  )
}

cat(sprintf("\n%s\nPRUEBAS DE RAÍZ UNITARIA — Niveles\n%s\n",
            strrep("─", 65), strrep("─", 65)))

resultados_rau <- map_dfr(VARIABLES_SVAR, \(v) {
  prueba_raiz_unitaria(na.omit(datos[[v]]), v)
})
print(knitr::kable(resultados_rau, format = "simple", align = "lcccccccc"))

cat(sprintf("\n%s\nPRUEBAS DE RAÍZ UNITARIA — Primera diferencia\n%s\n",
            strrep("─", 65), strrep("─", 65)))

resultados_rau_diff <- map_dfr(VARIABLES_SVAR, \(v) {
  prueba_raiz_unitaria(na.omit(diff(datos[[v]])), paste0("D.", v))
})
print(knitr::kable(resultados_rau_diff, format = "simple", align = "lcccccccc"))

cat(sprintf("\n%s\nCOINTEGRACIÓN — Test de Johansen (traza)\n%s\n",
            strrep("─", 65), strrep("─", 65)))

test_johansen <- ca.jo(ts_macro, type = "trace", ecdet = "const", K = 2)
summary(test_johansen)

cat(sprintf("\n%s\nCAMBIO ESTRUCTURAL — Prueba de Chow generalizada (CUSUM)\n%s\n",
            strrep("─", 65), strrep("─", 65)))

for (v in VARIABLES_SVAR) {
  serie_ts <- ts(datos[[v]], start = c(year(min(datos$fecha)),
                                       month(min(datos$fecha))), frequency = FREQ)
  ef_cusum <- efp(serie_ts ~ 1, type = "OLS-CUSUM")
  cat(sprintf("  %s — p-value CUSUM: %.4f\n", toupper(v),
              sctest(ef_cusum)$p.value))
}

# §6  SELECCIÓN DE REZAGOS ÓPTIMOS =============================================
datos_diff <- datos |>
  select(all_of(VARIABLES_SVAR)) |>
  mutate(across(everything(), \(x) c(NA, diff(x)))) |>
  slice(-1)

ts_diff <- ts(datos_diff,
              frequency = FREQ,
              start     = c(year(min(datos$fecha)),
                            month(min(datos$fecha)) + 1))

sel_rezagos <- VARselect(y = ts_diff, lag.max = 12, type = "const")

cat(sprintf("\n%s\nSELECCIÓN DE REZAGOS criterios de información)\n%s\n",
            strrep("─", 65), strrep("─", 65)))
print(sel_rezagos$criteria |> round(4))

p_optimo <- as.integer(unname(sel_rezagos$selection["SC(n)"]))

if (p_optimo < 1L) {
  warning("SC seleccionó p = 0; se fuerza p = 1 como mínimo estructural.")
  p_optimo <- 1L
}
cat(sprintf("\nRezago óptimo seleccionado (SC/BIC): p = %d\n\n", p_optimo))

df_criterios <- sel_rezagos$criteria |>
  t() |>
  as.data.frame() |>
  rownames_to_column("Rezago") |>
  mutate(Rezago = as.integer(Rezago)) |>
  pivot_longer(-Rezago, names_to = "Criterio", values_to = "Valor")

p_rezagos <- ggplot(df_criterios, aes(x = Rezago, y = Valor, color = Criterio)) +
  geom_line(linewidth = 0.9) +
  geom_point(size = 2.5) +
  geom_vline(xintercept = p_optimo, linetype = "dashed",
             color = colores_macro["acento"], linewidth = 0.7) +
  annotate("text", x = p_optimo + 0.2, y = Inf,
           label = sprintf("p = %d (SC)", p_optimo),
           color = colores_macro["acento"], size = 3.2,
           hjust = 0, vjust = 1.5, fontface = "bold") +
  scale_x_continuous(breaks = 1:12) +
  facet_wrap(~ Criterio, scales = "free_y", ncol = 2) +
  labs(
    title    = "**Criterios de información** para selección de rezagos",
    subtitle = "Mínimo de cada criterio indica el rezago óptimo",
    x = "Número de rezagos (p)", y = "Valor del criterio",
    caption  = "AIC: Akaike | HQ: Hannan-Quinn | SC: Schwarz/BIC | FPE: Error de predicción final"
  ) +
  theme_titanium() +
  theme(legend.position = "none")

print(p_rezagos)
guardar_grafico(p_rezagos, "03_seleccion_rezagos", ancho = 12, alto = 7)

dummy_mat <- matrix(0, nrow = nrow(datos), ncol = 1)
colnames(dummy_mat) <- "shock_covid"

meses_anomalos <- which(datos$fecha >= as.Date("2020-03-01") & 
                          datos$fecha <= as.Date("2020-12-31"))

dummy_mat[meses_anomalos, 1] <- 1

exogenas_final <- dummy_mat[-1, , drop = FALSE]

cat("✅ Matriz de variables exógenas creada. Periodo COVID-19 aislado.\n")

# §7  ESTIMACIÓN VAR REDUCIDA + DIAGNÓSTICOS ===================================
var_reducido <- vars::VAR(
  y      = ts_diff, 
  p      = p_optimo, 
  type   = "const", 
  season = NULL,
  exogen = exogenas_final
)

cat(sprintf("\n%s\nVAR REDUCIDO — p = %d rezago(s)\n%s\n",
            strrep("─", 65), p_optimo, strrep("─", 65)))
summary(var_reducido)

serial_test <- serial.test(var_reducido, lags.pt = 16, type = "PT.asymptotic")
arch_test   <- arch.test(var_reducido,   lags.multi = 5, multivariate.only = TRUE)
norm_test   <- normality.test(var_reducido, multivariate.only = TRUE)

cat("\nDiagnóstico — Autocorrelación serial (Portmanteau, h=16):\n")
print(serial_test)
cat("\nDiagnóstico — ARCH multivariado (h=5):\n")
print(arch_test)
cat("\nDiagnóstico — Normalidad multivariada (Jarque-Bera):\n")
print(norm_test)

residuos_ipc <- residuals(var_reducido)[, "ipc"]
acf(residuos_ipc, main = "Correlograma de residuos — IPC",
    col = "#1a242f", lwd = 2, lag.max = 24)

raices_modulus  <- roots(var_reducido, modulus = TRUE)
raices_complejas <- roots(var_reducido, modulus = FALSE)

df_raices <- tibble(
  Real       = Re(raices_complejas),
  Imaginario = Im(raices_complejas),
  Modulo     = raices_modulus,
  Estable    = raices_modulus < 1
)

p_estabilidad <- ggplot(df_raices, aes(x = Real, y = Imaginario)) +
  annotate("path",
           x = cos(seq(0, 2 * pi, length.out = 200)),
           y = sin(seq(0, 2 * pi, length.out = 200)),
           color = "#90a4ae", linetype = "dashed", linewidth = 0.6) +
  geom_vline(xintercept = 0, color = "#eceff1") +
  geom_hline(yintercept = 0, color = "#eceff1") +
  geom_point(aes(color = Estable, size = Estable), shape = 19) +
  geom_text(aes(label = sprintf("%.3f", Modulo)),
            vjust = -0.8, size = 2.8, color = "#546e7a") +
  scale_color_manual(values = c("TRUE" = "#27ae60", "FALSE" = "#c62828"),
                     labels = c("TRUE" = "Estable", "FALSE" = "Inestable")) +
  scale_size_manual(values  = c("TRUE" = 3.5,       "FALSE" = 5)) +
  labs(
    title    = "**Estabilidad del modelo VAR**",
    subtitle = "Raíces del polinomio característico — todas deben estar dentro del círculo unitario",
    x = "Eje real", y = "Eje imaginario",
    caption  = "Sistema estable si y solo si todos los módulos < 1."
  ) +
  coord_equal() +
  theme_titanium() +
  theme(legend.position = "bottom")

print(p_estabilidad)
guardar_grafico(p_estabilidad, "04_estabilidad_var", ancho = 8, alto = 8)

cat(sprintf("\nEstabilidad del sistema: %s\n",
            if (all(raices_modulus < 1)) "ESTABLE (todos los módulos < 1)"
            else "INESTABLE — revisar especificación"))

# [ADD] Pruebas de causalidad de Granger ----------------------------------------
# Justifican el ordenamiento causal recursivo utilizado en la descomposición
# de Cholesky del SVAR. H0: la variable X no Granger-causa a la variable Y.
cat(sprintf("\n%s\nCAUSALIDAD DE GRANGER\n%s\n",
            strrep("─", 65), strrep("─", 65)))

pares_granger <- list(
  list(causa = "cobre",    efecto = "tc"),
  list(causa = "cobre",    efecto = "tasa_bcrp"),
  list(causa = "cobre",    efecto = "ipc"),
  list(causa = "tasa_fed", efecto = "tc"),
  list(causa = "tasa_fed", efecto = "tasa_bcrp"),
  list(causa = "tasa_fed", efecto = "ipc"),
  list(causa = "tc",       efecto = "tasa_bcrp"),
  list(causa = "tc",       efecto = "ipc"),
  list(causa = "tasa_bcrp",efecto = "ipc")
)

resultados_granger <- map_dfr(pares_granger, \(par) {
  gt_res <- causality(var_reducido, cause = par$causa)$Granger
  tibble(
    Causa         = toupper(par$causa),
    Efecto        = toupper(par$efecto),
    `Est. F`      = round(as.numeric(gt_res$statistic), 3),
    `GL`          = paste(gt_res$parameter, collapse = "/"),
    `p-valor`     = round(gt_res$p.value, 4),
    `Significancia` = case_when(
      gt_res$p.value < 0.01 ~ "*** (1%)",
      gt_res$p.value < 0.05 ~ "**  (5%)",
      gt_res$p.value < 0.10 ~ "*   (10%)",
      TRUE                  ~ "—  (n.s.)"
    )
  )
})

print(knitr::kable(resultados_granger, format = "simple", align = "llcccl"))
cat("\nNota: H0 = la variable CAUSA no Granger-causa a la variable EFECTO.\n")

# [ADD] Pronóstico VAR (h = 12 meses) ------------------------------------------
# Muestra la capacidad predictiva del modelo y los intervalos de confianza.
# 1. Creacion de la variable dummy
dummy_futura <- matrix(0, nrow = 12, ncol = 1)
colnames(dummy_futura) <- "shock_covid"

# 2. Pronóstico con la dummy futura incluida
pronostico_var <- predict(var_reducido, n.ahead = 12, ci = 0.95, dumvar = dummy_futura)

# 3. Extraccion de datos
df_pronostico <- map_dfr(VARIABLES_SVAR, \(v) {
  fcst <- pronostico_var$fcst[[v]]
  tibble(
    variable  = v,
    horizonte = seq_len(nrow(fcst)),
    punto     = fcst[, "fcst"],
    ci_lo     = fcst[, "lower"],
    ci_hi     = fcst[, "upper"]
  )
})

# 4. Construcción del gráfico
p_pronostico <- ggplot(df_pronostico,
                       aes(x = horizonte, y = punto, color = variable,
                           fill = variable)) +
  geom_ribbon(aes(ymin = ci_lo, ymax = ci_hi), alpha = 0.15, color = NA) +
  geom_line(linewidth = 0.9) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "#90a4ae", linewidth = 0.4) +
  facet_wrap(~ variable, scales = "free_y", ncol = 3,
             labeller = labeller(variable = setNames(
               c("Cobre", "Tasa FED", "Tipo cambio", "Tasa BCRP", "IPC"),
               VARIABLES_SVAR))) +
  scale_color_macro() +
  scale_fill_macro() +
  scale_x_continuous(breaks = 1:12) +
  labs(
    title    = "**Pronóstico VAR** — Primeras diferencias",
    subtitle = "Horizonte 12 meses | IC 95% | Condicional al final de muestra",
    x        = "Meses hacia adelante",
    y        = "Primera diferencia",
    caption  = "Elaboración propia. Pronóstico asume un escenario libre de crisis (dummy = 0)."
  ) +
  theme_titanium() +
  theme(legend.position = "none")

print(p_pronostico)
guardar_grafico(p_pronostico, "04b_pronostico_var_12m", ancho = 14, alto = 7)

# §8  ESTIMACIÓN SVAR — RESTRICCIONES DE IMPACTO CONTEMPORÁNEO ================
# Ordenamiento causal (Cholesky recursivo):
#   1. cobre     — exógeno: mercados internacionales de commodities
#   2. tasa_fed  — exógeno: política monetaria de EE.UU.
#   3. tc        — primer canal de transmisión doméstico
#   4. tasa_bcrp — responde a tipo de cambio y contexto externo
#   5. ipc       — responde a todos los anteriores con rezago

n_vars <- length(VARIABLES_SVAR)

# Matriz A: triangular inferior con 1s en diagonal y NAs por debajo
mat_A                      <- diag(n_vars)
mat_A[lower.tri(mat_A)]    <- NA

# Matriz B: diagonal con NAs (estimar las desviaciones estándar estructurales)
mat_B         <- diag(n_vars)
diag(mat_B)   <- NA

# [ADD] tryCatch para capturar fallos de convergencia del optimizador
svar_modelo <- tryCatch(
  SVAR(
    x         = var_reducido,
    estmethod = "direct",
    Amat      = mat_A,
    Bmat      = mat_B,
    max.iter  = 5000,
    conv.crit = 1e-10
  ),
  error = function(e) {
    warning(sprintf(
      paste0("SVAR con estmethod='direct' no convergió: %s\n",
             "Reintentando con estmethod='scoring' (50 iteraciones máx.)..."),
      e$message))
    SVAR(
      x         = var_reducido,
      estmethod = "scoring",
      Amat      = mat_A,
      Bmat      = mat_B,
      max.iter  = 50,
      conv.crit = 1e-08
    )
  }
)

cat(sprintf("\n%s\nSVAR ESTIMADO — Descomposición de Cholesky\n%s\n",
            strrep("─", 65), strrep("─", 65)))
summary(svar_modelo)

# [ADD] Verificación de convergencia: LR test de sobre-identificación
# Para identificación exacta (modelo justo identificado), el LR debería ser ~0.
cat("\nLR test de restricciones de sobre-identificación:\n")
cat(sprintf("  LR stat = %.4f | df = %d | p-value = %.4f\n",
            svar_modelo$LR$statistic,
            svar_modelo$LR$parameter,
            svar_modelo$LR$p.value))

cat("\nMatriz de impactos estructurales (A^{-1} * B):\n")
S <- solve(svar_modelo$A) %*% svar_modelo$B
rownames(S) <- colnames(S) <- VARIABLES_SVAR
print(round(S, 6))

# §9  FUNCIONES IMPULSO-RESPUESTA (IRF) ========================================
HORIZONTE_IRF <- 24L

irf_resultados <- irf(
  svar_modelo,
  n.ahead = HORIZONTE_IRF,
  boot    = TRUE,
  runs    = 1000,
  ci      = 0.95
)

graficar_irf <- function(irf_obj, shock_var, respuesta_var,
                         titulo_shock, titulo_respuesta,
                         color_linea = "#1565c0") {
  
  idx_shock <- which(names(irf_obj$irf) == shock_var)
  idx_resp  <- which(colnames(irf_obj$irf[[idx_shock]]) == respuesta_var)
  horizonte <- 0:HORIZONTE_IRF
  
  df_irf <- tibble(
    periodo   = horizonte,
    respuesta = irf_obj$irf[[idx_shock]][,   idx_resp],
    ci_lower  = irf_obj$Lower[[idx_shock]][, idx_resp],
    ci_upper  = irf_obj$Upper[[idx_shock]][, idx_resp]
  ) |>
    mutate(significativo = (ci_lower > 0 & ci_upper > 0) |
             (ci_lower < 0 & ci_upper < 0))
  
  max_abs   <- max(abs(c(df_irf$ci_lower, df_irf$ci_upper)), na.rm = TRUE)
  y_padding <- max_abs * 0.12
  
  ggplot(df_irf, aes(x = periodo)) +
    geom_ribbon(aes(ymin = ci_lower, ymax = ci_upper),
                fill = color_linea, alpha = 0.15) +
    geom_hline(yintercept = 0, color = "#b0bec5", linewidth = 0.55) +
    geom_line(aes(y = respuesta), color = color_linea, linewidth = 0.9) +
    geom_point(
      aes(y = respuesta, color = significativo, size = significativo),
      shape = 19
    ) +
    scale_color_manual(
      values = c("TRUE" = color_linea, "FALSE" = "#b0bec5"),
      guide  = "none"
    ) +
    scale_size_manual(
      values = c("TRUE" = 2.2, "FALSE" = 1.3),
      guide  = "none"
    ) +
    scale_x_continuous(breaks = seq(0, HORIZONTE_IRF, by = 4),
                       expand = expansion(mult = 0.01)) +
    scale_y_continuous(labels = number_format(accuracy = 0.001),
                       expand = expansion(add = y_padding)) +
    labs(
      title    = sprintf("Shock: **%s** → Respuesta: **%s**",
                         titulo_shock, titulo_respuesta),
      subtitle = sprintf("IC 95%% bootstrap (1,000 réplicas) | Horizonte: %d meses",
                         HORIZONTE_IRF),
      x        = "Meses tras el shock",
      y        = "Respuesta (desv. estándar)",
      caption  = "Puntos en color: IC 95% no cruza cero."
    ) +
    theme_titanium()
}

combinaciones_irf <- list(
  list(shock = "cobre",    resp = "tc",        t_s = "Cobre",    t_r = "Tipo de Cambio", col = get_color("cobre")),
  list(shock = "cobre",    resp = "tasa_bcrp", t_s = "Cobre",    t_r = "Tasa BCRP",      col = get_color("cobre")),
  list(shock = "cobre",    resp = "ipc",       t_s = "Cobre",    t_r = "IPC",            col = get_color("cobre")),
  list(shock = "tasa_fed", resp = "tc",        t_s = "Tasa FED", t_r = "Tipo de Cambio", col = get_color("tasa_fed")),
  list(shock = "tasa_fed", resp = "tasa_bcrp", t_s = "Tasa FED", t_r = "Tasa BCRP",      col = get_color("tasa_fed")),
  list(shock = "tasa_fed", resp = "ipc",       t_s = "Tasa FED", t_r = "IPC",            col = get_color("tasa_fed"))
)

graficos_irf <- map(combinaciones_irf, \(combo) {
  graficar_irf(irf_resultados,
               shock_var        = combo$shock,
               respuesta_var    = combo$resp,
               titulo_shock     = combo$t_s,
               titulo_respuesta = combo$t_r,
               color_linea      = combo$col)
})

panel_irf_cobre <- (graficos_irf[[1]] | graficos_irf[[2]] | graficos_irf[[3]]) +
  plot_annotation(
    title   = "**Funciones impulso-respuesta — Shock al precio del cobre**",
    caption = "SVAR con identificación de Cholesky | Jairo Roberto Sequeiros Gallegos",
    theme   = theme_titanium() +
      theme(plot.title = element_markdown(size = 15, color = "#d35400"))
  )

panel_irf_fed <- (graficos_irf[[4]] | graficos_irf[[5]] | graficos_irf[[6]]) +
  plot_annotation(
    title   = "**Funciones impulso-respuesta — Shock a la tasa de la FED**",
    caption = "SVAR con identificación de Cholesky | Jairo Roberto Sequeiros Gallegos",
    theme   = theme_titanium() +
      theme(plot.title = element_markdown(size = 15, color = "#1565c0"))
  )

print(panel_irf_cobre)
print(panel_irf_fed)
guardar_grafico(panel_irf_cobre, "05_irf_shock_cobre", ancho = 16, alto = 6)
guardar_grafico(panel_irf_fed,   "06_irf_shock_fed",   ancho = 16, alto = 6)

irf_acumulado <- irf(
  svar_modelo,
  n.ahead    = HORIZONTE_IRF,
  boot       = TRUE,
  runs       = 1000,
  ci         = 0.95,
  cumulative = TRUE
)

panel_irf_cum_cobre <- map(combinaciones_irf[1:3], \(combo) {
  graficar_irf(irf_acumulado, combo$shock, combo$resp,
               paste0(combo$t_s, " (acum.)"), combo$t_r, combo$col)
}) |> (\(lst) lst[[1]] | lst[[2]] | lst[[3]])() +
  plot_annotation(
    title   = "**IRF acumuladas — Shock al precio del cobre**",
    caption = "SVAR Cholesky | Elaboración propia",
    theme   = theme_titanium() +
      theme(plot.title = element_markdown(size = 15, color = "#d35400"))
  )

print(panel_irf_cum_cobre)
guardar_grafico(panel_irf_cum_cobre, "07_irf_acumulada_cobre", ancho = 16, alto = 6)

# §10  DESCOMPOSICIÓN DE VARIANZA (FEVD) =======================================
fevd_resultados <- fevd(svar_modelo, n.ahead = HORIZONTE_IRF)

etiquetas_vars <- c(
  cobre = "Cobre", tasa_fed = "Tasa FED",
  tc = "Tipo cambio", tasa_bcrp = "Tasa BCRP", ipc = "IPC"
)

df_fevd <- map_dfr(names(fevd_resultados), \(var_resp) {
  as.data.frame(fevd_resultados[[var_resp]]) |>
    mutate(horizonte = row_number(), var_respuesta = var_resp) |>
    pivot_longer(all_of(VARIABLES_SVAR),
                 names_to = "var_shock", values_to = "proporcion")
}) |>
  mutate(
    var_respuesta = recode(var_respuesta, !!!etiquetas_vars),
    var_shock     = recode(var_shock,     !!!etiquetas_vars),
    var_respuesta = factor(var_respuesta, levels = etiquetas_vars),
    var_shock     = factor(var_shock,     levels = etiquetas_vars)
  )

colores_fevd <- setNames(
  c(colores_macro["cobre"], colores_macro["tasa_fed"], colores_macro["tc"],
    colores_macro["tasa_bcrp"], colores_macro["ipc"]),
  etiquetas_vars
)

p_fevd <- ggplot(df_fevd, aes(x = horizonte, y = proporcion, fill = var_shock)) +
  geom_area(position = "stack", alpha = 0.88) +
  facet_wrap(~ var_respuesta, ncol = 3, scales = "free_y") +
  scale_fill_manual(values = colores_fevd, name = "Fuente del shock") +
  scale_x_continuous(breaks = seq(1, HORIZONTE_IRF, by = 4),
                     expand = expansion(mult = 0.01)) +
  scale_y_continuous(labels = percent_format(accuracy = 1),
                     expand = expansion(mult = c(0, 0.02))) +
  labs(
    title    = "**Descomposición de varianza del error de pronóstico (FEVD)**",
    subtitle = sprintf("Horizonte 1–%d meses | Contribución porcentual de cada shock", HORIZONTE_IRF),
    x        = "Horizonte de pronóstico (meses)",
    y        = "Proporción de la varianza (%)",
    caption  = "SVAR con identificación de Cholesky | Elaboración: Jairo Roberto Sequeiros Gallegos."
  ) +
  theme_titanium(legend_pos = "top") +
  theme(strip.text      = element_text(face = "bold", size = 10),
        legend.key.size = unit(0.65, "cm"))

print(p_fevd)
guardar_grafico(p_fevd, "08_fevd_descomposicion_varianza", ancho = 14, alto = 9)

tabla_fevd_h12 <- df_fevd |>
  filter(horizonte == 12) |>
  select(var_respuesta, var_shock, proporcion) |>
  pivot_wider(names_from = var_shock, values_from = proporcion) |>
  mutate(across(where(is.numeric), \(x) round(x * 100, 2)))

cat(sprintf("\n%s\nFEVD — Horizonte 12 meses (%%)\n%s\n",
            strrep("─", 65), strrep("─", 65)))
print(knitr::kable(tabla_fevd_h12, format = "simple"))


# §11  DESCOMPOSICIÓN HISTÓRICA DE SHOCKS (HD) =================================
# Contribución acumulada de cada shock estructural a la trayectoria observada
# de la inflación (IPC).

# Shocks estructurales:
epsilon <- residuals(var_reducido) %*% t(solve(S))
nobs    <- nrow(epsilon)

# Representación MA de forma reducida
ma_rep  <- vars::Phi(var_reducido, nstep = nobs)

# [FIX / PERF]
IDX_IPC <- which(VARIABLES_SVAR == "ipc")   # posición del IPC en el vector

psi_ipc <- matrix(0, nrow = nobs + 1, ncol = n_vars)  # (nobs+1) × n_vars
for (k in 0:nobs) {
  psi_ipc[k + 1, ] <- (ma_rep[, , k + 1] %*% S)[IDX_IPC, ]
}

# Convolución temporal para cada shock
hd_ipc_mat <- matrix(0, nrow = nobs, ncol = n_vars,
                     dimnames = list(NULL, VARIABLES_SVAR))

for (j in seq_len(n_vars)) {
  psi_j    <- psi_ipc[, j]
  epsilon_j <- epsilon[, j]
  for (t in seq_len(nobs)) {
    # Suma de convolucion
    hd_ipc_mat[t, j] <- sum(psi_j[seq_len(t)] * rev(epsilon_j[seq_len(t)]))
  }
}

df_hd_ipc       <- as.data.frame(hd_ipc_mat)
df_hd_ipc$fecha <- tail(datos$fecha, nobs)

df_plot_hd <- df_hd_ipc |>
  pivot_longer(-fecha, names_to = "Shock", values_to = "Contribucion") |>
  mutate(
    Shock = recode(Shock, !!!etiquetas_vars),
    Shock = factor(Shock, levels = etiquetas_vars)
  )

p_hd <- ggplot(df_plot_hd, aes(x = fecha, y = Contribucion, fill = Shock)) +
  geom_area(position = "stack", alpha = 0.85, color = "white", linewidth = 0.1) +
  geom_hline(yintercept = 0, color = "#455a64", linewidth = 0.5) +
  scale_fill_manual(values = colores_fevd) +
  scale_x_date(date_labels = "%Y", date_breaks = "2 years",
               expand = expansion(mult = 0.01)) +
  labs(
    title    = "**Descomposición histórica de la inflación (IPC)**",
    subtitle = "Contribución acumulada de shocks internacionales y domésticos | Perú 2010–2024",
    x = NULL, y = "Contribución estructural (puntos porcentuales)",
    caption  = "Modelo SVAR con identificación de Cholesky | Elaboración: Jairo Roberto Sequeiros Gallegos"
  ) +
  theme_titanium()

print(p_hd)
guardar_grafico(p_hd, "09_descomposicion_historica_ipc", ancho = 16, alto = 8)

# [FIX] La agrupación group_by(fecha, Shock)
p_hd_neto <- ggplot(data = df_plot_hd, aes(x = fecha, y = Contribucion, color = Shock)) +
  geom_line(linewidth = 0.85) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "#90a4ae") +
  scale_color_manual(values = colores_fevd) +
  scale_x_date(date_labels = "%Y", date_breaks = "2 years") +
  facet_wrap(~ Shock, ncol = 3, scales = "free_y") +
  labs(
    title    = "**Contribución individual de shocks** a la inflación",
    subtitle = "Descomposición histórica por fuente de perturbación",
    x = NULL,
    y = "Contribución (pp)",
    caption  = "Elaboración propia."
  ) +
  theme_titanium() +
  theme(legend.position = "none")

print(p_hd_neto)
guardar_grafico(p_hd_neto, "10_hd_contribucion_individual", ancho = 14, alto = 8)

# §12  EXPORTACIÓN DE RESULTADOS ===============================================
if (!dir.exists("resultados")) dir.create("resultados", recursive = TRUE)

saveRDS(
  object = list(
    datos            = datos,
    ts_macro         = ts_macro,
    ts_diff          = ts_diff,
    var_reducido     = var_reducido,
    svar_modelo      = svar_modelo,
    irf_resultados   = irf_resultados,
    irf_acumulado    = irf_acumulado,
    fevd_resultados  = fevd_resultados,
    mat_impacto      = S,
    hd_ipc_mat       = hd_ipc_mat,
    diagnosticos     = list(
      serial   = serial_test,
      arch     = arch_test,
      norm     = norm_test,
      raices   = df_raices,
      rau      = resultados_rau,
      rau_d    = resultados_rau_diff,
      granger  = resultados_granger
    ),
    parametros       = list(
      p_optimo  = p_optimo,
      horizonte = HORIZONTE_IRF,
      variables = VARIABLES_SVAR,
      periodo   = c(PERIODO_INICIO, PERIODO_FIN)
    ),
    sesion           = sessionInfo()
  ),
  file = "resultados/svar_transmision_shocks.rds"
)

write.csv(tabla_fevd_h12,
          "resultados/fevd_horizonte_12meses.csv",     row.names = FALSE)
write.csv(df_hd_ipc,
          "resultados/descomposicion_historica_ipc.csv", row.names = FALSE)
write.csv(resultados_rau,
          "resultados/pruebas_raiz_unitaria.csv",      row.names = FALSE)
write.csv(resultados_granger,                           # [ADD]
          "resultados/causalidad_granger.csv",         row.names = FALSE)

cat(sprintf(
  "\n%s\nANÁLISIS SVAR COMPLETADO\n\nArchivos generados:\n  graficos/   → 11 gráficos PNG (300 DPI)\n  resultados/ → svar_transmision_shocks.rds\n               fevd_horizonte_12meses.csv\n               descomposicion_historica_ipc.csv\n               pruebas_raiz_unitaria.csv\n               causalidad_granger.csv\n\nSesión concluida: %s\n%s\n",
  strrep("═", 65),
  format(Sys.time(), "%Y-%m-%d %H:%M:%S"),
  strrep("═", 65)
))