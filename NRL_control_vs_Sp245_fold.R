library(readxl)
library(dplyr)
library(tidyr)
library(tibble)
library(purrr)
library(ggplot2)
library(extrafont)
library(agricolae)   # ANOVA + Tukey (letras estadísticas)
library(ggtext)      # itálicas parciales en las etiquetas del eje x
library(ggh4x)       # eje y truncado (no sigue más allá del último número)

loadfonts(device = "pdf", quiet = TRUE)


archivo <- "mediciones experimento completo.xlsx"
hoja    <- "pd 5 y 6"

dias         <- c("6dde", "8dde", "11dde")
genotipos    <- c("Wt", "pdlp5", "PDLP5-HF", "pdlp6", "PDLP6-HF")  # como están en el Excel
genotipos_display <- c("Col-0", "pdlp5", "PDLP5-HF", "pdlp6", "PDLP6-HF")  # como se muestran en la gráfica
tratamientos <- c("control", "AIA", "Sp245", "FAJ0009")
metricas     <- c("LRP", "NRL", "DRL")

# Col-0 va en redonda; los mutantes/transgénicos en itálica (sintaxis markdown de ggtext)
etiquetas_x <- setNames(
  ifelse(genotipos_display == "Col-0", genotipos_display, paste0("*", genotipos_display, "*")),
  genotipos_display
)

paleta_trat <- c(
  "control" = "#6c757d",
  "Sp245"   = "#2f9e44"
)

tema_pub <- theme_classic(base_family = "Times New Roman", base_size = 30) +
  theme(
    panel.grid.major.y  = element_line(linetype = "dashed", color = "grey55", linewidth = 0.3),
    panel.spacing        = unit(1.8, "lines"),
    legend.position       = "bottom",
    legend.justification  = "center",
    legend.title          = element_blank(),
    legend.text           = element_text(size = 32),
    legend.key.size       = unit(2, "lines"),
    axis.text             = element_text(color = "black"),
    axis.text.x           = ggtext::element_markdown(angle = 30, hjust = 1, size = 27),
    axis.text.y           = element_text(size = 30),
    axis.title.y          = element_text(size = 32, margin = margin(r = 10)),
    axis.title.x          = element_blank(),
    axis.line              = element_line(linewidth = 0.4),
    plot.margin             = margin(t = 25, r = 15, b = 10, l = 10),
    strip.placement         = "outside",
    strip.background       = element_rect(fill = "grey92", color = NA),
    strip.text              = element_text(face = "bold", size = 26, margin = margin(t = 6, b = 6))
  )


crudo <- read_excel(archivo, sheet = hoja, col_names = FALSE, skip = 4, n_max = 30)

metadata_cols <- tibble(
  metrica     = rep(metricas, times = length(dias) * length(genotipos) * length(tratamientos)),
  tratamiento = rep(rep(tratamientos, each = length(metricas)), times = length(dias) * length(genotipos)),
  genotipo    = rep(rep(genotipos, each = length(metricas) * length(tratamientos)), times = length(dias)),
  dia         = rep(dias, each = length(metricas) * length(tratamientos) * length(genotipos))
)

stopifnot(ncol(crudo) - 1 == nrow(metadata_cols))  # deben ser 180 columnas de datos

colnames(crudo) <- c(
  "caja",
  paste(metadata_cols$dia, metadata_cols$genotipo, metadata_cols$tratamiento,
        metadata_cols$metrica, sep = "__")
)

datos <- crudo %>%
  pivot_longer(
    cols = -caja,
    names_to = c("dia", "genotipo", "tratamiento", "metrica"),
    names_sep = "__",
    values_to = "valor"
  ) %>%
  pivot_wider(names_from = metrica, values_from = valor) %>%
  mutate(
    dia = factor(dia, levels = dias),
    genotipo = factor(genotipo, levels = genotipos, labels = genotipos_display),
    tratamiento = factor(tratamiento, levels = tratamientos)
  )

# --- Solo control y Sp245, para NRL ---
datos_cs <- datos %>%
  filter(tratamiento %in% c("control", "Sp245")) %>%
  mutate(
    tratamiento = factor(tratamiento, levels = c("control", "Sp245")),
    grupo       = paste(genotipo, tratamiento, sep = "__")
  )

# Media + error estándar de NRL por día/genotipo/tratamiento
resumen_nrl <- datos_cs %>%
  group_by(dia, genotipo, tratamiento) %>%
  summarise(
    media = mean(NRL, na.rm = TRUE),
    n     = sum(!is.na(NRL)),
    se    = sd(NRL, na.rm = TRUE) / sqrt(n),
    .groups = "drop"
  ) %>%
  mutate(tope = media + ifelse(is.na(se), 0, se))

# --- ANOVA + Tukey (letras) por día, comparando genotipo x tratamiento ---
letras_nrl <- datos_cs %>%
  group_by(dia) %>%
  group_modify(~ {
    modelo <- aov(NRL ~ grupo, data = .x)
    tukey  <- HSD.test(modelo, "grupo", group = TRUE)
    tukey$groups %>%
      rownames_to_column("grupo") %>%
      rename(letra = groups) %>%
      select(grupo, letra)
  }) %>%
  ungroup() %>%
  separate(grupo, into = c("genotipo", "tratamiento"), sep = "__") %>%
  mutate(
    genotipo    = factor(genotipo, levels = genotipos_display),
    tratamiento = factor(tratamiento, levels = c("control", "Sp245"))
  )

resumen_nrl <- resumen_nrl %>%
  left_join(letras_nrl, by = c("dia", "genotipo", "tratamiento"))

# Veces que aumentó Sp245 respecto a su control (mismo día/genotipo)
fold_nrl <- resumen_nrl %>%
  select(dia, genotipo, tratamiento, media) %>%
  pivot_wider(names_from = tratamiento, values_from = media) %>%
  filter(control > 0) %>%                       # evita división entre cero
  mutate(fold = Sp245 / control) %>%
  select(dia, genotipo, fold)

# --- Posiciones verticales: gaps FIJOS (relativos al máximo global) para que
# nada se amontone, sin importar si el fold es grande (19X) o chico (2X).
# Las letras se anclan por su base (vjust = 0), así que "tope" ya es el punto
# donde empieza a dibujarse la letra, y "letra_alto" es cuánto ocupa hacia arriba.
y_global   <- max(resumen_nrl$tope, na.rm = TRUE)
gap_letra  <- y_global * 0.06   # separación barra/error -> base de la letra
letra_alto <- y_global * 0.12   # alto aproximado de la letra (ya agrandada)
gap_linea  <- y_global * 0.04   # la línea roja queda un poco arriba de la letra
gap_texto  <- y_global * 0.06   # separación línea -> texto "Nx"
alto_llave <- y_global * 0.05   # alto de las "patitas" de la llave

alturas <- resumen_nrl %>%
  mutate(y_top_letra = tope + gap_letra + letra_alto) %>%
  group_by(dia, genotipo) %>%
  summarise(y_par = max(y_top_letra, na.rm = TRUE), .groups = "drop")

etiquetas_fold <- fold_nrl %>%
  left_join(alturas, by = c("dia", "genotipo")) %>%
  mutate(
    y_linea = y_par + gap_linea,
    y_texto = y_linea + gap_texto,
    label   = paste0(round(fold), "X")
  )

# Cortes del eje y SIN el 0 (el eje se corta justo en el primer y el último número,
# no sigue de largo ni toca el 0)
breaks_y <- pretty(c(0, y_global), n = 5)
breaks_y <- breaks_y[breaks_y != 0]

# Ancho total del par de barras por genotipo (casi todo el cupo, con un
# hueco mínimo entre ellas nada más para que no se toquen)
dodge_w <- 0.8

graf_nrl <- ggplot(resumen_nrl, aes(x = genotipo, y = media, fill = tratamiento)) +
  geom_col(position = position_dodge(width = dodge_w, preserve = "single"),
           width = 0.39, color = "black", linewidth = 0.35) +
  geom_errorbar(aes(ymin = media - se, ymax = media + se),
                position = position_dodge(width = dodge_w, preserve = "single"),
                width = 0.2, linewidth = 0.45) +
  geom_text(aes(y = tope + gap_letra, label = letra, group = tratamiento),
            position = position_dodge(width = dodge_w, preserve = "single"),
            vjust = 0, family = "Times New Roman", fontface = "plain",
            size = 10, color = "black") +
  # llave que conecta control -> Sp245, un poco arriba de las letras del par
  geom_segment(data = etiquetas_fold,
               aes(x = as.numeric(genotipo) - dodge_w / 4, xend = as.numeric(genotipo) + dodge_w / 4,
                   y = y_linea, yend = y_linea),
               inherit.aes = FALSE, color = "#c0392b", linewidth = 0.6) +
  geom_segment(data = etiquetas_fold,
               aes(x = as.numeric(genotipo) - dodge_w / 4, xend = as.numeric(genotipo) - dodge_w / 4,
                   y = y_linea - alto_llave, yend = y_linea),
               inherit.aes = FALSE, color = "#c0392b", linewidth = 0.6) +
  geom_segment(data = etiquetas_fold,
               aes(x = as.numeric(genotipo) + dodge_w / 4, xend = as.numeric(genotipo) + dodge_w / 4,
                   y = y_linea - alto_llave, yend = y_linea),
               inherit.aes = FALSE, color = "#c0392b", linewidth = 0.6) +
  geom_text(data = etiquetas_fold,
            aes(x = genotipo, y = y_texto, label = label),
            inherit.aes = FALSE, vjust = 0, family = "Times New Roman",
            fontface = "bold", color = "#c0392b", size = 9.5) +
  facet_wrap(~dia, nrow = 1, strip.position = "bottom") +
  scale_fill_manual(values = paleta_trat) +
  scale_x_discrete(labels = etiquetas_x) +
  scale_y_continuous(breaks = breaks_y, expand = expansion(mult = c(0, 0.08))) +
  guides(y = ggh4x::guide_axis_truncated(trunc_lower = min(breaks_y), trunc_upper = max(breaks_y))) +
  coord_cartesian(ylim = c(0, y_global * 1.45), clip = "off") +
  labs(y = "Número de raíces laterales") +
  tema_pub

ggsave("NRL_control_vs_Sp245_fold.png", graf_nrl, width = 20, height = 9, dpi = 300)

message("Listo: NRL_control_vs_Sp245_fold.png generado.")
