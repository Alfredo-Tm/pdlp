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
  "control"  = "#6c757d",
  "AIA"      = "#e8590c",
  "Sp245"    = "#2f9e44",
  "FAJ0009"  = "#1971c2"
)

tema_pub <- theme_classic(base_family = "Times New Roman", base_size = 34) +
  theme(
    plot.margin           = margin(t = 35, r = 15, b = 10, l = 10),
    panel.grid.major.y  = element_line(linetype = "dashed", color = "grey55", linewidth = 0.35),
    panel.spacing        = unit(1, "lines"),
    legend.position       = "bottom",
    legend.justification  = "center",
    legend.title          = element_blank(),
    legend.text           = element_text(size = 31),
    legend.key.size       = unit(2, "lines"),
    axis.text             = element_text(color = "black"),
    axis.text.x           = ggtext::element_markdown(angle = 30, hjust = 1, size = 29),
    axis.text.y           = element_text(size = 32),
    axis.title.y          = element_text(size = 35, margin = margin(r = 12)),
    axis.title.x          = element_blank(),
    axis.line              = element_line(linewidth = 0.5),
    strip.placement         = "outside",
    strip.background       = element_rect(fill = "grey92", color = NA),
    strip.text              = element_text(face = "bold", size = 30, margin = margin(t = 8, b = 8))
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
    tratamiento = factor(tratamiento, levels = tratamientos),
    grupo = paste(genotipo, tratamiento, sep = "__")
  )

# Media + error estándar de DRL (densidad de raíces laterales) por
# día/genotipo/tratamiento, con los 4 tratamientos
resumen_drl <- datos %>%
  group_by(dia, genotipo, tratamiento) %>%
  summarise(
    media = mean(DRL, na.rm = TRUE),
    n     = sum(!is.na(DRL)),
    se    = sd(DRL, na.rm = TRUE) / sqrt(n),
    .groups = "drop"
  ) %>%
  mutate(tope = media + ifelse(is.na(se), 0, se))

# --- ANOVA + Tukey (letras) por día, comparando genotipo x tratamiento
# (5 genotipos x 4 tratamientos = 20 grupos por día) ---
letras_drl <- datos %>%
  group_by(dia) %>%
  group_modify(~ {
    modelo <- aov(DRL ~ grupo, data = .x)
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
    tratamiento = factor(tratamiento, levels = tratamientos)
  )

resumen_drl <- resumen_drl %>%
  left_join(letras_drl, by = c("dia", "genotipo", "tratamiento"))

# --- Posición de la letra: se ancla por su base (vjust = 0), un gap fijo
# arriba de la barra + error, así nunca se encima con ellos.
y_global  <- max(resumen_drl$tope, na.rm = TRUE)
gap_letra <- y_global * 0.06   # separación barra/error -> base de la letra

# Cortes del eje y SIN el 0 (el eje se corta justo en el primer y el último número,
# no sigue de largo ni toca el 0)
breaks_y <- pretty(c(0, y_global), n = 5)
breaks_y <- breaks_y[breaks_y != 0]

# Ancho total del clúster de barras por genotipo (casi todo el cupo, para
# que quede un hueco mínimo entre genotipos) y ancho de cada barra
# individual, calculado a partir del número de tratamientos para que
# las barras queden gruesas y casi se toquen entre sí.
dodge_w    <- 0.95
n_trat     <- length(tratamientos)
ancho_barra <- (dodge_w / n_trat) * 0.98

graf_drl <- ggplot(resumen_drl, aes(x = genotipo, y = media, fill = tratamiento)) +
  geom_col(position = position_dodge(width = dodge_w, preserve = "single"),
           width = ancho_barra, color = "black", linewidth = 0.35) +
  geom_errorbar(aes(ymin = media - se, ymax = media + se),
                position = position_dodge(width = dodge_w, preserve = "single"),
                width = ancho_barra * 0.55, linewidth = 0.45) +
  # 6dde: barras diminutas y muy juntas -> letras un poco más chicas para que no se encimen
  geom_text(data = filter(resumen_drl, dia == "6dde"),
            aes(y = tope + gap_letra, label = letra, group = tratamiento),
            position = position_dodge(width = dodge_w, preserve = "single"),
            vjust = 0, family = "Times New Roman", fontface = "plain",
            size = 7, color = "black") +
  # 8dde y 11dde: barras más separadas -> letras más grandes
  geom_text(data = filter(resumen_drl, dia != "6dde"),
            aes(y = tope + gap_letra, label = letra, group = tratamiento),
            position = position_dodge(width = dodge_w, preserve = "single"),
            vjust = 0, family = "Times New Roman", fontface = "plain",
            size = 11, color = "black") +
  facet_wrap(~dia, nrow = 1, strip.position = "bottom") +
  scale_fill_manual(values = paleta_trat) +
  scale_x_discrete(labels = etiquetas_x) +
  scale_y_continuous(breaks = breaks_y, expand = expansion(mult = c(0, 0.18))) +
  guides(y = ggh4x::guide_axis_truncated(trunc_lower = min(breaks_y), trunc_upper = max(breaks_y))) +
  labs(y = "Densidad de raíces laterales (DRL)") +
  tema_pub

ggsave("DRL_todos_tratamientos.png", graf_drl, width = 24, height = 9.5, dpi = 300)

message("Listo: DRL_todos_tratamientos.png generado.")
