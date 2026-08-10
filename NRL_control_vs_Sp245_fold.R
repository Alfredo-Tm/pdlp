library(readxl)
library(dplyr)
library(tidyr)
library(tibble)
library(ggplot2)
library(extrafont)

loadfonts(device = "pdf", quiet = TRUE)


archivo <- "mediciones experimento completo.xlsx"
hoja    <- "pd 5 y 6"

dias         <- c("6dde", "8dde", "11dde")
genotipos    <- c("Wt", "pdlp5", "PDLP5-HF", "pdlp6", "PDLP6-HF")
tratamientos <- c("control", "AIA", "Sp245", "FAJ0009")
metricas     <- c("LRP", "NRL", "DRL")

paleta_trat <- c(
  "control" = "#7f77dd",
  "Sp245"   = "#2f9e44"
)

tema_pub <- theme_classic(base_family = "Times New Roman", base_size = 24) +
  theme(
    panel.grid.major.y = element_line(linetype = "dashed", color = "grey80"),
    legend.position      = "right",
    legend.title         = element_blank(),
    legend.text          = element_text(size = 24),
    axis.text            = element_text(color = "black"),
    axis.text.x          = element_text(angle = 30, hjust = 1, size = 20),
    axis.text.y          = element_text(size = 26),
    axis.title.y         = element_text(size = 26),
    axis.title.x         = element_blank(),
    plot.title           = element_text(face = "bold", hjust = 0.5, size = 26),
    strip.text           = element_text(face = "bold", size = 22)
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
    genotipo = factor(genotipo, levels = genotipos),
    tratamiento = factor(tratamiento, levels = tratamientos)
  )


# Media + error estándar de NRL por día/genotipo/tratamiento, solo control y Sp245
resumen_nrl <- datos %>%
  filter(tratamiento %in% c("control", "Sp245")) %>%
  mutate(tratamiento = factor(tratamiento, levels = c("control", "Sp245"))) %>%
  group_by(dia, genotipo, tratamiento) %>%
  summarise(
    media = mean(NRL, na.rm = TRUE),
    n     = sum(!is.na(NRL)),
    se    = sd(NRL, na.rm = TRUE) / sqrt(n),
    .groups = "drop"
  )

# Veces que aumentó Sp245 respecto a su control (mismo día/genotipo)
fold_nrl <- resumen_nrl %>%
  select(dia, genotipo, tratamiento, media) %>%
  pivot_wider(names_from = tratamiento, values_from = media) %>%
  filter(control > 0) %>%                       # evita división entre cero
  mutate(fold = Sp245 / control) %>%
  select(dia, genotipo, fold)

# Altura de la barra + su barra de error, para saber dónde dibujar la línea y el texto
alturas <- resumen_nrl %>%
  mutate(tope = media + se) %>%
  group_by(dia, genotipo) %>%
  summarise(y_max = max(tope, na.rm = TRUE), .groups = "drop")

etiquetas_fold <- fold_nrl %>%
  left_join(alturas, by = c("dia", "genotipo")) %>%
  mutate(
    y_linea = y_max * 1.08,
    y_texto = y_max * 1.16,
    label   = paste0(round(fold), "X")
  )


graf_nrl <- ggplot(resumen_nrl, aes(x = genotipo, y = media, fill = tratamiento)) +
  geom_col(position = position_dodge(width = 0.8, preserve = "single"),
           width = 0.7, color = "black", linewidth = 0.3) +
  geom_errorbar(aes(ymin = media - se, ymax = media + se),
                position = position_dodge(width = 0.8, preserve = "single"),
                width = 0.25, linewidth = 0.4) +
  # línea que conecta control -> Sp245 (misma idea que la imagen de referencia)
  geom_segment(data = etiquetas_fold,
               aes(x = as.numeric(genotipo) - 0.2, xend = as.numeric(genotipo) + 0.2,
                   y = y_linea, yend = y_linea),
               inherit.aes = FALSE, color = "red", linewidth = 0.5) +
  geom_text(data = etiquetas_fold,
            aes(x = genotipo, y = y_texto, label = label),
            inherit.aes = FALSE, family = "Times New Roman",
            fontface = "bold", color = "red", size = 6.5) +
  facet_wrap(~dia, nrow = 1) +
  scale_fill_manual(values = paleta_trat) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.2))) +
  labs(title = "Número de raíces laterales (NRL): control vs Sp245",
       y = "Número de raíces laterales") +
  tema_pub

ggsave("NRL_control_vs_Sp245_fold.png", graf_nrl, width = 20, height = 8, dpi = 300)

message("Listo: NRL_control_vs_Sp245_fold.png generado.")
