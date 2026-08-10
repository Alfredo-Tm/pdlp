library(readxl)
library(dplyr)
library(tidyr)
library(tibble)
library(purrr)
library(ggplot2)
library(extrafont)
library(agricolae)   # ANOVA + Tukey (letras estadísticas)

loadfonts(device = "pdf", quiet = TRUE)


archivo <- "mediciones experimento completo.xlsx"
hoja    <- "pd 5 y 6"

dias         <- c("6dde", "8dde", "11dde")
genotipos    <- c("Wt", "pdlp5", "PDLP5-HF", "pdlp6", "PDLP6-HF")
tratamientos <- c("control", "AIA", "Sp245", "FAJ0009")
metricas     <- c("LRP", "NRL", "DRL")

paleta_trat <- c(
  "control" = "#6c757d",
  "Sp245"   = "#2f9e44"
)

tema_pub <- theme_classic(base_family = "Times New Roman", base_size = 32) +
  theme(
    panel.grid.major.y  = element_line(linetype = "dashed", color = "grey85", linewidth = 0.35),
    panel.spacing        = unit(1.8, "lines"),
    legend.position       = "bottom",
    legend.justification  = "center",
    legend.title          = element_blank(),
    legend.text           = element_text(size = 32),
    legend.key.size       = unit(2, "lines"),
    axis.text             = element_text(color = "black"),
    axis.text.x           = element_text(angle = 30, hjust = 1, size = 27),
    axis.text.y           = element_text(size = 30),
    axis.title.y          = element_text(size = 33, margin = margin(r = 12)),
    axis.title.x          = element_blank(),
    axis.line              = element_line(linewidth = 0.5),
    strip.placement         = "outside",
    strip.background       = element_rect(fill = "grey92", color = NA),
    strip.text              = element_text(face = "bold", size = 28, margin = margin(t = 8, b = 8))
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
    genotipo    = factor(genotipo, levels = genotipos),
    tratamiento = factor(tratamiento, levels = c("control", "Sp245"))
  )

resumen_nrl <- resumen_nrl %>%
  left_join(letras_nrl, by = c("dia", "genotipo", "tratamiento"))

# --- Posición de la letra: se ancla por su base (vjust = 0), un gap fijo
# arriba de la barra + error, así nunca se encima con ellos.
y_global   <- max(resumen_nrl$tope, na.rm = TRUE)
gap_letra  <- y_global * 0.05   # separación barra/error -> base de la letra

graf_nrl <- ggplot(resumen_nrl, aes(x = genotipo, y = media, fill = tratamiento)) +
  geom_col(position = position_dodge(width = 0.85, preserve = "single"),
           width = 0.78, color = "black", linewidth = 0.4) +
  geom_errorbar(aes(ymin = media - se, ymax = media + se),
                position = position_dodge(width = 0.85, preserve = "single"),
                width = 0.26, linewidth = 0.5) +
  geom_text(aes(y = tope + gap_letra, label = letra, group = tratamiento),
            position = position_dodge(width = 0.85, preserve = "single"),
            vjust = 0, family = "Times New Roman", fontface = "bold",
            size = 11, color = "black") +
  facet_wrap(~dia, nrow = 1, strip.position = "bottom") +
  scale_fill_manual(values = paleta_trat) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.18))) +
  labs(y = "Número de raíces laterales") +
  tema_pub

ggsave("NRL_control_vs_Sp245.png", graf_nrl, width = 22, height = 9.5, dpi = 300)

message("Listo: NRL_control_vs_Sp245.png generado.")
