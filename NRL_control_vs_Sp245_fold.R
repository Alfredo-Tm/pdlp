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

tema_pub <- theme_classic(base_family = "Times New Roman", base_size = 24) +
  theme(
    panel.grid.major.y  = element_line(linetype = "dashed", color = "grey85", linewidth = 0.3),
    panel.spacing        = unit(1.4, "lines"),
    legend.position       = "top",
    legend.justification  = "center",
    legend.title          = element_blank(),
    legend.text           = element_text(size = 20),
    legend.key.size       = unit(0.9, "lines"),
    axis.text             = element_text(color = "black"),
    axis.text.x           = element_text(angle = 30, hjust = 1, size = 19),
    axis.text.y           = element_text(size = 24),
    axis.title.y          = element_text(size = 25, margin = margin(r = 10)),
    axis.title.x          = element_blank(),
    axis.line              = element_line(linewidth = 0.4),
    plot.title             = element_text(face = "bold", hjust = 0.5, size = 26,
                                           margin = margin(b = 6)),
    plot.subtitle          = element_text(hjust = 0.5, size = 17, color = "grey30",
                                           margin = margin(b = 12)),
    strip.background       = element_rect(fill = "grey92", color = NA),
    strip.text              = element_text(face = "bold", size = 21, margin = margin(t = 6, b = 6))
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

# Veces que aumentó Sp245 respecto a su control (mismo día/genotipo)
fold_nrl <- resumen_nrl %>%
  select(dia, genotipo, tratamiento, media) %>%
  pivot_wider(names_from = tratamiento, values_from = media) %>%
  filter(control > 0) %>%                       # evita división entre cero
  mutate(fold = Sp245 / control) %>%
  select(dia, genotipo, fold)

# --- Posiciones verticales: gaps FIJOS (relativos al máximo global) para que
# la línea roja nunca se amontone con barras/letras, sin importar si el fold es
# grande (19X, barras muy separadas) o chico (2X, barras casi iguales) ---
y_global <- max(resumen_nrl$tope, na.rm = TRUE)
gap_letra <- y_global * 0.05   # letra justo arriba de cada barra+error
gap_linea <- y_global * 0.11   # línea roja arriba de AMBAS letras del par
gap_texto <- y_global * 0.06   # texto "Nx" arriba de la línea

alturas <- resumen_nrl %>%
  mutate(tope_letra = tope + gap_letra) %>%
  group_by(dia, genotipo) %>%
  summarise(y_par = max(tope_letra, na.rm = TRUE), .groups = "drop")

etiquetas_fold <- fold_nrl %>%
  left_join(alturas, by = c("dia", "genotipo")) %>%
  mutate(
    y_linea = y_par + gap_linea,
    y_texto = y_linea + gap_texto,
    label   = paste0(round(fold), "X")
  )

n_rango <- range(resumen_nrl$n, na.rm = TRUE)
subtitulo <- if (n_rango[1] == n_rango[2]) {
  sprintf("n = %d · ANOVA + Tukey (P ≤ 0.05)", n_rango[1])
} else {
  sprintf("n = %d–%d · ANOVA + Tukey (P ≤ 0.05)", n_rango[1], n_rango[2])
}

graf_nrl <- ggplot(resumen_nrl, aes(x = genotipo, y = media, fill = tratamiento)) +
  geom_col(position = position_dodge(width = 0.8, preserve = "single"),
           width = 0.68, color = "black", linewidth = 0.35) +
  geom_errorbar(aes(ymin = media - se, ymax = media + se),
                position = position_dodge(width = 0.8, preserve = "single"),
                width = 0.22, linewidth = 0.45) +
  geom_text(aes(y = tope + gap_letra * 0.35, label = letra, group = tratamiento),
            position = position_dodge(width = 0.8, preserve = "single"),
            family = "Times New Roman", fontface = "bold", size = 6, color = "black") +
  # línea que conecta control -> Sp245, con su etiqueta "Nx" siempre por encima
  geom_segment(data = etiquetas_fold,
               aes(x = as.numeric(genotipo) - 0.2, xend = as.numeric(genotipo) + 0.2,
                   y = y_linea, yend = y_linea),
               inherit.aes = FALSE, color = "#c0392b", linewidth = 0.55) +
  geom_segment(data = etiquetas_fold,
               aes(x = as.numeric(genotipo) - 0.2, xend = as.numeric(genotipo) - 0.2,
                   y = y_linea - gap_linea * 0.25, yend = y_linea),
               inherit.aes = FALSE, color = "#c0392b", linewidth = 0.55) +
  geom_segment(data = etiquetas_fold,
               aes(x = as.numeric(genotipo) + 0.2, xend = as.numeric(genotipo) + 0.2,
                   y = y_linea - gap_linea * 0.25, yend = y_linea),
               inherit.aes = FALSE, color = "#c0392b", linewidth = 0.55) +
  geom_text(data = etiquetas_fold,
            aes(x = genotipo, y = y_texto, label = label),
            inherit.aes = FALSE, family = "Times New Roman",
            fontface = "bold", color = "#c0392b", size = 6.8) +
  facet_wrap(~dia, nrow = 1) +
  scale_fill_manual(values = paleta_trat) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.08))) +
  coord_cartesian(ylim = c(0, y_global * 1.4), clip = "off") +
  labs(title = "Número de raíces laterales (NRL): control vs Sp245",
       subtitle = subtitulo,
       y = "Número de raíces laterales") +
  tema_pub

ggsave("NRL_control_vs_Sp245_fold.png", graf_nrl, width = 20, height = 8.5, dpi = 300)

message("Listo: NRL_control_vs_Sp245_fold.png generado.")
