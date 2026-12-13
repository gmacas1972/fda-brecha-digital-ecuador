# =============================================================================
# SCRIPT MAESTRO DE REPLICACIÓN
# Artículo: Education over Geography: Human Capital and the Digital Divide 
#           in Ecuadorian Provinces — A Functional Data Analysis, 2022–2025
# 
# Este script ejecuta el análisis completo: desde la carga de datos hasta 
# la generación de las 5 figuras y las 5 tablas del artículo.
# =============================================================================

# -----------------------------------------------------------------------------
# 0. CONFIGURACIÓN INICIAL Y RUTAS
# -----------------------------------------------------------------------------
rm(list = ls())
options(scipen = 999)

# ⚠️ CAMBIA ESTA LÍNEA POR LA RUTA LOCAL DE TU BASE DE DATOS ENEMDU
ruta_datos <- "D:/recuperado1/TOSHIBA/EEE/EnemduTics/base_unificada_personas_hogar22_25.dta"

# Rutas de salida (relativas a la raíz del proyecto en GitHub)
ruta_tablas <- "output/tables"
ruta_figuras <- "output/figures"

# Crear carpetas si no existen
if (!dir.exists(ruta_tablas)) dir.create(ruta_tablas, recursive = TRUE)
if (!dir.exists(ruta_figuras)) dir.create(ruta_figuras, recursive = TRUE)

# -----------------------------------------------------------------------------
# 1. LIBRERÍAS Y RESOLUCIÓN DE CONFLICTOS
# -----------------------------------------------------------------------------
if (!require("pacman")) install.packages("pacman")
pacman::p_load(
  haven, tidyverse, fda, factoextra, cluster, fpc, NbClust,
  mclust, margins, broom, pROC, ResourceSelection,
  conflicted, scales, readr, patchwork, ggrepel
)

# Resolver enmascaramiento de funciones
conflict_prefer("select",   "dplyr")
conflict_prefer("filter",   "dplyr")
conflict_prefer("lag",      "dplyr")
conflict_prefer("complete", "tidyr")
conflict_prefer("nesting",  "tidyr")
conflict_prefer("extract",  "tidyr")

cat("\n>>> Librerías cargadas.\n")

# -----------------------------------------------------------------------------
# 2. CARGA Y PREPARACIÓN DE DATOS (Mapeo Educativo Corregido)
# -----------------------------------------------------------------------------
cat("\n>>> Cargando datos ENEMDU...\n")
base <- read_dta(ruta_datos)

prov_labels <- c(
  "1"="Azuay","2"="Bolívar","3"="Cañar","4"="Carchi","5"="Cotopaxi",
  "6"="Chimborazo","7"="El Oro","8"="Esmeraldas","9"="Guayas","10"="Imbabura",
  "11"="Loja","12"="Los Ríos","13"="Manabí","14"="Morona Santiago","15"="Napo",
  "16"="Pastaza","17"="Pichincha","18"="Tungurahua","19"="Zamora Chinchipe",
  "20"="Galápagos","21"="Sucumbíos","22"="Orellana","23"="Santo Domingo","24"="Santa Elena"
)

base <- base %>%
  mutate(
    ciudad_num = as.numeric(as.character(ciudad)),
    prov_num   = round(ciudad_num / 10000),
    prov_num   = ifelse(prov_num < 1 | prov_num > 24, NA, prov_num),
    provincia  = factor(prov_labels[as.character(prov_num)], levels = prov_labels),
    acceso_dig = case_when(pt2a == 1 ~ 1, pt2a == 2 ~ 0, TRUE ~ NA_real_),
    
    # ✅ MAPEO CORREGIDO SEGÚN FORMULARIO OFICIAL INEC
    educ_grupo = case_when(
      p10a %in% c(1, 2, 3, 4, 5) ~ "Básica o menos",
      p10a %in% c(6, 7)          ~ "Secundaria/Bachillerato",
      p10a %in% c(8, 9, 10)      ~ "Superior",
      TRUE ~ NA_character_
    ),
    educ_grupo = factor(educ_grupo, levels = c("Básica o menos", "Secundaria/Bachillerato", "Superior")),
    
    region = case_when(
      provincia %in% c("Azuay","Bolívar","Cañar","Carchi","Cotopaxi","Chimborazo","Imbabura","Loja","Pichincha","Tungurahua") ~ "Sierra",
      provincia %in% c("El Oro","Esmeraldas","Guayas","Los Ríos","Manabí","Santa Elena") ~ "Costa",
      provincia %in% c("Morona Santiago","Napo","Pastaza","Zamora Chinchipe","Sucumbíos","Orellana") ~ "Amazonía",
      provincia == "Galápagos" ~ "Galápagos",
      TRUE ~ NA_character_
    ),
    region = factor(region, levels = c("Sierra", "Costa", "Amazonía", "Galápagos")),
    
    ingreso_miles = ingpc / 1000,
    log_ingreso   = log(ingpc + 1), # Para prueba de robustez
    rural = ifelse(area == 2, 1, 0),
    peso = fexp,
    anio = as.integer(anio)
  ) %>%
  filter(!is.na(provincia), !is.na(acceso_dig), !is.na(educ_grupo), !is.na(peso), peso > 0)

cat("    Observaciones válidas:", nrow(base), "\n")

# -----------------------------------------------------------------------------
# 3. AGREGACIÓN PROVINCIA-AÑO Y BRECHA EDUCATIVA (Tabla 2)
# -----------------------------------------------------------------------------
datos_prov <- base %>%
  group_by(provincia, anio) %>%
  summarise(prop_acceso = weighted.mean(acceso_dig, w = peso, na.rm = TRUE), .groups = "drop") %>%
  tidyr::complete(provincia, anio = 2022:2025) %>%
  arrange(provincia, anio)

# Tabla de brecha educativa
tabla_brecha <- base %>%
  group_by(anio, educ_grupo) %>%
  summarise(prop = weighted.mean(acceso_dig, w = peso, na.rm = TRUE), .groups = "drop") %>%
  pivot_wider(names_from = educ_grupo, values_from = prop) %>%
  mutate(brecha_pp = round((Superior - `Básica o menos`) * 100, 1))

write_csv(tabla_brecha, file.path(ruta_tablas, "tabla2_brecha_educativa.csv"))

# -----------------------------------------------------------------------------
# 4. FPCA (SVD ROBUSTO)
# -----------------------------------------------------------------------------
tiempo <- 2022:2025
matriz_acceso <- datos_prov %>%
  pivot_wider(id_cols = provincia, names_from = anio, values_from = prop_acceso) %>%
  column_to_rownames("provincia") %>% as.matrix()

basis_obj <- create.bspline.basis(rangeval = range(tiempo), nbasis = 4, norder = 4)
fd_par    <- fdPar(basis_obj, Lfdobj = 2, lambda = 1e-2)
fd_smooth <- smooth.basis(tiempo, t(matriz_acceso), fd_par)
fd_obj    <- fd_smooth$fd

t_fino <- seq(2022, 2025, length.out = 100)
Y_eval <- eval.fd(t_fino, fd_obj)
Y_cent  <- scale(t(Y_eval), center = TRUE, scale = FALSE)
svd_res <- svd(Y_cent)
var_exp <- svd_res$d^2 / sum(svd_res$d^2)

signo_cp1 <- ifelse(mean(svd_res$u[rownames(matriz_acceso) %in% c("Pichincha","Guayas"), 1]) < 0, 1, -1)
scores <- Y_cent %*% svd_res$v[, 1:2]
scores[,1] <- scores[,1] * signo_cp1
rownames(scores) <- rownames(matriz_acceso)
colnames(scores) <- c("CP1_nivel", "CP2_tendencia")

# Guardar varianza FPCA (Tabla 5)
tabla_fpca <- data.frame(
  Componente = paste0("CP", 1:4),
  Varianza_explicada_pct = round(var_exp[1:4] * 100, 2),
  Varianza_acumulada_pct = round(cumsum(var_exp[1:4]) * 100, 2)
)
write_csv(tabla_fpca, file.path(ruta_tablas, "tabla5_varianza_fpca.csv"))

# -----------------------------------------------------------------------------
# 5. CLUSTERING Y VALIDACIÓN
# -----------------------------------------------------------------------------
set.seed(123)
scores_cl <- scores[rownames(scores) != "Morona Santiago", ]
km <- kmeans(scores_cl, centers = 3, nstart = 25)
cluster_all <- rep(99L, nrow(scores))
names(cluster_all) <- rownames(scores)
cluster_all[rownames(scores_cl)] <- km$cluster

# Validación
sil <- silhouette(km$cluster, dist(scores_cl))
pam_res <- pam(scores_cl, k = 3)
ari_pam <- adjustedRandIndex(km$cluster, pam_res$clustering)

km_curvas <- kmeans(matriz_acceso[rownames(scores_cl), ], centers = 3, nstart = 25)
ari_val <- adjustedRandIndex(km$cluster, km_curvas$cluster)

evaluar_estabilidad <- function(k, B = 500) {
  jac <- numeric(B)
  for (b in 1:B) {
    idx <- sample(nrow(scores_cl), size = round(nrow(scores_cl) * 0.9), replace = FALSE)
    km_b <- kmeans(scores_cl[idx, ], centers = k, nstart = 25)
    tab <- table(km$cluster[idx], km_b$cluster)
    mapa <- apply(tab, 2, function(col) as.integer(names(which.max(col))))
    km_b_al <- mapa[as.character(km_b$cluster)]
    jac[b] <- mean(sapply(1:k, function(j) {
      s1 <- idx[km$cluster[idx] == j]; s2 <- idx[km_b_al == j]
      if(length(s1)==0 || length(s2)==0) return(NA)
      length(intersect(s1, s2)) / length(union(s1, s2))
    }), na.rm = TRUE)
  }
  mean(jac, na.rm = TRUE)
}
jaccard_k3 <- evaluar_estabilidad(3, B = 500)

# ANOVA Funcional y MANOVA
Y_anova <- t(eval.fd(t_fino, fd_obj))
Y_anova <- Y_anova[rownames(Y_anova) != "Morona Santiago", ]
calcular_F_fun <- function(curvas, grupos) {
  n <- nrow(curvas); k <- length(unique(grupos))
  medias_grupo <- apply(curvas, 2, function(col) tapply(col, grupos, mean))
  medias_global <- colMeans(curvas)
  SS_between <- sum(sapply(unique(grupos), function(g) length(which(grupos==g)) * sum((medias_grupo[as.character(g), ] - medias_global)^2)))
  SS_within <- sum(sapply(unique(grupos), function(g) sum(sweep(curvas[grupos==g, , drop=FALSE], 2, medias_grupo[as.character(g), ])^2)))
  (SS_between / (k - 1)) / (SS_within / (n - k))
}
F_obs <- calcular_F_fun(Y_anova, km$cluster)
set.seed(123)
F_perm <- replicate(1000, calcular_F_fun(Y_anova, sample(km$cluster)))
p_perm <- mean(F_perm >= F_obs)

medias_grupo <- apply(Y_anova, 2, function(col) tapply(col, km$cluster, mean))
medias_global <- colMeans(Y_anova)
SS_between <- sum(sapply(unique(km$cluster), function(g) length(which(km$cluster==g)) * sum((medias_grupo[as.character(g), ] - medias_global)^2)))
SS_within <- sum(sapply(unique(km$cluster), function(g) sum(sweep(Y_anova[km$cluster==g, , drop=FALSE], 2, medias_grupo[as.character(g), ])^2)))
eta2 <- SS_between / (SS_between + SS_within)

scores_df <- data.frame(CP1 = scores_cl[,1], CP2 = scores_cl[,2], cluster = factor(km$cluster))
manova_sum <- summary(manova(cbind(CP1, CP2) ~ cluster, data = scores_df), test = "Pillai")
pillai_val <- manova_sum$stats[1, "Pillai"]
p_manova <- manova_sum$stats[1, 6]

# Guardar Tabla Validación (Tabla 4)
tabla_validacion <- data.frame(
  Prueba = c("Silueta promedio", "K-means vs PAM (ARI)", "ARI (scores vs curvas)", "Bootstrap Jaccard (k=3)", "ANOVA funcional F", "ANOVA funcional p", "Eta-cuadrado funcional (η²)", "MANOVA Pillai", "MANOVA p"),
  Resultado = c(as.character(round(mean(sil[, 3]), 3)), as.character(round(ari_pam, 3)), as.character(round(ari_val, 3)), as.character(round(jaccard_k3, 3)), as.character(round(F_obs, 2)), format.pval(p_perm, digits = 4), as.character(round(eta2, 3)), as.character(round(pillai_val, 3)), format.pval(p_manova, digits = 4))
)
write_csv(tabla_validacion, file.path(ruta_tablas, "tabla4_validacion_clusters.csv"))

# -----------------------------------------------------------------------------
# 6. MODELO LOGÍSTICO Y PRUEBA DE ROBUSTEZ
# -----------------------------------------------------------------------------
base_modelo <- base %>% filter(!is.na(ingreso_miles), !is.na(rural), !is.na(region))
modelo <- glm(acceso_dig ~ educ_grupo + ingreso_miles + rural + region, data = base_modelo, family = binomial)

# Robustez con log(ingreso)
modelo_log <- glm(acceso_dig ~ educ_grupo + log_ingreso + rural + region, data = base_modelo, family = binomial)
or_log <- tidy(modelo_log, exponentiate = TRUE, conf.int = TRUE) %>% filter(term != "(Intercept)")
write_csv(or_log, file.path(ruta_tablas, "tablaS1_robustez_log_ingreso.csv"))

# Odds Ratios Principales
resultados_or <- tidy(modelo, exponentiate = TRUE, conf.int = TRUE) %>%
  filter(term != "(Intercept)") %>%
  mutate(term = case_when(
    term == "educ_grupoSecundaria/Bachillerato" ~ "Educación: Secundaria (vs. Básica)",
    term == "educ_grupoSuperior"                ~ "Educación: Superior (vs. Básica)",
    term == "ingreso_miles"                     ~ "Ingreso per cápita (+$1,000 USD)",
    term == "rural"                             ~ "Área Rural (vs. Urbana)",
    str_detect(term, "region")                  ~ str_replace(term, "region", "Región: "),
    TRUE ~ term
  ))
write_csv(resultados_or, file.path(ruta_tablas, "tabla3_odds_ratios.csv"))

# Resumen provincial
resumen_prov <- data.frame(
  provincia = rownames(scores), CP1_nivel = round(scores[,1], 4),
  CP2_tend = round(scores[,2], 4), cluster = cluster_all, row.names = NULL
) %>% arrange(desc(CP1_nivel))
write_csv(resumen_prov, file.path(ruta_tablas, "tabla1_resumen_provincial.csv"))

# -----------------------------------------------------------------------------
# 7. GENERACIÓN DE GRÁFICOS EN INGLÉS (ALTA RESOLUCIÓN)
# -----------------------------------------------------------------------------
colores_cluster <- c("Cluster 1" = "#1f77b4", "Cluster 2" = "#d62728", "Cluster 3" = "#2ca02c", "Outlier" = "#000000")

# Fig 1: Brecha educativa
df_brecha <- tabla_brecha %>%
  pivot_longer(cols = c("Básica o menos", "Secundaria/Bachillerato", "Superior"), names_to = "nivel", values_to = "prop") %>%
  mutate(nivel_en = factor(nivel, levels = c("Básica o menos", "Secundaria/Bachillerato", "Superior"), labels = c("Basic or less", "Secondary/Bachelor", "Higher education")))

p1 <- ggplot(df_brecha, aes(x = anio, y = prop, color = nivel_en, group = nivel_en)) +
  geom_line(linewidth = 1.2) + geom_point(size = 4) +
  scale_y_continuous(labels = scales::percent, limits = c(0, 1)) +
  scale_x_continuous(breaks = 2022:2025) +
  scale_color_manual(values = c("Basic or less" = "#d62728", "Secondary/Bachelor" = "#ff7f0e", "Higher education" = "#1f77b4")) +
  theme_bw(base_size = 14) +
  labs(title = "Digital divide by educational level (Ecuador, 2022-2025)", x = "Year", y = "Proportion with digital access", color = "Educational level") +
  theme(legend.position = "bottom")
ggsave(file.path(ruta_figuras, "fig1_brecha_educativa_EN.png"), p1, width = 9, height = 6, dpi = 300)

# Fig 2: Espacio funcional
df_scores <- data.frame(provincia = rownames(scores), CP1 = scores[,1], CP2 = scores[,2], cluster = factor(cluster_all, levels = c(1, 2, 3, 99), labels = c("Cluster 1", "Cluster 2", "Cluster 3", "Outlier")))
p2 <- ggplot(df_scores, aes(x = CP1, y = CP2, color = cluster)) +
  geom_point(size = 4, alpha = 0.8) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "gray50") + geom_vline(xintercept = 0, linetype = "dashed", color = "gray50") +
  geom_text_repel(aes(label = provincia), size = 3.5, box.padding = 0.5, max.overlaps = 30, show.legend = FALSE) +
  scale_color_manual(values = colores_cluster) +
  theme_bw(base_size = 14) +
  labs(title = "Provincial trajectories in the functional space (2022-2025)", x = "CP1 - Access level (higher = more access)", y = "CP2 - Trend (higher = faster growth)", color = "Group")
ggsave(file.path(ruta_figuras, "fig2_espacio_funcional_EN.png"), p2, width = 10, height = 7, dpi = 300)

# Fig 3: Odds Ratios
df_or_en <- resultados_or %>% mutate(term_en = case_when(
  term == "Educación: Secundaria (vs. Básica)" ~ "Education: Secondary (vs. Basic)",
  term == "Educación: Superior (vs. Básica)"   ~ "Education: Higher (vs. Basic)",
  term == "Ingreso per cápita (+$1,000 USD)"   ~ "Per capita income (+$1,000 USD)",
  term == "Área Rural (vs. Urbana)"            ~ "Rural Area (vs. Urban)",
  term == "Región: Costa"                      ~ "Region: Coast",
  term == "Región: Amazonía"                   ~ "Region: Amazon",
  term == "Región: Galápagos"                  ~ "Region: Galapagos",
  TRUE ~ term))
df_or_en$term_en <- factor(df_or_en$term_en, levels = df_or_en$term_en[order(df_or_en$estimate)])
p3 <- ggplot(df_or_en, aes(x = term_en, y = estimate, color = term_en)) +
  geom_point(size = 4) + geom_errorbar(aes(ymin = conf.low, ymax = conf.high), width = 0.2, linewidth = 1) +
  geom_hline(yintercept = 1, linetype = "dashed", color = "red", linewidth = 0.8) +
  coord_flip() + scale_y_log10(breaks = c(0.1, 0.5, 1, 2, 5, 10, 50, 100)) +
  theme_bw(base_size = 14) +
  labs(title = "Probability of Digital Access (Odds Ratios)", subtitle = "Red line = no effect. Values > 1 indicate higher probability of access", x = "", y = "Odds Ratio (log scale)") +
  theme(legend.position = "none")
ggsave(file.path(ruta_figuras, "fig3_odds_ratios_EN.png"), p3, width = 10, height = 7, dpi = 300)

# Fig 4: Dendrograma
hc <- hclust(dist(scores_cl, method = "euclidean"), method = "ward.D2")
p4 <- fviz_dend(hc, k = 3, cex = 0.7, k_colors = c("#1f77b4", "#d62728", "#2ca02c"), color_labels_by_k = TRUE, rect = TRUE, rect_border = c("#1f77b4", "#d62728", "#2ca02c"), rect_fill = TRUE, main = "Hierarchical Clustering Dendrogram (Ward's Method)", xlab = "Provinces", ylab = "Distance (Height)")
ggsave(file.path(ruta_figuras, "fig4_dendrograma_EN.png"), p4, width = 10, height = 7, dpi = 300)

# Fig 5: Perfiles de clúster
df_perfiles <- datos_prov %>%
  left_join(data.frame(provincia = names(cluster_all), cluster = cluster_all), by = "provincia") %>%
  filter(cluster != 99) %>%
  mutate(cluster_en = factor(cluster, levels = c(1, 2, 3), labels = c("Cluster 1", "Cluster 2", "Cluster 3"))) %>%
  group_by(cluster_en, anio) %>%
  summarise(mean_access = mean(prop_acceso, na.rm = TRUE), se = sd(prop_acceso)/sqrt(n()), .groups = "drop")

p5 <- ggplot(df_perfiles, aes(x = anio, y = mean_access, color = cluster_en, group = cluster_en)) +
  geom_line(linewidth = 1.2) + geom_point(size = 4) +
  geom_ribbon(aes(ymin = mean_access - 1.96*se, ymax = mean_access + 1.96*se, fill = cluster_en), alpha = 0.2, color = NA) +
  scale_y_continuous(labels = scales::percent, limits = c(0, 1)) + scale_x_continuous(breaks = 2022:2025) +
  scale_color_manual(values = c("#1f77b4", "#d62728", "#2ca02c")) + scale_fill_manual(values = c("#1f77b4", "#d62728", "#2ca02c")) +
  theme_bw(base_size = 14) +
  labs(title = "Mean Digital Access Trajectories by Cluster (2022-2025)", subtitle = "Shaded areas represent 95% confidence intervals", x = "Year", y = "Mean proportion of digital access", color = "Group", fill = "Group") +
  theme(legend.position = "bottom")
ggsave(file.path(ruta_figuras, "fig5_perfiles_cluster_EN.png"), p5, width = 9, height = 6, dpi = 300)

cat("\n✅ PROCESO COMPLETADO. Tablas y Figuras guardadas en las carpetas 'output/tables' y 'output/figures'.\n")