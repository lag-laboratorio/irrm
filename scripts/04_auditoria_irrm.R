# ==============================================================================
# PROJETO: IRRM - Parque Nacional Serra da Capivara
# SCRIPT 04: Auditoria de Consistencia, Bordas Climaticas e Coerencia Fisica
# ==============================================================================

library(terra)
library(sf)
library(dplyr)

setwd("C:/Users/limer/Documentos/artigos/radiacao_parna")
dir.create("resultados/04_auditoria", recursive = TRUE, showWarnings = FALSE)

# 1. Carregar tabela final e raster original de I_rad (antes do preenchimento)
sitios_irrm <- st_read("resultados/03_indice_irrm/sitios_parna_irrm_2022_2023.gpkg", quiet = TRUE)
df          <- st_drop_geometry(sitios_irrm)
i_rad_orig  <- rast("resultados/03_indice_irrm/I_rad_2024_2025_utm23s.tif")

cols_idx <- c("I_rad", "I_hid", "I_lit_geo", "I_veg", "IRRM")

# 2. Checar limites [0, 1], NAs e valores extremos
cat("--- 1. LIMITES E NAs ---\n")
print(sapply(df[, cols_idx], function(x) {
  c(min = min(x, na.rm = TRUE),
    max = max(x, na.rm = TRUE),
    nas = sum(is.na(x)))
}))

# 3. Checar duplicidades de COD_ ou coordenadas
cat("\n--- 2. DUPLICIDADES ---\n")
cat("Total de linhas:", nrow(df), "| COD_ unicos:", n_distinct(df$COD_), "\n")
dups_cod <- df %>% filter(!is.na(COD_)) %>% count(COD_) %>% filter(n > 1)
print(dups_cod)

# 4. Auditar os sitios que estavam originalmente sem I_rad na grade original
ext_orig <- terra::extract(i_rad_orig, vect(sitios_irrm), ID = FALSE)[[1]]
idx_borda <- which(is.na(ext_orig))

cat("\n--- 3. SITIOS DE BORDA (NA NO I_RAD ORIGINAL) ---\n")
if (length(idx_borda) > 0) {
  # Calcular distancia (em metros) ate o pixel valido mais proximo de i_rad_orig
  validos_pts <- as.points(i_rad_orig, values = FALSE, na.rm = TRUE)
  dists_m <- nearest(vect(sitios_irrm[idx_borda, ]), validos_pts)
  dist_vals <- distance(vect(sitios_irrm[idx_borda, ]), dists_m)
  
  aud_borda <- df[idx_borda, c("COD_", "SITIOS_ARQ", "I_rad", "I_hid", "I_lit_geo", "I_veg", "IRRM")] %>%
    mutate(dist_pixel_valido_m = round(dist_vals, 1))
  print(aud_borda)
  write.csv(aud_borda, "resultados/04_auditoria/auditoria_bordas_irad.csv", row.names = FALSE)
} else {
  cat("Nenhum sitio com NA em I_rad original.\n")
}

# 5. Distribuicao de I_veg e Top 15 por IRRM
cat("\n--- 4. DISTRIBUICAO DE I_veg ---\n")
print(table(round(df$I_veg, 2)))

cat("\n--- 5. TOP 15 SITIOS POR IRRM ---\n")
top15 <- df %>%
  arrange(desc(IRRM)) %>%
  select(COD_, SITIOS_ARQ, LOCALIZACA, I_rad, I_hid, I_lit_geo, I_veg, IRRM) %>%
  head(15)
print(top15)
write.csv(top15, "resultados/04_auditoria/top15_irrm.csv", row.names = FALSE)

# 6. Contribuicao media de cada subindice ao IRRM (pesos 0.30, 0.25, 0.25, 0.20)
contrib <- df %>%
  summarise(
    contrib_I_rad     = mean(0.30 * I_rad, na.rm = TRUE),
    contrib_I_hid     = mean(0.25 * I_hid, na.rm = TRUE),
    contrib_I_lit_geo = mean(0.25 * I_lit_geo, na.rm = TRUE),
    contrib_I_veg     = mean(0.20 * I_veg, na.rm = TRUE),
    IRRM_medio        = mean(IRRM, na.rm = TRUE)
  )
cat("\n--- 6. CONTRIBUICAO MEDIA AO IRRM ---\n")
print(contrib)