# ==============================================================================
# PROJETO: IRRM - Parque Nacional Serra da Capivara
# SCRIPT 03: Normalizacao, Calculo dos 4 Subindices e IRRM
# CRS de referencia: SIRGAS 2000 / UTM Zone 23S (EPSG:31983)
# Clima e CHIRPS: 2024-2025 | MapBiomas: 2022-2023 (Colecao 9)
# ==============================================================================

library(terra)
library(sf)
library(dplyr)

setwd("C:/Users/limer/Documentos/artigos/radiacao_parna")
dir.create("resultados/03_indice_irrm", recursive = TRUE, showWarnings = FALSE)

# ------------------------------------------------------------------------------
# 1. GRADE DE REFERENCIA (30 m - EPSG:31983) E SITIOS ARQUEOLOGICOS
# ------------------------------------------------------------------------------
grade_ref  <- rast("kmls/nasden30_utm.tiff")
sitios     <- st_read("kmls/sitios_parna.gpkg", quiet = TRUE)
sitios_utm <- st_transform(sitios, crs(grade_ref))

alinhar <- function(r, metodo = "bilinear") {
  if (!same.crs(r, grade_ref)) {
    r <- project(r, crs(grade_ref), method = metodo)
  }
  resample(r, grade_ref, method = metodo)
}

norm_01 <- function(r, inverter = FALSE) {
  vals  <- minmax(r)
  min_v <- vals[1, 1]
  max_v <- vals[2, 1]
  if (is.na(min_v) || is.na(max_v) || max_v == min_v) {
    return(rast(r, vals = 0))
  }
  r_norm <- (r - min_v) / (max_v - min_v)
  r_norm <- clamp(r_norm, lower = 0, upper = 1)
  if (inverter) r_norm <- 1 - r_norm
  r_norm
}

# ------------------------------------------------------------------------------
# 2. CARREGAR E ALINHAR VARIAVEIS POR SUBINDICE
# ------------------------------------------------------------------------------
# A) Subindice Radiativo e Termico (I_rad): medias 2024-2025 + horas de sol
rs_24_25         <- alinhar(mean(rast("resultados/01_clima/Rs_mensal_2024_2025_utm23s.tif"), na.rm = TRUE))
rn_24_25         <- alinhar(mean(rast("resultados/01_clima/Rn_mensal_2024_2025_utm23s.tif"), na.rm = TRUE))
dias_secos_24_25 <- alinhar(mean(rast("resultados/01_clima/dias_secos_ur30_2024_2025_utm23s.tif"), na.rm = TRUE))
horas_sol        <- alinhar(rast("kmls/horas_sol.tiff"))

i_rad <- (norm_01(rs_24_25) + norm_01(rn_24_25) + norm_01(dias_secos_24_25) + norm_01(horas_sol)) / 4

# B) Subindice Hidrico e Escorrimento (I_hid): CHIRPS 2024-2025 + TWI + Declividade
arq_chirps   <- sort(list.files("chirps", pattern = "\\.tif$", full.names = TRUE))
chirps_24_25 <- alinhar(mean(rast(arq_chirps), na.rm = TRUE))
twi          <- alinhar(rast("kmls/twi.tif"))
declividade  <- alinhar(rast("kmls/declividade.tif"))

i_hid <- (norm_01(chirps_24_25) + norm_01(twi) + norm_01(declividade)) / 3

# C) Subindice Litologico e Relevo Estatico (I_lit_geo)
susc_lit   <- alinhar(rast("resultados/02_estaticos/litologia_susc_utm23s.tif"), metodo = "near")
rugosidade <- alinhar(rast("kmls/rugosidade.tif"))
ipt        <- alinhar(rast("kmls/ipt.tif"))

i_lit_geo <- (norm_01(susc_lit) + norm_01(rugosidade) + norm_01(ipt)) / 3

# D) Subindice de Cobertura Vegetal Dinamico (I_veg): MapBiomas 2022-2023 (near)
# Classes 3 (Formacao Florestal) e 4 (Formacao Savanica) como vegetacao nativa
mb22 <- alinhar(rast("kmls/mapbioma_2022_utm23s.tif"), metodo = "near")
mb23 <- alinhar(rast("kmls/mapbioma_2023_utm23s.tif"), metodo = "near")

veg_nat_22    <- ifel(mb22 %in% c(3, 4), 1, 0)
veg_nat_23    <- ifel(mb23 %in% c(3, 4), 1, 0)
veg_nat_media <- (veg_nat_22 + veg_nat_23) / 2

i_veg <- norm_01(veg_nat_media, inverter = TRUE)

# ------------------------------------------------------------------------------
# 3. CALCULAR IRRM COM PESOS INICIAIS (w1 + w2 + w3 + w4 = 1)
# ------------------------------------------------------------------------------
w1 <- 0.30 # I_rad
w2 <- 0.25 # I_hid
w3 <- 0.25 # I_lit_geo
w4 <- 0.20 # I_veg
stopifnot(abs((w1 + w2 + w3 + w4) - 1) < 1e-6)

irrm <- w1 * i_rad + w2 * i_hid + w3 * i_lit_geo + w4 * i_veg

i_rad_1     <- i_rad[[1]]
i_hid_1     <- i_hid[[1]]
i_lit_geo_1 <- i_lit_geo[[1]]
i_veg_1     <- i_veg[[1]]
irrm_1      <- irrm[[1]]

writeRaster(i_rad_1,     "resultados/03_indice_irrm/I_rad_2024_2025_utm23s.tif",    overwrite = TRUE)
writeRaster(i_hid_1,     "resultados/03_indice_irrm/I_hid_2024_2025_utm23s.tif",    overwrite = TRUE)
writeRaster(i_lit_geo_1, "resultados/03_indice_irrm/I_lit_geo_utm23s.tif",          overwrite = TRUE)
writeRaster(i_veg_1,     "resultados/03_indice_irrm/I_veg_2022_2023_utm23s.tif",    overwrite = TRUE)
writeRaster(irrm_1,      "resultados/03_indice_irrm/IRRM_2022_2023_clima24_25.tif", overwrite = TRUE)

# ------------------------------------------------------------------------------
# 4. EXTRAIR VALORES PARA OS SITIOS ARQUEOLOGICOS E EXPORTAR GPKG + CSV
# ------------------------------------------------------------------------------
pilha_indices <- c(i_rad_1, i_hid_1, i_lit_geo_1, i_veg_1, irrm_1)
names(pilha_indices) <- c("I_rad", "I_hid", "I_lit_geo", "I_veg", "IRRM")
stopifnot(nlyr(pilha_indices) == 5)

valores_sitios <- terra::extract(pilha_indices, vect(sitios_utm), ID = FALSE)

idx_na <- which(is.na(valores_sitios$I_rad))
if (length(idx_na) > 0) {
  pts_na <- vect(sitios_utm[idx_na, ])
  for (nm in names(pilha_indices)) {
    ext_camada <- terra::extract(
      pilha_indices[[nm]],
      pts_na,
      search_radius = 60,
      ID = FALSE
    )
    valores_sitios[idx_na, nm] <- ext_camada[[1]]
  }
}

sitios_irrm <- cbind(sitios_utm, valores_sitios)

st_write(
  sitios_irrm,
  "resultados/03_indice_irrm/sitios_parna_irrm_2022_2023.gpkg",
  delete_dsn = TRUE,
  quiet = TRUE
)

write.csv(
  st_drop_geometry(sitios_irrm),
  "resultados/03_indice_irrm/sitios_parna_irrm_2022_2023.csv",
  row.names = FALSE
)

print(summary(st_drop_geometry(sitios_irrm)[, c("I_rad", "I_hid", "I_lit_geo", "I_veg", "IRRM")]))
print(colSums(is.na(st_drop_geometry(sitios_irrm)[, c("I_rad", "I_hid", "I_lit_geo", "I_veg", "IRRM")])))
message("Exportacao concluida em resultados/03_indice_irrm/")

##############################################################
library(terra)
library(sf)
library(dplyr)

df_sitios <- st_drop_geometry(sitios_irrm)

# 1. Ver quais sao os 4 sitios com NA em I_rad
linhas_na <- which(is.na(df_sitios$I_rad))
print(df_sitios[linhas_na, c("COD_", "SITIOS_ARQ", "I_rad", "I_hid", "I_lit_geo", "I_veg", "IRRM")])

# 2. Preencher os 4 NAs de I_rad com o pixel valido mais proximo na grade de I_rad
if (length(linhas_na) > 0) {
  r_irad_fill <- focal(i_rad_1, w = 15, fun = "mean", na.policy = "only", na.rm = TRUE)
  pts_na_v    <- vect(sitios_utm[linhas_na, ])
  irad_fill_vals <- terra::extract(r_irad_fill, pts_na_v, ID = FALSE)[[1]]
  
  # Se ainda sobrar algum NA, usa raio maior (50 km)
  ainda_na <- which(is.na(irad_fill_vals))
  if (length(ainda_na) > 0) {
    irad_fill_vals[ainda_na] <- terra::extract(
      r_irad_fill,
      pts_na_v[ainda_na, ],
      search_radius = 50000,
      ID = FALSE
    )[[1]]
  }
  
  sitios_irrm$I_rad[linhas_na] <- irad_fill_vals
  sitios_irrm$IRRM[linhas_na]  <- w1 * sitios_irrm$I_rad[linhas_na] +
    w2 * sitios_irrm$I_hid[linhas_na] +
    w3 * sitios_irrm$I_lit_geo[linhas_na] +
    w4 * sitios_irrm$I_veg[linhas_na]
  
  st_write(
    sitios_irrm,
    "resultados/03_indice_irrm/sitios_parna_irrm_2022_2023.gpkg",
    delete_dsn = TRUE,
    quiet = TRUE
  )
  write.csv(
    st_drop_geometry(sitios_irrm),
    "resultados/03_indice_irrm/sitios_parna_irrm_2022_2023.csv",
    row.names = FALSE
  )
}

# 3. Conferencia final sem NAs e Top 10 sitios por IRRM
print(colSums(is.na(st_drop_geometry(sitios_irrm)[, c("I_rad", "I_hid", "I_lit_geo", "I_veg", "IRRM")])))
print(
  st_drop_geometry(sitios_irrm) %>%
    arrange(desc(IRRM)) %>%
    select(COD_, SITIOS_ARQ, I_rad, I_hid, I_lit_geo, I_veg, IRRM) %>%
    head(10)
)
