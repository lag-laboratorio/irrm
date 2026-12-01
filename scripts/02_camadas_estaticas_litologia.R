# ==============================================================================
# PROJETO: IRRM - Parque Nacional Serra da Capivara
# SCRIPT 02: Classificação Automatizada de Suscetibilidade Litológica (Permeabilidade)
# ==============================================================================

library(terra)
library(sf)
library(dplyr)

dir.create("resultados/02_estaticos", recursive = TRUE, showWarnings = FALSE)

# ------------------------------------------------------------------------------
# 1. CARREGAR DEM DE REFERÊNCIA, LITOLOGIA E SÍTIOS ARQUEOLÓGICOS
# ------------------------------------------------------------------------------
dem_utm <- rast("kmls/nasden30_utm.tiff") # Raster base em SIRGAS 2000 / UTM 23S

# Ajuste os caminhos abaixo para onde você salvou os vetores do QGIS
lito   <- st_read("kmls/lito_piaui.gpkg", quiet = TRUE)
sitios <- st_read("kmls/sitios_parna.gpkg", quiet = TRUE)

# Garantir que ambos estejam exatamente no mesmo CRS do DEM (EPSG:31983)
lito_utm   <- st_transform(lito, crs(dem_utm))
sitios_utm <- st_transform(sitios, crs(dem_utm))

# ------------------------------------------------------------------------------
# 2. TABELA DE PONTUAÇÃO POR PERMEABILIDADE E INTERAÇÃO COM A ÁGUA (0 a 1)
# ------------------------------------------------------------------------------
# Regra automatizada baseada nos litotipos presentes em LITOTIPO1:
# - Depósitos inconsolidados (areia/cascalho/argila): porosidade intergranular muito alta -> 0.90
# - Arenitos e associações com ortoconglomerado/seixos: alta permeabilidade/contatos -> 0.80 - 0.85
# - Associações dominadas por siltito/folhelho com arenito: permeabilidade mista/moderada -> 0.60
# - Metassedimentos (filito, xisto, mármore, quartzito): baixa porosidade matricial, fluxo em fraturas -> 0.45 - 0.50
# - Cristalinas (migmatito, ortognaisse, granito/monzodiorito): muito baixa permeabilidade primária -> 0.25 - 0.30

classificar_permeabilidade <- function(litotipo) {
  case_when(
    is.na(litotipo) | trimws(litotipo) == ""                                     ~ NA_real_,
    grepl("Depósitos de areia|cascalho|argila", litotipo, ignore.case = TRUE)    ~ 0.90,
    grepl("Ortoconglomerado", litotipo, ignore.case = TRUE)                      ~ 0.85,
    trimws(litotipo) == "Arenito"                                                ~ 0.80,
    grepl("^Siltito, Folhelho|^Folhelho, Arenito", litotipo, ignore.case = TRUE) ~ 0.60,
    grepl("Mármore|quartzito", litotipo, ignore.case = TRUE)                     ~ 0.50,
    trimws(litotipo) == "Filito"                                                 ~ 0.45,
    grepl("Migmatito|Ortognaisse", litotipo, ignore.case = TRUE)                 ~ 0.30,
    grepl("Granito|Sienogranito|monzodiorito|monzonito", litotipo, ignore.case = TRUE) ~ 0.25,
    TRUE                                                                         ~ 0.50 # Fallback documentado
  )
}

lito_utm <- lito_utm %>%
  mutate(
    LITOTIPO1_limpo = trimws(as.character(LITOTIPO1)),
    susc_lit = classificar_permeabilidade(LITOTIPO1_limpo)
  )

# ------------------------------------------------------------------------------
# 3. AUDITORIA AUTOMÁTICA: QUANTOS SÍTIOS CAEM EM CADA LITOTIPO?
# ------------------------------------------------------------------------------
sitios_com_lito <- st_join(sitios_utm, lito_utm[, c("LITOTIPO1_limpo", "susc_lit")], left = TRUE)

resumo_sitios_lito <- sitios_com_lito %>%
  st_drop_geometry() %>%
  count(LITOTIPO1_limpo, susc_lit, name = "qtd_sitios") %>%
  arrange(desc(qtd_sitios))

print(resumo_sitios_lito)
write.csv(resumo_sitios_lito, "resultados/02_estaticos/auditoria_sitios_por_litotipo.csv", row.names = FALSE)

# ------------------------------------------------------------------------------
# 4. RASTERIZAR SUSCETIBILIDADE LITOLÓGICA NA GRADE DO DEM (30 m - EPSG:31983)
# ------------------------------------------------------------------------------
r_susc_lit <- rasterize(vect(lito_utm), dem_utm, field = "susc_lit", touches = TRUE)

# Preencher eventuais pixels NA isolados nas bordas de polígonos usando moda focal (3x3)
r_susc_lit <- focal(r_susc_lit, w = 3, fun = "modal", na.policy = "only", na.rm = TRUE)

writeRaster(r_susc_lit, "resultados/02_estaticos/litologia_susc_utm23s.tif", overwrite = TRUE)
message("Raster litologia_susc_utm23s.tif e auditoria CSV gerados com sucesso!")
