# ==============================================================================
# PROJETO: IRRM - Parque Nacional Serra da Capivara
# SCRIPT 01: Processamento ERA5-Land Horário (2024 e 2025) - Rs e Rn
# ==============================================================================

# Localizar a pasta de trabalho
setwd("C:/Users/limer/Documentos/artigos/radiacao_parna")


library(terra)
library(lubridate)

dir.create("resultados/01_clima", recursive = TRUE, showWarnings = FALSE)

# ------------------------------------------------------------------------------
# 1. LISTAR E LER TODOS OS ARQUIVOS .NC DE 2024 E 2025 EM dados_brutos/
# ------------------------------------------------------------------------------
arquivos_nc <- sort(list.files("dados_brutos", pattern = "\\.nc$", full.names = TRUE))
stopifnot("Nenhum arquivo .nc encontrado em dados_brutos/" = length(arquivos_nc) > 0)

# Função auxiliar para extrair uma variável específica de cada arquivo .nc
# (funciona mesmo quando cada .nc contém várias variáveis juntas)
ler_variavel_nc <- function(arquivos, padrao_nome) {
  lista_r <- lapply(arquivos, function(f) {
    r <- rast(f)
    idx <- grep(padrao_nome, names(r), ignore.case = TRUE)
    if (length(idx) == 0) {
      stop(paste("Variável", padrao_nome, "não encontrada em:", f,
                 "\nNomes disponíveis:", paste(unique(names(r)), collapse = ", ")))
    }
    r[[idx]]
  })
  r_all <- rast(lista_r)
  # Ordena cronologicamente caso os arquivos estejam fora de ordem
  ord <- order(time(r_all))
  r_all[[ord]]
}

# No ERA5-Land do CDS, os nomes costumam aparecer como t2m / 2m_temperature e d2m / 2m_dewpoint_temperature
r_t2m_k <- ler_variavel_nc(arquivos_nc, "t2m|2m_temperature")
r_d2m_k <- ler_variavel_nc(arquivos_nc, "d2m|2m_dewpoint_temperature")

# Converter de Kelvin para Celsius
r_t2m <- r_t2m_k - 273.15
r_d2m <- r_d2m_k - 273.15

# ------------------------------------------------------------------------------
# 2. AJUSTAR FUSO HORÁRIO (UTC -> AMERICA/FORTALEZA, UTC-3) E INDICADORES DIÁRIOS
# ------------------------------------------------------------------------------
# Garante interpretação explícita em UTC antes de converter para o horário local
tempos_utc   <- as.POSIXct(time(r_t2m), tz = "UTC")
tempos_local <- with_tz(tempos_utc, tzone = "America/Fortaleza")
datas_locais <- as.Date(tempos_local)

t_med_diaria  <- tapp(r_t2m, index = datas_locais, fun = mean, na.rm = TRUE)
t_max_diaria  <- tapp(r_t2m, index = datas_locais, fun = max,  na.rm = TRUE)
t_min_diaria  <- tapp(r_t2m, index = datas_locais, fun = min,  na.rm = TRUE)
td_med_diaria <- tapp(r_d2m, index = datas_locais, fun = mean, na.rm = TRUE)

# Umidade relativa horária (%) via Magnus-Tetens e resumos diários/mensais
es_t  <- 0.6108 * exp((17.27 * r_t2m) / (r_t2m + 237.3))
es_td <- 0.6108 * exp((17.27 * r_d2m) / (r_d2m + 237.3))
ur_horaria <- clamp(100 * (es_td / es_t), lower = 0, upper = 100)

ur_med_diaria <- tapp(ur_horaria, index = datas_locais, fun = mean, na.rm = TRUE)
ur_min_diaria <- tapp(ur_horaria, index = datas_locais, fun = min,  na.rm = TRUE)

# Vetor ordenado de datas diárias (corresponde exatamente às camadas geradas pelo tapp(..., index = datas_locais))
datas_vec <- sort(unique(datas_locais))

dias_secos_flag  <- ur_med_diaria < 30
ano_mes_diario   <- format(datas_vec, "%Y-%m")
dias_secos_mensal <- tapp(dias_secos_flag, index = ano_mes_diario, fun = sum, na.rm = TRUE)



# ------------------------------------------------------------------------------
# 3. RADIAÇÃO GLOBAL (HARGREAVES-SAMANI) E LÍQUIDA (FAO-56) DIÁRIAS
# ------------------------------------------------------------------------------
# Se você já tiver o DEM em UTM 23S, reamostra para a grade do ERA5-Land;
# caso ainda não tenha o DEM pronto, usa altitude z = 0 como fallback temporário
caminho_dem <- "kmls/nasden30_utm.tiff"
if (file.exists(caminho_dem)) {
  dem <- rast(caminho_dem)
  dem_era5 <- resample(project(dem, crs(t_max_diaria)), t_max_diaria[[1]], method = "bilinear")
} else {
  message("DEM não encontrado em dados_brutos/nasden30_utm.tiff; usando z = 0 m temporariamente.")
  dem_era5 <- rast(t_max_diaria[[1]], vals = 0)
}

coords_lat <- init(t_max_diaria[[1]], "y")
phi <- coords_lat * (pi / 180)

datas_vec <- sort(unique(datas_locais))
J <- yday(datas_vec)

Gsc    <- 0.0820
dr     <- 1 + 0.033 * cos((2 * pi / 365) * J)
delta  <- 0.409 * sin((2 * pi / 365) * J - 1.39)
kRs    <- 0.16
albedo <- 0.23
sigma  <- 4.903e-9

lista_Rs <- vector("list", length(J))
lista_Rn <- vector("list", length(J))

for (i in seq_along(J)) {
  ws <- acos(clamp(-tan(phi) * tan(delta[i]), lower = -1, upper = 1))
  Ra <- (24 * 60 / pi) * Gsc * dr[i] *
    (ws * sin(phi) * sin(delta[i]) + cos(phi) * cos(delta[i]) * sin(ws))
  
  dT <- clamp(t_max_diaria[[i]] - t_min_diaria[[i]], lower = 0)
  Rs <- kRs * sqrt(dT) * Ra
  
  Rso <- (0.75 + 2e-5 * dem_era5) * Ra
  Rns <- (1 - albedo) * Rs
  
  ea <- 0.6108 * exp((17.27 * td_med_diaria[[i]]) / (td_med_diaria[[i]] + 237.3))
  
  tmax_k4 <- (t_max_diaria[[i]] + 273.15)^4
  tmin_k4 <- (t_min_diaria[[i]] + 273.15)^4
  raz_rs  <- clamp(Rs / Rso, lower = 0.25, upper = 1.0)
  
  Rnl <- sigma * ((tmax_k4 + tmin_k4) / 2) * (0.34 - 0.14 * sqrt(ea)) * (1.35 * raz_rs - 0.35)
  Rn  <- Rns - Rnl
  
  lista_Rs[[i]] <- Rs
  lista_Rn[[i]] <- Rn
}

Rs_diario <- rast(lista_Rs); names(Rs_diario) <- as.character(datas_vec)
Rn_diario <- rast(lista_Rn); names(Rn_diario) <- as.character(datas_vec)

Rs_mensal <- tapp(Rs_diario, index = ano_mes_diario, fun = mean, na.rm = TRUE)
Rn_mensal <- tapp(Rn_diario, index = ano_mes_diario, fun = mean, na.rm = TRUE)

# ------------------------------------------------------------------------------
# 4. REPROJETAR PARA SIRGAS 2000 / UTM 23S (EPSG:31983) E EXPORTAR
# ------------------------------------------------------------------------------
crs_utm23s <- "EPSG:31983"

writeRaster(project(Rs_mensal, crs_utm23s),
            "resultados/01_clima/Rs_mensal_2024_2025_utm23s.tif", overwrite = TRUE)
writeRaster(project(Rn_mensal, crs_utm23s),
            "resultados/01_clima/Rn_mensal_2024_2025_utm23s.tif", overwrite = TRUE)
writeRaster(project(dias_secos_mensal, crs_utm23s),
            "resultados/01_clima/dias_secos_ur30_2024_2025_utm23s.tif", overwrite = TRUE)

message("Processamento concluído com sucesso em resultados/01_clima/")

class(datas_vec)

length(datas_vec)

nlyr(t_max_diaria)

# ------------------------------------------------------------------------------
# 5. RESUMO ESTATÍSTICO (2024-2025) DE T, UR, Rs E Rn NA ÁREA DO PARNA
# ------------------------------------------------------------------------------
resumir_stack <- function(r_stack, nome_var, fun_espacial = mean) {
  # Média espacial por dia/mês sobre a grade da área de estudo
  serie_espacial <- global(r_stack, fun = fun_espacial, na.rm = TRUE)[, 1]
  data.frame(
    variavel = nome_var,
    n_camadas = nlyr(r_stack),
    media = round(mean(serie_espacial, na.rm = TRUE), 2),
    dp = round(sd(serie_espacial, na.rm = TRUE), 2),
    min = round(min(serie_espacial, na.rm = TRUE), 2),
    mediana = round(median(serie_espacial, na.rm = TRUE), 2),
    max = round(max(serie_espacial, na.rm = TRUE), 2)
  )
}

tab_resumo_clima <- rbind(
  resumir_stack(t_med_diaria,  "T_med_diaria_C"),
  resumir_stack(t_max_diaria,  "T_max_diaria_C"),
  resumir_stack(t_min_diaria,  "T_min_diaria_C"),
  resumir_stack(ur_med_diaria, "UR_med_diaria_pct"),
  resumir_stack(ur_min_diaria, "UR_min_diaria_pct"),
  resumir_stack(Rs_diario,     "Rs_diario_MJ_m2_dia"),
  resumir_stack(Rn_diario,     "Rn_diario_MJ_m2_dia")
)

print(tab_resumo_clima)
write.csv(tab_resumo_clima, "resultados/01_clima/resumo_clima_radiacao_2024_2025.csv", row.names = FALSE)


# ==============================================================================
# QUEBRA ANUAL (2024 vs. 2025) A PARTIR DAS SERIES DIARIAS DO SCRIPT 01
# ==============================================================================

anos_diarios <- format(datas_vec, "%Y")

resumir_por_ano <- function(r_stack, nome_var, fun_espacial = mean, fun_anual = mean, digitos = 2) {
  # Serie espacial diaria (ex.: media espacial por dia sobre a grade)
  serie_diaria <- global(r_stack, fun = fun_espacial, na.rm = TRUE)[, 1]
  df_tmp <- data.frame(
    ano = anos_diarios,
    valor = serie_diaria,
    stringsAsFactors = FALSE
  )
  
  df_tmp %>%
    filter(ano %in% c("2024", "2025")) %>%
    group_by(ano) %>%
    summarise(
      variavel = nome_var,
      n_dias = sum(!is.na(valor)),
      estatistica_anual = round(fun_anual(valor, na.rm = TRUE), digitos),
      dp_diario = round(sd(valor, na.rm = TRUE), digitos),
      min_diario = round(min(valor, na.rm = TRUE), digitos),
      mediana_diaria = round(median(valor, na.rm = TRUE), digitos),
      max_diario = round(max(valor, na.rm = TRUE), digitos),
      .groups = "drop"
    )
}

tab_anual_clima <- bind_rows(
  resumir_por_ano(t_med_diaria,  "T_med_diaria_C",      fun_anual = mean),
  resumir_por_ano(t_max_diaria,  "T_max_diaria_C",      fun_anual = mean),
  resumir_por_ano(t_min_diaria,  "T_min_diaria_C",      fun_anual = mean),
  resumir_por_ano(ur_med_diaria, "UR_med_diaria_pct",   fun_anual = mean),
  resumir_por_ano(ur_min_diaria, "UR_min_diaria_pct",   fun_anual = mean),
  resumir_por_ano(Rs_diario,     "Rs_diario_MJ_m2_dia", fun_anual = mean),
  resumir_por_ano(Rn_diario,     "Rn_diario_MJ_m2_dia", fun_anual = mean),
  resumir_por_ano(dias_secos_flag, "dias_secos_ur30_total_ou_media_espacial", fun_anual = sum, digitos = 1)
)

print(tab_anual_clima, n = Inf)
write.csv(tab_anual_clima, "resultados/01_clima/resumo_anual_2024_2025.csv", row.names = FALSE)
