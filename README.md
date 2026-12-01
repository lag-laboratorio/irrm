# Índice de Risco de Degradação por Radiação e Variáveis Geoambientais (IRRM) — PARNA Serra da Capivara

Fluxo de trabalho aberto e reprodutível (QGIS, R/RStudio e Google Earth Engine) para calcular radiação solar global ($R_s$), radiação líquida ($R_n$) e o **Índice de Risco de Degradação por Radiação e Variáveis Geoambientais (IRRM)** aplicado a **786 sítios arqueológicos** no Parque Nacional Serra da Capivara (Piauí, Brasil).

## Sistema de Referência e Área de Estudo

- **SRC de referência:** `SIRGAS 2000 / UTM zone 23S` (`EPSG:31983`), resolução espacial de **30 m** ancorada no modelo digital de elevação (`NASDEM 30 m`).
- **Extensão da grade em `EPSG:4326`:** `xmin = -42.84313084646007`, `xmax = -42.15979167400404`, `ymin = -8.9833519116197031`, `ymax = -8.4533188808669575`.

## Fontes de Dados e Janelas Temporais

- **Clima e Radiação (`2024–2025`):** variáveis horárias/diárias do **ERA5-Land** (temperatura do ar a 2 m, ponto de orvalho e umidade relativa derivada por Magnus-Tetens), com conversão de `UTC` para `America/Fortaleza (UTC-3)`, cálculo de $R_s$ (Hargreaves-Samani), $R_n$ (FAO-56) e contagem mensal de dias secos (`UR < 30%`).
- **Precipitação (`2024–2025`):** séries mensais do **CHIRPS v3** alinhadas à grade de 30 m (`EPSG:31983`).
- **Relevo e Morfometria (`30 m`):** `NASDEM 30 m` e camadas derivadas em `EPSG:31983` (`horas_sol`, `twi`, `declividade`, `rugosidade`, `ipt`).
- **Litologia e Suscetibilidade (`0,25` a `0,90`):** classificação ordinal baseada em critérios físicos de permeabilidade e interação com água (depósitos inconsolidados e arenitos/conglomerados com maior suscetibilidade; rochas cristalinas/metamórficas coesas com menor suscetibilidade), com auditoria por litotipo.
- **Cobertura Vegetal Dinâmica (`2022–2023`):** **MapBiomas Brasil (Coleção 9)**, banda categórica original exportada via Google Earth Engine em `EPSG:31983` (`30 m`), considerando vegetação nativa as classes `3` (*Formação Florestal*) e `4` (*Formação Savânica*). A janela `2022–2023` corresponde aos anos disponíveis na Coleção 9 integrados ao modelo climático de `2024–2025`.

## Estrutura do IRRM

Os quatro subíndices são normalizados no intervalo `[0, 1]` (com inversão em $I_{\text{veg}}$, de modo que menor proporção de vegetação nativa implica maior exposição/risco) e combinados por soma ponderada:

$$\text{IRRM} = 0{,}30\,I_{\text{rad}} + 0{,}25\,I_{\text{hid}} + 0{,}25\,I_{\text{lit-geo}} + 0{,}20\,I_{\text{veg}}$$

- **$I_{\text{rad}}$:** média normalizada de $R_s$, $R_n$, dias secos (`UR < 30%`) e horas de sol.
- **$I_{\text{hid}}$:** média normalizada de precipitação CHIRPS, `TWI` e `declividade`.
- **$I_{\text{lit-geo}}$:** média normalizada de suscetibilidade litológica (`susc_lit`), `rugosidade` e `ipt`.
- **$I_{\text{veg}}$:** média temporal (`2022–2023`) da presença de vegetação nativa (classes `3` e `4`), invertida para `[0, 1]`.

## Regra de Extração e Preenchimento de Borda

1. **Extração direta (30 m):** os valores de $I_{\text{rad}}$, $I_{\text{hid}}$, $I_{\text{lit-geo}}$, $I_{\text{veg}}$ e $\text{IRRM}$ são extraídos diretamente nos pontos dos sítios arqueológicos (`EPSG:31983`).
2. **Busca local de 60 m:** para sítios com `NA` por borda/máscara em grade fina, realiza-se busca em raio de `60 m` camada por camada no `terra::extract()` (já que o `search_radius` opera uma camada por vez).
3. **Preenchimento de borda climática (4 pontos):** devido à resolução espacial mais grossa da grade climática de $I_{\text{rad}}$ (ERA5-Land), 4 sítios de borda (`COD 799`, `57`, `277` e `278`) permaneceram sem valor dentro de `60 m`. Esses pontos receberam o valor de vizinhança/pixel válido mais próximo de $I_{\text{rad}}$ (com fallback de raio ampliado quando necessário) e tiveram o $\text{IRRM}$ recalculado pela equação oficial dos pesos. Todos os casos são registrados na auditoria.

## Scripts do Fluxo de Trabalho

- `gee/exportar_mapbiomas_2022_2023.js`: exporta camadas categóricas do MapBiomas Coleção 9 (`2022` e `2023`) para a extensão exata do `NASDEM 30 m` em `EPSG:31983`.
- `scripts/01_processamento_clima_radiacao.R`: processa `.nc` do ERA5-Land (`2024–2025`), calcula $R_s$, $R_n$ e dias secos, e reprojeta para `EPSG:31983`.
- `scripts/02_litologia_suscetibilidade.R`: aplica a classificação física de permeabilidade litológica, gera o raster de suscetibilidade e exporta a auditoria de sítios por litotipo.
- `scripts/03_calculo_irrm.R`: alinha variáveis à grade de 30 m, calcula os 4 subíndices e o $\text{IRRM}$, aplica a extração com busca de `60 m` e preenchimento de borda, e exporta `.tif`, `.gpkg` e `.csv`.
- `scripts/04_auditoria_irrm.R`: verifica limites `[0, 1]`, ausência de `NA`s, unicidade de `COD_`, distância dos sítios de borda ao pixel válido mais próximo, distribuição de $I_{\text{veg}}$ e contribuição média de cada subíndice.
- `scripts/05_analise_sensibilidade.R`: avalia cenários determinísticos de pesos e 500 simulações de Monte Carlo ($\pm 25\%$), medindo correlação de Spearman, coincidência no Top 20/Top 50 e estabilidade do ranking por sítio.