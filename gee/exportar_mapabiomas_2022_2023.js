// ============================================================================
// PROJETO: IRRM - PARNA Serra da Capivara (área exata do NASDEM 30 m)
// EXPORTAÇÃO: MapBiomas Brasil - Banda categórica original (30 m)
// ============================================================================

// 1. Retângulo exato extraído de ext(project(rast("kmls/nasden30.tiff"), "EPSG:4326"))
var xmin = -42.84313084646007;
var ymin = -8.9833519116197031;
var xmax = -42.15979167400404;
var ymax = -8.4533188808669575;

var roi = ee.Geometry.Rectangle([xmin, ymin, xmax, ymax]);

// 2. Coleção MapBiomas (ajuste o ID ou os anos conforme o asset disponível na sua conta)
var colMapBiomas = ee.Image(
  'projects/mapbiomas-public/assets/brazil/lulc/collection9/mapbiomas_collection90_integration_v1'
);

function exportarAnoMapBiomas(ano) {
  var banda = 'classification_' + ano;
  var imgAno = colMapBiomas
    .select(banda)
    .clip(roi)
    .toInt16();

  Export.image.toDrive({
    image: imgAno,
    description: 'mapbioma_parna_nasdem_' + ano + '_30m_utm23s',
    folder: 'GEE_IRRM_PARNA',
    fileNamePrefix: 'mapbioma_' + ano + '_utm23s',
    region: roi,
    scale: 30,
    crs: 'EPSG:31983',
    maxPixels: 1e10
  });
}

// Ajuste para os anos disponíveis na coleção escolhida (ex.: 2022 e 2023 na Col. 9)
exportarAnoMapBiomas(2022);
exportarAnoMapBiomas(2023);

// Conferência visual do retângulo e da camada
Map.centerObject(roi, 10);
Map.addLayer(colMapBiomas.select('classification_2023').clip(roi), {
  min: 0,
  max: 62
}, 'MapBiomas 2023 (ROI exata NASDEM)');
Map.addLayer(roi, {color: 'red'}, 'Borda ROI NASDEM', false);