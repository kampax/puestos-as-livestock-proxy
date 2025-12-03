var LST = ee.Image("users/cnavarro/Puestos/LST_SR_SENTINEL_Median_2018-2022_Season1-12_InterAnnualMedian_EPSG32620_Pixel30"),
    NDVI = ee.Image("users/cnavarro/Puestos/NDVI_SR_SENTINEL_Median_2018-2022_Season1-12_InterAnnualMedian_EPSG32619_Pixel30"),
    NDWI = ee.Image("users/cnavarro/Puestos/NDWI_SR_SENTINEL_Median_2018-2022_Season1-12_InterAnnualMedian_EPSG32619_Pixel30"),
    Puna = ee.FeatureCollection("users/cnavarro/Puestos/StudyArea_edited"),
    Temperature = ee.Image("users/cnavarro/Puestos/WC_tmean_1km"),
    Vegas = ee.Image("users/cnavarro/Puestos/Densidad_vegas_1km"),
    NDSI_median = ee.Image("users/cnavarro/Puestos/NDSI_SR_SENTINEL_Median_2018-2022_Season1-12_InterAnnualMedian_EPSG32619_Pixel30"),
    NDSI_p95 = ee.Image("users/cnavarro/Puestos/NDSI_SR_SENTINEL_Percentile95__2018-2022_Season1-12_InterAnnualSMedian_EPSG32619_Pixel30"),
    pseudo = ee.FeatureCollection("users/CarlosNavarro/Puestos/pseudo_absence"),
    table = ee.FeatureCollection("users/CarlosNavarro/Puestos/pseudo_absence_completo"),
    DEM = ee.Image("users/cnavarro/Puestos/Topographic/DEM_SRTM"),
    Slope = ee.Image("users/cnavarro/Puestos/Topographic/Slope_SRTM_30m"),
    Cost_distance = ee.Image("users/cnavarro/Puestos/Antrophic/Cost_distance_Puna"),
    puestos = ee.FeatureCollection("users/cnavarro/Puestos/Maps_of_corrals_and_cattleRanches_in_the_ArgentinePuna_REVISADO_EPSG32719"),
    Precipitation = ee.Image("users/cnavarro/Puestos/Climatic/avgTerra_prec"),
    NBR = ee.Image("users/cnavarro/Puestos/LANDSAT/NBR_SR_LANDSAT_Median_2013-2023_Season1-12_InterAnnualMedian_EPSG32719_Pixel30");

    // Author: [Carlos Javier Navarro]
// Date: [03/12/2025]
// Description: This script extract the values for the layers asociated to puestos for Random Forest analysis

///////////////////////////////////////////////
////////////// 1. IMPORT DATA /////////////////
///////////////////////////////////////////////

// Filter to only include "corrales" and "puestos"
var ids = ee.List([1, 2, 3, 4]);
puestos = puestos.filter(ee.Filter.inList('category', ids));
print('Number of filtered points:', puestos.size());

// Import the study area
var region = ee.FeatureCollection("users/cnavarro/Puestos/StudyArea_edited"); 
Map.addLayer(region, {}, "Area of Interest (AOI)", false);

// Import environmental variables
var image = LST.rename('LST') // Land Surface Temperature
  .addBands(DEM.rename('DEM')) // Digital Elevation Model
  .addBands(Slope.rename('Slope')) // Slope
  .addBands(NDVI.rename('NDVI')) // Normalized Difference Vegetation Index
  .addBands(Precipitation.rename('Precipitation')) // Precipitation
  .addBands(Cost_distance.rename('Cost_distance')) // Cost distance metric
  .addBands(Vegas.rename('Vegas'));
  
///////////////////////////////////////////////
///////// 2. GENERATE PSEUDO-ABSENCES /////////
///////////////////////////////////////////////

var puestos_filt = puestos;
// Add the 'presence' column with value 1 to the "puestos" dataset
var fcConPresence = puestos_filt.map(function(feature) {
  return feature.set('presence', 1);
});
Map.addLayer(fcConPresence, {}, "Presence Points", false);

// Generate random points as pseudo-absence data
var numeroDePuntos = 15780; // Number of pseudo-absence points
var puntosAleatorios = ee.FeatureCollection.randomPoints({
  region: region,
  points: numeroDePuntos,
  seed: 1
});
Map.addLayer(puntosAleatorios, {color: 'red'}, "Pseudo-absence Points");

// Add the 'presence' column with value 0 to pseudo-absence points
var puntosAleatorios = puntosAleatorios.map(function(feature) {
  return feature.set('presence', 0);
});

// Merge presence and pseudo-absence points
var trainingData = puntosAleatorios.merge(fcConPresence).select(['presence']);
  
///////////////////////////////////////////////
/////// 5. SAMPLE IMAGE WITH TRAINING DATA ////
///////////////////////////////////////////////

// Sample covariate values at the locations of the training data
var training = image.sampleRegions({
  collection: trainingData,
  scale: 30
});
print('Training Data Size:', training.size());
print('Training Data:', training.limit(2));
///////////////////////////////////////////////
//// 8. EXPORT RESULTS ////////////////////////
///////////////////////////////////////////////

Export.table.toDrive({
  collection: training,
  description: 'Environmental_Variables',
  folder: 'EarthEngineExports',  
  fileNamePrefix: 'Environmental_Variables',
  fileFormat: 'CSV'
});
