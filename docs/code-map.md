# workflow_16s code map

Read-only inventory produced for the ampliconflow adoption.
Source: `workflow_16s/src/workflow_16s` at rev `de25d93` (2026-07-17).
Modules: 684. Source bytes: 7252424.

| module | bytes | defs | classes | first docstring line |
|---|---:|---:|---:|---|
| `__init__.py` | 1493 | 3 | 0 |  |
| `__main__.py` | 132 | 0 | 0 | Package entry point: delegates to CLI module.""" |
| `api/__init__.py` | 0 | 0 | 0 |  |
| `api/api_loader.py` | 13696 | 7 | 1 |  |
| `api/concurrency_control.py` | 2006 | 0 | 1 |  |
| `api/ena/__init__.py` | 860 | 0 | 0 | Compatibility layer for ENA imports. |
| `api/ena/cached_fetcher.py` | 2770 | 1 | 0 |  |
| `api/ena/ena_cache.py` | 6796 | 7 | 0 |  |
| `api/ena/fetcher.py` | 387 | 0 | 0 | Backward-compatible ENA fetcher module. |
| `api/environmental/__init__.py` | 0 | 0 | 0 |  |
| `api/environmental_data/__init__.py` | 4647 | 0 | 1 |  |
| `api/environmental_data/arkin/__init__.py` | 308 | 0 | 0 |  |
| `api/environmental_data/arkin/constants.py` | 1255 | 0 | 0 |  |
| `api/environmental_data/arkin/main.py` | 6490 | 0 | 2 | Minimal progress interface for long-running enrichment tasks.""" |
| `api/environmental_data/arkin/utils.py` | 4261 | 4 | 0 | Finds a column from alternatives and renames it to a target name.""" |
| `api/environmental_data/gee/__init__.py` | 10849 | 0 | 0 |  |
| `api/environmental_data/gee/auth.py` | 10852 | 4 | 0 |  |
| `api/environmental_data/gee/batch_query.py` | 8631 | 1 | 0 |  |
| `api/environmental_data/gee/cache.py` | 6411 | 0 | 1 |  |
| `api/environmental_data/gee/cache_spatial.py` | 12627 | 0 | 1 |  |
| `api/environmental_data/gee/climate_apis.py` | 11603 | 0 | 3 |  |
| `api/environmental_data/gee/constants.py` | 8611 | 0 | 0 |  |
| `api/environmental_data/gee/dataset_apis.py` | 49787 | 0 | 17 |  |
| `api/environmental_data/gee/datasets.py` | 5029 | 0 | 0 |  |
| `api/environmental_data/gee/enrichment.py` | 63203 | 8 | 0 |  |
| `api/environmental_data/gee/enrichment_dedup.py` | 23101 | 5 | 0 |  |
| `api/environmental_data/gee/landcover_apis.py` | 10264 | 0 | 4 |  |
| `api/environmental_data/gee/mega_image.py` | 69318 | 7 | 1 |  |
| `api/environmental_data/gee/productivity_misc_apis.py` | 10617 | 0 | 3 |  |
| `api/environmental_data/gee/satellite_embeddings.py` | 13998 | 0 | 1 |  |
| `api/environmental_data/gee/terrain_soil_apis.py` | 21655 | 0 | 4 |  |
| `api/environmental_data/gee/timeseries_analysis.py` | 19525 | 0 | 1 |  |
| `api/environmental_data/gee/utils.py` | 8568 | 4 | 0 |  |
| `api/environmental_data/gee/vegetation_apis.py` | 7366 | 0 | 4 |  |
| `api/environmental_data/gee/water_apis.py` | 8956 | 0 | 3 |  |
| `api/environmental_data/gee/wrapper.py` | 10153 | 0 | 1 |  |
| `api/environmental_data/google/__init__.py` | 3657 | 2 | 0 | Checks if a bounding box is global. |
| `api/environmental_data/google/arkin_env_agents.py` | 25145 | 7 | 4 | A custom JSON encoder that handles special data types.""" |
| `api/environmental_data/google/coordinate_deduplicator.py` | 344 | 0 | 0 | Compatibility bridge for coordinate deduplicator imports. |
| `api/environmental_data/nuclear_fuel_cycle/__init__.py` | 346 | 0 | 0 |  |
| `api/environmental_data/nuclear_fuel_cycle/constants.py` | 2316 | 0 | 0 |  |
| `api/environmental_data/nuclear_fuel_cycle/main.py` | 15364 | 0 | 1 |  |
| `api/environmental_data/nuclear_fuel_cycle/tools/__init__.py` | 640 | 0 | 0 |  |
| `api/environmental_data/nuclear_fuel_cycle/tools/_analogs.py` | 6875 | 0 | 1 |  |
| `api/environmental_data/nuclear_fuel_cycle/tools/_dnfsb.py` | 7958 | 1 | 1 |  |
| `api/environmental_data/nuclear_fuel_cycle/tools/_gem.py` | 3867 | 0 | 1 | A class that handles the GEM Global Nuclear Power Tracker database.""" |
| `api/environmental_data/nuclear_fuel_cycle/tools/_geocode.py` | 6025 | 0 | 1 |  |
| `api/environmental_data/nuclear_fuel_cycle/tools/_iaea.py` | 7742 | 0 | 1 | A class that handles the IAEA NFCIS NFCFDB.""" |
| `api/environmental_data/nuclear_fuel_cycle/tools/_jrc.py` | 4124 | 0 | 1 |  |
| `api/environmental_data/nuclear_fuel_cycle/tools/_mindat.py` | 15877 | 3 | 2 | Create a GeoDataFrame from a DataFrame with latitude/longitude coordinates. |
| `api/environmental_data/nuclear_fuel_cycle/tools/_nrc.py` | 2383 | 0 | 1 | Scrapes official US Nuclear Regulatory Commission (NRC) facility lists.""" |
| `api/environmental_data/nuclear_fuel_cycle/tools/_wikidata.py` | 2874 | 0 | 1 | Retrieves global nuclear facility data using SPARQL queries.""" |
| `api/environmental_data/nuclear_fuel_cycle/tools/_wna.py` | 1887 | 0 | 1 | Scrapes World Nuclear Association uranium mining data.""" |
| `api/environmental_data/nuclear_fuel_cycle/utils.py` | 3939 | 4 | 0 | Converts spherical (lat/lon) coordinates to 3D Cartesian coordinates.""" |
| `api/environmental_data/other/__init__.py` | 465 | 0 | 0 |  |
| `api/environmental_data/other/api_health_monitor.py` | 16166 | 0 | 2 |  |
| `api/environmental_data/other/constants.py` | 1836 | 0 | 0 |  |
| `api/environmental_data/other/geo_enrichment.py` | 13039 | 1 | 1 | Initialize SQLite table for weather caching.""" |
| `api/environmental_data/other/main.py` | 71056 | 0 | 1 |  |
| `api/environmental_data/other/monitoring_dashboard.py` | 12452 | 1 | 1 |  |
| `api/environmental_data/other/monitoring_dashboard_example.py` | 5384 | 4 | 1 |  |
| `api/environmental_data/other/tools/__init__.py` | 5102 | 0 | 0 |  |
| `api/environmental_data/other/tools/_alos_chili.py` | 18728 | 0 | 1 |  |
| `api/environmental_data/other/tools/_biosample_geolocation.py` | 7222 | 0 | 1 |  |
| `api/environmental_data/other/tools/_cams.py` | 3591 | 0 | 1 |  |
| `api/environmental_data/other/tools/_cmems.py` | 4420 | 0 | 1 |  |
| `api/environmental_data/other/tools/_cmibs_database.py` | 12562 | 1 | 1 |  |
| `api/environmental_data/other/tools/_cmmi_cmio.py` | 5678 | 0 | 1 |  |
| `api/environmental_data/other/tools/_cmmi_rock_geochemistry.py` | 29506 | 0 | 2 |  |
| `api/environmental_data/other/tools/_copernicus_cds.py` | 10121 | 0 | 1 |  |
| `api/environmental_data/other/tools/_csu_soil.py` | 13333 | 0 | 1 |  |
| `api/environmental_data/other/tools/_dynamic_world.py` | 20055 | 0 | 1 |  |
| `api/environmental_data/other/tools/_earth_mri.py` | 5386 | 0 | 1 |  |
| `api/environmental_data/other/tools/_earthchem.py` | 5366 | 0 | 1 |  |
| `api/environmental_data/other/tools/_emit_aerosol.py` | 3517 | 0 | 1 |  |
| `api/environmental_data/other/tools/_epa_npl.py` | 47248 | 0 | 1 |  |
| `api/environmental_data/other/tools/_epa_npl_database.py` | 8007 | 0 | 1 |  |
| `api/environmental_data/other/tools/_epa_tri.py` | 31523 | 0 | 2 | SQLite wrapper for EPA TRI data - enables prefetch access.""" |
| `api/environmental_data/other/tools/_epa_tri_parquet.py` | 9101 | 0 | 1 |  |
| `api/environmental_data/other/tools/_expanded_data_sources.py` | 25625 | 1 | 8 |  |
| `api/environmental_data/other/tools/_gbif.py` | 4040 | 0 | 1 |  |
| `api/environmental_data/other/tools/_gee_async_export.py` | 4976 | 3 | 1 | Sorts coordinates to improve GEE's internal tile-caching performance.""" |
| `api/environmental_data/other/tools/_gee_mega_image.py` | 28544 | 3 | 1 |  |
| `api/environmental_data/other/tools/_gee_monitoring.py` | 28990 | 7 | 4 |  |
| `api/environmental_data/other/tools/_geochemical_proxy.py` | 5748 | 0 | 1 |  |
| `api/environmental_data/other/tools/_georoc_rocks.py` | 24206 | 0 | 2 | SQLite wrapper for GEOROC rocks geochemistry data - enables prefetch access. |
| `api/environmental_data/other/tools/_georoc_rocks_parquet.py` | 9480 | 0 | 1 |  |
| `api/environmental_data/other/tools/_geos_cf.py` | 4617 | 0 | 1 |  |
| `api/environmental_data/other/tools/_gesamp_fe.py` | 10880 | 0 | 2 |  |
| `api/environmental_data/other/tools/_glim_lithology.py` | 16136 | 0 | 2 |  |
| `api/environmental_data/other/tools/_global_power_plants.py` | 16902 | 0 | 1 |  |
| `api/environmental_data/other/tools/_google_earth_engine.py` | 3634 | 0 | 0 |  |
| `api/environmental_data/other/tools/_google_satellite_embeddings.py` | 10482 | 0 | 1 |  |
| `api/environmental_data/other/tools/_gvp_volcanoes.py` | 5826 | 0 | 1 |  |
| `api/environmental_data/other/tools/_gvp_volcanoes_parquet.py` | 11415 | 0 | 1 |  |
| `api/environmental_data/other/tools/_hydrosheds.py` | 15802 | 0 | 1 |  |
| `api/environmental_data/other/tools/_hydrosheds_mine_scoring.py` | 22507 | 0 | 4 |  |
| `api/environmental_data/other/tools/_hydrosheds_parquet.py` | 21635 | 0 | 4 |  |
| `api/environmental_data/other/tools/_hydrowaste.py` | 22315 | 0 | 2 |  |
| `api/environmental_data/other/tools/_icmm_mines.py` | 4585 | 0 | 1 |  |
| `api/environmental_data/other/tools/_inaturalist.py` | 4392 | 0 | 1 |  |
| `api/environmental_data/other/tools/_isric_wise.py` | 13154 | 0 | 1 |  |
| `api/environmental_data/other/tools/_isric_wise_parquet.py` | 12160 | 0 | 1 |  |
| `api/environmental_data/other/tools/_lucas_topsoil.py` | 8378 | 0 | 1 |  |
| `api/environmental_data/other/tools/_macrostrat.py` | 2144 | 0 | 1 |  |
| `api/environmental_data/other/tools/_meteostat.py` | 10590 | 0 | 1 |  |
| `api/environmental_data/other/tools/_mgnify.py` | 3945 | 0 | 1 |  |
| `api/environmental_data/other/tools/_mining_infrastructure.py` | 5866 | 0 | 1 |  |
| `api/environmental_data/other/tools/_modis_npp.py` | 2875 | 0 | 1 |  |
| `api/environmental_data/other/tools/_nasa_earth_imagery.py` | 3830 | 0 | 1 |  |
| `api/environmental_data/other/tools/_nasa_earth_observatory.py` | 6073 | 0 | 1 |  |
| `api/environmental_data/other/tools/_nasa_eonet.py` | 4871 | 0 | 1 |  |
| `api/environmental_data/other/tools/_ngsa_geochem.py` | 3774 | 0 | 1 |  |
| `api/environmental_data/other/tools/_ngsa_geochem_parquet.py` | 15119 | 0 | 1 |  |
| `api/environmental_data/other/tools/_noaa.py` | 4560 | 0 | 1 |  |
| `api/environmental_data/other/tools/_noaa_cdo.py` | 3764 | 0 | 1 |  |
| `api/environmental_data/other/tools/_noaa_oisst.py` | 11877 | 0 | 1 |  |
| `api/environmental_data/other/tools/_noaa_oisst_raster.py` | 21850 | 0 | 1 |  |
| `api/environmental_data/other/tools/_nominatim.py` | 3538 | 0 | 1 |  |
| `api/environmental_data/other/tools/_nrel.py` | 6634 | 0 | 1 |  |
| `api/environmental_data/other/tools/_nure_database.py` | 12023 | 1 | 1 |  |
| `api/environmental_data/other/tools/_nure_database_parquet.py` | 12418 | 0 | 1 |  |
| `api/environmental_data/other/tools/_nws.py` | 5867 | 2 | 2 | Check if a location is within the NWS service area (US & Territories).""" |
| `api/environmental_data/other/tools/_openaq.py` | 5159 | 0 | 1 |  |
| `api/environmental_data/other/tools/_openmeteo.py` | 12280 | 0 | 3 |  |
| `api/environmental_data/other/tools/_opentopography.py` | 3458 | 0 | 1 |  |
| `api/environmental_data/other/tools/_overpass.py` | 4230 | 0 | 1 |  |
| `api/environmental_data/other/tools/_proxy_columns_and_documentation.py` | 44151 | 1 | 2 |  |
| `api/environmental_data/other/tools/_radnet.py` | 4964 | 0 | 1 |  |
| `api/environmental_data/other/tools/_soil_geology_consolidated.py` | 33659 | 1 | 15 |  |
| `api/environmental_data/other/tools/_soilgrids_python.py` | 9945 | 0 | 1 |  |
| `api/environmental_data/other/tools/_tectonic_plates.py` | 21804 | 0 | 1 |  |
| `api/environmental_data/other/tools/_tectonic_plates_parquet.py` | 11424 | 0 | 1 |  |
| `api/environmental_data/other/tools/_terraclimate.py` | 14106 | 0 | 1 |  |
| `api/environmental_data/other/tools/_timeseries_changedetection.py` | 16323 | 0 | 1 |  |
| `api/environmental_data/other/tools/_unep_gems_water.py` | 16117 | 0 | 2 |  |
| `api/environmental_data/other/tools/_usgs.py` | 10125 | 0 | 2 | Fetches recent earthquake data from the USGS real-time catalog.""" |
| `api/environmental_data/other/tools/_usgs_cmibs.py` | 278 | 0 | 0 | Backward-compatible USGS CMIBS module path. |
| `api/environmental_data/other/tools/_usgs_cmibs_impl.py` | 12955 | 0 | 2 | SQLite wrapper for CMIBS geology and best value data.""" |
| `api/environmental_data/other/tools/_usgs_geology.py` | 3251 | 0 | 1 |  |
| `api/environmental_data/other/tools/_usgs_mrds.py` | 11715 | 0 | 2 |  |
| `api/environmental_data/other/tools/_usgs_ngs.py` | 5783 | 0 | 1 |  |
| `api/environmental_data/other/tools/_usgs_nure.py` | 5663 | 0 | 1 |  |
| `api/environmental_data/other/tools/_usgs_nure_impl.py` | 10964 | 0 | 1 |  |
| `api/environmental_data/other/tools/_usgs_water.py` | 4288 | 0 | 1 |  |
| `api/environmental_data/other/tools/_usgs_wqp.py` | 21089 | 0 | 1 |  |
| `api/environmental_data/other/tools/_worldclim.py` | 4529 | 0 | 1 |  |
| `api/environmental_data/other/tools/_wosis.py` | 8561 | 0 | 1 |  |
| `api/environmental_data/other/tools/base.py` | 2816 | 0 | 1 |  |
| `api/environmental_data/other/tools/build_ngsa_parquet.py` | 3000 | 1 | 0 |  |
| `api/environmental_data/other/tools/cache.py` | 23077 | 3 | 2 | Thread-safe connection pool for SQLite database.""" |
| `api/environmental_data/other/tools/cleanup_env_data.py` | 9056 | 4 | 0 |  |
| `api/environmental_data/other/tools/constants.py` | 4129 | 1 | 0 |  |
| `api/environmental_data/other/tools/coordinate_sorting_utils.py` | 13313 | 5 | 0 |  |
| `api/environmental_data/other/tools/file_cleanup_utils.py` | 12399 | 2 | 1 |  |
| `api/environmental_data/other/tools/noaa_oisst.py` | 12829 | 0 | 2 |  |
| `api/environmental_data/other/tools/parquet_spatial.py` | 26144 | 2 | 1 |  |
| `api/environmental_data/other/type_defs.py` | 746 | 0 | 1 | Shared type aliases for environmental data collector orchestration.""" |
| `api/environmental_data/unused/gee-2.py` | 4289 | 1 | 0 | Fetches environmental data using Google Earth Engine for a DataFrame of points.""" |
| `api/environmental_data/unused/gee.py` | 29713 | 4 | 3 | A decorator to retry GEE and network operations with exponential backoff.""" |
| `api/environmental_data/unused/gee_dep_01.py` | 16965 | 9 | 0 | Checks the type of a GEE asset and processes it accordingly. |
| `api/environmental_data/unused/openaq.py` | 3905 | 0 | 2 | A base class for environmental API wrappers.""" |
| `api/environmental_data/unused/test_all.py` | 6671 | 2 | 0 |  |
| `api/environmental_data/unused/test_google.py` | 2405 | 0 | 1 | Set up a sample DataFrame for all tests.""" |
| `api/facility/__init__.py` | 0 | 0 | 0 |  |
| `api/facility/nuclear/__init__.py` | 0 | 0 | 0 |  |
| `api/facility/nuclear/_analogs.py` | 6949 | 0 | 1 |  |
| `api/facility/nuclear/_dnfsb.py` | 8160 | 1 | 1 |  |
| `api/facility/nuclear/_gem.py` | 4162 | 0 | 1 | A class that handles the GEM Global Nuclear Power Tracker database.""" |
| `api/facility/nuclear/_geocode.py` | 5194 | 0 | 1 |  |
| `api/facility/nuclear/_iaea.py` | 8078 | 0 | 1 | A class that handles the IAEA NFCIS NFCFDB.""" |
| `api/facility/nuclear/_jrc.py` | 4218 | 0 | 1 |  |
| `api/facility/nuclear/_mindat.py` | 14981 | 3 | 2 | Create a GeoDataFrame from a DataFrame with latitude/longitude coordinates. |
| `api/facility/nuclear/_nrc.py` | 2472 | 0 | 1 | Scrapes official US Nuclear Regulatory Commission (NRC) facility lists.""" |
| `api/facility/nuclear/_wikidata.py` | 2963 | 0 | 1 | Retrieves global nuclear facility data using SPARQL queries.""" |
| `api/facility/nuclear/_wna.py` | 1981 | 0 | 1 | Scrapes World Nuclear Association uranium mining data.""" |
| `api/facility/nuclear/nfc.py` | 48257 | 5 | 2 | Minimal progress interface used by the NFC pipeline.""" |
| `api/gee/__init__.py` | 0 | 0 | 0 |  |
| `api/gee/arkin_env_agents.py` | 23484 | 7 | 3 | A custom JSON encoder that handles special data types.""" |
| `api/gee/async_batch_exporter.py` | 21872 | 1 | 3 |  |
| `api/gee/coordinate_deduplicator.py` | 17451 | 0 | 1 |  |
| `api/gee/earth_engine_data_parser.py` | 5154 | 1 | 0 |  |
| `api/gee/gee_biome_mapper.py` | 3516 | 1 | 0 |  |
| `api/gee/gee_enrichment_optimized.py` | 33179 | 7 | 1 |  |
| `api/gee/gee_enrichment_pipeline.py` | 18219 | 9 | 0 |  |
| `api/gee/global_gee_datasets.py` | 18031 | 1 | 7 |  |
| `api/gee/isdasoil_geochemistry.py` | 10362 | 1 | 1 |  |
| `api/gee/mega_image_builder.py` | 28614 | 5 | 1 |  |
| `api/gee/mega_image_examples.py` | 10411 | 5 | 0 |  |
| `api/gee/parse_json.py` | 14423 | 4 | 0 | Parses a date string from common formats and returns 'YYYY-MM-DD'. |
| `api/geospatial/__init__.py` | 0 | 0 | 0 |  |
| `api/geospatial/client.py` | 2608 | 0 | 1 |  |
| `api/geospatial/universal_finder.py` | 8695 | 1 | 1 | Helper to generate node, way, and relation queries for a given OSM tag.""" |
| `api/llm/__init__.py` | 121 | 0 | 0 |  |
| `api/llm/huggingface.py` | 878 | 0 | 1 | Lightweight fallback MethodologyAnalyzer. |
| `api/metadata/__init__.py` | 0 | 0 | 0 |  |
| `api/metrics_collector.py` | 2865 | 0 | 1 |  |
| `api/nuclear_fuel_cycle/__init__.py` | 311 | 0 | 0 |  |
| `api/publication/__init__.py` | 0 | 0 | 0 |  |
| `api/publication/apis/__init__.py` | 953 | 0 | 0 |  |
| `api/publication/apis/arxiv.py` | 1722 | 0 | 1 |  |
| `api/publication/apis/base.py` | 7151 | 1 | 1 | Decorator for handling HTTP 429 Too Many Requests errors with exponential backoff.""" |
| `api/publication/apis/base_search.py` | 2117 | 0 | 1 |  |
| `api/publication/apis/bioarxiv.py` | 696 | 0 | 1 |  |
| `api/publication/apis/core.py` | 1392 | 0 | 1 |  |
| `api/publication/apis/crossref.py` | 2434 | 0 | 1 | Fetches publications from Crossref API with rate limiting.""" |
| `api/publication/apis/datacite.py` | 1533 | 0 | 1 |  |
| `api/publication/apis/dimensions.py` | 1431 | 0 | 1 |  |
| `api/publication/apis/doaj.py` | 2505 | 0 | 1 |  |
| `api/publication/apis/europe_pmc.py` | 5704 | 0 | 1 |  |
| `api/publication/apis/ieee_xplore.py` | 1534 | 0 | 1 |  |
| `api/publication/apis/lens.py` | 2207 | 0 | 1 |  |
| `api/publication/apis/mendeley.py` | 1584 | 0 | 1 |  |
| `api/publication/apis/ncbi.py` | 7291 | 0 | 1 |  |
| `api/publication/apis/plos.py` | 1477 | 0 | 1 |  |
| `api/publication/apis/semantic_scholar.py` | 1455 | 0 | 1 |  |
| `api/publication/apis/springer_nature.py` | 1488 | 0 | 1 |  |
| `api/publication/apis/unpaywall.py` | 2229 | 0 | 1 |  |
| `api/publication/apis/zenodo.py` | 2867 | 0 | 1 | Scans Zenodo file manifests for mapping files or metadata.""" |
| `api/publication/cache.py` | 4333 | 2 | 0 |  |
| `api/publication/extractors/__init__.py` | 0 | 0 | 0 |  |
| `api/publication/extractors/llm_analyzer.py` | 6559 | 0 | 1 |  |
| `api/publication/extractors/pdf_parser.py` | 3289 | 2 | 0 |  |
| `api/publication/extractors/text_cleaner.py` | 15855 | 10 | 0 | Extracts the main article text from a given URL safely within a thread.""" |
| `api/publication/fetcher.py` | 32895 | 0 | 1 | Finds and analyzes publications, plumbed for dashboard safety.""" |
| `api/qiime/__init__.py` | 102 | 0 | 0 | Compatibility exports for QIIME pipeline helpers.""" |
| `api/qiime/execute.py` | 624 | 0 | 0 | Compatibility module exposing QIIME execution helpers. |
| `api/sequence/__init__.py` | 0 | 0 | 0 |  |
| `api/sequence/ena/__init__.py` | 2918 | 0 | 0 |  |
| `api/sequence/ena/backfill.py` | 36991 | 4 | 0 |  |
| `api/sequence/ena/cache.py` | 18295 | 0 | 3 |  |
| `api/sequence/ena/cache_batched.py` | 4591 | 0 | 2 | Backward-compatible batched SQLite write queue. |
| `api/sequence/ena/constants.py` | 868 | 0 | 0 |  |
| `api/sequence/ena/coordinate_extractor.py` | 12622 | 0 | 3 |  |
| `api/sequence/ena/coordinate_fallback.py` | 18449 | 6 | 0 |  |
| `api/sequence/ena/ena_enrichment_pipeline.py` | 23136 | 2 | 2 |  |
| `api/sequence/ena/example_usage.py` | 13815 | 2 | 0 |  |
| `api/sequence/ena/fetcher.py` | 22114 | 0 | 1 | ENA data fetcher.""" |
| `api/sequence/ena/finder.py` | 13648 | 3 | 0 | Calculate the great circle distance between two points in kilometers.""" |
| `api/sequence/ena/hierarchical_fetcher.py` | 8343 | 0 | 3 |  |
| `api/sequence/ena/metadata.py` | 20253 | 3 | 2 |  |
| `api/sequence/ena/metadata_enrichment.py` | 15281 | 3 | 2 |  |
| `api/sequence/ena/metadata_fetcher.py` | 35663 | 0 | 9 |  |
| `api/sequence/ena/pooled_samples.py` | 6855 | 0 | 1 | Create internal lookup dictionary from metadata.""" |
| `api/sequence/ena/quality_metrics.py` | 11555 | 0 | 5 |  |
| `api/sequence/ena/sample_parser.py` | 35184 | 2 | 5 |  |
| `api/sequence/ena/sequences.py` | 13015 | 0 | 2 | Create requests session with retry logic.""" |
| `api/sequence/ena/utils.py` | 16658 | 7 | 0 | Optimized DataFrame creation using vectorized operations.""" |
| `api/sequence/qiime/__init__.py` | 0 | 0 | 0 |  |
| `api/sequence/qiime/_seq_to_features_workflow_a.py` | 21827 | 2 | 1 |  |
| `api/sequence/qiime/api.py` | 18407 | 10 | 0 |  |
| `api/sequence/qiime/execute.py` | 248 | 0 | 0 |  |
| `api/sequence/qiime/execute_phylogenetic_metaanalysis.py` | 3926 | 2 | 0 | Finds the full path to a Conda environment by searching for a substring.""" |
| `api/sequence/qiime/execute_seqs_to_features.py` | 16629 | 2 | 0 |  |
| `api/sequence/qiime/phylogenetic_metaanalysis.py` | 10649 | 3 | 0 |  |
| `api/sequence/qiime/run.py` | 4773 | 2 | 0 | Finds the full path to a Conda environment by searching for a substring.""" |
| `api/sequence/qiime/seqs_to_features.py` | 49776 | 0 | 1 |  |
| `api/sequence/qiime/workflow.py` | 23404 | 1 | 1 |  |
| `api/session_manager.py` | 2498 | 0 | 1 |  |
| `api/task_registry.py` | 3078 | 0 | 1 |  |
| `api/usgs/__init__.py` | 0 | 0 | 0 |  |
| `cli/__init__.py` | 133 | 0 | 0 | CLI entry point for workflow_16s.""" |
| `cli/__main__.py` | 3138 | 2 | 0 | CLI entry point: python -m workflow_16s [command] [options]""" |
| `cli/commands/__init__.py` | 0 | 0 | 0 |  |
| `cli/commands/build_table.py` | 35530 | 13 | 0 | build-table: OTU/ASV table builder with multi-method support and provenance tracking. |
| `cli/commands/dataset_add.py` | 2733 | 1 | 0 | dataset-add: register discovered/processed runs into a project's dataset registry.""" |
| `cli/commands/discover.py` | 8797 | 9 | 0 | Discover and verify runs from ENA, annotated with sample coordinates.""" |
| `cli/commands/downstream_pipeline.py` | 9409 | 7 | 0 | downstream: feature table → diversity → report. |
| `cli/commands/enrich.py` | 4520 | 2 | 0 | enrich: enrich discovered runs with geospatial metadata from ENA.""" |
| `cli/commands/fetch.py` | 12867 | 6 | 0 |  |
| `cli/commands/full_pipeline.py` | 4410 | 2 | 0 | full-pipeline: complete 16S pipeline on one or more samples (parallel).""" |
| `cli/commands/infer_region.py` | 1142 | 1 | 0 | infer-region CLI command.""" |
| `cli/commands/partition_by_method.py` | 8599 | 3 | 0 | Partition runs by experimental method using ENA metadata fields. |
| `cli/commands/pipeline.py` | 51942 | 7 | 0 | upstream-pipeline: comprehensive upstream pipeline for 16S datasets. |
| `cli/commands/primer_detect.py` | 7637 | 4 | 0 |  |
| `cli/commands/process.py` | 10432 | 3 | 0 | process: run the complete 16S pipeline on local data (multi-sample, parallel).""" |
| `cli/commands/publication_enrichment.py` | 25845 | 15 | 0 | Publication enrichment: adds experimental method metadata to pipeline handoff. |
| `cli/commands/sieve.py` | 4769 | 3 | 0 | Sieve command: validate datasets against ENA without heavy computation.""" |
| `cli/commands/upstream.py` | 1240 | 1 | 0 | upstream-pipeline: run the full original Upstream class.""" |
| `cli/commands/upstream_class.py` | 1350 | 1 | 0 | upstream-class: wire the original Upstream class into the Click CLI.""" |
| `cli/config.py` | 3191 | 1 | 5 | Configuration with Pydantic validation + .env support.""" |
| `cli/dashboard.py` | 3367 | 1 | 1 | Decoupled terminal dashboard using rich.""" |
| `cli/region_handoff.py` | 7015 | 8 | 1 |  |
| `config/__init__.py` | 233 | 0 | 0 |  |
| `config/config_schema.py` | 72951 | 2 | 98 | Controls upstream pipeline concurrency for metadata and heavy processing stages.""" |
| `config/gee_config_schema.py` | 15191 | 0 | 4 |  |
| `config/module_schema.py` | 6080 | 1 | 4 |  |
| `config.py` | 1401 | 2 | 0 |  |
| `config_server.py` | 73868 | 17 | 0 | Recursively purges NaN/Infinity values and protects against Numpy Array crashes.""" |
| `constants.py` | 13240 | 0 | 0 |  |
| `core/auto_tune.py` | 9340 | 2 | 1 |  |
| `core/biom_utils.py` | 4237 | 5 | 0 | Load a BIOM table from file.""" |
| `core/constants.py` | 11480 | 0 | 0 |  |
| `core/dir_utils.py` | 5003 | 0 | 5 |  |
| `core/faprotax.py` | 17464 | 0 | 4 |  |
| `core/io/anndata.py` | 5886 | 3 | 0 |  |
| `core/progress.py` | 5139 | 2 | 4 | Renders completed count/total (e.g., '3/10') with bold styling""" |
| `core/taxonomy.py` | 10506 | 0 | 4 | Base exception for FaprotaxDB errors.""" |
| `core/validation.py` | 9617 | 2 | 1 |  |
| `custom_tmp_config.py` | 424 | 0 | 0 |  |
| `dashboard/__init__.py` | 115 | 0 | 0 |  |
| `dashboard/__main__.py` | 117 | 0 | 0 |  |
| `dashboard/config_server.py` | 74993 | 18 | 0 |  |
| `dashboard/data_viewer.py` | 5855 | 0 | 1 | Reads the provenance.db to generate X/Y/Z error and Node stats.""" |
| `dashboard/monitor.py` | 4679 | 0 | 1 |  |
| `dashboard/server.py` | 3281 | 9 | 0 |  |
| `data/external/test.py` | 1537 | 0 | 0 |  |
| `defaults.py` | 0 | 0 | 0 |  |
| `downstream/__init__.py` | 4854 | 1 | 0 |  |
| `downstream/asv_mag_mapping/__init__.py` | 935 | 0 | 0 |  |
| `downstream/asv_mag_mapping/assignment_engine.py` | 7678 | 1 | 1 | ASV-to-MAG Assignment Engine |
| `downstream/asv_mag_mapping/gtdb_client.py` | 4464 | 0 | 1 | GTDB 16S rRNA Sequence Retrieval Client |
| `downstream/asv_mag_mapping/vsearch_wrapper.py` | 7213 | 1 | 1 | VSEARCH Wrapper for ASV-to-MAG Alignment |
| `downstream/dashboard_enhanced.py` | 11993 | 1 | 1 |  |
| `downstream/diversity/__init__.py` | 2062 | 0 | 0 |  |
| `downstream/diversity/alpha/__init__.py` | 416 | 0 | 0 |  |
| `downstream/diversity/alpha/alpha.py` | 15121 | 3 | 0 |  |
| `downstream/diversity/alpha/rarefaction.py` | 11033 | 3 | 0 |  |
| `downstream/diversity/alpha.py` | 15123 | 3 | 0 |  |
| `downstream/diversity/beta/__init__.py` | 523 | 0 | 0 |  |
| `downstream/diversity/beta/dispersion.py` | 6431 | 2 | 0 |  |
| `downstream/diversity/beta/distance_matrix.py` | 4213 | 1 | 0 |  |
| `downstream/diversity/beta/ordination.py` | 18873 | 3 | 0 |  |
| `downstream/diversity/beta/plotting.py` | 7614 | 1 | 0 |  |
| `downstream/diversity/beta/statistical_tests.py` | 16668 | 4 | 0 |  |
| `downstream/diversity/clustering.py` | 8318 | 3 | 0 | Helper to perform CLR transform locally without relying on external utils.""" |
| `downstream/diversity/geospatial.py` | 1764 | 1 | 0 | Calculates community dissimilarity vs physical distance (km).""" |
| `downstream/diversity/network.py` | 2993 | 1 | 0 | Performs co-occurrence network analysis using Spearman correlation.""" |
| `downstream/diversity/phylogenetic.py` | 22746 | 9 | 0 |  |
| `downstream/diversity/rarefaction.py` | 10472 | 5 | 0 |  |
| `downstream/diversity/statistics.py` | 5970 | 2 | 0 |  |
| `downstream/diversity/variance.py` | 1505 | 1 | 0 | Quantifies variance attributed to Batch vs Biology.""" |
| `downstream/ecological_insights_integration.py` | 11880 | 2 | 0 |  |
| `downstream/ecotype_stratification/__init__.py` | 1399 | 0 | 0 |  |
| `downstream/ecotype_stratification/ecotype_detection.py` | 30769 | 5 | 3 |  |
| `downstream/ecotype_stratification/niche_analysis.py` | 13883 | 2 | 3 |  |
| `downstream/ecotype_stratification/stratification_report.py` | 16197 | 6 | 0 |  |
| `downstream/ecotype_stratification/trait_clustering.py` | 10091 | 6 | 0 |  |
| `downstream/functional/__init__.py` | 234 | 0 | 0 |  |
| `downstream/functional/faprotax.py` | 2279 | 1 | 0 |  |
| `downstream/functional/orchestrator.py` | 9144 | 1 | 2 |  |
| `downstream/functional/picrust2.py` | 12267 | 3 | 0 |  |
| `downstream/functional_annotation.py` | 9879 | 4 | 0 |  |
| `downstream/functional_biogeography/USAGE_EXAMPLES.py` | 7692 | 3 | 0 |  |
| `downstream/functional_biogeography/__init__.py` | 3184 | 0 | 0 |  |
| `downstream/functional_biogeography/conservation_analysis.py` | 13446 | 2 | 1 |  |
| `downstream/functional_biogeography/earth_engine_geology.py` | 21114 | 1 | 3 |  |
| `downstream/functional_biogeography/earth_engine_integration.py` | 17427 | 1 | 4 |  |
| `downstream/functional_biogeography/element_proxy.py` | 15488 | 0 | 3 |  |
| `downstream/functional_biogeography/functional_trait_mapping.py` | 26264 | 3 | 2 |  |
| `downstream/functional_biogeography/geologic_data.py` | 12993 | 1 | 3 |  |
| `downstream/functional_biogeography/jgi_database.py` | 14091 | 1 | 2 |  |
| `downstream/functional_biogeography/metal_selection_pressure.py` | 24339 | 0 | 2 |  |
| `downstream/functional_biogeography/phylogenetic_signal.py` | 11923 | 3 | 2 |  |
| `downstream/functional_biogeography/visualization.py` | 20413 | 0 | 5 |  |
| `downstream/functional_profiling/__init__.py` | 1070 | 0 | 0 |  |
| `downstream/functional_profiling/dram_parser.py` | 9390 | 1 | 3 | DRAM Output Parser |
| `downstream/functional_profiling/ko_matrix.py` | 8497 | 4 | 0 | KO Matrix Construction & CLR Transformation |
| `downstream/gradient_analysis.py` | 10863 | 4 | 0 |  |
| `downstream/longitudinal/__init__.py` | 755 | 0 | 0 |  |
| `downstream/longitudinal/analysis.py` | 5738 | 3 | 0 | Run ZIBR (Zero-Inflated Beta Regression) via R.""" |
| `downstream/longitudinal/temporal.py` | 3872 | 3 | 0 | Assess if dataset supports longitudinal analysis.""" |
| `downstream/longitudinal/visualization.py` | 1724 | 1 | 0 | Plot spaghetti plot of trajectories for a specific feature.""" |
| `downstream/longitudinal/workflow.py` | 2357 | 1 | 0 |  |
| `downstream/longitudinal.py` | 24168 | 8 | 0 |  |
| `downstream/machine_learning/Project_Discovery_Dashboard.py` | 8810 | 0 | 1 |  |
| `downstream/machine_learning/__init__.py` | 3576 | 0 | 0 |  |
| `downstream/machine_learning/batch_control/__init__.py` | 951 | 0 | 0 |  |
| `downstream/machine_learning/batch_control/batch_control.py` | 12083 | 8 | 0 | Clean parameters to prevent 'n_estimators' vs 'iterations' conflicts.""" |
| `downstream/machine_learning/batch_control/confounding.py` | 6683 | 1 | 0 |  |
| `downstream/machine_learning/batch_control/covariates.py` | 6622 | 2 | 0 |  |
| `downstream/machine_learning/config_generator.py` | 3216 | 0 | 1 |  |
| `downstream/machine_learning/constants.py` | 1619 | 0 | 0 |  |
| `downstream/machine_learning/ecotype_features.py` | 9123 | 1 | 1 |  |
| `downstream/machine_learning/feature_selection/__init__.py` | 543 | 0 | 0 |  |
| `downstream/machine_learning/feature_selection/core.py` | 52829 | 8 | 0 | Train a single model with fixed parameters when Optuna has no successful trials.""" |
| `downstream/machine_learning/feature_selection/methods.py` | 8669 | 3 | 0 |  |
| `downstream/machine_learning/feature_selection/reporting.py` | 7011 | 6 | 0 |  |
| `downstream/machine_learning/feature_selection/validation.py` | 24161 | 5 | 1 |  |
| `downstream/machine_learning/main.py` | 1208 | 0 | 0 |  |
| `downstream/machine_learning/meta_analysis.py` | 8153 | 3 | 0 |  |
| `downstream/machine_learning/ml_strategy_config.py` | 18417 | 5 | 5 |  |
| `downstream/machine_learning/ml_strategy_integration.py` | 14342 | 1 | 1 |  |
| `downstream/machine_learning/ml_strategy_orchestrator.py` | 15927 | 0 | 1 |  |
| `downstream/machine_learning/ml_strategy_validation.py` | 12401 | 0 | 2 |  |
| `downstream/machine_learning/modular_preprocessing.py` | 15881 | 7 | 0 | Modular ML preprocessing functions for feature composition and batch correction. |
| `downstream/machine_learning/nuclear_fuel_cycle/__init__.py` | 489 | 0 | 0 |  |
| `downstream/machine_learning/nuclear_fuel_cycle/facility_taxa_reporter.py` | 10674 | 1 | 1 |  |
| `downstream/machine_learning/optuna/realtime_monitor.py` | 14100 | 1 | 2 |  |
| `downstream/machine_learning/run_soil_models.py` | 2539 | 1 | 0 |  |
| `downstream/machine_learning/strategy_registry.py` | 12078 | 5 | 1 | Strategy Registry: Metadata and documentation for ML feature selection strategies. |
| `downstream/machine_learning/utils.py` | 13864 | 7 | 0 |  |
| `downstream/machine_learning/validation/__init__.py` | 1136 | 0 | 0 |  |
| `downstream/machine_learning/validation/check_study_eligibility.py` | 6698 | 1 | 1 |  |
| `downstream/machine_learning/validation/overfitting_prevention.py` | 5574 | 4 | 0 |  |
| `downstream/machine_learning/validation/quality_audit.py` | 3980 | 1 | 1 |  |
| `downstream/machine_learning/validation/utils.py` | 6393 | 3 | 0 |  |
| `downstream/machine_learning/validation/validation.py` | 6720 | 2 | 0 |  |
| `downstream/machine_learning/visualization/__init__.py` | 1332 | 0 | 0 |  |
| `downstream/machine_learning/visualization/base_style.py` | 910 | 1 | 0 |  |
| `downstream/machine_learning/visualization/batch_dependency.py` | 3970 | 2 | 0 | Calculates Eta-squared (proportion of variance explained by batch).""" |
| `downstream/machine_learning/visualization/evaluation_plots.py` | 6521 | 5 | 0 | Create an interactive confusion matrix plot using Plotly.""" |
| `downstream/machine_learning/visualization/features.py` | 6615 | 4 | 0 |  |
| `downstream/machine_learning/visualization/interpretability_integration.py` | 8376 | 2 | 0 |  |
| `downstream/machine_learning/visualization/interpretable_plots.py` | 19091 | 1 | 1 |  |
| `downstream/machine_learning/visualization/shap_plots.py` | 33998 | 8 | 0 |  |
| `downstream/machine_learning/visualization/taxa_labels.py` | 2409 | 3 | 0 | Extracts ASV ID from feature name (e.g., 'ASV_2996' from full name).""" |
| `downstream/machine_learning/visualization/validation_plots.py` | 10966 | 4 | 0 |  |
| `downstream/machine_learning/visualization/visualization.py` | 7904 | 2 | 0 |  |
| `downstream/machine_learning/workflows/__init__.py` | 520 | 0 | 0 |  |
| `downstream/machine_learning/workflows/feature_selection.py` | 61170 | 10 | 0 |  |
| `downstream/machine_learning/workflows/soil_prediction.py` | 3939 | 1 | 0 |  |
| `downstream/machine_learning/workflows/standard_ml.py` | 5640 | 1 | 0 |  |
| `downstream/microgeography.py` | 11694 | 6 | 0 |  |
| `downstream/networks/__init__.py` | 534 | 0 | 0 |  |
| `downstream/networks/inference.py` | 10868 | 6 | 0 | Run SPIEC-EASI network inference via R.""" |
| `downstream/networks/visualization.py` | 2249 | 1 | 0 | Create interactive network visualization using Plotly.""" |
| `downstream/networks/workflow.py` | 2264 | 1 | 0 |  |
| `downstream/orchestrator.py` | 10101 | 0 | 1 |  |
| `downstream/pagels_lambda.py` | 17841 | 1 | 2 |  |
| `downstream/phylogenetic_signal.py` | 7979 | 3 | 0 |  |
| `downstream/preprocessing.py` | 176 | 0 | 0 | Backward-compatible preprocessing exports for downstream workflows.""" |
| `downstream/qc/__init__.py` | 464 | 0 | 0 |  |
| `downstream/qc/decontamination.py` | 22033 | 9 | 0 |  |
| `downstream/qc/metadata_profiler.py` | 49202 | 14 | 0 |  |
| `downstream/statistical_analysis/__init__.py` | 854 | 0 | 0 | Statistical Analysis Module |
| `downstream/statistical_analysis/differential_abundance.py` | 12452 | 0 | 4 | ANCOM-BC Analysis Wrapper |
| `downstream/statistical_analysis/variance_partitioning.py` | 7716 | 1 | 2 | Variance Partitioning Analysis |
| `downstream/stats/__init__.py` | 3707 | 0 | 0 |  |
| `downstream/stats/batch/__init__.py` | 915 | 0 | 0 |  |
| `downstream/stats/batch/correction.py` | 6359 | 4 | 0 |  |
| `downstream/stats/batch/diagnostics.py` | 5742 | 2 | 0 |  |
| `downstream/stats/batch/visualization.py` | 6648 | 4 | 0 |  |
| `downstream/stats/batch/workflow.py` | 3008 | 1 | 0 |  |
| `downstream/stats/batch_correction.py` | 11283 | 5 | 0 |  |
| `downstream/stats/batch_effects.py` | 25995 | 8 | 0 |  |
| `downstream/stats/differential_abundance.py` | 15280 | 10 | 0 |  |
| `downstream/stats/effect_sizes.py` | 8630 | 11 | 0 |  |
| `downstream/stats/enhanced_stats.py` | 27896 | 6 | 0 |  |
| `downstream/stats/more_stats.py` | 22263 | 10 | 0 |  |
| `downstream/stats/multiple_testing.py` | 13081 | 6 | 0 |  |
| `downstream/stats/permutation_tests.py` | 27143 | 7 | 0 |  |
| `downstream/stats/power_analysis.py` | 26621 | 8 | 0 |  |
| `downstream/stats/top_features.py` | 10190 | 4 | 0 |  |
| `downstream/steps/__init__.py` | 1498 | 0 | 0 | Steps module for orchestrating the downstream analysis workflow. |
| `downstream/steps/analysis.py` | 46040 | 22 | 0 |  |
| `downstream/steps/backfill.py` | 25813 | 8 | 0 | Orchestrates multi-API backfill using a nested event loop.""" |
| `downstream/steps/enrichment_proxy_columns.py` | 11609 | 2 | 0 |  |
| `downstream/steps/ingestion.py` | 15535 | 5 | 0 |  |
| `downstream/steps/integration_orchestration.py` | 27441 | 4 | 1 |  |
| `downstream/steps/phylogenetic_signal_step.py` | 10299 | 2 | 0 |  |
| `downstream/steps/preprocessing.py` | 3337 | 1 | 0 | """ |
| `downstream/steps/qc.py` | 9684 | 2 | 0 |  |
| `downstream/steps/synthesis.py` | 11952 | 4 | 0 |  |
| `downstream/temporal_dynamics.py` | 12511 | 6 | 0 |  |
| `downstream/test.py` | 15319 | 3 | 1 |  |
| `downstream/utils/__init__.py` | 1817 | 0 | 0 |  |
| `downstream/utils/adata_biology.py` | 8468 | 6 | 0 |  |
| `downstream/utils/adata_utils_dep.py` | 38788 | 20 | 1 |  |
| `downstream/utils/helpers.py` | 29150 | 0 | 1 |  |
| `downstream/utils/metadata.py` | 7405 | 5 | 0 | Utility functions for metadata processing and standardization.""" |
| `downstream/utils/performance_optimizer.py` | 12102 | 4 | 1 |  |
| `downstream/utils/reporting.py` | 4361 | 2 | 0 |  |
| `downstream/utils/tree_handler.py` | 20695 | 3 | 6 |  |
| `downstream/validation/__init__.py` | 731 | 0 | 0 | Validation Module |
| `downstream/validation/measured_metals.py` | 8628 | 0 | 2 | Measured Metal Validation |
| `downstream/validation/metatranscriptome_mapping.py` | 8424 | 1 | 2 | Metatranscriptome Validation |
| `downstream/visualization/INTEGRATION_INSTRUCTIONS.py` | 17877 | 3 | 1 | Phase 8: Visualization Suite - Integration Implementation |
| `downstream/visualization/__init__.py` | 2373 | 1 | 0 | Visualization exports for downstream reporting and plots.""" |
| `downstream/visualization/dashboards.py` | 24294 | 14 | 0 |  |
| `downstream/visualization/feature_plots.py` | 17080 | 6 | 0 | Feature relationship and importance visualizations. |
| `downstream/visualization/figure_handler.py` | 14515 | 1 | 1 |  |
| `downstream/visualization/integration_guide.py` | 20132 | 1 | 1 | Integration guide for comprehensive visualization suite. |
| `downstream/visualization/ml_metrics.py` | 15137 | 7 | 0 | ML-specific visualizations for optimization, metrics, and feature relationships. |
| `downstream/visualization/orchestrator.py` | 13446 | 0 | 1 |  |
| `downstream/visualization/plotting.py` | 46131 | 8 | 1 |  |
| `downstream/visualization/qc.py` | 1014 | 1 | 0 | Calculates and plots basic QC metrics.""" |
| `downstream/visualization/quality_control_suite.py` | 19695 | 4 | 0 |  |
| `downstream/visualization/result_export.py` | 15965 | 5 | 0 |  |
| `downstream/visualization/sample_maps.py` | 13143 | 5 | 0 | Sample map visualizations for geographic and metadata context. |
| `downstream/visualization/sample_metadata.py` | 15226 | 4 | 0 |  |
| `downstream/visualization/volcano_plots.py` | 11899 | 3 | 0 |  |
| `downstream/workflow.py` | 21686 | 0 | 2 | A persistent dashboard pane for system metrics using Rich.""" |
| `downstream/workflow_testing.py` | 11450 | 0 | 1 |  |
| `early_testing/adams_document_url_fetcher.py` | 25131 | 2 | 2 | Cleans common OCR errors in scientific notation for reliable conversion to float/int.""" |
| `early_testing/extract_info_from_publications.py` | 40625 | 29 | 0 | Adds missing spaces often lost during PDF parsing using common heuristics.""" |
| `early_testing/extract_tables_from_pdf.py` | 14162 | 3 | 0 | Cleans common OCR errors in scientific notation for reliable conversion to float/int.""" |
| `early_testing/find_ena_samples.py` | 12024 | 2 | 0 |  |
| `early_testing/metadata_analysis.py` | 28003 | 9 | 0 |  |
| `early_testing/parse_env_data_output.py` | 8534 | 3 | 0 |  |
| `early_testing/pdf_parser.py` | 14756 | 1 | 2 |  |
| `enrich/__init__.py` | 211 | 0 | 0 | Enrichment pipeline for adding environmental context to coordinates. |
| `enrich/cli.py` | 5120 | 3 | 0 | CLI entry point for the enrichment pipeline. |
| `enrich/local_enrich.py` | 2526 | 2 | 0 | Local DB enrichment: query SQLite/Parquet by coord proximity.""" |
| `enrich/sources/__init__.py` | 2270 | 4 | 0 | API enrichment sources registry. |
| `enrich/sources/epa_tri.py` | 10875 | 6 | 0 | EPA Toxics Release Inventory (TRI) — pollution facilities near lat/lon. |
| `enrich/sources/openmeteo.py` | 3164 | 1 | 0 | Open-Meteo Climate API — weather data at lat/lon. |
| `enrich/sources/openmeteo_health.py` | 3537 | 2 | 0 | Open-Meteo Air Quality API — pollution data at lat/lon. |
| `enrich/sources/soilgrids.py` | 4545 | 2 | 0 | ISRIC SoilGrids — global soil property estimates at lat/lon. |
| `enrich/sources/usgs_mrds.py` | 8204 | 5 | 0 | USGS Mineral Resources Data System (MRDS) — mineral deposits near lat/lon. |
| `export_gee_enrichment.py` | 5939 | 3 | 0 |  |
| `infer/generate_dataset_report.py` | 24807 | 5 | 0 |  |
| `infer/infer_region.py` | 29764 | 14 | 1 |  |
| `logger.py` | 5870 | 3 | 0 |  |
| `metadata/__init__.py` | 337 | 0 | 0 | Metadata processing and enrichment utilities.""" |
| `metadata/constants.py` | 6239 | 0 | 0 |  |
| `metadata/enrichment.py` | 18592 | 0 | 1 |  |
| `metadata/file_workflow.py` | 15208 | 13 | 0 | File-based metadata enrichment workflow. |
| `metadata/manager.py` | 34791 | 0 | 1 | A unified class to handle the cleaning, processing, and enrichment of metadata. |
| `modules/__init__.py` | 0 | 0 | 0 |  |
| `modules/diversity/__init__.py` | 2062 | 0 | 0 |  |
| `modules/diversity/alpha/__init__.py` | 416 | 0 | 0 |  |
| `modules/diversity/alpha/alpha.py` | 15121 | 3 | 0 |  |
| `modules/diversity/alpha/rarefaction.py` | 11033 | 3 | 0 |  |
| `modules/diversity/alpha.py` | 15123 | 3 | 0 |  |
| `modules/diversity/beta/__init__.py` | 523 | 0 | 0 |  |
| `modules/diversity/beta/dispersion.py` | 6431 | 2 | 0 |  |
| `modules/diversity/beta/distance_matrix.py` | 3848 | 1 | 0 |  |
| `modules/diversity/beta/ordination.py` | 15159 | 3 | 0 |  |
| `modules/diversity/beta/plotting.py` | 7614 | 1 | 0 |  |
| `modules/diversity/beta/statistical_tests.py` | 5457 | 2 | 0 |  |
| `modules/diversity/clustering.py` | 8318 | 3 | 0 | Helper to perform CLR transform locally without relying on external utils.""" |
| `modules/diversity/geospatial.py` | 1764 | 1 | 0 | Calculates community dissimilarity vs physical distance (km).""" |
| `modules/diversity/network.py` | 2993 | 1 | 0 | Performs co-occurrence network analysis using Spearman correlation.""" |
| `modules/diversity/phylogenetic.py` | 22746 | 9 | 0 |  |
| `modules/diversity/rarefaction.py` | 10472 | 5 | 0 |  |
| `modules/diversity/statistics.py` | 5970 | 2 | 0 |  |
| `modules/diversity/variance.py` | 1505 | 1 | 0 | Quantifies variance attributed to Batch vs Biology.""" |
| `modules/functional/__init__.py` | 234 | 0 | 0 |  |
| `modules/functional/faprotax.py` | 2279 | 1 | 0 |  |
| `modules/functional/picrust2.py` | 3380 | 2 | 0 |  |
| `modules/longitudinal/__init__.py` | 755 | 0 | 0 |  |
| `modules/longitudinal/analysis.py` | 5738 | 3 | 0 | Run ZIBR (Zero-Inflated Beta Regression) via R.""" |
| `modules/longitudinal/temporal.py` | 3872 | 3 | 0 | Assess if dataset supports longitudinal analysis.""" |
| `modules/longitudinal/visualization.py` | 1724 | 1 | 0 | Plot spaghetti plot of trajectories for a specific feature.""" |
| `modules/longitudinal/workflow.py` | 2357 | 1 | 0 |  |
| `modules/machine_learning/__init__.py` | 2440 | 0 | 0 |  |
| `modules/machine_learning/catboost/__init__.py` | 2589 | 0 | 0 |  |
| `modules/machine_learning/catboost/batch_control/__init__.py` | 777 | 0 | 0 |  |
| `modules/machine_learning/catboost/batch_control/batch_control.py` | 14142 | 4 | 0 |  |
| `modules/machine_learning/catboost/batch_control/confounding.py` | 5936 | 2 | 0 |  |
| `modules/machine_learning/catboost/batch_control/covariates.py` | 6372 | 2 | 0 |  |
| `modules/machine_learning/catboost/constants.py` | 1621 | 0 | 0 |  |
| `modules/machine_learning/catboost/feature_selection/__init__.py` | 543 | 0 | 0 |  |
| `modules/machine_learning/catboost/feature_selection/core.py` | 20062 | 6 | 0 |  |
| `modules/machine_learning/catboost/feature_selection/methods.py` | 8580 | 3 | 0 |  |
| `modules/machine_learning/catboost/feature_selection/reporting.py` | 7711 | 6 | 0 |  |
| `modules/machine_learning/catboost/feature_selection/validation.py` | 16913 | 7 | 0 |  |
| `modules/machine_learning/catboost/utils/__init__.py` | 815 | 0 | 0 |  |
| `modules/machine_learning/catboost/utils/facility_taxa_reporter.py` | 10674 | 1 | 1 |  |
| `modules/machine_learning/catboost/utils/utils.py` | 12333 | 12 | 0 | Clean parameters to prevent 'n_estimators' vs 'iterations' conflicts.""" |
| `modules/machine_learning/catboost/validation/__init__.py` | 653 | 0 | 0 |  |
| `modules/machine_learning/catboost/validation/audit.py` | 8498 | 2 | 2 |  |
| `modules/machine_learning/catboost/validation/lopo_cv.py` | 3811 | 1 | 0 |  |
| `modules/machine_learning/catboost/validation/overfitting.py` | 7012 | 7 | 0 |  |
| `modules/machine_learning/catboost/validation/shuffle.py` | 4302 | 1 | 0 |  |
| `modules/machine_learning/catboost/workflows/__init__.py` | 433 | 0 | 0 |  |
| `modules/machine_learning/catboost/workflows/feature_selection.py` | 17357 | 6 | 0 |  |
| `modules/machine_learning/catboost/workflows/meta_analysis.py` | 6562 | 2 | 0 |  |
| `modules/machine_learning/catboost/workflows/soil_prediction.py` | 3614 | 1 | 0 |  |
| `modules/machine_learning/catboost/workflows/standard_analysis.py` | 6135 | 1 | 0 |  |
| `modules/networks/__init__.py` | 534 | 0 | 0 |  |
| `modules/networks/inference.py` | 10868 | 6 | 0 | Run SPIEC-EASI network inference via R.""" |
| `modules/networks/visualization.py` | 2249 | 1 | 0 | Create interactive network visualization using Plotly.""" |
| `modules/networks/workflow.py` | 2264 | 1 | 0 |  |
| `modules/statistics/__init__.py` | 0 | 0 | 0 |  |
| `modules/statistics/batch_correction/__init__.py` | 0 | 0 | 0 |  |
| `modules/statistics/batch_correction/conqur.py` | 2355 | 1 | 0 |  |
| `patch_partition.py` | 1160 | 0 | 0 |  |
| `pipeline_protocol_patch.py` | 28751 | 14 | 0 | Protocol extraction integration for upstream-pipeline. |
| `primer_db.py` | 59080 | 2 | 0 | Primer database (175 entries) from probeBase with IUPAC fuzzy matching. |
| `protocol_citation_db.py` | 86145 | 31 | 0 | Protocol Citation Database — multi-source publication + protocol extraction. |
| `protocol_extractor.py` | 29032 | 13 | 1 | Protocol Extractor — Self-improving method/primer miner from ENA metadata + publications. |
| `qc/__init__.py` | 1596 | 0 | 0 |  |
| `qc/contamination.py` | 15106 | 7 | 0 |  |
| `qc/pipeline.py` | 17199 | 1 | 1 |  |
| `qc/primer_qc.py` | 18802 | 0 | 1 |  |
| `qc/validation/__init__.py` | 540 | 0 | 0 |  |
| `qc/validation/_metadata.py` | 25551 | 0 | 2 |  |
| `qc/validation/_samples.py` | 16428 | 0 | 1 |  |
| `qc/validation/main.py` | 12421 | 8 | 2 |  |
| `qc/visualization/__init__.py` | 374 | 0 | 0 |  |
| `qc/visualization/examples.py` | 18489 | 10 | 0 |  |
| `qc/visualization/main.py` | 22944 | 5 | 0 |  |
| `report/generate_report.py` | 58822 | 14 | 2 |  |
| `test_running_ml.py` | 7698 | 3 | 0 |  |
| `tests/__init__.py` | 139 | 0 | 0 | Test compatibility namespace. |
| `tests/test_anndata_migration.py` | 1400 | 3 | 0 |  |
| `tests/test_integration_all_modules.py` | 785 | 0 | 4 | Compatibility wrapper for integration test imports. |
| `tests/test_module_compat_layers.py` | 1652 | 3 | 0 |  |
| `tests/test_phase1_batch2.py` | 1197 | 2 | 0 | Tests for Phase 1 second batch: biom_utils, constants.""" |
| `tests/test_phase1_batch3.py` | 1049 | 2 | 0 | Tests for Phase 1 batch 3: taxonomy, validation.""" |
| `tests/test_phase1_batch4.py` | 1316 | 1 | 0 |  |
| `tests/test_phase1_moves.py` | 1095 | 2 | 0 | Tests for Phase 1 module moves: progress, dir_utils.""" |
| `tests/test_phase1_static_analysis.py` | 122 | 0 | 0 | Compatibility wrapper for phase 1 test imports.""" |
| `tests/test_phase2_modules.py` | 329 | 0 | 0 | Compatibility wrapper for phase 2 test imports.""" |
| `tests/test_phase3_modules.py` | 899 | 0 | 0 | Compatibility wrapper for phase 3 test imports.""" |
| `upstream/__init__.py` | 0 | 0 | 0 |  |
| `upstream/cli.py` | 1736 | 1 | 0 | CLI entry point for the upstream pipeline.""" |
| `upstream/metadata/__init__.py` | 0 | 0 | 0 |  |
| `upstream/metadata/cache.py` | 4810 | 0 | 1 | Manages a persistent SQLite cache for dataset and run processing status.""" |
| `upstream/metadata/constants.py` | 6353 | 0 | 0 |  |
| `upstream/metadata/partition.py` | 19109 | 3 | 1 | Return matched host keyword (whole-word, case-insensitive) or ``None``.""" |
| `upstream/metadata/processor.py` | 30162 | 2 | 4 | Raised when metadata size guardrails are violated.""" |
| `upstream/sequences/__init__.py` | 5899 | 3 | 0 | Returns a pre-configured Rich progress bar.""" |
| `upstream/sequences/analysis.py` | 49782 | 5 | 5 |  |
| `upstream/sequences/primers/__init__.py` | 546 | 0 | 0 |  |
| `upstream/sequences/primers/probebase.py` | 22047 | 10 | 0 |  |
| `upstream/sequences/probebase.py` | 923 | 1 | 0 | Backward-compatible re-exports for primer/probebase utilities. |
| `upstream/sequences/processing.py` | 6494 | 1 | 0 |  |
| `upstream/sequences/tools/__init__.py` | 426 | 0 | 0 |  |
| `upstream/sequences/tools/constants.py` | 3662 | 0 | 0 |  |
| `upstream/sequences/tools/cutadapt.py` | 5494 | 0 | 1 | A modern wrapper for the CutAdapt command-line tool. |
| `upstream/sequences/tools/fastqc.py` | 10874 | 0 | 2 | A modern wrapper for the FastQC command-line tool. |
| `upstream/sequences/tools/seqkit.py` | 4710 | 0 | 1 | A modern wrapper for the SeqKit command-line tool. |
| `upstream/sequences/utils.py` | 1842 | 3 | 0 |  |
| `upstream/upstream.py` | 27858 | 1 | 1 | Constructs the new Amplicon Workflow Process Monitor Layout.""" |
| `utils/__init__.py` | 0 | 0 | 0 |  |
| `utils/amplicon/__init__.py` | 0 | 0 | 0 |  |
| `utils/amplicon/constants.py` | 1160 | 0 | 0 |  |
| `utils/amplicon/misc.py` | 38 | 0 | 0 |  |
| `utils/analysis.py` | 17899 | 0 | 1 |  |
| `utils/anndata/__Init__.py` | 83 | 0 | 0 |  |
| `utils/anndata/misc.py` | 12060 | 3 | 0 | Apply sparse robust CLR transform for aggregated data.""" |
| `utils/auto_tune.py` | 556 | 0 | 0 |  |
| `utils/biom_utils.py` | 665 | 0 | 0 | Compatibility shim re-exporting BIOM utilities from core/biom_utils. |
| `utils/cache_manager.py` | 11918 | 1 | 1 |  |
| `utils/compositional.py` | 23989 | 15 | 0 |  |
| `utils/config.py` | 1226 | 2 | 0 |  |
| `utils/constants.py` | 643 | 0 | 0 | Compatibility shim re-exporting constants from core/constants. |
| `utils/credential_utils.py` | 5514 | 4 | 1 |  |
| `utils/custom_tmp_config.py` | 424 | 0 | 0 |  |
| `utils/data.py` | 28062 | 14 | 0 |  |
| `utils/defaults.py` | 0 | 0 | 0 |  |
| `utils/dir_utils.py` | 653 | 0 | 0 | Compatibility shim re-exporting directory utilities from core/dir_utils. |
| `utils/faprotax.py` | 22159 | 0 | 4 |  |
| `utils/io/__init__.py` | 458 | 0 | 0 |  |
| `utils/io/anndata.py` | 2012 | 13 | 0 | Compatibility shim re-exporting functionality from core/io/anndata. |
| `utils/io/placeholder.py` | 6812 | 3 | 0 | Load dataset IDs from a text file, ignoring empty/whitespace lines.""" |
| `utils/io/sequences.py` | 4210 | 6 | 0 |  |
| `utils/logger.py` | 9788 | 4 | 0 |  |
| `utils/logging.py` | 356 | 0 | 0 | Backward-compatible logging module. |
| `utils/metadata_utils/__init__.py` | 519 | 0 | 0 |  |
| `utils/metadata_utils/anndata_helpers.py` | 4174 | 4 | 0 | Filters low-quality samples and rare features (ASVs).""" |
| `utils/metadata_utils/manager.py` | 34766 | 0 | 1 | A unified class to handle the cleaning, processing, and enrichment of metadata.""" |
| `utils/metadata_utils/pipeline.py` | 3329 | 3 | 0 | High-level async executor function to run the full metadata processing pipeline.""" |
| `utils/monitoring.py` | 5115 | 4 | 1 |  |
| `utils/pandas/__init__.py` | 557 | 0 | 0 |  |
| `utils/pandas/misc.py` | 8528 | 6 | 0 | Parses various lat/lon string formats into numeric Series.""" |
| `utils/plotting_limits.py` | 4402 | 2 | 1 |  |
| `utils/progress.py` | 645 | 0 | 0 | Compatibility shim re-exporting progress utilities from core/progress. |
| `utils/publication_fetcher.py` | 75053 | 1 | 1 |  |
| `utils/sqlite_lock_monitor.py` | 14765 | 4 | 4 |  |
| `utils/taxonomy.py` | 653 | 0 | 0 | Compatibility shim re-exporting FAPROTAX taxonomy utilities from core/taxonomy. |
| `utils/telemetry.py` | 7937 | 1 | 1 |  |
| `utils/traceback_handler.py` | 822 | 1 | 0 |  |
| `utils/ui/dashboard.py` | 5646 | 0 | 1 |  |
| `utils/ui/logger.py` | 7165 | 4 | 0 |  |
| `utils/ui/progress.py` | 4973 | 2 | 4 | Renders completed count/total (e.g., '3/10') with bold styling""" |
| `utils/validation.py` | 698 | 0 | 0 | Compatibility shim re-exporting validation utilities from core/validation. |
| `verify.py` | 862 | 0 | 0 |  |
| `visualization/__init__.py` | 17886 | 9 | 3 | Lazy initialization of global FigureHandler instance.""" |
| `visualization/_machine_learning.py` | 36332 | 16 | 0 | Create an interactive confusion matrix plot using Plotly.""" |
| `visualization/alpha_diversity.py` | 6712 | 3 | 0 | Creates a boxplot for an alpha diversity metric with statistical annotations. |
| `visualization/beta_diversity.py` | 2831 | 1 | 0 | Generate ordination plot (PCA/PCoA/MDS). |
| `visualization/fastqc.py` | 12666 | 1 | 1 | Generates a suite of modern, interactive FastQC plots using Plotly. |
| `visualization/machine_learning/__init__.py` | 1048 | 0 | 0 |  |
| `visualization/machine_learning/batch_dependency.py` | 7985 | 5 | 0 | Calculates Eta-squared (proportion of variance explained by batch).""" |
| `visualization/machine_learning/evaluation.py` | 6570 | 5 | 0 | Create an interactive confusion matrix plot using Plotly.""" |
| `visualization/machine_learning/features.py` | 8095 | 5 | 0 | Generates an interactive heatmap showing shared biomarkers across top studies.""" |
| `visualization/machine_learning/shap.py` | 34567 | 8 | 0 |  |
| `visualization/machine_learning/strategy_comparison.py` | 7895 | 2 | 0 |  |
| `visualization/machine_learning/style.py` | 890 | 1 | 0 |  |
| `visualization/machine_learning/taxa_labels.py` | 918 | 2 | 0 | Simplifies a taxon string to its most specific informative label.""" |
| `visualization/machine_learning/validation.py` | 10832 | 4 | 0 |  |
| `visualization/maps.py` | 25113 | 2 | 0 |  |
| `visualization/metadata.py` | 7853 | 3 | 0 | Generates 100% stacked bar charts for a primary categorical column (e.g., CST) against a l |
| `visualization/nfc.py` | 16663 | 7 | 0 | Add a sample count annotation to the bottom-right corner of the plot.""" |
| `visualization/nuclear_fuel_cycle/main.py` | 3181 | 2 | 0 |  |
| `visualization/sequences/__init__.py` | 0 | 0 | 0 |  |
| `visualization/sequences/placeholder.py` | 4219 | 1 | 0 | Generates and saves a plot visualizing the predicted alignment regions for each run.""" |
| `visualization/statistics.py` | 11966 | 6 | 0 | Generate a volcano plot for differential abundance results. |
| `visualization/utils/__init__.py` | 380 | 0 | 0 |  |
| `visualization/utils/utils.py` | 13911 | 2 | 1 |  |

## Oddities (non-file or unreadable *.py entries)

- visualization/nuclear_fuel_cycle/__init__.py (not a file)

## Topic index

**sources: ENA/SRA/NCBI accessions & fetch** (309 modules)

- `__init__.py`
- `api/api_loader.py`
- `api/ena/__init__.py`
- `api/ena/cached_fetcher.py`
- `api/ena/ena_cache.py`
- `api/ena/fetcher.py`
- `api/environmental_data/arkin/constants.py`
- `api/environmental_data/arkin/main.py`
- `api/environmental_data/arkin/utils.py`
- `api/environmental_data/gee/__init__.py`
- `api/environmental_data/gee/auth.py`
- `api/environmental_data/gee/batch_query.py`
- `api/environmental_data/gee/cache_spatial.py`
- `api/environmental_data/gee/dataset_apis.py`
- `api/environmental_data/gee/enrichment.py`
- `api/environmental_data/gee/enrichment_dedup.py`
- `api/environmental_data/gee/mega_image.py`
- `api/environmental_data/gee/satellite_embeddings.py`
- `api/environmental_data/gee/terrain_soil_apis.py`
- `api/environmental_data/gee/timeseries_analysis.py`
- `api/environmental_data/gee/utils.py`
- `api/environmental_data/gee/wrapper.py`
- `api/environmental_data/google/arkin_env_agents.py`
- `api/environmental_data/nuclear_fuel_cycle/constants.py`
- `api/environmental_data/nuclear_fuel_cycle/main.py`
- `api/environmental_data/nuclear_fuel_cycle/tools/_analogs.py`
- `api/environmental_data/nuclear_fuel_cycle/tools/_dnfsb.py`
- `api/environmental_data/nuclear_fuel_cycle/tools/_gem.py`
- `api/environmental_data/nuclear_fuel_cycle/tools/_geocode.py`
- `api/environmental_data/nuclear_fuel_cycle/tools/_iaea.py`
- `api/environmental_data/nuclear_fuel_cycle/tools/_jrc.py`
- `api/environmental_data/nuclear_fuel_cycle/tools/_mindat.py`
- `api/environmental_data/nuclear_fuel_cycle/tools/_nrc.py`
- `api/environmental_data/nuclear_fuel_cycle/tools/_wikidata.py`
- `api/environmental_data/nuclear_fuel_cycle/tools/_wna.py`
- `api/environmental_data/nuclear_fuel_cycle/utils.py`
- `api/environmental_data/other/api_health_monitor.py`
- `api/environmental_data/other/geo_enrichment.py`
- `api/environmental_data/other/main.py`
- `api/environmental_data/other/monitoring_dashboard.py`
- `api/environmental_data/other/tools/__init__.py`
- `api/environmental_data/other/tools/_alos_chili.py`
- `api/environmental_data/other/tools/_biosample_geolocation.py`
- `api/environmental_data/other/tools/_cmmi_cmio.py`
- `api/environmental_data/other/tools/_cmmi_rock_geochemistry.py`
- `api/environmental_data/other/tools/_copernicus_cds.py`
- `api/environmental_data/other/tools/_csu_soil.py`
- `api/environmental_data/other/tools/_dynamic_world.py`
- `api/environmental_data/other/tools/_epa_npl.py`
- `api/environmental_data/other/tools/_epa_npl_database.py`
- `api/environmental_data/other/tools/_epa_tri.py`
- `api/environmental_data/other/tools/_epa_tri_parquet.py`
- `api/environmental_data/other/tools/_gee_async_export.py`
- `api/environmental_data/other/tools/_gee_mega_image.py`
- `api/environmental_data/other/tools/_gee_monitoring.py`
- `api/environmental_data/other/tools/_georoc_rocks.py`
- `api/environmental_data/other/tools/_georoc_rocks_parquet.py`
- `api/environmental_data/other/tools/_gesamp_fe.py`
- `api/environmental_data/other/tools/_glim_lithology.py`
- `api/environmental_data/other/tools/_global_power_plants.py`
- `api/environmental_data/other/tools/_google_satellite_embeddings.py`
- `api/environmental_data/other/tools/_gvp_volcanoes_parquet.py`
- `api/environmental_data/other/tools/_hydrosheds.py`
- `api/environmental_data/other/tools/_hydrosheds_mine_scoring.py`
- `api/environmental_data/other/tools/_hydrosheds_parquet.py`
- `api/environmental_data/other/tools/_hydrowaste.py`
- `api/environmental_data/other/tools/_inaturalist.py`
- `api/environmental_data/other/tools/_isric_wise.py`
- `api/environmental_data/other/tools/_isric_wise_parquet.py`
- `api/environmental_data/other/tools/_lucas_topsoil.py`
- `api/environmental_data/other/tools/_mining_infrastructure.py`
- `api/environmental_data/other/tools/_nasa_earth_observatory.py`
- `api/environmental_data/other/tools/_ngsa_geochem_parquet.py`
- `api/environmental_data/other/tools/_noaa_oisst.py`
- `api/environmental_data/other/tools/_noaa_oisst_raster.py`
- `api/environmental_data/other/tools/_nominatim.py`
- `api/environmental_data/other/tools/_nure_database_parquet.py`
- `api/environmental_data/other/tools/_openaq.py`
- `api/environmental_data/other/tools/_soil_geology_consolidated.py`
- `api/environmental_data/other/tools/_tectonic_plates.py`
- `api/environmental_data/other/tools/_terraclimate.py`
- `api/environmental_data/other/tools/_timeseries_changedetection.py`
- `api/environmental_data/other/tools/_unep_gems_water.py`
- `api/environmental_data/other/tools/_usgs.py`
- `api/environmental_data/other/tools/_usgs_cmibs_impl.py`
- `api/environmental_data/other/tools/_usgs_mrds.py`
- `api/environmental_data/other/tools/_usgs_nure_impl.py`
- `api/environmental_data/other/tools/_usgs_wqp.py`
- `api/environmental_data/other/tools/cache.py`
- `api/environmental_data/other/tools/cleanup_env_data.py`
- `api/environmental_data/other/tools/file_cleanup_utils.py`
- `api/environmental_data/other/tools/parquet_spatial.py`
- `api/environmental_data/other/type_defs.py`
- `api/environmental_data/unused/gee-2.py`
- `api/environmental_data/unused/gee.py`
- `api/environmental_data/unused/gee_dep_01.py`
- `api/environmental_data/unused/openaq.py`
- `api/environmental_data/unused/test_google.py`
- `api/facility/nuclear/_analogs.py`
- `api/facility/nuclear/_dnfsb.py`
- `api/facility/nuclear/_gem.py`
- `api/facility/nuclear/_geocode.py`
- `api/facility/nuclear/_iaea.py`
- `api/facility/nuclear/_jrc.py`
- `api/facility/nuclear/_mindat.py`
- `api/facility/nuclear/_nrc.py`
- `api/facility/nuclear/_wikidata.py`
- `api/facility/nuclear/_wna.py`
- `api/facility/nuclear/nfc.py`
- `api/gee/arkin_env_agents.py`
- `api/gee/async_batch_exporter.py`
- `api/gee/earth_engine_data_parser.py`
- `api/gee/gee_enrichment_optimized.py`
- `api/gee/gee_enrichment_pipeline.py`
- `api/gee/mega_image_builder.py`
- `api/gee/mega_image_examples.py`
- `api/gee/parse_json.py`
- `api/geospatial/universal_finder.py`
- `api/publication/apis/__init__.py`
- `api/publication/apis/arxiv.py`
- `api/publication/apis/base.py`
- `api/publication/apis/base_search.py`
- `api/publication/apis/core.py`
- `api/publication/apis/crossref.py`
- `api/publication/apis/datacite.py`
- `api/publication/apis/dimensions.py`
- `api/publication/apis/doaj.py`
- `api/publication/apis/europe_pmc.py`
- `api/publication/apis/ieee_xplore.py`
- `api/publication/apis/lens.py`
- `api/publication/apis/mendeley.py`
- `api/publication/apis/ncbi.py`
- `api/publication/apis/plos.py`
- `api/publication/apis/semantic_scholar.py`
- `api/publication/apis/springer_nature.py`
- `api/publication/apis/zenodo.py`
- `api/publication/cache.py`
- `api/publication/extractors/text_cleaner.py`
- `api/publication/fetcher.py`
- `api/sequence/ena/__init__.py`
- `api/sequence/ena/backfill.py`
- `api/sequence/ena/cache.py`
- `api/sequence/ena/constants.py`
- `api/sequence/ena/coordinate_extractor.py`
- `api/sequence/ena/coordinate_fallback.py`
- `api/sequence/ena/ena_enrichment_pipeline.py`
- `api/sequence/ena/example_usage.py`
- `api/sequence/ena/fetcher.py`
- `api/sequence/ena/finder.py`
- `api/sequence/ena/hierarchical_fetcher.py`
- `api/sequence/ena/metadata.py`
- `api/sequence/ena/metadata_enrichment.py`
- `api/sequence/ena/metadata_fetcher.py`
- `api/sequence/ena/pooled_samples.py`
- `api/sequence/ena/quality_metrics.py`
- `api/sequence/ena/sample_parser.py`
- `api/sequence/ena/sequences.py`
- `api/sequence/ena/utils.py`
- `api/sequence/qiime/_seq_to_features_workflow_a.py`
- `api/sequence/qiime/execute_seqs_to_features.py`
- `api/sequence/qiime/run.py`
- `api/sequence/qiime/seqs_to_features.py`
- `api/sequence/qiime/workflow.py`
- `cli/__main__.py`
- `cli/commands/build_table.py`
- `cli/commands/dataset_add.py`
- `cli/commands/discover.py`
- `cli/commands/enrich.py`
- `cli/commands/fetch.py`
- `cli/commands/partition_by_method.py`
- `cli/commands/pipeline.py`
- `cli/commands/primer_detect.py`
- `cli/commands/publication_enrichment.py`
- `cli/commands/sieve.py`
- `cli/commands/upstream.py`
- `cli/dashboard.py`
- `config/config_schema.py`
- `config/gee_config_schema.py`
- `config/module_schema.py`
- `config_server.py`
- `constants.py`
- `core/constants.py`
- `core/io/anndata.py`
- `core/taxonomy.py`
- `dashboard/config_server.py`
- `dashboard/data_viewer.py`
- `dashboard/monitor.py`
- `dashboard/server.py`
- `downstream/diversity/alpha/alpha.py`
- `downstream/diversity/alpha.py`
- `downstream/diversity/beta/ordination.py`
- `downstream/diversity/clustering.py`
- `downstream/diversity/phylogenetic.py`
- `downstream/ecotype_stratification/ecotype_detection.py`
- `downstream/ecotype_stratification/niche_analysis.py`
- `downstream/ecotype_stratification/stratification_report.py`
- `downstream/functional/orchestrator.py`
- `downstream/functional_biogeography/functional_trait_mapping.py`
- `downstream/functional_biogeography/geologic_data.py`
- `downstream/functional_biogeography/metal_selection_pressure.py`
- `downstream/functional_biogeography/visualization.py`
- `downstream/machine_learning/batch_control/batch_control.py`
- `downstream/machine_learning/config_generator.py`
- `downstream/machine_learning/constants.py`
- `downstream/machine_learning/ecotype_features.py`
- `downstream/machine_learning/feature_selection/core.py`
- `downstream/machine_learning/feature_selection/methods.py`
- `downstream/machine_learning/feature_selection/reporting.py`
- `downstream/machine_learning/feature_selection/validation.py`
- `downstream/machine_learning/meta_analysis.py`
- `downstream/machine_learning/ml_strategy_config.py`
- `downstream/machine_learning/optuna/realtime_monitor.py`
- `downstream/machine_learning/strategy_registry.py`
- `downstream/machine_learning/utils.py`
- `downstream/machine_learning/visualization/interpretability_integration.py`
- `downstream/machine_learning/workflows/feature_selection.py`
- `downstream/machine_learning/workflows/standard_ml.py`
- `downstream/orchestrator.py`
- `downstream/pagels_lambda.py`
- `downstream/qc/metadata_profiler.py`
- `downstream/statistical_analysis/differential_abundance.py`
- `downstream/stats/differential_abundance.py`
- `downstream/stats/more_stats.py`
- `downstream/stats/permutation_tests.py`
- `downstream/stats/power_analysis.py`
- `downstream/steps/analysis.py`
- `downstream/steps/backfill.py`
- `downstream/steps/enrichment_proxy_columns.py`
- `downstream/steps/ingestion.py`
- `downstream/steps/integration_orchestration.py`
- `downstream/steps/phylogenetic_signal_step.py`
- `downstream/steps/qc.py`
- `downstream/test.py`
- `downstream/utils/adata_biology.py`
- `downstream/utils/adata_utils_dep.py`
- `downstream/utils/helpers.py`
- `downstream/utils/metadata.py`
- `downstream/utils/tree_handler.py`
- `downstream/visualization/INTEGRATION_INSTRUCTIONS.py`
- `downstream/visualization/feature_plots.py`
- `downstream/visualization/figure_handler.py`
- `downstream/visualization/ml_metrics.py`
- `downstream/visualization/orchestrator.py`
- `downstream/visualization/plotting.py`
- `downstream/visualization/quality_control_suite.py`
- `downstream/workflow.py`
- `downstream/workflow_testing.py`
- `early_testing/adams_document_url_fetcher.py`
- `early_testing/extract_info_from_publications.py`
- `early_testing/extract_tables_from_pdf.py`
- `early_testing/find_ena_samples.py`
- `early_testing/metadata_analysis.py`
- `early_testing/pdf_parser.py`
- `enrich/cli.py`
- `enrich/sources/usgs_mrds.py`
- `infer/infer_region.py`
- `logger.py`
- `metadata/constants.py`
- `metadata/enrichment.py`
- `metadata/file_workflow.py`
- `metadata/manager.py`
- `modules/diversity/alpha/alpha.py`
- `modules/diversity/alpha.py`
- `modules/diversity/beta/ordination.py`
- `modules/diversity/clustering.py`
- `modules/diversity/phylogenetic.py`
- `modules/machine_learning/catboost/batch_control/batch_control.py`
- `modules/machine_learning/catboost/constants.py`
- `modules/machine_learning/catboost/feature_selection/core.py`
- `modules/machine_learning/catboost/feature_selection/methods.py`
- `modules/machine_learning/catboost/feature_selection/reporting.py`
- `modules/machine_learning/catboost/utils/utils.py`
- `modules/machine_learning/catboost/workflows/feature_selection.py`
- `modules/machine_learning/catboost/workflows/meta_analysis.py`
- `modules/machine_learning/catboost/workflows/standard_analysis.py`
- `pipeline_protocol_patch.py`
- `protocol_citation_db.py`
- `protocol_extractor.py`
- `qc/validation/_metadata.py`
- `qc/validation/main.py`
- `qc/visualization/main.py`
- `report/generate_report.py`
- `tests/test_module_compat_layers.py`
- `upstream/cli.py`
- `upstream/metadata/constants.py`
- `upstream/metadata/partition.py`
- `upstream/metadata/processor.py`
- `upstream/sequences/analysis.py`
- `upstream/sequences/primers/probebase.py`
- `upstream/sequences/processing.py`
- `upstream/sequences/tools/constants.py`
- `upstream/upstream.py`
- `utils/analysis.py`
- `utils/cache_manager.py`
- `utils/credential_utils.py`
- `utils/data.py`
- `utils/io/placeholder.py`
- `utils/logger.py`
- `utils/metadata_utils/manager.py`
- `utils/metadata_utils/pipeline.py`
- `utils/pandas/misc.py`
- `utils/publication_fetcher.py`
- `utils/sqlite_lock_monitor.py`
- `utils/ui/dashboard.py`
- `utils/ui/logger.py`
- `visualization/__init__.py`
- `visualization/nfc.py`
- `visualization/nuclear_fuel_cycle/main.py`
- `visualization/utils/utils.py`

**denoise/table engines** (165 modules)

- `__init__.py`
- `api/api_loader.py`
- `api/environmental_data/gee/batch_query.py`
- `api/environmental_data/gee/cache.py`
- `api/environmental_data/gee/enrichment.py`
- `api/environmental_data/gee/enrichment_dedup.py`
- `api/environmental_data/gee/mega_image.py`
- `api/environmental_data/gee/satellite_embeddings.py`
- `api/environmental_data/nuclear_fuel_cycle/main.py`
- `api/environmental_data/other/tools/_google_satellite_embeddings.py`
- `api/environmental_data/other/tools/_soil_geology_consolidated.py`
- `api/environmental_data/other/tools/coordinate_sorting_utils.py`
- `api/environmental_data/unused/gee_dep_01.py`
- `api/facility/nuclear/nfc.py`
- `api/gee/coordinate_deduplicator.py`
- `api/gee/gee_enrichment_optimized.py`
- `api/qiime/__init__.py`
- `api/qiime/execute.py`
- `api/sequence/qiime/_seq_to_features_workflow_a.py`
- `api/sequence/qiime/api.py`
- `api/sequence/qiime/execute.py`
- `api/sequence/qiime/execute_phylogenetic_metaanalysis.py`
- `api/sequence/qiime/execute_seqs_to_features.py`
- `api/sequence/qiime/phylogenetic_metaanalysis.py`
- `api/sequence/qiime/run.py`
- `api/sequence/qiime/seqs_to_features.py`
- `api/sequence/qiime/workflow.py`
- `cli/commands/build_table.py`
- `cli/commands/downstream_pipeline.py`
- `cli/commands/full_pipeline.py`
- `cli/commands/infer_region.py`
- `cli/commands/pipeline.py`
- `cli/commands/primer_detect.py`
- `cli/commands/process.py`
- `cli/commands/sieve.py`
- `cli/region_handoff.py`
- `config/config_schema.py`
- `config/gee_config_schema.py`
- `config/module_schema.py`
- `config_server.py`
- `constants.py`
- `core/auto_tune.py`
- `core/biom_utils.py`
- `core/constants.py`
- `core/dir_utils.py`
- `dashboard/config_server.py`
- `dashboard/monitor.py`
- `downstream/__init__.py`
- `downstream/asv_mag_mapping/__init__.py`
- `downstream/asv_mag_mapping/assignment_engine.py`
- `downstream/asv_mag_mapping/vsearch_wrapper.py`
- `downstream/diversity/__init__.py`
- `downstream/diversity/alpha/alpha.py`
- `downstream/diversity/alpha.py`
- `downstream/diversity/beta/ordination.py`
- `downstream/diversity/clustering.py`
- `downstream/ecological_insights_integration.py`
- `downstream/ecotype_stratification/__init__.py`
- `downstream/ecotype_stratification/ecotype_detection.py`
- `downstream/ecotype_stratification/niche_analysis.py`
- `downstream/ecotype_stratification/stratification_report.py`
- `downstream/ecotype_stratification/trait_clustering.py`
- `downstream/functional/picrust2.py`
- `downstream/functional_annotation.py`
- `downstream/functional_biogeography/USAGE_EXAMPLES.py`
- `downstream/functional_biogeography/__init__.py`
- `downstream/functional_biogeography/conservation_analysis.py`
- `downstream/functional_biogeography/functional_trait_mapping.py`
- `downstream/functional_biogeography/metal_selection_pressure.py`
- `downstream/functional_biogeography/phylogenetic_signal.py`
- `downstream/functional_biogeography/visualization.py`
- `downstream/functional_profiling/__init__.py`
- `downstream/functional_profiling/ko_matrix.py`
- `downstream/gradient_analysis.py`
- `downstream/longitudinal/__init__.py`
- `downstream/longitudinal/temporal.py`
- `downstream/longitudinal/workflow.py`
- `downstream/longitudinal.py`
- `downstream/machine_learning/constants.py`
- `downstream/machine_learning/ecotype_features.py`
- `downstream/machine_learning/feature_selection/core.py`
- `downstream/machine_learning/feature_selection/methods.py`
- `downstream/machine_learning/feature_selection/validation.py`
- `downstream/machine_learning/ml_strategy_config.py`
- `downstream/machine_learning/ml_strategy_orchestrator.py`
- `downstream/machine_learning/modular_preprocessing.py`
- `downstream/machine_learning/strategy_registry.py`
- `downstream/machine_learning/utils.py`
- `downstream/machine_learning/validation/utils.py`
- `downstream/machine_learning/visualization/shap_plots.py`
- `downstream/machine_learning/visualization/taxa_labels.py`
- `downstream/machine_learning/workflows/feature_selection.py`
- `downstream/machine_learning/workflows/soil_prediction.py`
- `downstream/microgeography.py`
- `downstream/networks/inference.py`
- `downstream/pagels_lambda.py`
- `downstream/phylogenetic_signal.py`
- `downstream/qc/decontamination.py`
- `downstream/statistical_analysis/differential_abundance.py`
- `downstream/stats/batch/diagnostics.py`
- `downstream/stats/batch/visualization.py`
- `downstream/stats/batch_effects.py`
- `downstream/stats/differential_abundance.py`
- `downstream/steps/analysis.py`
- `downstream/steps/integration_orchestration.py`
- `downstream/steps/phylogenetic_signal_step.py`
- `downstream/temporal_dynamics.py`
- `downstream/utils/__init__.py`
- `downstream/utils/adata_utils_dep.py`
- `downstream/utils/helpers.py`
- `downstream/utils/performance_optimizer.py`
- `downstream/visualization/INTEGRATION_INSTRUCTIONS.py`
- `downstream/visualization/feature_plots.py`
- `downstream/visualization/integration_guide.py`
- `downstream/visualization/plotting.py`
- `downstream/visualization/quality_control_suite.py`
- `infer/generate_dataset_report.py`
- `infer/infer_region.py`
- `modules/diversity/__init__.py`
- `modules/diversity/alpha/alpha.py`
- `modules/diversity/alpha.py`
- `modules/diversity/beta/ordination.py`
- `modules/diversity/clustering.py`
- `modules/longitudinal/__init__.py`
- `modules/longitudinal/temporal.py`
- `modules/longitudinal/workflow.py`
- `modules/machine_learning/catboost/constants.py`
- `modules/machine_learning/catboost/feature_selection/core.py`
- `modules/machine_learning/catboost/feature_selection/methods.py`
- `modules/machine_learning/catboost/feature_selection/validation.py`
- `modules/machine_learning/catboost/utils/utils.py`
- `modules/machine_learning/catboost/workflows/feature_selection.py`
- `modules/machine_learning/catboost/workflows/soil_prediction.py`
- `modules/networks/inference.py`
- `patch_partition.py`
- `pipeline_protocol_patch.py`
- `protocol_citation_db.py`
- `protocol_extractor.py`
- `qc/primer_qc.py`
- `qc/validation/_samples.py`
- `qc/validation/main.py`
- `qc/visualization/examples.py`
- `report/generate_report.py`
- `tests/test_module_compat_layers.py`
- `tests/test_phase1_batch4.py`
- `tests/test_phase1_moves.py`
- `upstream/metadata/partition.py`
- `upstream/metadata/processor.py`
- `upstream/sequences/__init__.py`
- `upstream/sequences/analysis.py`
- `upstream/sequences/processing.py`
- `upstream/sequences/tools/__init__.py`
- `upstream/sequences/tools/constants.py`
- `upstream/sequences/tools/cutadapt.py`
- `upstream/upstream.py`
- `utils/anndata/misc.py`
- `utils/auto_tune.py`
- `utils/data.py`
- `utils/io/placeholder.py`
- `utils/io/sequences.py`
- `utils/metadata_utils/anndata_helpers.py`
- `visualization/_machine_learning.py`
- `visualization/machine_learning/shap.py`
- `visualization/maps.py`
- `visualization/sequences/placeholder.py`

**publication metadata** (80 modules)

- `api/api_loader.py`
- `api/environmental_data/other/tools/_cmibs_database.py`
- `api/environmental_data/other/tools/_epa_tri.py`
- `api/environmental_data/other/tools/_georoc_rocks.py`
- `api/environmental_data/other/tools/_glim_lithology.py`
- `api/environmental_data/other/tools/_isric_wise_parquet.py`
- `api/llm/huggingface.py`
- `api/publication/apis/__init__.py`
- `api/publication/apis/arxiv.py`
- `api/publication/apis/base.py`
- `api/publication/apis/base_search.py`
- `api/publication/apis/bioarxiv.py`
- `api/publication/apis/core.py`
- `api/publication/apis/crossref.py`
- `api/publication/apis/datacite.py`
- `api/publication/apis/dimensions.py`
- `api/publication/apis/doaj.py`
- `api/publication/apis/europe_pmc.py`
- `api/publication/apis/ieee_xplore.py`
- `api/publication/apis/lens.py`
- `api/publication/apis/mendeley.py`
- `api/publication/apis/ncbi.py`
- `api/publication/apis/plos.py`
- `api/publication/apis/semantic_scholar.py`
- `api/publication/apis/springer_nature.py`
- `api/publication/apis/unpaywall.py`
- `api/publication/apis/zenodo.py`
- `api/publication/cache.py`
- `api/publication/extractors/llm_analyzer.py`
- `api/publication/extractors/pdf_parser.py`
- `api/publication/extractors/text_cleaner.py`
- `api/publication/fetcher.py`
- `api/sequence/ena/backfill.py`
- `api/sequence/ena/metadata_fetcher.py`
- `cli/commands/partition_by_method.py`
- `cli/commands/pipeline.py`
- `cli/commands/publication_enrichment.py`
- `config/config_schema.py`
- `constants.py`
- `core/constants.py`
- `core/io/anndata.py`
- `dashboard/data_viewer.py`
- `downstream/diversity/clustering.py`
- `downstream/functional_biogeography/visualization.py`
- `downstream/machine_learning/strategy_registry.py`
- `downstream/machine_learning/visualization/interpretable_plots.py`
- `downstream/pagels_lambda.py`
- `downstream/qc/decontamination.py`
- `downstream/qc/metadata_profiler.py`
- `downstream/stats/enhanced_stats.py`
- `downstream/steps/analysis.py`
- `downstream/steps/ingestion.py`
- `downstream/utils/adata_biology.py`
- `downstream/utils/adata_utils_dep.py`
- `downstream/visualization/__init__.py`
- `downstream/visualization/dashboards.py`
- `downstream/visualization/figure_handler.py`
- `downstream/visualization/plotting.py`
- `downstream/visualization/quality_control_suite.py`
- `downstream/visualization/result_export.py`
- `downstream/visualization/sample_metadata.py`
- `early_testing/extract_info_from_publications.py`
- `early_testing/metadata_analysis.py`
- `metadata/enrichment.py`
- `metadata/manager.py`
- `modules/diversity/clustering.py`
- `pipeline_protocol_patch.py`
- `protocol_citation_db.py`
- `protocol_extractor.py`
- `qc/visualization/examples.py`
- `qc/visualization/main.py`
- `report/generate_report.py`
- `upstream/metadata/partition.py`
- `upstream/sequences/tools/constants.py`
- `upstream/upstream.py`
- `utils/metadata_utils/manager.py`
- `utils/publication_fetcher.py`
- `verify.py`
- `visualization/utils/__init__.py`
- `visualization/utils/utils.py`

**environmental / geo enrichment** (325 modules)

- `api/api_loader.py`
- `api/environmental_data/__init__.py`
- `api/environmental_data/arkin/__init__.py`
- `api/environmental_data/arkin/constants.py`
- `api/environmental_data/arkin/main.py`
- `api/environmental_data/arkin/utils.py`
- `api/environmental_data/gee/__init__.py`
- `api/environmental_data/gee/auth.py`
- `api/environmental_data/gee/batch_query.py`
- `api/environmental_data/gee/cache.py`
- `api/environmental_data/gee/cache_spatial.py`
- `api/environmental_data/gee/climate_apis.py`
- `api/environmental_data/gee/constants.py`
- `api/environmental_data/gee/dataset_apis.py`
- `api/environmental_data/gee/datasets.py`
- `api/environmental_data/gee/enrichment.py`
- `api/environmental_data/gee/enrichment_dedup.py`
- `api/environmental_data/gee/landcover_apis.py`
- `api/environmental_data/gee/mega_image.py`
- `api/environmental_data/gee/productivity_misc_apis.py`
- `api/environmental_data/gee/satellite_embeddings.py`
- `api/environmental_data/gee/terrain_soil_apis.py`
- `api/environmental_data/gee/timeseries_analysis.py`
- `api/environmental_data/gee/utils.py`
- `api/environmental_data/gee/vegetation_apis.py`
- `api/environmental_data/gee/water_apis.py`
- `api/environmental_data/gee/wrapper.py`
- `api/environmental_data/google/__init__.py`
- `api/environmental_data/google/arkin_env_agents.py`
- `api/environmental_data/google/coordinate_deduplicator.py`
- `api/environmental_data/nuclear_fuel_cycle/__init__.py`
- `api/environmental_data/nuclear_fuel_cycle/constants.py`
- `api/environmental_data/nuclear_fuel_cycle/tools/__init__.py`
- `api/environmental_data/nuclear_fuel_cycle/tools/_analogs.py`
- `api/environmental_data/nuclear_fuel_cycle/tools/_dnfsb.py`
- `api/environmental_data/nuclear_fuel_cycle/tools/_gem.py`
- `api/environmental_data/nuclear_fuel_cycle/tools/_geocode.py`
- `api/environmental_data/nuclear_fuel_cycle/tools/_iaea.py`
- `api/environmental_data/nuclear_fuel_cycle/tools/_jrc.py`
- `api/environmental_data/nuclear_fuel_cycle/tools/_mindat.py`
- `api/environmental_data/nuclear_fuel_cycle/tools/_nrc.py`
- `api/environmental_data/nuclear_fuel_cycle/tools/_wikidata.py`
- `api/environmental_data/nuclear_fuel_cycle/tools/_wna.py`
- `api/environmental_data/nuclear_fuel_cycle/utils.py`
- `api/environmental_data/other/__init__.py`
- `api/environmental_data/other/api_health_monitor.py`
- `api/environmental_data/other/constants.py`
- `api/environmental_data/other/geo_enrichment.py`
- `api/environmental_data/other/main.py`
- `api/environmental_data/other/monitoring_dashboard.py`
- `api/environmental_data/other/monitoring_dashboard_example.py`
- `api/environmental_data/other/tools/__init__.py`
- `api/environmental_data/other/tools/_alos_chili.py`
- `api/environmental_data/other/tools/_biosample_geolocation.py`
- `api/environmental_data/other/tools/_cams.py`
- `api/environmental_data/other/tools/_cmems.py`
- `api/environmental_data/other/tools/_cmibs_database.py`
- `api/environmental_data/other/tools/_cmmi_cmio.py`
- `api/environmental_data/other/tools/_cmmi_rock_geochemistry.py`
- `api/environmental_data/other/tools/_copernicus_cds.py`
- `api/environmental_data/other/tools/_csu_soil.py`
- `api/environmental_data/other/tools/_dynamic_world.py`
- `api/environmental_data/other/tools/_earth_mri.py`
- `api/environmental_data/other/tools/_earthchem.py`
- `api/environmental_data/other/tools/_emit_aerosol.py`
- `api/environmental_data/other/tools/_epa_npl.py`
- `api/environmental_data/other/tools/_epa_npl_database.py`
- `api/environmental_data/other/tools/_epa_tri.py`
- `api/environmental_data/other/tools/_epa_tri_parquet.py`
- `api/environmental_data/other/tools/_expanded_data_sources.py`
- `api/environmental_data/other/tools/_gbif.py`
- `api/environmental_data/other/tools/_gee_async_export.py`
- `api/environmental_data/other/tools/_gee_mega_image.py`
- `api/environmental_data/other/tools/_gee_monitoring.py`
- `api/environmental_data/other/tools/_geochemical_proxy.py`
- `api/environmental_data/other/tools/_georoc_rocks.py`
- `api/environmental_data/other/tools/_georoc_rocks_parquet.py`
- `api/environmental_data/other/tools/_geos_cf.py`
- `api/environmental_data/other/tools/_gesamp_fe.py`
- `api/environmental_data/other/tools/_glim_lithology.py`
- `api/environmental_data/other/tools/_global_power_plants.py`
- `api/environmental_data/other/tools/_google_earth_engine.py`
- `api/environmental_data/other/tools/_google_satellite_embeddings.py`
- `api/environmental_data/other/tools/_gvp_volcanoes.py`
- `api/environmental_data/other/tools/_gvp_volcanoes_parquet.py`
- `api/environmental_data/other/tools/_hydrosheds.py`
- `api/environmental_data/other/tools/_hydrosheds_mine_scoring.py`
- `api/environmental_data/other/tools/_hydrosheds_parquet.py`
- `api/environmental_data/other/tools/_hydrowaste.py`
- `api/environmental_data/other/tools/_icmm_mines.py`
- `api/environmental_data/other/tools/_inaturalist.py`
- `api/environmental_data/other/tools/_isric_wise.py`
- `api/environmental_data/other/tools/_isric_wise_parquet.py`
- `api/environmental_data/other/tools/_lucas_topsoil.py`
- `api/environmental_data/other/tools/_macrostrat.py`
- `api/environmental_data/other/tools/_meteostat.py`
- `api/environmental_data/other/tools/_mgnify.py`
- `api/environmental_data/other/tools/_mining_infrastructure.py`
- `api/environmental_data/other/tools/_modis_npp.py`
- `api/environmental_data/other/tools/_nasa_earth_imagery.py`
- `api/environmental_data/other/tools/_nasa_earth_observatory.py`
- `api/environmental_data/other/tools/_nasa_eonet.py`
- `api/environmental_data/other/tools/_ngsa_geochem.py`
- `api/environmental_data/other/tools/_ngsa_geochem_parquet.py`
- `api/environmental_data/other/tools/_noaa.py`
- `api/environmental_data/other/tools/_noaa_cdo.py`
- `api/environmental_data/other/tools/_noaa_oisst.py`
- `api/environmental_data/other/tools/_noaa_oisst_raster.py`
- `api/environmental_data/other/tools/_nominatim.py`
- `api/environmental_data/other/tools/_nrel.py`
- `api/environmental_data/other/tools/_nure_database.py`
- `api/environmental_data/other/tools/_nure_database_parquet.py`
- `api/environmental_data/other/tools/_nws.py`
- `api/environmental_data/other/tools/_openaq.py`
- `api/environmental_data/other/tools/_openmeteo.py`
- `api/environmental_data/other/tools/_opentopography.py`
- `api/environmental_data/other/tools/_overpass.py`
- `api/environmental_data/other/tools/_proxy_columns_and_documentation.py`
- `api/environmental_data/other/tools/_radnet.py`
- `api/environmental_data/other/tools/_soil_geology_consolidated.py`
- `api/environmental_data/other/tools/_soilgrids_python.py`
- `api/environmental_data/other/tools/_tectonic_plates.py`
- `api/environmental_data/other/tools/_tectonic_plates_parquet.py`
- `api/environmental_data/other/tools/_terraclimate.py`
- `api/environmental_data/other/tools/_timeseries_changedetection.py`
- `api/environmental_data/other/tools/_unep_gems_water.py`
- `api/environmental_data/other/tools/_usgs.py`
- `api/environmental_data/other/tools/_usgs_cmibs_impl.py`
- `api/environmental_data/other/tools/_usgs_geology.py`
- `api/environmental_data/other/tools/_usgs_mrds.py`
- `api/environmental_data/other/tools/_usgs_ngs.py`
- `api/environmental_data/other/tools/_usgs_nure.py`
- `api/environmental_data/other/tools/_usgs_nure_impl.py`
- `api/environmental_data/other/tools/_usgs_water.py`
- `api/environmental_data/other/tools/_usgs_wqp.py`
- `api/environmental_data/other/tools/_worldclim.py`
- `api/environmental_data/other/tools/_wosis.py`
- `api/environmental_data/other/tools/base.py`
- `api/environmental_data/other/tools/build_ngsa_parquet.py`
- `api/environmental_data/other/tools/cache.py`
- `api/environmental_data/other/tools/cleanup_env_data.py`
- `api/environmental_data/other/tools/constants.py`
- `api/environmental_data/other/tools/coordinate_sorting_utils.py`
- `api/environmental_data/other/tools/file_cleanup_utils.py`
- `api/environmental_data/other/tools/noaa_oisst.py`
- `api/environmental_data/other/tools/parquet_spatial.py`
- `api/environmental_data/other/type_defs.py`
- `api/environmental_data/unused/gee-2.py`
- `api/environmental_data/unused/gee.py`
- `api/environmental_data/unused/gee_dep_01.py`
- `api/environmental_data/unused/openaq.py`
- `api/environmental_data/unused/test_all.py`
- `api/environmental_data/unused/test_google.py`
- `api/facility/nuclear/_dnfsb.py`
- `api/facility/nuclear/_gem.py`
- `api/facility/nuclear/_iaea.py`
- `api/facility/nuclear/_mindat.py`
- `api/facility/nuclear/nfc.py`
- `api/gee/arkin_env_agents.py`
- `api/gee/async_batch_exporter.py`
- `api/gee/coordinate_deduplicator.py`
- `api/gee/earth_engine_data_parser.py`
- `api/gee/gee_biome_mapper.py`
- `api/gee/gee_enrichment_optimized.py`
- `api/gee/gee_enrichment_pipeline.py`
- `api/gee/global_gee_datasets.py`
- `api/gee/isdasoil_geochemistry.py`
- `api/gee/mega_image_builder.py`
- `api/gee/mega_image_examples.py`
- `api/gee/parse_json.py`
- `api/geospatial/client.py`
- `api/geospatial/universal_finder.py`
- `api/llm/huggingface.py`
- `api/publication/apis/base.py`
- `api/publication/extractors/text_cleaner.py`
- `api/publication/fetcher.py`
- `api/sequence/ena/backfill.py`
- `api/sequence/ena/coordinate_extractor.py`
- `api/sequence/ena/coordinate_fallback.py`
- `api/sequence/ena/ena_enrichment_pipeline.py`
- `api/sequence/ena/example_usage.py`
- `api/sequence/ena/fetcher.py`
- `api/sequence/ena/finder.py`
- `api/sequence/ena/metadata.py`
- `api/sequence/ena/metadata_enrichment.py`
- `api/sequence/ena/metadata_fetcher.py`
- `api/sequence/ena/utils.py`
- `api/sequence/qiime/api.py`
- `api/sequence/qiime/execute_phylogenetic_metaanalysis.py`
- `api/sequence/qiime/execute_seqs_to_features.py`
- `api/sequence/qiime/phylogenetic_metaanalysis.py`
- `api/sequence/qiime/run.py`
- `cli/commands/discover.py`
- `cli/commands/enrich.py`
- `cli/commands/partition_by_method.py`
- `cli/commands/pipeline.py`
- `cli/commands/publication_enrichment.py`
- `config/config_schema.py`
- `config/gee_config_schema.py`
- `config/module_schema.py`
- `constants.py`
- `core/constants.py`
- `custom_tmp_config.py`
- `dashboard/config_server.py`
- `dashboard/data_viewer.py`
- `dashboard/server.py`
- `data/external/test.py`
- `downstream/diversity/beta/ordination.py`
- `downstream/diversity/geospatial.py`
- `downstream/diversity/phylogenetic.py`
- `downstream/ecological_insights_integration.py`
- `downstream/ecotype_stratification/__init__.py`
- `downstream/ecotype_stratification/ecotype_detection.py`
- `downstream/ecotype_stratification/niche_analysis.py`
- `downstream/ecotype_stratification/stratification_report.py`
- `downstream/functional/picrust2.py`
- `downstream/functional_biogeography/USAGE_EXAMPLES.py`
- `downstream/functional_biogeography/__init__.py`
- `downstream/functional_biogeography/conservation_analysis.py`
- `downstream/functional_biogeography/earth_engine_geology.py`
- `downstream/functional_biogeography/earth_engine_integration.py`
- `downstream/functional_biogeography/element_proxy.py`
- `downstream/functional_biogeography/functional_trait_mapping.py`
- `downstream/functional_biogeography/geologic_data.py`
- `downstream/functional_biogeography/metal_selection_pressure.py`
- `downstream/functional_biogeography/visualization.py`
- `downstream/gradient_analysis.py`
- `downstream/machine_learning/__init__.py`
- `downstream/machine_learning/config_generator.py`
- `downstream/machine_learning/constants.py`
- `downstream/machine_learning/ecotype_features.py`
- `downstream/machine_learning/feature_selection/core.py`
- `downstream/machine_learning/main.py`
- `downstream/machine_learning/ml_strategy_config.py`
- `downstream/machine_learning/ml_strategy_orchestrator.py`
- `downstream/machine_learning/modular_preprocessing.py`
- `downstream/machine_learning/nuclear_fuel_cycle/facility_taxa_reporter.py`
- `downstream/machine_learning/run_soil_models.py`
- `downstream/machine_learning/strategy_registry.py`
- `downstream/machine_learning/visualization/interpretable_plots.py`
- `downstream/machine_learning/workflows/feature_selection.py`
- `downstream/machine_learning/workflows/soil_prediction.py`
- `downstream/microgeography.py`
- `downstream/orchestrator.py`
- `downstream/qc/metadata_profiler.py`
- `downstream/statistical_analysis/variance_partitioning.py`
- `downstream/steps/analysis.py`
- `downstream/steps/backfill.py`
- `downstream/steps/enrichment_proxy_columns.py`
- `downstream/steps/ingestion.py`
- `downstream/steps/qc.py`
- `downstream/steps/synthesis.py`
- `downstream/temporal_dynamics.py`
- `downstream/test.py`
- `downstream/utils/adata_utils_dep.py`
- `downstream/utils/helpers.py`
- `downstream/utils/metadata.py`
- `downstream/visualization/INTEGRATION_INSTRUCTIONS.py`
- `downstream/visualization/integration_guide.py`
- `downstream/visualization/plotting.py`
- `downstream/visualization/quality_control_suite.py`
- `downstream/visualization/sample_maps.py`
- `downstream/visualization/sample_metadata.py`
- `downstream/workflow.py`
- `downstream/workflow_testing.py`
- `early_testing/adams_document_url_fetcher.py`
- `early_testing/extract_info_from_publications.py`
- `early_testing/extract_tables_from_pdf.py`
- `early_testing/find_ena_samples.py`
- `early_testing/metadata_analysis.py`
- `early_testing/parse_env_data_output.py`
- `early_testing/pdf_parser.py`
- `enrich/__init__.py`
- `enrich/cli.py`
- `enrich/local_enrich.py`
- `enrich/sources/__init__.py`
- `enrich/sources/epa_tri.py`
- `enrich/sources/openmeteo.py`
- `enrich/sources/openmeteo_health.py`
- `enrich/sources/soilgrids.py`
- `enrich/sources/usgs_mrds.py`
- `export_gee_enrichment.py`
- `metadata/constants.py`
- `metadata/file_workflow.py`
- `metadata/manager.py`
- `modules/diversity/beta/ordination.py`
- `modules/diversity/geospatial.py`
- `modules/diversity/phylogenetic.py`
- `modules/functional/picrust2.py`
- `modules/machine_learning/__init__.py`
- `modules/machine_learning/catboost/__init__.py`
- `modules/machine_learning/catboost/constants.py`
- `modules/machine_learning/catboost/feature_selection/core.py`
- `modules/machine_learning/catboost/utils/facility_taxa_reporter.py`
- `modules/machine_learning/catboost/workflows/__init__.py`
- `modules/machine_learning/catboost/workflows/soil_prediction.py`
- `pipeline_protocol_patch.py`
- `protocol_citation_db.py`
- `protocol_extractor.py`
- `qc/contamination.py`
- `qc/pipeline.py`
- `qc/validation/_metadata.py`
- `qc/validation/_samples.py`
- `qc/visualization/examples.py`
- `qc/visualization/main.py`
- `report/generate_report.py`
- `upstream/metadata/constants.py`
- `upstream/metadata/processor.py`
- `upstream/upstream.py`
- `utils/analysis.py`
- `utils/cache_manager.py`
- `utils/compositional.py`
- `utils/credential_utils.py`
- `utils/custom_tmp_config.py`
- `utils/metadata_utils/anndata_helpers.py`
- `utils/metadata_utils/manager.py`
- `utils/metadata_utils/pipeline.py`
- `utils/pandas/misc.py`
- `utils/publication_fetcher.py`
- `utils/sqlite_lock_monitor.py`
- `utils/ui/dashboard.py`
- `verify.py`
- `visualization/maps.py`
- `visualization/nfc.py`
- `visualization/statistics.py`

**primer / 16S QC** (590 modules)

- `__init__.py`
- `__main__.py`
- `api/api_loader.py`
- `api/concurrency_control.py`
- `api/ena/__init__.py`
- `api/ena/cached_fetcher.py`
- `api/ena/fetcher.py`
- `api/environmental_data/__init__.py`
- `api/environmental_data/arkin/__init__.py`
- `api/environmental_data/arkin/constants.py`
- `api/environmental_data/arkin/main.py`
- `api/environmental_data/arkin/utils.py`
- `api/environmental_data/gee/__init__.py`
- `api/environmental_data/gee/auth.py`
- `api/environmental_data/gee/batch_query.py`
- `api/environmental_data/gee/cache.py`
- `api/environmental_data/gee/cache_spatial.py`
- `api/environmental_data/gee/climate_apis.py`
- `api/environmental_data/gee/constants.py`
- `api/environmental_data/gee/dataset_apis.py`
- `api/environmental_data/gee/datasets.py`
- `api/environmental_data/gee/enrichment.py`
- `api/environmental_data/gee/enrichment_dedup.py`
- `api/environmental_data/gee/landcover_apis.py`
- `api/environmental_data/gee/mega_image.py`
- `api/environmental_data/gee/productivity_misc_apis.py`
- `api/environmental_data/gee/satellite_embeddings.py`
- `api/environmental_data/gee/terrain_soil_apis.py`
- `api/environmental_data/gee/timeseries_analysis.py`
- `api/environmental_data/gee/utils.py`
- `api/environmental_data/gee/vegetation_apis.py`
- `api/environmental_data/gee/water_apis.py`
- `api/environmental_data/gee/wrapper.py`
- `api/environmental_data/google/__init__.py`
- `api/environmental_data/google/arkin_env_agents.py`
- `api/environmental_data/google/coordinate_deduplicator.py`
- `api/environmental_data/nuclear_fuel_cycle/__init__.py`
- `api/environmental_data/nuclear_fuel_cycle/constants.py`
- `api/environmental_data/nuclear_fuel_cycle/main.py`
- `api/environmental_data/nuclear_fuel_cycle/tools/__init__.py`
- `api/environmental_data/nuclear_fuel_cycle/tools/_analogs.py`
- `api/environmental_data/nuclear_fuel_cycle/tools/_dnfsb.py`
- `api/environmental_data/nuclear_fuel_cycle/tools/_gem.py`
- `api/environmental_data/nuclear_fuel_cycle/tools/_geocode.py`
- `api/environmental_data/nuclear_fuel_cycle/tools/_iaea.py`
- `api/environmental_data/nuclear_fuel_cycle/tools/_jrc.py`
- `api/environmental_data/nuclear_fuel_cycle/tools/_mindat.py`
- `api/environmental_data/nuclear_fuel_cycle/tools/_nrc.py`
- `api/environmental_data/nuclear_fuel_cycle/tools/_wikidata.py`
- `api/environmental_data/nuclear_fuel_cycle/tools/_wna.py`
- `api/environmental_data/nuclear_fuel_cycle/utils.py`
- `api/environmental_data/other/__init__.py`
- `api/environmental_data/other/api_health_monitor.py`
- `api/environmental_data/other/constants.py`
- `api/environmental_data/other/geo_enrichment.py`
- `api/environmental_data/other/main.py`
- `api/environmental_data/other/monitoring_dashboard.py`
- `api/environmental_data/other/monitoring_dashboard_example.py`
- `api/environmental_data/other/tools/__init__.py`
- `api/environmental_data/other/tools/_alos_chili.py`
- `api/environmental_data/other/tools/_biosample_geolocation.py`
- `api/environmental_data/other/tools/_cams.py`
- `api/environmental_data/other/tools/_cmems.py`
- `api/environmental_data/other/tools/_cmibs_database.py`
- `api/environmental_data/other/tools/_cmmi_cmio.py`
- `api/environmental_data/other/tools/_cmmi_rock_geochemistry.py`
- `api/environmental_data/other/tools/_copernicus_cds.py`
- `api/environmental_data/other/tools/_csu_soil.py`
- `api/environmental_data/other/tools/_dynamic_world.py`
- `api/environmental_data/other/tools/_earth_mri.py`
- `api/environmental_data/other/tools/_earthchem.py`
- `api/environmental_data/other/tools/_emit_aerosol.py`
- `api/environmental_data/other/tools/_epa_npl_database.py`
- `api/environmental_data/other/tools/_epa_tri.py`
- `api/environmental_data/other/tools/_epa_tri_parquet.py`
- `api/environmental_data/other/tools/_expanded_data_sources.py`
- `api/environmental_data/other/tools/_gbif.py`
- `api/environmental_data/other/tools/_gee_async_export.py`
- `api/environmental_data/other/tools/_gee_mega_image.py`
- `api/environmental_data/other/tools/_gee_monitoring.py`
- `api/environmental_data/other/tools/_geochemical_proxy.py`
- `api/environmental_data/other/tools/_georoc_rocks_parquet.py`
- `api/environmental_data/other/tools/_geos_cf.py`
- `api/environmental_data/other/tools/_gesamp_fe.py`
- `api/environmental_data/other/tools/_glim_lithology.py`
- `api/environmental_data/other/tools/_global_power_plants.py`
- `api/environmental_data/other/tools/_google_earth_engine.py`
- `api/environmental_data/other/tools/_gvp_volcanoes.py`
- `api/environmental_data/other/tools/_gvp_volcanoes_parquet.py`
- `api/environmental_data/other/tools/_hydrosheds.py`
- `api/environmental_data/other/tools/_hydrosheds_mine_scoring.py`
- `api/environmental_data/other/tools/_hydrosheds_parquet.py`
- `api/environmental_data/other/tools/_hydrowaste.py`
- `api/environmental_data/other/tools/_icmm_mines.py`
- `api/environmental_data/other/tools/_inaturalist.py`
- `api/environmental_data/other/tools/_isric_wise_parquet.py`
- `api/environmental_data/other/tools/_meteostat.py`
- `api/environmental_data/other/tools/_mgnify.py`
- `api/environmental_data/other/tools/_mining_infrastructure.py`
- `api/environmental_data/other/tools/_nasa_earth_imagery.py`
- `api/environmental_data/other/tools/_nasa_earth_observatory.py`
- `api/environmental_data/other/tools/_nasa_eonet.py`
- `api/environmental_data/other/tools/_ngsa_geochem.py`
- `api/environmental_data/other/tools/_ngsa_geochem_parquet.py`
- `api/environmental_data/other/tools/_noaa.py`
- `api/environmental_data/other/tools/_noaa_cdo.py`
- `api/environmental_data/other/tools/_noaa_oisst.py`
- `api/environmental_data/other/tools/_noaa_oisst_raster.py`
- `api/environmental_data/other/tools/_nominatim.py`
- `api/environmental_data/other/tools/_nrel.py`
- `api/environmental_data/other/tools/_nure_database.py`
- `api/environmental_data/other/tools/_nure_database_parquet.py`
- `api/environmental_data/other/tools/_nws.py`
- `api/environmental_data/other/tools/_openaq.py`
- `api/environmental_data/other/tools/_openmeteo.py`
- `api/environmental_data/other/tools/_opentopography.py`
- `api/environmental_data/other/tools/_overpass.py`
- `api/environmental_data/other/tools/_proxy_columns_and_documentation.py`
- `api/environmental_data/other/tools/_radnet.py`
- `api/environmental_data/other/tools/_soil_geology_consolidated.py`
- `api/environmental_data/other/tools/_soilgrids_python.py`
- `api/environmental_data/other/tools/_tectonic_plates_parquet.py`
- `api/environmental_data/other/tools/_terraclimate.py`
- `api/environmental_data/other/tools/_unep_gems_water.py`
- `api/environmental_data/other/tools/_usgs.py`
- `api/environmental_data/other/tools/_usgs_cmibs_impl.py`
- `api/environmental_data/other/tools/_usgs_mrds.py`
- `api/environmental_data/other/tools/_usgs_ngs.py`
- `api/environmental_data/other/tools/_usgs_nure.py`
- `api/environmental_data/other/tools/_usgs_nure_impl.py`
- `api/environmental_data/other/tools/_usgs_water.py`
- `api/environmental_data/other/tools/_usgs_wqp.py`
- `api/environmental_data/other/tools/_worldclim.py`
- `api/environmental_data/other/tools/_wosis.py`
- `api/environmental_data/other/tools/base.py`
- `api/environmental_data/other/tools/build_ngsa_parquet.py`
- `api/environmental_data/other/tools/cache.py`
- `api/environmental_data/other/tools/cleanup_env_data.py`
- `api/environmental_data/other/tools/constants.py`
- `api/environmental_data/other/tools/coordinate_sorting_utils.py`
- `api/environmental_data/other/tools/file_cleanup_utils.py`
- `api/environmental_data/other/tools/noaa_oisst.py`
- `api/environmental_data/other/tools/parquet_spatial.py`
- `api/environmental_data/unused/gee-2.py`
- `api/environmental_data/unused/gee.py`
- `api/environmental_data/unused/gee_dep_01.py`
- `api/environmental_data/unused/test_all.py`
- `api/environmental_data/unused/test_google.py`
- `api/facility/nuclear/_analogs.py`
- `api/facility/nuclear/_dnfsb.py`
- `api/facility/nuclear/_gem.py`
- `api/facility/nuclear/_geocode.py`
- `api/facility/nuclear/_iaea.py`
- `api/facility/nuclear/_jrc.py`
- `api/facility/nuclear/_mindat.py`
- `api/facility/nuclear/_nrc.py`
- `api/facility/nuclear/_wikidata.py`
- `api/facility/nuclear/_wna.py`
- `api/facility/nuclear/nfc.py`
- `api/gee/arkin_env_agents.py`
- `api/gee/earth_engine_data_parser.py`
- `api/gee/gee_biome_mapper.py`
- `api/gee/gee_enrichment_optimized.py`
- `api/gee/gee_enrichment_pipeline.py`
- `api/gee/global_gee_datasets.py`
- `api/gee/mega_image_examples.py`
- `api/gee/parse_json.py`
- `api/geospatial/client.py`
- `api/geospatial/universal_finder.py`
- `api/llm/__init__.py`
- `api/llm/huggingface.py`
- `api/metrics_collector.py`
- `api/publication/apis/__init__.py`
- `api/publication/apis/arxiv.py`
- `api/publication/apis/base.py`
- `api/publication/apis/base_search.py`
- `api/publication/apis/bioarxiv.py`
- `api/publication/apis/core.py`
- `api/publication/apis/crossref.py`
- `api/publication/apis/datacite.py`
- `api/publication/apis/dimensions.py`
- `api/publication/apis/doaj.py`
- `api/publication/apis/europe_pmc.py`
- `api/publication/apis/ieee_xplore.py`
- `api/publication/apis/lens.py`
- `api/publication/apis/mendeley.py`
- `api/publication/apis/ncbi.py`
- `api/publication/apis/plos.py`
- `api/publication/apis/semantic_scholar.py`
- `api/publication/apis/springer_nature.py`
- `api/publication/apis/unpaywall.py`
- `api/publication/apis/zenodo.py`
- `api/publication/cache.py`
- `api/publication/extractors/llm_analyzer.py`
- `api/publication/extractors/pdf_parser.py`
- `api/publication/extractors/text_cleaner.py`
- `api/publication/fetcher.py`
- `api/qiime/execute.py`
- `api/sequence/ena/__init__.py`
- `api/sequence/ena/backfill.py`
- `api/sequence/ena/cache.py`
- `api/sequence/ena/constants.py`
- `api/sequence/ena/coordinate_extractor.py`
- `api/sequence/ena/coordinate_fallback.py`
- `api/sequence/ena/ena_enrichment_pipeline.py`
- `api/sequence/ena/example_usage.py`
- `api/sequence/ena/fetcher.py`
- `api/sequence/ena/finder.py`
- `api/sequence/ena/hierarchical_fetcher.py`
- `api/sequence/ena/metadata.py`
- `api/sequence/ena/metadata_enrichment.py`
- `api/sequence/ena/metadata_fetcher.py`
- `api/sequence/ena/pooled_samples.py`
- `api/sequence/ena/sample_parser.py`
- `api/sequence/ena/sequences.py`
- `api/sequence/ena/utils.py`
- `api/sequence/qiime/_seq_to_features_workflow_a.py`
- `api/sequence/qiime/api.py`
- `api/sequence/qiime/execute.py`
- `api/sequence/qiime/execute_phylogenetic_metaanalysis.py`
- `api/sequence/qiime/execute_seqs_to_features.py`
- `api/sequence/qiime/phylogenetic_metaanalysis.py`
- `api/sequence/qiime/run.py`
- `api/sequence/qiime/seqs_to_features.py`
- `api/sequence/qiime/workflow.py`
- `api/session_manager.py`
- `api/task_registry.py`
- `cli/__init__.py`
- `cli/__main__.py`
- `cli/commands/build_table.py`
- `cli/commands/enrich.py`
- `cli/commands/fetch.py`
- `cli/commands/full_pipeline.py`
- `cli/commands/infer_region.py`
- `cli/commands/partition_by_method.py`
- `cli/commands/pipeline.py`
- `cli/commands/primer_detect.py`
- `cli/commands/process.py`
- `cli/commands/publication_enrichment.py`
- `cli/commands/sieve.py`
- `cli/commands/upstream.py`
- `cli/commands/upstream_class.py`
- `cli/config.py`
- `cli/dashboard.py`
- `cli/region_handoff.py`
- `config/__init__.py`
- `config/config_schema.py`
- `config/gee_config_schema.py`
- `config/module_schema.py`
- `config.py`
- `config_server.py`
- `constants.py`
- `core/auto_tune.py`
- `core/biom_utils.py`
- `core/constants.py`
- `core/dir_utils.py`
- `core/faprotax.py`
- `core/io/anndata.py`
- `core/progress.py`
- `core/taxonomy.py`
- `core/validation.py`
- `dashboard/__init__.py`
- `dashboard/__main__.py`
- `dashboard/config_server.py`
- `dashboard/data_viewer.py`
- `dashboard/monitor.py`
- `dashboard/server.py`
- `data/external/test.py`
- `downstream/__init__.py`
- `downstream/asv_mag_mapping/__init__.py`
- `downstream/asv_mag_mapping/assignment_engine.py`
- `downstream/asv_mag_mapping/gtdb_client.py`
- `downstream/asv_mag_mapping/vsearch_wrapper.py`
- `downstream/dashboard_enhanced.py`
- `downstream/diversity/__init__.py`
- `downstream/diversity/alpha/alpha.py`
- `downstream/diversity/alpha/rarefaction.py`
- `downstream/diversity/alpha.py`
- `downstream/diversity/beta/dispersion.py`
- `downstream/diversity/beta/distance_matrix.py`
- `downstream/diversity/beta/ordination.py`
- `downstream/diversity/beta/plotting.py`
- `downstream/diversity/beta/statistical_tests.py`
- `downstream/diversity/clustering.py`
- `downstream/diversity/geospatial.py`
- `downstream/diversity/network.py`
- `downstream/diversity/phylogenetic.py`
- `downstream/diversity/rarefaction.py`
- `downstream/diversity/statistics.py`
- `downstream/diversity/variance.py`
- `downstream/ecological_insights_integration.py`
- `downstream/ecotype_stratification/stratification_report.py`
- `downstream/functional/faprotax.py`
- `downstream/functional/orchestrator.py`
- `downstream/functional/picrust2.py`
- `downstream/functional_annotation.py`
- `downstream/functional_biogeography/USAGE_EXAMPLES.py`
- `downstream/functional_biogeography/earth_engine_geology.py`
- `downstream/functional_biogeography/geologic_data.py`
- `downstream/functional_biogeography/jgi_database.py`
- `downstream/functional_biogeography/metal_selection_pressure.py`
- `downstream/functional_profiling/__init__.py`
- `downstream/functional_profiling/dram_parser.py`
- `downstream/functional_profiling/ko_matrix.py`
- `downstream/gradient_analysis.py`
- `downstream/longitudinal/analysis.py`
- `downstream/longitudinal/temporal.py`
- `downstream/longitudinal/visualization.py`
- `downstream/longitudinal/workflow.py`
- `downstream/longitudinal.py`
- `downstream/machine_learning/Project_Discovery_Dashboard.py`
- `downstream/machine_learning/__init__.py`
- `downstream/machine_learning/batch_control/__init__.py`
- `downstream/machine_learning/batch_control/batch_control.py`
- `downstream/machine_learning/batch_control/confounding.py`
- `downstream/machine_learning/batch_control/covariates.py`
- `downstream/machine_learning/config_generator.py`
- `downstream/machine_learning/constants.py`
- `downstream/machine_learning/feature_selection/__init__.py`
- `downstream/machine_learning/feature_selection/core.py`
- `downstream/machine_learning/feature_selection/methods.py`
- `downstream/machine_learning/feature_selection/reporting.py`
- `downstream/machine_learning/feature_selection/validation.py`
- `downstream/machine_learning/main.py`
- `downstream/machine_learning/meta_analysis.py`
- `downstream/machine_learning/ml_strategy_config.py`
- `downstream/machine_learning/ml_strategy_integration.py`
- `downstream/machine_learning/ml_strategy_orchestrator.py`
- `downstream/machine_learning/ml_strategy_validation.py`
- `downstream/machine_learning/modular_preprocessing.py`
- `downstream/machine_learning/nuclear_fuel_cycle/__init__.py`
- `downstream/machine_learning/nuclear_fuel_cycle/facility_taxa_reporter.py`
- `downstream/machine_learning/optuna/realtime_monitor.py`
- `downstream/machine_learning/run_soil_models.py`
- `downstream/machine_learning/strategy_registry.py`
- `downstream/machine_learning/utils.py`
- `downstream/machine_learning/validation/__init__.py`
- `downstream/machine_learning/validation/check_study_eligibility.py`
- `downstream/machine_learning/validation/overfitting_prevention.py`
- `downstream/machine_learning/validation/quality_audit.py`
- `downstream/machine_learning/validation/utils.py`
- `downstream/machine_learning/validation/validation.py`
- `downstream/machine_learning/visualization/__init__.py`
- `downstream/machine_learning/visualization/base_style.py`
- `downstream/machine_learning/visualization/batch_dependency.py`
- `downstream/machine_learning/visualization/evaluation_plots.py`
- `downstream/machine_learning/visualization/features.py`
- `downstream/machine_learning/visualization/interpretability_integration.py`
- `downstream/machine_learning/visualization/interpretable_plots.py`
- `downstream/machine_learning/visualization/shap_plots.py`
- `downstream/machine_learning/visualization/taxa_labels.py`
- `downstream/machine_learning/visualization/validation_plots.py`
- `downstream/machine_learning/visualization/visualization.py`
- `downstream/machine_learning/workflows/__init__.py`
- `downstream/machine_learning/workflows/feature_selection.py`
- `downstream/machine_learning/workflows/soil_prediction.py`
- `downstream/machine_learning/workflows/standard_ml.py`
- `downstream/microgeography.py`
- `downstream/networks/__init__.py`
- `downstream/networks/inference.py`
- `downstream/networks/visualization.py`
- `downstream/networks/workflow.py`
- `downstream/orchestrator.py`
- `downstream/pagels_lambda.py`
- `downstream/phylogenetic_signal.py`
- `downstream/preprocessing.py`
- `downstream/qc/decontamination.py`
- `downstream/qc/metadata_profiler.py`
- `downstream/statistical_analysis/differential_abundance.py`
- `downstream/statistical_analysis/variance_partitioning.py`
- `downstream/stats/batch/correction.py`
- `downstream/stats/batch/diagnostics.py`
- `downstream/stats/batch/visualization.py`
- `downstream/stats/batch/workflow.py`
- `downstream/stats/batch_correction.py`
- `downstream/stats/batch_effects.py`
- `downstream/stats/differential_abundance.py`
- `downstream/stats/effect_sizes.py`
- `downstream/stats/enhanced_stats.py`
- `downstream/stats/more_stats.py`
- `downstream/stats/multiple_testing.py`
- `downstream/stats/permutation_tests.py`
- `downstream/stats/power_analysis.py`
- `downstream/stats/top_features.py`
- `downstream/steps/analysis.py`
- `downstream/steps/backfill.py`
- `downstream/steps/enrichment_proxy_columns.py`
- `downstream/steps/ingestion.py`
- `downstream/steps/integration_orchestration.py`
- `downstream/steps/phylogenetic_signal_step.py`
- `downstream/steps/preprocessing.py`
- `downstream/steps/qc.py`
- `downstream/steps/synthesis.py`
- `downstream/temporal_dynamics.py`
- `downstream/test.py`
- `downstream/utils/__init__.py`
- `downstream/utils/adata_biology.py`
- `downstream/utils/adata_utils_dep.py`
- `downstream/utils/helpers.py`
- `downstream/utils/metadata.py`
- `downstream/utils/performance_optimizer.py`
- `downstream/utils/reporting.py`
- `downstream/utils/tree_handler.py`
- `downstream/validation/measured_metals.py`
- `downstream/validation/metatranscriptome_mapping.py`
- `downstream/visualization/INTEGRATION_INSTRUCTIONS.py`
- `downstream/visualization/__init__.py`
- `downstream/visualization/dashboards.py`
- `downstream/visualization/feature_plots.py`
- `downstream/visualization/figure_handler.py`
- `downstream/visualization/integration_guide.py`
- `downstream/visualization/ml_metrics.py`
- `downstream/visualization/orchestrator.py`
- `downstream/visualization/plotting.py`
- `downstream/visualization/qc.py`
- `downstream/visualization/quality_control_suite.py`
- `downstream/visualization/result_export.py`
- `downstream/visualization/sample_maps.py`
- `downstream/visualization/sample_metadata.py`
- `downstream/visualization/volcano_plots.py`
- `downstream/workflow.py`
- `downstream/workflow_testing.py`
- `early_testing/adams_document_url_fetcher.py`
- `early_testing/extract_info_from_publications.py`
- `early_testing/extract_tables_from_pdf.py`
- `early_testing/find_ena_samples.py`
- `early_testing/metadata_analysis.py`
- `enrich/cli.py`
- `enrich/sources/epa_tri.py`
- `enrich/sources/openmeteo.py`
- `enrich/sources/openmeteo_health.py`
- `enrich/sources/soilgrids.py`
- `enrich/sources/usgs_mrds.py`
- `export_gee_enrichment.py`
- `infer/generate_dataset_report.py`
- `infer/infer_region.py`
- `logger.py`
- `metadata/constants.py`
- `metadata/enrichment.py`
- `metadata/file_workflow.py`
- `metadata/manager.py`
- `modules/diversity/__init__.py`
- `modules/diversity/alpha/alpha.py`
- `modules/diversity/alpha/rarefaction.py`
- `modules/diversity/alpha.py`
- `modules/diversity/beta/dispersion.py`
- `modules/diversity/beta/distance_matrix.py`
- `modules/diversity/beta/ordination.py`
- `modules/diversity/beta/plotting.py`
- `modules/diversity/beta/statistical_tests.py`
- `modules/diversity/clustering.py`
- `modules/diversity/geospatial.py`
- `modules/diversity/network.py`
- `modules/diversity/phylogenetic.py`
- `modules/diversity/rarefaction.py`
- `modules/diversity/statistics.py`
- `modules/diversity/variance.py`
- `modules/functional/faprotax.py`
- `modules/functional/picrust2.py`
- `modules/longitudinal/analysis.py`
- `modules/longitudinal/temporal.py`
- `modules/longitudinal/visualization.py`
- `modules/longitudinal/workflow.py`
- `modules/machine_learning/__init__.py`
- `modules/machine_learning/catboost/__init__.py`
- `modules/machine_learning/catboost/batch_control/__init__.py`
- `modules/machine_learning/catboost/batch_control/batch_control.py`
- `modules/machine_learning/catboost/batch_control/confounding.py`
- `modules/machine_learning/catboost/batch_control/covariates.py`
- `modules/machine_learning/catboost/constants.py`
- `modules/machine_learning/catboost/feature_selection/__init__.py`
- `modules/machine_learning/catboost/feature_selection/core.py`
- `modules/machine_learning/catboost/feature_selection/methods.py`
- `modules/machine_learning/catboost/feature_selection/reporting.py`
- `modules/machine_learning/catboost/feature_selection/validation.py`
- `modules/machine_learning/catboost/utils/__init__.py`
- `modules/machine_learning/catboost/utils/facility_taxa_reporter.py`
- `modules/machine_learning/catboost/utils/utils.py`
- `modules/machine_learning/catboost/validation/__init__.py`
- `modules/machine_learning/catboost/validation/audit.py`
- `modules/machine_learning/catboost/validation/lopo_cv.py`
- `modules/machine_learning/catboost/validation/overfitting.py`
- `modules/machine_learning/catboost/validation/shuffle.py`
- `modules/machine_learning/catboost/workflows/__init__.py`
- `modules/machine_learning/catboost/workflows/feature_selection.py`
- `modules/machine_learning/catboost/workflows/meta_analysis.py`
- `modules/machine_learning/catboost/workflows/soil_prediction.py`
- `modules/machine_learning/catboost/workflows/standard_analysis.py`
- `modules/networks/__init__.py`
- `modules/networks/inference.py`
- `modules/networks/visualization.py`
- `modules/networks/workflow.py`
- `modules/statistics/batch_correction/conqur.py`
- `patch_partition.py`
- `pipeline_protocol_patch.py`
- `primer_db.py`
- `protocol_citation_db.py`
- `protocol_extractor.py`
- `qc/__init__.py`
- `qc/contamination.py`
- `qc/pipeline.py`
- `qc/primer_qc.py`
- `qc/validation/__init__.py`
- `qc/validation/_metadata.py`
- `qc/validation/_samples.py`
- `qc/validation/main.py`
- `qc/visualization/__init__.py`
- `qc/visualization/examples.py`
- `qc/visualization/main.py`
- `report/generate_report.py`
- `tests/__init__.py`
- `tests/test_anndata_migration.py`
- `tests/test_module_compat_layers.py`
- `tests/test_phase1_batch2.py`
- `tests/test_phase1_batch3.py`
- `tests/test_phase1_batch4.py`
- `tests/test_phase1_moves.py`
- `upstream/cli.py`
- `upstream/metadata/cache.py`
- `upstream/metadata/constants.py`
- `upstream/metadata/partition.py`
- `upstream/metadata/processor.py`
- `upstream/sequences/__init__.py`
- `upstream/sequences/analysis.py`
- `upstream/sequences/primers/__init__.py`
- `upstream/sequences/primers/probebase.py`
- `upstream/sequences/probebase.py`
- `upstream/sequences/processing.py`
- `upstream/sequences/tools/__init__.py`
- `upstream/sequences/tools/constants.py`
- `upstream/sequences/tools/cutadapt.py`
- `upstream/sequences/tools/fastqc.py`
- `upstream/sequences/tools/seqkit.py`
- `upstream/sequences/utils.py`
- `upstream/upstream.py`
- `utils/amplicon/constants.py`
- `utils/amplicon/misc.py`
- `utils/analysis.py`
- `utils/anndata/__Init__.py`
- `utils/anndata/misc.py`
- `utils/auto_tune.py`
- `utils/biom_utils.py`
- `utils/cache_manager.py`
- `utils/compositional.py`
- `utils/config.py`
- `utils/constants.py`
- `utils/data.py`
- `utils/dir_utils.py`
- `utils/faprotax.py`
- `utils/io/anndata.py`
- `utils/io/placeholder.py`
- `utils/logger.py`
- `utils/logging.py`
- `utils/metadata_utils/anndata_helpers.py`
- `utils/metadata_utils/manager.py`
- `utils/metadata_utils/pipeline.py`
- `utils/monitoring.py`
- `utils/pandas/__init__.py`
- `utils/pandas/misc.py`
- `utils/plotting_limits.py`
- `utils/progress.py`
- `utils/publication_fetcher.py`
- `utils/sqlite_lock_monitor.py`
- `utils/taxonomy.py`
- `utils/ui/dashboard.py`
- `utils/ui/logger.py`
- `utils/ui/progress.py`
- `utils/validation.py`
- `verify.py`
- `visualization/__init__.py`
- `visualization/_machine_learning.py`
- `visualization/alpha_diversity.py`
- `visualization/beta_diversity.py`
- `visualization/machine_learning/__init__.py`
- `visualization/machine_learning/batch_dependency.py`
- `visualization/machine_learning/evaluation.py`
- `visualization/machine_learning/features.py`
- `visualization/machine_learning/shap.py`
- `visualization/machine_learning/strategy_comparison.py`
- `visualization/machine_learning/style.py`
- `visualization/machine_learning/taxa_labels.py`
- `visualization/machine_learning/validation.py`
- `visualization/maps.py`
- `visualization/metadata.py`
- `visualization/nfc.py`
- `visualization/nuclear_fuel_cycle/main.py`
- `visualization/sequences/placeholder.py`
- `visualization/statistics.py`
- `visualization/utils/__init__.py`
- `visualization/utils/utils.py`

**metadata / protocols** (298 modules)

- `__init__.py`
- `api/api_loader.py`
- `api/ena/ena_cache.py`
- `api/ena/fetcher.py`
- `api/environmental_data/arkin/main.py`
- `api/environmental_data/gee/dataset_apis.py`
- `api/environmental_data/gee/enrichment.py`
- `api/environmental_data/gee/mega_image.py`
- `api/environmental_data/gee/satellite_embeddings.py`
- `api/environmental_data/gee/terrain_soil_apis.py`
- `api/environmental_data/gee/utils.py`
- `api/environmental_data/google/arkin_env_agents.py`
- `api/environmental_data/nuclear_fuel_cycle/main.py`
- `api/environmental_data/other/main.py`
- `api/environmental_data/other/tools/__init__.py`
- `api/environmental_data/other/tools/_biosample_geolocation.py`
- `api/environmental_data/other/tools/_cmmi_rock_geochemistry.py`
- `api/environmental_data/other/tools/_dynamic_world.py`
- `api/environmental_data/other/tools/_epa_npl.py`
- `api/environmental_data/other/tools/_epa_npl_database.py`
- `api/environmental_data/other/tools/_epa_tri_parquet.py`
- `api/environmental_data/other/tools/_gbif.py`
- `api/environmental_data/other/tools/_gee_mega_image.py`
- `api/environmental_data/other/tools/_georoc_rocks_parquet.py`
- `api/environmental_data/other/tools/_google_satellite_embeddings.py`
- `api/environmental_data/other/tools/_gvp_volcanoes_parquet.py`
- `api/environmental_data/other/tools/_hydrosheds_mine_scoring.py`
- `api/environmental_data/other/tools/_hydrosheds_parquet.py`
- `api/environmental_data/other/tools/_inaturalist.py`
- `api/environmental_data/other/tools/_isric_wise_parquet.py`
- `api/environmental_data/other/tools/_lucas_topsoil.py`
- `api/environmental_data/other/tools/_mgnify.py`
- `api/environmental_data/other/tools/_nasa_earth_imagery.py`
- `api/environmental_data/other/tools/_nasa_earth_observatory.py`
- `api/environmental_data/other/tools/_ngsa_geochem.py`
- `api/environmental_data/other/tools/_ngsa_geochem_parquet.py`
- `api/environmental_data/other/tools/_nominatim.py`
- `api/environmental_data/other/tools/_nrel.py`
- `api/environmental_data/other/tools/_nure_database_parquet.py`
- `api/environmental_data/other/tools/_nws.py`
- `api/environmental_data/other/tools/_proxy_columns_and_documentation.py`
- `api/environmental_data/other/tools/_tectonic_plates_parquet.py`
- `api/environmental_data/other/tools/_terraclimate.py`
- `api/environmental_data/other/tools/_unep_gems_water.py`
- `api/environmental_data/other/tools/_usgs_mrds.py`
- `api/environmental_data/other/tools/_usgs_wqp.py`
- `api/environmental_data/other/tools/cache.py`
- `api/environmental_data/other/tools/constants.py`
- `api/environmental_data/other/tools/noaa_oisst.py`
- `api/environmental_data/unused/gee.py`
- `api/environmental_data/unused/gee_dep_01.py`
- `api/facility/nuclear/nfc.py`
- `api/gee/arkin_env_agents.py`
- `api/gee/async_batch_exporter.py`
- `api/gee/earth_engine_data_parser.py`
- `api/gee/gee_biome_mapper.py`
- `api/gee/gee_enrichment_optimized.py`
- `api/gee/gee_enrichment_pipeline.py`
- `api/gee/global_gee_datasets.py`
- `api/gee/isdasoil_geochemistry.py`
- `api/gee/mega_image_builder.py`
- `api/gee/mega_image_examples.py`
- `api/gee/parse_json.py`
- `api/geospatial/universal_finder.py`
- `api/publication/apis/base.py`
- `api/publication/apis/ncbi.py`
- `api/publication/apis/zenodo.py`
- `api/publication/cache.py`
- `api/publication/extractors/llm_analyzer.py`
- `api/publication/extractors/text_cleaner.py`
- `api/publication/fetcher.py`
- `api/sequence/ena/__init__.py`
- `api/sequence/ena/backfill.py`
- `api/sequence/ena/cache.py`
- `api/sequence/ena/constants.py`
- `api/sequence/ena/coordinate_extractor.py`
- `api/sequence/ena/coordinate_fallback.py`
- `api/sequence/ena/ena_enrichment_pipeline.py`
- `api/sequence/ena/example_usage.py`
- `api/sequence/ena/fetcher.py`
- `api/sequence/ena/finder.py`
- `api/sequence/ena/hierarchical_fetcher.py`
- `api/sequence/ena/metadata.py`
- `api/sequence/ena/metadata_enrichment.py`
- `api/sequence/ena/metadata_fetcher.py`
- `api/sequence/ena/pooled_samples.py`
- `api/sequence/ena/quality_metrics.py`
- `api/sequence/ena/sample_parser.py`
- `api/sequence/ena/sequences.py`
- `api/sequence/ena/utils.py`
- `api/sequence/qiime/_seq_to_features_workflow_a.py`
- `api/sequence/qiime/api.py`
- `api/sequence/qiime/execute_seqs_to_features.py`
- `api/sequence/qiime/phylogenetic_metaanalysis.py`
- `api/sequence/qiime/run.py`
- `api/sequence/qiime/seqs_to_features.py`
- `api/sequence/qiime/workflow.py`
- `cli/commands/build_table.py`
- `cli/commands/discover.py`
- `cli/commands/enrich.py`
- `cli/commands/partition_by_method.py`
- `cli/commands/pipeline.py`
- `cli/commands/primer_detect.py`
- `cli/commands/publication_enrichment.py`
- `cli/commands/upstream.py`
- `config/config_schema.py`
- `config/module_schema.py`
- `config_server.py`
- `constants.py`
- `core/dir_utils.py`
- `core/faprotax.py`
- `core/io/anndata.py`
- `dashboard/config_server.py`
- `dashboard/monitor.py`
- `downstream/__init__.py`
- `downstream/asv_mag_mapping/gtdb_client.py`
- `downstream/diversity/__init__.py`
- `downstream/diversity/alpha/__init__.py`
- `downstream/diversity/alpha/alpha.py`
- `downstream/diversity/alpha/rarefaction.py`
- `downstream/diversity/alpha.py`
- `downstream/diversity/beta/__init__.py`
- `downstream/diversity/beta/distance_matrix.py`
- `downstream/diversity/beta/ordination.py`
- `downstream/diversity/beta/plotting.py`
- `downstream/diversity/beta/statistical_tests.py`
- `downstream/diversity/rarefaction.py`
- `downstream/diversity/statistics.py`
- `downstream/ecological_insights_integration.py`
- `downstream/ecotype_stratification/ecotype_detection.py`
- `downstream/ecotype_stratification/niche_analysis.py`
- `downstream/ecotype_stratification/stratification_report.py`
- `downstream/functional/orchestrator.py`
- `downstream/functional/picrust2.py`
- `downstream/functional_annotation.py`
- `downstream/functional_biogeography/USAGE_EXAMPLES.py`
- `downstream/functional_biogeography/__init__.py`
- `downstream/functional_biogeography/conservation_analysis.py`
- `downstream/functional_biogeography/element_proxy.py`
- `downstream/functional_biogeography/functional_trait_mapping.py`
- `downstream/functional_biogeography/metal_selection_pressure.py`
- `downstream/functional_biogeography/visualization.py`
- `downstream/gradient_analysis.py`
- `downstream/longitudinal/analysis.py`
- `downstream/longitudinal.py`
- `downstream/machine_learning/batch_control/batch_control.py`
- `downstream/machine_learning/batch_control/confounding.py`
- `downstream/machine_learning/batch_control/covariates.py`
- `downstream/machine_learning/config_generator.py`
- `downstream/machine_learning/constants.py`
- `downstream/machine_learning/feature_selection/core.py`
- `downstream/machine_learning/feature_selection/validation.py`
- `downstream/machine_learning/main.py`
- `downstream/machine_learning/ml_strategy_config.py`
- `downstream/machine_learning/ml_strategy_integration.py`
- `downstream/machine_learning/ml_strategy_orchestrator.py`
- `downstream/machine_learning/modular_preprocessing.py`
- `downstream/machine_learning/optuna/realtime_monitor.py`
- `downstream/machine_learning/run_soil_models.py`
- `downstream/machine_learning/strategy_registry.py`
- `downstream/machine_learning/utils.py`
- `downstream/machine_learning/validation/check_study_eligibility.py`
- `downstream/machine_learning/visualization/interpretability_integration.py`
- `downstream/machine_learning/visualization/interpretable_plots.py`
- `downstream/machine_learning/visualization/visualization.py`
- `downstream/machine_learning/workflows/feature_selection.py`
- `downstream/machine_learning/workflows/soil_prediction.py`
- `downstream/microgeography.py`
- `downstream/orchestrator.py`
- `downstream/phylogenetic_signal.py`
- `downstream/qc/__init__.py`
- `downstream/qc/decontamination.py`
- `downstream/qc/metadata_profiler.py`
- `downstream/statistical_analysis/differential_abundance.py`
- `downstream/statistical_analysis/variance_partitioning.py`
- `downstream/stats/batch/correction.py`
- `downstream/stats/batch_correction.py`
- `downstream/stats/batch_effects.py`
- `downstream/stats/differential_abundance.py`
- `downstream/stats/enhanced_stats.py`
- `downstream/stats/more_stats.py`
- `downstream/stats/permutation_tests.py`
- `downstream/steps/__init__.py`
- `downstream/steps/analysis.py`
- `downstream/steps/backfill.py`
- `downstream/steps/enrichment_proxy_columns.py`
- `downstream/steps/ingestion.py`
- `downstream/steps/integration_orchestration.py`
- `downstream/steps/preprocessing.py`
- `downstream/steps/qc.py`
- `downstream/steps/synthesis.py`
- `downstream/test.py`
- `downstream/utils/__init__.py`
- `downstream/utils/adata_biology.py`
- `downstream/utils/adata_utils_dep.py`
- `downstream/utils/helpers.py`
- `downstream/utils/metadata.py`
- `downstream/visualization/INTEGRATION_INSTRUCTIONS.py`
- `downstream/visualization/__init__.py`
- `downstream/visualization/integration_guide.py`
- `downstream/visualization/orchestrator.py`
- `downstream/visualization/plotting.py`
- `downstream/visualization/quality_control_suite.py`
- `downstream/visualization/result_export.py`
- `downstream/visualization/sample_maps.py`
- `downstream/visualization/sample_metadata.py`
- `downstream/workflow.py`
- `downstream/workflow_testing.py`
- `early_testing/adams_document_url_fetcher.py`
- `early_testing/extract_tables_from_pdf.py`
- `early_testing/find_ena_samples.py`
- `early_testing/metadata_analysis.py`
- `enrich/cli.py`
- `enrich/sources/__init__.py`
- `enrich/sources/epa_tri.py`
- `enrich/sources/openmeteo.py`
- `enrich/sources/openmeteo_health.py`
- `enrich/sources/soilgrids.py`
- `enrich/sources/usgs_mrds.py`
- `export_gee_enrichment.py`
- `metadata/__init__.py`
- `metadata/constants.py`
- `metadata/enrichment.py`
- `metadata/file_workflow.py`
- `metadata/manager.py`
- `modules/diversity/__init__.py`
- `modules/diversity/alpha/__init__.py`
- `modules/diversity/alpha/alpha.py`
- `modules/diversity/alpha/rarefaction.py`
- `modules/diversity/alpha.py`
- `modules/diversity/beta/__init__.py`
- `modules/diversity/beta/distance_matrix.py`
- `modules/diversity/beta/ordination.py`
- `modules/diversity/beta/plotting.py`
- `modules/diversity/beta/statistical_tests.py`
- `modules/diversity/rarefaction.py`
- `modules/diversity/statistics.py`
- `modules/longitudinal/analysis.py`
- `modules/machine_learning/__init__.py`
- `modules/machine_learning/catboost/__init__.py`
- `modules/machine_learning/catboost/batch_control/covariates.py`
- `modules/machine_learning/catboost/constants.py`
- `modules/machine_learning/catboost/feature_selection/core.py`
- `modules/machine_learning/catboost/feature_selection/validation.py`
- `modules/machine_learning/catboost/utils/utils.py`
- `modules/machine_learning/catboost/validation/audit.py`
- `modules/machine_learning/catboost/workflows/feature_selection.py`
- `modules/machine_learning/catboost/workflows/soil_prediction.py`
- `patch_partition.py`
- `pipeline_protocol_patch.py`
- `protocol_citation_db.py`
- `protocol_extractor.py`
- `qc/__init__.py`
- `qc/contamination.py`
- `qc/pipeline.py`
- `qc/validation/__init__.py`
- `qc/validation/_metadata.py`
- `qc/validation/_samples.py`
- `qc/validation/main.py`
- `qc/visualization/examples.py`
- `qc/visualization/main.py`
- `report/generate_report.py`
- `test_running_ml.py`
- `tests/test_anndata_migration.py`
- `upstream/cli.py`
- `upstream/metadata/cache.py`
- `upstream/metadata/constants.py`
- `upstream/metadata/partition.py`
- `upstream/metadata/processor.py`
- `upstream/sequences/analysis.py`
- `upstream/sequences/processing.py`
- `upstream/upstream.py`
- `utils/analysis.py`
- `utils/compositional.py`
- `utils/credential_utils.py`
- `utils/data.py`
- `utils/faprotax.py`
- `utils/io/__init__.py`
- `utils/io/anndata.py`
- `utils/io/placeholder.py`
- `utils/io/sequences.py`
- `utils/metadata_utils/__init__.py`
- `utils/metadata_utils/anndata_helpers.py`
- `utils/metadata_utils/manager.py`
- `utils/metadata_utils/pipeline.py`
- `utils/pandas/__init__.py`
- `utils/pandas/misc.py`
- `utils/publication_fetcher.py`
- `utils/ui/dashboard.py`
- `verify.py`
- `visualization/__init__.py`
- `visualization/alpha_diversity.py`
- `visualization/beta_diversity.py`
- `visualization/machine_learning/strategy_comparison.py`
- `visualization/maps.py`
- `visualization/metadata.py`
- `visualization/nfc.py`
- `visualization/utils/utils.py`

