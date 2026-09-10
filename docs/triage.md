# workflow_16s triage (draft)

Heuristic classification of 684 modules into ampliconflow layers, with
duplicate detection. Source: workflow_16s/src/workflow_16s @ de25d93.
Status column is a first pass; deep reads refine the adopt list.

## Layer totals

| layer | modules | bytes | suggested status |
|---|---:|---:|---|
| enrich | 207 | 2411779 | later |
| downstream | 235 | 2389127 | later |
| sources | 21 | 330551 | review |
| qc | 25 | 318285 | adopt |
| utils | 42 | 255534 | adapt |
| drop | 20 | 250851 | drop |
| viz | 23 | 238589 | later |
| cli | 22 | 211312 | adapt |
| config | 6 | 169801 | adapt |
| engines | 10 | 149742 | later |
| report | 7 | 149561 | later |
| unclassified | 32 | 144834 | review |
| metadata | 10 | 135639 | adapt |
| core | 9 | 78751 | adapt |
| pipeline | 3 | 29696 | adapt |
| tests | 11 | 9983 | n/a |
| data | 1 | 1548 | data |

## Identical-content duplicate groups

- 23 copies: `api/__init__.py`, `api/environmental/__init__.py`, `api/facility/__init__.py`, `api/facility/nuclear/__init__.py`, `api/gee/__init__.py`, `api/geospatial/__init__.py`, `api/metadata/__init__.py`, `api/publication/__init__.py`, `api/publication/extractors/__init__.py`, `api/sequence/__init__.py`, `api/sequence/qiime/__init__.py`, `api/usgs/__init__.py`, `cli/commands/__init__.py`, `defaults.py`, `modules/__init__.py`, `modules/statistics/__init__.py`, `modules/statistics/batch_correction/__init__.py`, `upstream/__init__.py`, `upstream/metadata/__init__.py`, `utils/__init__.py`, `utils/amplicon/__init__.py`, `utils/defaults.py`, `visualization/sequences/__init__.py`
- 2 copies: `custom_tmp_config.py`, `utils/custom_tmp_config.py`
- 2 copies: `downstream/diversity/__init__.py`, `modules/diversity/__init__.py`
- 2 copies: `downstream/diversity/alpha/__init__.py`, `modules/diversity/alpha/__init__.py`
- 2 copies: `downstream/diversity/alpha/alpha.py`, `modules/diversity/alpha/alpha.py`
- 2 copies: `downstream/diversity/alpha/rarefaction.py`, `modules/diversity/alpha/rarefaction.py`
- 2 copies: `downstream/diversity/alpha.py`, `modules/diversity/alpha.py`
- 2 copies: `downstream/diversity/beta/__init__.py`, `modules/diversity/beta/__init__.py`
- 2 copies: `downstream/diversity/beta/dispersion.py`, `modules/diversity/beta/dispersion.py`
- 2 copies: `downstream/diversity/beta/plotting.py`, `modules/diversity/beta/plotting.py`
- 2 copies: `downstream/diversity/clustering.py`, `modules/diversity/clustering.py`
- 2 copies: `downstream/diversity/geospatial.py`, `modules/diversity/geospatial.py`
- 2 copies: `downstream/diversity/network.py`, `modules/diversity/network.py`
- 2 copies: `downstream/diversity/phylogenetic.py`, `modules/diversity/phylogenetic.py`
- 2 copies: `downstream/diversity/rarefaction.py`, `modules/diversity/rarefaction.py`
- 2 copies: `downstream/diversity/statistics.py`, `modules/diversity/statistics.py`
- 2 copies: `downstream/diversity/variance.py`, `modules/diversity/variance.py`
- 2 copies: `downstream/functional/__init__.py`, `modules/functional/__init__.py`
- 2 copies: `downstream/functional/faprotax.py`, `modules/functional/faprotax.py`
- 2 copies: `downstream/longitudinal/__init__.py`, `modules/longitudinal/__init__.py`
- 2 copies: `downstream/longitudinal/analysis.py`, `modules/longitudinal/analysis.py`
- 2 copies: `downstream/longitudinal/temporal.py`, `modules/longitudinal/temporal.py`
- 2 copies: `downstream/longitudinal/visualization.py`, `modules/longitudinal/visualization.py`
- 2 copies: `downstream/longitudinal/workflow.py`, `modules/longitudinal/workflow.py`
- 2 copies: `downstream/machine_learning/feature_selection/__init__.py`, `modules/machine_learning/catboost/feature_selection/__init__.py`
- 2 copies: `downstream/machine_learning/nuclear_fuel_cycle/facility_taxa_reporter.py`, `modules/machine_learning/catboost/utils/facility_taxa_reporter.py`
- 2 copies: `downstream/networks/__init__.py`, `modules/networks/__init__.py`
- 2 copies: `downstream/networks/inference.py`, `modules/networks/inference.py`
- 2 copies: `downstream/networks/visualization.py`, `modules/networks/visualization.py`
- 2 copies: `downstream/networks/workflow.py`, `modules/networks/workflow.py`

## Same-basename groups (possible forks)

- `__init__.py`: `__init__.py`, `api/__init__.py`, `api/ena/__init__.py`, `api/environmental/__init__.py`, `api/environmental_data/__init__.py`, `api/environmental_data/arkin/__init__.py`, `api/environmental_data/gee/__init__.py`, `api/environmental_data/google/__init__.py`, `api/environmental_data/nuclear_fuel_cycle/__init__.py`, `api/environmental_data/nuclear_fuel_cycle/tools/__init__.py`, `api/environmental_data/other/__init__.py`, `api/environmental_data/other/tools/__init__.py`, `api/facility/__init__.py`, `api/facility/nuclear/__init__.py`, `api/gee/__init__.py`, `api/geospatial/__init__.py`, `api/llm/__init__.py`, `api/metadata/__init__.py`, `api/nuclear_fuel_cycle/__init__.py`, `api/publication/__init__.py`, `api/publication/apis/__init__.py`, `api/publication/extractors/__init__.py`, `api/qiime/__init__.py`, `api/sequence/__init__.py`, `api/sequence/ena/__init__.py`, `api/sequence/qiime/__init__.py`, `api/usgs/__init__.py`, `cli/__init__.py`, `cli/commands/__init__.py`, `config/__init__.py`, `dashboard/__init__.py`, `downstream/__init__.py`, `downstream/asv_mag_mapping/__init__.py`, `downstream/diversity/__init__.py`, `downstream/diversity/alpha/__init__.py`, `downstream/diversity/beta/__init__.py`, `downstream/ecotype_stratification/__init__.py`, `downstream/functional/__init__.py`, `downstream/functional_biogeography/__init__.py`, `downstream/functional_profiling/__init__.py`, `downstream/longitudinal/__init__.py`, `downstream/machine_learning/__init__.py`, `downstream/machine_learning/batch_control/__init__.py`, `downstream/machine_learning/feature_selection/__init__.py`, `downstream/machine_learning/nuclear_fuel_cycle/__init__.py`, `downstream/machine_learning/validation/__init__.py`, `downstream/machine_learning/visualization/__init__.py`, `downstream/machine_learning/workflows/__init__.py`, `downstream/networks/__init__.py`, `downstream/qc/__init__.py`, `downstream/statistical_analysis/__init__.py`, `downstream/stats/__init__.py`, `downstream/stats/batch/__init__.py`, `downstream/steps/__init__.py`, `downstream/utils/__init__.py`, `downstream/validation/__init__.py`, `downstream/visualization/__init__.py`, `enrich/__init__.py`, `enrich/sources/__init__.py`, `metadata/__init__.py`, `modules/__init__.py`, `modules/diversity/__init__.py`, `modules/diversity/alpha/__init__.py`, `modules/diversity/beta/__init__.py`, `modules/functional/__init__.py`, `modules/longitudinal/__init__.py`, `modules/machine_learning/__init__.py`, `modules/machine_learning/catboost/__init__.py`, `modules/machine_learning/catboost/batch_control/__init__.py`, `modules/machine_learning/catboost/feature_selection/__init__.py`, `modules/machine_learning/catboost/utils/__init__.py`, `modules/machine_learning/catboost/validation/__init__.py`, `modules/machine_learning/catboost/workflows/__init__.py`, `modules/networks/__init__.py`, `modules/statistics/__init__.py`, `modules/statistics/batch_correction/__init__.py`, `qc/__init__.py`, `qc/validation/__init__.py`, `qc/visualization/__init__.py`, `tests/__init__.py`, `upstream/__init__.py`, `upstream/metadata/__init__.py`, `upstream/sequences/__init__.py`, `upstream/sequences/primers/__init__.py`, `upstream/sequences/tools/__init__.py`, `utils/__init__.py`, `utils/amplicon/__init__.py`, `utils/io/__init__.py`, `utils/metadata_utils/__init__.py`, `utils/pandas/__init__.py`, `visualization/__init__.py`, `visualization/machine_learning/__init__.py`, `visualization/sequences/__init__.py`, `visualization/utils/__init__.py`
- `__main__.py`: `__main__.py`, `cli/__main__.py`, `dashboard/__main__.py`
- `_analogs.py`: `api/environmental_data/nuclear_fuel_cycle/tools/_analogs.py`, `api/facility/nuclear/_analogs.py`
- `_dnfsb.py`: `api/environmental_data/nuclear_fuel_cycle/tools/_dnfsb.py`, `api/facility/nuclear/_dnfsb.py`
- `_gem.py`: `api/environmental_data/nuclear_fuel_cycle/tools/_gem.py`, `api/facility/nuclear/_gem.py`
- `_geocode.py`: `api/environmental_data/nuclear_fuel_cycle/tools/_geocode.py`, `api/facility/nuclear/_geocode.py`
- `_iaea.py`: `api/environmental_data/nuclear_fuel_cycle/tools/_iaea.py`, `api/facility/nuclear/_iaea.py`
- `_jrc.py`: `api/environmental_data/nuclear_fuel_cycle/tools/_jrc.py`, `api/facility/nuclear/_jrc.py`
- `_mindat.py`: `api/environmental_data/nuclear_fuel_cycle/tools/_mindat.py`, `api/facility/nuclear/_mindat.py`
- `_nrc.py`: `api/environmental_data/nuclear_fuel_cycle/tools/_nrc.py`, `api/facility/nuclear/_nrc.py`
- `_wikidata.py`: `api/environmental_data/nuclear_fuel_cycle/tools/_wikidata.py`, `api/facility/nuclear/_wikidata.py`
- `_wna.py`: `api/environmental_data/nuclear_fuel_cycle/tools/_wna.py`, `api/facility/nuclear/_wna.py`
- `alpha.py`: `downstream/diversity/alpha.py`, `downstream/diversity/alpha/alpha.py`, `modules/diversity/alpha.py`, `modules/diversity/alpha/alpha.py`
- `analysis.py`: `downstream/longitudinal/analysis.py`, `downstream/steps/analysis.py`, `modules/longitudinal/analysis.py`, `upstream/sequences/analysis.py`, `utils/analysis.py`
- `anndata.py`: `core/io/anndata.py`, `utils/io/anndata.py`
- `arkin_env_agents.py`: `api/environmental_data/google/arkin_env_agents.py`, `api/gee/arkin_env_agents.py`
- `auto_tune.py`: `core/auto_tune.py`, `utils/auto_tune.py`
- `backfill.py`: `api/sequence/ena/backfill.py`, `downstream/steps/backfill.py`
- `base.py`: `api/environmental_data/other/tools/base.py`, `api/publication/apis/base.py`
- `batch_control.py`: `downstream/machine_learning/batch_control/batch_control.py`, `modules/machine_learning/catboost/batch_control/batch_control.py`
- `batch_dependency.py`: `downstream/machine_learning/visualization/batch_dependency.py`, `visualization/machine_learning/batch_dependency.py`
- `biom_utils.py`: `core/biom_utils.py`, `utils/biom_utils.py`
- `cache.py`: `api/environmental_data/gee/cache.py`, `api/environmental_data/other/tools/cache.py`, `api/publication/cache.py`, `api/sequence/ena/cache.py`, `upstream/metadata/cache.py`
- `cli.py`: `enrich/cli.py`, `upstream/cli.py`
- `clustering.py`: `downstream/diversity/clustering.py`, `modules/diversity/clustering.py`
- `config.py`: `cli/config.py`, `config.py`, `utils/config.py`
- `config_server.py`: `config_server.py`, `dashboard/config_server.py`
- `confounding.py`: `downstream/machine_learning/batch_control/confounding.py`, `modules/machine_learning/catboost/batch_control/confounding.py`
- `constants.py`: `api/environmental_data/arkin/constants.py`, `api/environmental_data/gee/constants.py`, `api/environmental_data/nuclear_fuel_cycle/constants.py`, `api/environmental_data/other/constants.py`, `api/environmental_data/other/tools/constants.py`, `api/sequence/ena/constants.py`, `constants.py`, `core/constants.py`, `downstream/machine_learning/constants.py`, `metadata/constants.py`, `modules/machine_learning/catboost/constants.py`, `upstream/metadata/constants.py`, `upstream/sequences/tools/constants.py`, `utils/amplicon/constants.py`, `utils/constants.py`
- `coordinate_deduplicator.py`: `api/environmental_data/google/coordinate_deduplicator.py`, `api/gee/coordinate_deduplicator.py`
- `core.py`: `api/publication/apis/core.py`, `downstream/machine_learning/feature_selection/core.py`, `modules/machine_learning/catboost/feature_selection/core.py`
- `covariates.py`: `downstream/machine_learning/batch_control/covariates.py`, `modules/machine_learning/catboost/batch_control/covariates.py`
- `custom_tmp_config.py`: `custom_tmp_config.py`, `utils/custom_tmp_config.py`
- `dashboard.py`: `cli/dashboard.py`, `utils/ui/dashboard.py`
- `defaults.py`: `defaults.py`, `utils/defaults.py`
- `differential_abundance.py`: `downstream/statistical_analysis/differential_abundance.py`, `downstream/stats/differential_abundance.py`
- `dir_utils.py`: `core/dir_utils.py`, `utils/dir_utils.py`
- `dispersion.py`: `downstream/diversity/beta/dispersion.py`, `modules/diversity/beta/dispersion.py`
- `distance_matrix.py`: `downstream/diversity/beta/distance_matrix.py`, `modules/diversity/beta/distance_matrix.py`
- `enrichment.py`: `api/environmental_data/gee/enrichment.py`, `metadata/enrichment.py`

## Modules

| module | bytes | defs | classes | layer | status | note |
|---|---:|---:|---:|---|---|---|
| `cli/commands/pipeline.py` | 52316 | 7 | 0 | cli | adapt | upstream-pipeline: comprehensive upstream pipeline for 16S datasets. |
| `cli/commands/build_table.py` | 35846 | 13 | 0 | cli | adapt | build-table: OTU/ASV table builder with multi-method support and prove |
| `cli/commands/publication_enrichment.py` | 27357 | 15 | 0 | cli | adapt | Publication enrichment: adds experimental method metadata to pipeline  |
| `cli/commands/fetch.py` | 13387 | 6 | 0 | cli | adapt |  |
| `cli/commands/process.py` | 10436 | 3 | 0 | cli | adapt | process: run the complete 16S pipeline on local data (multi-sample, pa |
| `cli/commands/downstream_pipeline.py` | 9550 | 7 | 0 | cli | adapt | downstream: feature table → diversity → report. |
| `cli/commands/discover.py` | 8797 | 9 | 0 | cli | adapt | Discover and verify runs from ENA, annotated with sample coordinates." |
| `cli/commands/partition_by_method.py` | 8609 | 3 | 0 | cli | adapt | Partition runs by experimental method using ENA metadata fields. |
| `cli/commands/primer_detect.py` | 7637 | 4 | 0 | cli | adapt |  |
| `cli/region_handoff.py` | 7377 | 8 | 1 | cli | adapt |  |
| `cli/commands/sieve.py` | 4769 | 3 | 0 | cli | adapt | Sieve command: validate datasets against ENA without heavy computation |
| `cli/commands/enrich.py` | 4520 | 2 | 0 | cli | adapt | enrich: enrich discovered runs with geospatial metadata from ENA.""" |
| `cli/commands/full_pipeline.py` | 4411 | 2 | 0 | cli | adapt | full-pipeline: complete 16S pipeline on one or more samples (parallel) |
| `cli/dashboard.py` | 3367 | 1 | 1 | cli | adapt | Decoupled terminal dashboard using rich.""" |
| `cli/config.py` | 3197 | 1 | 5 | cli | adapt | Configuration with Pydantic validation + .env support.""" |
| `cli/__main__.py` | 3138 | 2 | 0 | cli | adapt | CLI entry point: python -m workflow_16s [command] [options]""" |
| `cli/commands/dataset_add.py` | 2733 | 1 | 0 | cli | adapt | dataset-add: register discovered/processed runs into a project's datas |
| `cli/commands/upstream_class.py` | 1350 | 1 | 0 | cli | adapt | upstream-class: wire the original Upstream class into the Click CLI."" |
| `cli/commands/upstream.py` | 1240 | 1 | 0 | cli | adapt | upstream-pipeline: run the full original Upstream class.""" |
| `cli/commands/infer_region.py` | 1142 | 1 | 0 | cli | adapt | infer-region CLI command.""" |
| `cli/__init__.py` | 133 | 0 | 0 | cli | adapt | CLI entry point for workflow_16s.""" |
| `cli/commands/__init__.py` | 0 | 0 | 0 | cli | adapt | duplicate of defaults.py |
| `config_server.py` | 73899 | 17 | 0 | config | adapt | Recursively purges NaN/Infinity values and protects against Numpy Arra |
| `config/config_schema.py` | 72995 | 2 | 98 | config | adapt | Controls upstream pipeline concurrency for metadata and heavy processi |
| `config/gee_config_schema.py` | 15191 | 0 | 4 | config | adapt |  |
| `config/module_schema.py` | 6082 | 1 | 4 | config | adapt |  |
| `config.py` | 1401 | 2 | 0 | config | adapt |  |
| `config/__init__.py` | 233 | 0 | 0 | config | adapt |  |
| `core/faprotax.py` | 17464 | 0 | 4 | core | adapt |  |
| `core/constants.py` | 11480 | 0 | 0 | core | adapt |  |
| `core/taxonomy.py` | 10506 | 0 | 4 | core | adapt | Base exception for FaprotaxDB errors.""" |
| `core/validation.py` | 9630 | 2 | 1 | core | adapt |  |
| `core/auto_tune.py` | 9358 | 2 | 1 | core | adapt |  |
| `core/io/anndata.py` | 5889 | 3 | 0 | core | adapt |  |
| `core/progress.py` | 5139 | 2 | 4 | core | adapt | Renders completed count/total (e.g., '3/10') with bold styling""" |
| `core/dir_utils.py` | 5045 | 0 | 5 | core | adapt |  |
| `core/biom_utils.py` | 4240 | 5 | 0 | core | adapt | Load a BIOM table from file.""" |
| `data/external/test.py` | 1548 | 0 | 0 | data | data |  |
| `downstream/machine_learning/workflows/feature_selection.py` | 62714 | 10 | 0 | downstream | later |  |
| `downstream/machine_learning/feature_selection/core.py` | 52937 | 8 | 0 | downstream | later | Train a single model with fixed parameters when Optuna has no successf |
| `downstream/qc/metadata_profiler.py` | 49310 | 14 | 0 | downstream | later |  |
| `downstream/steps/analysis.py` | 46212 | 22 | 0 | downstream | later |  |
| `downstream/visualization/plotting.py` | 46131 | 8 | 1 | downstream | later |  |
| `downstream/utils/adata_utils_dep.py` | 38819 | 20 | 1 | downstream | later |  |
| `downstream/machine_learning/visualization/shap_plots.py` | 34008 | 8 | 0 | downstream | later |  |
| `downstream/ecotype_stratification/ecotype_detection.py` | 30802 | 5 | 3 | downstream | later |  |
| `downstream/utils/helpers.py` | 29159 | 0 | 1 | downstream | later |  |
| `downstream/stats/enhanced_stats.py` | 27911 | 6 | 0 | downstream | later |  |
| `downstream/steps/integration_orchestration.py` | 27603 | 4 | 1 | downstream | later |  |
| `downstream/stats/permutation_tests.py` | 27147 | 7 | 0 | downstream | later |  |
| `downstream/stats/power_analysis.py` | 26635 | 8 | 0 | downstream | later |  |
| `downstream/functional_biogeography/functional_trait_mapping.py` | 26266 | 3 | 2 | downstream | later |  |
| `downstream/stats/batch_effects.py` | 26043 | 8 | 0 | downstream | later |  |
| `downstream/steps/backfill.py` | 25925 | 8 | 0 | downstream | later | Orchestrates multi-API backfill using a nested event loop.""" |
| `downstream/functional_biogeography/metal_selection_pressure.py` | 24343 | 0 | 2 | downstream | later |  |
| `downstream/visualization/dashboards.py` | 24296 | 14 | 0 | downstream | later |  |
| `downstream/machine_learning/feature_selection/validation.py` | 24238 | 5 | 1 | downstream | later |  |
| `downstream/longitudinal.py` | 24168 | 8 | 0 | downstream | later |  |
| `downstream/diversity/phylogenetic.py` | 22748 | 9 | 0 | downstream | later | duplicate of modules/diversity/phylogenetic.py |
| `modules/diversity/phylogenetic.py` | 22748 | 9 | 0 | downstream | later |  |
| `downstream/stats/more_stats.py` | 22325 | 10 | 0 | downstream | later |  |
| `downstream/qc/decontamination.py` | 22034 | 9 | 0 | downstream | later |  |
| `downstream/workflow.py` | 21745 | 0 | 2 | downstream | later | A persistent dashboard pane for system metrics using Rich.""" |
| `downstream/functional_biogeography/earth_engine_geology.py` | 21121 | 1 | 3 | downstream | later |  |
| `downstream/utils/tree_handler.py` | 20701 | 3 | 6 | downstream | later |  |
| `downstream/visualization/integration_guide.py` | 20461 | 1 | 1 | downstream | later | Integration guide for comprehensive visualization suite. |
| `downstream/functional_biogeography/visualization.py` | 20417 | 0 | 5 | downstream | later |  |
| `modules/machine_learning/catboost/feature_selection/core.py` | 20099 | 6 | 0 | downstream | later |  |
| `downstream/visualization/quality_control_suite.py` | 19769 | 4 | 0 | downstream | later |  |
| `downstream/visualization/INTEGRATION_INSTRUCTIONS.py` | 19275 | 3 | 1 | downstream | later | Phase 8: Visualization Suite - Integration Implementation |
| `downstream/machine_learning/visualization/interpretable_plots.py` | 19092 | 1 | 1 | downstream | later |  |
| `downstream/diversity/beta/ordination.py` | 18875 | 3 | 0 | downstream | later |  |
| `downstream/machine_learning/ml_strategy_config.py` | 18420 | 5 | 5 | downstream | later |  |
| `downstream/pagels_lambda.py` | 17909 | 1 | 2 | downstream | later |  |
| `downstream/functional_biogeography/earth_engine_integration.py` | 17435 | 1 | 4 | downstream | later |  |
| `modules/machine_learning/catboost/workflows/feature_selection.py` | 17431 | 6 | 0 | downstream | later |  |
| `downstream/visualization/feature_plots.py` | 17092 | 6 | 0 | downstream | later | Feature relationship and importance visualizations. |
| `modules/machine_learning/catboost/feature_selection/validation.py` | 16960 | 7 | 0 | downstream | later |  |
| `downstream/diversity/beta/statistical_tests.py` | 16690 | 4 | 0 | downstream | later |  |
| `downstream/ecotype_stratification/stratification_report.py` | 16236 | 6 | 0 | downstream | later |  |
| `downstream/machine_learning/ml_strategy_orchestrator.py` | 15968 | 0 | 1 | downstream | later |  |
| `downstream/visualization/result_export.py` | 15965 | 5 | 0 | downstream | later |  |
| `downstream/machine_learning/modular_preprocessing.py` | 15914 | 7 | 0 | downstream | later | Modular ML preprocessing functions for feature composition and batch c |
| `downstream/steps/ingestion.py` | 15614 | 5 | 0 | downstream | later |  |
| `downstream/functional_biogeography/element_proxy.py` | 15492 | 0 | 3 | downstream | later |  |
| `downstream/test.py` | 15379 | 3 | 1 | downstream | later |  |
| `downstream/stats/differential_abundance.py` | 15280 | 10 | 0 | downstream | later |  |
| `downstream/visualization/sample_metadata.py` | 15234 | 4 | 0 | downstream | later |  |
| `modules/diversity/beta/ordination.py` | 15161 | 3 | 0 | downstream | later |  |
| `downstream/visualization/ml_metrics.py` | 15151 | 7 | 0 | downstream | later | ML-specific visualizations for optimization, metrics, and feature rela |
| `downstream/diversity/alpha.py` | 15130 | 3 | 0 | downstream | later | duplicate of modules/diversity/alpha.py |
| `modules/diversity/alpha.py` | 15130 | 3 | 0 | downstream | later |  |
| `downstream/diversity/alpha/alpha.py` | 15128 | 3 | 0 | downstream | later | duplicate of modules/diversity/alpha/alpha.py |
| `modules/diversity/alpha/alpha.py` | 15128 | 3 | 0 | downstream | later |  |
| `downstream/visualization/figure_handler.py` | 14515 | 1 | 1 | downstream | later |  |
| `downstream/machine_learning/ml_strategy_integration.py` | 14361 | 1 | 1 | downstream | later |  |
| `modules/machine_learning/catboost/batch_control/batch_control.py` | 14162 | 4 | 0 | downstream | later |  |
| `downstream/machine_learning/optuna/realtime_monitor.py` | 14117 | 1 | 2 | downstream | later |  |
| `downstream/functional_biogeography/jgi_database.py` | 14095 | 1 | 2 | downstream | later |  |
| `downstream/ecotype_stratification/niche_analysis.py` | 13897 | 2 | 3 | downstream | later |  |
| `downstream/machine_learning/utils.py` | 13886 | 7 | 0 | downstream | later |  |
| `downstream/visualization/orchestrator.py` | 13474 | 0 | 1 | downstream | later |  |
| `downstream/functional_biogeography/conservation_analysis.py` | 13468 | 2 | 1 | downstream | later |  |
| `downstream/visualization/sample_maps.py` | 13153 | 5 | 0 | downstream | later | Sample map visualizations for geographic and metadata context. |
| `downstream/stats/multiple_testing.py` | 13082 | 6 | 0 | downstream | later |  |
| `downstream/functional_biogeography/geologic_data.py` | 12999 | 1 | 3 | downstream | later |  |
| `downstream/temporal_dynamics.py` | 12528 | 6 | 0 | downstream | later |  |
| `downstream/machine_learning/ml_strategy_validation.py` | 12477 | 0 | 2 | downstream | later |  |
| `downstream/statistical_analysis/differential_abundance.py` | 12477 | 0 | 4 | downstream | later | ANCOM-BC Analysis Wrapper |
| `modules/machine_learning/catboost/utils/utils.py` | 12355 | 12 | 0 | downstream | later | Clean parameters to prevent 'n_estimators' vs 'iterations' conflicts." |
| `downstream/functional/picrust2.py` | 12323 | 3 | 0 | downstream | later |  |
| `downstream/utils/performance_optimizer.py` | 12102 | 4 | 1 | downstream | later |  |
| `downstream/machine_learning/batch_control/batch_control.py` | 12101 | 8 | 0 | downstream | later | Clean parameters to prevent 'n_estimators' vs 'iterations' conflicts." |
| `downstream/dashboard_enhanced.py` | 12100 | 1 | 1 | downstream | later |  |
| `downstream/machine_learning/strategy_registry.py` | 12078 | 5 | 1 | downstream | later | Strategy Registry: Metadata and documentation for ML feature selection |
| `downstream/steps/synthesis.py` | 12031 | 4 | 0 | downstream | later |  |
| `downstream/functional_biogeography/phylogenetic_signal.py` | 11927 | 3 | 2 | downstream | later |  |
| `downstream/ecological_insights_integration.py` | 11910 | 2 | 0 | downstream | later |  |
| `downstream/visualization/volcano_plots.py` | 11903 | 3 | 0 | downstream | later |  |
| `downstream/microgeography.py` | 11709 | 6 | 0 | downstream | later |  |
| `downstream/steps/enrichment_proxy_columns.py` | 11641 | 2 | 0 | downstream | later |  |
| `downstream/workflow_testing.py` | 11459 | 0 | 1 | downstream | later |  |
| `downstream/stats/batch_correction.py` | 11285 | 5 | 0 | downstream | later |  |
| `downstream/diversity/alpha/rarefaction.py` | 11040 | 3 | 0 | downstream | later | duplicate of modules/diversity/alpha/rarefaction.py |
| `modules/diversity/alpha/rarefaction.py` | 11040 | 3 | 0 | downstream | later |  |
| `downstream/machine_learning/visualization/validation_plots.py` | 10973 | 4 | 0 | downstream | later |  |
| `downstream/gradient_analysis.py` | 10887 | 4 | 0 | downstream | later |  |
| `downstream/networks/inference.py` | 10868 | 6 | 0 | downstream | later | duplicate of modules/networks/inference.py |
| `modules/networks/inference.py` | 10868 | 6 | 0 | downstream | later | Run SPIEC-EASI network inference via R.""" |
| `downstream/machine_learning/nuclear_fuel_cycle/facility_taxa_reporter.py` | 10713 | 1 | 1 | downstream | later | duplicate of modules/machine_learning/catboost/utils/facility_taxa_reporter.py |
| `modules/machine_learning/catboost/utils/facility_taxa_reporter.py` | 10713 | 1 | 1 | downstream | later |  |
| `downstream/diversity/rarefaction.py` | 10472 | 5 | 0 | downstream | later | duplicate of modules/diversity/rarefaction.py |
| `modules/diversity/rarefaction.py` | 10472 | 5 | 0 | downstream | later |  |
| `downstream/steps/phylogenetic_signal_step.py` | 10314 | 2 | 0 | downstream | later |  |
| `downstream/stats/top_features.py` | 10191 | 4 | 0 | downstream | later |  |
| `downstream/orchestrator.py` | 10103 | 0 | 1 | downstream | later |  |
| `downstream/ecotype_stratification/trait_clustering.py` | 10091 | 6 | 0 | downstream | later |  |
| `downstream/functional_annotation.py` | 9903 | 4 | 0 | downstream | later |  |
| `downstream/steps/qc.py` | 9721 | 2 | 0 | downstream | later |  |
| `downstream/functional_profiling/dram_parser.py` | 9416 | 1 | 3 | downstream | later | DRAM Output Parser |
| `downstream/functional/orchestrator.py` | 9182 | 1 | 2 | downstream | later |  |
| `downstream/machine_learning/ecotype_features.py` | 9135 | 1 | 1 | downstream | later |  |
| `downstream/machine_learning/Project_Discovery_Dashboard.py` | 8820 | 0 | 1 | downstream | later |  |
| `downstream/machine_learning/feature_selection/methods.py` | 8688 | 3 | 0 | downstream | later |  |
| `downstream/validation/measured_metals.py` | 8645 | 0 | 2 | downstream | later | Measured Metal Validation |
| `downstream/stats/effect_sizes.py` | 8632 | 11 | 0 | downstream | later |  |
| `modules/machine_learning/catboost/feature_selection/methods.py` | 8595 | 3 | 0 | downstream | later |  |
| `downstream/functional_profiling/ko_matrix.py` | 8546 | 4 | 0 | downstream | later | KO Matrix Construction & CLR Transformation |
| `modules/machine_learning/catboost/validation/audit.py` | 8535 | 2 | 2 | downstream | later |  |
| `downstream/utils/adata_biology.py` | 8471 | 6 | 0 | downstream | later |  |
| `downstream/validation/metatranscriptome_mapping.py` | 8446 | 1 | 2 | downstream | later | Metatranscriptome Validation |
| `downstream/machine_learning/visualization/interpretability_integration.py` | 8388 | 2 | 0 | downstream | later |  |
| `downstream/diversity/clustering.py` | 8322 | 3 | 0 | downstream | later | duplicate of modules/diversity/clustering.py |
| `modules/diversity/clustering.py` | 8322 | 3 | 0 | downstream | later | Helper to perform CLR transform locally without relying on external ut |
| `downstream/machine_learning/meta_analysis.py` | 8168 | 3 | 0 | downstream | later |  |
| `downstream/phylogenetic_signal.py` | 8001 | 3 | 0 | downstream | later |  |
| `downstream/machine_learning/visualization/visualization.py` | 7909 | 2 | 0 | downstream | later |  |
| `downstream/functional_biogeography/USAGE_EXAMPLES.py` | 7742 | 3 | 0 | downstream | later |  |
| `downstream/statistical_analysis/variance_partitioning.py` | 7729 | 1 | 2 | downstream | later | Variance Partitioning Analysis |
| `modules/machine_learning/catboost/feature_selection/reporting.py` | 7716 | 6 | 0 | downstream | later |  |
| `downstream/asv_mag_mapping/assignment_engine.py` | 7691 | 1 | 1 | downstream | later | ASV-to-MAG Assignment Engine |
| `downstream/diversity/beta/plotting.py` | 7614 | 1 | 0 | downstream | later | duplicate of modules/diversity/beta/plotting.py |
| `modules/diversity/beta/plotting.py` | 7614 | 1 | 0 | downstream | later |  |
| `downstream/utils/metadata.py` | 7420 | 5 | 0 | downstream | later | Utility functions for metadata processing and standardization.""" |
| `downstream/asv_mag_mapping/vsearch_wrapper.py` | 7227 | 1 | 1 | downstream | later | VSEARCH Wrapper for ASV-to-MAG Alignment |
| `modules/machine_learning/catboost/validation/overfitting.py` | 7024 | 7 | 0 | downstream | later |  |
| `downstream/machine_learning/feature_selection/reporting.py` | 7016 | 6 | 0 | downstream | later |  |
| `downstream/machine_learning/validation/validation.py` | 6733 | 2 | 0 | downstream | later |  |
| `downstream/machine_learning/validation/check_study_eligibility.py` | 6725 | 1 | 1 | downstream | later |  |
| `downstream/machine_learning/batch_control/confounding.py` | 6693 | 1 | 0 | downstream | later |  |
| `downstream/stats/batch/visualization.py` | 6648 | 4 | 0 | downstream | later |  |
| `downstream/machine_learning/batch_control/covariates.py` | 6625 | 2 | 0 | downstream | later |  |
| `downstream/machine_learning/visualization/features.py` | 6625 | 4 | 0 | downstream | later |  |
| `modules/machine_learning/catboost/workflows/meta_analysis.py` | 6571 | 2 | 0 | downstream | later |  |
| `downstream/machine_learning/visualization/evaluation_plots.py` | 6521 | 5 | 0 | downstream | later | Create an interactive confusion matrix plot using Plotly.""" |
| `downstream/diversity/beta/dispersion.py` | 6451 | 2 | 0 | downstream | later | duplicate of modules/diversity/beta/dispersion.py |
| `modules/diversity/beta/dispersion.py` | 6451 | 2 | 0 | downstream | later |  |
| `downstream/machine_learning/validation/utils.py` | 6393 | 3 | 0 | downstream | later |  |
| `modules/machine_learning/catboost/batch_control/covariates.py` | 6372 | 2 | 0 | downstream | later |  |
| `downstream/stats/batch/correction.py` | 6359 | 4 | 0 | downstream | later |  |
| `modules/machine_learning/catboost/workflows/standard_analysis.py` | 6140 | 1 | 0 | downstream | later |  |
| `downstream/diversity/statistics.py` | 5970 | 2 | 0 | downstream | later | duplicate of modules/diversity/statistics.py |
| `modules/diversity/statistics.py` | 5970 | 2 | 0 | downstream | later |  |
| `modules/machine_learning/catboost/batch_control/confounding.py` | 5943 | 2 | 0 | downstream | later |  |
| `downstream/stats/batch/diagnostics.py` | 5764 | 2 | 0 | downstream | later |  |
| `downstream/longitudinal/analysis.py` | 5738 | 3 | 0 | downstream | later | duplicate of modules/longitudinal/analysis.py |
| `modules/longitudinal/analysis.py` | 5738 | 3 | 0 | downstream | later | Run ZIBR (Zero-Inflated Beta Regression) via R.""" |
| `downstream/machine_learning/workflows/standard_ml.py` | 5642 | 1 | 0 | downstream | later |  |
| `downstream/machine_learning/validation/overfitting_prevention.py` | 5583 | 4 | 0 | downstream | later |  |
| `modules/diversity/beta/statistical_tests.py` | 5457 | 2 | 0 | downstream | later |  |
| `downstream/__init__.py` | 4854 | 1 | 0 | downstream | later |  |
| `downstream/asv_mag_mapping/gtdb_client.py` | 4479 | 0 | 1 | downstream | later | GTDB 16S rRNA Sequence Retrieval Client |
| `downstream/utils/reporting.py` | 4363 | 2 | 0 | downstream | later |  |
| `modules/machine_learning/catboost/validation/shuffle.py` | 4317 | 1 | 0 | downstream | later |  |
| `downstream/diversity/beta/distance_matrix.py` | 4214 | 1 | 0 | downstream | later |  |
| `downstream/machine_learning/validation/quality_audit.py` | 3998 | 1 | 1 | downstream | later |  |
| `downstream/machine_learning/visualization/batch_dependency.py` | 3980 | 2 | 0 | downstream | later | Calculates Eta-squared (proportion of variance explained by batch).""" |
| `downstream/machine_learning/workflows/soil_prediction.py` | 3955 | 1 | 0 | downstream | later |  |
| `downstream/longitudinal/temporal.py` | 3872 | 3 | 0 | downstream | later | duplicate of modules/longitudinal/temporal.py |
| `modules/longitudinal/temporal.py` | 3872 | 3 | 0 | downstream | later | Assess if dataset supports longitudinal analysis.""" |
| `modules/diversity/beta/distance_matrix.py` | 3848 | 1 | 0 | downstream | later |  |
| `modules/machine_learning/catboost/validation/lopo_cv.py` | 3820 | 1 | 0 | downstream | later |  |
| `downstream/stats/__init__.py` | 3707 | 0 | 0 | downstream | later |  |
| `modules/machine_learning/catboost/workflows/soil_prediction.py` | 3636 | 1 | 0 | downstream | later |  |
| `downstream/machine_learning/__init__.py` | 3576 | 0 | 0 | downstream | later |  |
| `modules/functional/picrust2.py` | 3382 | 2 | 0 | downstream | later |  |
| `downstream/steps/preprocessing.py` | 3337 | 1 | 0 | downstream | later | """ |
| `downstream/machine_learning/config_generator.py` | 3222 | 0 | 1 | downstream | later |  |
| `downstream/functional_biogeography/__init__.py` | 3186 | 0 | 0 | downstream | later |  |
| `downstream/stats/batch/workflow.py` | 3008 | 1 | 0 | downstream | later |  |
| `downstream/diversity/network.py` | 2993 | 1 | 0 | downstream | later | duplicate of modules/diversity/network.py |
| `modules/diversity/network.py` | 2993 | 1 | 0 | downstream | later | Performs co-occurrence network analysis using Spearman correlation.""" |
| `modules/machine_learning/catboost/__init__.py` | 2589 | 0 | 0 | downstream | later |  |
| `downstream/machine_learning/run_soil_models.py` | 2548 | 1 | 0 | downstream | later |  |
| `modules/machine_learning/__init__.py` | 2440 | 0 | 0 | downstream | later |  |
| `downstream/machine_learning/visualization/taxa_labels.py` | 2411 | 3 | 0 | downstream | later | Extracts ASV ID from feature name (e.g., 'ASV_2996' from full name)."" |
| `downstream/visualization/__init__.py` | 2373 | 1 | 0 | downstream | later | Visualization exports for downstream reporting and plots.""" |
| `downstream/longitudinal/workflow.py` | 2357 | 1 | 0 | downstream | later | duplicate of modules/longitudinal/workflow.py |
| `modules/longitudinal/workflow.py` | 2357 | 1 | 0 | downstream | later |  |
| `modules/statistics/batch_correction/conqur.py` | 2356 | 1 | 0 | downstream | later |  |
| `downstream/functional/faprotax.py` | 2279 | 1 | 0 | downstream | later | duplicate of modules/functional/faprotax.py |
| `modules/functional/faprotax.py` | 2279 | 1 | 0 | downstream | later |  |
| `downstream/networks/workflow.py` | 2264 | 1 | 0 | downstream | later | duplicate of modules/networks/workflow.py |
| `modules/networks/workflow.py` | 2264 | 1 | 0 | downstream | later |  |
| `downstream/networks/visualization.py` | 2249 | 1 | 0 | downstream | later | duplicate of modules/networks/visualization.py |
| `modules/networks/visualization.py` | 2249 | 1 | 0 | downstream | later | Create interactive network visualization using Plotly.""" |
| `downstream/diversity/__init__.py` | 2062 | 0 | 0 | downstream | later | duplicate of modules/diversity/__init__.py |
| `modules/diversity/__init__.py` | 2062 | 0 | 0 | downstream | later |  |
| `downstream/utils/__init__.py` | 1817 | 0 | 0 | downstream | later |  |
| `downstream/diversity/geospatial.py` | 1764 | 1 | 0 | downstream | later | duplicate of modules/diversity/geospatial.py |
| `modules/diversity/geospatial.py` | 1764 | 1 | 0 | downstream | later | Calculates community dissimilarity vs physical distance (km).""" |
| `downstream/longitudinal/visualization.py` | 1724 | 1 | 0 | downstream | later | duplicate of modules/longitudinal/visualization.py |
| `modules/longitudinal/visualization.py` | 1724 | 1 | 0 | downstream | later | Plot spaghetti plot of trajectories for a specific feature.""" |
| `modules/machine_learning/catboost/constants.py` | 1621 | 0 | 0 | downstream | later |  |
| `downstream/machine_learning/constants.py` | 1619 | 0 | 0 | downstream | later |  |
| `downstream/diversity/variance.py` | 1505 | 1 | 0 | downstream | later | duplicate of modules/diversity/variance.py |
| `modules/diversity/variance.py` | 1505 | 1 | 0 | downstream | later | Quantifies variance attributed to Batch vs Biology.""" |
| `downstream/steps/__init__.py` | 1498 | 0 | 0 | downstream | later | Steps module for orchestrating the downstream analysis workflow. |
| `downstream/ecotype_stratification/__init__.py` | 1399 | 0 | 0 | downstream | later |  |
| `downstream/machine_learning/visualization/__init__.py` | 1332 | 0 | 0 | downstream | later |  |
| `downstream/machine_learning/main.py` | 1208 | 0 | 0 | downstream | later |  |
| `downstream/machine_learning/validation/__init__.py` | 1136 | 0 | 0 | downstream | later |  |
| `downstream/functional_profiling/__init__.py` | 1078 | 0 | 0 | downstream | later |  |
| `downstream/visualization/qc.py` | 1014 | 1 | 0 | downstream | later | Calculates and plots basic QC metrics.""" |
| `downstream/machine_learning/batch_control/__init__.py` | 951 | 0 | 0 | downstream | later |  |
| `downstream/asv_mag_mapping/__init__.py` | 936 | 0 | 0 | downstream | later |  |
| `downstream/stats/batch/__init__.py` | 915 | 0 | 0 | downstream | later |  |
| `downstream/machine_learning/visualization/base_style.py` | 910 | 1 | 0 | downstream | later |  |
| `downstream/statistical_analysis/__init__.py` | 854 | 0 | 0 | downstream | later | Statistical Analysis Module |
| `modules/machine_learning/catboost/utils/__init__.py` | 815 | 0 | 0 | downstream | later |  |
| `modules/machine_learning/catboost/batch_control/__init__.py` | 777 | 0 | 0 | downstream | later |  |
| `downstream/longitudinal/__init__.py` | 755 | 0 | 0 | downstream | later | duplicate of modules/longitudinal/__init__.py |
| `modules/longitudinal/__init__.py` | 755 | 0 | 0 | downstream | later |  |
| `downstream/validation/__init__.py` | 731 | 0 | 0 | downstream | later | Validation Module |
| `modules/machine_learning/catboost/validation/__init__.py` | 653 | 0 | 0 | downstream | later |  |
| `downstream/machine_learning/feature_selection/__init__.py` | 543 | 0 | 0 | downstream | later |  |
| `modules/machine_learning/catboost/feature_selection/__init__.py` | 543 | 0 | 0 | downstream | later | duplicate of downstream/machine_learning/feature_selection/__init__.py |
| `downstream/networks/__init__.py` | 534 | 0 | 0 | downstream | later | duplicate of modules/networks/__init__.py |
| `modules/networks/__init__.py` | 534 | 0 | 0 | downstream | later |  |
| `downstream/diversity/beta/__init__.py` | 523 | 0 | 0 | downstream | later | duplicate of modules/diversity/beta/__init__.py |
| `modules/diversity/beta/__init__.py` | 523 | 0 | 0 | downstream | later |  |
| `downstream/machine_learning/workflows/__init__.py` | 520 | 0 | 0 | downstream | later |  |
| `downstream/machine_learning/nuclear_fuel_cycle/__init__.py` | 489 | 0 | 0 | downstream | later |  |
| `downstream/qc/__init__.py` | 464 | 0 | 0 | downstream | later |  |
| `modules/machine_learning/catboost/workflows/__init__.py` | 433 | 0 | 0 | downstream | later |  |
| `downstream/diversity/alpha/__init__.py` | 416 | 0 | 0 | downstream | later | duplicate of modules/diversity/alpha/__init__.py |
| `modules/diversity/alpha/__init__.py` | 416 | 0 | 0 | downstream | later |  |
| `downstream/functional/__init__.py` | 234 | 0 | 0 | downstream | later | duplicate of modules/functional/__init__.py |
| `modules/functional/__init__.py` | 234 | 0 | 0 | downstream | later |  |
| `downstream/preprocessing.py` | 176 | 0 | 0 | downstream | later | Backward-compatible preprocessing exports for downstream workflows.""" |
| `modules/__init__.py` | 0 | 0 | 0 | downstream | later | duplicate of defaults.py |
| `modules/statistics/__init__.py` | 0 | 0 | 0 | downstream | later | duplicate of defaults.py |
| `modules/statistics/batch_correction/__init__.py` | 0 | 0 | 0 | downstream | later | duplicate of defaults.py |
| `api/facility/nuclear/nfc.py` | 48383 | 5 | 2 | drop | drop | Minimal progress interface used by the NFC pipeline.""" |
| `early_testing/extract_info_from_publications.py` | 40644 | 29 | 0 | drop | drop | Adds missing spaces often lost during PDF parsing using common heurist |
| `early_testing/metadata_analysis.py` | 28003 | 9 | 0 | drop | drop |  |
| `early_testing/adams_document_url_fetcher.py` | 25177 | 2 | 2 | drop | drop | Cleans common OCR errors in scientific notation for reliable conversio |
| `api/facility/nuclear/_mindat.py` | 14981 | 3 | 2 | drop | drop | Create a GeoDataFrame from a DataFrame with latitude/longitude coordin |
| `early_testing/pdf_parser.py` | 14756 | 1 | 2 | drop | drop |  |
| `early_testing/extract_tables_from_pdf.py` | 14170 | 3 | 0 | drop | drop | Cleans common OCR errors in scientific notation for reliable conversio |
| `early_testing/find_ena_samples.py` | 12024 | 2 | 0 | drop | drop |  |
| `early_testing/parse_env_data_output.py` | 8534 | 3 | 0 | drop | drop |  |
| `api/facility/nuclear/_dnfsb.py` | 8162 | 1 | 1 | drop | drop |  |
| `api/facility/nuclear/_iaea.py` | 8078 | 0 | 1 | drop | drop | A class that handles the IAEA NFCIS NFCFDB.""" |
| `api/facility/nuclear/_analogs.py` | 6949 | 0 | 1 | drop | drop |  |
| `api/facility/nuclear/_geocode.py` | 5194 | 0 | 1 | drop | drop |  |
| `api/facility/nuclear/_jrc.py` | 4218 | 0 | 1 | drop | drop |  |
| `api/facility/nuclear/_gem.py` | 4162 | 0 | 1 | drop | drop | A class that handles the GEM Global Nuclear Power Tracker database.""" |
| `api/facility/nuclear/_wikidata.py` | 2963 | 0 | 1 | drop | drop | Retrieves global nuclear facility data using SPARQL queries.""" |
| `api/facility/nuclear/_nrc.py` | 2472 | 0 | 1 | drop | drop | Scrapes official US Nuclear Regulatory Commission (NRC) facility lists |
| `api/facility/nuclear/_wna.py` | 1981 | 0 | 1 | drop | drop | Scrapes World Nuclear Association uranium mining data.""" |
| `api/facility/__init__.py` | 0 | 0 | 0 | drop | drop | duplicate of defaults.py |
| `api/facility/nuclear/__init__.py` | 0 | 0 | 0 | drop | drop | duplicate of defaults.py |
| `api/sequence/qiime/seqs_to_features.py` | 49839 | 0 | 1 | engines | later |  |
| `api/sequence/qiime/workflow.py` | 23407 | 1 | 1 | engines | later |  |
| `api/sequence/qiime/_seq_to_features_workflow_a.py` | 21830 | 2 | 1 | engines | later |  |
| `api/sequence/qiime/api.py` | 18407 | 10 | 0 | engines | later |  |
| `api/sequence/qiime/execute_seqs_to_features.py` | 16661 | 2 | 0 | engines | later |  |
| `api/sequence/qiime/phylogenetic_metaanalysis.py` | 10649 | 3 | 0 | engines | later |  |
| `api/sequence/qiime/run.py` | 4773 | 2 | 0 | engines | later | Finds the full path to a Conda environment by searching for a substrin |
| `api/sequence/qiime/execute_phylogenetic_metaanalysis.py` | 3928 | 2 | 0 | engines | later | Finds the full path to a Conda environment by searching for a substrin |
| `api/sequence/qiime/execute.py` | 248 | 0 | 0 | engines | later |  |
| `api/sequence/qiime/__init__.py` | 0 | 0 | 0 | engines | later | duplicate of defaults.py |
| `protocol_citation_db.py` | 89598 | 31 | 0 | enrich | later | Protocol Citation Database — multi-source publication + protocol extra |
| `utils/publication_fetcher.py` | 75077 | 1 | 1 | enrich | later |  |
| `api/environmental_data/other/main.py` | 71184 | 0 | 1 | enrich | later |  |
| `api/environmental_data/gee/mega_image.py` | 69391 | 7 | 1 | enrich | later |  |
| `api/environmental_data/gee/enrichment.py` | 63454 | 8 | 0 | enrich | later |  |
| `api/environmental_data/gee/dataset_apis.py` | 49804 | 0 | 17 | enrich | later |  |
| `api/environmental_data/other/tools/_epa_npl.py` | 47296 | 0 | 1 | enrich | later |  |
| `api/environmental_data/other/tools/_proxy_columns_and_documentation.py` | 44179 | 1 | 2 | enrich | later |  |
| `api/environmental_data/other/tools/_soil_geology_consolidated.py` | 33672 | 1 | 15 | enrich | later |  |
| `api/gee/gee_enrichment_optimized.py` | 33258 | 7 | 1 | enrich | later |  |
| `api/publication/fetcher.py` | 32945 | 0 | 1 | enrich | later | Finds and analyzes publications, plumbed for dashboard safety.""" |
| `api/environmental_data/other/tools/_epa_tri.py` | 31529 | 0 | 2 | enrich | later | SQLite wrapper for EPA TRI data - enables prefetch access.""" |
| `protocol_extractor.py` | 30720 | 13 | 1 | enrich | later | Protocol Extractor — Self-improving method/primer miner from ENA metad |
| `api/environmental_data/unused/gee.py` | 29764 | 4 | 3 | enrich | later | A decorator to retry GEE and network operations with exponential backo |
| `api/environmental_data/other/tools/_cmmi_rock_geochemistry.py` | 29564 | 0 | 2 | enrich | later |  |
| `pipeline_protocol_patch.py` | 29397 | 14 | 0 | enrich | later | Protocol extraction integration for upstream-pipeline. |
| `api/environmental_data/other/tools/_gee_monitoring.py` | 28994 | 7 | 4 | enrich | later |  |
| `api/gee/mega_image_builder.py` | 28635 | 5 | 1 | enrich | later |  |
| `api/environmental_data/other/tools/_gee_mega_image.py` | 28587 | 3 | 1 | enrich | later |  |
| `api/environmental_data/other/tools/parquet_spatial.py` | 26224 | 2 | 1 | enrich | later |  |
| `api/environmental_data/other/tools/_expanded_data_sources.py` | 25638 | 1 | 8 | enrich | later |  |
| `api/environmental_data/google/arkin_env_agents.py` | 25155 | 7 | 4 | enrich | later | A custom JSON encoder that handles special data types.""" |
| `api/environmental_data/other/tools/_georoc_rocks.py` | 24236 | 0 | 2 | enrich | later | SQLite wrapper for GEOROC rocks geochemistry data - enables prefetch a |
| `api/gee/arkin_env_agents.py` | 23487 | 7 | 3 | enrich | later | A custom JSON encoder that handles special data types.""" |
| `api/environmental_data/gee/enrichment_dedup.py` | 23178 | 5 | 0 | enrich | later |  |
| `api/environmental_data/other/tools/cache.py` | 23085 | 3 | 2 | enrich | later | Thread-safe connection pool for SQLite database.""" |
| `api/environmental_data/other/tools/_hydrosheds_mine_scoring.py` | 22507 | 0 | 4 | enrich | later |  |
| `api/environmental_data/other/tools/_hydrowaste.py` | 22363 | 0 | 2 | enrich | later |  |
| `api/gee/async_batch_exporter.py` | 21888 | 1 | 3 | enrich | later |  |
| `api/environmental_data/other/tools/_noaa_oisst_raster.py` | 21851 | 0 | 1 | enrich | later |  |
| `api/environmental_data/other/tools/_tectonic_plates.py` | 21836 | 0 | 1 | enrich | later |  |
| `api/environmental_data/other/tools/_hydrosheds_parquet.py` | 21665 | 0 | 4 | enrich | later |  |
| `api/environmental_data/gee/terrain_soil_apis.py` | 21664 | 0 | 4 | enrich | later |  |
| `api/environmental_data/other/tools/_usgs_wqp.py` | 21092 | 0 | 1 | enrich | later |  |
| `api/environmental_data/other/tools/_dynamic_world.py` | 20060 | 0 | 1 | enrich | later |  |
| `api/environmental_data/gee/timeseries_analysis.py` | 19528 | 0 | 1 | enrich | later |  |
| `api/environmental_data/other/tools/_alos_chili.py` | 18731 | 0 | 1 | enrich | later |  |
| `api/gee/gee_enrichment_pipeline.py` | 18221 | 9 | 0 | enrich | later |  |
| `api/gee/global_gee_datasets.py` | 18037 | 1 | 7 | enrich | later |  |
| `api/gee/coordinate_deduplicator.py` | 17460 | 0 | 1 | enrich | later |  |
| `api/environmental_data/unused/gee_dep_01.py` | 16979 | 9 | 0 | enrich | later | Checks the type of a GEE asset and processes it accordingly. |
| `api/environmental_data/other/tools/_global_power_plants.py` | 16907 | 0 | 1 | enrich | later |  |
| `api/environmental_data/other/tools/_timeseries_changedetection.py` | 16324 | 0 | 1 | enrich | later |  |
| `api/environmental_data/other/api_health_monitor.py` | 16175 | 0 | 2 | enrich | later |  |
| `api/environmental_data/other/tools/_glim_lithology.py` | 16167 | 0 | 2 | enrich | later |  |
| `api/environmental_data/other/tools/_unep_gems_water.py` | 16159 | 0 | 2 | enrich | later |  |
| `api/environmental_data/nuclear_fuel_cycle/tools/_mindat.py` | 15877 | 3 | 2 | enrich | later | Create a GeoDataFrame from a DataFrame with latitude/longitude coordin |
| `api/publication/extractors/text_cleaner.py` | 15867 | 10 | 0 | enrich | later | Extracts the main article text from a given URL safely within a thread |
| `api/environmental_data/other/tools/_hydrosheds.py` | 15807 | 0 | 1 | enrich | later |  |
| `api/environmental_data/nuclear_fuel_cycle/main.py` | 15431 | 0 | 1 | enrich | later |  |
| `api/environmental_data/other/tools/_ngsa_geochem_parquet.py` | 15135 | 0 | 1 | enrich | later |  |
| `api/gee/parse_json.py` | 14423 | 4 | 0 | enrich | later | Parses a date string from common formats and returns 'YYYY-MM-DD'. |
| `api/environmental_data/other/tools/_terraclimate.py` | 14112 | 0 | 1 | enrich | later |  |
| `api/environmental_data/gee/satellite_embeddings.py` | 13998 | 0 | 1 | enrich | later |  |
| `api/environmental_data/other/tools/_csu_soil.py` | 13373 | 0 | 1 | enrich | later |  |
| `api/environmental_data/other/tools/coordinate_sorting_utils.py` | 13337 | 5 | 0 | enrich | later |  |
| `api/environmental_data/other/tools/_isric_wise.py` | 13169 | 0 | 1 | enrich | later |  |
| `api/environmental_data/other/geo_enrichment.py` | 13110 | 1 | 1 | enrich | later | Initialize SQLite table for weather caching.""" |
| `api/environmental_data/other/tools/_usgs_cmibs_impl.py` | 12995 | 0 | 2 | enrich | later | SQLite wrapper for CMIBS geology and best value data.""" |
| `api/environmental_data/other/tools/noaa_oisst.py` | 12829 | 0 | 2 | enrich | later |  |
| `api/environmental_data/gee/cache_spatial.py` | 12636 | 0 | 1 | enrich | later |  |
| `api/environmental_data/other/tools/_cmibs_database.py` | 12594 | 1 | 1 | enrich | later |  |
| `api/environmental_data/other/monitoring_dashboard.py` | 12486 | 1 | 1 | enrich | later |  |
| `api/environmental_data/other/tools/_nure_database_parquet.py` | 12443 | 0 | 1 | enrich | later |  |
| `api/environmental_data/other/tools/file_cleanup_utils.py` | 12399 | 2 | 1 | enrich | later |  |
| `api/environmental_data/other/tools/_openmeteo.py` | 12280 | 0 | 3 | enrich | later |  |
| `api/environmental_data/other/tools/_isric_wise_parquet.py` | 12163 | 0 | 1 | enrich | later |  |
| `api/environmental_data/other/tools/_nure_database.py` | 12042 | 1 | 1 | enrich | later |  |
| `api/environmental_data/other/tools/_noaa_oisst.py` | 11881 | 0 | 1 | enrich | later |  |
| `api/environmental_data/other/tools/_usgs_mrds.py` | 11760 | 0 | 2 | enrich | later |  |
| `api/environmental_data/gee/climate_apis.py` | 11613 | 0 | 3 | enrich | later |  |
| `api/environmental_data/other/tools/_tectonic_plates_parquet.py` | 11431 | 0 | 1 | enrich | later |  |
| `api/environmental_data/other/tools/_gvp_volcanoes_parquet.py` | 11427 | 0 | 1 | enrich | later |  |
| `api/environmental_data/other/tools/_usgs_nure_impl.py` | 10999 | 0 | 1 | enrich | later |  |
| `api/environmental_data/other/tools/_gesamp_fe.py` | 10920 | 0 | 2 | enrich | later |  |
| `api/environmental_data/gee/__init__.py` | 10903 | 0 | 0 | enrich | later |  |
| `enrich/sources/epa_tri.py` | 10884 | 6 | 0 | enrich | later | EPA Toxics Release Inventory (TRI) — pollution facilities near lat/lon |
| `api/environmental_data/gee/auth.py` | 10869 | 4 | 0 | enrich | later |  |
| `api/environmental_data/gee/productivity_misc_apis.py` | 10621 | 0 | 3 | enrich | later |  |
| `api/environmental_data/other/tools/_meteostat.py` | 10596 | 0 | 1 | enrich | later |  |
| `api/environmental_data/other/tools/_google_satellite_embeddings.py` | 10482 | 0 | 1 | enrich | later |  |
| `api/gee/mega_image_examples.py` | 10419 | 5 | 0 | enrich | later |  |
| `api/gee/isdasoil_geochemistry.py` | 10366 | 1 | 1 | enrich | later |  |
| `api/environmental_data/gee/landcover_apis.py` | 10265 | 0 | 4 | enrich | later |  |
| `api/environmental_data/gee/wrapper.py` | 10154 | 0 | 1 | enrich | later |  |
| `api/environmental_data/other/tools/_usgs.py` | 10152 | 0 | 2 | enrich | later | Fetches recent earthquake data from the USGS real-time catalog.""" |
| `api/environmental_data/other/tools/_copernicus_cds.py` | 10121 | 0 | 1 | enrich | later |  |
| `api/environmental_data/other/tools/_soilgrids_python.py` | 9945 | 0 | 1 | enrich | later |  |
| `api/environmental_data/other/tools/_georoc_rocks_parquet.py` | 9485 | 0 | 1 | enrich | later |  |
| `api/environmental_data/other/tools/cleanup_env_data.py` | 9163 | 4 | 0 | enrich | later |  |
| `api/environmental_data/other/tools/_epa_tri_parquet.py` | 9106 | 0 | 1 | enrich | later |  |
| `api/environmental_data/gee/water_apis.py` | 8957 | 0 | 3 | enrich | later |  |
| `api/environmental_data/gee/batch_query.py` | 8641 | 1 | 0 | enrich | later |  |
| `api/environmental_data/gee/constants.py` | 8611 | 0 | 0 | enrich | later |  |
| `api/environmental_data/gee/utils.py` | 8588 | 4 | 0 | enrich | later |  |
| `api/environmental_data/other/tools/_wosis.py` | 8585 | 0 | 1 | enrich | later |  |
| `api/environmental_data/other/tools/_lucas_topsoil.py` | 8386 | 0 | 1 | enrich | later |  |
| `enrich/sources/usgs_mrds.py` | 8208 | 5 | 0 | enrich | later | USGS Mineral Resources Data System (MRDS) — mineral deposits near lat/ |
| `api/environmental_data/other/tools/_epa_npl_database.py` | 8010 | 0 | 1 | enrich | later |  |
| `api/environmental_data/nuclear_fuel_cycle/tools/_dnfsb.py` | 7960 | 1 | 1 | enrich | later |  |
| `api/environmental_data/nuclear_fuel_cycle/tools/_iaea.py` | 7742 | 0 | 1 | enrich | later | A class that handles the IAEA NFCIS NFCFDB.""" |
| `api/environmental_data/gee/vegetation_apis.py` | 7366 | 0 | 4 | enrich | later |  |
| `api/publication/apis/ncbi.py` | 7297 | 0 | 1 | enrich | later |  |
| `api/environmental_data/other/tools/_biosample_geolocation.py` | 7222 | 0 | 1 | enrich | later |  |
| `api/publication/apis/base.py` | 7154 | 1 | 1 | enrich | later | Decorator for handling HTTP 429 Too Many Requests errors with exponent |
| `api/environmental_data/nuclear_fuel_cycle/tools/_analogs.py` | 6875 | 0 | 1 | enrich | later |  |
| `api/environmental_data/unused/test_all.py` | 6677 | 2 | 0 | enrich | later |  |
| `api/environmental_data/other/tools/_nrel.py` | 6650 | 0 | 1 | enrich | later |  |
| `api/publication/extractors/llm_analyzer.py` | 6559 | 0 | 1 | enrich | later |  |
| `api/environmental_data/arkin/main.py` | 6490 | 0 | 2 | enrich | later | Minimal progress interface for long-running enrichment tasks.""" |
| `api/environmental_data/gee/cache.py` | 6420 | 0 | 1 | enrich | later |  |
| `api/environmental_data/other/tools/_nasa_earth_observatory.py` | 6073 | 0 | 1 | enrich | later |  |
| `api/environmental_data/nuclear_fuel_cycle/tools/_geocode.py` | 6031 | 0 | 1 | enrich | later |  |
| `api/environmental_data/other/tools/_mining_infrastructure.py` | 5882 | 0 | 1 | enrich | later |  |
| `api/environmental_data/other/tools/_nws.py` | 5867 | 2 | 2 | enrich | later | Check if a location is within the NWS service area (US & Territories). |
| `api/environmental_data/other/tools/_gvp_volcanoes.py` | 5839 | 0 | 1 | enrich | later |  |
| `api/environmental_data/other/tools/_usgs_ngs.py` | 5783 | 0 | 1 | enrich | later |  |
| `api/environmental_data/other/tools/_geochemical_proxy.py` | 5749 | 0 | 1 | enrich | later |  |
| `api/publication/apis/europe_pmc.py` | 5704 | 0 | 1 | enrich | later |  |
| `api/environmental_data/other/tools/_cmmi_cmio.py` | 5695 | 0 | 1 | enrich | later |  |
| `api/environmental_data/other/tools/_usgs_nure.py` | 5663 | 0 | 1 | enrich | later |  |
| `api/environmental_data/other/tools/_earth_mri.py` | 5386 | 0 | 1 | enrich | later |  |
| `api/environmental_data/other/monitoring_dashboard_example.py` | 5384 | 4 | 1 | enrich | later |  |
| `api/environmental_data/other/tools/_earthchem.py` | 5366 | 0 | 1 | enrich | later |  |
| `api/environmental_data/other/tools/_openaq.py` | 5159 | 0 | 1 | enrich | later |  |
| `api/gee/earth_engine_data_parser.py` | 5154 | 1 | 0 | enrich | later |  |
| `enrich/cli.py` | 5120 | 3 | 0 | enrich | later | CLI entry point for the enrichment pipeline. |
| `api/environmental_data/other/tools/__init__.py` | 5102 | 0 | 0 | enrich | later |  |
| `api/environmental_data/gee/datasets.py` | 5029 | 0 | 0 | enrich | later |  |
| `api/environmental_data/other/tools/_gee_async_export.py` | 4991 | 3 | 1 | enrich | later | Sorts coordinates to improve GEE's internal tile-caching performance." |
| `api/environmental_data/other/tools/_radnet.py` | 4964 | 0 | 1 | enrich | later |  |
| `api/environmental_data/other/tools/_nasa_eonet.py` | 4871 | 0 | 1 | enrich | later |  |
| `api/environmental_data/__init__.py` | 4647 | 0 | 1 | enrich | later |  |
| `api/environmental_data/other/tools/_geos_cf.py` | 4617 | 0 | 1 | enrich | later |  |
| `api/environmental_data/other/tools/_icmm_mines.py` | 4585 | 0 | 1 | enrich | later |  |
| `api/environmental_data/other/tools/_noaa.py` | 4560 | 0 | 1 | enrich | later |  |
| `enrich/sources/soilgrids.py` | 4551 | 2 | 0 | enrich | later | ISRIC SoilGrids — global soil property estimates at lat/lon. |
| `api/environmental_data/other/tools/_worldclim.py` | 4529 | 0 | 1 | enrich | later |  |
| `api/environmental_data/other/tools/_cmems.py` | 4428 | 0 | 1 | enrich | later |  |
| `api/environmental_data/other/tools/_inaturalist.py` | 4392 | 0 | 1 | enrich | later |  |
| `api/publication/cache.py` | 4336 | 2 | 0 | enrich | later |  |
| `api/environmental_data/unused/gee-2.py` | 4291 | 1 | 0 | enrich | later | Fetches environmental data using Google Earth Engine for a DataFrame o |
| `api/environmental_data/other/tools/_usgs_water.py` | 4288 | 0 | 1 | enrich | later |  |
| `api/environmental_data/arkin/utils.py` | 4261 | 4 | 0 | enrich | later | Finds a column from alternatives and renames it to a target name.""" |
| `api/environmental_data/other/tools/_overpass.py` | 4230 | 0 | 1 | enrich | later |  |
| `api/environmental_data/other/tools/constants.py` | 4132 | 1 | 0 | enrich | later |  |
| `api/environmental_data/nuclear_fuel_cycle/tools/_jrc.py` | 4124 | 0 | 1 | enrich | later |  |
| `api/environmental_data/other/tools/_gbif.py` | 4040 | 0 | 1 | enrich | later |  |
| `api/environmental_data/nuclear_fuel_cycle/utils.py` | 3946 | 4 | 0 | enrich | later | Converts spherical (lat/lon) coordinates to 3D Cartesian coordinates." |
| `api/environmental_data/other/tools/_mgnify.py` | 3945 | 0 | 1 | enrich | later |  |
| `api/environmental_data/unused/openaq.py` | 3909 | 0 | 2 | enrich | later | A base class for environmental API wrappers.""" |
| `api/environmental_data/nuclear_fuel_cycle/tools/_gem.py` | 3867 | 0 | 1 | enrich | later | A class that handles the GEM Global Nuclear Power Tracker database.""" |
| `api/environmental_data/other/tools/_nasa_earth_imagery.py` | 3830 | 0 | 1 | enrich | later |  |
| `api/environmental_data/other/tools/_ngsa_geochem.py` | 3774 | 0 | 1 | enrich | later |  |
| `api/environmental_data/other/tools/_noaa_cdo.py` | 3764 | 0 | 1 | enrich | later |  |
| `api/environmental_data/google/__init__.py` | 3661 | 2 | 0 | enrich | later | Checks if a bounding box is global. |
| `api/environmental_data/other/tools/_google_earth_engine.py` | 3634 | 0 | 0 | enrich | later |  |
| `api/environmental_data/other/tools/_cams.py` | 3594 | 0 | 1 | enrich | later |  |
| `enrich/sources/openmeteo_health.py` | 3541 | 2 | 0 | enrich | later | Open-Meteo Air Quality API — pollution data at lat/lon. |
| `api/gee/gee_biome_mapper.py` | 3539 | 1 | 0 | enrich | later |  |
| `api/environmental_data/other/tools/_nominatim.py` | 3538 | 0 | 1 | enrich | later |  |
| `api/environmental_data/other/tools/_emit_aerosol.py` | 3517 | 0 | 1 | enrich | later |  |
| `api/environmental_data/other/tools/_opentopography.py` | 3458 | 0 | 1 | enrich | later |  |
| `api/publication/extractors/pdf_parser.py` | 3301 | 2 | 0 | enrich | later |  |
| `api/environmental_data/other/tools/_usgs_geology.py` | 3251 | 0 | 1 | enrich | later |  |
| `enrich/sources/openmeteo.py` | 3166 | 1 | 0 | enrich | later | Open-Meteo Climate API — weather data at lat/lon. |
| `api/environmental_data/other/tools/build_ngsa_parquet.py` | 3020 | 1 | 0 | enrich | later |  |
| `api/environmental_data/other/tools/_modis_npp.py` | 2875 | 0 | 1 | enrich | later |  |
| `api/environmental_data/nuclear_fuel_cycle/tools/_wikidata.py` | 2874 | 0 | 1 | enrich | later | Retrieves global nuclear facility data using SPARQL queries.""" |
| `api/publication/apis/zenodo.py` | 2870 | 0 | 1 | enrich | later | Scans Zenodo file manifests for mapping files or metadata.""" |
| `api/environmental_data/other/tools/base.py` | 2816 | 0 | 1 | enrich | later |  |
| `enrich/local_enrich.py` | 2526 | 2 | 0 | enrich | later | Local DB enrichment: query SQLite/Parquet by coord proximity.""" |
| `api/publication/apis/doaj.py` | 2514 | 0 | 1 | enrich | later |  |
| `api/publication/apis/crossref.py` | 2434 | 0 | 1 | enrich | later | Fetches publications from Crossref API with rate limiting.""" |
| `api/environmental_data/unused/test_google.py` | 2405 | 0 | 1 | enrich | later | Set up a sample DataFrame for all tests.""" |
| `api/environmental_data/nuclear_fuel_cycle/tools/_nrc.py` | 2383 | 0 | 1 | enrich | later | Scrapes official US Nuclear Regulatory Commission (NRC) facility lists |
| `api/environmental_data/nuclear_fuel_cycle/constants.py` | 2319 | 0 | 0 | enrich | later |  |
| `enrich/sources/__init__.py` | 2270 | 4 | 0 | enrich | later | API enrichment sources registry. |
| `api/publication/apis/unpaywall.py` | 2229 | 0 | 1 | enrich | later |  |
| `api/publication/apis/lens.py` | 2207 | 0 | 1 | enrich | later |  |
| `api/environmental_data/other/tools/_macrostrat.py` | 2144 | 0 | 1 | enrich | later |  |
| `api/publication/apis/base_search.py` | 2120 | 0 | 1 | enrich | later |  |
| `api/environmental_data/nuclear_fuel_cycle/tools/_wna.py` | 1887 | 0 | 1 | enrich | later | Scrapes World Nuclear Association uranium mining data.""" |
| `api/environmental_data/other/constants.py` | 1839 | 0 | 0 | enrich | later |  |
| `api/publication/apis/arxiv.py` | 1722 | 0 | 1 | enrich | later |  |
| `api/publication/apis/mendeley.py` | 1584 | 0 | 1 | enrich | later |  |
| `api/publication/apis/ieee_xplore.py` | 1534 | 0 | 1 | enrich | later |  |
| `api/publication/apis/datacite.py` | 1533 | 0 | 1 | enrich | later |  |
| `api/publication/apis/springer_nature.py` | 1488 | 0 | 1 | enrich | later |  |
| `api/publication/apis/plos.py` | 1477 | 0 | 1 | enrich | later |  |
| `api/publication/apis/semantic_scholar.py` | 1455 | 0 | 1 | enrich | later |  |
| `api/publication/apis/dimensions.py` | 1431 | 0 | 1 | enrich | later |  |
| `api/publication/apis/core.py` | 1392 | 0 | 1 | enrich | later |  |
| `api/environmental_data/arkin/constants.py` | 1255 | 0 | 0 | enrich | later |  |
| `api/publication/apis/__init__.py` | 953 | 0 | 0 | enrich | later |  |
| `api/environmental_data/other/type_defs.py` | 746 | 0 | 1 | enrich | later | Shared type aliases for environmental data collector orchestration.""" |
| `api/publication/apis/bioarxiv.py` | 696 | 0 | 1 | enrich | later |  |
| `api/environmental_data/nuclear_fuel_cycle/tools/__init__.py` | 640 | 0 | 0 | enrich | later |  |
| `api/environmental_data/other/__init__.py` | 465 | 0 | 0 | enrich | later |  |
| `api/environmental_data/nuclear_fuel_cycle/__init__.py` | 346 | 0 | 0 | enrich | later |  |
| `api/environmental_data/google/coordinate_deduplicator.py` | 344 | 0 | 0 | enrich | later | Compatibility bridge for coordinate deduplicator imports. |
| `api/environmental_data/arkin/__init__.py` | 308 | 0 | 0 | enrich | later |  |
| `api/environmental_data/other/tools/_usgs_cmibs.py` | 278 | 0 | 0 | enrich | later | Backward-compatible USGS CMIBS module path. |
| `enrich/__init__.py` | 211 | 0 | 0 | enrich | later | Enrichment pipeline for adding environmental context to coordinates. |
| `api/gee/__init__.py` | 0 | 0 | 0 | enrich | later | duplicate of defaults.py |
| `api/publication/__init__.py` | 0 | 0 | 0 | enrich | later | duplicate of defaults.py |
| `api/publication/extractors/__init__.py` | 0 | 0 | 0 | enrich | later | duplicate of defaults.py |
| `metadata/manager.py` | 34804 | 0 | 1 | metadata | adapt | A unified class to handle the cleaning, processing, and enrichment of  |
| `upstream/metadata/processor.py` | 30181 | 2 | 4 | metadata | adapt | Raised when metadata size guardrails are violated.""" |
| `upstream/metadata/partition.py` | 19115 | 3 | 1 | metadata | adapt | Return matched host keyword (whole-word, case-insensitive) or ``None`` |
| `metadata/enrichment.py` | 18592 | 0 | 1 | metadata | adapt |  |
| `metadata/file_workflow.py` | 15208 | 13 | 0 | metadata | adapt | File-based metadata enrichment workflow. |
| `upstream/metadata/constants.py` | 6353 | 0 | 0 | metadata | adapt |  |
| `metadata/constants.py` | 6239 | 0 | 0 | metadata | adapt |  |
| `upstream/metadata/cache.py` | 4810 | 0 | 1 | metadata | adapt | Manages a persistent SQLite cache for dataset and run processing statu |
| `metadata/__init__.py` | 337 | 0 | 0 | metadata | adapt | Metadata processing and enrichment utilities.""" |
| `upstream/metadata/__init__.py` | 0 | 0 | 0 | metadata | adapt | duplicate of defaults.py |
| `upstream/upstream.py` | 27960 | 1 | 1 | pipeline | adapt | Constructs the new Amplicon Workflow Process Monitor Layout.""" |
| `upstream/cli.py` | 1736 | 1 | 0 | pipeline | adapt | CLI entry point for the upstream pipeline.""" |
| `upstream/__init__.py` | 0 | 0 | 0 | pipeline | adapt | duplicate of defaults.py |
| `upstream/sequences/analysis.py` | 49790 | 5 | 5 | qc | adopt |  |
| `infer/infer_region.py` | 30396 | 14 | 1 | qc | adopt |  |
| `qc/validation/_metadata.py` | 25553 | 0 | 2 | qc | adopt |  |
| `infer/generate_dataset_report.py` | 25421 | 5 | 0 | qc | adopt |  |
| `qc/visualization/main.py` | 23001 | 5 | 0 | qc | adopt |  |
| `upstream/sequences/primers/probebase.py` | 22087 | 10 | 0 | qc | adopt |  |
| `qc/primer_qc.py` | 18802 | 0 | 1 | qc | adopt |  |
| `qc/visualization/examples.py` | 18561 | 10 | 0 | qc | adopt |  |
| `qc/pipeline.py` | 17255 | 1 | 1 | qc | adopt |  |
| `qc/validation/_samples.py` | 16428 | 0 | 1 | qc | adopt |  |
| `qc/contamination.py` | 15154 | 7 | 0 | qc | adopt |  |
| `qc/validation/main.py` | 12421 | 8 | 2 | qc | adopt |  |
| `upstream/sequences/tools/fastqc.py` | 10888 | 0 | 2 | qc | adopt | A modern wrapper for the FastQC command-line tool. |
| `upstream/sequences/processing.py` | 6498 | 1 | 0 | qc | adopt |  |
| `upstream/sequences/__init__.py` | 5917 | 3 | 0 | qc | adopt | Returns a pre-configured Rich progress bar.""" |
| `upstream/sequences/tools/cutadapt.py` | 5494 | 0 | 1 | qc | adopt | A modern wrapper for the CutAdapt command-line tool. |
| `upstream/sequences/tools/seqkit.py` | 4710 | 0 | 1 | qc | adopt | A modern wrapper for the SeqKit command-line tool. |
| `upstream/sequences/tools/constants.py` | 3662 | 0 | 0 | qc | adopt |  |
| `upstream/sequences/utils.py` | 1842 | 3 | 0 | qc | adopt |  |
| `qc/__init__.py` | 1596 | 0 | 0 | qc | adopt |  |
| `upstream/sequences/probebase.py` | 923 | 1 | 0 | qc | adopt | Backward-compatible re-exports for primer/probebase utilities. |
| `upstream/sequences/primers/__init__.py` | 546 | 0 | 0 | qc | adopt |  |
| `qc/validation/__init__.py` | 540 | 0 | 0 | qc | adopt |  |
| `upstream/sequences/tools/__init__.py` | 426 | 0 | 0 | qc | adopt |  |
| `qc/visualization/__init__.py` | 374 | 0 | 0 | qc | adopt |  |
| `dashboard/config_server.py` | 75027 | 18 | 0 | report | later |  |
| `report/generate_report.py` | 60464 | 14 | 2 | report | later |  |
| `dashboard/data_viewer.py` | 5866 | 0 | 1 | report | later | Reads the provenance.db to generate X/Y/Z error and Node stats.""" |
| `dashboard/monitor.py` | 4679 | 0 | 1 | report | later |  |
| `dashboard/server.py` | 3293 | 9 | 0 | report | later |  |
| `dashboard/__main__.py` | 117 | 0 | 0 | report | later |  |
| `dashboard/__init__.py` | 115 | 0 | 0 | report | later |  |
| `api/sequence/ena/backfill.py` | 37136 | 4 | 0 | sources | review |  |
| `api/sequence/ena/metadata_fetcher.py` | 35663 | 0 | 9 | sources | review |  |
| `api/sequence/ena/sample_parser.py` | 35184 | 2 | 5 | sources | review |  |
| `api/sequence/ena/ena_enrichment_pipeline.py` | 23137 | 2 | 2 | sources | review |  |
| `api/sequence/ena/fetcher.py` | 22124 | 0 | 1 | sources | review | ENA data fetcher.""" |
| `api/sequence/ena/metadata.py` | 20263 | 3 | 2 | sources | review |  |
| `api/sequence/ena/coordinate_fallback.py` | 18521 | 6 | 0 | sources | review |  |
| `api/sequence/ena/cache.py` | 18298 | 0 | 3 | sources | review |  |
| `api/sequence/ena/utils.py` | 16680 | 7 | 0 | sources | review | Optimized DataFrame creation using vectorized operations.""" |
| `api/sequence/ena/metadata_enrichment.py` | 15287 | 3 | 2 | sources | review |  |
| `api/sequence/ena/example_usage.py` | 13815 | 2 | 0 | sources | review |  |
| `api/sequence/ena/finder.py` | 13654 | 3 | 0 | sources | review | Calculate the great circle distance between two points in kilometers." |
| `api/sequence/ena/sequences.py` | 13037 | 0 | 2 | sources | review | Create requests session with retry logic.""" |
| `api/sequence/ena/coordinate_extractor.py` | 12622 | 0 | 3 | sources | review |  |
| `api/sequence/ena/quality_metrics.py` | 11555 | 0 | 5 | sources | review |  |
| `api/sequence/ena/hierarchical_fetcher.py` | 8343 | 0 | 3 | sources | review |  |
| `api/sequence/ena/pooled_samples.py` | 6855 | 0 | 1 | sources | review | Create internal lookup dictionary from metadata.""" |
| `api/sequence/ena/cache_batched.py` | 4591 | 0 | 2 | sources | review | Backward-compatible batched SQLite write queue. |
| `api/sequence/ena/__init__.py` | 2918 | 0 | 0 | sources | review |  |
| `api/sequence/ena/constants.py` | 868 | 0 | 0 | sources | review |  |
| `api/sequence/__init__.py` | 0 | 0 | 0 | sources | review | duplicate of defaults.py |
| `tests/test_module_compat_layers.py` | 1652 | 3 | 0 | tests | n/a |  |
| `tests/test_anndata_migration.py` | 1400 | 3 | 0 | tests | n/a |  |
| `tests/test_phase1_batch4.py` | 1316 | 1 | 0 | tests | n/a |  |
| `tests/test_phase1_batch2.py` | 1197 | 2 | 0 | tests | n/a | Tests for Phase 1 second batch: biom_utils, constants.""" |
| `tests/test_phase1_moves.py` | 1095 | 2 | 0 | tests | n/a | Tests for Phase 1 module moves: progress, dir_utils.""" |
| `tests/test_phase1_batch3.py` | 1049 | 2 | 0 | tests | n/a | Tests for Phase 1 batch 3: taxonomy, validation.""" |
| `tests/test_phase3_modules.py` | 899 | 0 | 0 | tests | n/a | Compatibility wrapper for phase 3 test imports.""" |
| `tests/test_integration_all_modules.py` | 785 | 0 | 4 | tests | n/a | Compatibility wrapper for integration test imports. |
| `tests/test_phase2_modules.py` | 329 | 0 | 0 | tests | n/a | Compatibility wrapper for phase 2 test imports.""" |
| `tests/__init__.py` | 139 | 0 | 0 | tests | n/a | Test compatibility namespace. |
| `tests/test_phase1_static_analysis.py` | 122 | 0 | 0 | tests | n/a | Compatibility wrapper for phase 1 test imports.""" |
| `primer_db.py` | 59080 | 2 | 0 | unclassified | review | Primer database (175 entries) from probeBase with IUPAC fuzzy matching |
| `api/api_loader.py` | 13716 | 7 | 1 | unclassified | review |  |
| `constants.py` | 13240 | 0 | 0 | unclassified | review |  |
| `api/geospatial/universal_finder.py` | 8695 | 1 | 1 | unclassified | review | Helper to generate node, way, and relation queries for a given OSM tag |
| `test_running_ml.py` | 7729 | 3 | 0 | unclassified | review |  |
| `api/ena/ena_cache.py` | 6946 | 7 | 0 | unclassified | review |  |
| `logger.py` | 6219 | 3 | 0 | unclassified | review |  |
| `export_gee_enrichment.py` | 5980 | 3 | 0 | unclassified | review |  |
| `api/task_registry.py` | 3078 | 0 | 1 | unclassified | review |  |
| `api/metrics_collector.py` | 2868 | 0 | 1 | unclassified | review |  |
| `api/ena/cached_fetcher.py` | 2804 | 1 | 0 | unclassified | review |  |
| `api/geospatial/client.py` | 2610 | 0 | 1 | unclassified | review |  |
| `api/session_manager.py` | 2498 | 0 | 1 | unclassified | review |  |
| `api/concurrency_control.py` | 2006 | 0 | 1 | unclassified | review |  |
| `__init__.py` | 1493 | 3 | 0 | unclassified | review |  |
| `patch_partition.py` | 1171 | 0 | 0 | unclassified | review |  |
| `api/llm/huggingface.py` | 878 | 0 | 1 | unclassified | review | Lightweight fallback MethodologyAnalyzer. |
| `verify.py` | 862 | 0 | 0 | unclassified | review |  |
| `api/ena/__init__.py` | 860 | 0 | 0 | unclassified | review | Compatibility layer for ENA imports. |
| `api/qiime/execute.py` | 624 | 0 | 0 | unclassified | review | Compatibility module exposing QIIME execution helpers. |
| `custom_tmp_config.py` | 424 | 0 | 0 | unclassified | review |  |
| `api/ena/fetcher.py` | 387 | 0 | 0 | unclassified | review | Backward-compatible ENA fetcher module. |
| `api/nuclear_fuel_cycle/__init__.py` | 311 | 0 | 0 | unclassified | review |  |
| `__main__.py` | 132 | 0 | 0 | unclassified | review | Package entry point: delegates to CLI module.""" |
| `api/llm/__init__.py` | 121 | 0 | 0 | unclassified | review |  |
| `api/qiime/__init__.py` | 102 | 0 | 0 | unclassified | review | Compatibility exports for QIIME pipeline helpers.""" |
| `api/__init__.py` | 0 | 0 | 0 | unclassified | review | duplicate of defaults.py |
| `api/environmental/__init__.py` | 0 | 0 | 0 | unclassified | review | duplicate of defaults.py |
| `api/geospatial/__init__.py` | 0 | 0 | 0 | unclassified | review | duplicate of defaults.py |
| `api/metadata/__init__.py` | 0 | 0 | 0 | unclassified | review | duplicate of defaults.py |
| `api/usgs/__init__.py` | 0 | 0 | 0 | unclassified | review | duplicate of defaults.py |
| `defaults.py` | 0 | 0 | 0 | unclassified | review |  |
| `utils/metadata_utils/manager.py` | 34769 | 0 | 1 | utils | adapt | A unified class to handle the cleaning, processing, and enrichment of  |
| `utils/data.py` | 28077 | 14 | 0 | utils | adapt |  |
| `utils/compositional.py` | 24008 | 15 | 0 | utils | adapt |  |
| `utils/faprotax.py` | 22159 | 0 | 4 | utils | adapt |  |
| `utils/analysis.py` | 17899 | 0 | 1 | utils | adapt |  |
| `utils/sqlite_lock_monitor.py` | 14765 | 4 | 4 | utils | adapt |  |
| `utils/anndata/misc.py` | 12072 | 3 | 0 | utils | adapt | Apply sparse robust CLR transform for aggregated data.""" |
| `utils/cache_manager.py` | 11918 | 1 | 1 | utils | adapt |  |
| `utils/logger.py` | 9800 | 4 | 0 | utils | adapt |  |
| `utils/pandas/misc.py` | 8543 | 6 | 0 | utils | adapt | Parses various lat/lon string formats into numeric Series.""" |
| `utils/telemetry.py` | 7937 | 1 | 1 | utils | adapt |  |
| `utils/ui/logger.py` | 7175 | 4 | 0 | utils | adapt |  |
| `utils/io/placeholder.py` | 6812 | 3 | 0 | utils | adapt | Load dataset IDs from a text file, ignoring empty/whitespace lines.""" |
| `utils/ui/dashboard.py` | 5698 | 0 | 1 | utils | adapt |  |
| `utils/credential_utils.py` | 5514 | 4 | 1 | utils | adapt |  |
| `utils/monitoring.py` | 5125 | 4 | 1 | utils | adapt |  |
| `utils/ui/progress.py` | 4973 | 2 | 4 | utils | adapt | Renders completed count/total (e.g., '3/10') with bold styling""" |
| `utils/plotting_limits.py` | 4407 | 2 | 1 | utils | adapt |  |
| `utils/io/sequences.py` | 4210 | 6 | 0 | utils | adapt |  |
| `utils/metadata_utils/anndata_helpers.py` | 4174 | 4 | 0 | utils | adapt | Filters low-quality samples and rare features (ASVs).""" |
| `utils/metadata_utils/pipeline.py` | 3329 | 3 | 0 | utils | adapt | High-level async executor function to run the full metadata processing |
| `utils/io/anndata.py` | 2012 | 13 | 0 | utils | adapt | Compatibility shim re-exporting functionality from core/io/anndata. |
| `utils/config.py` | 1226 | 2 | 0 | utils | adapt |  |
| `utils/amplicon/constants.py` | 1160 | 0 | 0 | utils | adapt |  |
| `utils/traceback_handler.py` | 824 | 1 | 0 | utils | adapt |  |
| `utils/validation.py` | 698 | 0 | 0 | utils | adapt | Compatibility shim re-exporting validation utilities from core/validat |
| `utils/biom_utils.py` | 665 | 0 | 0 | utils | adapt | Compatibility shim re-exporting BIOM utilities from core/biom_utils. |
| `utils/dir_utils.py` | 653 | 0 | 0 | utils | adapt | Compatibility shim re-exporting directory utilities from core/dir_util |
| `utils/taxonomy.py` | 653 | 0 | 0 | utils | adapt | Compatibility shim re-exporting FAPROTAX taxonomy utilities from core/ |
| `utils/progress.py` | 645 | 0 | 0 | utils | adapt | Compatibility shim re-exporting progress utilities from core/progress. |
| `utils/constants.py` | 643 | 0 | 0 | utils | adapt | Compatibility shim re-exporting constants from core/constants. |
| `utils/pandas/__init__.py` | 557 | 0 | 0 | utils | adapt |  |
| `utils/auto_tune.py` | 556 | 0 | 0 | utils | adapt |  |
| `utils/metadata_utils/__init__.py` | 519 | 0 | 0 | utils | adapt |  |
| `utils/io/__init__.py` | 458 | 0 | 0 | utils | adapt |  |
| `utils/custom_tmp_config.py` | 424 | 0 | 0 | utils | adapt | duplicate of custom_tmp_config.py |
| `utils/logging.py` | 356 | 0 | 0 | utils | adapt | Backward-compatible logging module. |
| `utils/anndata/__Init__.py` | 83 | 0 | 0 | utils | adapt |  |
| `utils/amplicon/misc.py` | 38 | 0 | 0 | utils | adapt |  |
| `utils/__init__.py` | 0 | 0 | 0 | utils | adapt | duplicate of defaults.py |
| `utils/amplicon/__init__.py` | 0 | 0 | 0 | utils | adapt | duplicate of defaults.py |
| `utils/defaults.py` | 0 | 0 | 0 | utils | adapt | duplicate of defaults.py |
| `visualization/_machine_learning.py` | 36334 | 16 | 0 | viz | later | Create an interactive confusion matrix plot using Plotly.""" |
| `visualization/machine_learning/shap.py` | 34572 | 8 | 0 | viz | later |  |
| `visualization/maps.py` | 25113 | 2 | 0 | viz | later |  |
| `visualization/__init__.py` | 17900 | 9 | 3 | viz | later | Lazy initialization of global FigureHandler instance.""" |
| `visualization/nfc.py` | 16663 | 7 | 0 | viz | later | Add a sample count annotation to the bottom-right corner of the plot." |
| `visualization/utils/utils.py` | 13911 | 2 | 1 | viz | later |  |
| `visualization/fastqc.py` | 12666 | 1 | 1 | viz | later | Generates a suite of modern, interactive FastQC plots using Plotly. |
| `visualization/statistics.py` | 11966 | 6 | 0 | viz | later | Generate a volcano plot for differential abundance results. |
| `visualization/machine_learning/validation.py` | 10839 | 4 | 0 | viz | later |  |
| `visualization/machine_learning/features.py` | 8105 | 5 | 0 | viz | later | Generates an interactive heatmap showing shared biomarkers across top  |
| `visualization/machine_learning/batch_dependency.py` | 8000 | 5 | 0 | viz | later | Calculates Eta-squared (proportion of variance explained by batch).""" |
| `visualization/machine_learning/strategy_comparison.py` | 7900 | 2 | 0 | viz | later |  |
| `visualization/metadata.py` | 7853 | 3 | 0 | viz | later | Generates 100% stacked bar charts for a primary categorical column (e. |
| `visualization/alpha_diversity.py` | 6715 | 3 | 0 | viz | later | Creates a boxplot for an alpha diversity metric with statistical annot |
| `visualization/machine_learning/evaluation.py` | 6570 | 5 | 0 | viz | later | Create an interactive confusion matrix plot using Plotly.""" |
| `visualization/sequences/placeholder.py` | 4219 | 1 | 0 | viz | later | Generates and saves a plot visualizing the predicted alignment regions |
| `visualization/nuclear_fuel_cycle/main.py` | 3196 | 2 | 0 | viz | later |  |
| `visualization/beta_diversity.py` | 2831 | 1 | 0 | viz | later | Generate ordination plot (PCA/PCoA/MDS). |
| `visualization/machine_learning/__init__.py` | 1048 | 0 | 0 | viz | later |  |
| `visualization/machine_learning/taxa_labels.py` | 918 | 2 | 0 | viz | later | Simplifies a taxon string to its most specific informative label.""" |
| `visualization/machine_learning/style.py` | 890 | 1 | 0 | viz | later |  |
| `visualization/utils/__init__.py` | 380 | 0 | 0 | viz | later |  |
| `visualization/sequences/__init__.py` | 0 | 0 | 0 | viz | later | duplicate of defaults.py |

---

## Refined statuses (after the qc + sources deep reads)

Refinement sources: `tmp/deepread-qc.md` (19 modules) and `tmp/deepread-sources.md` (~45 modules). Rows above are superseded where noted. Every headline claim below was re-checked against the code; two did not hold and are marked refuted.

### qc layer (25 modules)

**Adopt as-is (7):** `qc/__init__.py`, `qc/validation/__init__.py`, `qc/validation/main.py`, `qc/visualization/__init__.py`, `upstream/sequences/probebase.py`, `upstream/sequences/primers/__init__.py`, `primer_db.py` (data only, superseded by the probeBase fetcher).

**Adapt (18):** `qc/primer_qc.py` (run cutadapt once per file for all primers, hoist the reverse complement out of the per-primer loop, use dnaio instead of Biopython, parameterise every hardcoded threshold, drop the HTML report); `qc/pipeline.py` (drop the report stub); `qc/contamination.py` (see pending); `upstream/sequences/analysis.py` (drop VsearchAnalyzer, salvage the dereplication recipe into engines, single V_REGIONS); `infer/infer_region.py` + `infer/generate_dataset_report.py` (consolidate V_REGIONS, fix temp cleanup and unquoted args); `qc/validation/_metadata.py` (see pending).

**Dropped:** HTML report generator (writes CSV under an `.html` name) and its pipeline stub; `VsearchAnalyzer`; `seqtk` dependency; Biopython in hot loops; four divergent V_REGIONS tables; five IUPAC tables; four primer-detection implementations.

**Pending verification:** contamination reference path builds clean `db_score`/`freq_score`/`ubiq_score` and combines via `endswith("_score")`, so the reported KeyError is **refuted** by inspection (subagent line refs were off); no multi-argument `logger` call exists in `qc/`, so that TypeError claim is **refuted**; `_metadata.py::harmonize_units` dividing distances with median > 1000 by 100 remains **unverified** (depth-corruption risk); `infer_region.py` temp cleanup disabled and `shell=True` remains **unverified**.

### sources layer (~45 modules)

**Adopt:** `ena/{cache, metadata_fetcher, sample_parser, metadata_enrichment, coordinate_extractor, hierarchical_fetcher, quality_metrics, pooled_samples, constants}.py`; `metadata/{manager, file_workflow, constants}.py`; `config/{config_schema, gee_config_schema}.py`; `core/{auto_tune, biom_utils, dir_utils, progress, validation, constants}.py`; `cli/{fetch, publication_enrichment}.py`.

**Consolidate:** keep one ENA fetch generation (Gen-3 `metadata_fetcher.py`) and drop the other two; one `MetadataManager`; one ENA URL constant; one cache TTL policy.

**Dropped:** `finder.py` (references `sqlite3` without importing it, `self.logger` inside a module-level function, a `spatial_index` table and `cache_manager.clear_expired()` that do not exist); Gen-1 `sequences.py::MetadataFetcher` (`NameError` on `auto_start_progress` at construction); `metadata/enrichment.py` (TODO-marked deprecated, logic re-inlined elsewhere).

**Pending:** cache default 7 days in code versus 365 in config; geocoding and ENVO caches carry no TTL and default off; `SOILGRIDS_API_URL` contains a stray space (`v 2.0`); legacy probeBase endpoints need re-verification against the 2025 rebuild.

### External API surface (for our sources layer)

ENA portal (`search`, `filereport`, `searchFields`), BioSamples, OLS ENVO, NCBI eutils (`esearch`, `esummary`, `elink`), EuropePMC, Crossref, Semantic Scholar, OBO purl, Nominatim. Auth: optional NCBI key; ENA wants an email in the user agent.
