API reference
=============

The command line is the public surface. These pages exist for a second reason. A change to a module contract must show in the documentation, and not only in the tests.

The modules are grouped by the question that they answer. They are not grouped in the order that they were written.

.. contents:: On this page
   :local:
   :depth: 2

Analyses
--------

Alpha diversity
~~~~~~~~~~~~~~~

Diversity within one sample: richness, evenness and dominance. Also the grouped tests that compare these values between the levels of one factor.

.. automodule:: ampliconflow.analysis
   :members: alpha_diversity, rarefaction_curve, group_tests

Beta diversity and ordination
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

Distances between samples, and the ordinations that put the samples in a low-dimensional space.

.. automodule:: ampliconflow.distances
   :members: distance, METRICS

.. automodule:: ampliconflow.analysis
   :no-index:
   :members: pcoa, pca, beta_rarefaction

Community tests
~~~~~~~~~~~~~~~

Tests on the distance matrix. The tests answer two questions. Do the groups differ? Do they also differ in spread?

.. automodule:: ampliconflow.analysis
   :no-index:
   :members: permanova, permdisp, permanova_model

Phylogenetic analyses
~~~~~~~~~~~~~~~~~~~~~

Branch-length summaries and tree-based distances.

.. automodule:: ampliconflow.analysis
   :no-index:
   :members: faith_pd_table, unifrac

Niche, indicator and differential abundance
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

Which taxa are associated with a factor. How broadly the taxa are distributed. Whether the abundance of a taxon differs between levels.

.. automodule:: ampliconflow.analysis
   :no-index:
   :members: levins_niche_breadth, niche_overlap

.. automodule:: ampliconflow.daa
   :members: differential_abundance

Spectral unmixing
~~~~~~~~~~~~~~~~~

Endmember profiles and mixing weights, for samples that are a mixture of a few sources.

.. automodule:: ampliconflow.unmixing
   :members: unmix

Partial information decomposition
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

How much of the information that two taxa carry about an outcome is shared, unique or synergistic.

.. automodule:: ampliconflow.pid
   :members: entropy, mutual_information, decompose, pid_test

Random matrix theory and networks
---------------------------------

Spectral test
~~~~~~~~~~~~~

Is the correlation matrix more structured than noise?

.. automodule:: ampliconflow.rmt
   :members: rmt_test, rmt_from_matrix, rmt_from_counts_matrix, marchenko_pastur,
             marchenko_pastur_density, plot_spectrum

Co-occurrence networks
~~~~~~~~~~~~~~~~~~~~~~

Edges above a stated threshold, and the structure of the graph that they form.

.. automodule:: ampliconflow.network_rmt
   :members: rmt_network, structure, partition, plot_structure, plot_network

Circular law and stability
~~~~~~~~~~~~~~~~~~~~~~~~~~

Spectra of non-symmetric community matrices. This method applies to a directed interaction matrix. It does not apply to a correlation matrix.

.. automodule:: ampliconflow.may_spectrum
   :members: random_community_matrix, spectrum, circular_law_radius, plot_complex_spectrum

Spatial statistics
------------------

Variogram estimation, model fitting, and kriging with cross-validation.

.. automodule:: ampliconflow.spatial
   :members: empirical_variogram, fit_variogram, ordinary_kriging, leave_one_out, analyse_spatial

Compositional transforms and normalisation
------------------------------------------

Closure, log-ratios and size factors. Each function documents the zero handling that it uses.

.. automodule:: ampliconflow.transforms
   :members: prevalence_filter, relative, tss, clr, alr, ilr, hellinger, rle, tmm, css,
             bray_curtis, aitchison

Infrastructure
--------------

Platform inference
~~~~~~~~~~~~~~~~~~

Instrument, chemistry and encoding, inferred from the reads themselves.

.. automodule:: ampliconflow.qc.platform
   :members: profile_file, summarise, FileProfile, Call

Provenance
~~~~~~~~~~

The record of what produced each number: tool, version, parameters, inputs, outputs and time.

.. automodule:: ampliconflow.provenance
   :members: Step, record, record_chain, load, digest

Release analysis and tree
~~~~~~~~~~~~~~~~~~~~~~~~~

Computing analyses and trees for a release that no longer has its run directory. Also the repair of the release contract after that work.

.. automodule:: ampliconflow.release_analysis
   :members: analyse_release

.. automodule:: ampliconflow.release_tree
   :members: build_from_release, refresh_contract

Analysis stage
~~~~~~~~~~~~~~

Running the analyses during publish, and writing them into the release.

.. automodule:: ampliconflow.analysis_stage
   :members: write_analysis

Pipeline and trees
~~~~~~~~~~~~~~~~~~

.. automodule:: ampliconflow.pipeline
   :members: run_pipeline, read_manifest

.. automodule:: ampliconflow.tree
   :members: build_tree, TreeRun, faith_pd
