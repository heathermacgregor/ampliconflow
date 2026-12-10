API reference
=============

The public surface is the command line. These pages exist so a change to a module's contract is
visible in the documentation, not only in the tests. Modules are grouped by the question they
answer, not by the order they were written.

.. contents:: On this page
   :local:
   :depth: 2

Analyses
--------

Alpha diversity
~~~~~~~~~~~~~~~

Diversity within a sample: richness, evenness, dominance, and the grouped tests that compare
them between levels of one factor.

.. automodule:: ampliconflow.analysis
   :members: alpha_diversity, rarefaction_curve, group_tests

Beta diversity and ordination
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

Distances between samples, and the ordinations that place them in a low-dimensional space.

.. automodule:: ampliconflow.distances
   :members: distance, METRICS

.. automodule:: ampliconflow.analysis
   :members: pcoa, pca, beta_rarefaction

Community tests
~~~~~~~~~~~~~~~

Tests on the distance matrix: do the groups differ, and do they differ in spread as well as
position.

.. automodule:: ampliconflow.analysis
   :members: permanova, permdisp, permanova_model

Phylogenetic analyses
~~~~~~~~~~~~~~~~~~~~~

Branch-length summaries and tree-based distances.

.. automodule:: ampliconflow.analysis
   :members: faith_pd_table, unifrac

Niche, indicator and differential abundance
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

Which taxa are associated with a factor, how broadly they are distributed, and whether their
abundance differs between levels.

.. automodule:: ampliconflow.analysis
   :members: levins_niche_breadth, niche_overlap

.. automodule:: ampliconflow.daa
   :members: differential_abundance

Spectral unmixing
~~~~~~~~~~~~~~~~~

Endmember profiles and mixing weights when samples are mixtures of a few sources.

.. automodule:: ampliconflow.unmixing
   :members: unmix

Partial information decomposition
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

How much of the information two taxa carry about an outcome is shared, unique or synergistic.

.. automodule:: ampliconflow.pid
   :members: entropy, mutual_information, decompose, pid_test

Random matrix theory and networks
---------------------------------

Spectral test
~~~~~~~~~~~~~

Is the correlation matrix more structured than noise.

.. automodule:: ampliconflow.rmt
   :members: rmt_test, rmt_from_matrix, rmt_from_counts_matrix, marchenko_pastur,
             marchenko_pastur_density, plot_spectrum

Co-occurrence networks
~~~~~~~~~~~~~~~~~~~~~~

Edges above a stated threshold, and the structure of the resulting graph.

.. automodule:: ampliconflow.network_rmt
   :members: rmt_network, structure, partition, plot_structure, plot_network

Circular law and stability
~~~~~~~~~~~~~~~~~~~~~~~~~~

Spectra of non-symmetric community matrices. Applies to a directed interaction matrix, not to a
correlation matrix.

.. automodule:: ampliconflow.may_spectrum
   :members: random_community_matrix, spectrum, circular_law_radius, plot_complex_spectrum

Spatial statistics
------------------

Variogram estimation, model fitting and kriging with cross-validation.

.. automodule:: ampliconflow.spatial
   :members: empirical_variogram, fit_variogram, ordinary_kriging, leave_one_out, analyse_spatial

Compositional transforms and normalisation
------------------------------------------

Closure, log-ratios and size factors, each with the zero handling it uses.

.. automodule:: ampliconflow.transforms
   :members: prevalence_filter, relative, tss, clr, alr, ilr, hellinger, rle, tmm, css,
             bray_curtis, jaccard

Infrastructure
--------------

Platform inference
~~~~~~~~~~~~~~~~~~

Instrument, chemistry and encoding inferred from the reads themselves.

.. automodule:: ampliconflow.qc.platform
   :members: profile_file, summarise, FileProfile, Call

Provenance
~~~~~~~~~~

The record of what produced each number: tool, version, parameters, inputs, outputs and time.

.. automodule:: ampliconflow.provenance
   :members: Step, record, record_chain, load, digest

Release analysis and tree
~~~~~~~~~~~~~~~~~~~~~~~~~

Computing analyses and trees for a release that no longer has its run directory, and repairing
the release contract afterwards.

.. automodule:: ampliconflow.release_analysis
   :members: analyse_release

.. automodule:: ampliconflow.release_tree
   :members: build_from_release, refresh_contract

Analysis stage
~~~~~~~~~~~~~~

Running the analyses during publish and writing them into the release.

.. automodule:: ampliconflow.analysis_stage
   :members: write_analysis

Pipeline and trees
~~~~~~~~~~~~~~~~~~

.. automodule:: ampliconflow.pipeline
   :members: run_pipeline, read_manifest

.. automodule:: ampliconflow.tree
   :members: build_tree, TreeRun, faith_pd
