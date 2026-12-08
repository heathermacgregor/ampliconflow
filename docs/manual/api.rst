API reference
=============

The public surface is the command line. These pages exist so a change to a module's
contract is visible in the documentation, not only in the tests.

Package
-------

.. automodule:: ampliconflow
   :members:

Pipeline
--------

.. automodule:: ampliconflow.pipeline
   :members: run_pipeline, read_manifest

Trees
-----

.. automodule:: ampliconflow.tree
   :members: build_tree, TreeRun

Platform inference
------------------

.. automodule:: ampliconflow.qc.platform
   :members: profile_file, summarise, FileProfile, Call

Provenance
----------

.. automodule:: ampliconflow.provenance
   :members: Step, record, record_chain, load, digest

Compositional transforms
------------------------

.. automodule:: ampliconflow.transforms
   :members: prevalence_filter, relative, clr, aitchison, hellinger, bray_curtis, chain

Release writer
--------------

.. automodule:: ampliconflow.publish.release
   :members: write_release

Random matrix theory
--------------------

.. automodule:: ampliconflow.rmt
   :members: rmt_test, rmt_from_matrix, rmt_from_counts_matrix, marchenko_pastur,
             plot_spectrum

Co-occurrence networks
----------------------

.. automodule:: ampliconflow.network_rmt
   :members: rmt_network, structure, partition, plot_structure, plot_network

Spatial statistics
------------------

.. automodule:: ampliconflow.spatial
   :members: empirical_variogram, fit_variogram, ordinary_kriging, leave_one_out, analyse_spatial

Distances
---------

.. automodule:: ampliconflow.distances
   :members: distance, METRICS

Circular-law spectra
--------------------

.. automodule:: ampliconflow.may_spectrum
   :members: random_community_matrix, spectrum, circular_law_radius, plot_complex_spectrum

Partial information decomposition
---------------------------------

.. automodule:: ampliconflow.pid
   :members: entropy, mutual_information, decompose, pid_test

Differential abundance
----------------------

.. automodule:: ampliconflow.daa
   :members: differential_abundance, entropy

Spectral unmixing
-----------------

.. automodule:: ampliconflow.unmixing
   :members: unmix

Release analysis
----------------

.. automodule:: ampliconflow.release_analysis
   :members: analyse_release

Release tree
------------

.. automodule:: ampliconflow.release_tree
   :members: build_from_release, refresh_contract

Analysis stage
--------------

.. automodule:: ampliconflow.analysis_stage
   :members: write_analysis
