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
