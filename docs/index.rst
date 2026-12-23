.. _scrfu-software-documentation:

T-cell repertoire analysis with scRFU
=====================================

.. container:: intro

   scRFU uses a fixed reference to group T-cell receptor β chains into
   repertoire functional units (RFUs). Compare RFUs across cells and visits,
   or trace their genetic associations.

.. container:: routes

   :doc:`Try the synthetic quickstart <tutorial>`
   :doc:`Browse five examples <applications>`

.. rst-class:: workflow

Follow RFUs across visits
-------------------------

.. image:: images/overview/repertoires.svg
   :alt: A fixed reference groups TCR beta chains into RFUs A, B and C. The three schematic profiles change across visits.

Can an RFU persist while its receptors change? Compare receptor and RFU
profiles within each donor, then inspect the cells and tissues where each
RFU occurs. Keep missing visits distinct from visits with zero qualified
receptors.

.. container:: guides

   :doc:`Compare visits <longitudinal>`
   :doc:`Annotate cells <scverse_tutorial>`
   :doc:`Plot V(D)J data <visualization>`

.. rst-class:: workflow

Trace a variant across QTLs
---------------------------

.. image:: images/overview/variants.svg
   :alt: In this schematic a single variant links to an RFU, a gene and an accessible peak through three supplied associations.

Do expression and chromatin accessibility signals share an RFU-associated
variant? Compare quantitative trait loci (QTLs) by genome build, position
and ordered alleles. Overlap alone cannot establish colocalization or
causality.

.. container:: guides

   :doc:`Match variants <regulatory_triangulation>`
   :doc:`Plot loci, overlaps and networks <regulatory_local_evidence>`

.. rst-class:: reference-note

Comparing studies?
------------------

Check that both studies use the same RFU reference before connecting genetic
associations to cells. Identical RFU numbers alone cannot establish that correspondence.

.. rst-class:: entry

Start without external data
---------------------------

The :doc:`synthetic quickstart <tutorial>` uses mock assignments.
After `installing scRFU <https://github.com/liuifrec/scRFU#installation>`_,
run this command to produce 12 receptor rows, six sample profiles and a run manifest.

.. code-block:: bash

   python -m scrfu.tutorial --outdir ./scrfu-demo

.. rst-class:: entry

Work with public cells
----------------------

The :doc:`128-cell notebook <public_scverse_notebook>` pairs RNA and
receptor data in AnnData and MuData. Use verified saved assignments
or :doc:`set up the external RFU backend <first_real_rfu>` with R and
separately obtained reference files.

.. rst-class:: directory

All guides
----------

.. toctree::
   :maxdepth: 1
   :caption: Getting started

   current_status
   tutorial
   first_real_rfu
   configuration
   scverse_tutorial
   public_scverse_notebook

.. toctree::
   :maxdepth: 1
   :caption: Analyses and figures

   applications
   visualization
   publication_figures
   saved_assignment_plots
   longitudinal
   receptor_recurrence
   trajectory
   state_support
   state_comparison
   state_dynamics
   alfu_isotype
   tissue
   alfu
   regulatory_triangulation
   regulatory_figure_guide
   regulatory_local_evidence

.. toctree::
   :maxdepth: 1
   :caption: API and data structures

   api/index
   scverse_storage_schema
   scirpy_interoperability_scope
   vdj_api_review
   software_contribution
   software_integration_scope

.. toctree::
   :maxdepth: 1
   :caption: Versions and verification

   release_notes_0.4.1
   software_verification
   release_licensing_boundary
   release_review_0.5
   archive

.. container:: status

   These pages cover unreleased development version |release|.
   For published v0.4.1, see the :doc:`release notes <release_notes_0.4.1>`.
   The public notebook and experimental regulatory plots require a development checkout.
