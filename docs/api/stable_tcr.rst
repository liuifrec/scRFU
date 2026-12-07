Stable TCR APIs
================

Preprocessing
-------------

.. automodule:: scrfu.pp
   :members:

Adapters
--------

.. automodule:: scrfu.adapters
   :members:

Input/output
------------

.. automodule:: scrfu.io
   :members:

Analysis namespace
------------------

``scrfu.tl`` is the supported analysis namespace. Assignment policies and
threshold semantics are explicit; reference coverage is descriptive and is not
an out-of-distribution probability.

.. automodule:: scrfu.tl
   :members:
   :imported-members:

Plotting
--------

Plotting is optional and importing core scRFU does not import Matplotlib.
All drawing functions return the plot Axes. See :doc:`../publication_figures`
for shared heatmap scales/colorbar axes, abundance palette/order and the
documented missingness correction. Existing V(D)J preparation stays separate.

.. automodule:: scrfu.pl
   :members:
   :imported-members:

The unreleased V(D)J additions use typed preparation results exported by
``scrfu.tl``. See :doc:`../visualization` for identity definitions, units,
missing-data behavior and examples. Preparation and drawing never execute RFU
assignment, clonotype calling, embedding fitting or sequence-distance inference.

Regulatory development APIs
---------------------------

The regulatory lookup, overlap, locus and variant-to-target association network interfaces
are experimental additions to the unreleased 0.5 line. Their ``scrfu.tl``
preparation objects carry coverage and provenance; ``scrfu.pl`` drawing follows
the same supplied-Axes/returned-Axes contract. See
:doc:`../regulatory_local_evidence` for complete scopes and limitations.
