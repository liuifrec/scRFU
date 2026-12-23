Result objects
==============

Public result objects are structured containers whose tables and provenance
fields are tracked in the public API snapshot.

.. autosummary::
   :nosignatures:

   scrfu.tl.RFUTableResult
   scrfu.tl.ScverseRFUResult
   scrfu.tl.RFUPseudobulkResult
   scrfu.tl.RFUStateSupportResult
   scrfu.tl.ReceptorRecurrenceResult
   scrfu.tl.RFUStateComparisonResult
   scrfu.tl.RFUStateDynamicsBatch
   scrfu.tl.RFUStateDynamicsStream
   scrfu.alfu_isotype.ALFUIsotypeChanges
   scrfu.tl.RFUStateDynamicsResult
   scrfu.tl.RFUOverlapResult
   scrfu.tl.VDJdbReference
   scrfu.tl.VDJdbEvidenceSummary
   scrfu.tl.AntigenContextResult
   scrfu.tl.AntigenPermutationResult
   scrfu.tl.RFULongitudinalResult
   scrfu.tl.LongitudinalCompartmentResult
   scrfu.tl.TransferCohortResult
   scrfu.tl.RegulatoryEvidenceSchema
   scrfu.tl.RegulatoryTriangulationResult
   scrfu.tl.RegulatoryOverlapSummary
   scrfu.tl.RegulatoryEvidenceSource
   scrfu.tl.RegulatoryLookupResult
   scrfu.tl.RegulatoryLocusResult
   scrfu.tl.RegulatoryNetworkResult
   scrfu.tl.RegulatoryOverlapPlot
   scrfu.adapters.AdapterResult
   scrfu.io.ReceptorCacheData

Visualization preparation results
---------------------------------

These unreleased 0.5 development types use the public ``scrfu.tl`` import paths
below. Tables retain complete counts,
denominators and exclusions independently of display limits. See
:doc:`../visualization` for units and the longitudinal reference-policy audit.

.. autosummary::
   :nosignatures:

   scrfu.tl.ReceptorPlotData
   scrfu.tl.EmbeddingPlotData
   scrfu.tl.VJUsageResult
   scrfu.tl.SpectratypeResult
   scrfu.tl.MembershipResult
   scrfu.tl.LongitudinalPresenceResult
