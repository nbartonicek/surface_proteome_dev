# ---------------------------------------------------------------------------
# 53_cite_assert.R
#
# Guard for downstream scripts: source this file and call assert_cite(obj)
# straight after readRDS() of any object that should carry the final CITE
# normalisation (written by 53a.attach_cite_to_objects.R, decision in report
# 53.CITE_normalisation_final.Rmd).
#
# It stops - never warns - if the object is missing the assays, the
# reductions or the provenance record, or if the record is from a different
# decision version than the one the calling script expects. That way a
# script cannot silently run on an object built before the decision, or on
# a re-normalised copy nobody signed off.
#
#   source("53_cite_assert.R")
#   obj <- readRDS("../results/joint_umap/cache/joint_LK1-6_harmony_CITE_v2.rds")
#   assert_cite(obj)
#
# CITE_v2 (19 Oct 2026, 53b) adds the adopted joint DSB layer. A script that
# deliberately reads a v1 object passes expected_version = "CITE_v1".
# ---------------------------------------------------------------------------

# The decision version this helper checks for. Bump it together with
# CITE_VERSION in 53a / 53b only when the normalisation decision changes.
CITE_EXPECTED_VERSION <- "CITE_v2"

# Check one Seurat object for the final CITE layers and their provenance.
# Returns the provenance list invisibly so callers can print or log it.
assert_cite <- function(obj, expected_version = CITE_EXPECTED_VERSION) {
  # Provenance record written by 53a; its absence means the object predates
  # the decision.
  prov <- obj@misc$cite_normalisation
  if (is.null(prov)) stop("No @misc$cite_normalisation - object was not built by 53a.attach_cite_to_objects.R")
  if (!identical(prov$version, expected_version))
    stop(sprintf("CITE provenance version is '%s', expected '%s'", prov$version, expected_version))

  # Assays and reductions the decision says every object must carry.
  missing_assays <- setdiff(c("ADT", "CITE_DSB"), SeuratObject::Assays(obj))
  if (length(missing_assays) > 0) stop("Missing assays: ", paste(missing_assays, collapse = ", "))
  missing_red <- setdiff(c("apca.dsb", "harmony_cite", "adt.umap.harmony"), SeuratObject::Reductions(obj))
  if (length(missing_red) > 0) stop("Missing reductions: ", paste(missing_red, collapse = ", "))

  # Every cell flagged as having ADT must actually be in the DSB assay -
  # catches a subset() that dropped the assay but kept the flag.
  if (!"has_adt" %in% colnames(obj@meta.data)) stop("Missing meta.data column has_adt")
  adt_cells <- colnames(obj)[obj$has_adt]
  if (!all(adt_cells %in% colnames(obj[["CITE_DSB"]])))
    stop("Cells flagged has_adt are missing from the CITE_DSB assay")

  # v2 objects must also carry the joint DSB layer and its cell flag, with
  # every joint cell also present in the per-run layer.
  if (identical(expected_version, "CITE_v2")) {
    if (!"CITE_DSB_joint" %in% SeuratObject::Assays(obj)) stop("Missing assay CITE_DSB_joint")
    if (!"has_adt_joint" %in% colnames(obj@meta.data)) stop("Missing meta.data column has_adt_joint")
    jc <- colnames(obj)[obj$has_adt_joint]
    if (!all(jc %in% colnames(obj[["CITE_DSB_joint"]]))) stop("Cells flagged has_adt_joint are missing from CITE_DSB_joint")
    if (is.null(prov$joint_cutoffs)) stop("Missing joint_cutoffs in the provenance record")
  }

  invisible(prov)
}
