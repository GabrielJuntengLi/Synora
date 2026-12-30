# GetSpatialMetrics ----
#' @title GetSpatialMetrics
#' @description Summarise fixed Synora compartments and signed-distance features
#'   from \code{GetBoundary()} and \code{GetDist2Boundary()} output.
#'
#' @param INPUT A data frame, named list of data frames, or a data frame split
#'   by \code{SAMPLE_COLUMN}.
#' @param ANNO_COLUMN Fixed compartment annotation column returned by
#'   \code{GetBoundary()}. Default \code{"SynoraAnnotation"}.
#' @param BOUNDARY_ANNO_COLUMN Optional stratified boundary column returned by
#'   \code{GetBoundary()}. Default \code{"SynoraBoundaryAnnotation"}.
#' @param DISTANCE_COLUMN Signed distance column returned by
#'   \code{GetDist2Boundary()}. Default \code{"Distance2Boundary"}. Deep-nest
#'   weights are calculated as \code{log1p(distance / scale)}, where
#'   \code{scale} is the sample's median positive Nest distance. This makes
#'   weighted composition invariant to a uniform change in distance units.
#' @param CELL_TYPE_COLUMN Optional cell-type column. When supplied without
#'   \code{CELL_TYPES_OF_INTEREST}, its non-missing labels are auto-detected as
#'   one group each.
#' @param CELL_TYPES_OF_INTEREST Optional cell-type group specification. A
#'   named list defines named, possibly overlapping groups. A character vector
#'   or unnamed single-value list entry defines one group named after that
#'   value. Unnamed multi-value groups are not allowed.
#' @param INPUT_LABEL_COLUMN Optional numeric binary or continuous label supplied
#'   to \code{GetBoundary()}. Values are validated against the upstream
#'   \code{AnnotationRange} attribute when available; otherwise, they must lie
#'   in the interval from 0 to 1. Means are reported for each compartment/group slice.
#' @param MIN_RELIABLE_N Retired in 1.4.0. Leave NULL and pass the shared
#'   count floor to [ApplySpatialQC()] after derivation.
#' @param QC_THRESHOLDS Retired in 1.4.0. Leave NULL and pass any study
#'   thresholds to [ApplySpatialQC()] after derivation.
#' @param GRADIENT_GROUPS Optional character vector of group names. Both
#'   panels fit every named group by default. Explicit names restrict the
#'   requested fits. For analysis selection, filter after derivation.
#' @param RAREFACTION_N Optional common subsample size for
#'   \code{Rarefied_Richness}. A positive integer requests a shared depth.
#'   With \code{SKIP_RAREFIED_RICHNESS = FALSE}, \code{NULL} selects the
#'   floor of the 10th percentile of valid slide capacities per cohort.
#'   This affects only
#'   \code{Rarefaction_N} and \code{Rarefied_Richness}; it does not discard
#'   cells or alter any other reported metric.
#' @param COHORT_COLUMN Optional cohort column for cohort-level rarefaction.
#'   Each sample must have one non-missing cohort value. When omitted, all
#'   samples in a batch are treated as one cohort.
#' @param SAMPLE_COLUMN Optional sample column for splitting a single data frame.
#' @param SAMPLE_ID Optional identifier included in a single output row.
#' @param BOUNDARY_SCORE_COLUMN Optional per-cell boundary score column
#'   produced by \code{GetBoundary()} (\code{Mixedness x Orientedness}).
#'   Default \code{"BoundaryScore"}. This is the only optional per-cell score
#'   the module consumes: mixedness, orientedness, and neighbourhood-count
#'   columns are not summarised separately. When \code{NULL} or absent from
#'   \code{INPUT}, the boundary-score-derived columns of
#'   \code{$AuxiliaryScores} and \code{$DistanceCorrelations} are \code{NA};
#'   an absent non-\code{NULL} column emits one message so the caller knows
#'   the feature was skipped.
#' @param DISTANCE_BIN_BREAKS Optional numeric vector of strictly increasing
#'   bin edges applied to \code{DISTANCE_COLUMN} for \code{Distance_Entropy}
#'   and the \code{Resolved_Bin_Breaks} column of \code{$DistanceShape}.
#'   Default \code{NULL} derives fixed-width symmetric breaks from
#'   \code{DISTANCE_BIN_WIDTH}. Finite distances outside explicit breaks are
#'   excluded from the bin summaries.
#' @param DISTANCE_BIN_WIDTH Optional positive numeric width of the distance
#'   bins used when \code{DISTANCE_BIN_BREAKS} is \code{NULL}, expressed in
#'   the units of \code{DISTANCE_COLUMN} (micrometres in the standard Synora
#'   pipeline). Default \code{NULL} inherits the upstream \code{GetBoundary()}
#'   neighbourhood radius recorded in \code{SynoraParameters}, falling back
#'   to \code{10} when no radius is available; the resolved value and its
#'   source are recorded as \code{DistanceBinWidth} and
#'   \code{DistanceBinWidthSource} in \code{SynoraParameters}. Breaks are
#'   symmetric around zero with \code{0} as a bin edge, so signed distance
#'   keeps its direction: bins on the negative side are labelled
#'   \code{Outward} and bins on the positive side \code{Nestward}. In batch
#'   mode the breaks are derived once from the pooled finite distances within
#'   each cohort, so every sample shares identical bin edges and bin
#'   fractions are comparable across samples.
#' @param DISTANCE_SIGN_TOLERANCE Non-negative numerical tolerance used to
#'   validate the signed-distance convention against observed data (Boundary
#'   distances approximately zero, Nest distances non-negative with positive
#'   observations, Outside distances non-positive). Default \code{1e-6}.
#'   Contradictory observed signs override recorded metadata and mark the
#'   sample \code{DirectionUnverified}.
#' @param GRADIENT_DISTANCE_UNIT Positive physical distance unit (in the units
#'   of \code{DISTANCE_COLUMN}, micrometres in the standard pipeline) used to
#'   scale positive Nest distance in the \code{$InfiltrationGradient} binomial
#'   model. Default \code{10} (per 10 micrometres). The scaling is explicit
#'   and comparable across samples rather than sample-standardized.
#' @param RENYI_ALPHAS Numeric vector of non-negative, non-duplicated alpha
#'   values for the Rényi entropy profile in \code{$Diversity}. Defaults to
#'   \code{NULL} in core and \code{c(0, 1, 2, Inf)} in extended. An explicit
#'   vector enables those orders in either set. Order 1 is returned as Shannon.
#' @param MAD_CONSTANT Scale constant for \code{stats::mad()} in
#'   \code{Distance_MAD}. Default \code{1.4826}, the asymptotically
#'   normal-consistent constant. Other packages sometimes use constant
#'   \code{1}; the recorded \code{MadConstant} in \code{SynoraParameters}
#'   makes the convention explicit.
#' @param SKIP_INFILTRATION_GRADIENT Logical (default \code{FALSE}). When
#'   \code{TRUE}, the \code{$InfiltrationGradient} binomial fits - the most
#'   expensive table on large slides - are omitted from the result and their
#'   flattened features are not produced.
#' @param SKIP_DISTANCE_CORRELATIONS Logical. Defaults to \code{TRUE} in
#'   core and \code{FALSE} in extended. When
#'   \code{TRUE}, the \code{$DistanceCorrelations} Spearman correlations are
#'   omitted from the result and their flattened features are not produced.
#' @param SKIP_RAREFIED_RICHNESS Logical. Rarefaction is off by default.
#'   An explicit \code{RAREFACTION_N} argument or manifest depth enables it.
#'   Set \code{FALSE} to select depth automatically when none is supplied.
#'   Set \code{TRUE} to skip capacity planning and omit both
#'   \code{Rarefaction_N} and \code{Rarefied_Richness} even with a depth.
#' @param SKIP_SKEWNESS Logical, default \code{TRUE}. Set \code{FALSE} to
#'   compute signed distance and boundary score skewness.
#' @param SKIP_KURTOSIS Logical, default \code{TRUE}. Set \code{FALSE} to
#'   compute the excess kurtosis of signed distances.
#' @param SKIP_BOUNDARY_STRATA Logical, default \code{TRUE}. Set \code{FALSE}
#'   to add inner and outer boundary rows and their disjoint divergence pairs.
#'   The pooled Boundary remains available in both modes. The selected
#'   compartments determine mean pairwise JSD and automatic rarefaction depth.
#'
#' @param FEATURE_SET \code{"core"} (default) selects compartment size,
#'   abundance, composition, enrichment, allocation, Shannon, Simpson, observed richness,
#'   Berger-Parker dominance, region-to-global and pairwise JSD, Cramer's V,
#'   robust distance and depth summaries,
#'   depth-weighted composition and gradient odds ratios. \code{"extended"}
#'   adds the derived ratios, alternative diversity indices, additional
#'   distance summaries, decay fits, association tests and gradient slopes.
#'   Rarefaction, skewness, kurtosis and separate boundary strata are
#'   independent opt-ins in both sets. Counts and status flags remain
#'   available in the structured tables. See \code{\link{FlattenSpatialMetrics}}
#'   for the default handling of diagnostic rows.
#' @param CHUNK Logical; when \code{TRUE}, \code{INPUT} is a per-slide file
#'   manifest and the module runs in chunk mode: each row is read, processed
#'   and written to a per-slide file, with contiguous \code{N_JOBS}/
#'   \code{CHUNK_ID} chunking, \code{PLAN = TRUE} to inspect the job
#'   assignment first, and \code{DISPATCH = "jobs"} to run every chunk in a
#'   background R process and wait for all of them. Manifest columns named
#'   \code{RAREFACTION_N} or \code{DISTANCE_BIN_BREAKS} (for example from
#'   \code{RarefactionPlan()}) override shared values row by row, and the
#'   resolved slide id is attached to every output unless \code{SAMPLE_ID}
#'   is supplied. Default \code{FALSE} (in-memory mode).
#' @param INPUT_FILE Manifest column with the per-slide input file path
#'   (chunk mode only). Default \code{"DistanceFile"}.
#' @param OUTPUT_FILE Optional manifest column with the output file path
#'   (chunk mode only); provide either this or \code{OUT_DIR}.
#' @param OUT_DIR Optional directory for generated output files
#'   \code{metrics_<sample_id>.<ext>} (chunk mode only).
#' @param NAME_FUN Optional function of the sample id returning the output
#'   base file name (chunk mode only).
#' @param FORMAT Output format: \code{"rds"} (default), \code{"qs"},
#'   \code{"qs2"}, or a custom \code{list(read=, write=, ext=)} (chunk mode
#'   only).
#' @param INPUT_FORMAT Input format; defaults to \code{FORMAT} (chunk mode
#'   only).
#' @param SAMPLE_ID_COLUMN Manifest column used as slide id for generated
#'   file names (chunk mode only).
#' @param FLAT_FILE Optional manifest column with the flattened output path
#'   (used together with \code{OUTPUT_FILE}).
#' @param FLAT Logical; also write \code{FlattenSpatialMetrics()} output as
#'   \code{metrics_<sample_id>_flat.<ext>} in \code{OUT_DIR} mode. Default
#'   \code{FALSE}.
#' @param FLATTEN_ARGS Named list of extra arguments for
#'   \code{FlattenSpatialMetrics()} (e.g. \code{list(INCLUDE_QC = TRUE)}).
#' @param CHUNK_ID Optional positive integer selecting one contiguous chunk
#'   (1-based).
#' @param N_CHUNKS Optional positive integer; total number of chunks
#'   (equivalent to \code{N_JOBS}).
#' @param N_JOBS Optional positive integer; the number of parallel jobs the
#'   manifest is split into (contiguous chunks).
#' @param PLAN Logical; when \code{TRUE}, return the manifest with a
#'   \code{Job_ID} column and print the job plan without running anything
#'   (chunk mode only).
#' @param OVERWRITE Logical; recompute rows even when outputs exist (chunk
#'   mode only). Default \code{FALSE}.
#' @param DISPATCH Execution mode: \code{"sequential"} (default) or
#'   \code{"jobs"} (one background R process per chunk, waits for all of
#'   them; requires \code{N_JOBS}) (chunk mode only).
#'
#' @return A \code{SynoraSpatialMetrics} list with up to fourteen tables.
#'   The descriptions cover both feature sets. The extended set includes
#'   alternative summaries and tests, subject to the independent switches.
#' \describe{
#'   \item{Overview}{One row per sample with total cell count, whole-sample
#'   compartment fractions, distance
#'   summaries, deep-nest availability, and 95% Wilson
#'   score confidence intervals for its compartment fractions. Extended adds
#'   the boundary-to-nest ratio and mean valid pairwise divergence.}
#'   \item{SpatialOpportunity}{One row per sample describing whether Nest and
#'   Outside compartments are assessable from the observed data.
#'   \code{Opportunity_Status} is \code{"Valid"},
#'   \code{"NoNestDetected"}, \code{"NestPresentNoFiniteDistance"},
#'   \code{"NoPositiveNestDepth"}, \code{"MissingDistanceColumn"},
#'   or \code{"DirectionUnverified"}. Nest
#'   opportunity is defined conservatively: a sample with no Nest cells is
#'   \code{NoNestDetected}, never evidence that a cell type is excluded from
#'   Nest. Distance-derived fields are \code{NA} (not zero) when the distance
#'   column is missing or the direction is unverified. All \code{N_} counts
#'   are QC metadata and are excluded from flattened modelling \code{Value}.}
#'   \item{Compartments}{One row per sample, compartment, and group. The
#'   \code{Denominator} and \code{N_Denominator} columns make every fraction
#'   explicit. Group \code{"All"} describes the whole compartment; other
#'   groups describe within-compartment composition. Extended adds eligible
#'   input-label means. In both panels \code{Enrichment} compares
#'   each named group's compartment fraction with its whole-sample fraction
#'   (that whole-sample fraction is reported once per group by
#'   \code{$CellTypeAbundance$Fraction}); these are descriptive effect sizes and do not
#'   remove compositional dependence among cell-type groups.
#'   \code{Fraction_CI_Low}/\code{Fraction_CI_High} are 95% Wilson score
#'   intervals for observed fractions and are not multiplicity adjusted.}
#'   \item{CellTypeAbundance}{One row per sample and cell-type group with the
#'   pure whole-sample abundance (count and fraction) of each group, computed
#'   without any compartment, distance, or neighbourhood structure. This is a
#'   spatially agnostic control feature group: \code{Spatial_Scope} is
#'   \code{"SpatiallyAgnostic"} for every row and \code{Denominator} is
#'   \code{"N_Cells_Total"}, so \code{Fraction} is the canonical whole-sample
#'   \code{P(Group)} and can serve as a non-spatial baseline when benchmarking
#'   spatial features.
#'   \code{Fraction_CI_Low}/\code{Fraction_CI_High} are 95% Wilson score
#'   intervals. Absent from the result when no
#'   \code{CELL_TYPE_COLUMN} is supplied.}
#'   \item{DeepNest}{One row per sample and group (including \code{All}) with
#'   a Nest-penetration summary. Deep cells are Nest cells with strictly
#'   positive signed distance; weights are
#'   \code{log1p(distance / scale)} with \code{scale} the sample median
#'   positive Nest distance. Both sets report median and P90 depth and
#'   depth-weighted composition. Extended adds
#'   \code{Mean_Depth_Weight = weight sum / positive
#'   Nest count}, \code{Overall_Penetration_Score = weight sum / N_Group_Total},
#'   and \code{Depth_Weighted_Abundance = weight sum}. In both sets,
#'   \code{Depth_Weighted_Composition_Fraction = group weight sum / all-cell
#'   weight sum}. The share of a group that entered the Nest
#'   (\code{N_Group_Nest / N_Group_Total}) is reported once, as
#'   \code{$CellTypeLocalization$Nest.<Group>.Allocation_Fraction}, and is not
#'   repeated here. The count-dependent \code{Depth_Weighted_Abundance} is
#'   a raw weight sum, so \code{FlattenSpatialMetrics()} never emits it as a
#'   \code{Value} feature: it is QC detail, reported in \code{Detail} only when
#'   \code{INCLUDE_QC = TRUE}. When the direction is unverified or
#'   the distance column is missing, distance-derived counts are \code{NA};
#'   when the calculation is valid but a group has no positive Nest cells,
#'   counts and normalized scores may be zero. A sample without Nest
#'   opportunity is reported as \code{NoNestDetected}, not as exclusion.}
#'   \item{CellTypeLocalization}{One row per sample, named cell-type group,
#'   and fixed compartment, reporting \code{Allocation_Fraction =
#'   N_Group_In_Compartment / N_Group_Total}, i.e. \code{P(Compartment |
#'   Group)}. This is the complement of \code{$Compartments$Fraction}, which
#'   reports \code{P(Group | Compartment)}. \code{Denominator} is
#'   \code{"N_Cells_Group_Total"} and 95\% Wilson intervals are provided.
#'   \code{Boundary_Inner} and \code{Boundary_Outer} are sub-strata of
#'   \code{Boundary} and must not be summed with the coarse \code{Boundary}
#'   row. Overlapping groups remain descriptive (each group has its own
#'   denominator), recorded in \code{Groups_Overlap}. Absent when no
#'   cell-type panel is supplied.}
#'   \item{InfiltrationGradient}{One row per sample and named cell-type group
#'   with a robustly guarded binomial model
#'   \code{is_group ~ scaled_positive_nest_distance}, where distance is scaled
#'   per \code{GRADIENT_DISTANCE_UNIT} (default 10 input distance units).
#'   \code{Gradient_Odds_Ratio} is the multiplicative change in group odds
#'   per distance increment. Extended adds \code{Gradient_Slope},
#'   \code{Gradient_SE} and \code{Gradient_PValue}. Check
#'   \code{Gradient_Status} (\code{Assessable}, \code{InsufficientCells},
#'   \code{InsufficientDepthRange}, \code{NoNestOpportunity},
#'   \code{DirectionUnverified}, \code{MissingDistanceColumn}, or
#'   \code{NotAssessable}). \code{Gradient_Direction} uses only
#'   \code{Increasing}, \code{Decreasing}, \code{NoDetectedTrend}, or
#'   \code{NotAssessable}; \code{NoDetectedTrend} does not prove spatial
#'   uniformity. The model measures enrichment relative to the observed
#'   cellular distribution over depth, not density per tissue area: no
#'   distance-band area is available in these inputs.}
#'   \item{DistanceByGroup}{One row per sample and group with signed-distance
#'   median and interquartile range. Extended adds means, CV and the
#'   fraction of finite-distance cells on the
#'   Nest side of the boundary. \code{Distance_CV} is the coefficient of
#'   variation (\code{sd / mean}) of signed distance within the group,
#'   describing relative spread around the group's mean position; it is
#'   \code{NA} when the mean is exactly zero or fewer than two finite-distance
#'   cells are present. \code{Distance_Mean} is the signed mean distance of the
#'   group's finite-distance cells, a continuous, threshold-free measure of
#'   typical infiltration depth (positive: Nest-side; negative: Outside-side).
#'   \code{Distance_MeanAbs} is the mean of \code{abs(distance)} and
#'   distinguishes a group that genuinely hugs the boundary from one that is
#'   symmetrically split between deep-Nest and deep-Outside, which would
#'   otherwise both report \code{Distance_Mean} near zero.}
#'   \item{Diversity}{One row per sample and compartment with Shannon and
#'   Simpson diversity and observed richness for a mutually exclusive cell-type
#'   panel. Both sets include \code{Berger_Parker_Dominance}, the largest
#'   category share, and divergence to the whole sample. Extended adds Hill
#'   numbers, normalized Shannon, evenness and estimated richness.
#'   \code{Fisher_Alpha} is Fisher's log-series alpha, the positive solution
#'   of \code{S = alpha * log1p(N / alpha)} with \code{S} the observed
#'   richness and \code{N} the compartment cell count; it is \code{NA} when
#'   \code{S >= N} (every cell its own category, so the parameter is
#'   unbounded) or no classified cells are present.
#'   \code{Classified_Fraction} reports the fraction of cells covered by the
#'   cell-type panel.
#'   \code{Shannon_Normalized} is Pielou evenness, \code{Shannon / log(k)},
#'   where \code{k} is the number of non-empty categories. Cells not in a
#'   declared group form an explicit Unclassified category. Overlapping panels
#'   are retained for the other outputs, but diversity is marked unavailable.
#'   \code{Divergence_to_Global} is the Jensen-Shannon divergence from the
#'   whole-sample composition including any Unclassified category.
#'   \code{Rarefied_Richness} is the expected number of non-empty categories at
#'   a common subsample size \code{Rarefaction_N} (Hurlbert 1971), removing the
#'   dependence of \code{Richness} on differing compartment cell counts. It is
#'   calculated analytically from category counts, not by one stochastic draw;
#'   automatic batch depth is the cohort-level P10 of valid slide capacities. It should be
#'   compared only among samples sharing a \code{Rarefaction_N}. Fractions,
#'   distance summaries, \code{Shannon}, \code{Shannon_Normalized},
#'   \code{Simpson}, Hill numbers, and compositional divergence are not
#'   rarefied.
#'   Batch-mode warnings identify potentially non-comparable cell-type panels
#'   or auto-selected rarefaction depths.}
#'   \item{CompositionalDivergence}{One row per sample and unordered compartment
#'   pair with Jensen-Shannon divergence between compositions including any
#'   Unclassified category. Invalid pairs report \code{NA}.}
#'   \item{DistanceShape}{One row per sample with distributional shape
#'   descriptors for signed distance including P10 and P90, optional skewness
#'   and excess kurtosis (\code{moments::kurtosis() - 3}). Extended adds MAD, Shannon entropy
#'   of distance bins, and an infiltration decay rate fitted to positive
#'   (Nest-side) distances. These complement the median/IQR already reported in
#'   \code{$DistanceByGroup}. \code{Distance_Entropy} is computed on bin
#'   fractions renormalized to sum to one over the cells actually falling
#'   within \code{DISTANCE_BIN_BREAKS}; it is therefore unaffected by cells
#'   excluded by narrow explicit breaks.}
#'   \item{AuxiliaryScores}{One row per sample, compartment, and group with
#'   boundary-score mean and optional skewness, aggregated within the same
#'   compartment/group masks used by the other outputs.}
#'   \item{CompositionalAssociation}{Cramér's V and \code{Association_Status}
#'   for uniquely classified cells across disjoint compartments including Noise
#'   and MissingAnnotation. Extended also returns the chi-square statistic and
#'   p-value. A simulated p-value is computed only in extended when any
#'   expected count is below five.}
#'   \item{DistanceCorrelations}{Optional per-sample Spearman correlation between
#'   \code{Distance2Boundary} and the \code{BoundaryScore} column, reported
#'   only when that column is present in the input, together with the
#'   two-sided asymptotic \code{Spearman_PValue}.
#'   A positive \code{Spearman_Rho} indicates the score tends to increase with
#'   Nest-ward distance; negative indicates it increases toward/beyond the
#'   Outside compartment. \code{Spearman_Rho} is
#'   \code{NA} if a score is constant or too few pairs are available, in
#'   which case \code{Spearman_PValue} is also \code{NA}.}
#' }
#' The result carries \code{SynoraParameters} as an attribute. In batch mode,
#' each table is row-bound and the attribute contains one record per sample.
#'
#' @details
#' \strong{Conditional orientations.} \code{$Compartments$Fraction} reports
#' \code{P(Group | Compartment)} (within-compartment composition), while
#' \code{$CellTypeLocalization$Allocation_Fraction} reports
#' \code{P(Compartment | Group)} (where a group's cells are located). Global
#' abundance (\code{$CellTypeAbundance$Fraction}) is a third, spatially
#' agnostic quantity; it is reported once, not per compartment. Nest entry
#' (\code{N_Group_Nest / N_Group_Total}) is distinct from conditional depth
#' after entry (\code{Mean_Depth_Weight}, \code{Nest_Depth_Median}).
#'
#' \strong{Signed-distance validation.} Recorded \code{SynoraParameters}
#' direction metadata is lineage evidence, not proof of data validity:
#' observed signs are validated against a documented tolerance
#' (\code{DISTANCE_SIGN_TOLERANCE}, default \code{1e-6}) and contradictory
#' observations override the metadata, producing
#' \code{DirectionUnverified} statuses and \code{NA} distance-derived values.
#' \code{DirectionSource}, \code{DirectionValidation},
#' \code{DirectionTolerance}, and contradiction counts are recorded in
#' \code{SynoraParameters}.
#'
#' \strong{Opportunity vs exclusion.} Absence of Nest opportunity (no Nest
#' cells, no finite Nest distances, or no positive Nest depth) never
#' constitutes evidence that a group is excluded from Nest. Opportunity
#' statuses propagate as \code{NA} assessability in \code{$DeepNest} and
#' \code{$InfiltrationGradient}, and \code{$Overview$Has_Deep_Nest} is
#' \code{NA} when assessability is unavailable, \code{FALSE} only when
#' validly assessed as absent, and \code{TRUE} when present.
#' Deep-nest features use the default signed-distance convention:
#' \code{Outside < 0}, \code{Boundary = 0}, and \code{Nest > 0}. Synora
#' verifies this from \code{SynoraParameters} when available. If ordinary
#' transformations have removed that attribute, it applies a conservative
#' structural check: boundary distances must be zero and finite Nest distances
#' must be positive. Weights use the median positive Nest distance from each
#' sample as their scale reference before applying \code{log1p()}, preserving
#' diminishing returns while avoiding dependence on coordinate units. These are
#' descriptive slide-level features.
#'
#' \strong{Why rarefy richness?} Observed \code{Richness} is a count of the
#' cell-type categories seen at least once in a compartment. A larger
#' compartment has more opportunities to observe rare categories, so two
#' compartments with identical underlying compositions can have different
#' observed richness solely because one contains more measured cells. This is a
#' sampling-depth effect, not necessarily a biological difference.
#'
#' \code{Rarefied_Richness} answers a narrower, comparable question: how many
#' categories would be expected if every valid compartment were assessed at the
#' same number of cells? Synora calculates this expectation exactly from the
#' observed category counts using the hypergeometric rarefaction formula; it
#' does not randomly remove cells, alter \code{INPUT}, or rerun boundary and
#' distance calculations. \code{Richness} remains the observed count and is
#' retained alongside the rarefied value.
#'
#' For each slide, diversity capacity is the smallest \code{N_Cells} among its
#' valid diversity compartments. With automatic rarefaction, \code{Rarefaction_N}
#' is the floor of the 10th percentile of these slide capacities within each
#' cohort. This selects one shared depth while avoiding setting the depth from a
#' single unusually small slide; under the empirical distribution it targets
#' eligibility for roughly 90 percent of slides. A valid compartment below that
#' depth reports \code{NA} for \code{Rarefied_Richness}, rather than being
#' extrapolated. Supply \code{RAREFACTION_N} explicitly when the same depth was
#' pre-specified across cohorts, and use \code{COHORT_COLUMN} when a batch
#' contains more than one cohort.
#'
#' Rarefaction affects only the \code{Rarefaction_N} and
#' \code{Rarefied_Richness} columns of \code{$Diversity}. It does not change
#' \code{N_Cells}, \code{N_Classified}, \code{Classified_Fraction}, observed
#' \code{Richness}, Shannon/Simpson/Hill diversity, compartment fractions,
#' deep-nest metrics, distance summaries, or Jensen-Shannon divergence.
#'
#' \strong{Distributional shape of signed distance.} \code{$DistanceByGroup}
#' reports median and IQR, which locate and spread the distribution but cannot
#' describe its shape. \code{$DistanceShape} adds MAD (robust spread) and
#' decile quantiles. Skewness and excess kurtosis are optional.
#' \code{Distance_Entropy} summarises how evenly cells are spread across
#' distance bins, and \code{Infiltration_Decay_Rate} estimates an exponential
#' decay constant for cell density as a function of positive (Nest-side)
#' distance. It is returned per distance unit, so \code{1/lambda} is the
#' e-folding length and \code{log(2)/lambda} the half-life of the decay; a
#' profile that does not decay (or whose fit does not converge) is reported as
#' \code{NA}, never as a negative rate. These are descriptive slide-level
#' features, not a replacement for the location/spread summaries.
#'
#' \strong{Rényi entropy profile.} Rényi entropy generalises the diversity
#' family: \eqn{H_\alpha = 1/(1-\alpha) \log(\sum p^\alpha)}. \eqn{\alpha=0}
#' is Hartley entropy (\code{log} richness), \eqn{\alpha=1} is the Shannon
#' limit (equal to \code{Shannon}, which is reported as its own feature, so the
#' redundant \code{Renyi_Entropy_1} column is not emitted),
#' \eqn{\alpha=2} is collision entropy (\code{-log} Simpson concentration), and
#' \eqn{\alpha=\infty} is min-entropy (\code{-log max(p)}). The profile is
#' \code{NA} whenever diversity is not valid for the compartment.
#'
#' \strong{Chao1 vs rarefied richness.} \code{Chao1_Richness} is an
#' extrapolation estimator of total (observed plus unobserved) category
#' richness from singleton and doubleton counts (Chao 1984). \code{Rarefied_Richness}
#' is a subsampling estimator: the expected number of categories at a fixed
#' sample size (Hurlbert 1971). They answer different questions; Chao1 estimates
#' what would be seen with infinite sampling, while rarefaction standardises
#' what is seen at a common depth. When no singletons are observed,
#' \code{Chao1_Richness} equals observed \code{Richness}.
#'
#' Three additional analyses extend the fixed-compartment and binned-distance
#' summaries above, all reusing the same \code{Distance2Boundary} values and
#' optional score columns already consumed elsewhere in this function:
#'
#' - In extended, \code{$DistanceByGroup} reports \code{Distance_Mean} (signed)
#'   and \code{Distance_MeanAbs} (unsigned) per cell-type group -- continuous,
#'   threshold-free alternatives to a boundary-proximity cutoff, with
#'   \code{Distance_MeanAbs} distinguishing genuinely boundary-hugging groups
#'   from those symmetrically split across both sides.
#' - \code{$DistanceCorrelations} reports the Spearman correlation of
#'   \code{Distance2Boundary} against the \code{BoundaryScore} column, with
#'   its two-sided p-value, summarizing whether that score trends with depth
#'   from the boundary.
#'
#' @seealso \code{\link{GetBoundary}}, \code{\link{GetDist2Boundary}} and
#'   \code{\link{FlattenSpatialMetrics}}.
#'
#' @references Hurlbert SH (1971). The nonconcept of species diversity: a
#' critique and alternative parameters. \emph{Ecology}, 52(4), 577-586.
#' Gotelli NJ and Colwell RK (2001). Quantifying biodiversity: procedures and
#' pitfalls in the measurement and comparison of species richness. \emph{Ecology
#' Letters}, 4(4), 379-391.
#' Chao A (1984). Nonparametric estimation of the number of classes in a
#' population. \emph{Scandinavian Journal of Statistics}, 11(4), 265-270.
#' Rényi A (1961). On measures of entropy and information. In
#' \emph{Proceedings of the Fourth Berkeley Symposium on Mathematical Statistics
#' and Probability}, Volume 1, 547-561. University of California Press.
#'
#' @examples
#' data("DummyData")
#' boundary <- GetBoundary(
#'   INPUT = DummyData[[1]], CELL_ID_COLUMN = "Cell_ID",
#'   X_POSITION = "X", Y_POSITION = "Y", INPUT_COLUMN = "CT",
#'   RADIUS = 20, NEST_SPECIFICITY = 0.25, BOUNDARY_SPECIFICITY = 0.05
#' )
#' distance <- GetDist2Boundary(boundary)
#' metrics <- GetSpatialMetrics(distance, CELL_TYPE_COLUMN = "CT")
#' metrics$DistanceShape
#' metrics$AuxiliaryScores
#' metrics$CompositionalAssociation
#' metrics$SpatialOpportunity
#' extended <- GetSpatialMetrics(distance, CELL_TYPE_COLUMN = "CT",
#'                               FEATURE_SET = "extended")
#'
#' @export
GetSpatialMetrics <- function(INPUT,
                              ANNO_COLUMN = "SynoraAnnotation",
                              BOUNDARY_ANNO_COLUMN = "SynoraBoundaryAnnotation",
                              DISTANCE_COLUMN = "Distance2Boundary",
                              CELL_TYPE_COLUMN = NULL,
                              CELL_TYPES_OF_INTEREST = NULL,
                              INPUT_LABEL_COLUMN = NULL,
                              MIN_RELIABLE_N = NULL,
                              RAREFACTION_N = NULL,
                              COHORT_COLUMN = NULL,
                              SAMPLE_COLUMN = NULL,
                              SAMPLE_ID = NULL,
                              BOUNDARY_SCORE_COLUMN = "BoundaryScore",
                              DISTANCE_BIN_BREAKS = NULL,
                              DISTANCE_BIN_WIDTH = NULL,
                              DISTANCE_SIGN_TOLERANCE = 1e-6,
                              GRADIENT_DISTANCE_UNIT = 10,
                              RENYI_ALPHAS = if (FEATURE_SET == "extended") c(0, 1, 2, Inf),
                              MAD_CONSTANT = 1.4826,
                              SKIP_INFILTRATION_GRADIENT = FALSE,
                              SKIP_DISTANCE_CORRELATIONS = FEATURE_SET == "core",
                              SKIP_RAREFIED_RICHNESS = is.null(RAREFACTION_N),
                              CHUNK = FALSE,
                              INPUT_FILE = "DistanceFile",
                              OUTPUT_FILE = NULL,
                              OUT_DIR = NULL,
                              NAME_FUN = NULL,
                              FORMAT = "rds",
                              INPUT_FORMAT = NULL,
                              SAMPLE_ID_COLUMN = NULL,
                              FLAT_FILE = NULL,
                              FLAT = FALSE,
                              FLATTEN_ARGS = list(),
                              CHUNK_ID = NULL,
                              N_CHUNKS = NULL,
                              N_JOBS = NULL,
                              PLAN = FALSE,
                              OVERWRITE = FALSE,
                              DISPATCH = c("sequential", "jobs"),
                              SKIP_SKEWNESS = TRUE,
                              SKIP_KURTOSIS = TRUE,
                              SKIP_BOUNDARY_STRATA = TRUE,
                              FEATURE_SET = c("core", "extended"),
                              QC_THRESHOLDS = NULL, GRADIENT_GROUPS = NULL) {
  FEATURE_SET <- match.arg(FEATURE_SET)
  if (!is.null(MIN_RELIABLE_N) || !is.null(QC_THRESHOLDS)) {
    stop("Pass MIN_RELIABLE_N and QC_THRESHOLDS to ApplySpatialQC() after derivation.")
  }
  if (!is.null(GRADIENT_GROUPS) &&
      (!is.character(GRADIENT_GROUPS) || anyNA(GRADIENT_GROUPS) ||
       any(!nzchar(GRADIENT_GROUPS)) || anyDuplicated(GRADIENT_GROUPS))) {
    stop("GRADIENT_GROUPS must be NULL or unique non-empty group names.")
  }
  if (!is.null(RAREFACTION_N) &&
      (!is.numeric(RAREFACTION_N) || length(RAREFACTION_N) != 1 ||
       is.na(RAREFACTION_N) || !is.finite(RAREFACTION_N) ||
       RAREFACTION_N > .Machine$integer.max || RAREFACTION_N < 1 ||
       RAREFACTION_N != as.integer(RAREFACTION_N))) {
    stop("RAREFACTION_N must be a positive integer or NULL.")
  }
  if (!is.null(DISTANCE_BIN_BREAKS) &&
      (!is.numeric(DISTANCE_BIN_BREAKS) || length(DISTANCE_BIN_BREAKS) < 2 ||
       any(!is.finite(DISTANCE_BIN_BREAKS)) ||
       any(diff(DISTANCE_BIN_BREAKS) <= 0))) {
    stop("DISTANCE_BIN_BREAKS must be NULL or a numeric vector of strictly ",
         "increasing finite break points.")
  }
  if (!is.null(DISTANCE_BIN_WIDTH) &&
      (!is.numeric(DISTANCE_BIN_WIDTH) || length(DISTANCE_BIN_WIDTH) != 1 ||
       is.na(DISTANCE_BIN_WIDTH) || !is.finite(DISTANCE_BIN_WIDTH) ||
       DISTANCE_BIN_WIDTH <= 0)) {
    stop("DISTANCE_BIN_WIDTH must be NULL or a single positive number.")
  }
  if (!is.numeric(DISTANCE_SIGN_TOLERANCE) ||
      length(DISTANCE_SIGN_TOLERANCE) != 1 ||
      is.na(DISTANCE_SIGN_TOLERANCE) || !is.finite(DISTANCE_SIGN_TOLERANCE) ||
      DISTANCE_SIGN_TOLERANCE < 0) {
    stop("DISTANCE_SIGN_TOLERANCE must be a single non-negative number.")
  }
  for (flag_name in c("SKIP_INFILTRATION_GRADIENT", "SKIP_DISTANCE_CORRELATIONS",
                      "SKIP_RAREFIED_RICHNESS", "SKIP_SKEWNESS",
                      "SKIP_KURTOSIS", "SKIP_BOUNDARY_STRATA")) {
    flag_value <- get(flag_name)
    if (!is.logical(flag_value) || length(flag_value) != 1 || is.na(flag_value)) {
      stop(flag_name, " must be TRUE or FALSE.")
    }
  }
  if (!is.numeric(GRADIENT_DISTANCE_UNIT) ||
      length(GRADIENT_DISTANCE_UNIT) != 1 ||
      is.na(GRADIENT_DISTANCE_UNIT) || !is.finite(GRADIENT_DISTANCE_UNIT) ||
      GRADIENT_DISTANCE_UNIT <= 0) {
    stop("GRADIENT_DISTANCE_UNIT must be a single positive number.")
  }
  if (!is.null(RENYI_ALPHAS) &&
      (!is.numeric(RENYI_ALPHAS) || length(RENYI_ALPHAS) == 0 ||
      anyNA(RENYI_ALPHAS) || any(RENYI_ALPHAS < 0) ||
      anyDuplicated(RENYI_ALPHAS))) {
    stop("RENYI_ALPHAS must be a non-empty numeric vector of non-negative, ",
         "non-duplicated alpha values (Inf is allowed).")
  }
  if (!is.numeric(MAD_CONSTANT) || length(MAD_CONSTANT) != 1 ||
      is.na(MAD_CONSTANT) || !is.finite(MAD_CONSTANT) ||
      MAD_CONSTANT <= 0) {
    stop("MAD_CONSTANT must be a single positive number.")
  }
  if (CHUNK) {
    chunk_args <- list(
      GRADIENT_GROUPS = GRADIENT_GROUPS,
      ANNO_COLUMN = ANNO_COLUMN,
      BOUNDARY_ANNO_COLUMN = BOUNDARY_ANNO_COLUMN,
      DISTANCE_COLUMN = DISTANCE_COLUMN,
      CELL_TYPE_COLUMN = CELL_TYPE_COLUMN,
      CELL_TYPES_OF_INTEREST = CELL_TYPES_OF_INTEREST,
      INPUT_LABEL_COLUMN = INPUT_LABEL_COLUMN,
      RAREFACTION_N = RAREFACTION_N,
      COHORT_COLUMN = COHORT_COLUMN,
      SAMPLE_COLUMN = SAMPLE_COLUMN,
      BOUNDARY_SCORE_COLUMN = BOUNDARY_SCORE_COLUMN,
      DISTANCE_BIN_BREAKS = DISTANCE_BIN_BREAKS,
      DISTANCE_BIN_WIDTH = DISTANCE_BIN_WIDTH,
      DISTANCE_SIGN_TOLERANCE = DISTANCE_SIGN_TOLERANCE,
      GRADIENT_DISTANCE_UNIT = GRADIENT_DISTANCE_UNIT,
      RENYI_ALPHAS = RENYI_ALPHAS,
      MAD_CONSTANT = MAD_CONSTANT,
      SKIP_INFILTRATION_GRADIENT = SKIP_INFILTRATION_GRADIENT,
      SKIP_DISTANCE_CORRELATIONS = SKIP_DISTANCE_CORRELATIONS,
      SKIP_RAREFIED_RICHNESS = SKIP_RAREFIED_RICHNESS,
      SKIP_SKEWNESS = SKIP_SKEWNESS,
      SKIP_KURTOSIS = SKIP_KURTOSIS,
      SKIP_BOUNDARY_STRATA = SKIP_BOUNDARY_STRATA,
      FEATURE_SET = FEATURE_SET
    )
    # Resolve an omitted switch after the manifest supplies each slide's depth.
    if (missing(SKIP_RAREFIED_RICHNESS)) chunk_args$SKIP_RAREFIED_RICHNESS <- NULL
    settings <- intersect(c("RAREFACTION_N", "DISTANCE_BIN_BREAKS"), names(INPUT))
    if (is.null(SAMPLE_ID)) {
      ids <- .resolve_sample_ids(INPUT, SAMPLE_ID_COLUMN)
      if (!"SAMPLE_ID" %in% names(INPUT)) INPUT[["SAMPLE_ID"]] <- ids
      settings <- union(settings, "SAMPLE_ID")
    } else {
      chunk_args$SAMPLE_ID <- SAMPLE_ID
    }
    return(.chunkModule(
      manifest = INPUT,
      FUN = function(data, ...) GetSpatialMetrics(INPUT = data, ...),
      chunk_args = chunk_args,
      INPUT_FILE = INPUT_FILE, OUTPUT_FILE = OUTPUT_FILE, OUT_DIR = OUT_DIR,
      NAME_FUN = NAME_FUN, FORMAT = FORMAT, INPUT_FORMAT = INPUT_FORMAT,
      SAMPLE_ID_COLUMN = SAMPLE_ID_COLUMN, CHUNK_ID = CHUNK_ID,
      N_CHUNKS = N_CHUNKS, N_JOBS = N_JOBS, PLAN = PLAN, OVERWRITE = OVERWRITE,
      DISPATCH = DISPATCH, LABEL = "GetSpatialMetrics", prefix = "metrics",
      SETTINGS_COLUMNS = settings,
      FLAT = FLAT, FLAT_FILE = FLAT_FILE, FLATTEN_ARGS = FLATTEN_ARGS
    ))
  }
  rarefaction_policy <- if (SKIP_RAREFIED_RICHNESS) {
    "Disabled"
  } else if (is.null(RAREFACTION_N)) {
    "CohortP10Capacity"
  } else {
    "Explicit"
  }
  call_single <- function(data, sample_id, rarefaction_n = RAREFACTION_N,
                          cohort_id = NULL,
                          resolved_bin_breaks = NULL) {
    .GetSpatialMetricsSingle(
      GRADIENT_GROUPS = GRADIENT_GROUPS,
      INPUT = data, ANNO_COLUMN = ANNO_COLUMN,
      BOUNDARY_ANNO_COLUMN = BOUNDARY_ANNO_COLUMN,
      DISTANCE_COLUMN = DISTANCE_COLUMN, CELL_TYPE_COLUMN = CELL_TYPE_COLUMN,
      CELL_TYPES_OF_INTEREST = CELL_TYPES_OF_INTEREST,
      INPUT_LABEL_COLUMN = INPUT_LABEL_COLUMN,
      RAREFACTION_N = rarefaction_n,
      RAREFACTION_POLICY = rarefaction_policy, COHORT_ID = cohort_id,
      SAMPLE_ID = sample_id,
      BOUNDARY_SCORE_COLUMN = BOUNDARY_SCORE_COLUMN,
      DISTANCE_BIN_BREAKS = DISTANCE_BIN_BREAKS,
      DISTANCE_BIN_WIDTH = DISTANCE_BIN_WIDTH,
      DISTANCE_SIGN_TOLERANCE = DISTANCE_SIGN_TOLERANCE,
      GRADIENT_DISTANCE_UNIT = GRADIENT_DISTANCE_UNIT,
      RESOLVED_BIN_BREAKS = resolved_bin_breaks,
      RENYI_ALPHAS = RENYI_ALPHAS,
      MAD_CONSTANT = MAD_CONSTANT,
      SKIP_INFILTRATION_GRADIENT = SKIP_INFILTRATION_GRADIENT,
      SKIP_DISTANCE_CORRELATIONS = SKIP_DISTANCE_CORRELATIONS,
      SKIP_RAREFIED_RICHNESS = SKIP_RAREFIED_RICHNESS,
      SKIP_SKEWNESS = SKIP_SKEWNESS,
      SKIP_KURTOSIS = SKIP_KURTOSIS,
      SKIP_BOUNDARY_STRATA = SKIP_BOUNDARY_STRATA,
      FEATURE_SET = FEATURE_SET
    )
  }

  call_batch <- function(data_list) {
    if (is.null(names(data_list))) names(data_list) <- paste0("Sample_", seq_along(data_list))
    cohort_ids <- vapply(data_list, .resolveCohortID,
                         character(1), COHORT_COLUMN = COHORT_COLUMN)
    # Fixed-width bins are pooled within each cohort so every sample shares
    # identical bin edges and bin fractions are comparable across samples.
    cohort_bin_breaks <- list()
    if (is.null(DISTANCE_BIN_BREAKS)) {
      sample_widths <- lapply(
        data_list, .resolveDistanceBinWidth, DISTANCE_BIN_WIDTH
      )
      for (cohort_id in unique(cohort_ids)) {
        in_cohort <- cohort_ids == cohort_id
        widths <- unique(vapply(
          sample_widths[in_cohort], `[[`, numeric(1), "width"
        ))
        if (length(widths) != 1) next
        pooled <- unlist(lapply(data_list[in_cohort], function(data) {
          if (!DISTANCE_COLUMN %in% names(data)) return(numeric())
          data[[DISTANCE_COLUMN]]
        }), use.names = FALSE)
        pooled <- pooled[is.finite(pooled)]
        if (length(pooled) == 0) {
          cohort_bin_breaks[[cohort_id]] <- NULL
        } else {
          width <- widths[[1]]
          upper <- ceiling(max(abs(pooled)) / width) * width
          if (upper == 0) upper <- width
          cohort_bin_breaks[[cohort_id]] <- seq(
            -upper, upper, by = width
          )
        }
      }
      if (any(!vapply(unique(cohort_ids), function(cohort_id) {
        in_cohort <- cohort_ids == cohort_id
        width_values <- vapply(
          sample_widths[in_cohort], `[[`, numeric(1), "width"
        )
        length(unique(width_values)) == 1
      }, logical(1)))) {
        warning(
          "[Synora] Resolved DISTANCE_BIN_WIDTH differs across samples in the ",
          "batch, so bin edges are derived per sample and bin fractions may ",
          "not be comparable. Use one GetBoundary() radius for the cohort or ",
          "supply DISTANCE_BIN_WIDTH explicitly.",
          call. = FALSE
        )
      }
    }
    if (rarefaction_policy == "CohortP10Capacity") {
      capacities <- vapply(data_list, .getDiversityCapacity, integer(1),
                           ANNO_COLUMN = ANNO_COLUMN,
                           BOUNDARY_ANNO_COLUMN = BOUNDARY_ANNO_COLUMN,
                           CELL_TYPE_COLUMN = CELL_TYPE_COLUMN,
                           CELL_TYPES_OF_INTEREST = CELL_TYPES_OF_INTEREST,
                           SKIP_BOUNDARY_STRATA = SKIP_BOUNDARY_STRATA)
      depths <- .resolveCohortRarefactionN(capacities, cohort_ids)
    } else {
      depths <- NULL
    }
    results <- purrr::imap(
      data_list,
      function(data, sample_id) call_single(
        data, sample_id, if (is.null(depths)) RAREFACTION_N else depths[[sample_id]],
        cohort_ids[[sample_id]], cohort_bin_breaks[[cohort_ids[[sample_id]]]]
      ),
      .progress = "[Synora] GetSpatialMetrics"
    )
    .bindSpatialMetricResults(results)
  }

  if (is.list(INPUT) && !is.data.frame(INPUT)) {
    if (length(INPUT) == 0) stop("INPUT list is empty.")
    if (!all(vapply(INPUT, is.data.frame, logical(1))))
      stop("INPUT list must contain only data frames.")
    return(call_batch(INPUT))
  }
  if (!is.data.frame(INPUT)) stop("INPUT must be a data frame or list of data frames.")
  if (!is.null(SAMPLE_COLUMN)) {
    if (!SAMPLE_COLUMN %in% names(INPUT))
      stop("SAMPLE_COLUMN '", SAMPLE_COLUMN, "' not found in INPUT.")
    return(call_batch(base::split(INPUT, INPUT[[SAMPLE_COLUMN]])))
  }
  cohort_id <- .resolveCohortID(INPUT, COHORT_COLUMN = COHORT_COLUMN)
  # A single slide can use its existing composition counts to select a depth.
  call_single(INPUT, SAMPLE_ID, cohort_id = cohort_id)
}


# .resolveCohortID ----
.resolveCohortID <- function(INPUT, COHORT_COLUMN = NULL) {
  if (is.null(COHORT_COLUMN)) return("All")
  if (!COHORT_COLUMN %in% names(INPUT))
    stop("COHORT_COLUMN '", COHORT_COLUMN, "' not found in INPUT.")
  cohort_values <- unique(as.character(INPUT[[COHORT_COLUMN]]))
  cohort_values <- cohort_values[!is.na(cohort_values)]
  if (length(cohort_values) != 1)
    stop("Each sample must have one non-missing COHORT_COLUMN value.")
  cohort_values
}


# .getDiversityCapacity ----
.getDiversityCapacity <- function(INPUT, ANNO_COLUMN, BOUNDARY_ANNO_COLUMN,
                                  CELL_TYPE_COLUMN, CELL_TYPES_OF_INTEREST,
                                  SKIP_BOUNDARY_STRATA = TRUE) {
  if (is.null(CELL_TYPE_COLUMN) || !CELL_TYPE_COLUMN %in% names(INPUT)) return(NA_integer_)
  compartment <- as.character(INPUT[[ANNO_COLUMN]])
  boundary_annotation <- .boundaryStrata(INPUT, BOUNDARY_ANNO_COLUMN, SKIP_BOUNDARY_STRATA)
  cell_type <- as.character(INPUT[[CELL_TYPE_COLUMN]])
  groups <- if (is.null(CELL_TYPES_OF_INTEREST)) {
    detected <- sort(unique(cell_type[!is.na(cell_type)]))
    purrr::set_names(as.list(detected), detected)
  } else {
    .normalizeCellTypeGroups(CELL_TYPES_OF_INTEREST)
  }
  membership_count <- if (length(groups) == 0) {
    integer(nrow(INPUT))
  } else {
    Reduce(`+`, lapply(groups, function(group_values) {
      as.integer(!is.na(cell_type) & cell_type %in% group_values)
    }))
  }
  if (any(membership_count > 1)) return(NA_integer_)
  compartment_masks <- .spatialCompartmentMasks(compartment, boundary_annotation)
  valid_sizes <- vapply(compartment_masks, function(mask) {
    n_cells <- sum(mask, na.rm = TRUE)
    n_classified <- sum(mask & membership_count == 1, na.rm = TRUE)
    if (n_cells > 0 && n_classified > 0) n_cells else NA_integer_
  }, integer(1))
  valid_sizes <- valid_sizes[!is.na(valid_sizes)]
  if (length(valid_sizes) == 0) NA_integer_ else min(valid_sizes)
}


# .resolveCohortRarefactionN ----
.resolveCohortRarefactionN <- function(capacities, cohort_ids) {
  result <- rep(NA_integer_, length(capacities))
  names(result) <- names(capacities)
  for (cohort_id in unique(cohort_ids)) {
    in_cohort <- cohort_ids == cohort_id
    cohort_capacities <- capacities[in_cohort & !is.na(capacities)]
    if (length(cohort_capacities) > 0) {
      result[in_cohort] <- as.integer(floor(stats::quantile(
        cohort_capacities, probs = 0.10, names = FALSE
      )))
    }
  }
  result
}


# .newSpatialMetricResult ----
.newSpatialMetricResult <- function(Overview, Compartments, CellTypeAbundance,
                                    DeepNest,
                                    DistanceByGroup, Diversity,
                                    CompositionalDivergence, DistanceShape,
                                    AuxiliaryScores,
                                    CompositionalAssociation,
                                    DistanceCorrelations,
                                    SpatialOpportunity = NULL,
                                    CellTypeLocalization = NULL,
                                    InfiltrationGradient = NULL,
                                    Parameters) {
  result <- list(
    Overview = Overview,
    Compartments = Compartments,
    CellTypeAbundance = CellTypeAbundance,
    DeepNest = DeepNest,
    DistanceByGroup = DistanceByGroup,
    Diversity = Diversity,
    CompositionalDivergence = CompositionalDivergence,
    DistanceShape = DistanceShape,
    AuxiliaryScores = AuxiliaryScores,
    CompositionalAssociation = CompositionalAssociation,
    DistanceCorrelations = DistanceCorrelations,
    SpatialOpportunity = SpatialOpportunity,
    CellTypeLocalization = CellTypeLocalization,
    InfiltrationGradient = InfiltrationGradient
  )
  for (optional_table in c(
    "CellTypeAbundance", "CellTypeLocalization", "InfiltrationGradient"
  )) {
    if (is.null(result[[optional_table]])) result[[optional_table]] <- NULL
  }
  class(result) <- c("SynoraSpatialMetrics", "list")
  attr(result, "SynoraParameters") <- Parameters
  result
}


# .bindSpatialMetricResults ----
.bindSpatialMetricResults <- function(results) {
  parameters <- lapply(results, attr, which = "SynoraParameters")
  panel_signatures <- vapply(parameters, function(parameters_i) {
    groups <- parameters_i$CellTypeGroups
    if (is.null(groups)) return(NA_character_)
    paste(sort(names(groups)), collapse = "|")
  }, character(1))
  panel_signatures <- panel_signatures[!is.na(panel_signatures)]
  if (length(unique(panel_signatures)) > 1) {
    warning(
      "[Synora] Samples were assigned different cell-type panels (likely due ",
      "to CELL_TYPES_OF_INTEREST auto-detection per sample). Diversity Shannon, ",
      "Shannon_Normalized, and Simpson values may not be comparable across this ",
      "batch. Supply one explicit CELL_TYPES_OF_INTEREST panel for the cohort.",
      call. = FALSE
    )
  }
  rarefaction_values <- vapply(parameters, function(parameters_i) {
    rarefaction_n <- parameters_i$RarefactionN
    if (is.null(rarefaction_n) || is.na(rarefaction_n)) NA_integer_ else as.integer(rarefaction_n)
  }, integer(1))
  rarefaction_values <- rarefaction_values[!is.na(rarefaction_values)]
  if (length(unique(rarefaction_values)) > 1) {
    warning(
      "[Synora] Samples auto-selected different Rarefaction_N values (smallest ",
      "valid compartment size varies by sample). Rarefied_Richness may not be ",
      "comparable across this batch. Supply an explicit RAREFACTION_N for the cohort.",
      call. = FALSE
    )
  }
  abundance_tables <- lapply(results, `[[`, "CellTypeAbundance")
  abundance_bound <- if (all(vapply(abundance_tables, is.null, logical(1)))) {
    NULL
  } else {
    dplyr::bind_rows(abundance_tables)
  }
  bind_optional <- function(results, name) {
    tables <- lapply(results, `[[`, name)
    if (all(vapply(tables, is.null, logical(1)))) {
      NULL
    } else {
      dplyr::bind_rows(tables)
    }
  }
  .newSpatialMetricResult(
    Overview = dplyr::bind_rows(lapply(results, `[[`, "Overview")),
    Compartments = dplyr::bind_rows(lapply(results, `[[`, "Compartments")),
    CellTypeAbundance = abundance_bound,
    DeepNest = dplyr::bind_rows(lapply(results, `[[`, "DeepNest")),
    DistanceByGroup = dplyr::bind_rows(lapply(results, `[[`, "DistanceByGroup")),
    Diversity = dplyr::bind_rows(lapply(results, `[[`, "Diversity")),
    CompositionalDivergence = dplyr::bind_rows(lapply(results, `[[`, "CompositionalDivergence")),
    DistanceShape = dplyr::bind_rows(lapply(results, `[[`, "DistanceShape")),
    AuxiliaryScores = dplyr::bind_rows(lapply(results, `[[`, "AuxiliaryScores")),
    CompositionalAssociation = dplyr::bind_rows(lapply(results, `[[`, "CompositionalAssociation")),
    DistanceCorrelations = bind_optional(results, "DistanceCorrelations"),
    SpatialOpportunity = dplyr::bind_rows(lapply(results, `[[`, "SpatialOpportunity")),
    CellTypeLocalization = bind_optional(results, "CellTypeLocalization"),
    InfiltrationGradient = bind_optional(results, "InfiltrationGradient"),
    Parameters = parameters
  )
}


# .findSynoraParameters ----
.findSynoraParameters <- function(parameters, module) {
  if (!is.list(parameters)) return(NULL)
  if (identical(parameters$Module, module)) return(parameters)
  for (field in c("UpstreamParameters", "BoundaryParameters")) {
    found <- .findSynoraParameters(parameters[[field]], module)
    if (!is.null(found)) return(found)
  }
  NULL
}


# .normalizeCellTypeGroups ----
.normalizeCellTypeGroups <- function(cell_types_of_interest) {
  if (is.character(cell_types_of_interest))
    cell_types_of_interest <- as.list(cell_types_of_interest)
  if (!is.list(cell_types_of_interest))
    stop("CELL_TYPES_OF_INTEREST must be a character vector or list of character vectors.")
  if (!all(vapply(cell_types_of_interest, is.character, logical(1))))
    stop("Each CELL_TYPES_OF_INTEREST entry must be a character vector.")

  group_names <- names(cell_types_of_interest)
  if (is.null(group_names)) group_names <- rep("", length(cell_types_of_interest))
  resolved_names <- vapply(seq_along(cell_types_of_interest), function(i) {
    if (!is.na(group_names[i]) && nzchar(group_names[i])) return(group_names[i])
    values <- cell_types_of_interest[[i]]
    if (length(values) == 1 && !is.na(values)) return(values)
    stop("CELL_TYPES_OF_INTEREST entry ", i,
         " must be one non-missing value when unnamed. Name multi-value groups, ",
         "e.g. list(MyGroup = c('A', 'B')).")
  }, character(1))
  if (anyDuplicated(resolved_names))
    stop("CELL_TYPES_OF_INTEREST resolves to duplicate group names: ",
         paste(unique(resolved_names[duplicated(resolved_names)]), collapse = ", "))
  if ("All" %in% resolved_names)
    stop("CELL_TYPES_OF_INTEREST cannot use the reserved group name 'All'.")
  purrr::set_names(cell_types_of_interest, resolved_names)
}


# .autoDetectCellTypeGroups ----
.autoDetectCellTypeGroups <- function(cell_type, cell_type_column) {
  detected <- sort(unique(cell_type[!is.na(cell_type)]))
  if (length(detected) == 0)
    stop("CELL_TYPE_COLUMN '", cell_type_column, "' contains no non-missing values.")
  if ("All" %in% detected)
    stop("CELL_TYPE_COLUMN '", cell_type_column,
         "' contains the reserved label 'All'. Rename this cell-type label ",
         "before auto-detection, or supply CELL_TYPES_OF_INTEREST explicitly.")
  warning("[Synora] CELL_TYPES_OF_INTEREST not supplied. Auto-detecting ",
          length(detected), " group(s) from CELL_TYPE_COLUMN '", cell_type_column, "'.",
          call. = FALSE)
  message("[Synora] Detected group(s): ", paste(detected, collapse = ", "))
  purrr::set_names(as.list(detected), detected)
}


# .spatialOptionalColumnMessages ----
# Per-process cache so a missing optional column is announced once per session,
# not once per sample in a batch.
.spatialOptionalColumnMessages <- new.env(parent = emptyenv())

.notifyMissingOptionalColumn <- function(param_name, column_name) {
  key <- paste(param_name, column_name, sep = "|")
  if (!exists(key, envir = .spatialOptionalColumnMessages, inherits = FALSE)) {
    assign(key, TRUE, envir = .spatialOptionalColumnMessages)
    message("[Synora] ", param_name, " column '", column_name,
            "' not found in INPUT; its derived features will be NA.")
  }
}


# .resolveOptionalColumn ----
# NULL means "intentionally skipped" and stays silent. A supplied name that is
# absent from INPUT is announced once and degrades to NULL so the affected
# features are NA rather than aborting the whole call.
.resolveOptionalColumn <- function(INPUT, column_name, param_name) {
  if (is.null(column_name)) return(NULL)
  if (!column_name %in% names(INPUT)) {
    .notifyMissingOptionalColumn(param_name, column_name)
    return(NULL)
  }
  column_name
}


.boundaryStrata <- function(input, column, skip) {
  if (skip) return(NULL)
  if (is.null(column) || !column %in% names(input)) return(rep(NA_character_, nrow(input)))
  as.character(input[[column]])
}

# Capacity planning and metric computation must count the same compartments.
.spatialCompartmentMasks <- function(compartment, boundary_annotation) {
  masks <- list(Nest = compartment == "Nest", Boundary = compartment == "Boundary")
  if (!is.null(boundary_annotation)) {
    masks$Boundary_Inner <- boundary_annotation == "Boundary_Inner"
    masks$Boundary_Outer <- boundary_annotation == "Boundary_Outer"
  }
  masks$Outside <- compartment == "Outside"
  masks$Noise <- compartment == "Noise"
  masks$MissingAnnotation <- is.na(compartment)
  masks
}

# .buildCompartmentMasks ----
# Single source of truth for the compartment/group masks shared by
# .buildDiversityRows(), .buildCompositionalAssociation(), and
# $AuxiliaryScores.
.buildCompartmentMasks <- function(compartment, boundary_annotation, cell_type,
                                   groups) {
  n_cells <- length(compartment)
  compartment_masks <- .spatialCompartmentMasks(compartment, boundary_annotation)
  group_definitions <- c(list(All = NULL), groups)
  group_masks <- purrr::imap(group_definitions, function(group_values, group_name) {
    if (identical(group_name, "All")) rep(TRUE, n_cells) else
      !is.na(cell_type) & cell_type %in% group_values
  })
  named_groups <- group_masks[setdiff(names(group_masks), "All")]
  if (length(named_groups) == 0) {
    membership_count <- integer(n_cells)
    panel_available <- FALSE
  } else {
    membership_count <- Reduce(`+`, lapply(named_groups, as.integer))
    panel_available <- TRUE
  }
  list(
    compartment_masks = compartment_masks,
    group_masks = group_masks,
    membership_count = membership_count,
    panel_available = panel_available,
    is_mutually_exclusive = panel_available && all(membership_count <= 1),
    n_cells = n_cells
  )
}


# .renyiEntropy ----
# H_alpha = 1/(1-alpha) * log(sum(p^alpha)), with the alpha = 1 Shannon limit
# and the alpha = Inf min-entropy limit. Only non-empty categories contribute.
.renyiEntropy <- function(probabilities, alpha, shannon_value) {
  p <- probabilities[probabilities > 0]
  if (length(p) == 0) return(NA_real_)
  if (is.infinite(alpha)) {
    -log(max(p))
  } else if (alpha == 1) {
    shannon_value
  } else if (alpha == 0) {
    log(length(p))
  } else {
    1 / (1 - alpha) * log(sum(p ^ alpha))
  }
}


# .chao1Richness ----
# Chao1 = S_obs + f1^2 / (2 * f2), with the bias-corrected form
# S_obs + f1 * (f1 - 1) / 2 when no doubletons are observed. With no
# singletons the estimator returns the observed richness.
.chao1Richness <- function(counts) {
  counts <- counts[counts > 0]
  if (length(counts) == 0) return(NA_real_)
  f1 <- sum(counts == 1)
  f2 <- sum(counts == 2)
  s_obs <- length(counts)
  if (f2 == 0) s_obs + f1 * (f1 - 1) / 2 else s_obs + f1 ^ 2 / (2 * f2)
}


# .fisherAlpha ----
# Fisher's log-series alpha: the positive solution alpha of
#   S = alpha * log1p(N / alpha),
# where S is the number of non-empty categories and N the total count.
# alpha * log1p(N / alpha) increases strictly from 0 to N as alpha goes from
# 0 to infinity, so a finite solution exists iff 0 < S < N. When S >= N every
# cell is its own category and the parameter is unbounded, matching the
# convention used for habitat diversity in the GC_CellDIVE methodology;
# both degenerate cases return NA. Uses the same counts (including the
# explicit Unclassified mass) as Shannon/Simpson so all diversity metrics
# share one composition basis.
.fisherAlpha <- function(counts) {
  s_obs <- sum(counts > 0)
  n_total <- sum(counts)
  if (s_obs <= 0 || s_obs >= n_total) return(NA_real_)
  f <- function(alpha) alpha * log1p(n_total / alpha) - s_obs
  upper <- 1
  while (f(upper) <= 0 && upper < .Machine$double.xmax / 2) {
    upper <- upper * 2
  }
  if (!is.finite(upper) || f(upper) <= 0) return(NA_real_)
  root <- tryCatch(
    stats::uniroot(
      f, interval = c(.Machine$double.eps, upper),
      tol = .Machine$double.eps ^ 0.5
    )$root,
    error = function(e) NA_real_
  )
  if (length(root) != 1 || !is.finite(root)) NA_real_ else root
}


# .fitDecayRate ----
# Fit count ~ N0 * exp(-lambda * distance) by non-linear least squares on
# equal-width bins of positive (Nest-side) distances. Returns NA on any
# degenerate input or convergence failure.
#
# Distance is measured in the boundary geometry's own units, so bin midpoints
# are routinely in the hundreds or thousands. The fit therefore regresses on
# midpoints rescaled by their median and starts at lambda = 1 in those units:
# a start of 0.1 per raw unit makes exp(-lambda * mid) numerically zero across
# the whole histogram, the Gauss-Newton gradient degenerates, and nls() fails
# with "Missing value or an infinity produced when evaluating the model". The
# rescaling is only a change of units for the optimizer -- the fitted curve is
# identical, and the returned lambda is converted back to "per distance unit".
.fitDecayRate <- function(x) {
  x <- x[is.finite(x) & x > 0]
  if (length(x) < 10 || max(x) <= min(x)) return(NA_real_)
  breaks <- seq(min(x), max(x), length.out = 11)
  mids <- (breaks[-1] + breaks[-length(breaks)]) / 2
  binned <- cut(x, breaks = breaks, include.lowest = TRUE)
  counts <- as.numeric(table(binned))
  if (sum(counts > 0) < 3) return(NA_real_)
  scale <- stats::median(mids)
  fit <- suppressWarnings(tryCatch(
    stats::nls(
      counts ~ N0 * exp(-lambda * (mids / scale)),
      start = list(N0 = counts[1], lambda = 1),
      control = stats::nls.control(warnOnly = TRUE, maxiter = 300)
    ),
    error = function(e) NULL
  ))
  if (is.null(fit)) return(NA_real_)
  lambda <- unname(stats::coef(fit)[["lambda"]]) / scale
  # A decay constant cannot be negative or unbounded: a non-decaying profile
  # is reported as NA rather than as a plausible-looking wrong sign.
  if (length(lambda) != 1 || !is.finite(lambda) || lambda <= 0) NA_real_ else lambda
}


# .safeSkewness / .safeExcessKurtosis ----
# moments::skewness()/kurtosis() return 0/1.5 rather than NaN on tiny inputs,
# and NaN when variance is zero; guard explicitly so degenerate slices yield NA.
.safeSkewness <- function(x) {
  x <- x[is.finite(x)]
  if (length(x) >= 3 && stats::var(x) > 0) moments::skewness(x) else NA_real_
}

.safeExcessKurtosis <- function(x) {
  x <- x[is.finite(x)]
  if (length(x) >= 4 && stats::var(x) > 0) moments::kurtosis(x) - 3 else NA_real_
}


# .resolveDistanceBinWidth ----
# Resolve the fixed bin width: an explicit DISTANCE_BIN_WIDTH wins, otherwise
# the upstream GetBoundary() neighbourhood radius recorded in
# SynoraParameters is inherited, falling back to 10 distance units when no
# radius is available. The source is recorded alongside the value.
.resolveDistanceBinWidth <- function(INPUT, DISTANCE_BIN_WIDTH) {
  if (!is.null(DISTANCE_BIN_WIDTH)) {
    return(list(width = DISTANCE_BIN_WIDTH, source = "Explicit"))
  }
  boundary_parameters <- .findSynoraParameters(
    attr(INPUT, "SynoraParameters"), "GetBoundary"
  )
  radius <- boundary_parameters$NeighborRadius
  if (is.numeric(radius) && length(radius) == 1 && is.finite(radius) &&
      radius > 0) {
    return(list(width = radius, source = "UpstreamRadius"))
  }
  list(width = 10, source = "Default10")
}


# .resolveDistanceBinBreaks ----
.resolveDistanceBinBreaks <- function(distance, DISTANCE_BIN_BREAKS,
                                      DISTANCE_BIN_WIDTH,
                                      RESOLVED_BIN_BREAKS = NULL) {
  if (!is.null(DISTANCE_BIN_BREAKS)) {
    return(list(breaks = DISTANCE_BIN_BREAKS, policy = "Explicit"))
  }
  if (!is.null(RESOLVED_BIN_BREAKS)) {
    return(list(breaks = RESOLVED_BIN_BREAKS, policy = "FixedWidthMicron"))
  }
  x <- distance[is.finite(distance)]
  if (length(x) == 0) {
    return(list(breaks = NULL, policy = "NoFiniteDistance"))
  }
  upper <- ceiling(max(abs(x)) / DISTANCE_BIN_WIDTH) * DISTANCE_BIN_WIDTH
  if (upper == 0) upper <- DISTANCE_BIN_WIDTH
  list(
    breaks = seq(-upper, upper, by = DISTANCE_BIN_WIDTH),
    policy = "FixedWidthMicron"
  )
}


# .binDistanceFractions ----
# Long-form bin table backing Distance_Entropy and Resolved_Bin_Breaks.
# Returns a list with the bin tibble, the resolved breaks used (NULL when no
# finite distance exists), and the per-cell bin assignment aligned to
# distance[is.finite(distance)].
.binDistanceFractions <- function(distance, breaks) {
  x <- distance[is.finite(distance)]
  if (length(x) == 0) {
    return(list(
      bins = tibble::tibble(
        Bin_Number = integer(), Bin_Label = character(), Bin_Low = numeric(),
        Bin_High = numeric(), N_Cells = integer(), Fraction = numeric(),
        Direction = character(), Bin_Support_Status = character(),
        N_Underflow = integer(), N_Overflow = integer(),
        Fraction_Underflow = numeric(), Fraction_Overflow = numeric()
      ),
      breaks = NULL,
      bin_index = integer(),
      n_below = NA_integer_, n_above = NA_integer_
    ))
  }
  usable_breaks <- !is.null(breaks) && length(unique(breaks)) >= 2
  if (usable_breaks) {
    # right = FALSE gives half-open intervals [low, high); with symmetric
    # breaks around zero, zero always falls in the first Nestward bin and the
    # sign of the distance is preserved as the bin direction.
    bin_index <- cut(x, breaks = breaks, include.lowest = TRUE, right = FALSE,
                     labels = FALSE)
    counts <- tabulate(bin_index, nbins = length(breaks) - 1)
    fmt <- function(v) format(v, trim = TRUE, scientific = FALSE)
    n_below <- sum(x < min(breaks))
    n_above <- sum(x > max(breaks))
    bin_rows <- tibble::tibble(
      Bin_Number = seq_along(counts),
      Bin_Low = breaks[-length(breaks)],
      Bin_High = breaks[-1],
      N_Cells = as.integer(counts),
      Fraction = counts / length(x),
      Direction = dplyr::if_else(breaks[-1] <= 0, "Outward", "Nestward"),
      Bin_Support_Status = dplyr::if_else(
        counts > 0, "SupportedWithCells", "NoObservedCellSupport"
      ),
      N_Underflow = n_below,
      N_Overflow = n_above,
      Fraction_Underflow = n_below / length(x),
      Fraction_Overflow = n_above / length(x)
    )
    bin_rows <- dplyr::mutate(
      bin_rows,
      Bin_Label = paste0(
        .data$Direction, "[", fmt(.data$Bin_Low), ",", fmt(.data$Bin_High), ")"
      )
    )
  } else {
    bin_index <- rep(1L, length(x))
    bin_rows <- tibble::tibble(
      Bin_Number = 1L,
      Bin_Label = if (max(x) <= 0) "Outward[All]" else "Nestward[All]",
      Bin_Low = min(x),
      Bin_High = max(x),
      N_Cells = as.integer(length(x)),
      Fraction = 1,
      Direction = if (max(x) <= 0) "Outward" else "Nestward",
      Bin_Support_Status = "SupportedWithCells",
      N_Underflow = 0L,
      N_Overflow = 0L,
      Fraction_Underflow = 0,
      Fraction_Overflow = 0
    )
    breaks <- NULL
  }
  list(
    bins = bin_rows, breaks = breaks, bin_index = bin_index,
    n_below = if (usable_breaks) n_below else 0L,
    n_above = if (usable_breaks) n_above else 0L
  )
}


# .safeRatio / .wilsonCI ----
# Shared ratio and Wilson-interval helpers so builders do not duplicate the
# implementation. NA or zero denominators return NA, never an observed zero.
.safeRatio <- function(numerator, denominator) {
  if (is.na(denominator) || denominator == 0) NA_real_ else numerator / denominator
}
.wilsonCI <- function(n_success, n_total) {
  if (is.na(n_total) || n_total == 0) return(c(NA_real_, NA_real_))
  z <- stats::qnorm(0.975)
  proportion <- n_success / n_total
  denominator <- 1 + z ^ 2 / n_total
  centre <- (proportion + z ^ 2 / (2 * n_total)) / denominator
  half_width <- z * sqrt(
    proportion * (1 - proportion) / n_total + z ^ 2 / (4 * n_total ^ 2)
  ) / denominator
  c(max(0, centre - half_width), min(1, centre + half_width))
}


# .validateSignedDistance ----
# Validate the signed-distance convention against observed data. Default
# convention: Outside < 0, Boundary ~ 0, Nest > 0. SynoraParameters metadata
# is treated as lineage evidence only: contradictory observed signs override
# it and produce an invalid/unavailable status.
.validateSignedDistance <- function(compartment, distance, has_distance_column,
                                    parameters, DISTANCE_COLUMN, tolerance) {
  if (!has_distance_column) {
    return(list(
      status = "MissingDistanceColumn", verified = FALSE, source = "Unavailable",
      tolerance = tolerance, validation = "Complete",
      n_contradictions = NA_integer_, n_boundary_nonzero = NA_integer_,
      n_nest_negative = NA_integer_, n_outside_positive = NA_integer_,
      has_boundary_finite = FALSE, has_nest_finite = FALSE,
      has_nest_positive = FALSE, has_outside_finite = FALSE,
      metadata_default = FALSE
    ))
  }
  is_boundary <- compartment == "Boundary" & !is.na(compartment)
  is_nest <- compartment == "Nest" & !is.na(compartment)
  is_outside <- compartment == "Outside" & !is.na(compartment)
  has_boundary_finite <- any(is_boundary & is.finite(distance))
  has_nest_finite <- any(is_nest & is.finite(distance))
  has_nest_positive <- any(is_nest & is.finite(distance) & distance > tolerance)
  has_outside_finite <- any(is_outside & is.finite(distance))

  n_boundary_nonzero <- sum(is_boundary & is.finite(distance) &
                              abs(distance) > tolerance)
  n_nest_negative <- sum(is_nest & is.finite(distance) & distance < -tolerance)
  n_outside_positive <- sum(is_outside & is.finite(distance) & distance > tolerance)
  n_contradictions <- n_boundary_nonzero + n_nest_negative + n_outside_positive

  boundary_ok <- !any(is_boundary) ||
    (has_boundary_finite && n_boundary_nonzero == 0)
  # Nest presence is not required for verification: a sample with no Nest
  # cells (or Nest cells with no positive finite distances) is verified when
  # no sign contradiction is observed, and the absence is reported by the
  # opportunity status rather than as a validation failure.
  nest_ok <- !any(is_nest) || n_nest_negative == 0
  outside_ok <- !any(is_outside) ||
    (has_outside_finite && n_outside_positive == 0)
  structure_ok <- boundary_ok && nest_ok && outside_ok

  metadata_default <- is.list(parameters) &&
    identical(parameters$Module, "GetDist2Boundary") &&
    identical(parameters$DistanceColumn, DISTANCE_COLUMN) &&
    identical(parameters$Direction, list(negative = "Outside", positive = "Nest"))

  checks <- c(boundary = any(is_boundary), nest = any(is_nest),
              outside = any(is_outside))
  validation <- if (all(checks)) "Complete" else "Partial"

  if (metadata_default && n_contradictions == 0) {
    source <- "SynoraParameters"
    verified <- TRUE
  } else if (structure_ok) {
    source <- "StructuralFallback"
    verified <- TRUE
  } else if (metadata_default && n_contradictions > 0) {
    source <- "SynoraParametersContradicted"
    verified <- FALSE
  } else {
    source <- "Unavailable"
    verified <- FALSE
  }
  status <- if (verified) "Verified"
    else if (n_contradictions > 0) "ContradictorySigns"
    else "Unverified"

  list(
    status = status, verified = verified, source = source,
    tolerance = tolerance, validation = validation,
    n_contradictions = n_contradictions,
    n_boundary_nonzero = n_boundary_nonzero,
    n_nest_negative = n_nest_negative,
    n_outside_positive = n_outside_positive,
    has_boundary_finite = has_boundary_finite,
    has_nest_finite = has_nest_finite,
    has_nest_positive = has_nest_positive,
    has_outside_finite = has_outside_finite,
    metadata_default = metadata_default
  )
}


# .buildSpatialOpportunity ----
# Sample-level spatial opportunity: whether Nest/Outside compartments are
# assessable from the observed data. A sample with no Nest cells is reported
# as NoNestDetected rather than as evidence of biological exclusion.
.buildSpatialOpportunity <- function(sample_id, n_cells, distance, compartment,
                                     direction, extended) {
  has_distance <- !identical(direction$status, "MissingDistanceColumn")
  n_finite <- if (has_distance) sum(is.finite(distance)) else NA_integer_
  n_nest <- sum(compartment == "Nest", na.rm = TRUE)
  n_boundary <- sum(compartment == "Boundary", na.rm = TRUE)
  n_outside <- sum(compartment == "Outside", na.rm = TRUE)
  nest_finite <- has_distance & is.finite(distance) &
    compartment == "Nest" & !is.na(compartment)
  outside_finite <- has_distance & is.finite(distance) &
    compartment == "Outside" & !is.na(compartment)
  n_nest_finite <- if (has_distance) sum(nest_finite, na.rm = TRUE) else NA_integer_
  n_outside_finite <- if (has_distance) sum(outside_finite, na.rm = TRUE) else NA_integer_
  n_positive_nest <- if (has_distance && direction$verified) {
    sum(nest_finite & distance > 0, na.rm = TRUE)
  } else {
    NA_integer_
  }
  nest_depth <- if (has_distance && direction$verified) {
    distance[nest_finite & distance > 0]
  } else {
    numeric()
  }
  outside_mag <- if (has_distance && direction$verified) {
    abs(distance[outside_finite])
  } else {
    numeric()
  }

  status <- "Valid"
  if (!has_distance) {
    status <- "MissingDistanceColumn"
  } else if (!direction$verified) {
    status <- "DirectionUnverified"
  } else if (n_nest == 0) {
    status <- "NoNestDetected"
  } else if (n_nest > 0 && n_nest_finite == 0) {
    status <- "NestPresentNoFiniteDistance"
  } else if (n_nest_finite > 0 && n_positive_nest == 0) {
    status <- "NoPositiveNestDepth"
  }

  q <- function(x, p) {
    if (length(x) > 0) stats::quantile(x, p, names = FALSE) else NA_real_
  }
  tibble::tibble(
    SampleID = sample_id,
    Opportunity_Status = status,
    N_Cells_Total = n_cells,
    N_Finite_Distance = n_finite,
    N_Nest = n_nest,
    N_Boundary = n_boundary,
    N_Outside = n_outside,
    N_Positive_Nest_Distance = n_positive_nest,
    Nest_Depth_Median = q(nest_depth, 0.50),
    Nest_Depth_P90 = q(nest_depth, 0.90),
    Nest_Depth_Max = if (extended) q(nest_depth, 1),
    Outside_Distance_P90 = q(outside_mag, 0.90),
    Outside_Distance_Max = if (extended) q(outside_mag, 1),
    Has_Nest_Opportunity = has_distance && direction$verified && n_nest > 0 &&
      !is.na(n_positive_nest) && n_positive_nest > 0,
    Has_Outside_Opportunity = has_distance && direction$verified && n_outside > 0 &&
      !is.na(n_outside_finite) && n_outside_finite > 0,
    Direction_Verified = direction$verified
  )
}


# .buildCellTypeLocalization ----
# P(Compartment | Group): where all cells of a named group are located, across
# the fixed compartments. Boundary_Inner/Boundary_Outer are sub-strata of
# Boundary and must not be summed with the coarse Boundary row.
.buildCellTypeLocalization <- function(group_masks, compartment_masks, sample_id,
                                       is_mutually_exclusive) {
  named_groups <- group_masks[setdiff(names(group_masks), "All")]
  if (length(named_groups) == 0) return(NULL)
  purrr::imap_dfr(named_groups, function(in_group, group_name) {
    n_total <- sum(in_group, na.rm = TRUE)
    purrr::imap_dfr(compartment_masks, function(mask, comp_name) {
      n_in_comp <- sum(mask & in_group, na.rm = TRUE)
      alloc <- .safeRatio(n_in_comp, n_total)
      ci <- .wilsonCI(n_in_comp, n_total)
      tibble::tibble(
        SampleID = sample_id,
        Group = group_name,
        Compartment = comp_name,
        N_Group_In_Compartment = n_in_comp,
        N_Group_Total = n_total,
        Allocation_Fraction = alloc,
        Allocation_CI_Low = ci[1],
        Allocation_CI_High = ci[2],
        Denominator = "N_Cells_Group_Total",
        Localization_Status = if (n_total == 0) "NoGroupCells" else "Valid",
        Groups_Overlap = !is_mutually_exclusive
      )
    })
  })
}


# .buildDeepNest ----
# Nest-penetration summary per group (and All). Deep cells are Nest cells with
# strictly positive signed distance; weights are log1p(distance / scale) with
# scale the sample median positive Nest distance. Unavailable calculations are
# NA (never zero); valid observed absence is zero.
.buildDeepNest <- function(sample_id, group_masks, distance, compartment,
                           direction, opportunity, extended) {
  has_distance <- !identical(direction$status, "MissingDistanceColumn")
  assessable <- direction$verified
  sample_status <- opportunity$Opportunity_Status
  deep_idx <- if (assessable) {
    which(compartment == "Nest" & is.finite(distance) & distance > 0)
  } else {
    integer()
  }
  nest_scale <- if (length(deep_idx) > 0) {
    stats::median(distance[deep_idx])
  } else {
    NA_real_
  }
  deep_weight <- if (assessable && length(deep_idx) > 0 &&
                     is.finite(nest_scale) && nest_scale > 0) {
    log1p(distance[deep_idx] / nest_scale)
  } else {
    numeric()
  }
  weight_total <- sum(deep_weight)

  purrr::imap_dfr(group_masks, function(in_group, group_name) {
    n_total <- sum(in_group, na.rm = TRUE)
    n_finite <- sum(in_group & is.finite(distance), na.rm = TRUE)
    n_nest <- sum(in_group & compartment == "Nest", na.rm = TRUE)
    n_pos <- if (assessable) {
      sum(in_group & compartment == "Nest" & is.finite(distance) & distance > 0)
    } else {
      NA_integer_
    }
    group_weights <- if (assessable && length(deep_idx) > 0) {
      deep_weight[in_group[deep_idx]]
    } else {
      numeric()
    }
    weight_sum <- if (assessable) sum(group_weights) else NA_real_

    status <- if (!has_distance) {
      "MissingDistanceColumn"
    } else if (!direction$verified) {
      "DirectionUnverified"
    } else if (sample_status %in% c(
      "NoNestDetected", "NestPresentNoFiniteDistance",
      "NoPositiveNestDepth"
    )) {
      sample_status
    } else {
      "Valid"
    }

    depth_vals <- if (assessable && !is.na(n_pos) && n_pos > 0) {
      distance[in_group & compartment == "Nest" & !is.na(compartment) &
                 is.finite(distance) & distance > 0]
    } else {
      numeric()
    }
    q <- function(x, p) {
      if (length(x) > 0) stats::quantile(x, p, names = FALSE) else NA_real_
    }

    tibble::tibble(
      SampleID = sample_id,
      Group = group_name,
      DeepNest_Status = status,
      N_Group_Total = n_total,
      N_Group_Finite_Distance = n_finite,
      N_Group_Nest = n_nest,
      N_Group_Positive_Nest = n_pos,
      Nest_Depth_Median = q(depth_vals, 0.50),
      Nest_Depth_P90 = q(depth_vals, 0.90),
      Mean_Depth_Weight = if (extended) .safeRatio(weight_sum, n_pos),
      Overall_Penetration_Score = if (extended) .safeRatio(weight_sum, n_total),
      Depth_Weighted_Abundance = if (extended) weight_sum,
      Depth_Weighted_Composition_Fraction = if (assessable &&
                                                is.finite(weight_total) &&
                                                weight_total > 0) {
        weight_sum / weight_total
      } else {
        NA_real_
      },
      Scale_Reference = nest_scale,
      Direction_Verified = direction$verified
    )
  })
}


# .buildInfiltrationGradient ----
# Per-group binomial model of P(group | positive Nest depth) against scaled
# positive Nest distance (per GRADIENT_DISTANCE_UNIT units). This measures
# enrichment relative to the observed cellular distribution over depth, not
# density per tissue area: the inputs contain no distance-band area, so no
# area-adjusted uniformity claim is made.
.buildInfiltrationGradient <- function(sample_id, group_masks, distance,
                                       compartment, direction, opportunity,
                                       GRADIENT_DISTANCE_UNIT,
                                       extended) {
  named_groups <- group_masks[setdiff(names(group_masks), "All")]
  if (length(named_groups) == 0) return(NULL)
  has_distance <- !identical(direction$status, "MissingDistanceColumn")
  assessable <- direction$verified &&
    identical(opportunity$Opportunity_Status, "Valid")
  deep_idx <- if (assessable) {
    which(compartment == "Nest" & is.finite(distance) & distance > 0)
  } else {
    integer()
  }
  base_status <- if (!has_distance) {
    "MissingDistanceColumn"
  } else if (!direction$verified) {
    "DirectionUnverified"
  } else if (!identical(opportunity$Opportunity_Status, "Valid")) {
    "NoNestOpportunity"
  } else {
    "Assessable"
  }

  purrr::imap_dfr(named_groups, function(in_group, group_name) {
    if (!assessable || length(deep_idx) < 2) {
      return(tibble::tibble(
        SampleID = sample_id, Group = group_name,
        N_Cells_Model = if (assessable) length(deep_idx) else NA_integer_,
        N_Group_Cells_Model = if (assessable) sum(in_group[deep_idx]) else NA_integer_,
        Distance_Range = NA_real_,
        Gradient_Slope = if (extended) NA_real_, Gradient_Odds_Ratio = NA_real_,
        Gradient_SE = if (extended) NA_real_, Gradient_PValue = if (extended) NA_real_,
        Gradient_Status = if (assessable) "InsufficientCells" else base_status,
        Gradient_Direction = "NotAssessable"
      ))
    }
    y <- as.integer(in_group[deep_idx])
    x <- distance[deep_idx]
    x_scaled <- x / GRADIENT_DISTANCE_UNIT
    n_group_model <- sum(y)
    status <- "Assessable"
    if (n_group_model == 0 || n_group_model == length(y)) {
      status <- "InsufficientCells"
    } else if (diff(range(x_scaled)) <= 0) {
      status <- "InsufficientDepthRange"
    }
    slope <- NA_real_
    se <- NA_real_
    p_value <- NA_real_
    if (status == "Assessable") {
      fit <- tryCatch(
        stats::glm(y ~ x_scaled, family = stats::binomial),
        error = function(e) NULL
      )
      if (!is.null(fit)) {
        cf <- stats::coef(summary(fit))
        slope <- unname(cf[2, 1])
        se <- unname(cf[2, 2])
        p_value <- unname(cf[2, 4])
      }
      if (!is.finite(slope) || !is.finite(se)) status <- "NotAssessable"
    }
    direction_label <- if (status != "Assessable") {
      "NotAssessable"
    } else if (slope > 0) {
      "Increasing"
    } else if (slope < 0) {
      "Decreasing"
    } else {
      "NoDetectedTrend"
    }
    tibble::tibble(
      SampleID = sample_id, Group = group_name,
      N_Cells_Model = length(y),
      N_Group_Cells_Model = n_group_model,
      Distance_Range = diff(range(x)),
      Gradient_Slope = if (extended) slope,
      Gradient_Odds_Ratio = if (is.finite(slope)) exp(slope) else NA_real_,
      Gradient_SE = if (extended) se,
      Gradient_PValue = if (extended) p_value,
      Gradient_Status = status,
      Gradient_Direction = direction_label
    )
  })
}


# .buildDistanceCorrelations ----
# Spearman correlation between Distance2Boundary and the BoundaryScore
# column, per sample, with the two-sided asymptotic p-value. Constant scores
# or fewer than two finite paired observations are reported as NA.
.buildDistanceCorrelations <- function(distance, score_columns, sample_id) {
  if (length(score_columns) == 0) {
    return(tibble::tibble(
      SampleID = character(), Score = character(), N_Cells = integer(),
      Spearman_Rho = numeric(), Spearman_PValue = numeric()
    ))
  }
  purrr::imap_dfr(score_columns, function(score_values, score_name) {
    paired_ok <- is.finite(distance) & is.finite(score_values)
    n_paired <- sum(paired_ok)
    rho <- if (n_paired >= 2 &&
               stats::sd(distance[paired_ok]) > 0 &&
               stats::sd(score_values[paired_ok]) > 0) {
      stats::cor(distance[paired_ok], score_values[paired_ok],
                 method = "spearman")
    } else {
      NA_real_
    }
    p_value <- if (is.finite(rho)) {
      test <- stats::cor.test(
        distance[paired_ok], score_values[paired_ok],
        method = "spearman", exact = FALSE
      )
      unname(test$p.value)
    } else {
      NA_real_
    }
    tibble::tibble(
      SampleID = sample_id, Score = score_name, N_Cells = n_paired,
      Spearman_Rho = rho, Spearman_PValue = p_value
    )
  })
}


# .buildCompositionalAssociation ----
# Chi-square association between the five disjoint compartments and the
# cell-type panel, restricted to cells assigned to exactly one group.
.buildCompositionalAssociation <- function(masks, sample_id, extended) {
  empty_result <- function(status) {
    tibble::tibble(
      SampleID = sample_id, Chi_Square_Statistic = if (extended) NA_real_,
      Chi_Square_PValue = if (extended) NA_real_, Cramers_V = NA_real_,
      Association_Status = status
    )
  }
  named_groups <- masks$group_masks[setdiff(names(masks$group_masks), "All")]
  if (length(named_groups) == 0) return(empty_result("NoCellTypePanel"))
  if (!masks$is_mutually_exclusive) return(empty_result("OverlappingGroups"))

  compartment_names <- c("Nest", "Boundary", "Outside", "Noise",
                         "MissingAnnotation")
  classified <- masks$membership_count == 1
  counts <- vapply(named_groups, function(in_group) {
    vapply(compartment_names, function(compartment_name) {
      sum(masks$compartment_masks[[compartment_name]] & in_group & classified,
          na.rm = TRUE)
    }, integer(1))
  }, integer(length(compartment_names)))
  n_classified <- sum(counts)
  row_keep <- rowSums(counts) > 0
  col_keep <- colSums(counts) > 0
  counts <- counts[row_keep, col_keep, drop = FALSE]
  if (n_classified < 2 || nrow(counts) < 2 || ncol(counts) < 2) {
    return(empty_result("InsufficientCells"))
  }
  expected <- outer(rowSums(counts), colSums(counts)) / n_classified
  sparse <- any(expected < 5)
  test <- if (sparse && extended) {
    warning(
      "[Synora] CompositionalAssociation: expected cell counts below 5; ",
      "using a simulated chi-square p-value.",
      call. = FALSE
    )
    stats::chisq.test(counts, simulate.p.value = TRUE, B = 2000)
  } else {
    # The simulated test uses the uncorrected statistic, even for 2 x 2.
    # Keep V identical across panels without sampling a null distribution.
    suppressWarnings(stats::chisq.test(counts, correct = !sparse))
  }
  cramers_v <- sqrt(
    unname(test$statistic) /
      (n_classified * (min(nrow(counts), ncol(counts)) - 1))
  )
  tibble::tibble(
    SampleID = sample_id,
    Chi_Square_Statistic = if (extended) unname(test$statistic),
    Chi_Square_PValue = if (extended) unname(test$p.value),
    Cramers_V = cramers_v,
    Association_Status = "Valid"
  )
}


# .buildDiversityRows ----
# Diversity needs a partition, unlike enrichment where overlapping groups are
# meaningful. Retain an Unclassified mass so valid panels sum to one.
.buildDiversityRows <- function(masks, sample_id, RAREFACTION_N, RENYI_ALPHAS,
                                extended, RAREFIED = FALSE) {
  compartment_masks <- masks$compartment_masks
  group_masks <- masks$group_masks
  membership_count <- masks$membership_count
  is_mutually_exclusive <- masks$is_mutually_exclusive
  panel_available <- masks$panel_available
  n_cells <- masks$n_cells
  named_groups <- group_masks[setdiff(names(group_masks), "All")]
  if (panel_available && !is_mutually_exclusive) {
    warning(
      "[Synora] CELL_TYPES_OF_INTEREST groups overlap; Diversity Shannon, ",
      "Shannon_Normalized, and Simpson will be NA for this sample. See ",
      "Diversity_Status for the reason.",
      call. = FALSE
    )
  }
  shannon <- function(probabilities) {
    probabilities <- probabilities[probabilities > 0]
    if (length(probabilities) == 0) NA_real_ else -sum(probabilities * log(probabilities))
  }
  jsd <- function(p, q) {
    midpoint <- 0.5 * (p + q)
    kl_divergence <- function(a, b) {
      keep <- a > 0 & b > 0
      sum(a[keep] * log(a[keep] / b[keep]))
    }
    0.5 * kl_divergence(p, midpoint) + 0.5 * kl_divergence(q, midpoint)
  }
  make_probabilities <- function(mask) {
    n_compartment <- sum(mask, na.rm = TRUE)
    n_classified <- sum(mask & membership_count == 1, na.rm = TRUE)
    n_unclassified <- sum(mask & membership_count == 0, na.rm = TRUE)
    valid <- is_mutually_exclusive && n_compartment > 0 && n_classified > 0
    counts <- if (valid) {
      c(
        vapply(named_groups, function(in_group) {
          sum(mask & in_group, na.rm = TRUE)
        }, numeric(1)),
        Unclassified = n_unclassified
      )
    } else {
      numeric()
    }
    probabilities <- if (valid) counts / n_compartment else numeric()
    list(
      NCells = n_compartment,
      NClassified = n_classified,
      NUnclassified = n_unclassified,
      Valid = valid,
      Counts = counts,
      Probabilities = probabilities
    )
  }
  global_composition <- make_probabilities(group_masks[["All"]])
  composition_by_compartment <- lapply(compartment_masks, make_probabilities)
  rarefaction_n <- if (!RAREFIED) {
    NULL
  } else if (!is.null(RAREFACTION_N)) {
    as.integer(RAREFACTION_N)
  } else {
    valid_sizes <- vapply(composition_by_compartment, function(composition) {
      if (composition$Valid) composition$NCells else NA_integer_
    }, integer(1))
    if (all(is.na(valid_sizes))) NA_integer_ else min(valid_sizes, na.rm = TRUE)
  }
  rarefied_richness <- function(counts, n_total, n_sample) {
    if (is.na(n_sample) || n_sample <= 0 || is.na(n_total) || n_total < n_sample)
      return(NA_real_)
    counts <- counts[counts > 0]
    n_categories <- length(counts)
    if (n_categories == 0) return(NA_real_)
    absence_probability <- exp(
      lchoose(n_total - counts, n_sample) - lchoose(n_total, n_sample)
    )
    n_categories - sum(absence_probability)
  }

  diversity_rows <- purrr::imap_dfr(composition_by_compartment, function(composition, compartment_name) {
    n_compartment <- composition$NCells
    n_classified <- composition$NClassified
    n_unclassified <- composition$NUnclassified
    valid <- composition$Valid
    probabilities <- composition$Probabilities
    k_effective <- if (valid) sum(probabilities > 0) else NA_integer_
    shannon_value <- if (valid) shannon(probabilities) else NA_real_
    simpson_value <- if (valid) 1 - sum(probabilities ^ 2) else NA_real_
    simpson_concentration <- if (extended && valid) {
      sum(probabilities[probabilities > 0] ^ 2)
    } else {
      NA_real_
    }
    # Renyi_Entropy_1 is Shannon by definition, so it is not emitted as a
    # separate feature when alpha = 1 is requested.
    renyi_alphas_used <- RENYI_ALPHAS[RENYI_ALPHAS != 1]
    renyi_alpha_names <- vapply(
      renyi_alphas_used,
      function(alpha) {
        label <- format(alpha, trim = TRUE, scientific = FALSE)
        paste0("Renyi_Entropy_", gsub(".", "_", label, fixed = TRUE))
      },
      character(1)
    )
    renyi_values <- stats::setNames(
      lapply(renyi_alphas_used, function(alpha) {
        .renyiEntropy(probabilities, alpha, shannon_value)
      }),
      renyi_alpha_names
    )
    row <- tibble::tibble(
      SampleID = sample_id,
      Compartment = compartment_name,
      N_Cells = n_compartment,
      N_Classified = n_classified,
      N_Unclassified = n_unclassified,
      Classified_Fraction = if (valid) {
        n_classified / n_compartment
      } else {
        NA_real_
      },
      Is_Mutually_Exclusive = is_mutually_exclusive,
      Is_Diversity_Valid = valid,
      Diversity_Status = if (!panel_available) "NoCellTypePanel" else if (!is_mutually_exclusive) {
        "OverlappingGroups"
      } else if (n_compartment == 0) {
        "EmptyCompartment"
      } else if (n_classified == 0) {
        "NoClassifiedCells"
      } else {
        "Valid"
      },
      Shannon = shannon_value,
      Shannon_Normalized = if (!extended) NULL else if (valid && k_effective > 1) {
        shannon_value / log(k_effective)
      } else {
        NA_real_
      },
      Simpson = simpson_value,
      Richness = k_effective,
      Fisher_Alpha = if (!extended) NULL else if (valid) {
        .fisherAlpha(composition$Counts)
      } else {
        NA_real_
      },
      Rarefaction_N = rarefaction_n,
      Rarefied_Richness = if (!RAREFIED) {
        NULL
      } else if (valid) {
        rarefied_richness(composition$Counts, n_compartment, rarefaction_n)
      } else {
        NA_real_
      },
      Hill_Shannon = if (extended) exp(shannon_value),
      Hill_Simpson = if (!extended) NULL else if (valid && simpson_value < 1) {
        1 / (1 - simpson_value)
      } else {
        NA_real_
      },
      Berger_Parker_Dominance = if (valid) {
        max(probabilities)
      } else {
        NA_real_
      },
      Simpson_Evenness = if (!extended) NULL else if (valid && k_effective > 0 &&
                            is.finite(simpson_concentration) &&
                            simpson_concentration > 0) {
        (1 / simpson_concentration) / k_effective
      } else {
        NA_real_
      },
      Chao1_Richness = if (!extended) NULL else if (valid) {
        .chao1Richness(composition$Counts)
      } else {
        NA_real_
      },
      Divergence_to_Global = if (valid && global_composition$Valid) {
        jsd(probabilities, global_composition$Probabilities)
      } else {
        NA_real_
      }
    )
    if (!length(renyi_values)) return(row)
    dplyr::bind_cols(row, tibble::as_tibble(renyi_values))
  })
  divergence_pairs <- utils::combn(names(composition_by_compartment), 2, simplify = FALSE)
  # Inner and outer boundary strata are disjoint, but each is a subset of the
  # coarse Boundary compartment and therefore cannot form an independent pair.
  divergence_pairs <- Filter(function(pair) {
    !("Boundary" %in% pair &&
        any(c("Boundary_Inner", "Boundary_Outer") %in% pair))
  }, divergence_pairs)
  divergence_rows <- purrr::map_dfr(divergence_pairs, function(pair) {
    first <- composition_by_compartment[[pair[1]]]
    second <- composition_by_compartment[[pair[2]]]
    valid <- first$Valid && second$Valid
    tibble::tibble(
      SampleID = sample_id,
      Compartment_A = pair[1],
      Compartment_B = pair[2],
      Is_Valid = valid,
      JSD = if (valid) jsd(first$Probabilities, second$Probabilities) else NA_real_
    )
  })
  list(
    Diversity = diversity_rows,
    CompositionalDivergence = divergence_rows,
    RarefactionN = rarefaction_n
  )
}


# .GetSpatialMetricsSingle ----
# TRUE when a two-level input label is an exact indicator of one named group,
# in which case per-group label means add no information beyond group
# allocation.
.labelMirrorsAnyGroup <- function(label, group_masks) {
  observed <- label[!is.na(label)]
  if (length(observed) == 0) return(FALSE)
  values <- sort(unique(observed))
  if (length(values) != 2) return(FALSE)
  positive <- !is.na(label) & label == values[[2]]
  named <- group_masks[setdiff(names(group_masks), "All")]
  if (length(named) == 0) return(FALSE)
  any(vapply(named, function(mask) {
    valid <- !is.na(label)
    all(positive[valid] == mask[valid])
  }, logical(1)))
}

.GetSpatialMetricsSingle <- function(INPUT, ANNO_COLUMN, BOUNDARY_ANNO_COLUMN,
                                     DISTANCE_COLUMN, CELL_TYPE_COLUMN,
                                     CELL_TYPES_OF_INTEREST, INPUT_LABEL_COLUMN,
                                     RAREFACTION_N,
                                     RAREFACTION_POLICY, COHORT_ID, SAMPLE_ID,
                                     BOUNDARY_SCORE_COLUMN,
                                     DISTANCE_BIN_BREAKS, DISTANCE_BIN_WIDTH,
                                     DISTANCE_SIGN_TOLERANCE,
                                     GRADIENT_DISTANCE_UNIT,
                                     RESOLVED_BIN_BREAKS = NULL,
                                     RENYI_ALPHAS, MAD_CONSTANT,
                                     SKIP_INFILTRATION_GRADIENT = FALSE,
                                     SKIP_DISTANCE_CORRELATIONS = FALSE,
                                     SKIP_RAREFIED_RICHNESS = TRUE,
                                     SKIP_SKEWNESS = TRUE,
                                     SKIP_KURTOSIS = TRUE,
                                     SKIP_BOUNDARY_STRATA = TRUE,
                                     FEATURE_SET, GRADIENT_GROUPS) {
  extended <- FEATURE_SET == "extended"
  if (!ANNO_COLUMN %in% names(INPUT))
    stop("ANNO_COLUMN '", ANNO_COLUMN, "' not found in INPUT.")
  if (!is.null(CELL_TYPE_COLUMN) && !CELL_TYPE_COLUMN %in% names(INPUT))
    stop("CELL_TYPE_COLUMN '", CELL_TYPE_COLUMN, "' not found in INPUT.")
  if (!is.null(CELL_TYPES_OF_INTEREST) && is.null(CELL_TYPE_COLUMN))
    stop("CELL_TYPE_COLUMN must be supplied when CELL_TYPES_OF_INTEREST is supplied.")
  input_label_range <- c(0, 1)
  if (!is.null(INPUT_LABEL_COLUMN)) {
    if (!INPUT_LABEL_COLUMN %in% names(INPUT))
      stop("INPUT_LABEL_COLUMN '", INPUT_LABEL_COLUMN, "' not found in INPUT.")
    input_label <- INPUT[[INPUT_LABEL_COLUMN]]
    boundary_parameters <- .findSynoraParameters(attr(INPUT, "SynoraParameters"), "GetBoundary")
    if (is.list(boundary_parameters) && is.numeric(boundary_parameters$AnnotationRange))
      input_label_range <- boundary_parameters$AnnotationRange
    if (!is.numeric(input_label) || any(!is.na(input_label) &
        (!is.finite(input_label) | input_label < input_label_range[1] |
         input_label > input_label_range[2])))
      stop("INPUT_LABEL_COLUMN must be numeric with finite non-missing values in [",
           paste(input_label_range, collapse = ", "), "].")
  } else {
    input_label <- rep(NA_real_, nrow(INPUT))
  }

  has_distance_column <- DISTANCE_COLUMN %in% names(INPUT)
  if (!has_distance_column) {
    warning("DISTANCE_COLUMN '", DISTANCE_COLUMN,
            "' not found; distance-derived features will be NA.", call. = FALSE)
  } else if (!is.numeric(INPUT[[DISTANCE_COLUMN]])) {
    stop("DISTANCE_COLUMN must be numeric when present in INPUT.")
  }

  compartment <- as.character(INPUT[[ANNO_COLUMN]])
  if (any(!is.na(compartment) & !compartment %in% c("Boundary", "Nest", "Outside", "Noise")))
    stop("ANNO_COLUMN must use fixed Synora labels: Boundary, Nest, Outside, Noise.")
  boundary_annotation <- .boundaryStrata(INPUT, BOUNDARY_ANNO_COLUMN, SKIP_BOUNDARY_STRATA)
  distance <- if (has_distance_column) INPUT[[DISTANCE_COLUMN]] else rep(NA_real_, nrow(INPUT))
  cell_type <- if (!is.null(CELL_TYPE_COLUMN)) as.character(INPUT[[CELL_TYPE_COLUMN]]) else rep(NA_character_, nrow(INPUT))
  groups <- if (is.null(CELL_TYPES_OF_INTEREST)) {
    if (is.null(CELL_TYPE_COLUMN)) NULL else .autoDetectCellTypeGroups(cell_type, CELL_TYPE_COLUMN)
  } else .normalizeCellTypeGroups(CELL_TYPES_OF_INTEREST)

  boundary_score_column <- .resolveOptionalColumn(INPUT, BOUNDARY_SCORE_COLUMN,
                                                  "BOUNDARY_SCORE_COLUMN")
  resolve_numeric <- function(column, param_name) {
    if (is.null(column)) return(NULL)
    values <- INPUT[[column]]
    if (!is.numeric(values)) {
      stop(param_name, " column '", column,
           "' must be numeric when present in INPUT.")
    }
    values
  }
  boundary_score <- resolve_numeric(boundary_score_column, "BOUNDARY_SCORE_COLUMN")

  parameters <- attr(INPUT, "SynoraParameters")
  direction <- .validateSignedDistance(
    compartment, distance, has_distance_column, parameters,
    DISTANCE_COLUMN, DISTANCE_SIGN_TOLERANCE
  )
  direction_is_default <- direction$verified
  if (has_distance_column && !direction_is_default &&
      !is.na(direction$n_contradictions) && direction$n_contradictions > 0) {
    warning(
      "[Synora] Observed signed distances contradict the default direction ",
      "(boundary nonzero: ", direction$n_boundary_nonzero,
      ", Nest negative: ", direction$n_nest_negative,
      ", Outside positive: ", direction$n_outside_positive,
      "); deep-nest and distance-status features are unavailable.",
      call. = FALSE
    )
  } else if (has_distance_column && !direction_is_default) {
    warning("Deep-nest metrics require the default GetDist2Boundary() direction; ",
            "deep-nest weights will be NA.", call. = FALSE)
  }

  sample_id <- if (is.null(SAMPLE_ID)) NA_character_ else as.character(SAMPLE_ID)
  safe_ratio <- .safeRatio
  wilson_ci <- .wilsonCI
  safe_mean <- function(x) if (any(is.finite(x))) mean(x[is.finite(x)]) else NA_real_
  masks <- .buildCompartmentMasks(compartment, boundary_annotation, cell_type,
                                  groups)
  compartment_masks <- masks$compartment_masks
  group_masks <- masks$group_masks
  stratified_boundary <- boundary_annotation %in% c("Boundary_Inner", "Boundary_Outer")
  if (any(stratified_boundary) && (sum(stratified_boundary) != sum(compartment == "Boundary", na.rm = TRUE) ||
      any(!compartment[stratified_boundary] %in% "Boundary")))
    warning("BOUNDARY_ANNO_COLUMN does not match ANNO_COLUMN boundary rows; ",
            "inner/outer summaries may not describe the same boundary run.", call. = FALSE)

  n_cells <- nrow(INPUT)
  n_boundary <- sum(compartment_masks$Boundary, na.rm = TRUE)
  n_nest <- sum(compartment_masks$Nest, na.rm = TRUE)
  finite_distance <- is.finite(distance)
  width_resolution <- .resolveDistanceBinWidth(INPUT, DISTANCE_BIN_WIDTH)
  bin_width <- width_resolution$width
  bin_width_source <- width_resolution$source
  bin_resolution <- .resolveDistanceBinBreaks(
    distance, DISTANCE_BIN_BREAKS, bin_width, RESOLVED_BIN_BREAKS
  )
  bin_table <- .binDistanceFractions(distance, bin_resolution$breaks)
  bin_rows <- bin_table$bins
  bin_index <- bin_table$bin_index
  resolved_breaks <- bin_table$breaks
  bin_policy <- bin_resolution$policy
  finite_idx <- which(finite_distance)
  spatial_opportunity <- .buildSpatialOpportunity(
    sample_id, n_cells, distance, compartment, direction, extended
  )
  has_deep_nest <- if (!direction$verified) {
    NA
  } else {
    !is.na(spatial_opportunity$N_Positive_Nest_Distance) &&
      spatial_opportunity$N_Positive_Nest_Distance > 0
  }
  n_outside <- sum(compartment_masks$Outside, na.rm = TRUE)
  n_noise <- sum(compartment_masks$Noise, na.rm = TRUE)
  n_missing_annotation <- sum(compartment_masks$MissingAnnotation, na.rm = TRUE)
  nest_ci <- wilson_ci(n_nest, n_cells)
  boundary_ci <- wilson_ci(n_boundary, n_cells)
  outside_ci <- wilson_ci(n_outside, n_cells)
  noise_ci <- wilson_ci(n_noise, n_cells)
  missing_annotation_ci <- wilson_ci(n_missing_annotation, n_cells)
  overview <- tibble::tibble(
    SampleID = sample_id,
    N_Cells = n_cells,
    Nest_Fraction = safe_ratio(n_nest, n_cells),
    Boundary_Fraction = safe_ratio(n_boundary, n_cells),
    Outside_Fraction = safe_ratio(n_outside, n_cells),
    Noise_Fraction = safe_ratio(n_noise, n_cells),
    MissingAnnotation_Fraction = safe_ratio(n_missing_annotation, n_cells),
    Nest_Fraction_CI_Low = nest_ci[1],
    Nest_Fraction_CI_High = nest_ci[2],
    Boundary_Fraction_CI_Low = boundary_ci[1],
    Boundary_Fraction_CI_High = boundary_ci[2],
    Outside_Fraction_CI_Low = outside_ci[1],
    Outside_Fraction_CI_High = outside_ci[2],
    Noise_Fraction_CI_Low = noise_ci[1],
    Noise_Fraction_CI_High = noise_ci[2],
    MissingAnnotation_Fraction_CI_Low = missing_annotation_ci[1],
    MissingAnnotation_Fraction_CI_High = missing_annotation_ci[2],
    Boundary_to_Nest_Ratio = if (extended) safe_ratio(n_boundary, n_nest),
    Distance_Median = if (any(finite_distance)) stats::median(distance[finite_distance]) else NA_real_,
    Distance_AbsP95 = if (any(finite_distance)) stats::quantile(abs(distance[finite_distance]), .95, names = FALSE) else NA_real_,
    Has_Deep_Nest = has_deep_nest
  )

  global_fractions <- vapply(group_masks, function(in_group) {
    safe_ratio(sum(in_group, na.rm = TRUE), n_cells)
  }, numeric(1))
  input_label_usable <- extended && !all(is.na(input_label)) &&
    !.labelMirrorsAnyGroup(input_label, group_masks)
  compartment_rows <- purrr::imap_dfr(compartment_masks, function(mask, compartment_name) {
    compartment_n <- sum(mask, na.rm = TRUE)
    purrr::imap_dfr(group_masks, function(in_group, group_name) {
      is_all <- identical(group_name, "All")
      denominator <- if (is_all) n_cells else compartment_n
      n_group <- sum(mask & in_group, na.rm = TRUE)
      fraction <- safe_ratio(n_group, denominator)
      fraction_ci <- wilson_ci(n_group, denominator)
      row <- tibble::tibble(
        SampleID = sample_id, Compartment = compartment_name, Group = group_name,
        N_Cells = n_group,
        Denominator = if (is_all) "N_Cells_Total" else "N_Cells_Compartment",
        N_Denominator = denominator,
        Fraction = fraction,
        Fraction_CI_Low = fraction_ci[1],
        Fraction_CI_High = fraction_ci[2],
        Enrichment = if (is_all) NA_real_ else safe_ratio(fraction, global_fractions[[group_name]])
      )
      # Global_Fraction is deliberately not reported here: it is P(Group) and
      # therefore identical for every compartment; $CellTypeAbundance carries
      # that quantity once. Input_Label_Mean is only emitted when the label
      # carries information beyond the cell-type groups.
      if (input_label_usable) {
        row$Input_Label_Mean <- safe_mean(input_label[mask & in_group])
      }
      row
    })
  })

  # Pure cell-type abundance control group: counts and fractions over the
  # whole sample, deliberately free of any compartment, distance, or
  # neighbourhood structure. Spatial_Scope records the design explicitly so
  # downstream consumers can treat this group as a spatially agnostic
  # baseline when benchmarking spatial features. Fraction uses the whole
  # sample as denominator and therefore equals the whole-sample
  # Global_Fraction reported in $Compartments.
  named_group_masks <- group_masks[setdiff(names(group_masks), "All")]
  cell_type_abundance_rows <- if (length(named_group_masks) == 0) {
    NULL
  } else {
    purrr::imap_dfr(named_group_masks, function(in_group, group_name) {
      n_group <- sum(in_group, na.rm = TRUE)
      fraction <- safe_ratio(n_group, n_cells)
      fraction_ci <- wilson_ci(n_group, n_cells)
      tibble::tibble(
        SampleID = sample_id,
        Group = group_name,
        N_Cells = n_group,
        Denominator = "N_Cells_Total",
        N_Denominator = n_cells,
        Fraction = fraction,
        Fraction_CI_Low = fraction_ci[1],
        Fraction_CI_High = fraction_ci[2],
        Spatial_Scope = "SpatiallyAgnostic"
      )
    })
  }

  deep_rows <- .buildDeepNest(
    sample_id, group_masks, distance, compartment, direction,
    spatial_opportunity, extended
  )
  cell_type_localization_rows <- .buildCellTypeLocalization(
    group_masks, compartment_masks, sample_id, masks$is_mutually_exclusive
  )
  gradient_masks <- named_group_masks
  if (!is.null(GRADIENT_GROUPS)) {
    gradient_masks <- named_group_masks[names(named_group_masks) %in% GRADIENT_GROUPS]
  }
  infiltration_gradient_rows <- if (SKIP_INFILTRATION_GRADIENT) {
    NULL
  } else {
    .buildInfiltrationGradient(
      sample_id, gradient_masks, distance, compartment, direction,
      spatial_opportunity, GRADIENT_DISTANCE_UNIT, extended
    )
  }
  distance_rows <- purrr::imap_dfr(group_masks, function(in_group, group_name) {
    group_distance <- distance[in_group & finite_distance]
    mean_distance <- if (extended && length(group_distance) > 0) mean(group_distance) else NA_real_
    tibble::tibble(
      SampleID = sample_id,
      Group = group_name,
      N_Cells = length(group_distance),
      Distance_Median = if (length(group_distance) > 0) stats::median(group_distance) else NA_real_,
      Distance_IQR = if (length(group_distance) > 1) stats::IQR(group_distance) else NA_real_,
      Distance_Mean = if (extended) mean_distance,
      Distance_MeanAbs = if (!extended) NULL else if (length(group_distance) > 0) {
        mean(abs(group_distance))
      } else {
        NA_real_
      },
      Distance_CV = if (!extended) NULL else if (length(group_distance) > 1 && is.finite(mean_distance) && mean_distance != 0) {
        stats::sd(group_distance) / mean_distance
      } else {
        NA_real_
      },
      Nestward_Fraction = if (extended) {
        if (length(group_distance) > 0) mean(group_distance > 0) else NA_real_
      }
    )
  })
  distance_x <- distance[finite_distance]
  distance_entropy <- if (!extended) NULL else if (nrow(bin_rows) >= 2) {
    entropy_p <- bin_rows$Fraction / sum(bin_rows$Fraction)
    entropy_p <- entropy_p[entropy_p > 0]
    if (length(entropy_p) == 0) NA_real_ else -sum(entropy_p * log(entropy_p))
  } else {
    NA_real_
  }
  distance_shape <- tibble::tibble(
    SampleID = sample_id,
    Distance_Skewness = if (!SKIP_SKEWNESS) .safeSkewness(distance_x),
    Distance_Kurtosis = if (!SKIP_KURTOSIS) .safeExcessKurtosis(distance_x),
    Distance_MAD = if (!extended) NULL else if (length(distance_x) > 0) {
      stats::mad(distance_x, constant = MAD_CONSTANT, na.rm = TRUE)
    } else {
      NA_real_
    },
    Distance_P10 = if (length(distance_x) > 0) {
      stats::quantile(distance_x, 0.10, names = FALSE, na.rm = TRUE)
    } else {
      NA_real_
    },
    Distance_P90 = if (length(distance_x) > 0) {
      stats::quantile(distance_x, 0.90, names = FALSE, na.rm = TRUE)
    } else {
      NA_real_
    },
    Distance_Entropy = distance_entropy,
    Infiltration_Decay_Rate = if (extended) .fitDecayRate(distance),
    Resolved_Bin_Breaks = if (is.null(resolved_breaks)) {
      NA_character_
    } else {
      paste(format(resolved_breaks, trim = TRUE, scientific = FALSE),
            collapse = ";")
    },
    N_Finite_Distance = length(distance_x)
  )
  auxiliary_rows <- purrr::imap_dfr(compartment_masks, function(mask, compartment_name) {
    purrr::imap_dfr(group_masks, function(in_group, group_name) {
      slice <- which(mask & in_group)
      n_slice <- length(slice)
      local_mean <- function(x) {
        if (is.null(x)) NA_real_ else safe_mean(x[slice])
      }
      tibble::tibble(
        SampleID = sample_id, Compartment = compartment_name, Group = group_name,
        N_Cells = n_slice,
        BoundaryScore_Mean = local_mean(boundary_score),
        BoundaryScore_Skewness = if (SKIP_SKEWNESS) {
          NULL
        } else if (is.null(boundary_score)) {
          NA_real_
        } else {
          .safeSkewness(boundary_score[slice])
        }
      )
    })
  })
  compositional_association <- .buildCompositionalAssociation(masks, sample_id, extended)
  if (!is.null(infiltration_gradient_rows)) {
    g <- infiltration_gradient_rows
    infiltration_gradient_rows$N_Minority <- pmin(g$N_Group_Cells_Model,
                                                  g$N_Cells_Model - g$N_Group_Cells_Model)
  }
  score_columns <- list(
    BoundaryScore = boundary_score
  )
  score_columns <- score_columns[!vapply(score_columns, is.null, logical(1))]
  distance_correlation_rows <- if (SKIP_DISTANCE_CORRELATIONS) {
    NULL
  } else {
    .buildDistanceCorrelations(
      distance = distance, score_columns = score_columns,
      sample_id = sample_id
    )
  }
  diversity_result <- .buildDiversityRows(
    masks, sample_id, RAREFACTION_N, RENYI_ALPHAS, extended,
    RAREFIED = !SKIP_RAREFIED_RICHNESS
  )
  if (extended) {
    valid_divergences <- diversity_result$CompositionalDivergence$JSD[
      diversity_result$CompositionalDivergence$Is_Valid
    ]
    overview$Mean_Pairwise_JSD <- safe_mean(valid_divergences)
  }
  spatial_parameters <- list(
    Module = "GetSpatialMetrics", FeatureSet = FEATURE_SET,
    IncludeDistanceCorrelations = !SKIP_DISTANCE_CORRELATIONS,
    IncludeInfiltrationGradient = !SKIP_INFILTRATION_GRADIENT,
    AnnotationColumn = ANNO_COLUMN,
    BoundaryAnnotationColumn = BOUNDARY_ANNO_COLUMN, DistanceColumn = DISTANCE_COLUMN,
    DeepNestDirectionVerified = direction$verified,
    DeepNestDirectionSource = direction$source,
    DeepNestScaleReference = spatial_opportunity$Nest_Depth_Median,
    CellTypeColumn = CELL_TYPE_COLUMN, InputLabelColumn = INPUT_LABEL_COLUMN,
    CellTypeGroups = groups,
    RarefactionN = diversity_result$RarefactionN,
    RarefactionPolicy = RAREFACTION_POLICY, CohortID = COHORT_ID,
    IncludeSkewness = !SKIP_SKEWNESS,
    IncludeKurtosis = !SKIP_KURTOSIS,
    IncludeBoundaryStrata = !SKIP_BOUNDARY_STRATA,
    BoundaryScoreColumn = boundary_score_column,
    DistanceBinBreaksPolicy = bin_policy,
    ResolvedDistanceBinBreaks = resolved_breaks,
    DistanceBinWidth = bin_width,
    DistanceBinWidthSource = bin_width_source,
    DirectionSource = direction$source,
    DirectionValidation = direction$validation,
    DirectionTolerance = direction$tolerance,
    DirectionContradictionCounts = list(
      Boundary_Nonzero = direction$n_boundary_nonzero,
      Nest_Negative = direction$n_nest_negative,
      Outside_Positive = direction$n_outside_positive
    ),
    GradientDistanceUnit = GRADIENT_DISTANCE_UNIT,
    GradientGroups = names(gradient_masks),
    DeepNestScaleMeaning = paste0(
      "median positive Nest distance; weight = log1p(distance / scale)"
    ),
    DistanceBinExclusionCounts = list(
      N_Below_Breaks = bin_table$n_below,
      N_Above_Breaks = bin_table$n_above
    ),
    SpatialMetricsSchemaVersion = "2.0",
    RenyiAlphas = RENYI_ALPHAS,
    MadConstant = MAD_CONSTANT
  )
  .newSpatialMetricResult(
    overview, compartment_rows, cell_type_abundance_rows, deep_rows,
    distance_rows, diversity_result$Diversity,
    diversity_result$CompositionalDivergence, distance_shape,
    auxiliary_rows, compositional_association, distance_correlation_rows,
    spatial_opportunity, cell_type_localization_rows,
    infiltration_gradient_rows, spatial_parameters
  )
}
