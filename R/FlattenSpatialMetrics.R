# FlattenSpatialMetrics ----
# Per-process cache: forked workers intentionally keep independent warnings.
.flattenSpatialMetricsWarningCache <- new.env(parent = emptyenv())

# ---- Announcement de-duplication ----
# Chunked runs call FlattenSpatialMetrics() once per slide, so a drop pattern
# would otherwise be announced once per slide. Each process therefore announces
# a given pattern at most twice: the full feature list the first time it is
# seen (so every log carries the details, including worker logs that start
# mid-run), a one-line reminder the second time, and nothing after that. A
# different drop pattern starts over.
.flattenAnnouncementKey <- function(features) {
  # Feature names are dot-delimited, so a unit separator is unambiguous.
  paste(sort(features), collapse = "\u001f")
}

# ---- Metric formulas ----
# Human-readable definition of every emitted metric, so a flattened row can be
# traced back to the arithmetic behind it. Lookup order: exact table+metric,
# then metric name, then the registry estimand/denominator as a fallback.
.metricFormulaRegistry <- function() {
  c(
    # Overview
    "Overview.Mean_Pairwise_JSD" = "mean(JSD(p_compartment_a, p_compartment_b)) over valid compartment pairs",
    "Overview.Distance_AbsP95" = "quantile(|signed_distance|, 0.95)",
    "Overview.Boundary_to_Nest_Ratio" = "N_Boundary / N_Nest",
    # Compartments
    "Compartments.Fraction" = "N_Group_in_Compartment / N_Compartment",
    "Compartments.Enrichment" = "P(Group|Compartment) / P(Group)",
    "Compartments.Input_Label_Mean" = "mean(INPUT_LABEL_COLUMN) over the group's cells in that compartment",
    # CellTypeAbundance
    "CellTypeAbundance.Fraction" = "N_Group / N_Cells",
    # DeepNest
    "DeepNest.Nest_Entry_Fraction" = "N_Group_Nest / N_Group_Total",
    "DeepNest.Mean_Depth_Weight" = "sum(log1p(distance/scale)) / N_Group_Positive_Nest",
    "DeepNest.Overall_Penetration_Score" = "sum(log1p(distance/scale)) / N_Group_Total",
    "DeepNest.Depth_Weighted_Abundance" = "sum(log1p(distance/scale)) over positive Nest cells",
    "DeepNest.Depth_Weighted_Composition_Fraction" = "sum(weights in group) / sum(weights over all positive-depth Nest cells)",
    "DeepNest.Nest_Depth_Median" = "median(positive signed distance of the group's Nest cells)",
    "DeepNest.Nest_Depth_P90" = "quantile(positive signed distance of the group's Nest cells, 0.90)",
    # DistanceByGroup
    "DistanceByGroup.Distance_Median" = "median(signed_distance) of finite distances in the group",
    "DistanceByGroup.Distance_IQR" = "IQR(signed_distance)",
    "DistanceByGroup.Distance_Mean" = "mean(signed_distance)",
    "DistanceByGroup.Distance_MeanAbs" = "mean(|signed_distance|)",
    "DistanceByGroup.Distance_CV" = "sd(signed_distance) / mean(signed_distance)",
    "DistanceByGroup.Nestward_Fraction" = "mean(signed_distance > 0)",
    # Diversity
    "Diversity.Shannon" = "-sum(p_k * log(p_k)) including any Unclassified category",
    "Diversity.Shannon_Normalized" = "Shannon / log(k)",
    "Diversity.Simpson" = "1 - sum(p_k^2)",
    "Diversity.Richness" = "k = number of occupied categories including any Unclassified category",
    "Diversity.Chao1_Richness" = "S + f1^2/(2*f2), bias-corrected form S + f1*(f1-1)/2 when f2 = 0",
    "Diversity.Rarefied_Richness" = "E[#groups] at n = Rarefaction_N from the hypergeometric rarefaction formula",
    "Diversity.Hill_Shannon" = "exp(Shannon)",
    "Diversity.Hill_Simpson" = "1 / (1 - Simpson)",
    "Diversity.Berger_Parker_Dominance" = "max(p_k)",
    "Diversity.Simpson_Evenness" = "(1 / sum(p_k^2)) / k",
    "Diversity.Fisher_Alpha" = "positive alpha solving k = alpha * log(1 + N_Cells / alpha)",
    "Diversity.Divergence_to_Global" = "JSD(p_compartment, p_whole_sample)",
    # CompositionalDivergence / association
    "CompositionalDivergence.JSD" = "0.5 * KL(p, m) + 0.5 * KL(q, m) with m = (p + q) / 2",
    "CompositionalAssociation.Chi_Square_Statistic" = "chi-square statistic of the compartment x group contingency table",
    "CompositionalAssociation.Chi_Square_PValue" = "p-value of that chi-square statistic",
    "CompositionalAssociation.Cramers_V" = "sqrt(chi2 / (n * min(rows-1, cols-1)))",
    # DistanceShape
    "DistanceShape.Distance_Skewness" = "skewness(signed_distance)",
    "DistanceShape.Distance_Kurtosis" = "excess kurtosis(signed_distance) = kurtosis - 3",
    "DistanceShape.Distance_MAD" = "mad(signed_distance, constant = MAD_CONSTANT)",
    "DistanceShape.Distance_P10" = "quantile(signed_distance, 0.10)",
    "DistanceShape.Distance_P90" = "quantile(signed_distance, 0.90)",
    "DistanceShape.Distance_Entropy" = "-sum(f_bin * log(f_bin)) over distance bins, f renormalized within the resolved breaks",
    "DistanceShape.Infiltration_Decay_Rate" = "lambda per distance unit fitting bin counts = N0 * exp(-lambda * bin midpoint) on positive distances",
    # AuxiliaryScores
    "AuxiliaryScores.BoundaryScore_Mean" = "mean(BOUNDARY_SCORE_COLUMN) over the group's cells in the compartment",
    "AuxiliaryScores.BoundaryScore_Skewness" = "skewness(BOUNDARY_SCORE_COLUMN)",
    # DistanceCorrelations
    "DistanceCorrelations.Spearman_Rho" = "Spearman correlation(BOUNDARY_SCORE_COLUMN, signed_distance)",
    "DistanceCorrelations.Spearman_PValue" = "two-sided asymptotic p-value of that Spearman correlation",
    # SpatialOpportunity
    "SpatialOpportunity.Nest_Depth_Median" = "median(positive signed distance)",
    "SpatialOpportunity.Nest_Depth_P90" = "quantile(positive signed distance, 0.90)",
    "SpatialOpportunity.Nest_Depth_Max" = "max(positive signed distance)",
    "SpatialOpportunity.Outside_Distance_P90" = "quantile(abs(distance) for Outside cells, 0.90)",
    "SpatialOpportunity.Outside_Distance_Max" = "max(abs(distance) for Outside cells)",
    # CellTypeLocalization
    "CellTypeLocalization.Allocation_Fraction" = "N_Group_in_Compartment / N_Group_Total",
    # InfiltrationGradient
    "InfiltrationGradient.Gradient_Slope" = "logistic slope of is_group ~ positive_nest_distance / GRADIENT_DISTANCE_UNIT",
    "InfiltrationGradient.Gradient_Odds_Ratio" = "exp(logistic slope of group membership per GRADIENT_DISTANCE_UNIT at positive Nest depth)",
    "InfiltrationGradient.Gradient_SE" = "standard error of the logistic slope",
    "InfiltrationGradient.Gradient_PValue" = "Wald p-value of the logistic slope"
  )
}

.metricFormula <- function(prefix, metric) {
  registry <- .metricFormulaRegistry()
  prefix <- rep_len(as.character(prefix), length(metric))
  metric <- as.character(metric)
  exact <- paste(prefix, metric, sep = ".")
  out <- unname(registry[exact])
  missing_exact <- is.na(out)
  if (any(missing_exact)) {
    by_metric <- unname(registry[metric[missing_exact]])
    out[missing_exact] <- by_metric
  }
  # Rényi entropies are generated for arbitrary RENYI_ALPHAS values, so they
  # cannot live in the static registry: parse the alpha from the metric name
  # and render the general formula, simplified where alpha makes it collapse.
  still_missing <- which(is.na(out))
  if (length(still_missing) > 0) {
    renyi <- grepl("^Renyi_Entropy_", metric[still_missing])
    if (any(renyi)) {
      idx <- still_missing[renyi]
      out[idx] <- .renyiFormula(sub("^Renyi_Entropy_", "", metric[idx]))
    }
  }
  if (any(is.na(out))) {
    fallback_idx <- which(is.na(out))
    out[fallback_idx] <- vapply(fallback_idx, function(i) {
      meta <- .featureMetadataLookup(prefix[[i]], metric[[i]])
      if (identical(meta$Estimand, "UnregisteredFeature")) {
        "see SynoraFeatureDictionary"
      } else {
        paste0(meta$Estimand, " (denominator: ", meta$DenominatorMeaning, ")")
      }
    }, character(1))
  }
  out
}

# ---- Renyi_Entropy_<alpha> formulas ---------------------------------------
# Matches .renyiEntropy() in GetSpatialMetrics.R. RENYI_ALPHAS is user
# configurable, so the alpha is parsed back out of the feature name rather than
# looked up in the static registry: GetSpatialMetrics() encodes it with "."
# swapped for "_" (e.g. Renyi_Entropy_0_5, Renyi_Entropy_Inf). alpha = 1 is
# Shannon by definition and is never emitted. Where alpha makes the general
# form collapse, the simplified expression is used.
.renyiFormula <- function(alpha_token) {
  alpha_token <- as.character(alpha_token)
  decoded <- gsub("_", ".", alpha_token, fixed = TRUE)
  numeric_alpha <- suppressWarnings(as.numeric(decoded))
  general <- function(label) {
    paste0("1/(1-alpha) * log(sum(p_k^alpha)) over occupied categories, alpha = ",
           label)
  }
  vapply(seq_along(alpha_token), function(i) {
    a <- numeric_alpha[[i]]
    if (is.na(a)) return(general(decoded[[i]]))
    if (a == 0) {
      return("log(k) with k occupied categories")
    }
    if (a == 1) {
      return("-sum(p_k * log(p_k)) over occupied categories (Shannon entropy)")
    }
    if (a == 2) {
      return("-log(sum(p_k^2)) over occupied categories")
    }
    if (is.infinite(a)) {
      if (a > 0) return("-log(max(p_k)) over occupied categories")
      return(general("-Inf"))
    }
    general(format(a, trim = TRUE, scientific = FALSE))
  }, character(1))
}

# ---- Biological domains ----------------------------------------------------
# The user-facing coarse grouping. It is derived, never stored per feature: a
# single rule keyed on the internal table (FeatureGroup) keeps concepts that
# answer the same biological question together even when different tables
# compute them. Anything unmatched is NA on purpose, so a newly added table
# fails loudly in FlattenSpatialMetrics() instead of silently losing a domain.
#
#   BaselineComposition     how abundant is each cell type in the slide, with
#                           no spatial conditioning (P(Group))
#   RegionalPreference      how cell types distribute across regions, and
#                           whether that association is significant
#                           (P(Group|Compartment), P(Compartment|Group), chi2)
#   CompositionalDiversity  how mixed the composition is, and how far a region
#                           diverges from the whole sample
#   NestInfiltration        how deeply each cell type penetrates the nest, and
#                           with what depth trend
#   BoundaryDistanceProfile the shape of the signed-distance distribution
#   AuxiliaryBoundaryScore  boundary-score levels and their distance coupling
#   SampleArchitecture      slide-level structure: compartment sizes,
#                           nest/boundary ratio, distance spread
.biologicalDomainFor <- function(feature_group, feature) {
  feature_group <- as.character(feature_group)
  feature <- as.character(feature)
  dplyr::case_when(
    feature_group %in% "CellTypeAbundance" ~ "BaselineComposition",
    feature_group %in% c("Compartments", "CellTypeLocalization",
                         "CompositionalAssociation") ~ "RegionalPreference",
    feature_group %in% c("Diversity", "CompositionalDivergence") |
      feature %in% "Overview.Mean_Pairwise_JSD" ~ "CompositionalDiversity",
    feature_group %in% c("DeepNest", "InfiltrationGradient") ~ "NestInfiltration",
    feature_group %in% c("DistanceByGroup", "DistanceShape") ~
      "BoundaryDistanceProfile",
    feature_group %in% c("AuxiliaryScores", "DistanceCorrelations") ~
      "AuxiliaryBoundaryScore",
    feature_group %in% "SpatialOpportunity" |
      feature %in% c("Overview.Boundary_to_Nest_Ratio",
                     "Overview.Distance_AbsP95") ~ "SampleArchitecture",
    TRUE ~ NA_character_
  )
}

.announceDroppedFeatures <- function(dropped) {
  n_dropped <- length(dropped)
  if (n_dropped == 0) return(invisible(NULL))

  key <- .flattenAnnouncementKey(dropped)
  cache_key <- paste0("dropped:", key)
  cache <- .flattenSpatialMetricsWarningCache
  announced <- cache[[cache_key]]

  if (identical(announced, "notified")) {
    return(invisible(NULL))
  }
  if (identical(announced, "announced")) {
    cache[[cache_key]] <- "notified"
    message("[Synora] Dropped ", n_dropped,
            " biologically redundant feature(s); identical to the set ",
            "listed above. Further repeats are suppressed.")
    return(invisible(NULL))
  }

  cache[[cache_key]] <- "announced"
  message("[Synora] Dropped ", n_dropped,
          " biologically redundant feature(s): ",
          paste(dropped, collapse = ", "), ".")
  invisible(NULL)
}

# Unconditional structural duplicates: the $Overview whole-sample compartment
# fractions (Nest_Fraction, Boundary_Fraction, Outside_Fraction) and
# Distance_Median always duplicate the "All"-group rows of $Compartments and
# $DistanceByGroup, so they are excluded from the flattened output under every
# setting. REMOVE_STRUCTURAL_DUPLICATES additionally collapses the
# per-compartment copies of each named group's Global_Fraction, keeping one
# copy per group. Coincidental numeric equalities between unrelated features
# are never treated as duplicates.

# ---- Technical / QC field predicates --------------------------------------
# A field is QC metadata when it is a count, a denominator, a status, an
# availability flag, a validation record, a scale reference, a bin edge or
# bin number, an uncertainty measure (SE), or an under/overflow count. These
# fields never enter modelling Value; they are exposed in Detail when
# INCLUDE_QC = TRUE. Depth_Weighted_Abundance is a raw count-dependent weight
# sum (the numerator that Depth_Weighted_Composition_Fraction normalises), so
# it belongs here rather than in the modelling matrix.
.isQcField <- function(name) {
  if (grepl("^N_", name)) return(TRUE)
  if (grepl("_Status$|_Flag$|_SE$|_PValue$", name)) return(TRUE)
  if (grepl("^(Has_|Is_|Direction_|Groups_)", name)) return(TRUE)
  if (name %in% c(
    "N_Denominator", "Bin_Number", "Bin_Low", "Bin_High",
    "Direction", "Scale_Reference", "Distance_Range", "Spatial_Scope",
    "Rarefaction_N", "Classified_Fraction", "Noise_Fraction",
    "MissingAnnotation_Fraction", "N_Bin_Total", "N_Underflow", "N_Overflow",
    "Fraction_Underflow", "Fraction_Overflow", "Resolved_Bin_Breaks",
    "Depth_Weighted_Abundance"
  )) {
    return(TRUE)
  }
  FALSE
}

# Conservative self-audit: if a numeric column that looks like a count,
# status, availability flag, scale, or technical setting would enter Value,
# warn once per (table, metric). The registry below explicitly owns the
# known count-dependent fields (e.g. Richness, Chao1, Weight), so those do
# not trigger the audit.
.qcAuditWarn <- function(prefix, value_columns) {
  suspicious <- grep(
    "^N_|_Status$|_Flag$|_PValue$|_SE$|^(Has_|Is_|Direction_)|Scale_Reference$|Distance_Range$",
    value_columns, value = TRUE
  )
  if (length(suspicious) == 0) return(invisible(NULL))
  warning_key <- paste(prefix, paste(sort(suspicious), collapse = ","), sep = "|")
  if (!exists(warning_key, envir = .flattenSpatialMetricsWarningCache,
              inherits = FALSE)) {
    assign(warning_key, TRUE, envir = .flattenSpatialMetricsWarningCache)
    warning(
      "[Synora] Potential count/status/technical fields entering Value for ",
      prefix, ": ", paste(suspicious, collapse = ", "),
      ". Register them in .isQcField() or the feature metadata registry.",
      call. = FALSE
    )
  }
  invisible(NULL)
}


# ---- Central feature metadata registry ------------------------------------
# One row per (SourceTable, Metric). The registry is the auditable source of
# truth for biological domain, spatial tier, provenance, estimand, count
# dependence, and recommended transforms. Group-scoped features (named groups) are
# adjusted at flatten time: UsesCellTypeAnnotation becomes TRUE and
# CellTypeAnnotation is added to InformationSources.
#
# Backward-compatibility scaffolding, kept deliberately. FlattenSpatialMetrics()
# is routinely applied to SynoraSpatialMetrics objects computed earlier and
# reloaded from disk (the chunked workflow writes one file per slide and
# flattens them in a later pass), so it must keep handling objects produced
# before schema 2.0. The entries below exist solely for those older objects;
# current GetSpatialMetrics() output never produces these columns:
#
#   * $Compartments$Global_Fraction -- pre-2.0 per-compartment copies of
#     P(Group), removed at the source because they duplicated
#     $CellTypeAbundance$Fraction. REMOVE_STRUCTURAL_DUPLICATES still
#     collapses the per-compartment copies of each named group down to one,
#     and the All-group Global_Fraction/Enrichment rows are still suppressed
#     as structurally undefined.
#   * $DeepNest$Weight, $DeepNest$Weight_Fraction,
#     $DeepNest$Positive_Nest_Fraction and $DeepNest$Nest_Entry_Fraction --
#     aliases of Depth_Weighted_Abundance,
#     Depth_Weighted_Composition_Fraction and
#     $CellTypeLocalization$Nest.<Group>.Allocation_Fraction.
#
# These paths are exercised on purpose by dev/run_dummydata_checks.R, which
# flattens synthetic pre-2.0 fixtures, so they are tested behaviour rather
# than dead code.
.featureMetadataRegistry <- function() {
  registry <- tibble::tribble(
    ~SourceTable, ~Metric, ~LegacyDomain, ~TierCode, ~UsesCellType,
    ~Sources, ~Estimand, ~DenominatorMeaning, ~IsCountDependent,
    ~IsNMFEligible, ~NMFExclusionReason, ~RecommendedTransform,

    "Overview", "Nest_Fraction", "SampleLandscape", 1L, FALSE,
    "SynoraCompartment", "CompartmentFraction", "N_Cells_Total", FALSE,
    TRUE, NA_character_, "identity",
    "Overview", "Boundary_Fraction", "SampleLandscape", 1L, FALSE,
    "SynoraCompartment", "CompartmentFraction", "N_Cells_Total", FALSE,
    TRUE, NA_character_, "identity",
    "Overview", "Outside_Fraction", "SampleLandscape", 1L, FALSE,
    "SynoraCompartment", "CompartmentFraction", "N_Cells_Total", FALSE,
    TRUE, NA_character_, "identity",
    "Overview", "Boundary_to_Nest_Ratio", "SampleLandscape", 1L, FALSE,
    "SynoraCompartment", "CompartmentRatio", "N_Nest", FALSE,
    TRUE, NA_character_, "log1p_scale95",
    "Overview", "Distance_Median", "SampleLandscape", 2L, FALSE,
    "SynoraDistanceToBoundary", "SignedDistanceSummary", "N_Finite_Distance",
    FALSE, TRUE, NA_character_, "split_positive_negative",
    "Overview", "Distance_AbsP95", "SampleLandscape", 2L, FALSE,
    "SynoraDistanceToBoundary", "SignedDistanceSummary", "N_Finite_Distance",
    FALSE, TRUE, NA_character_, "log1p_scale95",
    "Overview", "Mean_Pairwise_JSD", "CellTypeDiversity", 1L, TRUE,
    "SynoraCompartment+CellTypeAnnotation", "CompositionalDivergence(JSD)",
    "N_Classified", FALSE, TRUE, NA_character_, "identity",

    "Compartments", "Fraction", "RegionalPreference", 1L, FALSE,
    "SynoraCompartment", "P(Group|Compartment)", "N_Cells_Compartment",
    FALSE, TRUE, NA_character_, "identity",
    "Compartments", "Global_Fraction", "CellTypeAbundance", 0L, TRUE,
    "CellTypeAnnotation", "P(Group)", "N_Cells_Total", FALSE,
    TRUE, NA_character_, "identity",
    "Compartments", "Enrichment", "RegionalPreference", 1L, TRUE,
    "SynoraCompartment+CellTypeAnnotation",
    "RelativeEnrichment(Group,Compartment)",
    "P(Group|Compartment)/P(Group)", FALSE, TRUE, NA_character_,
    "log1p_scale95",
    "Compartments", "Input_Label_Mean", "SampleLandscape", 1L, FALSE,
    "UserInputLabel", "ConditionalMeanLabel", "N_Cells_Compartment",
    FALSE, TRUE, NA_character_, "identity",

    "CellTypeAbundance", "Fraction", "CellTypeAbundance", 0L, TRUE,
    "CellTypeAnnotation", "P(Group)", "N_Cells_Total", FALSE,
    TRUE, NA_character_, "identity",

    "DeepNest", "Nest_Entry_Fraction", "NestPenetration", 2L, FALSE,
    "SynoraCompartment+SynoraDistanceToBoundary", "NestEntryFraction",
    "N_Group_Total", FALSE, TRUE, NA_character_, "identity",
    "DeepNest", "Positive_Nest_Fraction", "NestPenetration", 2L, FALSE,
    "SynoraCompartment+SynoraDistanceToBoundary", "PositiveNestFraction",
    "N_Group_Total", FALSE, TRUE, NA_character_, "identity",
    "DeepNest", "Mean_Depth_Weight", "NestPenetration", 2L, FALSE,
    "SynoraCompartment+SynoraDistanceToBoundary", "ConditionalNestDepth",
    "N_Group_Positive_Nest", FALSE, TRUE, NA_character_, "log1p_scale95",
    "DeepNest", "Overall_Penetration_Score", "NestPenetration", 2L, FALSE,
    "SynoraCompartment+SynoraDistanceToBoundary", "OverallNestPenetration",
    "N_Group_Total", FALSE, TRUE, NA_character_, "log1p_scale95",
    "DeepNest", "Depth_Weighted_Abundance", "NestPenetration", 2L, FALSE,
    "SynoraCompartment+SynoraDistanceToBoundary", "DepthWeightedAbundance",
    "N_Group_Positive_Nest (weight sum)", TRUE, FALSE,
    "count_dependent_sum", NA_character_,
    "DeepNest", "Weight", "NestPenetration", 2L, FALSE,
    "SynoraCompartment+SynoraDistanceToBoundary", "DepthWeightedAbundance",
    "N_Group_Positive_Nest (weight sum)", TRUE, FALSE,
    "count_dependent_sum", NA_character_,
    "DeepNest", "Depth_Weighted_Composition_Fraction", "NestPenetration",
    2L, FALSE, "SynoraCompartment+SynoraDistanceToBoundary",
    "DepthWeightedComposition", "all-cell weight sum", FALSE, TRUE,
    NA_character_, "identity",
    "DeepNest", "Weight_Fraction", "NestPenetration", 2L, FALSE,
    "SynoraCompartment+SynoraDistanceToBoundary", "DepthWeightedComposition",
    "all-cell weight sum", FALSE, TRUE, NA_character_, "identity",
    "DeepNest", "Nest_Depth_Median", "NestPenetration", 2L, FALSE,
    "SynoraCompartment+SynoraDistanceToBoundary", "ConditionalNestDepth",
    "N_Group_Positive_Nest", FALSE, TRUE, NA_character_, "log1p_scale95",
    "DeepNest", "Nest_Depth_P90", "NestPenetration", 2L, FALSE,
    "SynoraCompartment+SynoraDistanceToBoundary", "ConditionalNestDepth",
    "N_Group_Positive_Nest", FALSE, TRUE, NA_character_, "log1p_scale95",

    "DistanceByGroup", "Distance_Median", "DistanceProfile", 2L, FALSE,
    "SynoraDistanceToBoundary", "SignedDistanceSummary",
    "N_Group_Finite_Distance", FALSE, TRUE, NA_character_,
    "split_positive_negative",
    "DistanceByGroup", "Distance_IQR", "DistanceProfile", 2L, FALSE,
    "SynoraDistanceToBoundary", "SignedDistanceSummary",
    "N_Group_Finite_Distance", FALSE, TRUE, NA_character_, "log1p_scale95",
    "DistanceByGroup", "Distance_Mean", "DistanceProfile", 2L, FALSE,
    "SynoraDistanceToBoundary", "SignedDistanceSummary",
    "N_Group_Finite_Distance", FALSE, TRUE, NA_character_,
    "split_positive_negative",
    "DistanceByGroup", "Distance_MeanAbs", "DistanceProfile", 2L, FALSE,
    "SynoraDistanceToBoundary", "SignedDistanceSummary",
    "N_Group_Finite_Distance", FALSE, TRUE, NA_character_, "log1p_scale95",
    "DistanceByGroup", "Distance_CV", "DistanceProfile", 2L, FALSE,
    "SynoraDistanceToBoundary", "SignedDistanceSummary",
    "N_Group_Finite_Distance", FALSE, TRUE, NA_character_, "log1p_scale95",
    "DistanceByGroup", "Nestward_Fraction", "DistanceProfile", 2L, FALSE,
    "SynoraDistanceToBoundary", "NestwardFraction", "N_Group_Finite_Distance",
    FALSE, TRUE, NA_character_, "identity",

    "Diversity", "Shannon", "CellTypeDiversity", 1L, TRUE,
    "SynoraCompartment+CellTypeAnnotation", "DiversityIndex", "N_Classified",
    FALSE, TRUE, NA_character_, "log1p_scale95",
    "Diversity", "Shannon_Normalized", "CellTypeDiversity", 1L, TRUE,
    "SynoraCompartment+CellTypeAnnotation", "DiversityIndex", "N_Classified",
    FALSE, TRUE, NA_character_, "identity",
    "Diversity", "Simpson", "CellTypeDiversity", 1L, TRUE,
    "SynoraCompartment+CellTypeAnnotation", "DiversityIndex", "N_Classified",
    FALSE, TRUE, NA_character_, "identity",
    "Diversity", "Richness", "CellTypeDiversity", 1L, TRUE,
    "SynoraCompartment+CellTypeAnnotation", "DiversityIndex", "N_Classified",
    TRUE, FALSE, "count", NA_character_,
    "Diversity", "Fisher_Alpha", "CellTypeDiversity", 1L, TRUE,
    "SynoraCompartment+CellTypeAnnotation", "DiversityIndex", "N_Classified",
    FALSE, TRUE, NA_character_, "log1p_scale95",
    "Diversity", "Rarefied_Richness", "CellTypeDiversity", 1L, TRUE,
    "SynoraCompartment+CellTypeAnnotation", "DiversityIndex",
    "Rarefaction_N", TRUE, FALSE, "count", NA_character_,
    "Diversity", "Hill_Shannon", "CellTypeDiversity", 1L, TRUE,
    "SynoraCompartment+CellTypeAnnotation", "DiversityIndex", "N_Classified",
    FALSE, TRUE, NA_character_, "log1p_scale95",
    "Diversity", "Hill_Simpson", "CellTypeDiversity", 1L, TRUE,
    "SynoraCompartment+CellTypeAnnotation", "DiversityIndex", "N_Classified",
    FALSE, TRUE, NA_character_, "log1p_scale95",
    "Diversity", "Berger_Parker_Dominance", "CellTypeDiversity", 1L, TRUE,
    "SynoraCompartment+CellTypeAnnotation", "DiversityIndex", "N_Classified",
    FALSE, TRUE, NA_character_, "identity",
    "Diversity", "Simpson_Evenness", "CellTypeDiversity", 1L, TRUE,
    "SynoraCompartment+CellTypeAnnotation", "DiversityIndex", "N_Classified",
    FALSE, TRUE, NA_character_, "identity",
    "Diversity", "Chao1_Richness", "CellTypeDiversity", 1L, TRUE,
    "SynoraCompartment+CellTypeAnnotation", "DiversityIndex", "N_Classified",
    TRUE, FALSE, "count", NA_character_,
    "Diversity", "Divergence_to_Global", "CellTypeDiversity", 1L, TRUE,
    "SynoraCompartment+CellTypeAnnotation", "CompositionalDivergence(JSD)",
    "N_Classified", FALSE, TRUE, NA_character_, "identity",
    "Diversity", "Renyi_Entropy_0", "CellTypeDiversity", 1L, TRUE,
    "SynoraCompartment+CellTypeAnnotation", "DiversityIndex", "N_Classified",
    FALSE, TRUE, NA_character_, "log1p_scale95",
    "Diversity", "Renyi_Entropy_1", "CellTypeDiversity", 1L, TRUE,
    "SynoraCompartment+CellTypeAnnotation", "DiversityIndex", "N_Classified",
    FALSE, TRUE, NA_character_, "log1p_scale95",
    "Diversity", "Renyi_Entropy_2", "CellTypeDiversity", 1L, TRUE,
    "SynoraCompartment+CellTypeAnnotation", "DiversityIndex", "N_Classified",
    FALSE, TRUE, NA_character_, "log1p_scale95",
    "Diversity", "Renyi_Entropy_Inf", "CellTypeDiversity", 1L, TRUE,
    "SynoraCompartment+CellTypeAnnotation", "DiversityIndex", "N_Classified",
    FALSE, TRUE, NA_character_, "log1p_scale95",

    "CompositionalDivergence", "JSD", "CellTypeDiversity", 1L, TRUE,
    "SynoraCompartment+CellTypeAnnotation", "CompositionalDivergence(JSD)",
    "N_Classified", FALSE, TRUE, NA_character_, "identity",

    "DistanceShape", "Distance_Skewness", "DistanceProfile", 2L, FALSE,
    "SynoraDistanceToBoundary", "SignedDistanceSummary", "N_Finite_Distance",
    FALSE, TRUE, NA_character_, "split_positive_negative",
    "DistanceShape", "Distance_Kurtosis", "DistanceProfile", 2L, FALSE,
    "SynoraDistanceToBoundary", "SignedDistanceSummary", "N_Finite_Distance",
    FALSE, TRUE, NA_character_, "split_positive_negative",
    "DistanceShape", "Distance_MAD", "DistanceProfile", 2L, FALSE,
    "SynoraDistanceToBoundary", "SignedDistanceSummary", "N_Finite_Distance",
    FALSE, TRUE, NA_character_, "log1p_scale95",
    "DistanceShape", "Distance_P10", "DistanceProfile", 2L, FALSE,
    "SynoraDistanceToBoundary", "SignedDistanceSummary", "N_Finite_Distance",
    FALSE, TRUE, NA_character_, "split_positive_negative",
    "DistanceShape", "Distance_P90", "DistanceProfile", 2L, FALSE,
    "SynoraDistanceToBoundary", "SignedDistanceSummary", "N_Finite_Distance",
    FALSE, TRUE, NA_character_, "split_positive_negative",
    "DistanceShape", "Distance_Entropy", "DistanceProfile", 2L, FALSE,
    "SynoraDistanceToBoundary", "DistanceEntropy", "N_Finite_Distance",
    FALSE, TRUE, NA_character_, "log1p_scale95",
    "DistanceShape", "Infiltration_Decay_Rate", "DistanceProfile", 2L, FALSE,
    "SynoraDistanceToBoundary", "SignedDistanceSummary", "N_Finite_Distance",
    FALSE, TRUE, NA_character_, "split_positive_negative",

    "AuxiliaryScores", "BoundaryScore_Mean", "AuxiliaryBoundaryScore", 1L,
    FALSE, "SynoraCompartment+SynoraBoundaryScore", "BoundaryScoreSummary",
    "N_Cells_Compartment", FALSE, TRUE, NA_character_, "log1p_scale95",
    "AuxiliaryScores", "BoundaryScore_Skewness", "AuxiliaryBoundaryScore",
    1L, FALSE, "SynoraCompartment+SynoraBoundaryScore",
    "BoundaryScoreSummary", "N_Cells_Compartment", FALSE, TRUE,
    NA_character_, "split_positive_negative",

    "CompositionalAssociation", "Chi_Square_Statistic",
    "CompositionalAssociation", 1L, TRUE,
    "SynoraCompartment+CellTypeAnnotation", "AssociationChiSq",
    "N_Classified", FALSE, TRUE, NA_character_, "log1p_scale95",
    "CompositionalAssociation", "Chi_Square_PValue",
    "CompositionalAssociation", 1L, TRUE,
    "SynoraCompartment+CellTypeAnnotation", "AssociationPValue",
    "N_Classified", FALSE, FALSE, "p_value", NA_character_,
    "CompositionalAssociation", "Cramers_V", "CompositionalAssociation", 1L,
    TRUE, "SynoraCompartment+CellTypeAnnotation", "AssociationEffectSize",
    "N_Classified", FALSE, TRUE, NA_character_, "identity",

    "DistanceCorrelations", "Spearman_Rho", "AuxiliaryBoundaryScore", 2L,
    FALSE, "SynoraDistanceToBoundary+SynoraBoundaryScore",
    "Correlation(BoundaryScore,Distance)", "N_Cells", FALSE, TRUE,
    NA_character_, "split_positive_negative",
    "DistanceCorrelations", "Spearman_PValue", "AuxiliaryBoundaryScore", 2L,
    FALSE, "SynoraDistanceToBoundary+SynoraBoundaryScore",
    "Correlation(BoundaryScore,Distance)", "N_Cells", FALSE, FALSE,
    "p_value", NA_character_,

    "SpatialOpportunity", "Nest_Fraction", "SampleLandscape", 1L, FALSE,
    "SynoraCompartment", "CompartmentFraction", "N_Cells_Total", FALSE,
    TRUE, NA_character_, "identity",
    "SpatialOpportunity", "Boundary_Fraction", "SampleLandscape", 1L, FALSE,
    "SynoraCompartment", "CompartmentFraction", "N_Cells_Total", FALSE,
    TRUE, NA_character_, "identity",
    "SpatialOpportunity", "Outside_Fraction", "SampleLandscape", 1L, FALSE,
    "SynoraCompartment", "CompartmentFraction", "N_Cells_Total", FALSE,
    TRUE, NA_character_, "identity",
    "SpatialOpportunity", "Nest_Depth_Median", "SampleLandscape", 2L, FALSE,
    "SynoraDistanceToBoundary", "SignedDistanceSummary",
    "N_Positive_Nest_Distance", FALSE, TRUE, NA_character_,
    "log1p_scale95",
    "SpatialOpportunity", "Nest_Depth_P90", "SampleLandscape", 2L, FALSE,
    "SynoraDistanceToBoundary", "SignedDistanceSummary",
    "N_Positive_Nest_Distance", FALSE, TRUE, NA_character_,
    "log1p_scale95",
    "SpatialOpportunity", "Nest_Depth_Max", "SampleLandscape", 2L, FALSE,
    "SynoraDistanceToBoundary", "SignedDistanceSummary",
    "N_Positive_Nest_Distance", FALSE, TRUE, NA_character_,
    "log1p_scale95",
    "SpatialOpportunity", "Outside_Distance_P90", "SampleLandscape", 2L,
    FALSE, "SynoraDistanceToBoundary", "SignedDistanceSummary",
    "N_Outside_Finite", FALSE, TRUE, NA_character_, "log1p_scale95",
    "SpatialOpportunity", "Outside_Distance_Max", "SampleLandscape", 2L,
    FALSE, "SynoraDistanceToBoundary", "SignedDistanceSummary",
    "N_Outside_Finite", FALSE, TRUE, NA_character_, "log1p_scale95",

    "CellTypeLocalization", "Allocation_Fraction", "CellTypeLocalization",
    1L, TRUE, "SynoraCompartment+CellTypeAnnotation", "P(Compartment|Group)",
    "N_Cells_Group_Total", FALSE, TRUE, NA_character_, "identity",

    "InfiltrationGradient", "Gradient_Slope", "InfiltrationGradient", 2L,
    TRUE, "SynoraDistanceToBoundary+CellTypeAnnotation",
    "GradientOfGroupProbabilityWithNestDepth", "N_Cells_Model", FALSE, TRUE,
    NA_character_, "split_positive_negative",
    "InfiltrationGradient", "Gradient_Odds_Ratio", "InfiltrationGradient",
    2L, TRUE, "SynoraDistanceToBoundary+CellTypeAnnotation",
    "GradientOfGroupProbabilityWithNestDepth", "N_Cells_Model", FALSE, TRUE,
    NA_character_, "log1p_scale95"
  )
  # BiologicalDomain is a function of the internal table, not a per-feature
  # fact, so it is derived here rather than duplicated across 70 rows.
  # LegacyDomain keeps the pre-2.0 labels for reference only.
  registry$BiologicalDomain <- .biologicalDomainFor(
    registry$SourceTable, paste0(registry$SourceTable, ".", registry$Metric)
  )
  registry
}

.featureMetadataLookup <- function(prefix, metric) {
  registry <- .flattenSpatialMetricsWarningCache$registry
  if (is.null(registry)) registry <- .featureMetadataRegistry()
  if (prefix == "Diversity" && startsWith(metric, "Renyi_Entropy_")) {
    metric <- "Renyi_Entropy_0"
  }
  hit <- registry[registry$SourceTable == prefix & registry$Metric == metric, ,
                  drop = FALSE]
  if (nrow(hit) == 0) {
    hit <- tibble::tibble(
      SourceTable = prefix, Metric = metric,
      BiologicalDomain = .biologicalDomainFor(prefix, paste0(prefix, ".", metric)),
      TierCode = 2L, UsesCellType = FALSE,
      Sources = "SynoraCompartment+SynoraDistanceToBoundary",
      Estimand = "UnregisteredFeature",
      DenominatorMeaning = "Unregistered",
      IsCountDependent = FALSE, IsNMFEligible = TRUE,
      NMFExclusionReason = NA_character_,
      RecommendedTransform = "identity"
    )
  }
  hit[1, , drop = TRUE]
}


# ---- Roxygen documentation ------------------------------------------------
#' @title FlattenSpatialMetrics
#' @description Convert a \code{SynoraSpatialMetrics} object into a single
#'   long tibble with a numeric \code{Value} column plus metadata, CI,
#'   detail, and caveat columns, optionally pivoted wide to one row per
#'   sample. Every feature carries biological-domain, spatial-information
#'   tier, information-source, lineage, and estimand metadata, and a full
#'   feature dictionary is attached as
#'   \code{attr(result, "SynoraFeatureDictionary")}. Its \code{Formula}
#'   and \code{BiologicalInterpretation} fields describe each feature.
#'
#' @param INPUT A \code{SynoraSpatialMetrics} object returned by
#'   \code{GetSpatialMetrics()}. Older objects without the new tables are
#'   tolerated: absent components are treated as \code{NULL}.
#' @param WIDE Logical. Default FALSE returns long format. TRUE returns one
#'   row per sample with value columns named by feature, plus `__caveat`
#'   and, where available, `__ci_low`, `__ci_high` and `__detail` columns.
#'   Use `x[attr(x, "SynoraFeatureDictionary")$Feature]` on a wide result
#'   to select only the measurements.
#' @param INCLUDE_QC Logical. Include native QC/count fields in the
#'   \code{Detail} column as \code{key=value} entries. Default \code{FALSE}
#'   omits them entirely.
#' @param REMOVE_STRUCTURAL_DUPLICATES Logical. When \code{TRUE},
#'   additionally collapses the per-compartment copies of each group's
#'   \code{Global_Fraction}; one copy per group is kept. The \code{$Overview}
#'   whole-sample fractions and \code{Distance_Median} are always excluded
#'   (structural duplicates of the \code{All}-group rows). Default
#'   \code{FALSE}.
#' @param NOISE_FRACTION_THRESHOLD Optional upper bound on the sample noise
#'   fraction between zero and one. NULL disables the check.
#' @param MISSING_ANNOTATION_THRESHOLD Optional upper bound on the sample
#'   missing-annotation fraction between zero and one. NULL disables the check.
#' @param DROP_NOISE Logical. Remove features scoped to the \code{Noise}
#'   compartment, including divergence pairs that reference it. Default
#'   \code{TRUE} for core and extended. Set to \code{FALSE} to include
#'   these rows. Objects without panel metadata retain the legacy default
#'   of \code{FALSE}.
#' @param DROP_MISSING_ANNOTATION Logical. Remove features scoped to the
#'   \code{MissingAnnotation} compartment, including divergence pairs that
#'   reference it. Same default as \code{DROP_NOISE}. These filters leave
#'   previously computed denominators and whole-sample estimates unchanged.
#' @param DROP_ALL_NA_FEATURES Logical. When \code{TRUE}, features whose
#'   \code{Value} is \code{NA} for every sample in this call are removed from
#'   the result and the feature dictionary. Default \code{FALSE}, because in
#'   per-slide (chunked) flattening this also drops metrics that are merely
#'   unavailable for that slide.
#' @param PROFILE One of \code{"raw"} or \code{"modelling"}.
#'   \code{"raw"} retains estimates from the selected feature set in native
#'   units. Core keeps boundary score means in the structured table for QC
#'   and omits the constant All-group share of total depth weight.
#'   \code{"modelling"} also excludes count-dependent features and is the
#'   recommended starting point for downstream modelling (for example NMF):
#'   users decide which features to retain and which transformations to
#'   apply, guided by the \code{RecommendedTransform} column of the feature
#'   dictionary. Default \code{"raw"}.
#'
#' @return A tibble. Long format contains \code{SampleID}, \code{FeatureGroup},
#'   \code{Compartment}, \code{Feature}, \code{BiologicalDomain},
#'   \code{SpatialInformationTier}, \code{SpatialInformationTierCode},
#'   \code{UsesCellTypeAnnotation}, \code{InformationSources},
#'   \code{PipelineLineage}, \code{SourceTable}, \code{Estimand}, numeric
#'   \code{Value}, numeric \code{CI_Low}/\code{CI_High}, character
#'   \code{Detail}, and character \code{Caveat} columns. A character
#'   \code{Formula} column states the arithmetic behind every feature (for
#'   example \code{N_Group_in_Compartment / N_Compartment}), and the same
#'   definition is carried in the \code{SynoraFeatureDictionary} attribute.
#'   With \code{WIDE = TRUE} there is one column per feature, so the same
#'   definitions are attached as \code{attr(x, "SynoraFeatureFormula")}, a
#'   character vector named by feature.
#'
#'   \code{FeatureGroup} retains the native source table for compatibility;
#'   \code{SourceTable} is the stable provenance field. Per-feature metadata
#'   is assigned from the central registry (not by substring matching), with
#'   group-scoped features marked as using cell-type annotation.
#'
#'   \code{BiologicalDomain} is the coarse, user-facing grouping and takes one
#'   of seven values, each naming the biological question the features answer
#'   rather than the table that computes them:
#'
#'   \describe{
#'     \item{\code{BaselineComposition}}{How abundant is each cell type in the
#'       slide, with no spatial conditioning (\eqn{P(Group)}).}
#'     \item{\code{RegionalPreference}}{How cell types distribute across the
#'       fixed compartments, in both directions, and whether that
#'       compartment/cell-type association is significant
#'       (\eqn{P(Group|Compartment)}, \eqn{P(Compartment|Group)}, chi-square).}
#'     \item{\code{CompositionalDiversity}}{How mixed a region's composition is
#'       and how far it diverges from the whole slide.}
#'     \item{\code{NestInfiltration}}{How deeply each cell type penetrates the
#'       nest, and with what depth trend.}
#'     \item{\code{BoundaryDistanceProfile}}{The shape of the signed-distance
#'       distribution relative to the boundary.}
#'     \item{\code{AuxiliaryBoundaryScore}}{Boundary-score levels and how they
#'       couple to distance.}
#'     \item{\code{SampleArchitecture}}{Slide-level structure: compartment
#'       sizes, nest-to-boundary ratio, and distance spread.}
#'   }
#'
#'   The mapping is a single rule (\code{.biologicalDomainFor()}) keyed on
#'   \code{FeatureGroup}, with three \code{Overview} features reassigned:
#'   \code{Overview.Mean_Pairwise_JSD} to \code{CompositionalDiversity} and
#'   \code{Overview.Boundary_to_Nest_Ratio} / \code{Overview.Distance_AbsP95}
#'   to \code{SampleArchitecture}. A feature that matches no rule stops the
#'   call, so a new table cannot silently lose its domain.
#'
#'   The full feature dictionary is attached as
#'   \code{attr(result, "SynoraFeatureDictionary")} and is preserved after
#'   wide conversion, structural-duplicate removal, and compartment filters.
#'
#' @export
FlattenSpatialMetrics <- function(INPUT, WIDE = FALSE, INCLUDE_QC = FALSE,
                                  REMOVE_STRUCTURAL_DUPLICATES = FALSE,
                                  NOISE_FRACTION_THRESHOLD = NULL,
                                  MISSING_ANNOTATION_THRESHOLD = NULL,
                                  DROP_NOISE = has_panel,
                                  DROP_MISSING_ANNOTATION = has_panel,
                                  DROP_ALL_NA_FEATURES = FALSE,
                                  PROFILE = c("raw", "modelling")) {
  if (!inherits(INPUT, "SynoraSpatialMetrics")) {
    stop("INPUT must be a SynoraSpatialMetrics object, as returned by GetSpatialMetrics().")
  }
  parameters <- attr(INPUT, "SynoraParameters")
  panels <- parameters$FeatureSet
  if (is.null(panels)) {
    panels <- vapply(parameters, function(p) {
      if (is.list(p) && length(p$FeatureSet) == 1L) p$FeatureSet else NA_character_
    }, character(1))
  }
  has_panel <- length(panels) > 0L && all(panels %in% c("core", "extended"))
  core <- has_panel && all(panels == "core")
  if (!is.logical(WIDE) || length(WIDE) != 1 || is.na(WIDE)) {
    stop("WIDE must be TRUE or FALSE.")
  }
  if (!is.logical(INCLUDE_QC) || length(INCLUDE_QC) != 1 || is.na(INCLUDE_QC)) {
    stop("INCLUDE_QC must be TRUE or FALSE.")
  }
  if (!is.logical(REMOVE_STRUCTURAL_DUPLICATES) ||
      length(REMOVE_STRUCTURAL_DUPLICATES) != 1 ||
      is.na(REMOVE_STRUCTURAL_DUPLICATES)) {
    stop("REMOVE_STRUCTURAL_DUPLICATES must be TRUE or FALSE.")
  }
  support_rules <- attr(INPUT, "SpatialSupportRules")
  for (limit in list(NOISE_FRACTION_THRESHOLD, MISSING_ANNOTATION_THRESHOLD)) {
    if (!is.null(limit) && (!is.numeric(limit) || length(limit) != 1L ||
                            !is.finite(limit) || limit < 0 || limit > 1)) {
      stop("Noise and missing annotation limits must be NULL or a number in [0, 1].")
    }
  }
  if (!is.logical(DROP_NOISE) || length(DROP_NOISE) != 1 || is.na(DROP_NOISE)) {
    stop("DROP_NOISE must be TRUE or FALSE.")
  }
  if (!is.logical(DROP_MISSING_ANNOTATION) ||
      length(DROP_MISSING_ANNOTATION) != 1 ||
      is.na(DROP_MISSING_ANNOTATION)) {
    stop("DROP_MISSING_ANNOTATION must be TRUE or FALSE.")
  }
  if (!is.logical(DROP_ALL_NA_FEATURES) ||
      length(DROP_ALL_NA_FEATURES) != 1 ||
      is.na(DROP_ALL_NA_FEATURES)) {
    stop("DROP_ALL_NA_FEATURES must be TRUE or FALSE.")
  }
  PROFILE <- match.arg(PROFILE)

  # Cache the static metadata registry so per-feature lookups do not rebuild
  # the table for every feature row.
  if (is.null(.flattenSpatialMetricsWarningCache$registry)) {
    .flattenSpatialMetricsWarningCache$registry <- .featureMetadataRegistry()
  }
  registry <- .flattenSpatialMetricsWarningCache$registry

  # Batch-wide absence of the cell-type panel: every Diversity row reports
  # NoCellTypePanel. When true, cell-type-derived features are omitted from
  # the flattened output rather than emitted as NA.
  no_cell_type_panel <- is.data.frame(INPUT$Diversity) &&
    nrow(INPUT$Diversity) > 0 &&
    all(INPUT$Diversity$Diversity_Status == "NoCellTypePanel")

  # Sample-level opportunity status lookup used for caveats.
  opportunity <- INPUT$SpatialOpportunity
  opportunity_status <- if (is.data.frame(opportunity) && nrow(opportunity) > 0) {
    stats::setNames(
      as.character(opportunity$Opportunity_Status),
      as.character(opportunity$SampleID)
    )
  } else {
    character()
  }

  denominator_sensitive <- list(
    Overview = c(
      "Nest_Fraction", "Boundary_Fraction", "Outside_Fraction",
      "Boundary_to_Nest_Ratio"
    ),
    Compartments = c("Fraction", "Global_Fraction", "Enrichment"),
    CellTypeAbundance = "Fraction",
    DeepNest = c(
      "Weight_Fraction", "Depth_Weighted_Composition_Fraction",
      "Overall_Penetration_Score", "Positive_Nest_Fraction",
      "Nest_Entry_Fraction"
    ),
    DistanceByGroup = "Nestward_Fraction",
    CellTypeLocalization = "Allocation_Fraction",
    SpatialOpportunity = c("Nest_Fraction", "Boundary_Fraction",
                           "Outside_Fraction")
  )
  sample_size_sensitive <- list(
    DistanceCorrelations = c("Spearman_Rho", "Spearman_PValue")
  )
  classification_sensitive <- c(
    "Diversity", "CompositionalDivergence", "CompositionalAssociation"
  )
  count_dependent_metrics <- c("Weight", "Depth_Weighted_Abundance")

  metadata_columns <- c(
    "FeatureGroup", "Compartment", "BiologicalDomain",
    "SpatialInformationTier", "SpatialInformationTierCode",
    "UsesCellTypeAnnotation", "InformationSources", "PipelineLineage",
    "SourceTable", "Estimand"
  )

  flatten_table <- function(data, prefix, key_columns,
                            compartment_columns = character(),
                            compartment_fixed = NULL) {
    if (is.null(data) || nrow(data) == 0) {
      return(tibble::tibble(
        SampleID = character(), FeatureGroup = character(),
        Compartment = character(), Feature = character(),
        BiologicalDomain = character(),
        SpatialInformationTier = character(),
        SpatialInformationTierCode = integer(),
        UsesCellTypeAnnotation = logical(),
        InformationSources = character(), PipelineLineage = character(),
        SourceTable = character(), Estimand = character(),
        Formula = character(),
        Value = numeric(), CI_Low = numeric(), CI_High = numeric(),
        Detail = character(), Caveat = character()
      ))
    }
    id_columns <- c("SampleID", key_columns)
    if (!all(id_columns %in% names(data))) {
      stop("Invalid SynoraSpatialMetrics component: missing key column(s) ",
           paste(setdiff(id_columns, names(data)), collapse = ", "), ".")
    }

    key_values <- unlist(data[key_columns], use.names = FALSE)
    if (any(grepl(".", as.character(key_values), fixed = TRUE), na.rm = TRUE)) {
      stop("Feature key values cannot contain '.'. Rename Compartment or Group labels ",
           "before calling FlattenSpatialMetrics().")
    }

    key_suffix <- if (length(key_columns) == 0) {
      rep("", nrow(data))
    } else {
      key_data <- data[key_columns]
      key_data[] <- lapply(key_data, function(column) {
        ifelse(is.na(column), "NoGroup", as.character(column))
      })
      do.call(paste, c(key_data, sep = "."))
    }

    feature_group <- rep(prefix, nrow(data))
    compartment <- if (length(compartment_columns) > 0) {
      if (!all(compartment_columns %in% names(data))) {
        stop("Invalid SynoraSpatialMetrics component: missing compartment ",
             "column(s) ",
             paste(setdiff(compartment_columns, names(data)), collapse = ", "),
             ".")
      }
      if (length(compartment_columns) == 1) {
        as.character(data[[compartment_columns[[1]]]])
      } else {
        apply(data[compartment_columns], 1, function(row_values) {
          paste(as.character(row_values), collapse = "|")
        })
      }
    } else if (!is.null(compartment_fixed)) {
      rep(compartment_fixed, nrow(data))
    } else {
      rep(NA_character_, nrow(data))
    }

    all_metric_columns <- setdiff(names(data), id_columns)
    qc_columns_present <- intersect(
      names(data)[vapply(names(data), .isQcField, logical(1))],
      all_metric_columns
    )
    if (!INCLUDE_QC) {
      all_metric_columns <- setdiff(all_metric_columns, qc_columns_present)
    }

    ci_columns <- grep("_CI_(Low|High)$", all_metric_columns, value = TRUE)
    model_columns <- setdiff(all_metric_columns, ci_columns)
    column_types <- vapply(data[model_columns], function(column) {
      if (is.logical(column)) "logical"
      else if (is.character(column)) "character"
      else if (is.numeric(column)) "numeric"
      else "other"
    }, character(1))
    value_columns <- model_columns[column_types == "numeric"]
    detail_columns <- model_columns[column_types != "numeric"]
    if (INCLUDE_QC) {
      detail_columns <- union(detail_columns, qc_columns_present)
      value_columns <- setdiff(value_columns, qc_columns_present)
    }

    # Structurally absent features are omitted rather than emitted as NA:
    # (1) the $Overview whole-sample fractions and Distance_Median always
    # duplicate the All-group rows of $Compartments/$DistanceByGroup;
    # (2) without a cell-type panel, the cell-type-derived families carry no
    # information; (3) Global_Fraction/Enrichment are only defined for named
    # groups, and Input_Label_Mean only when a label column was supplied.
    structural_drop <- character()
    if (core && prefix == "AuxiliaryScores") {
      structural_drop <- "BoundaryScore_Mean"
    }
    if (prefix == "Overview") {
      structural_drop <- c(
        structural_drop,
        "Nest_Fraction", "Boundary_Fraction", "Outside_Fraction",
        "Distance_Median"
      )
    }
    if (prefix == "Compartments") {
      if (all(data$Group == "All")) {
        structural_drop <- c(structural_drop, "Global_Fraction", "Enrichment")
      }
      # The column is absent entirely when GetSpatialMetrics() suppressed the
      # family (no label column, or a label that mirrors a cell-type group).
      if ("Input_Label_Mean" %in% names(data) &&
          all(is.na(data$Input_Label_Mean))) {
        structural_drop <- c(structural_drop, "Input_Label_Mean")
      }
    }
    if (no_cell_type_panel &&
        prefix %in% c("Diversity", "CompositionalDivergence",
                      "CompositionalAssociation")) {
      structural_drop <- union(structural_drop, value_columns)
    }
    value_columns <- setdiff(value_columns, structural_drop)

    .qcAuditWarn(prefix, value_columns)

    if (length(value_columns) == 0) {
      return(tibble::tibble(
        SampleID = character(), FeatureGroup = character(),
        Compartment = character(), Feature = character(),
        BiologicalDomain = character(),
        SpatialInformationTier = character(),
        SpatialInformationTierCode = integer(),
        UsesCellTypeAnnotation = logical(),
        InformationSources = character(), PipelineLineage = character(),
        SourceTable = character(), Estimand = character(),
        Formula = character(),
        Value = numeric(), CI_Low = numeric(), CI_High = numeric(),
        Detail = character(), Caveat = character()
      ))
    }

    denominator_metrics <- denominator_sensitive[[prefix]]
    if (is.null(denominator_metrics)) denominator_metrics <- character()
    sample_size_metrics <- sample_size_sensitive[[prefix]]
    if (is.null(sample_size_metrics)) sample_size_metrics <- character()
    suspicious_metrics <- grep(
      "Fraction|Enrichment", setdiff(value_columns, qc_columns_present),
      value = TRUE
    )
    missing_registry_metrics <- setdiff(suspicious_metrics, denominator_metrics)
    if (length(missing_registry_metrics) > 0) {
      warning_key <- paste(prefix, paste(sort(missing_registry_metrics), collapse = ","), sep = "|")
      if (!exists(warning_key, envir = .flattenSpatialMetricsWarningCache,
                  inherits = FALSE)) {
        assign(warning_key, TRUE, envir = .flattenSpatialMetricsWarningCache)
        warning(
          "Potential denominator-sensitive metrics missing from the ",
          "FlattenSpatialMetrics caveat registry for ", prefix, ": ",
          paste(missing_registry_metrics, collapse = ", "),
          call. = FALSE
        )
      }
    }
    qc_columns <- intersect(
      c("Low_N_Flag", "Noise_Fraction", "MissingAnnotation_Fraction",
        "Classified_Fraction", "Is_Diversity_Valid", "Is_Valid",
        "Diversity_Status", "Association_Status", "Composition_Status",
        "DeepNest_Status", "Opportunity_Status", "Localization_Status",
        "Gradient_Status", "Spatial_Support_Status", "Direction_Verified",
        "N_Underflow", "N_Overflow"),
      names(data)
    )
    qc_data <- data %>%
      dplyr::mutate(.RowID = dplyr::row_number()) %>%
      dplyr::select(.RowID, tidyselect::all_of(qc_columns))
    if (length(denominator_metrics) &&
        (!is.null(NOISE_FRACTION_THRESHOLD) || !is.null(MISSING_ANNOTATION_THRESHOLD))) {
      sample_index <- match(data$SampleID, INPUT$Overview$SampleID)
      qc_data$Noise_Fraction <- INPUT$Overview$Noise_Fraction[sample_index]
      qc_data$MissingAnnotation_Fraction <- INPUT$Overview$MissingAnnotation_Fraction[sample_index]
    }

    ci_data <- tibble::tibble(
      .RowID = integer(), Feature = character(),
      CI_Low = numeric(), CI_High = numeric()
    )
    if (length(ci_columns) > 0) {
      ci_data <- data %>%
        dplyr::mutate(.Key = key_suffix, .RowID = dplyr::row_number()) %>%
        dplyr::select(.RowID, .Key, tidyselect::all_of(ci_columns)) %>%
        tidyr::pivot_longer(
          cols = tidyselect::all_of(ci_columns),
          names_to = ".Metric",
          values_to = "CI_Value",
          values_transform = list(CI_Value = as.numeric)
        ) %>%
        dplyr::mutate(
          CI_Type = ifelse(grepl("_CI_High$", .Metric), "High", "Low"),
          Parent_Metric = sub("_CI_(Low|High)$", "", .Metric),
          Feature = ifelse(
            .Key == "",
            paste(prefix, Parent_Metric, sep = "."),
            paste(prefix, .Key, Parent_Metric, sep = ".")
          )
        ) %>%
        dplyr::select(.RowID, Feature, CI_Type, CI_Value) %>%
        tidyr::pivot_wider(
          names_from = CI_Type, values_from = CI_Value,
          values_fill = NA_real_
        ) %>%
        dplyr::rename(CI_Low = Low, CI_High = High)
    }

    detail_data <- if (length(detail_columns) > 0) {
      detail_values <- purrr::pmap_chr(
        dplyr::select(data, tidyselect::all_of(detail_columns)),
        function(...) {
          values <- list(...)
          names(values) <- detail_columns
          entries <- purrr::imap_chr(values, function(value, name) {
            if (length(value) != 1 || is.na(value)) return(NA_character_)
            paste0(name, "=", as.character(value))
          })
          entries <- entries[!is.na(entries)]
          paste(entries, collapse = "; ")
        }
      )
      tibble::tibble(.RowID = seq_len(nrow(data)), Detail = detail_values)
    } else {
      tibble::tibble(.RowID = seq_len(nrow(data)), Detail = "")
    }

    long <- data %>%
      dplyr::mutate(.Key = key_suffix, .RowID = dplyr::row_number()) %>%
      dplyr::select(tidyselect::all_of(c(
        id_columns, ".Key", ".RowID", value_columns
      ))) %>%
      tidyr::pivot_longer(
        cols = tidyselect::all_of(value_columns),
        names_to = ".Metric",
        values_to = "Value",
        values_transform = list(Value = as.numeric)
      ) %>%
      dplyr::mutate(
        Feature = ifelse(
          .Key == "",
          paste(prefix, .Metric, sep = "."),
          paste(prefix, .Key, .Metric, sep = ".")
        )
      ) %>%
      dplyr::left_join(qc_data, by = ".RowID") %>%
      dplyr::left_join(ci_data, by = c(".RowID", "Feature")) %>%
      dplyr::left_join(detail_data, by = ".RowID") %>%
      dplyr::mutate(Caveat = purrr::pmap_chr(
        dplyr::pick(.Metric, tidyselect::any_of(c(
          "Low_N_Flag", "Noise_Fraction", "MissingAnnotation_Fraction",
          "Classified_Fraction", "Is_Diversity_Valid", "Is_Valid",
          "Diversity_Status", "Association_Status", "Composition_Status",
          "DeepNest_Status", "Opportunity_Status", "Localization_Status",
          "Gradient_Status", "Spatial_Support_Status", "Direction_Verified",
          "N_Underflow", "N_Overflow", "Group"
        ))),
        function(.Metric, Low_N_Flag = NULL, Noise_Fraction = NULL,
                 MissingAnnotation_Fraction = NULL,
                 Classified_Fraction = NULL,
                 Is_Diversity_Valid = NULL, Is_Valid = NULL,
                 Diversity_Status = NULL, Association_Status = NULL,
                 Composition_Status = NULL, DeepNest_Status = NULL,
                 Opportunity_Status = NULL, Localization_Status = NULL,
                 Gradient_Status = NULL, Spatial_Support_Status = NULL,
                 Direction_Verified = NULL, N_Underflow = NULL,
                 N_Overflow = NULL, Group = NULL) {
          if (.Metric %in% qc_columns_present) return("")
          if (is.null(support_rules$count)) Low_N_Flag <- NULL
          messages <- character()
          denominator_dependent <- .Metric %in% denominator_metrics
          classification_dependent <- prefix %in% classification_sensitive
          sample_size_dependent <- .Metric %in% sample_size_metrics
          group_scoped <- !is.null(Group) && !is.na(Group) &&
            !Group %in% c("All", "NoGroup")

          if (denominator_dependent && !is.null(Low_N_Flag)) {
            if (is.na(Low_N_Flag)) {
              messages <- c(messages, "UNKNOWN_DENOMINATOR_STATUS")
            } else if (isTRUE(Low_N_Flag)) {
              messages <- c(messages, "LOW_DENOMINATOR")
            }
          }
          if (sample_size_dependent && !is.null(Low_N_Flag)) {
            if (is.na(Low_N_Flag)) {
              messages <- c(messages, "UNKNOWN_SAMPLE_SIZE_STATUS")
            } else if (isTRUE(Low_N_Flag)) {
              messages <- c(messages, "LOW_N_PAIRED")
            }
          }
          if (group_scoped && !is.null(Low_N_Flag) && isTRUE(Low_N_Flag)) {
            messages <- c(messages, "INSUFFICIENT_GROUP_CELLS")
          }
          if (!is.null(NOISE_FRACTION_THRESHOLD) && denominator_dependent && !is.null(Noise_Fraction) &&
              !is.na(Noise_Fraction) &&
              Noise_Fraction > NOISE_FRACTION_THRESHOLD) {
            messages <- c(messages, "HIGH_NOISE_FRACTION")
          }
          if (!is.null(MISSING_ANNOTATION_THRESHOLD) && denominator_dependent && !is.null(MissingAnnotation_Fraction) &&
              !is.na(MissingAnnotation_Fraction) &&
              MissingAnnotation_Fraction > MISSING_ANNOTATION_THRESHOLD) {
            messages <- c(messages, "HIGH_MISSING_ANNOTATION")
          }
          if (classification_dependent && !is.null(support_rules$classified) &&
              !is.null(Classified_Fraction) && !is.na(Classified_Fraction) &&
              Classified_Fraction < support_rules$classified) {
            messages <- c(messages, "PARTIALLY_CLASSIFIED")
          }
          if (classification_dependent && !is.null(Is_Diversity_Valid) &&
              !is.na(Is_Diversity_Valid) && !Is_Diversity_Valid) {
            messages <- c(messages, "INVALID_DIVERSITY")
          }
          if (classification_dependent && !is.null(Is_Valid) &&
              !is.na(Is_Valid) && !Is_Valid) {
            messages <- c(messages, "INVALID_PAIR")
          }
          if (classification_dependent && !is.null(Association_Status) &&
              !is.na(Association_Status) && Association_Status != "Valid") {
            messages <- c(messages, "INVALID_ASSOCIATION")
          }
          if (classification_dependent && !is.null(Composition_Status) &&
              !is.na(Composition_Status) && Composition_Status != "Valid" &&
              Composition_Status != "OverlappingGroups") {
            messages <- c(messages, "INVALID_COMPOSITION")
          }
          if (!is.null(Direction_Verified) && isFALSE(Direction_Verified)) {
            messages <- c(messages, "DIRECTION_UNVERIFIED")
          }
          if (!is.null(Opportunity_Status) &&
              Opportunity_Status %in% c(
                "NoNestDetected", "NestPresentNoFiniteDistance",
                "NoPositiveNestDepth"
              )) {
            messages <- c(messages, "NO_NEST_OPPORTUNITY")
          }
          if (!is.null(DeepNest_Status) &&
              DeepNest_Status %in% c(
                "NoNestDetected", "NestPresentNoFiniteDistance",
                "NoPositiveNestDepth"
              )) {
            messages <- c(messages, "NO_NEST_OPPORTUNITY")
          }
          if (!is.null(Gradient_Status) &&
              Gradient_Status %in% c("InsufficientDepthRange")) {
            messages <- c(messages, "INSUFFICIENT_DEPTH_RANGE")
          }
          if (!is.null(Gradient_Status) &&
              Gradient_Status %in% c("NoNestOpportunity")) {
            messages <- c(messages, "NO_NEST_OPPORTUNITY")
          }
          if (!is.null(Spatial_Support_Status) &&
              Spatial_Support_Status == "NoObservedCellSupport") {
            messages <- c(messages, "NO_SPATIAL_SUPPORT")
          }
          paste(messages, collapse = ";")
        }
      )) %>%
      dplyr::mutate(
        Caveat = ifelse(
          is.na(Value) &
            !(.Metric %in% qc_columns_present) &
            !grepl(paste0(
              "INVALID|NO_NEST_OPPORTUNITY|NO_OUTSIDE_OPPORTUNITY|",
              "DIRECTION_UNVERIFIED|DISTANCE_SIGN_CONTRADICTION|",
              "INSUFFICIENT_GROUP_CELLS|INSUFFICIENT_DEPTH_RANGE|",
              "NO_SPATIAL_SUPPORT|OUTSIDE_EXPLICIT_BIN_RANGE"
            ), Caveat) &
            # Global_Fraction and Enrichment are structurally undefined for
            # the All group (a group measured against itself), so an NA there
            # is not a data-quality signal and is left untagged. Every other
            # missing Value is flagged, including Input_Label_Mean's, whose
            # NA comes from the ordinary reasons (a slice with zero cells, or
            # an all-NA label in that slice) exactly like any other _Mean.
            !grepl("\\.All\\.(Global_Fraction|Enrichment)$", Feature),
          ifelse(Caveat == "", "NA_VALUE", paste0(Caveat, ";NA_VALUE")),
          Caveat
        )
      )

    # Apply support to the relevant measurement only, including in compact exports.
    check_support <- function(metrics, count, minimum) {
      if (is.null(support_rules$metrics) || !minimum %in% names(data)) return(rep(FALSE, nrow(long)))
      n <- data[[count]][long$.RowID]
      limit <- data[[minimum]][long$.RowID]
      long$.Metric %in% metrics & !is.na(limit) & limit > 0 & (is.na(n) | n < limit)
    }
    low <- switch(prefix,
      DistanceByGroup = check_support("Distance_Median", "N_Cells", "N_Min_Median") |
                        check_support("Distance_IQR", "N_Cells", "N_Min_IQR"),
      DeepNest = check_support(c("Nest_Depth_Median", "Nest_Depth_P90"),
                               "N_Group_Positive_Nest", "N_Min_Depth"),
      CellTypeLocalization = check_support("Allocation_Fraction", "N_Group_Total", "N_Min_Localization"),
      InfiltrationGradient = check_support(c("Gradient_Odds_Ratio", "Gradient_Slope"),
                                           "N_Minority", "N_Min_Gradient"),
      FALSE)
    if (any(low)) {
      old <- long$Caveat[low]
      long$Caveat[low] <- paste0(ifelse(is.na(old) | old == "", "", paste0(old, ";")),
                                 "LOW_METRIC_SUPPORT")
    }

    # Global_Fraction and Enrichment are undefined for the All group by
    # construction (its "global" fraction is the group itself), so those
    # per-compartment combinations are omitted instead of being emitted as
    # always-NA features. Named-group rows keep both metrics.
    if (prefix == "Compartments") {
      long <- dplyr::filter(
        long, !grepl("\\.All\\.(Global_Fraction|Enrichment)$", .data$Feature)
      )
    }

    # Per-feature provenance: registry lookup plus group-scope adjustment.
    long <- long %>%
      dplyr::mutate(
        .GroupKey = vapply(strsplit(.Key, ".", fixed = TRUE), function(parts) {
          if (length(parts) == 0) return("All")
          parts[[length(parts)]]
        }, character(1)),
        .UsesCellType = mapply(
          function(prefix_i, metric_i, group_i) {
            meta <- .featureMetadataLookup(prefix_i, metric_i)
            if (metric_i == "Global_Fraction") return(TRUE)
            if (isTRUE(meta$UsesCellType)) return(TRUE)
            !group_i %in% c("All", "NoGroup") &&
              prefix_i %in% c(
                "Compartments", "DeepNest", "DistanceByGroup",
                "AuxiliaryScores",
                "InfiltrationGradient", "CellTypeLocalization",
                "CellTypeAbundance"
              )
          },
          prefix, .Metric, .GroupKey
        ),
        FeatureGroup = feature_group[.RowID],
        Compartment = compartment[.RowID],
        SourceTable = prefix,
        BiologicalDomain = .biologicalDomainFor(prefix, Feature),
        SpatialInformationTierCode = mapply(
          function(prefix_i, metric_i) {
            meta <- .featureMetadataLookup(prefix_i, metric_i)
            if (metric_i == "Global_Fraction") 0L else meta$TierCode
          },
          prefix, .Metric
        ),
        SpatialInformationTier = dplyr::case_when(
          .data$SpatialInformationTierCode == 0L ~ "SpatiallyAgnostic",
          .data$SpatialInformationTierCode == 1L ~ "SynoraCompartment",
          TRUE ~ "SynoraDistanceToBoundary"
        ),
        UsesCellTypeAnnotation = .data$.UsesCellType,
        InformationSources = mapply(
          function(prefix_i, metric_i, uses_ct) {
            meta <- .featureMetadataLookup(prefix_i, metric_i)
            sources <- meta$Sources
            if (metric_i == "Global_Fraction") {
              sources <- "CellTypeAnnotation"
            } else if (uses_ct &&
                       !grepl("CellTypeAnnotation", sources, fixed = TRUE)) {
              sources <- paste(sources, "CellTypeAnnotation", sep = "+")
            }
            sources
          },
          prefix, .Metric, .data$.UsesCellType
        ),
        PipelineLineage = mapply(
          function(prefix_i, metric_i) {
            meta <- .featureMetadataLookup(prefix_i, metric_i)
            base <- if (grepl("DistanceToBoundary", meta$Sources)) {
              "GetBoundary>GetDist2Boundary"
            } else if (grepl("SynoraCompartment|SynoraBoundaryScore", meta$Sources)) {
              "GetBoundary"
            } else {
              ""
            }
            if (nzchar(base)) paste0(base, ">GetSpatialMetrics") else "GetSpatialMetrics"
          },
          prefix, .Metric
        ),
        Estimand = mapply(
          function(prefix_i, metric_i) {
            meta <- .featureMetadataLookup(prefix_i, metric_i)
            if (metric_i == "Global_Fraction") "P(Group)" else meta$Estimand
          },
          prefix, .Metric
        ),
        Formula = .metricFormula(prefix, .Metric),
        Estimand = ifelse(prefix == "Compartments" & .Metric == "Fraction" &
                            .GroupKey == "All", "P(Compartment)", Estimand),
        Formula = ifelse(Estimand == "P(Compartment)", "N_Compartment / N_Cells", Formula)
      ) %>%
      dplyr::select(-.GroupKey, -.UsesCellType)

    long %>%
      dplyr::transmute(
        SampleID,
        FeatureGroup,
        Compartment,
        Feature,
        BiologicalDomain,
        SpatialInformationTier,
        SpatialInformationTierCode,
        UsesCellTypeAnnotation,
        InformationSources,
        PipelineLineage,
        SourceTable,
        Estimand,
        Formula,
        Value, CI_Low, CI_High, Detail, Caveat
      )
  }

  result <- dplyr::bind_rows(
    flatten_table(INPUT$Overview, "Overview", character()),
    flatten_table(INPUT$Compartments, "Compartments", c("Compartment", "Group"),
                  compartment_columns = "Compartment"),
    flatten_table(INPUT$CellTypeAbundance, "CellTypeAbundance", "Group",
                  compartment_fixed = "SpatiallyAgnostic"),
    flatten_table(INPUT$DeepNest, "DeepNest", "Group",
                  compartment_fixed = "Nest"),
    flatten_table(INPUT$DistanceByGroup, "DistanceByGroup", "Group"),
    flatten_table(INPUT$Diversity, "Diversity", "Compartment",
                  compartment_columns = "Compartment"),
    flatten_table(INPUT$CompositionalDivergence, "CompositionalDivergence",
                  c("Compartment_A", "Compartment_B"),
                  compartment_columns = c("Compartment_A", "Compartment_B")),
    flatten_table(INPUT$DistanceShape, "DistanceShape", character()),
    flatten_table(INPUT$AuxiliaryScores, "AuxiliaryScores",
                  c("Compartment", "Group"),
                  compartment_columns = "Compartment"),
    flatten_table(INPUT$CompositionalAssociation, "CompositionalAssociation",
                  character()),
    flatten_table(INPUT$DistanceCorrelations, "DistanceCorrelations", "Score"),
    flatten_table(INPUT$SpatialOpportunity, "SpatialOpportunity", character()),
    flatten_table(INPUT$CellTypeLocalization, "CellTypeLocalization",
                  c("Compartment", "Group"),
                  compartment_columns = "Compartment"),
    flatten_table(INPUT$InfiltrationGradient, "InfiltrationGradient", "Group",
                  compartment_fixed = "Nest")
  )

  # Every feature must carry a coarse biological domain. An unmatched
  # FeatureGroup (a newly added table, or a metric belonging to a table that
  # is not yet in .biologicalDomainFor) is a programming error, not a data
  # condition, so it stops the call instead of surfacing as a silent NA in the
  # feature dictionary.
  if (nrow(result) > 0) {
    unmapped <- is.na(result$BiologicalDomain)
    if (any(unmapped)) {
      offenders <- unique(result$Feature[unmapped])
      stop("Unmapped BiologicalDomain for feature(s): ",
           paste(utils::head(offenders, 5L), collapse = ", "),
           if (length(offenders) > 5L) {
             paste0(" (and ", length(offenders) - 5L, " more)")
           } else {
             ""
           },
           ". Add the FeatureGroup to .biologicalDomainFor().",
           call. = FALSE)
    }
  }

  redundant_mapping <- NULL
  if (REMOVE_STRUCTURAL_DUPLICATES && nrow(result) > 0) {
    available_features <- unique(result$Feature)
    dropped_features <- character()
    kept_for_dropped <- character()

    compartment_order <- c(
      "Nest", "Boundary", "Boundary_Inner", "Boundary_Outer",
      "Outside", "Noise", "MissingAnnotation"
    )
    gf_features <- available_features[
      grepl("^Compartments\\.", available_features) &
        grepl("\\.Global_Fraction$", available_features)
    ]
    if (length(gf_features) > 0) {
      gf_parts <- strsplit(gf_features, ".", fixed = TRUE)
      gf_compartment <- vapply(gf_parts, function(parts) parts[2], character(1))
      gf_group <- vapply(gf_parts, function(parts) parts[3], character(1))
      gf_rank <- match(gf_compartment, compartment_order)
      for (group in unique(gf_group)) {
        if (group == "All") next
        copies <- gf_features[gf_group == group]
        if (length(copies) <= 1) next
        copies_rank <- gf_rank[gf_group == group]
        kept_copy <- copies[order(copies_rank, copies)][1]
        dropped_copies <- setdiff(copies, kept_copy)
        dropped_features <- c(dropped_features, dropped_copies)
        kept_for_dropped <- c(
          kept_for_dropped, rep(kept_copy, length(dropped_copies))
        )
        copy_mask <- result$Feature %in% copies
        kept_mask <- result$Feature == kept_copy
        if (any(copy_mask) && any(kept_mask)) {
          sample_key <- result$SampleID[copy_mask]
          sample_key[is.na(sample_key)] <- "__NA__"
          merged_tokens <- tapply(
            result$Caveat[copy_mask], sample_key,
            function(caveats) {
              tokens <- unique(unlist(strsplit(
                caveats[nzchar(caveats)], ";", fixed = TRUE
              )))
              paste(tokens, collapse = ";")
            }
          )
          kept_samples <- result$SampleID[kept_mask]
          kept_samples[is.na(kept_samples)] <- "__NA__"
          merged_for_kept <- unname(merged_tokens[kept_samples])
          keep_merged <- !is.na(merged_for_kept) & nzchar(merged_for_kept)
          if (any(keep_merged)) {
            kept_idx <- which(kept_mask)
            result$Caveat[kept_idx[keep_merged]] <- merged_for_kept[keep_merged]
          }
        }
      }
    }
    if (length(dropped_features) > 0) {
      redundant_mapping <- tibble::tibble(
        Kept = kept_for_dropped,
        Dropped = dropped_features
      )
      result <- dplyr::filter(result, !Feature %in% dropped_features)
      .announceDroppedFeatures(dropped_features)
    }
  }

  # Boundary-score summaries are meaningless inside the Noise compartment: every
  # Noise cell carries the zero reference score (the score is defined against
  # the boundary geometry), so the mean is identically zero and the skewness of a
  # constant series is undefined. Both features are therefore omitted instead of
  # being emitted as all-zero/all-NA columns.
  if (nrow(result) > 0) {
    noise_score_features <- grepl(
      "^AuxiliaryScores\\.Noise\\.[^\\.]*\\.BoundaryScore_(Mean|Skewness)$",
      result$Feature
    )
    if (any(noise_score_features)) {
      result <- result[!noise_score_features, , drop = FALSE]
      rownames(result) <- NULL
    }
  }

  # $DeepNest repeats sample-level quantities that already exist in other
  # tables: Nest_Entry_Fraction equals
  # $CellTypeLocalization$Nest.<Group>.Allocation_Fraction, and the "All" rows
  # of Nest_Depth_Median/P90 equal $SpatialOpportunity$Nest_Depth_Median/P90.
  # Current builds do not emit Nest_Entry_Fraction at all (removed at the
  # source); the rule below keeps older saved SynoraSpatialMetrics objects
  # consistent with them. Nest_Depth_Median/P90 stay for named groups, where
  # they are group-scoped and therefore distinct.
  if (nrow(result) > 0) {
    deepnest_all_duplicates <- grepl(
      "^DeepNest\\..*\\.Nest_Entry_Fraction$|^DeepNest\\.All\\.(Nest_Depth_Median|Nest_Depth_P90)$",
      result$Feature
    )
    if (core) {
      deepnest_all_duplicates <- deepnest_all_duplicates |
        result$Feature == "DeepNest.All.Depth_Weighted_Composition_Fraction"
    }
    if (any(deepnest_all_duplicates)) {
      result <- result[!deepnest_all_duplicates, , drop = FALSE]
      rownames(result) <- NULL
    }
  }

  # Optional compartment filters.
  compartment_in <- function(pattern) {
    compartment_parts <- strsplit(
      ifelse(is.na(result$Compartment), "", result$Compartment),
      "|", fixed = TRUE
    )
    vapply(compartment_parts, function(parts) {
      any(parts %in% pattern)
    }, logical(1))
  }
  if (DROP_NOISE) {
    result <- result[!compartment_in("Noise"), , drop = FALSE]
  }
  if (DROP_MISSING_ANNOTATION) {
    result <- result[!compartment_in("MissingAnnotation"), , drop = FALSE]
  }
  if (DROP_NOISE || DROP_MISSING_ANNOTATION) {
    rownames(result) <- NULL
  }

  # Optional removal of features that are NA for every sample in this call.
  # In per-slide (chunked) flattening this also removes metrics that are merely
  # unavailable for that slide, so it stays opt-in.
  if (DROP_ALL_NA_FEATURES && nrow(result) > 0) {
    all_na <- vapply(split(result$Value, result$Feature), function(values) {
      all(is.na(values))
    }, logical(1))
    if (any(all_na)) {
      message("[Synora] Dropped ", sum(all_na),
              " feature(s) with no value in this call (DROP_ALL_NA_FEATURES).")
      result <- result[!result$Feature %in% names(all_na)[all_na], , drop = FALSE]
      rownames(result) <- NULL
    }
  }

  # ---- Feature dictionary ----
  .buildDictionary <- function(long) {
    if (nrow(long) == 0) {
      return(tibble::tibble(
        Feature = character(), SourceTable = character(),
        BiologicalDomain = character(),
        SpatialInformationTier = character(),
        SpatialInformationTierCode = integer(),
        UsesCellTypeAnnotation = logical(),
        InformationSources = character(), PipelineLineage = character(),
        Estimand = character(), DenominatorMeaning = character(),
        IsCountDependent = logical(), IsNMFEligible = logical(),
        NMFExclusionReason = character(), RawRange = character(),
        RecommendedTransform = character(), Formula = character(),
        BiologicalInterpretation = character(),
        SchemaVersion = character()
      ))
    }
    distinct_meta <- as.data.frame(long %>%
      dplyr::distinct(
        Feature, FeatureGroup, Compartment, BiologicalDomain,
        SpatialInformationTier, SpatialInformationTierCode,
        UsesCellTypeAnnotation, InformationSources, PipelineLineage,
        SourceTable, Estimand, Formula
      ))
    ranges <- long %>%
      dplyr::group_by(Feature) %>%
      dplyr::summarise(
        RawMin = if (all(is.na(Value))) NA_real_ else min(Value, na.rm = TRUE),
        RawMax = if (all(is.na(Value))) NA_real_ else max(Value, na.rm = TRUE),
        .groups = "drop"
      ) %>%
      dplyr::mutate(
        RawRange = ifelse(
          is.finite(.data$RawMin) & is.finite(.data$RawMax),
          paste(format(.data$RawMin, trim = TRUE, scientific = FALSE),
                format(.data$RawMax, trim = TRUE, scientific = FALSE),
                sep = ".."),
          "unavailable"
        )
      ) %>%
      dplyr::select(Feature, RawRange)
    dict <- dplyr::left_join(distinct_meta, ranges, by = "Feature")
    dict$Metric <- sub("^.*\\.([^.]+)$", "\\1", dict$Feature)
    dict$DenominatorMeaning <- vapply(
      seq_len(nrow(dict)), function(i) {
        meta <- .featureMetadataLookup(dict$SourceTable[i], dict$Metric[i])
        meta$DenominatorMeaning
      }, character(1)
    )
    dict$IsCountDependent <- vapply(
      seq_len(nrow(dict)), function(i) {
        meta <- .featureMetadataLookup(dict$SourceTable[i], dict$Metric[i])
        isTRUE(meta$IsCountDependent)
      }, logical(1)
    )
    dict$IsNMFEligible <- vapply(
      seq_len(nrow(dict)), function(i) {
        meta <- .featureMetadataLookup(dict$SourceTable[i], dict$Metric[i])
        isTRUE(meta$IsNMFEligible)
      }, logical(1)
    )
    dict$NMFExclusionReason <- vapply(
      seq_len(nrow(dict)), function(i) {
        meta <- .featureMetadataLookup(dict$SourceTable[i], dict$Metric[i])
        if (is.na(meta$NMFExclusionReason)) {
          NA_character_
        } else {
          meta$NMFExclusionReason
        }
      }, character(1)
    )
    dict$RecommendedTransform <- vapply(
      seq_len(nrow(dict)), function(i) {
        meta <- .featureMetadataLookup(dict$SourceTable[i], dict$Metric[i])
        meta$RecommendedTransform
      }, character(1)
    )
    dict$SchemaVersion <- "2.0"
    dict$DenominatorMeaning[dict$Estimand == "P(Compartment)"] <- "N_Cells_Total"
    dict$DenominatorMeaning[dict$SourceTable == "Diversity" &
                              dict$Metric != "Rarefied_Richness"] <- "N_Cells_Compartment"
    dict$DenominatorMeaning[dict$SourceTable == "CompositionalDivergence" |
                              dict$Metric == "Mean_Pairwise_JSD"] <- "N_Cells_per_compartment"
    dict$BiologicalInterpretation <- .spatialInterpretation(
      dict$SourceTable, dict$Metric, dict$Feature
    )
    dict <- dict[, c(
      "Feature", "SourceTable", "BiologicalDomain",
      "SpatialInformationTier", "SpatialInformationTierCode",
      "UsesCellTypeAnnotation", "InformationSources", "PipelineLineage",
      "Estimand", "DenominatorMeaning", "IsCountDependent", "IsNMFEligible",
      "NMFExclusionReason", "RawRange", "RecommendedTransform", "Formula",
      "BiologicalInterpretation", "SchemaVersion"
    ), drop = FALSE]
    dict
  }

  feature_dictionary <- .buildDictionary(result)

  # ---- Profile transforms ----
  if (PROFILE == "modelling") {
    dict_info <- feature_dictionary %>%
      dplyr::select(Feature, IsCountDependent)
    drop_features <- dict_info$Feature[
      dict_info$IsCountDependent | grepl("PValue$", dict_info$Feature)
    ]
    result <- result[!result$Feature %in% drop_features, , drop = FALSE]
    feature_dictionary <- dplyr::filter(
      feature_dictionary, !Feature %in% drop_features
    )
    rownames(result) <- NULL
  }

  # Wide conversion.
  if (isTRUE(WIDE)) {
    if (nrow(result) == 0) {
      attr(result, "SynoraFeatureDictionary") <- feature_dictionary
      if (!is.null(redundant_mapping)) {
        attr(result, "SynoraRedundantFeatures") <- redundant_mapping
      }
      return(result)
    }
    values <- result %>%
      dplyr::select(SampleID, Feature, Value) %>%
      tidyr::pivot_wider(names_from = Feature, values_from = Value)
    ci_low <- result %>%
      dplyr::filter(!is.na(CI_Low) | !is.na(CI_High)) %>%
      dplyr::select(SampleID, Feature, CI_Low) %>%
      dplyr::mutate(Feature = paste0(Feature, "__ci_low")) %>%
      dplyr::rename(Value = CI_Low) %>%
      tidyr::pivot_wider(names_from = Feature, values_from = Value)
    ci_high <- result %>%
      dplyr::filter(!is.na(CI_Low) | !is.na(CI_High)) %>%
      dplyr::select(SampleID, Feature, CI_High) %>%
      dplyr::mutate(Feature = paste0(Feature, "__ci_high")) %>%
      dplyr::rename(Value = CI_High) %>%
      tidyr::pivot_wider(names_from = Feature, values_from = Value)
    details <- result %>%
      dplyr::filter(Detail != "") %>%
      dplyr::select(SampleID, Feature, Detail) %>%
      dplyr::mutate(Feature = paste0(Feature, "__detail")) %>%
      dplyr::rename(Value = Detail) %>%
      tidyr::pivot_wider(names_from = Feature, values_from = Value)
    caveats <- result %>%
      dplyr::select(SampleID, Feature, Caveat) %>%
      dplyr::mutate(Feature = paste0(Feature, "__caveat")) %>%
      dplyr::rename(Value = Caveat) %>%
      tidyr::pivot_wider(names_from = Feature, values_from = Value)
    result <- values
    for (table_data in list(ci_low, ci_high, details, caveats)) {
      if (nrow(table_data) > 0) {
        result <- dplyr::left_join(result, table_data, by = "SampleID")
      }
    }
  }

  if (is.data.frame(feature_dictionary) && nrow(feature_dictionary) > 0) {
    attr(result, "SynoraFeatureDictionary") <- feature_dictionary
    # Wide output has one column per Feature, so the arithmetic behind a column
    # is not a column of its own. Expose the same lookup as a named vector:
    # attr(x, "SynoraFeatureFormula")[["Compartments.Nest.All.Fraction"]].
    formulas <- feature_dictionary$Formula
    if (!is.null(formulas)) {
      names(formulas) <- feature_dictionary$Feature
      attr(result, "SynoraFeatureFormula") <- formulas
    }
  }
  if (!is.null(redundant_mapping)) {
    attr(result, "SynoraRedundantFeatures") <- redundant_mapping
  }
  result
}
