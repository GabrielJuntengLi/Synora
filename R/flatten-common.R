# flatten-common ----
# Long and wide feature tables for FlattenSpatialMetrics:
#   SampleID, FeatureGroup, Compartment, Feature, Value, CI_Low, CI_High,
#   Detail, Caveat
# with the same QC gating, detail encoding, denominator caveats and wide
# "__detail"/"__caveat" suffix conventions.


# .synoraFlattenLong ----
# Long-format flattening of one component table. Parameters encode the
# module-specific registries; the pivoting, QC gating, CI handling and
# caveat token logic are shared.
.synoraFlattenLong <- function(data,
                               prefix,
                               key_columns,
                               compartment_columns = character(),
                               compartment_fixed = NULL,
                               qc_metrics,
                               include_qc,
                               structural_drop = character(),
                               no_cell_type_panel = FALSE,
                               no_cell_type_panel_prefixes = character(),
                               denominator_metrics = character(),
                               sample_size_metrics = character(),
                               classification_sensitive = FALSE,
                               noise_threshold = 0.05,
                               missing_threshold = 0.05,
                               caveat_columns = c(
                                 "Low_N_Flag", "Noise_Fraction",
                                 "MissingAnnotation_Fraction",
                                 "Classified_Fraction", "Is_Diversity_Valid",
                                 "Is_Valid", "Diversity_Status",
                                 "Association_Status", "Composition_Status",
                                 "Group"
                               ),
                               na_value_exception_pattern = "$^") {
  if (is.null(data) || nrow(data) == 0) {
    return(tibble::tibble(
      SampleID = character(), FeatureGroup = character(),
      Compartment = character(), Feature = character(), Value = numeric(),
      CI_Low = numeric(), CI_High = numeric(), Detail = character(),
      Caveat = character()
    ))
  }
  id_columns <- c("SampleID", key_columns)
  if (!all(id_columns %in% names(data))) {
    stop("Invalid Synora component table: missing key column(s) ",
         paste(setdiff(id_columns, names(data)), collapse = ", "), ".")
  }

  key_values <- unlist(data[key_columns], use.names = FALSE)
  if (any(grepl(".", as.character(key_values), fixed = TRUE), na.rm = TRUE)) {
    stop("Feature key values cannot contain '.'. Rename Compartment or Group ",
         "labels before flattening.")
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
      stop("Invalid Synora component table: missing compartment column(s) ",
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
  qc_columns_present <- intersect(qc_metrics, all_metric_columns)
  if (!include_qc) all_metric_columns <- setdiff(all_metric_columns, qc_metrics)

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
  if (include_qc) {
    detail_columns <- union(detail_columns, qc_columns_present)
    value_columns <- setdiff(value_columns, qc_columns_present)
  }

  # Structurally absent features are omitted rather than emitted as NA.
  value_columns <- setdiff(value_columns, structural_drop)
  if (no_cell_type_panel && prefix %in% no_cell_type_panel_prefixes) {
    value_columns <- character()
  }

  if (length(value_columns) == 0) {
    return(tibble::tibble(
      SampleID = character(), FeatureGroup = character(),
      Compartment = character(), Feature = character(), Value = numeric(),
      CI_Low = numeric(), CI_High = numeric(), Detail = character(),
      Caveat = character()
    ))
  }

  qc_columns <- intersect(
    c("Low_N_Flag", "Noise_Fraction", "MissingAnnotation_Fraction",
      "Classified_Fraction", "Is_Diversity_Valid", "Is_Valid",
      "Diversity_Status", "Association_Status", "Composition_Status"),
    names(data)
  )
  qc_data <- data %>%
    dplyr::mutate(.RowID = dplyr::row_number()) %>%
    dplyr::select(.RowID, tidyselect::all_of(qc_columns))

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
    dplyr::left_join(detail_data, by = ".RowID")

  long <- long %>%
    dplyr::mutate(Caveat = vapply(seq_len(nrow(long)), function(i) {
      row <- long[i, , drop = FALSE]
      metric <- row$.Metric[[1]]
      get_value <- function(nm) {
        if (nm %in% names(row)) row[[nm]][[1]] else NULL
      }
      if (metric %in% qc_metrics) return("")

      messages <- character()
      denominator_dependent <- metric %in% denominator_metrics
      classification_dependent <- classification_sensitive
      sample_size_dependent <- metric %in% sample_size_metrics

      low_n_flag <- get_value("Low_N_Flag")
      if (denominator_dependent && !is.null(low_n_flag)) {
        if (is.na(low_n_flag)) {
          messages <- c(messages, "UNKNOWN_DENOMINATOR_STATUS")
        } else if (isTRUE(low_n_flag)) {
          messages <- c(messages, "LOW_DENOMINATOR")
        }
      }
      if (sample_size_dependent && !is.null(low_n_flag)) {
        if (is.na(low_n_flag)) {
          messages <- c(messages, "UNKNOWN_SAMPLE_SIZE_STATUS")
        } else if (isTRUE(low_n_flag)) {
          messages <- c(messages, "LOW_N_PAIRED")
        }
      }
      noise <- get_value("Noise_Fraction")
      if (denominator_dependent && !is.null(noise) && !is.na(noise) &&
          noise > noise_threshold) {
        messages <- c(messages, "HIGH_NOISE_FRACTION")
      }
      missing <- get_value("MissingAnnotation_Fraction")
      if (denominator_dependent && !is.null(missing) && !is.na(missing) &&
          missing > missing_threshold) {
        messages <- c(messages, "HIGH_MISSING_ANNOTATION")
      }
      classified <- get_value("Classified_Fraction")
      if (classification_dependent && !is.null(classified) &&
          !is.na(classified) && classified < (1 - 1e-8)) {
        messages <- c(messages, "PARTIALLY_CLASSIFIED")
      }
      diversity_valid <- get_value("Is_Diversity_Valid")
      if (classification_dependent && !is.null(diversity_valid) &&
          !is.na(diversity_valid) && !diversity_valid) {
        messages <- c(messages, "INVALID_DIVERSITY")
      }
      is_valid <- get_value("Is_Valid")
      if (classification_dependent && !is.null(is_valid) &&
          !is.na(is_valid) && !is_valid) {
        messages <- c(messages, "INVALID_PAIR")
      }
      association_status <- get_value("Association_Status")
      if (classification_dependent && !is.null(association_status) &&
          !is.na(association_status) && association_status != "Valid") {
        messages <- c(messages, "INVALID_ASSOCIATION")
      }
      composition_status <- get_value("Composition_Status")
      if (classification_dependent && !is.null(composition_status) &&
          !is.na(composition_status) && composition_status != "Valid") {
        messages <- c(messages, "INVALID_COMPOSITION")
      }
      paste(messages, collapse = ";")
    }, character(1))) %>%
    dplyr::mutate(
      Caveat = ifelse(
        is.na(Value) &
          !(.Metric %in% qc_metrics) &
          !grepl("INVALID", Caveat, fixed = TRUE) &
          !grepl(na_value_exception_pattern, Feature),
        ifelse(Caveat == "", "NA_VALUE", paste0(Caveat, ";NA_VALUE")),
        Caveat
      )
    ) %>%
    dplyr::transmute(
      SampleID, FeatureGroup = feature_group[.RowID],
      Compartment = compartment[.RowID],
      Feature, Value, CI_Low, CI_High, Detail, Caveat
    )
  long
}


# .synoraFlattenWide ----
# Wide pivot shared by both flatten functions: one row per SampleID, one
# numeric column per feature plus <feature>__detail and <feature>__caveat
# suffix columns. CI columns appear only when a table actually carries them.
.synoraFlattenWide <- function(result) {
  if (nrow(result) == 0) return(result)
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

  out <- values
  for (table_data in list(ci_low, ci_high, details, caveats)) {
    if (nrow(table_data) > 0) {
      out <- dplyr::left_join(out, table_data, by = "SampleID")
    }
  }
  out
}
