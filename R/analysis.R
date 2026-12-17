normalize_quantities <- function(input, config) {
  logq <- if (config$scale == "linear") log2(input$quantity) else input$quantity
  included <- !input$annotation$excluded
  if (!any(included)) stop("All features were excluded as contaminants or decoys.", call. = FALSE)
  usable <- logq[included, , drop = FALSE]
  if (any(colSums(is.finite(usable)) == 0L)) {
    stop("No usable abundances for sample(s): ",
         paste(colnames(usable)[colSums(is.finite(usable)) == 0L], collapse = ", "), call. = FALSE)
  }
  common <- complete.cases(logq) & included
  offsets <- setNames(rep(0, ncol(logq)), colnames(logq))
  if (config$normalization == "median-common") {
    if (!any(common)) stop("Median centering requires features observed in every sample.", call. = FALSE)
    medians <- apply(logq[common, , drop = FALSE], 2L, median)
    offsets <- medians - mean(medians)
  }
  list(logq = logq, normalized = sweep(logq, 2L, offsets, "-"), common = common, offsets = offsets)
}

analyze_contrast <- function(normalized, annotation, samples, spec) {
  denominator <- which(samples$group == spec$denominator)
  numerator <- which(samples$group == spec$numerator)
  all_samples <- c(denominator, numerator)
  is_paired <- spec$design == "paired"
  observed_denominator <- rowSums(is.finite(normalized[, denominator, drop = FALSE]))
  observed_numerator <- rowSums(is.finite(normalized[, numerator, drop = FALSE]))
  paired_count <- rep(NA_integer_, nrow(normalized))
  paired_abundance <- NULL
  if (is_paired) {
    from <- samples$pair[denominator]
    to <- samples$pair[numerator]
    if (any(is.na(c(from, to)) | !nzchar(trimws(c(from, to)))) || anyDuplicated(from) || anyDuplicated(to)) {
      stop(spec$contrast, ": pair IDs must be nonempty and unique within each group.", call. = FALSE)
    }
    shared <- intersect(from, to)
    capacity <- length(shared)
    denominator <- denominator[match(shared, from)]
    numerator <- numerator[match(shared, to)]
    matched <- c(denominator, numerator)
    x <- normalized[, denominator, drop = FALSE]
    y <- normalized[, numerator, drop = FALSE]
    values <- y - x
    paired_count <- rowSums(is.finite(values))
    paired_abundance <- (x + y) / 2
    paired_abundance[!is.finite(values)] <- NA_real_
    design <- matrix(1, ncol(values), 1L, dimnames = list(shared, "effect"))
    observed <- paired_count
    reason <- "insufficient_complete_pairs"
  } else {
    capacity <- min(length(denominator), length(numerator))
    matched <- all_samples
    values <- normalized[, matched, drop = FALSE]
    condition <- as.integer(samples$group[matched] == spec$numerator)
    design <- model.matrix(~ condition)
    colnames(design)[2L] <- "effect"
    observed <- pmin(observed_denominator, observed_numerator)
    reason <- "insufficient_values_per_group"
  }

  minimum <- if (is.na(spec$min_observed)) capacity else spec$min_observed
  if (minimum < 2L || minimum > capacity) {
    stop(spec$contrast, ": need at least two ",
         if (is_paired) "matched pairs" else "samples in each group",
         " and min_observed cannot exceed ", capacity, ".", call. = FALSE)
  }

  keep <- !annotation$excluded & observed >= minimum
  result <- data.frame(
    annotation, tested = keep,
    reason = ifelse(annotation$excluded, "excluded_accession", ifelse(keep, "tested", reason)),
    n_denominator = observed_denominator, n_numerator = observed_numerator,
    complete_pairs = paired_count, log2FC = NA_real_, p_value = NA_real_,
    p_adjusted = NA_real_, residual_df = NA_real_
  )
  if (any(keep)) {
    fit <- limma::lmFit(values[keep, , drop = FALSE], design)
    if (is_paired) {
      # Use average log abundance for limma-trend, not the mean paired change.
      fit$Amean <- rowMeans(paired_abundance[keep, , drop = FALSE], na.rm = TRUE)
    }
    fit <- limma::eBayes(fit, trend = TRUE, robust = TRUE)
    result$log2FC[keep] <- fit$coefficients[, "effect"]
    result$p_value[keep] <- fit$p.value[, "effect"]
    if (any(!is.finite(result$log2FC[keep]) | !is.finite(result$p_value[keep]))) {
      stop(spec$contrast, ": limma returned a non-finite result for an eligible feature.", call. = FALSE)
    }
    result$p_adjusted[keep] <- p.adjust(result$p_value[keep], method = "BH")
    result$residual_df[keep] <- fit$df.residual
  }
  selected_samples <- samples[all_samples, , drop = FALSE]
  selected_samples$in_model <- all_samples %in% matched
  list(results = result, samples = selected_samples, min_observed = minimum)
}

mark_significance <- function(analyses, config) {
  pooled <- p.adjust(unlist(lapply(analyses, function(x) x$results$p_value[x$results$tested])), "BH")
  cursor <- 0L
  for (index in seq_along(analyses)) {
    result <- analyses[[index]]$results
    keep <- result$tested
    result$p_adjusted_across_contrasts <- NA_real_
    result$p_adjusted_across_contrasts[keep] <- pooled[cursor + seq_len(sum(keep))]
    cursor <- cursor + sum(keep)
    large <- keep & abs(result$log2FC) >= config$min_log2fc
    result$raw_p_candidate <- large & result$p_value < config$alpha
    result$significant <- large & result$p_adjusted < config$alpha
    result$direction <- ifelse(!keep, "not_tested",
                               ifelse(result$log2FC > 0, "up", ifelse(result$log2FC < 0, "down", "unchanged")))
    analyses[[index]]$results <- result[order(result$p_value, result$feature_id, na.last = TRUE), ]
  }
  analyses
}

single_gene_ids <- function(genes) {
  # Group labels with multiple distinct genes are left out of the gene-level universe.
  vapply(strsplit(genes, ";", fixed = TRUE), function(tokens) {
    tokens <- unique(trimws(tokens))
    tokens <- tokens[!is.na(tokens) & nzchar(tokens) & !toupper(tokens) %in% c("NA", "N/A", "NULL")]
    if (length(tokens) == 1L) tokens else ""
  }, character(1))
}

enrich_terms <- function(result, terms, config) {
  gene <- single_gene_ids(result$gene_id)
  mapping <- data.frame(feature_id = result$feature_id, input_genes = result$gene_id,
                        mapped_gene = gene, tested = result$tested, significant = result$significant)
  all <- list()
  coverage <- list()
  for (db in unique(terms$collection)) {
    links <- terms[terms$collection == db & terms$gene_id %in% gene[result$tested], ]
    universe <- unique(links$gene_id)
    members <- split(links$gene_id, links$term_id)
    members <- members[lengths(members) >= config$min_term_size]
    for (direction in c("all", "up", "down")) {
      selected <- result$significant & (direction == "all" | result$direction == direction)
      query <- intersect(gene[selected], universe)
      N <- length(universe)
      n <- length(query)
      coverage[[length(coverage) + 1L]] <- data.frame(
        collection = db, direction = direction, selected_features = sum(selected),
        mapped_query_genes = length(setdiff(unique(gene[selected]), "")), annotated_query_genes = n,
        background_genes = N, tested_terms = if (n) length(members) else 0L
      )
      if (!n || !length(members)) next
      hits <- lapply(members, intersect, y = query)
      K <- lengths(members)
      k <- lengths(hits)
      p <- phyper(k - 1L, K, N - K, n, lower.tail = FALSE)
      all[[length(all) + 1L]] <- data.frame(
        collection = db, direction = direction, term_id = names(members),
        term_name = links$term_name[match(names(members), links$term_id)], hits = k,
        query_size = n, term_size = K, background_size = N,
        fold_enrichment = (k / n) / (K / N), p_value = p, p_adjusted = p.adjust(p, "BH"),
        hit_genes = vapply(hits, paste, character(1), collapse = ";"), row.names = NULL
      )
    }
  }
  tables <- do.call(rbind, all)
  if (is.null(tables)) {
    tables <- data.frame(collection = character(), direction = character(), term_id = character(),
                         term_name = character(), hits = integer(), query_size = integer(),
                         term_size = integer(), background_size = integer(), fold_enrichment = numeric(),
                         p_value = numeric(), p_adjusted = numeric(), hit_genes = character())
  }
  list(tables = tables, coverage = do.call(rbind, coverage), mapping = mapping)
}
