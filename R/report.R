write_tsv <- function(x, path) {
  write.table(x, path, sep = "\t", row.names = FALSE, na = "", quote = TRUE,
              qmethod = "double", fileEncoding = "UTF-8")
}

write_qc <- function(destination, input, data, samples) {
  dir.create(destination)
  included <- !input$annotation$excluded
  logq <- data$logq[included, , drop = FALSE]
  normalized <- data$normalized[included, , drop = FALSE]
  observed <- is.finite(logq)
  qc <- data.frame(samples[c("sample", "group", "pair")], detected = colSums(observed),
                   missing_fraction = colMeans(!observed), median_log2 = apply(logq, 2L, median, na.rm = TRUE),
                   log2_offset = unname(data$offsets))
  write_tsv(qc, file.path(destination, "samples.tsv"))
  correlations <- suppressWarnings(cor(normalized, use = "pairwise.complete.obs"))
  write_tsv(data.frame(sample = samples$sample, correlations, check.names = FALSE),
            file.path(destination, "correlation.tsv"))
  write_tsv(data.frame(sample = samples$sample, crossprod(observed * 1), check.names = FALSE),
            file.path(destination, "correlation_shared_features.tsv"))

  complete <- data$normalized[data$common, , drop = FALSE]
  variable <- if (nrow(complete)) apply(complete, 1L, var) > 0 else logical()
  status <- "Fewer than two variable features quantified across all samples."
  if (sum(variable) >= 2L) {
    pc <- prcomp(t(complete[variable, , drop = FALSE]), center = TRUE, scale. = FALSE)
    scores <- data.frame(samples[c("sample", "group")], pc$x, check.names = FALSE)
    fraction <- pc$sdev^2 / sum(pc$sdev^2)
    write_tsv(scores, file.path(destination, "pca_scores.tsv"))
    write_tsv(data.frame(component = colnames(pc$x), variance_fraction = fraction),
              file.path(destination, "pca_variance.tsv"))
    plot_pca(scores, fraction, file.path(destination, "pca.pdf"))
    status <- "Completed."
  }
  write_tsv(data.frame(complete_features = nrow(complete), variable_features = sum(variable), pca_status = status),
            file.path(destination, "pca_status.tsv"))
}

plot_pca <- function(scores, fractions, path) {
  group <- factor(scores$group)
  colors <- grDevices::hcl.colors(nlevels(group), "Dark 3")
  grDevices::pdf(path, width = 7, height = 5.5)
  on.exit(grDevices::dev.off())
  plot(scores$PC1, scores$PC2, pch = 19, col = colors[group],
       xlab = sprintf("PC1 (%.1f%%)", 100 * fractions[1L]),
       ylab = sprintf("PC2 (%.1f%%)", 100 * fractions[2L]),
       main = "PCA of complete log2 abundances")
  legend("topright", legend = levels(group), col = colors, pch = 19, bty = "n")
}

plot_volcano <- function(result, spec, config, path) {
  tested <- result[result$tested, ]
  grDevices::pdf(path, width = 7, height = 5.5)
  on.exit(grDevices::dev.off())
  heading <- paste(spec$numerator, "vs", spec$denominator)
  if (!nrow(tested)) {
    plot.new()
    title(main = heading)
    text(0.5, 0.5, "No features passed the minimum observation filter.")
    return(invisible(NULL))
  }
  colors <- ifelse(tested$significant & tested$direction == "up", "#AD3D49",
                   ifelse(tested$significant & tested$direction == "down", "#245B9E", "#79808A"))
  y <- -log10(pmax(tested$p_adjusted, .Machine$double.xmin))
  threshold <- -log10(config$alpha)
  plot(tested$log2FC, y, pch = 19, cex = 0.6, col = colors,
       xlim = range(c(tested$log2FC, -config$min_log2fc, config$min_log2fc)),
       ylim = c(0, max(y, threshold)), xlab = "log2 fold change",
       ylab = "-log10 BH-adjusted P", main = heading)
  abline(h = threshold, v = c(-config$min_log2fc, config$min_log2fc), lty = 2, col = "gray45")
  legend("topright", legend = c("Up", "Down", "Below threshold"),
         col = c("#AD3D49", "#245B9E", "#79808A"), pch = 19, bty = "n")
}

write_run <- function(stage, config, input, data, samples, contrasts, terms) {
  analyses <- lapply(seq_len(nrow(contrasts)), function(i) {
    analyze_contrast(data$normalized, input$annotation, samples, contrasts[i, ])
  })
  analyses <- mark_significance(analyses, config)
  write_tsv(samples, file.path(stage, "sample_sheet.tsv"))
  contrasts$min_observed <- vapply(analyses, function(x) x$min_observed, numeric(1))
  write_tsv(contrasts, file.path(stage, "contrast_design.tsv"))
  write_tsv(data.frame(input$annotation["feature_id"], data$normalized, check.names = FALSE),
            file.path(stage, "normalized_log2.tsv"))
  write_qc(file.path(stage, "qc"), input, data, samples)

  counts <- lapply(seq_len(nrow(contrasts)), function(i) {
    spec <- contrasts[i, ]
    result <- analyses[[i]]$results
    destination <- file.path(stage, "contrasts", spec$contrast)
    dir.create(destination, recursive = TRUE)
    write_tsv(analyses[[i]]$samples, file.path(destination, "samples.tsv"))
    write_tsv(result, file.path(destination, "all_features.tsv"))
    write_tsv(result[result$significant, ], file.path(destination, "significant.tsv"))
    write_tsv(result[result$raw_p_candidate, ], file.path(destination, "candidates_raw_p.tsv"))
    plot_volcano(result, spec, config, file.path(destination, "volcano.pdf"))
    if (!is.null(terms)) {
      enrichment <- enrich_terms(result, terms, config)
      write_tsv(enrichment$tables, file.path(destination, "enrichment.tsv"))
      write_tsv(enrichment$coverage, file.path(destination, "enrichment_coverage.tsv"))
      write_tsv(enrichment$mapping, file.path(destination, "enrichment_gene_mapping.tsv"))
    }
    data.frame(contrast = spec$contrast, design = spec$design, tested = sum(result$tested),
               up = sum(result$significant & result$direction == "up"),
               down = sum(result$significant & result$direction == "down"),
               exploratory_candidates = sum(result$raw_p_candidate))
  })
  write_tsv(do.call(rbind, counts), file.path(stage, "summary.tsv"))

  paths <- unlist(config[c("matrix", "samples", "contrasts", "term_map")], use.names = TRUE)
  write_tsv(data.frame(input = names(paths), file = basename(paths), md5 = unname(tools::md5sum(paths))),
            file.path(stage, "input_checksums.tsv"))
  settings <- c(config[c("scale", "normalization", "alpha", "min_log2fc", "min_term_size", "go_db", "go_keytype")],
                input[c("id_column", "gene_column", "accession_column")])
  write_tsv(data.frame(setting = names(settings), value = vapply(settings, paste, character(1), collapse = "")),
            file.path(stage, "settings.tsv"))
  capture.output(sessionInfo(), file = file.path(stage, "sessionInfo.txt"))
  print(do.call(rbind, counts), row.names = FALSE)
}
