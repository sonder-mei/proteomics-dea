script <- sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE))
root <- dirname(normalizePath(script, mustWork = TRUE))
for (name in c("inputs.R", "analysis.R", "go.R", "report.R")) {
  source(file.path(root, "R", name), encoding = "UTF-8")
}

main <- function(args) {
  if (!length(args) || identical(args, "--help")) {
    cat(paste0(
      "Usage: Rscript --vanilla run.R --matrix FILE --samples FILE ",
      "--contrasts FILE --out NEW_DIRECTORY\n",
      "Optional: --id-column NAME --gene-column NAME --accession-column NAME\n",
      "          --scale linear|log2 --normalization none|median-common\n",
      "          --alpha 0.05 --min-log2fc 1 --min-term-size 10\n",
      "Enrichment: --go-db ORGDB_PACKAGE [--go-keytype SYMBOL]\n",
      "            --term-map FILE (custom collections, alone or with GO)\n"
    ))
    return(invisible(NULL))
  }

  config <- parse_args(args)
  for (package in c("limma", "statmod")) {
    if (!requireNamespace(package, quietly = TRUE)) {
      stop("Missing R package '", package, "'. See README.md for installation.", call. = FALSE)
    }
  }
  samples <- read_samples(config$samples)
  contrasts <- read_contrasts(config$contrasts, samples)
  input <- read_quantities(config, samples)
  if ((!is.null(config$term_map) || !is.null(config$go_db)) && !length(input$gene_column)) {
    stop("Enrichment requires a gene identifier column. Use --gene-column.", call. = FALSE)
  }
  data <- normalize_quantities(input, config)

  # Publish a complete run only after all outputs have been written.
  if (file.exists(config$out) || dir.exists(config$out)) {
    stop("Output already exists. Choose a new directory: ", config$out, call. = FALSE)
  }
  terms <- if (!is.null(config$term_map)) read_terms(config$term_map)
  if (!is.null(config$go_db)) {
    go <- read_go_terms(input$annotation$gene_id[!input$annotation$excluded], config$go_db, config$go_keytype)
    if (length(intersect(go$collection, terms$collection))) {
      stop("Give --term-map collections different names from the package-backed GO collections.", call. = FALSE)
    }
    terms <- rbind(go, terms)
  }
  dir.create(dirname(config$out), recursive = TRUE, showWarnings = FALSE)
  stage <- tempfile(".proteomics-dea-", tmpdir = dirname(config$out))
  if (!dir.create(stage)) stop("Cannot create a staging directory.", call. = FALSE)
  on.exit(unlink(stage, recursive = TRUE), add = TRUE)

  write_run(stage, config, input, data, samples, contrasts, terms)
  if (file.exists(config$out) || !file.rename(stage, config$out)) {
    stop("Cannot publish results to ", config$out, call. = FALSE)
  }
  message("Finished: ", normalizePath(config$out))
}

tryCatch(main(commandArgs(trailingOnly = TRUE)), error = function(error) {
  message("Error: ", conditionMessage(error))
  quit(status = 1L)
})
