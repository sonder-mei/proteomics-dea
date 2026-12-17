parse_args <- function(args) {
  options <- list(
    matrix = NULL, samples = NULL, contrasts = NULL, out = NULL,
    id_column = NULL, gene_column = NULL, accession_column = NULL,
    scale = "linear", normalization = "none", alpha = "0.05", min_log2fc = "1",
    term_map = NULL, go_db = NULL, go_keytype = NULL, min_term_size = "10"
  )
  required <- c("matrix", "samples", "contrasts", "out")
  if (length(args) %% 2L) stop("Supply a value for every option. See --help.", call. = FALSE)
  flags <- args[seq.int(1L, length(args), by = 2L)]
  keys <- gsub("-", "_", sub("^--", "", flags), fixed = TRUE)
  valid <- paste0("--", gsub("_", "-", names(options), fixed = TRUE))
  if (any(!flags %in% valid)) {
    stop("Unknown option: ", paste(setdiff(flags, valid), collapse = ", "), call. = FALSE)
  }
  if (anyDuplicated(flags)) stop("Options cannot be repeated.", call. = FALSE)
  values <- args[seq.int(2L, length(args), by = 2L)]
  if (any(!nzchar(values) | startsWith(values, "--"))) {
    stop("Supply a value for every option. See --help.", call. = FALSE)
  }
  options[keys] <- as.list(values)
  if (any(vapply(options[required], is.null, logical(1)))) {
    stop("--matrix, --samples, --contrasts and --out are required.", call. = FALSE)
  }
  if (is.null(options$go_db) && !is.null(options$go_keytype)) {
    stop("--go-keytype requires --go-db.", call. = FALSE)
  }
  if (!is.null(options$go_db)) {
    if (!grepl("^[A-Za-z][A-Za-z0-9.]*$", options$go_db)) {
      stop("--go-db must name an installed R annotation package.", call. = FALSE)
    }
    if (is.null(options$go_keytype)) options$go_keytype <- "SYMBOL"
  }
  options$scale <- match.arg(options$scale, c("linear", "log2"))
  options$normalization <- match.arg(options$normalization, c("none", "median-common"))
  for (key in c("alpha", "min_log2fc", "min_term_size")) {
    options[[key]] <- suppressWarnings(as.numeric(options[[key]]))
    if (!is.finite(options[[key]])) stop("Invalid number for ", key, call. = FALSE)
  }
  if (options$alpha <= 0 || options$alpha >= 1 || options$min_log2fc < 0 ||
      options$min_term_size < 1 || options$min_term_size %% 1 != 0) {
    stop("Use 0 < alpha < 1, min-log2fc >= 0 and a positive integer min-term-size.", call. = FALSE)
  }
  options
}

read_table <- function(path, required = character()) {
  if (!file.exists(path) || dir.exists(path)) stop("Input file not found: ", path, call. = FALSE)
  sep <- if (tolower(tools::file_ext(path)) == "csv") "," else "\t"
  table <- read.table(
    path, header = TRUE, sep = sep, quote = '"', comment.char = "", fill = FALSE,
    colClasses = "character", na.strings = character(), check.names = FALSE,
    row.names = NULL, fileEncoding = "UTF-8-BOM"
  )
  if (!nrow(table) || any(!nzchar(names(table))) || anyDuplicated(names(table))) {
    stop("Expected data rows and unique, nonempty headers in ", path, call. = FALSE)
  }
  missing <- setdiff(required, names(table))
  if (length(missing)) stop("Missing columns in ", path, ": ", paste(missing, collapse = ", "), call. = FALSE)
  table
}

check_fields <- function(table, fields, label) {
  if (any(vapply(table[fields], function(x) any(is.na(x) | !nzchar(trimws(x))), logical(1)))) {
    stop(label, " has empty required values.", call. = FALSE)
  }
}

read_samples <- function(path) {
  fields <- c("sample", "group", "matrix_column")
  samples <- read_table(path, fields)
  check_fields(samples, fields, "Sample sheet")
  if (anyDuplicated(samples$sample) || anyDuplicated(samples$matrix_column)) {
    stop("Sample IDs and matrix columns must each be unique.", call. = FALSE)
  }
  if (any(samples$sample %in% c("sample", "feature_id"))) {
    stop("Sample IDs 'sample' and 'feature_id' are reserved for output headers.", call. = FALSE)
  }
  if (!"pair" %in% names(samples)) samples$pair <- ""
  samples[c(fields, "pair")]
}

read_contrasts <- function(path, samples) {
  fields <- c("contrast", "numerator", "denominator", "design")
  contrasts <- read_table(path, fields)
  check_fields(contrasts, fields, "Contrast table")
  if (anyDuplicated(tolower(contrasts$contrast)) ||
      any(!grepl("^[A-Za-z0-9][A-Za-z0-9_-]*$", contrasts$contrast)) ||
      any(grepl("^(CON|PRN|AUX|NUL|COM[0-9]|LPT[0-9])$", contrasts$contrast, ignore.case = TRUE))) {
    stop("Use unique, portable contrast names with letters, digits, underscores or hyphens.", call. = FALSE)
  }
  if (any(!contrasts$design %in% c("paired", "unpaired")) ||
      any(contrasts$numerator == contrasts$denominator) ||
      !all(c(contrasts$numerator, contrasts$denominator) %in% samples$group)) {
    stop("Each contrast must specify paired or unpaired and two different known groups.", call. = FALSE)
  }
  if (!"min_observed" %in% names(contrasts)) contrasts$min_observed <- ""
  contrasts$min_observed[contrasts$min_observed == ""] <- NA_character_
  provided <- !is.na(contrasts$min_observed)
  minimum <- suppressWarnings(as.numeric(contrasts$min_observed))
  if (any(provided & (!is.finite(minimum) | minimum < 2 | minimum %% 1 != 0))) {
    stop("min_observed must be empty or an integer of at least 2.", call. = FALSE)
  }
  contrasts$min_observed <- minimum
  contrasts[c(fields, "min_observed")]
}

find_column <- function(table, option, known, flag, required = FALSE) {
  column <- if (is.null(option)) intersect(known, names(table)) else option
  if ((!length(column) && required) || (length(column) && !column[1L] %in% names(table))) {
    stop("Specify an existing matrix column with ", flag, ".", call. = FALSE)
  }
  head(column, 1L)
}

read_quantities <- function(config, samples) {
  table <- read_table(config$matrix, samples$matrix_column)
  id_col <- find_column(table, config$id_column, c("Protein.Group", "PG.ProteinAccessions", "Genes", "feature_id"), "--id-column", TRUE)
  gene_col <- find_column(table, config$gene_column, c("Genes", "PG.Genes", "gene_id"), "--gene-column")
  accession_col <- find_column(table, config$accession_column, c("Protein.Group", "PG.ProteinAccessions", "accessions"), "--accession-column")
  if (any(c(id_col, gene_col, accession_col) %in% samples$matrix_column)) {
    stop("Identifier or annotation columns cannot be sample abundance columns.", call. = FALSE)
  }
  feature <- trimws(table[[id_col]])
  if (any(is.na(feature) | !nzchar(feature)) || anyDuplicated(feature)) {
    stop("Use a matrix ID column with unique, nonempty feature identifiers.", call. = FALSE)
  }
  genes <- if (length(gene_col)) trimws(table[[gene_col]]) else rep("", nrow(table))
  accessions <- if (length(accession_col)) trimws(table[[accession_col]]) else rep("", nrow(table))
  exclude <- vapply(strsplit(accessions, ";", fixed = TRUE), function(tokens) {
    tokens <- trimws(tokens)
    tokens <- tokens[nzchar(tokens)]
    length(tokens) > 0L && all(grepl("^(REV__|CON__|DECOY_|cRAP-)", tokens, ignore.case = TRUE))
  }, logical(1))

  abundance <- lapply(samples$matrix_column, function(column) {
    values <- trimws(table[[column]])
    number <- suppressWarnings(as.numeric(values))
    missing <- is.na(values) | toupper(values) %in% c("", "NA", "N/A", "NAN", "NULL", "#N/A", "FILTERED")
    invalid <- is.na(number) & !missing
    if (any(invalid)) {
      stop("Non-numeric abundance in matrix column '", column, "' at data row ", which(invalid)[1L], ".", call. = FALSE)
    }
    number[!is.finite(number)] <- NA_real_
    if (config$scale == "linear") number[number <= 0] <- NA_real_
    number
  })
  quantity <- do.call(cbind, abundance)
  dimnames(quantity) <- list(feature, samples$sample)
  list(
    annotation = data.frame(feature_id = feature, gene_id = genes, accessions = accessions, excluded = exclude),
    quantity = quantity, id_column = id_col, gene_column = gene_col, accession_column = accession_col
  )
}

read_terms <- function(path) {
  fields <- c("collection", "term_id", "term_name", "gene_id")
  terms <- read_table(path, fields)[fields]
  terms[] <- lapply(terms, trimws)
  check_fields(terms, fields, "Term map")
  labels <- unique(terms[c("collection", "term_id", "term_name")])
  if (anyDuplicated(labels[c("collection", "term_id")])) {
    stop("A term ID must have one name per collection.", call. = FALSE)
  }
  unique(terms)
}
