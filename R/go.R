read_go_terms <- function(genes, package, keytype) {
  libraries <- unique(c("AnnotationDbi", "GO.db", package))
  installed <- vapply(libraries, requireNamespace, logical(1), quietly = TRUE)
  if (!all(installed)) {
    stop("GO enrichment needs these Bioconductor packages: ",
         paste(libraries[!installed], collapse = ", "), ". See README.md for installation.", call. = FALSE)
  }

  db <- getExportedValue(package, package)
  if (!inherits(db, "OrgDb")) stop("--go-db must name a Bioconductor OrgDb package.", call. = FALSE)
  if (!keytype %in% AnnotationDbi::keytypes(db) || grepl("^(GO|ONTOLOGY|EVIDENCE)", keytype)) {
    stop("Unsupported gene ID type '", keytype, "' for ", package, ".", call. = FALSE)
  }
  keys <- intersect(single_gene_ids(genes), AnnotationDbi::keys(db, keytype = keytype))
  if (!length(keys)) {
    stop("No input gene IDs matched ", package, " with key type ", keytype,
         ". Check --go-keytype and --gene-column.", call. = FALSE)
  }

  annotations <- suppressMessages(AnnotationDbi::select(db, keys, c("GOALL", "ONTOLOGYALL"), keytype))
  go_keys <- intersect(annotations$GOALL, AnnotationDbi::keys(GO.db::GO.db, keytype = "GOID"))
  if (!length(go_keys)) stop("No GO annotations found for the matched gene IDs.", call. = FALSE)
  labels <- suppressMessages(AnnotationDbi::select(GO.db::GO.db, go_keys, "TERM", "GOID"))
  keep <- annotations$ONTOLOGYALL %in% c("BP", "CC", "MF") & annotations$GOALL %in% labels$GOID
  annotations <- annotations[keep, , drop = FALSE]
  if (!nrow(annotations)) stop("No GO annotations found for the matched gene IDs.", call. = FALSE)
  terms <- data.frame(
    collection = paste0("GO_", annotations$ONTOLOGYALL),
    term_id = annotations$GOALL,
    term_name = labels$TERM[match(annotations$GOALL, labels$GOID)],
    gene_id = annotations[[keytype]]
  )
  terms <- terms[!is.na(terms$term_name) & nzchar(terms$term_name), , drop = FALSE]
  if (!nrow(terms)) stop("No named GO terms found for the matched gene IDs.", call. = FALSE)
  unique(terms)
}
