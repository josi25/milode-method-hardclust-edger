# Main functions for the OmniBenchmark module

#' Process data using parsed command-line arguments
#'
#' @param args Parsed arguments containing:
#'   - output_dir: Output directory path
#'   - name: Module name
#'   - data_sce: Input files for data.sce (CLI: --data.sce)
#'
#' @note Input IDs with dots (e.g., 'data.raw') are converted to underscores
#'   in R variable names (e.g., 'data_raw') but preserve dots in CLI args.
#'   
suppressPackageStartupMessages({
  library(SingleCellExperiment)
  library(bluster)
  library(edgeR)
  library(scuttle)
})

# Assign each cell to one cluster (Louvain on a kNN graph of the embedding)
run_clustering <- function(sce, k = 20) {
  set.seed(32)
  clusters <- bluster::clusterRows(
    reducedDim(sce, "embedding"),
    BLUSPARAM = bluster::NNGraphParam(k = k, cluster.fun = "louvain")
  )
  factor(clusters)
}

# One pseudobulk sample per sample x cluster
run_pseudobulk <- function(sce) {
  pb <- scuttle::aggregateAcrossCells(
    sce,
    ids = DataFrame(sample = sce$sample, cluster = sce$cluster),
    use.assay.type = "counts"
  )
  metadata <- data.frame(
    sample = factor(pb$sample),
    condition = factor(as.character(pb$condition), levels = c("reference", "query")),
    cluster = factor(pb$cluster),
    ncells = pb$ncells
  )
  list(counts_pb = assay(pb, "counts"), metadata = metadata)
}

# edgeR per cluster, BH correction across all tests
run_edger <- function(pb, min_cells = 10, min_reps = 3) {
  counts_pb <- pb$counts_pb
  metadata <- pb$metadata
  results_list <- list()
  
  for (cl in levels(metadata$cluster)) {
    idx <- metadata$cluster == cl & metadata$ncells >= min_cells
    metadata_subset <- metadata[idx, , drop = FALSE]
    counts_subset <- counts_pb[, idx, drop = FALSE]
    
    if (any(table(metadata_subset$condition) < min_reps)) next
    
    y <- DGEList(counts = counts_subset)
    design <- model.matrix(~ condition, data = metadata_subset)
    keep <- filterByExpr(y, design = design)
    y <- y[keep, , keep.lib.sizes = FALSE]
    
    y <- normLibSizes(y)
    fit <- glmQLFit(y, design, robust = TRUE)
    qlf <- glmQLFTest(fit, coef = "conditionquery")
    
    results <- topTags(qlf, n = Inf)$table
    results$gene <- rownames(results)
    results$cluster <- cl
    results_list[[cl]] <- results
  }
  
  if (length(results_list) == 0) return(NULL)
  
  all_results <- do.call(rbind, results_list)
  all_results$FDR_global <- p.adjust(all_results$PValue, method = "BH")
  all_results
}

# One row per gene: smallest FDR_global across clusters (NA = never tested)
summarise_genes <- function(all_results, genes) {
  padj <- rep(NA_real_, length(genes))
  if (!is.null(all_results)) {
    min_fdr <- tapply(all_results$FDR_global, all_results$gene, min)
    padj <- unname(min_fdr[genes])
  }
  score <- -log10(pmax(padj, .Machine$double.xmin))
  
  data.frame(gene = genes, padj = padj, tested = !is.na(padj), score = score)
}

# Called by run.R
process_data <- function(args) {
  dir.create(args$output_dir, recursive = TRUE, showWarnings = FALSE)
  
  sce <- readRDS(args$data_sce)
  sce$cluster <- run_clustering(sce, k = args$k)
  res <- run_edger(run_pseudobulk(sce),
                   min_cells = args$min_cells, min_reps = args$min_reps)
  de_genes <- summarise_genes(res, rownames(sce))
  
  outputs <- as.character(unlist(args$output))
  outputs <- outputs[!is.na(outputs) & nzchar(outputs)]
  if (length(outputs) > 0) {
    output <- outputs[startsWith(outputs, "methods.de_genes=")]
    stopifnot(length(output) == 1)
    output_file <- sub("^methods\\.de_genes=", "", output)
  } else {
    output_file <- file.path(
      args$output_dir,
      paste0(args$name, ".de_genes.tsv")
    )
  }

  dir.create(dirname(output_file), recursive = TRUE, showWarnings = FALSE)

  write.table(
    de_genes,
    file = output_file,
    sep = "\t",
    quote = FALSE,
    row.names = FALSE
  )
}
