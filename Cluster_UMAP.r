#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(Seurat)
  library(future)
})

set.seed(123)
future::plan("sequential")
options(future.globals.maxSize = 8 * 1024^3)

input_rds <- Sys.getenv(
  "SEURAT_RDS",
  unset = file.path("results", "seurat_list_example_sample.rds")
)
sample_id <- Sys.getenv("SAMPLE_ID", unset = "")
out_dir <- Sys.getenv("OUT_DIR", unset = file.path("results", "cluster_umap"))

dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

load_one_seurat_object <- function(rds_path, sample_id = "") {
  if (!file.exists(rds_path)) stop("RDS file does not exist: ", rds_path)

  obj <- readRDS(rds_path)

  if (inherits(obj, "Seurat")) {
    return(obj)
  }

  if (!is.list(obj)) {
    stop("Input RDS is neither a Seurat object nor a list of Seurat objects.")
  }

  if (nzchar(sample_id)) {
    if (!sample_id %in% names(obj)) {
      stop(
        "Sample ID not found: ", sample_id,
        "\nAvailable sample IDs: ", paste(names(obj), collapse = ", ")
      )
    }
    return(obj[[sample_id]])
  }

  if (length(obj) != 1) {
    stop(
      "Input RDS contains multiple Seurat objects. Set SAMPLE_ID.",
      "\nAvailable sample IDs: ", paste(names(obj), collapse = ", ")
    )
  }

  obj[[1]]
}

set_analysis_assay <- function(obj) {
  if ("DecontX" %in% Assays(obj)) {
    DefaultAssay(obj) <- "DecontX"
  } else {
    DefaultAssay(obj) <- "RNA"
  }
  obj
}

cat("Loading Seurat object:", input_rds, "\n")
seurat_obj <- load_one_seurat_object(input_rds, sample_id = sample_id)
seurat_obj <- set_analysis_assay(seurat_obj)

cat("Default assay:", DefaultAssay(seurat_obj), "\n")
cat("Cells:", ncol(seurat_obj), "\n")

seurat_obj <- SCTransform(
  seurat_obj,
  verbose = FALSE,
  conserve.memory = TRUE
)

seurat_obj <- RunPCA(seurat_obj, npcs = 50, verbose = FALSE)
seurat_obj <- FindNeighbors(seurat_obj, reduction = "pca", dims = 1:30, verbose = FALSE)
seurat_obj <- FindClusters(seurat_obj, resolution = 0.6, verbose = FALSE)
seurat_obj <- RunUMAP(
  seurat_obj,
  reduction = "pca",
  dims = 1:30,
  seed.use = 123,
  verbose = FALSE,
  n.neighbors = 50,
  min.dist = 0.2
)

out_rds <- file.path(out_dir, "seurat_sct_clustered_umap.rds")
saveRDS(seurat_obj, out_rds)

cat("\nDone.\n")
cat("Saved object:", out_rds, "\n")
cat("Output directory:", normalizePath(out_dir), "\n")
