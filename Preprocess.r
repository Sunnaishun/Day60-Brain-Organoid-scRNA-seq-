#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(Seurat)
  library(SoupX)
  library(scDblFinder)
  library(Matrix)
  library(future)
  library(sctransform)
  library(SingleCellExperiment)
  library(celda)
})

set.seed(123)
future::plan("sequential")
options(future.globals.maxSize = 8 * 1024^3)

sample_dir <- Sys.getenv("SAMPLE_DIR", unset = file.path("data", "example_sample"))
raw_dir_name <- Sys.getenv("RAW_DIR_NAME", unset = "raw_cell_gene_matrix")
filtered_dir_name <- Sys.getenv("FILTERED_DIR_NAME", unset = "filtered_cell_gene_matrix")
out_dir <- Sys.getenv("OUT_DIR", unset = "results")

sample <- basename(normalizePath(sample_dir, mustWork = FALSE))
raw_dir <- file.path(sample_dir, raw_dir_name)
filt_dir <- file.path(sample_dir, filtered_dir_name)

dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
out_rds <- file.path(out_dir, paste0("seurat_list_", sample, ".rds"))

if (!dir.exists(sample_dir)) stop("Sample directory does not exist: ", sample_dir)
if (!dir.exists(raw_dir)) stop("Raw matrix directory does not exist: ", raw_dir)
if (!dir.exists(filt_dir)) stop("Filtered matrix directory does not exist: ", filt_dir)

cat("Sample directory:", sample_dir, "\n")
cat("Raw matrix directory:", raw_dir, "\n")
cat("Filtered matrix directory:", filt_dir, "\n")
cat("Output file:", out_rds, "\n")

seurat_list <- list()

cat("==========\nProcessing sample:", sample, "\n")

tod <- Read10X(data.dir = raw_dir)
toc <- Read10X(data.dir = filt_dir)

if (is.list(tod)) tod <- tod[[1]]
if (is.list(toc)) toc <- toc[[1]]

if (!inherits(tod, "dgCMatrix")) tod <- as(tod, "dgCMatrix")
if (!inherits(toc, "dgCMatrix")) toc <- as(toc, "dgCMatrix")

if (ncol(tod) == 0 || ncol(toc) == 0) {
  stop("Input matrix is empty. Please check the 10x files.")
}

cat("Raw droplets:", ncol(tod), "; filtered cells:", ncol(toc), "\n")

sc <- SoupChannel(tod = tod, toc = toc)
seurat_obj <- CreateSeuratObject(counts = toc, project = sample)

parts <- unlist(strsplit(sample, "[-_]"))
seurat_obj$orig.ident <- sample
seurat_obj$sample_id <- sample
seurat_obj$Days <- if (any(grepl("^D[0-9]+$", parts))) {
  parts[grep("^D[0-9]+$", parts)[1]]
} else {
  NA_character_
}
seurat_obj$Type <- if (length(parts) >= 2) parts[length(parts)] else NA_character_

seurat_obj <- NormalizeData(seurat_obj, verbose = FALSE) |>
  FindVariableFeatures(verbose = FALSE) |>
  ScaleData(verbose = FALSE) |>
  RunPCA(verbose = FALSE) |>
  FindNeighbors(dims = 1:10, verbose = FALSE) |>
  FindClusters(resolution = 0.4, verbose = FALSE)

clusters <- setNames(seurat_obj$seurat_clusters, colnames(seurat_obj))

sc <- setClusters(sc, clusters)
sc <- autoEstCont(sc)
cleaned_counts <- adjustCounts(sc)

common_cells <- intersect(colnames(seurat_obj), colnames(cleaned_counts))
if (length(common_cells) == 0) {
  stop("No shared cell barcodes between SoupX output and filtered matrix.")
}

seurat_obj <- subset(seurat_obj, cells = common_cells)
cleaned_counts <- cleaned_counts[, colnames(seurat_obj), drop = FALSE]
seurat_obj[["SoupX"]] <- CreateAssayObject(counts = cleaned_counts)

DefaultAssay(seurat_obj) <- "SoupX"
sce <- as.SingleCellExperiment(seurat_obj, assay = "SoupX")
sce <- celda::decontX(sce)

decontx_counts <- assays(sce)$decontXcounts
seurat_obj[["DecontX"]] <- CreateAssayObject(counts = decontx_counts)
DefaultAssay(seurat_obj) <- "DecontX"

decont_counts <- GetAssayData(seurat_obj, assay = "DecontX", layer = "counts")
seurat_obj$DecontX_nCount <- Matrix::colSums(decont_counts)
seurat_obj$DecontX_nFeature <- Matrix::colSums(decont_counts > 0)

seurat_obj[["percent.mt"]] <- PercentageFeatureSet(
  seurat_obj,
  pattern = "^MT-",
  assay = "DecontX"
)

seurat_obj[["percent.ribo"]] <- PercentageFeatureSet(
  seurat_obj,
  pattern = "^RPL|^RPS",
  assay = "DecontX"
)

genes <- rownames(seurat_obj)
hb_genes <- genes[grepl("^HB", genes) & !grepl("^HB[EPS]", genes)]

seurat_obj[["percent.hb"]] <- PercentageFeatureSet(
  seurat_obj,
  features = hb_genes,
  assay = "DecontX"
)

pre_qc_cells <- ncol(seurat_obj)

seurat_obj <- subset(
  seurat_obj,
  subset = DecontX_nFeature > 200 &
    DecontX_nFeature < 8000 &
    DecontX_nCount > 500 &
    DecontX_nCount < 50000 &
    percent.mt < 10 &
    percent.ribo < 20 &
    percent.ribo > 1
)

cat("Cells before QC:", pre_qc_cells, "; after QC:", ncol(seurat_obj), "\n")

sce <- as.SingleCellExperiment(seurat_obj, assay = "DecontX")
sce$orig.ident <- seurat_obj$orig.ident
sce <- scDblFinder(sce, samples = sce$orig.ident)

if (!"scDblFinder.class" %in% colnames(colData(sce))) {
  stop("scDblFinder output does not contain scDblFinder.class.")
}

seurat_obj$scDblFinder.class <- sce$scDblFinder.class
seurat_obj <- seurat_obj[, seurat_obj$scDblFinder.class == "singlet"]

cat("Cells after doublet removal:", ncol(seurat_obj), "\n")

gc()
future::plan("sequential")

seurat_obj <- SCTransform(
  seurat_obj,
  verbose = FALSE,
  conserve.memory = TRUE
)

seurat_list[[sample]] <- seurat_obj
saveRDS(seurat_list, out_rds)

cat("\nDone.\n")
cat("Saved:", out_rds, "\n")
cat("Final cell count:", ncol(seurat_obj), "\n")
cat("Assays:", paste(Assays(seurat_obj), collapse = ", "), "\n")
