#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(Seurat)
  library(ggplot2)
  library(dplyr)
  library(scales)
  library(grid)
})

input_rds <- Sys.getenv(
  "SEURAT_RDS",
  unset = file.path("results", "cluster_umap", "seurat_sct_clustered_umap.rds")
)
sample_id <- Sys.getenv("SAMPLE_ID", unset = "")
celltype_col <- Sys.getenv("CELLTYPE_COLUMN", unset = "celltype_final")
out_dir <- Sys.getenv("OUT_DIR", unset = file.path("figures", "umap_composition"))
prefix <- Sys.getenv("OUTPUT_PREFIX", unset = "")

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

standardize_celltype <- function(x) {
  x <- gsub("⁺", "+", as.character(x), fixed = TRUE)
  x <- trimws(x)

  case_when(
    x %in% c("RG", "Radial glia cells") ~ "Radial glia cells",
    x %in% c("NPC", "Neural progenitor cells") ~ "Neural progenitor cells",
    x %in% c("IPCs", "Intermediate progenitor cells") ~ "Intermediate progenitor cells",
    x %in% c("AST", "Astrocytes") ~ "Astrocytes",
    x %in% c("CP", "Choroid plexus") ~ "Choroid plexus",
    x %in% c("INH", "Inhibitory neurons") ~ "Inhibitory neurons",
    x == "Immature neurons" ~ "Immature neurons",
    grepl("SLC17A6", x) ~ "SLC17A6+ excitatory neurons",
    grepl("SLC17A7", x) ~ "SLC17A7+ excitatory neurons",
    TRUE ~ x
  )
}

save_figure <- function(plot, filename, width_mm, height_mm, dpi = 600) {
  ggsave(
    paste0(filename, ".pdf"),
    plot,
    width = width_mm / 25.4,
    height = height_mm / 25.4,
    device = cairo_pdf,
    bg = "white"
  )
  ggsave(
    paste0(filename, ".png"),
    plot,
    width = width_mm / 25.4,
    height = height_mm / 25.4,
    dpi = dpi,
    bg = "white"
  )
}

celltype_order <- c(
  "Radial glia cells",
  "Neural progenitor cells",
  "Intermediate progenitor cells",
  "Astrocytes",
  "Choroid plexus",
  "Immature neurons",
  "Inhibitory neurons",
  "SLC17A6+ excitatory neurons",
  "SLC17A7+ excitatory neurons"
)

celltype_colors <- c(
  "Radial glia cells" = "#55AFC0",
  "Neural progenitor cells" = "#D6545A",
  "Intermediate progenitor cells" = "#C9B7D9",
  "Astrocytes" = "#7A5FA3",
  "Choroid plexus" = "#F29A96",
  "Immature neurons" = "#E1923A",
  "Inhibitory neurons" = "#2B78B8",
  "SLC17A6+ excitatory neurons" = "#77AA5E",
  "SLC17A7+ excitatory neurons" = "#BFDDB7"
)

celltype_labels <- c(
  "Radial glia cells" = "Radial glia cells",
  "Neural progenitor cells" = "Neural progenitor cells",
  "Intermediate progenitor cells" = "Intermediate progenitor cells",
  "Astrocytes" = "Astrocytes",
  "Choroid plexus" = "Choroid plexus",
  "Immature neurons" = "Immature neurons",
  "Inhibitory neurons" = "Inhibitory neurons",
  "SLC17A6+ excitatory neurons" = "SLC17A6⁺ excitatory neurons",
  "SLC17A7+ excitatory neurons" = "SLC17A7⁺ excitatory neurons"
)

seurat_obj <- load_one_seurat_object(input_rds, sample_id = sample_id)

if (!"umap" %in% names(seurat_obj@reductions)) {
  stop("The Seurat object does not contain a UMAP reduction.")
}
if (!celltype_col %in% colnames(seurat_obj@meta.data)) {
  stop("Metadata column not found: ", celltype_col)
}

if (!nzchar(prefix)) {
  prefix <- tools::file_path_sans_ext(basename(input_rds))
}

celltype <- standardize_celltype(seurat_obj@meta.data[[celltype_col]])
unmapped <- setdiff(unique(na.omit(celltype)), celltype_order)
if (length(unmapped) > 0) {
  stop("Unmapped cell types: ", paste(unmapped, collapse = ", "))
}

umap_embedding <- Embeddings(seurat_obj, "umap")
plot_data <- data.frame(
  celltype = factor(celltype, levels = celltype_order),
  UMAP_1 = umap_embedding[, 1],
  UMAP_2 = umap_embedding[, 2]
) |>
  filter(!is.na(celltype))

present_celltypes <- celltype_order[celltype_order %in% as.character(plot_data$celltype)]

umap_x <- range(plot_data$UMAP_1, na.rm = TRUE)
umap_y <- range(plot_data$UMAP_2, na.rm = TRUE)
umap_dx <- diff(umap_x)
umap_dy <- diff(umap_y)

axis_x0 <- umap_x[1] + 0.075 * umap_dx
axis_y0 <- umap_y[1] + 0.095 * umap_dy
axis_lx <- 0.105 * umap_dx
axis_ly <- 0.125 * umap_dy

umap_plot <- ggplot(plot_data, aes(UMAP_1, UMAP_2, colour = celltype)) +
  geom_point(size = 0.22, alpha = 0.92, stroke = 0) +
  scale_colour_manual(
    values = celltype_colors[present_celltypes],
    breaks = present_celltypes,
    labels = celltype_labels[present_celltypes],
    drop = TRUE
  ) +
  coord_fixed(clip = "off") +
  guides(
    colour = guide_legend(
      title = NULL,
      override.aes = list(size = 2.45, alpha = 1),
      keyheight = unit(2.9, "mm"),
      keywidth = unit(2.9, "mm")
    )
  ) +
  theme_void(base_size = 7, base_family = "Arial") +
  theme(
    legend.position = "right",
    legend.text = element_text(size = 5.3, colour = "black"),
    legend.key.size = unit(3.0, "mm"),
    legend.spacing.y = unit(0, "mm"),
    legend.box.margin = margin(0, 0, 0, 1),
    plot.margin = margin(2, 1, 2, 2),
    plot.background = element_rect(fill = "white", colour = NA)
  ) +
  geom_segment(
    aes(x = axis_x0, y = axis_y0, xend = axis_x0 + axis_lx, yend = axis_y0),
    inherit.aes = FALSE,
    linewidth = 0.24,
    lineend = "butt",
    colour = "black",
    arrow = arrow(type = "closed", length = unit(0.65, "mm"))
  ) +
  geom_segment(
    aes(x = axis_x0, y = axis_y0, xend = axis_x0, yend = axis_y0 + axis_ly),
    inherit.aes = FALSE,
    linewidth = 0.24,
    lineend = "butt",
    colour = "black",
    arrow = arrow(type = "closed", length = unit(0.65, "mm"))
  ) +
  annotate(
    "text",
    x = axis_x0 + 0.52 * axis_lx,
    y = axis_y0 - 0.035 * umap_dy,
    label = "Umap_1",
    hjust = 0.5,
    vjust = 1,
    size = 1.80,
    colour = "black",
    family = "Arial"
  ) +
  annotate(
    "text",
    x = axis_x0 - 0.030 * umap_dx,
    y = axis_y0 + 0.55 * axis_ly,
    label = "Umap_2",
    angle = 90,
    hjust = 0.5,
    vjust = 0.5,
    size = 1.80,
    colour = "black",
    family = "Arial"
  )

composition_data <- plot_data |>
  count(celltype, name = "n") |>
  arrange(factor(celltype, levels = celltype_order)) |>
  mutate(
    prop = n / sum(n),
    xmax = cumsum(prop),
    xmin = lag(xmax, default = 0)
  )

composition_plot <- ggplot(composition_data) +
  geom_rect(
    aes(xmin = xmin, xmax = xmax, ymin = 0.44, ymax = 0.56, fill = celltype),
    colour = NA
  ) +
  scale_fill_manual(
    values = celltype_colors[present_celltypes],
    breaks = present_celltypes,
    labels = celltype_labels[present_celltypes],
    drop = TRUE
  ) +
  scale_x_continuous(
    labels = percent_format(accuracy = 1),
    breaks = c(0, 0.25, 0.5, 0.75, 1),
    limits = c(-0.035, 1.035),
    expand = c(0, 0)
  ) +
  scale_y_continuous(
    breaks = 0.5,
    labels = Sys.getenv("SAMPLE_LABEL", unset = "Sample"),
    limits = c(0.38, 0.62),
    expand = c(0, 0)
  ) +
  labs(x = "Cell Proportion", y = NULL, fill = "Cell types") +
  theme_classic(base_size = 7, base_family = "Arial") +
  theme(
    aspect.ratio = 0.22,
    panel.border = element_rect(colour = "black", fill = NA, linewidth = 0.28),
    axis.line = element_blank(),
    axis.ticks.y = element_blank(),
    axis.ticks.x = element_line(linewidth = 0.25),
    axis.text = element_text(size = 6.0, colour = "black"),
    axis.title.x = element_text(size = 6.7, colour = "black"),
    legend.position = "right",
    legend.title = element_text(size = 6.5),
    legend.text = element_text(size = 5.8),
    legend.key.size = unit(3.0, "mm"),
    legend.spacing.y = unit(0.05, "mm"),
    plot.margin = margin(1, 2, 1, 1),
    plot.background = element_rect(fill = "white", colour = NA)
  )

umap_file <- file.path(out_dir, paste0(prefix, "_umap_celltype"))
composition_file <- file.path(out_dir, paste0(prefix, "_celltype_composition"))

save_figure(umap_plot, umap_file, 96, 74)
save_figure(composition_plot, composition_file, 105, 48)

cat("Done.\n")
cat("Output directory:", normalizePath(out_dir), "\n")
cat("Cell type distribution:\n")
print(table(plot_data$celltype))
