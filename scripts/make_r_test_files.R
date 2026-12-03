# Make the small R test files for reading Seurat / SingleCellExperiment objects (input formats step D).
# Tests only: the app never runs R. Input: 80 demo cells (PBMC3k) x 300 genes in tests/fixtures/r_objects/source/
# (written from data/pbmc3k.h5ad). Output: tests/fixtures/r_objects/*.rds and *.RData.
#
# Needs R with the packages Matrix, SeuratObject and SingleCellExperiment (made 2026-11-30 with R 4.6.0,
# SeuratObject 5.4.0, SingleCellExperiment 1.36.0). Run from the project folder:
#   Rscript scripts/make_r_test_files.R
suppressPackageStartupMessages({library(Matrix); library(SeuratObject); library(SingleCellExperiment)})
d <- "tests/fixtures/r_objects"
m <- as(readMM(file.path(d, "source", "counts.mtx")), "CsparseMatrix")
rownames(m) <- readLines(file.path(d, "source", "genes.txt"))
colnames(m) <- readLines(file.path(d, "source", "cells.txt"))
norm <- m; norm@x <- log1p(norm@x / rep(colSums(m), diff(m@p)) * 1e4)
group <- rep(c("a", "b"), length.out = ncol(m))

# Seurat v5 (Assay5): counts + data layers, a metadata column. Seurat renames genes with "_" to "-".
s5 <- suppressWarnings(CreateSeuratObject(counts = m, project = "demo"))
norm5 <- norm; rownames(norm5) <- rownames(s5)
LayerData(s5, "data") <- norm5
s5$group <- group
saveRDS(s5, file.path(d, "seurat_v5.rds"))

# Seurat v5 with counts and data split by sample (layers counts.a, counts.b, data.a, data.b).
split5 <- s5
split5[["RNA"]] <- split(split5[["RNA"]], f = split5$group)
saveRDS(split5, file.path(d, "seurat_v5_split.rds"))

# Seurat v5 holding only normalized values (no counts layer).
only <- CreateSeuratObject(CreateAssay5Object(data = norm5), project = "demo")
saveRDS(only, file.path(d, "seurat_v5_data_only.rds"))

# Seurat v4-style assay (Assay): counts + data slots.
options(Seurat.object.assay.version = "v3")
s3 <- suppressWarnings(CreateSeuratObject(counts = m, project = "demo"))
s3 <- SetAssayData(s3, layer = "data", new.data = norm5)
saveRDS(s3, file.path(d, "seurat_v3.rds"))

# SingleCellExperiment: sparse, and dense (base R matrices), with a cell column.
sce <- SingleCellExperiment(assays = list(counts = m, logcounts = norm), colData = DataFrame(group = group))
saveRDS(sce, file.path(d, "sce.rds"))
dense <- SingleCellExperiment(assays = list(counts = as.matrix(m)))
saveRDS(dense, file.path(d, "sce_dense.rds"))

# .RData files: one single-cell object, and two (which the app asks to save separately).
save(s5, file = file.path(d, "one_object.RData"))
save(s5, sce, file = file.path(d, "two_objects.RData"))

# Not single-cell data.
saveRDS(data.frame(x = 1:3), file.path(d, "not_single_cell.rds"))
cat("Done\n")
