# ====================================================================
# TOR 1 — PRZEKLASTROWANIE przy drobniejszej rozdzielczości
# ====================================================================
# Po co: BANKSY res=0.1 (9 klastrów) jest ZA GRUBE — klaster 2 zlepia
#        stromę + immune + mezenchymę, a CSC/EMT nie tworzą klastrów.
#        Tu przeklastrujemy DROBNIEJ na GOTOWYM obiekcie (bez liczenia
#        integracji od nowa — ona już jest w obiekcie!). To minuty, nie dni.
#
# Wejście:  banksy-harmony.rds (4.46 GB)  [od bioinformatyczki]
# Wyjście:  object_reclustered.rds + CSV markerów + wykresy przestrzenne
#
# URUCHOMIENIE na Eagle (węzeł z >=64 GB RAM):
#   srun --mem=64G --time=3:00:00 --pty bash
#   module load R/...   (gdy Seurat już zainstalowany)
#   Rscript tor1_przeklastrowanie.R 2>&1 | tee tor1_log.txt
# ====================================================================

suppressPackageStartupMessages({
  library(Seurat)
  library(dplyr)
  library(ggplot2)
})
options(future.globals.maxSize = 9e+10)

# --- DOSTOSUJ ŚCIEŻKĘ ---
base <- "/mnt/storage_3/home/zjanna/pl0485-03/scratch/spatial/tarczyca/visium_hd_dane"
ia   <- file.path(base, "initial_analysis-files")
out  <- file.path(base, "WYNIKI")
dir.create(out, showWarnings = FALSE)

cat("\n===== TOR 1: wczytuję banksy-harmony.rds =====\n")
seu <- readRDS(file.path(ia, "banksy-harmony.rds"))
print(seu)

# --------------------------------------------------------------------
# 1. Przebudowa grafu sąsiadów na WIĘKSZEJ liczbie wymiarów
# --------------------------------------------------------------------
# Bioinformatyczka użyła harmony dims=1:10. Dla drobniejszej struktury
# (rzadkie subpopulacje) bierzemy więcej wymiarów — 1:20.
# Klastrujemy na embeddingu 'harmony' (zintegrowanym), który JUŻ jest w obiekcie.
DefaultAssay(seu) <- "BANKSY"
cat("\nReductions w obiekcie:", paste(Reductions(seu), collapse = ", "), "\n")

seu <- FindNeighbors(seu, reduction = "harmony", dims = 1:20, verbose = FALSE)

# --------------------------------------------------------------------
# 2. Klastrowanie przy kilku rozdzielczościach (porównamy)
# --------------------------------------------------------------------
# Wyższy res = więcej, drobniejszych klastrów. Testujemy 0.3 / 0.5 / 0.8.
for (res in c(0.3, 0.5, 0.8)) {
  col <- paste0("banksy_res", res)
  seu <- FindClusters(seu, resolution = res, cluster.name = col,
                      algorithm = 1, random.seed = 42, verbose = FALSE)
  n <- length(unique(seu@meta.data[[col]]))
  cat("  res =", res, "->", n, "klastrów\n")
}

# --------------------------------------------------------------------
# 3. Wybór rozdzielczości do dalszej pracy (domyślnie 0.5 — można zmienić)
# --------------------------------------------------------------------
sel <- "banksy_res0.5"
Idents(seu) <- sel
cat("\nWybrana rozdzielczość:", sel, "\n")
cat("Klastry x próbka:\n")
print(table(seu@meta.data[[sel]], seu$sample_id))

# --------------------------------------------------------------------
# 4. Markery NA EKSPRESJI (Spatial.008um), nie na BANKSY
# --------------------------------------------------------------------
# WAŻNE: markery liczymy na prawdziwej ekspresji genów (assay Spatial.008um),
# nie na przekształconym BANKSY — inaczej "geny" nie będą interpretowalne.
DefaultAssay(seu) <- "Spatial.008um"
# upewnij się, że warstwy połączone (Seurat v5)
seu[["Spatial.008um"]] <- JoinLayers(seu[["Spatial.008um"]])

cat("\nLiczę markery (FindAllMarkers) — to może potrwać kilkanaście minut...\n")
markers <- FindAllMarkers(seu, only.pos = TRUE,
                          min.pct = 0.1, logfc.threshold = 0.25, verbose = FALSE)
write.csv(markers, file.path(out, paste0("markery_", sel, ".csv")), row.names = FALSE)
cat("Zapisano markery:", paste0("markery_", sel, ".csv"), "\n")

# Top 10 na klaster — szybki podgląd
top10 <- markers %>%
  filter(p_val_adj < 0.05) %>%
  group_by(cluster) %>%
  arrange(desc(avg_log2FC), .by_group = TRUE) %>%
  slice_head(n = 10) %>%
  summarise(top = paste(gene, collapse = ", "), .groups = "drop")
cat("\n=== TOP 10 markerów na klaster (", sel, ") ===\n")
print(as.data.frame(top10), row.names = FALSE)

# --------------------------------------------------------------------
# 5. Klastry przestrzennie — osobno każda próbka
# --------------------------------------------------------------------
for (im in Images(seu)) {
  p <- SpatialDimPlot(seu, group.by = sel, label = TRUE, repel = TRUE,
                      label.size = 3, images = im)
  ggsave(file.path(out, paste0("klastry_", sel, "_", im, ".png")),
         p, width = 9, height = 8)
  cat("Zapisano spatial:", im, "\n")
}

# --------------------------------------------------------------------
# 6. Zapis obiektu — wejście dla TORU 2 (scoring sygnatur)
# --------------------------------------------------------------------
saveRDS(seu, file.path(out, "object_reclustered.rds"))
cat("\n===== TOR 1 ZAKOŃCZONY — zapisano object_reclustered.rds =====\n")
