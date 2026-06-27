# ====================================================================
# AUDYT analizy PDTC tarczyca — ocena pracy bioinformatyczki
# ====================================================================
# Cel: zdecydować na FAKTACH czy budujemy na banksy-harmony.rds,
#      czy coś wymaga poprawy (zwłaszcza próg filtrowania i rozdzielczość).
#
# JAK URUCHOMIĆ NA EAGLE (węzeł obliczeniowy z dużą pamięcią):
#   srun --mem=64G --time=2:00:00 --pty bash      # interaktywna sesja
#   module avail R                                 # sprawdź dostępne wersje R
#   module load R/4.5.x                            # załaduj R (dopasuj wersję)
#   Rscript audyt_tarczyca.R 2>&1 | tee audyt_log.txt   # batch + log
# albo wklejaj sekcjami w R, jeśli wolisz interaktywnie.
#
# Wyniki: katalog AUDYT/ (wykresy PNG) + log w konsoli.
# ====================================================================

suppressPackageStartupMessages({
  library(Seurat)
  library(dplyr)
  library(ggplot2)
})
options(future.globals.maxSize = 9e+10)

# --- DOSTOSUJ ŚCIEŻKĘ (katalog z rozpakowanymi danymi) ---
base <- "/mnt/storage_3/home/zjanna/pl0485-03/scratch/spatial/tarczyca/visium_hd_dane"
ia   <- file.path(base, "initial_analysis-files")
out  <- file.path(base, "AUDYT")
dir.create(out, showWarnings = FALSE)

cat("\n##################################################\n")
cat("#  AUDYT PDTC tarczyca —", as.character(Sys.time()), "\n")
cat("##################################################\n")

# ====================================================================
# CZĘŚĆ A — PRZEGLĄD GOTOWEGO OBIEKTU (banksy-harmony.rds)
# ====================================================================
cat("\n===== CZĘŚĆ A: wczytuję banksy-harmony.rds (4.46 GB, chwilę potrwa) =====\n")
seu <- readRDS(file.path(ia, "banksy-harmony.rds"))

cat("\n--- Struktura obiektu ---\n")
print(seu)
cat("\nAssays:    ", paste(Assays(seu), collapse = ", "), "\n")
cat("Reductions:", paste(Reductions(seu), collapse = ", "), "\n")
cat("Obrazy:    ", paste(Images(seu), collapse = ", "), "\n")
cat("\nKolumny metadata:\n"); print(colnames(seu@meta.data))

# Komórki per próbka
cat("\n--- Komórki (biny) per próbka ---\n")
print(table(seu$sample_id))

# Znajdź kolumnę klastrów
clust_col <- if ("seurat_clusters" %in% colnames(seu@meta.data)) {
  "seurat_clusters"
} else {
  grep("clust|_res\\.", colnames(seu@meta.data), value = TRUE)[1]
}
cat("\nKolumna klastrów używana w audycie:", clust_col, "\n")

cat("\n--- Liczba binów w każdym klastrze ---\n")
print(table(seu@meta.data[[clust_col]]))
cat("\n--- Klastry x próbka (czy klastry są w obu próbkach = dobra integracja) ---\n")
print(table(seu@meta.data[[clust_col]], seu$sample_id))

# QC tego, co przeżyło filtr (obiekt jest JUŻ filtrowany >=40)
cat("\n--- QC binów po filtrze (nCount>=40) ---\n")
nc_col <- grep("nCount", colnames(seu@meta.data), value = TRUE)[1]
nf_col <- grep("nFeature", colnames(seu@meta.data), value = TRUE)[1]
cat("nCount:\n");   print(summary(seu@meta.data[[nc_col]]))
cat("nFeature:\n"); print(summary(seu@meta.data[[nf_col]]))
if ("percent.mt" %in% colnames(seu@meta.data)) { cat("percent.mt:\n"); print(summary(seu$percent.mt)) }

# Integracja: UMAP kolorowany próbką + klastrami
red_umap <- grep("umap", Reductions(seu), value = TRUE, ignore.case = TRUE)[1]
if (!is.na(red_umap)) {
  p1 <- DimPlot(seu, reduction = red_umap, group.by = "sample_id") +
    ggtitle("Integracja — kolor = próbka")
  p2 <- DimPlot(seu, reduction = red_umap, group.by = clust_col, label = TRUE) +
    ggtitle("Klastry")
  ggsave(file.path(out, "A1_umap_integracja_klastry.png"), p1 + p2, width = 14, height = 6)
  cat("\nZapisano: A1_umap_integracja_klastry.png\n")
}

# Klastry przestrzennie — osobno dla każdej próbki
Idents(seu) <- clust_col
for (im in Images(seu)) {
  p <- SpatialDimPlot(seu, label = TRUE, repel = TRUE, label.size = 3, images = im)
  ggsave(file.path(out, paste0("A2_spatial_klastry_", im, ".png")), p, width = 9, height = 8)
  cat("Zapisano spatial:", im, "\n")
}

# ====================================================================
# CZĘŚĆ B — MARKERY: czy są kluczowe geny tarczycy / stanów?
# ====================================================================
cat("\n===== CZĘŚĆ B: analiza markerów =====\n")
mk <- read.csv(file.path(ia, "banksy_markers_all_clusters.csv"))
cat("Kolumny pliku markerów:", paste(colnames(mk), collapse = ", "), "\n")
cat("Liczba klastrów w markerach:", length(unique(mk$cluster)), "\n")

# Geny kontrolne — typy komórek I stany (nasze 5 kategorii)
geny_kontrolne <- list(
  "tarczyca / follicular" = c("TG","TPO","PAX8","NKX2-1","TTF1","TSHR","SLC5A5","FOXE1"),
  "proliferacja"          = c("MKI67","TOP2A","PCNA"),
  "EMT — mezenchymalne"   = c("VIM","ZEB1","ZEB2","SNAI1","SNAI2","TWIST1","CDH2","FN1"),
  "EMT — epitelialne"     = c("CDH1","EPCAM","KRT19","KRT18","KRT8"),
  "CSC"                   = c("ALDH1A1","CD44","PROM1","SOX2","POU5F1","NANOG","KLF4"),
  "immune (TME)"          = c("PTPRC","CD3D","CD3E","CD8A","CD4","CD68","CD163","MS4A1","CD79A","LYZ","NKG7","GNLY")
)

for (grp in names(geny_kontrolne)) {
  cat("\n--- Kategoria:", grp, "---\n")
  hit <- mk %>%
    filter(gene %in% geny_kontrolne[[grp]]) %>%
    arrange(cluster, desc(avg_log2FC)) %>%
    select(cluster, gene, avg_log2FC, p_val_adj)
  if (nrow(hit) == 0) {
    cat("  (żaden z tych genów nie jest markerem żadnego klastra)\n")
  } else {
    print(as.data.frame(hit), row.names = FALSE)
  }
}

cat("\nUWAGA interpretacyjna:\n")
cat("- Geny tarczycy (TG/TPO/PAX8) jako markery = klaster komórek pęcherzykowych.\n")
cat("- Brak CSC/EMT w markerach klastrów = prawdopodobnie zbyt grube klastrowanie\n")
cat("  (res=0.1) — te stany toną w dużych klastrach. To argument za drobniejszą rozdzielczością.\n")

# Zwolnij pamięć przed częścią C
rm(seu); gc()

# ====================================================================
# CZĘŚĆ C — OCENA PROGU FILTROWANIA (na surowych danych)
# ====================================================================
# banksy-harmony.rds jest JUŻ filtrowany (>=40), więc żeby ocenić
# czy 40 to nie za dużo, wczytujemy SUROWE dane i patrzymy na pełny rozkład.
cat("\n===== CZĘŚĆ C: ocena progu filtrowania (surowe dane) =====\n")

sample_dirs <- c(
  "4357_IG"    = file.path(base, "4357_IG", "outs"),
  "5026_22_2A" = file.path(base, "5026_22_2A", "outs")
)

for (s in names(sample_dirs)) {
  cat("\n------------------------------------------\n")
  cat("Próbka:", s, "\n")

  bdir <- file.path(sample_dirs[s], "binned_outputs")
  if (!dir.exists(bdir)) { cat("  BRAK binned_outputs — pomijam\n"); next }
  binningi <- list.files(bdir)
  cat("Dostępne binowania:", paste(binningi, collapse = ", "), "\n")

  if (!("square_008um" %in% binningi)) {
    cat("  UWAGA: brak square_008um — pomijam ocenę progu dla tej próbki.\n")
    cat("  (kod używa bin 8 um; trzeba doczytać 008um albo zrebinować z 002um)\n")
    next
  }

  obj <- Load10X_Spatial(data.dir = sample_dirs[s], assay = "Spatial",
                         bin.size = 8, filter.matrix = TRUE)
  nc <- obj@meta.data[[grep("nCount", colnames(obj@meta.data), value = TRUE)[1]]]

  cat("Rozkład nCount (surowe, tylko biny na tkance, BEZ filtra QC):\n")
  print(summary(nc))

  prog <- c(5, 10, 20, 40)
  tab <- sapply(prog, function(p) c(
    zostaje  = sum(nc >= p),
    procent  = round(100 * mean(nc >= p), 1)
  ))
  colnames(tab) <- paste0(">=", prog)
  cat("Ile binów ZOSTAJE przy danym progu nCount:\n")
  print(tab)

  # Histogram z liniami progów
  png(file.path(out, paste0("C_hist_nCount_", s, ".png")), width = 1200, height = 700)
  hist(nc, breaks = 5000, xlim = c(0, 500),
       main = paste("nCount (surowe) —", s), xlab = "nCount na bin")
  abline(v = c(5, 10, 20, 40), col = c("grey50","blue","orange","red"), lwd = 2)
  legend("topright", legend = paste0(">=", c(5,10,20,40)),
         col = c("grey50","blue","orange","red"), lwd = 2)
  dev.off()
  cat("Zapisano histogram: C_hist_nCount_", s, ".png\n", sep = "")

  rm(obj); gc()
}

cat("\n##################################################\n")
cat("#  AUDYT ZAKOŃCZONY —", as.character(Sys.time()), "\n")
cat("#  Wyniki/wykresy w:", out, "\n")
cat("##################################################\n")
