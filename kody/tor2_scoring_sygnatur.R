# ====================================================================
# TOR 2 — SCORING SYGNATUR (programy/stany komórkowe)
# ====================================================================
# Po co: CSC, EMT, "słabo zróżnicowane" to STANY, nie typy komórek.
#        Nie tworzą klastrów. Dla każdego bina liczymy "ile w nim danego
#        programu" funkcją AddModuleScore (średnia ekspresja zestawu genów
#        względem losowego tła). Potem nakładamy score przestrzennie.
#
# Wejście:  object_reclustered.rds (z TORU 1)  [albo banksy-harmony.rds]
# Wyjście:  obiekt z kolumnami score + wykresy przestrzenne każdego programu
#
# URUCHOMIENIE na Eagle:
#   Rscript tor2_scoring_sygnatur.R 2>&1 | tee tor2_log.txt
# ====================================================================

suppressPackageStartupMessages({
  library(Seurat)
  library(dplyr)
  library(ggplot2)
})
options(future.globals.maxSize = 9e+10)

base <- "/mnt/storage_3/home/zjanna/pl0485-03/scratch/spatial/tarczyca/visium_hd_dane"
out  <- file.path(base, "WYNIKI")

cat("\n===== TOR 2: wczytuję object_reclustered.rds =====\n")
seu <- readRDS(file.path(out, "object_reclustered.rds"))
DefaultAssay(seu) <- "Spatial.008um"

# --------------------------------------------------------------------
# 1. SYGNATURY GENOWE — nasze 5 kategorii (+ pomocnicze)
# --------------------------------------------------------------------
# UWAGA: te listy WARTO skonsultować z Moniką / literaturą tarczycową.
# To punkt wyjścia oparty na klasycznych markerach.
sygnatury <- list(
  # różnicowanie tarczycowe — WYSOKIE = dobrze zróżnicowane tyreocyty/guz
  Thyroid_diff  = c("TG","TPO","PAX8","NKX2-1","TSHR","SLC5A5","FOXE1","SLC26A4","DIO1","DIO2"),
  # proliferacja
  Proliferation = c("MKI67","TOP2A","PCNA","CDK1","CCNB1","BIRC5","UBE2C"),
  # cancer stem cells
  CSC           = c("ALDH1A1","ALDH1A3","CD44","PROM1","SOX2","POU5F1","NANOG","KLF4","MYC"),
  # EMT — komponenta mezenchymalna (nabywana)
  EMT_mes       = c("VIM","ZEB1","ZEB2","SNAI1","SNAI2","TWIST1","CDH2","FN1","MMP2","MMP9","SPARC"),
  # EMT — komponenta epitelialna (tracona)
  EMT_epi       = c("CDH1","EPCAM","KRT8","KRT18","KRT19","CLDN1","DSP"),
  # komórki immunologiczne (do maski TME)
  Immune        = c("PTPRC","CD3D","CD3E","CD8A","CD4","CD68","CD163","MS4A1","CD79A","LYZ","NKG7","GNLY"),
  # nabłonek pochodzenia pęcherzykowego (do MASKI komórek guza)
  Epithelial    = c("EPCAM","KRT8","KRT18","KRT19","PAX8","CDH1")
)

# Zostaw tylko geny obecne w danych (inaczej AddModuleScore krzyknie)
sygnatury <- lapply(sygnatury, function(g) g[g %in% rownames(seu)])
cat("\nLiczba genów na sygnaturę (po przefiltrowaniu do obecnych):\n")
print(sapply(sygnatury, length))

# --------------------------------------------------------------------
# 2. AddModuleScore — osobno każda sygnatura (czyste nazwy kolumn)
# --------------------------------------------------------------------
for (s in names(sygnatury)) {
  seu <- AddModuleScore(seu, features = list(sygnatury[[s]]),
                        name = s, assay = "Spatial.008um", seed = 42)
  # AddModuleScore dopisuje "1" do nazwy -> zmieniamy na czystą
  stara <- paste0(s, "1")
  names(seu@meta.data)[names(seu@meta.data) == stara] <- s
  cat("Policzono score:", s, "\n")
}

# --------------------------------------------------------------------
# 3. SCORE POCHODNE (interpretowalne wprost)
# --------------------------------------------------------------------
# Słabo zróżnicowane = ODWROTNOŚĆ różnicowania tarczycy
seu$Poorly_diff <- -seu$Thyroid_diff

# Bilans EMT = mezenchymalne MINUS epitelialne (wysokie = mezenchymalna komórka)
seu$EMT_balance <- seu$EMT_mes - seu$EMT_epi

# MASKA komórek guza/nabłonka — żeby EMT NIE mylić ze stromą!
# Bin uznajemy za "nabłonkowy/guzowy", jeśli ma dodatni score epitelialny.
seu$is_epithelial <- seu$Epithelial > 0

# EMT TYLKO w komórkach nabłonkowych (prawdziwa EMT nowotworowa)
seu$EMT_in_tumor <- ifelse(seu$is_epithelial, seu$EMT_balance, NA)

cat("\nPodsumowanie kluczowych score:\n")
for (col in c("Thyroid_diff","Poorly_diff","CSC","EMT_balance","Proliferation","Immune")) {
  cat(sprintf("  %-14s: ", col)); print(summary(seu@meta.data[[col]]))
}
cat("Binów nabłonkowych (is_epithelial=TRUE):", sum(seu$is_epithelial, na.rm = TRUE), "\n")

# --------------------------------------------------------------------
# 4. WYKRESY PRZESTRZENNE każdego programu (per próbka)
# --------------------------------------------------------------------
# min.cutoff="q70" — pokazujemy tylko biny z wyższym score (czytelność)
programy <- c("Thyroid_diff","Poorly_diff","CSC","EMT_balance","Proliferation","Immune")

for (im in Images(seu)) {
  for (prog in programy) {
    p <- SpatialFeaturePlot(seu, features = prog, images = im,
                            min.cutoff = "q70", max.cutoff = "q99",
                            pt.size.factor = 2) +
      ggtitle(paste(prog, "-", im))
    ggsave(file.path(out, paste0("score_", prog, "_", im, ".png")),
           p, width = 8, height = 8)
  }
  cat("Zapisano wykresy score dla obrazu:", im, "\n")
}

# Osobno: EMT TYLKO w komórkach guza (maska nabłonkowa)
for (im in Images(seu)) {
  p <- SpatialFeaturePlot(seu, features = "EMT_in_tumor", images = im,
                          min.cutoff = "q70", max.cutoff = "q99",
                          pt.size.factor = 2) +
    ggtitle(paste("EMT w komórkach guza (maska nabłonkowa) -", im))
  ggsave(file.path(out, paste0("score_EMT_in_tumor_", im, ".png")),
         p, width = 8, height = 8)
}
cat("Zapisano EMT-in-tumor.\n")

# --------------------------------------------------------------------
# 5. Score uśrednione PER KLASTER (który klaster = który stan)
# --------------------------------------------------------------------
sel <- "banksy_res0.5"
if (sel %in% colnames(seu@meta.data)) {
  agg <- seu@meta.data %>%
    group_by(.data[[sel]]) %>%
    summarise(across(all_of(programy), ~ round(mean(.x, na.rm = TRUE), 3)),
              .groups = "drop")
  cat("\n=== Średni score programów per klaster (", sel, ") ===\n")
  print(as.data.frame(agg), row.names = FALSE)
  write.csv(agg, file.path(out, "score_srednie_per_klaster.csv"), row.names = FALSE)
}

# --------------------------------------------------------------------
# 6. Zapis obiektu ze score
# --------------------------------------------------------------------
saveRDS(seu, file.path(out, "object_scored.rds"))
cat("\n===== TOR 2 ZAKOŃCZONY — zapisano object_scored.rds =====\n")
cat("Wszystkie wykresy/CSV w:", out, "\n")
