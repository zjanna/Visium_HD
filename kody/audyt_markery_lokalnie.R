# ====================================================================
# AUDYT MARKERÓW — wersja lokalna (Mac), bez Seurata, bez Eagle
# ====================================================================
# Potrzebuje tylko: banksy_markers_all_clusters.csv (865 KB) + dplyr
# Odpowiada: czy klastry mają sensowne markery? czy CSC/EMT widoczne?
# ====================================================================

library(dplyr)

# --- ścieżka do skopiowanego CSV ---
csv <- "/Users/joanna/Library/Mobile Documents/com~apple~CloudDocs/spatial_transcriptomics/dane/banksy_markers_all_clusters.csv"

mk <- read.csv(csv)
cat("Kolumny:", paste(colnames(mk), collapse = ", "), "\n")
cat("Liczba klastrów:", length(unique(mk$cluster)), "\n")
cat("Klastry:", paste(sort(unique(mk$cluster)), collapse = ", "), "\n\n")

# Top 10 markerów na każdy klaster (przegląd ogólny)
cat("===== TOP 10 markerów na klaster =====\n")
top10 <- mk %>%
  filter(p_val_adj < 0.05) %>%
  group_by(cluster) %>%
  arrange(desc(avg_log2FC), .by_group = TRUE) %>%
  slice_head(n = 10) %>%
  summarise(top_geny = paste(gene, collapse = ", "), .groups = "drop")
print(as.data.frame(top10), row.names = FALSE)

# Geny kontrolne — nasze 5 kategorii
geny_kontrolne <- list(
  "tarczyca / follicular" = c("TG","TPO","PAX8","NKX2-1","TTF1","TSHR","SLC5A5","FOXE1"),
  "proliferacja"          = c("MKI67","TOP2A","PCNA"),
  "EMT - mezenchymalne"   = c("VIM","ZEB1","ZEB2","SNAI1","SNAI2","TWIST1","CDH2","FN1"),
  "EMT - epitelialne"     = c("CDH1","EPCAM","KRT19","KRT18","KRT8"),
  "CSC"                   = c("ALDH1A1","CD44","PROM1","SOX2","POU5F1","NANOG","KLF4"),
  "immune (TME)"          = c("PTPRC","CD3D","CD3E","CD8A","CD4","CD68","CD163","MS4A1","CD79A","LYZ","NKG7","GNLY")
)

cat("\n===== Czy kluczowe geny są markerami klastrów? =====\n")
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

cat("\n===== INTERPRETACJA =====\n")
cat("- Geny tarczycy (TG/TPO/PAX8) jako marker = klaster komórek pęcherzykowych.\n")
cat("- Jeśli CSC/EMT NIE pojawiają się jako markery = klastrowanie za grube (res=0.1),\n")
cat("  te rzadkie stany toną w dużych klastrach -> potrzeba drobniejszej rozdzielczości.\n")
