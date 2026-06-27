#######################################    integracja na podstawie wskazowek z 10x
library(Seurat)
library(patchwork)
library(ggplot2)
library(dplyr)
library(DESeq2)
library(ggrepel)
library(fs)       
library(purrr)
library(SingleR)
library(celldex)
library(tibble) 
#options(future.globals.maxSize = 4e+10)
options(future.globals.maxSize = 9e+10)  
setwd("G:/Praca/MKR_Visium_tarczyca") 

sample_dirs <- dir_ls(path = ".", type = "directory", recurse = FALSE) #tylko 4357 i 5026 z obrazami mikroskopowymi
sample_dirs <- sample_dirs[dir_exists(path(sample_dirs, "outs"))]
names(sample_dirs) <- path_file(sample_dirs)


seurat_list <- map(sample_dirs, function(sample_dir) {
  sample_name <- basename(sample_dir)
  message("Wczytywanie: ", sample_name)

  seurat_obj <- Load10X_Spatial(
    data.dir = file.path(sample_dir, "outs"),
    assay = "Spatial",
    slice = sample_name,
    filter.matrix = TRUE,
    bin.size = 8
  )

  seurat_obj$sample_id <- sample_name

  seurat_obj[["percent.mt"]] <- PercentageFeatureSet(seurat_obj, pattern = "^MT-")

  return(seurat_obj)
})

names(seurat_list) <- basename(sample_dirs)

# Merge bez zmiany nazw warstw
seurat_merged <- merge(
  seurat_list[[1]],
  y = seurat_list[-1],
  add.cell.ids = names(seurat_list),
  project = "VisiumHD_bin8"
)


saveRDS(seurat_merged, "merged.rds")

################################################################################## 
object <- seurat_merged
thres <- quantile(object$nCount_Spatial.008um, c(0.98))

# filtrowanie po UMI
png("01_hist_nCount_Spatial.008um.png", width = 2560, height = 1377)
hist(object$nCount_Spatial.008um, xlim=c(0,500), breaks=5000)
abline(v = 40)
dev.off()
png("02_hist_nFeature_Spatial.008um.png", width = 2560, height = 1377)
hist(object$nFeature_Spatial.008um, xlim=c(0,500), breaks=5000)
abline(v = 40)
dev.off()

#wykresy do filtrowania
# p <- RidgePlot(object, features = c("nFeature_Spatial.008um","nCount_Spatial.008um","percent.mt"),
               # group.by = "sample_id")
# png("03_ridgeplot_qc.png", width = 2560, height = 1377)
# print(p)
# dev.off()

md <- object@meta.data
a <- ggplot(md, aes(x = nFeature_Spatial.008um, color = sample_id, fill = sample_id)) +
  geom_density(alpha = 0.2) + scale_x_log10() + theme_classic()

b <- ggplot(md, aes(x = nCount_Spatial.008um, color = sample_id, fill = sample_id)) +
  geom_density(alpha = 0.2) + scale_x_log10() + theme_classic()

png("04_density_nFeature_by_sample.png", width = 2560, height = 1377)
print(a)
dev.off()
png("05_density_nCount_by_sample.png", width = 2560, height = 1377)
print(b)
dev.off()

# facetowanie
# histogram
png("06_hist_facet_nFeature.png", width = 2560, height = 1377)
ggplot(md, aes(x = nFeature_Spatial.008um)) +
  geom_histogram(bins = 60, fill = "steelblue", alpha = 0.4) +
  facet_wrap(~ sample_id, scales = "free_y") +
  coord_cartesian(xlim = c(0, 1000)) +
  theme_classic()
dev.off()

# gęstość
png("07_density_facet_nFeature.png", width = 2560, height = 1377)
ggplot(md, aes(x = nFeature_Spatial.008um)) +
  geom_density(fill = "steelblue", alpha = 0.3) +
  facet_wrap(~ sample_id, scales = "free_y") +
  coord_cartesian(xlim = c(0, 1000)) +
  theme_classic()
dev.off()

# histogram
png("08_hist_facet_nCount.png", width = 2560, height = 1377)
ggplot(md, aes(x = nCount_Spatial.008um)) +
  geom_histogram(bins = 60, fill = "steelblue", alpha = 0.4) +
  facet_wrap(~ sample_id, scales = "free_y") +
  coord_cartesian(xlim = c(0, 1000)) +
  theme_classic()
dev.off()

# gęstość
png("09_density_facet_nCount.png", width = 2560, height = 1377)
ggplot(md, aes(x = nCount_Spatial.008um)) +
  geom_density(fill = "steelblue", alpha = 0.3) +
  facet_wrap(~ sample_id, scales = "free_y") +
  coord_cartesian(xlim = c(0, 1000)) +
  theme_classic()
dev.off()





png("10_spatial_nCount_before_filter.png", width = 2560, height = 1377)
print(SpatialFeaturePlot(object, features = "nCount_Spatial.008um"))
dev.off()
png("11_spatial_nFeature_before_filter.png", width = 2560, height = 1377)
print(SpatialFeaturePlot(object, features = "nFeature_Spatial.008um"))
dev.off()
png("12_spatial_percentmt_before_filter.png", width = 2560, height = 1377)
print(SpatialFeaturePlot(object, features = "percent.mt"))
dev.off()




# FILTROWANIE
object <- subset(object, subset = nCount_Spatial.008um >= 40 & nCount_Spatial.008um <= thres[1] & nFeature_Spatial.008um >= 40 & percent.mt < 10)


png("13_spatial_nCount_after_filter.png", width = 2560, height = 1377)
print(SpatialFeaturePlot(object, features = "nCount_Spatial.008um"))
dev.off()
png("14_spatial_nFeature_after_filter.png", width = 2560, height = 1377)
print(SpatialFeaturePlot(object, features = "nFeature_Spatial.008um"))
dev.off()
png("15_spatial_percentmt_after_filter.png", width = 2560, height = 1377)
print(SpatialFeaturePlot(object, features = "percent.mt"))
dev.off()

saveRDS(object, "filtered.rds")

### sketch

#object <- readRDS("filtered.rds")

object <- NormalizeData(object,scale.factor=median(object$nCount_Spatial.008um), verbose = FALSE)
object <- FindVariableFeatures(object, verbose = FALSE)
#object <- ScaleData(object, verbose = FALSE)
object <- SketchData(
  object = object,
  ncells = 50000,
  method = "LeverageScore",
  sketched.assay = "sketch"
)
DefaultAssay(object) <- "sketch"

object <- FindVariableFeatures(object)
object <- ScaleData(object)
object <- RunPCA(object)

ElbowPlot(object, ndims = 50)
png("16_elbowplot.png", width = 2560, height = 1377)
print(ElbowPlot(object, ndims = 50))
dev.off()


#object <- RunUMAP(object, dims = 1:10, return.model = TRUE, verbose = FALSE)
#DimPlot(object, group.by = "origin")
#DimPlot(object, group.by = "sample_id")


####################### automatyczna integracja - testowanie parametrow

# ---------------------------------------------------------------------
# 1a. UMAP PRZED INTEGRACJĄ (baseline)
# ---------------------------------------------------------------------
object <- RunUMAP(object, reduction = "pca", dims = 1:30,
                  reduction.name = "umap_pre", reduction.key = "UMAP_pre_")

dir_create("baseline_preintegration")

p_pre2 <- DimPlot(object, reduction = "umap_pre", group.by = "sample_id")
ggsave("baseline_preintegration/UMAP_pre_origin_sample.png",
       plot =  p_pre2, width = 8, height = 6)

saveRDS(object, "baseline_preintegration/object_preintegration.rds")

# ten obiekt będzie bazą do wszystkich integracji
base_obj <- object


base_obj <- readRDS("baseline_preintegration/object_preintegration.rds")


# =====================================================================
# 2. Definicje metod integracji i parametrów
# =====================================================================

integration_methods <- list(
  harmony = function(obj, dims_use) {
    obj <- IntegrateLayers(
      obj,
      method = HarmonyIntegration,
      orig = "pca",
      dims = dims_use,
      verbose = FALSE
    )
    obj$int_method <- "harmony"
    obj
  },
  rpca = function(obj, dims_use) {
    obj <- IntegrateLayers(
      obj,
      method = RPCAIntegration,
      orig = "pca",
      new.reduction = "integrated_rpca",
      dims = dims_use,
      verbose = FALSE
    )
    obj$int_method <- "rpca"
    obj
  }
)

reduction_name <- c(harmony = "harmony", rpca = "integrated_rpca")

dims_grid   <- list("1_10" = 1:10, "1_20" = 1:20, "1_30" = 1:30)
resolutions <- c(0.1,0.2,0.3)


# =====================================================================
# 3. Zagnieżdżona pętla: najpierw integracja (outer), potem klastrowanie (inner)
# =====================================================================

# Zewnętrzna pętla: metoda integracji + wymiary
cfg_integration <- expand.grid(
  method = names(integration_methods),
  dims_id = names(dims_grid),
  KEEP.OUT.ATTRS = FALSE
)

summary_metrics <- list()

for (i_int in seq_len(nrow(cfg_integration))) {
  cfg_int <- cfg_integration[i_int, ]
  dims_use <- dims_grid[[cfg_int$dims_id]]
  
  int_label <- paste(cfg_int$method, cfg_int$dims_id, sep = "_")
  message("\n>>> Integracja ", i_int, "/", nrow(cfg_integration),
          ": method=", cfg_int$method, " dims=", cfg_int$dims_id)
  
  obj_int <- base_obj
  
  # -------- INTEGRACJA --------
  obj_int <- integration_methods[[cfg_int$method]](obj_int, dims_use)
  red <- reduction_name[[cfg_int$method]]
  
  # Wewnętrzna pętla: różne resolution
  for (res in resolutions) {
    cfg_label <- paste(cfg_int$method, cfg_int$dims_id, res, sep = "_")
    outdir    <- file.path("results_visiumHD", cfg_label)
    dir_create(outdir)
    
    message("  >> Resolution ", res, " (cfg=", cfg_label, ")")
    
    obj <- obj_int  # kopia po integracji, jeszcze bez FindNeighbors/Clusters
    
    # -------- KLASTROWANIE (per resolution) --------
    obj <- FindNeighbors(obj, reduction = red, dims = dims_use)
    obj <- FindClusters(obj, resolution = res)
    
    
    obj <- ProjectIntegration(object = obj, sketched.assay = "sketch", assay = "Spatial.008um", reduction = red)
    
    
    obj <- ProjectData(object = obj, sketched.assay = "sketch", assay = "Spatial.008um", sketched.reduction = paste0(red, ".full"),
                          full.reduction = paste0(red, ".full"), dims = dims_use, refdata = list(cluster_full = "seurat_clusters"))
    
    
    
    # ---------------- UMAP po integracji -------
    umap_name <- paste0("umap_", cfg_label)
    obj <- RunUMAP(
      obj,
      reduction = red,
      dims = dims_use,
      reduction.name = umap_name,
      reduction.key = "UMAP_"
    )
    
    obj$int_cfg <- cfg_label
    
    # UMAP: przed integracją vs po 
    p1 <- DimPlot(obj, reduction = "umap_pre",  group.by = "sample_id") +
      ggtitle("Pre‑integration (PCA UMAP, dims=1:30)")
    p2 <- DimPlot(obj, reduction = umap_name,   group.by = "sample_id")
    p3 <- DimPlot(obj, reduction = umap_name,   group.by = "cluster_full") +
      ggtitle("Clusters")
    
    g <- (p1 | p2 | p3 )
    ggsave(file.path(outdir, paste0("UMAP_pre_vs_post_", cfg_label, ".png")),
           plot = g, width = 19, height = 10)
    
    # ===================================================================
    # 4. Markery klastrów (FindAllMarkers) + top 10 + top 50, 100
    # ===================================================================
    DefaultAssay(obj) <- "Spatial.008um"
    obj[["Spatial.008um"]] <- JoinLayers(obj[["Spatial.008um"]])
    
    all.markers <- FindAllMarkers(
      obj,
      only.pos  = TRUE
    )
    
    write.table(
      all.markers,
      file = file.path(outdir, paste0("markers_all_clusters_", cfg_label, ".csv")),
      sep = ",", col.names = TRUE, row.names = FALSE, quote = FALSE
    )
    
    
    # -------- top 10 markery na klaster (wg avg_log2FC) -------
    top10_markers <- all.markers %>%
      filter(p_val_adj < 0.05) %>%
      group_by(cluster) %>%
      arrange(desc(avg_log2FC), .by_group = TRUE) %>%
      slice_head(n = 10) %>%
      ungroup()
    
    write.table(
      top10_markers,
      file = file.path(outdir, paste0("markers_top10_per_cluster_", cfg_label, ".csv")),
      sep = ",", col.names = TRUE, row.names = FALSE, quote = FALSE
    )
    
    top1_markers <- all.markers %>%
      filter(p_val_adj < 0.05) %>%
      group_by(cluster) %>%
      arrange(desc(avg_log2FC), .by_group = TRUE) %>%
      slice_head(n = 1) %>%
      ungroup()
    genes_to_plot <- unique(top1_markers$gene)
    
    png(file.path(outdir, paste0("FeaturePlot_top1marker_umap_", cfg_label, ".png")),
        width = 2560, height = 1377, res = 200)
    print(
      FeaturePlot(
        obj,
        reduction = umap_name,
        features  = genes_to_plot,
        order     = TRUE
      ) + NoLegend() + NoAxes()
    )
    dev.off()
    
    # -------- top 50 markerów na klaster (p_val_adj < 0.05, sorted by logFC) -------
    top50_markers <- all.markers %>%
      filter(p_val_adj < 0.05) %>%
      group_by(cluster) %>%
      arrange(desc(avg_log2FC), .by_group = TRUE) %>%
      slice_head(n = 50) %>%
      ungroup()
    
    write.table(
      top50_markers,
      file = file.path(outdir, paste0("markers_top50_per_cluster_", cfg_label, ".csv")),
      sep = ",", col.names = TRUE, row.names = FALSE, quote = FALSE
    )
    top100_markers <- all.markers %>%
      filter(p_val_adj < 0.05) %>%
      group_by(cluster) %>%
      arrange(desc(avg_log2FC), .by_group = TRUE) %>%
      slice_head(n = 100) %>%
      ungroup()
    
    write.table(
      top100_markers,
      file = file.path(outdir, paste0("markers_top100_per_cluster_", cfg_label, ".csv")),
      sep = ",", col.names = TRUE, row.names = FALSE, quote = FALSE
    )
     
    # zapis całego obiektu dla tej konfiguracji
    saveRDS(obj, file = file.path(outdir, paste0("object_", cfg_label, ".rds")))
    
    message(" Config ", cfg_label, " done!")
  }
}










object <- readRDS("results_visiumHD/harmony_1_20_0.1/object_harmony_1_20_0.1.rds")

#SpatialFeaturePlot(object, features = "seurat_clusters")

p1 <- DimPlot(object, reduction = "umap_harmony_1_20_0.1", group.by = "sample_id")
p2 <- DimPlot(object, reduction = "umap_harmony_1_20_0.1", label = TRUE)
plot_grid(p1, p2)

Idents(object) <- "cluster_full"
SpatialDimPlot(object, label = T, repel = T, label.size = 4, images = "X4357_IG.008um")
SpatialDimPlot(object, label = T, repel = T, label.size = 4, images = "X5026_22_2A.008um")


#pliki barcode-klaster do loupe
clusters_all <- FetchData(object, vars = c("cluster_full","sample_id")) #seurat_cluster.projected

clusters_all$cell_id <- sapply(rownames(clusters_all), function(x) {
  sub(".*?(s_.*)", "\\1", x)
})
head(clusters_all)

clusters_all_1 <- clusters_all[(clusters_all$sample_id == "4357_IG"),c("cell_id","cluster_full")]
colnames(clusters_all_1) <- c("Barcode","harmony_1_20_01")
write.table(clusters_all_1,"harmony_1_20_01_integrated_clusters_for_4357_IG.csv",
            sep=",", col.names=TRUE, row.names=FALSE, quote=FALSE)

clusters_all_2 <- clusters_all[(clusters_all$sample_id == "5026_22_2A"),c("cell_id","cluster_full")]
colnames(clusters_all_2) <- c("Barcode","harmony_1_20_01")
write.table(clusters_all_2,"harmony_1_20_01_integrated_clusters_for_5026_22_2A.csv",
            sep=",", col.names=TRUE, row.names=FALSE, quote=FALSE)

#rpca
object <- readRDS("results_visiumHD/rpca_1_20_0.1/object_rpca_1_20_0.1.rds")

#SpatialFeaturePlot(object, features = "seurat_clusters")

p1 <- DimPlot(object, reduction = "umap_rpca_1_20_0.1", group.by = "sample_id")
p2 <- DimPlot(object, reduction = "umap_rpca_1_20_0.1", label = TRUE)
plot_grid(p1, p2)

Idents(object) <- "cluster_full"
SpatialDimPlot(object, label = T, repel = T, label.size = 4, images = "X4357_IG.008um")
SpatialDimPlot(object, label = T, repel = T, label.size = 4, images = "X5026_22_2A.008um")



clusters_all <- FetchData(object, vars = c("cluster_full","sample_id")) #seurat_cluster.projected

clusters_all$cell_id <- sapply(rownames(clusters_all), function(x) {
  sub(".*?(s_.*)", "\\1", x)
})
head(clusters_all)

clusters_all_1 <- clusters_all[(clusters_all$sample_id == "4357_IG"),c("cell_id","cluster_full")]
colnames(clusters_all_1) <- c("Barcode","rpca_1_20_01")
write.table(clusters_all_1,"rpca_1_20_01_integrated_clusters_for_4357_IG.csv",
            sep=",", col.names=TRUE, row.names=FALSE, quote=FALSE)

clusters_all_2 <- clusters_all[(clusters_all$sample_id == "5026_22_2A"),c("cell_id","cluster_full")]
colnames(clusters_all_2) <- c("Barcode","rpca_1_20_01")
write.table(clusters_all_2,"rpca_1_20_01_integrated_clusters_for_5026_22_2A.csv",
            sep=",", col.names=TRUE, row.names=FALSE, quote=FALSE)



### BANKSY
library(harmony)
seurat_list <- lapply(seurat_list, function(obj) {
  subset(
    obj,
    subset = nCount_Spatial.008um >= 40 &
      nFeature_Spatial.008um >= 40 &
      percent.mt < 10
  )
})

seu_list <- seurat_list

seu_list = lapply(seu_list, NormalizeData,
                  scale.factor = 100, normalization.method = 'RC')


seu_list <- lapply(seu_list, function(sample) {
  coords <- GetTissueCoordinates(sample)
  sample@meta.data$sdimx <- coords[, "x"]
  sample@meta.data$sdimy <- coords[, "y"]
  return(sample)
})


seu = Reduce(merge, seu_list)
feat = SelectIntegrationFeatures(seu_list, nfeatures = 2000)
VariableFeatures(seu) = feat
seu = JoinLayers(seu) # run this for Seurat v5 objects


# Plot spatial coordinates colored by group
plot(FetchData(seu, c('sdimx', 'sdimy')), col = factor(seu$sample_id))

seu = RunBanksy(seu, lambda = 0.2, assay = 'Spatial.008um', slot = 'data',
                dimx = 'sdimx', dimy = 'sdimy',
                group = 'sample_id', split.scale = TRUE, k_geom = 18)

# Staggered locations added to metadata
head(seu@meta.data)
DefaultAssay(seu) <- "BANKSY"
seu <- RunPCA(seu, assay = 'BANKSY', features = rownames(seu), npcs = 30)
seu <- RunHarmony(seu, group.by.vars='sample_id')
ElbowPlot(seu, ndims = 50)
seu <- RunUMAP(seu, dims = 1:10, reduction = 'harmony')
seu <- FindNeighbors(seu, dims = 1:10, reduction = 'harmony')
seu <- FindClusters(seu, resolution = 0.1)

SpatialDimPlot(seu, group.by = "seurat_clusters", label = T, repel = T, label.size = 4)

DefaultAssay(seu) <- "Spatial.008um"
seu[["Spatial.008um"]] <- JoinLayers(seu[["Spatial.008um"]])
all.markers <- FindAllMarkers(
  seu,
  only.pos  = TRUE
)

outdir = getwd()

write.table(
  all.markers,
  file = file.path(outdir, paste0("banksy_markers_all_clusters", ".csv")),
  sep = ",", col.names = TRUE, row.names = FALSE, quote = FALSE
)

