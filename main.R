# uncomment if running in RProject
# renv::load("/data/hpap-citeseq/hpap-citeseq-analysis")

silentLoadLibrary <- function(x) {
  # suppressWarnings(suppressMessages(library(x, character.only = TRUE)))
  library(x, character.only = TRUE)
}

libraries <- c(
  "dplyr",
  "tidyr",
  "stringr",
  "ggplot2",
  "Seurat",
  "harmony",
  "glue",
  "patchwork",
  "ggrastr"
)

invisible(lapply(libraries, silentLoadLibrary))

# general scripts
source("scripts/generic.R")
source("scripts/adtProcessing.R")
source("scripts/initalSeuratListMaker.R")

# plotting scripts
source("scripts/plotting.R")


# start of main code

set.seed(42)

rnaOut <- "data/rna"
htoOut <- "data/hto"

hashedSampleMeta <- read.csv("metadata/hashedMeta.csv")

# load merged dataset if it exists
seuMergedFn <- "rds/seuMerged.rds"
harmonizedFn <- "rds/seuMergedAndHarmonized.rds"
umapRdsFn <- "rds/seuMergedAndHarmonized_withUMAP.rds"

if (file.exists(seuMergedFn) & file.exists(harmonizedFn)) {
  message("harmonized and merged file already exists, so skipping initial merging")
  
} else if (file.exists(seuMergedFn)) {
  message("loading previously merged rds file")
  seuMerged <- readRDS(seuMergedFn)
  
} else {
  seuListFns <- rdsCheckAndRun(
    fn = "rds/allSeuList_v1.rds",
    f = initialSeuratListMaker,
    version = "1",
    sampleIds = hashedSampleMeta$tube_id,
    rnaOutDir = rnaOut,
    htoOutDir = htoOut,
    plotDir = "outs/qc")
  
  seuList <- lapply(seuListFns, function(x) {
    return(readRDS(x))
  })
  
  names(seuList) <- hashedSampleMeta$tube_id
  
  sampleMeta <- read.csv("metadata/unhashedMeta.csv")
  sampleMetaDict <- sampleMeta %>%
    mutate(pool_type = case_when(
      pool_type == "Fractalkine LNP -pool" ~ "Fk LNP",
      pool_type == "LNP - pool" ~ "Unconjugated LNP",
      pool_type == "No treatment - pool" ~ "Negative"
    )) %>%
    group_split(pool_type)
  
  names(sampleMetaDict) <- sapply(sampleMetaDict, function(x) {return(as.character(x[1, "pool_type"]))})
  poolNumDict <- c("Negative", "Unconjugated LNP", "Fk LNP")
  
  for (i in seq(1, length(seuList))) {
    xName <- names(seuList)[i]
    
    message(paste0("working on ", xName))
    
    seuList[[i]] <- subset(seuList[[i]], subset = MULTI_ID != "Doublet" & MULTI_ID != "Negative")
    
    # add metadata
    poolNum <- as.numeric(substr(as.character(seuList[[i]]$hashedSampledID[1]), 1, 1))
    poolType <- poolNumDict[poolNum]
    
    seuDf <- data.frame(
      HTO_antibody = as.character(seuList[[i]]$MULTI_ID)
    ) %>%
      left_join(sampleMetaDict[[poolType]]) %>%
      select(-HTO_antibody)
    
    rownames(seuDf) <- colnames(seuList[[i]])
    seuList[[i]] <- AddMetaData(seuList[[i]], seuDf)
  }
  
  message('merging datasets')
  # filter out specific donors due to poor viability during thaw and initial qc
  seuList <- lapply(seuList, function(x) {
    message("finding variable features.")
    seuList[[i]] <- FindVariableFeatures(seuList[[i]])
    
    return(x)
  })
  
  seuMerged <- merge(seuList[[1]], seuList[2:length(seuList)], merge.data = TRUE)
  
  seuMerged <- JoinLayers(seuMerged)
  
  VariableFeatures(seuMerged, assay = "RNA") <- SelectIntegrationFeatures(
    object.list = seuList,
    assay = rep("RNA", length(seuList)))
  
  # remove EGFP from being factored into PCA calculations
  varFeatures <- VariableFeatures(seuMerged, assay = "RNA")
  VariableFeatures(seuMerged, assay = "RNA") <- varFeatures[!(varFeatures %in% c("EGFP"))]
  
  seuMerged <- ScaleData(seuMerged, assay = "RNA") %>%
    RunPCA(assay = "RNA")
  
  saveRDS(seuMerged, seuMergedFn)
  
  rm(seuList)
  gc()
}

################################################################################
# harmony batch effect correction against run number and donor ID.
################################################################################
if (file.exists(harmonizedFn) & file.exists(umapRdsFn)) {
  message("next rds (clustered + umap) already found so skipping import of harmonized rds")
  
} else if (file.exists(harmonizedFn)) {
  message("loading previously merged and harmonized rds")
  seuMerged <- readRDS(harmonizedFn)
} else {
  # ensure that all metadata is character
  # for some reason, harmony doesn't like integer metadata
  harmonyGroupingVars <- c("donor")
  
  for (v in harmonyGroupingVars) {
    tmpHolder <- as.character(seuMerged[[v]][, 1])
    seuMerged <- AddMetaData(seuMerged, tmpHolder, col.name = v)
    
    stopifnot(sum(tmpHolder == seuMerged[[v]][, 1]) == length(tmpHolder))
  }
  
  message('harmonizing RNA')
  seuMerged <- RunHarmony(
    object = seuMerged,
    reduction.save = "harmonyRNA",
    reduction = "pca",
    assay.use = "RNA",
    project.dim = FALSE,
    dims.use = 1:50,
    verbose = TRUE,
    group.by.vars = harmonyGroupingVars)
  
  saveRDS(seuMerged, harmonizedFn)
}

################################################################################
# cluster finding by RNA modality only
################################################################################
if (!file.exists(umapRdsFn)) {
  seuMerged <- FindNeighbors(seuMerged, assay = "RNA", reduction = "harmonyRNA", dims = 1:30)
  seuMerged <- FindClusters(
    seuMerged,
    algorithm = 4,
    method = "igraph",
    verbose = TRUE)
  
  saveRDS(seuMerged, "rds/seuMerged_withClusters")
  
  seuMerged <- RunUMAP(seuMerged,
    dims = 1:30,
    reduction.name = "rna.umap",
    reduction.key = "rnaUMAP_",
    n.neighbors = 50,
    min.dist = 0.2,
    reduction = "harmonyRNA")
  
  saveRDS(seuMerged, umapRdsFn)
  
} else {
  seuMerged <- readRDS(umapRdsFn)
}


################################################################################
# base graphs
################################################################################
# RidgePlot(seuMerged,
#   features = c("CD3E", "CD8A", "IL27RA", "FCGR3A"),
#   group.by = "RNA_snn_res.0.8", ncol = 2)

FeaturePlot(seuMerged,
  features = c("MS4A1", "GNLY", "CD3E", "CD14", "LYZ",
    "NCAM1", "FCGR3A", "FCER1A", "CST3", "APOE",
    "CD8A", "IL27RA", "CX3CR1", "GZMB", "EGFP"),
  ncol = 5) &
  theme(legend.position = "blank",
    axis.title = element_blank(),
    axis.text = element_blank(),
    axis.ticks = element_blank())

VlnPlot(seuMerged, features = c("nCount_hto", "nCount_RNA", "nFeature_RNA"), group.by = "pool_type", pt.size = 0) &
  scale_fill_manual(limits = names(POOLCOLORS), values = POOLCOLORS) &
  theme(axis.title.x = element_blank())


################################################################################
# reference based annotation
################################################################################
satijaReference <- readRDS("ref/pbmc_multimodal_2023.rds")

seuMerged <- SCTransform(seuMerged)

anchor <- FindTransferAnchors(
  reference = satijaReference,
  query = seuMerged,
  reference.reduction = "spca",
  normalization.method = "SCT",
  dims = 1:50
)

seuMerged <- MapQuery(
  anchorset = anchor,
  query = seuMerged,
  reference = satijaReference,
  refdata = list(
    celltype.l1 = "celltype.l1",
    celltype.l2 = "celltype.l2"
  ),
  reduction.model = "wnn.umap"
)


# FIGURE GENERATION!
COLORS <- list(
  "treatment" = c("Negative" = "#000000", "Unconjugated LNP" = "#8B551B", "Fk LNP" = "#3E8F91"),
  "treatmentFill" = c("Negative" = "#9c9c9c", "Unconjugated LNP" = "#8B551B", "Fk LNP" = "#3E8F91")
)


# top figure
seuMerged$pool_type <- factor(seuMerged$pool_type, levels = names(COLORS[["treatment"]]))
BASEPTFONTSIZE <- 8

umapTheme <- list(
  guides(color = guide_legend(override.aes = list(size = 1), ncol = 4)),
  theme(
    legend.key.size = unit(0.5, "line"),
    axis.text = element_blank(),
    axis.title = element_text(color = "#000000", size = BASEPTFONTSIZE),
    legend.position = "bottom",
    plot.title = element_text(color = "#000000", size = BASEPTFONTSIZE),
    legend.text = element_text(size = 6),
    legend.box.margin = margin(l = -200, r = -200),
    legend.justification = "center"))

preFigA <- DimPlot(seuMerged, group.by = "pool_type", shuffle = TRUE, raster = TRUE)
figA <- preFigA +
  scale_color_manual(values = COLORS[["treatment"]]) +
  umapTheme +
  guides(color = guide_legend(override.aes = list(size = 1), direction = "vertical")) +
  labs(
    x = "UMAP 1",
    y = "UMAP 2",
    title = "Treatment condition")

preFigB <- DimPlot(seuMerged, group.by = "donor", shuffle = TRUE, raster = TRUE)
figB <- preFigB +
  umapTheme +
  guides(color = guide_legend(override.aes = list(size = 1), direction = "vertical")) +
  labs(
    x = "UMAP 1",
    y = "UMAP 2",
    title = "Donor")

preFigC <- DimPlot(seuMerged, group.by = "predicted.celltype.l2", label = FALSE, raster = TRUE)
figC <- preFigC +
  umapTheme +
  labs(
    x = "UMAP 1",
    y = "UMAP 2",
    title = "Predicted celltype")

# mid figure = deg comparison
seuCD8TemOnly <- subset(seuMerged, predicted.celltype.l2 == "CD8 TEM")

Idents(seuCD8TemOnly) <- "pool_type"
deg_cd8Tem_lnp <- FindMarkers(
  seuCD8TemOnly,
  ident.1 = "Unconjugated LNP",
  ident.2 = "Fk LNP",
  logfc.threshold = 0.1,
  min.pct = 0.3)

deg_cd8Tem_lnp <- deg_cd8Tem_lnp %>%
  mutate(gene = rownames(.)) %>%
  mutate(p_val_adj_real = p.adjust(p_val, method = "holm")) %>%
  filter(p_val_adj_real < 0.05)

lollipopTheme <- list(
  scale_x_continuous(limits = c(0, NA), expand = expansion(mult = c(0, 0.05))),
  scale_color_distiller(palette = "RdBu", direction = 1),
  theme_classic(),
  labs(x = "-log10(adj p)", y = "Gene", color = "Avg\nlog2(FC)"),
  theme(
    legend.key.height = unit(0.2, "cm"),
    legend.key.width = unit(0.3, "cm"),
    axis.text = element_text(color = "#000000", size = BASEPTFONTSIZE - 2),
    axis.title.y = element_blank(),
    axis.title.x = element_text(color = "#000000", size = BASEPTFONTSIZE - 2),
    legend.position = "bottom",
    legend.direction = "horizontal",
    plot.title = element_text(color = "#000000", size = BASEPTFONTSIZE, hjust = 0.5),
    legend.margin = margin(l = -30),
    plot.margin = margin(0),
    legend.title = element_text(color = "#000000", size = BASEPTFONTSIZE - 2, hjust = 0.5, margin = margin(r = 5)),
    legend.text = element_text(color = "#000000", size = BASEPTFONTSIZE - 3, angle = 45, hjust = 1, vjust = 1))
)

figD <- deg_cd8Tem_lnp %>%
  ggplot(aes(y = gene, x = -log10(p_val_adj_real), color = avg_log2FC)) +
  geom_linerange(aes(xmin = 0, xmax = -log10(p_val_adj_real)), linetype = "dotted") +
  geom_point() +
  labs(title = "CD8 Tem") +
  lollipopTheme


seuCD8TemOnly <- subset(seuMerged, predicted.celltype.l2 == "CD8 TEM")

# check nk cells
seuNKOnly <- subset(seuMerged, predicted.celltype.l2 == "NK")

Idents(seuNKOnly) <- "pool_type"
deg_nk_lnp <- FindMarkers(
  seuNKOnly,
  ident.1 = "Unconjugated LNP",
  ident.2 = "Fk LNP",
  logfc.threshold = 0.1,
  min.pct = 0.3)

deg_nk_lnp <- deg_nk_lnp %>%
  mutate(gene = rownames(.)) %>%
  mutate(p_val_adj_real = p.adjust(p_val, method = "holm")) %>%
  filter(p_val_adj_real < 0.05)

figE <- deg_nk_lnp %>%
  ggplot(aes(y = gene, x = -log10(p_val_adj_real), color = avg_log2FC)) +
  geom_linerange(aes(xmin = 0, xmax = -log10(p_val_adj_real)), linetype = "dotted") +
  geom_point() +
  labs(title = "NK") +
  lollipopTheme


# check cd14 mono cells
seuMonoOnly <- subset(seuMerged, predicted.celltype.l2 %in% c("CD14 Mono", "CD16 Mono"))

Idents(seuMonoOnly) <- "pool_type"
deg_mono_lnp <- FindMarkers(
  seuMonoOnly,
  ident.1 = "Unconjugated LNP",
  ident.2 = "Fk LNP",
  logfc.threshold = 0.1,
  min.pct = 0.3)

deg_mono_lnp <- deg_mono_lnp %>%
  mutate(gene = rownames(.)) %>%
  mutate(p_val_adj_real = p.adjust(p_val, method = "holm")) %>%
  filter(p_val_adj_real < 0.05)

figF <- deg_mono_lnp %>%
  dplyr::slice_min(p_val_adj_real, n = 10) %>%
  ggplot(aes(y = gene, x = -log10(p_val_adj_real), color = avg_log2FC)) +
  geom_linerange(aes(xmin = 0, xmax = -log10(p_val_adj_real)), linetype = "dotted") +
  geom_point() +
  labs(title = "Mono") +
  lollipopTheme



# vln plots of CD8 Tem, NK for gzm b and perforin and cx3cr1
seuTemCTLNKMono_only <- subset(seuMerged, subset = predicted.celltype.l2 %in% c("CD8 TEM", "NK", "CD16 Mono", "CD14 Mono"))
seuTemCTLNKMono_only$celltype = ifelse(seuTemCTLNKMono_only$predicted.celltype.l2 %in% c("CD14 Mono", "CD16 Mono"),
  "Mono",
  seuTemCTLNKMono_only$predicted.celltype.l2)

figG <- (VlnPlot(
  seuTemCTLNKMono_only,
  features = c("GZMB", "PRF1", "CX3CR1", "JUNB", "FOS", "EGFP"),
  group.by = "celltype",
  raster = FALSE,
  split.by = "pool_type", alpha = 0.1, pt.size = 0.1
) &
  scale_fill_manual(values = COLORS[["treatmentFill"]]) &
  labs(x = "Predicted celltype") &
  theme(
    plot.margin = margin(t = 0, b = 0),
    axis.text = element_text(color = "#000000", size = BASEPTFONTSIZE),
    axis.title = element_text(color = "#000000", size = BASEPTFONTSIZE),
    plot.title = element_text(color = "#000000", size = BASEPTFONTSIZE)
  )) +
  plot_layout(axis_titles = "collect", nrow = 2)




# bottom figure = some comparisons/gsea
library(msigdbr)
library(fgsea)

m_df <- msigdbr(species = "Homo sapiens", category = "C2")
fgsea_sets <- m_df %>%
  split(x = .$gene_symbol, f = .$gs_name)

allCellsTested <- presto::wilcoxauc(
  subset(seuMerged, subset = pool_type %in% c("Unconjugated LNP", "Fk LNP")), "pool_type")

cd8TemTested <- presto::wilcoxauc(
  subset(seuMerged, subset = predicted.celltype.l2 == "CD8 TEM" & pool_type %in% c("Unconjugated LNP", "Fk LNP")), "pool_type")

nkTested <- presto::wilcoxauc(
  subset(seuMerged, subset = predicted.celltype.l2 == "NK" & pool_type %in% c("Unconjugated LNP", "Fk LNP")), "pool_type")

monoTested <- presto::wilcoxauc(
  subset(seuMerged, subset = predicted.celltype.l2 %in% c("CD14 Mono", "CD16 Mono") & pool_type %in% c("Unconjugated LNP", "Fk LNP")), "pool_type")

# fgsea for all cells
allCells_genesRanked <- allCellsTested %>%
  dplyr::filter(group == "Fk LNP") %>%
  mutate(piScore = logFC * -log10(padj)) %>%
  arrange(desc(piScore)) %>% 
  dplyr::select(feature, piScore)

allCells_genesRanked <- tibble::deframe(allCells_genesRanked)

fgseaRes_allCells <- fgsea(fgsea_sets, stats = allCells_genesRanked)
fgseaResTidy_allCells <- fgseaRes_allCells %>%
  as_tibble() %>%
  arrange(desc(NES))

# fgsea for cd8 tem only
cd8Tem_genesRanked <- cd8TemTested %>%
  dplyr::filter(group == "Fk LNP") %>%
  mutate(piScore = logFC * -log10(padj)) %>%
  arrange(desc(piScore)) %>% 
  dplyr::select(feature, piScore)

cd8Tem_genesRanked <- tibble::deframe(cd8Tem_genesRanked)

fgseaRes_cd8Tem <- fgsea(fgsea_sets, stats = cd8Tem_genesRanked)
fgseaResTidy_cd8Tem <- fgseaRes_cd8Tem %>%
  as_tibble() %>%
  arrange(desc(NES))

# fgsea for nk only
nk_genesRanked <- nkTested %>%
  dplyr::filter(group == "Fk LNP") %>%
  mutate(piScore = logFC * -log10(padj)) %>%
  arrange(desc(piScore)) %>% 
  dplyr::select(feature, piScore)

nk_genesRanked <- tibble::deframe(nk_genesRanked)

fgseaRes_nk <- fgsea(fgsea_sets, stats = nk_genesRanked)
fgseaResTidy_nk <- fgseaRes_nk %>%
  as_tibble() %>%
  arrange(desc(NES))


# fgsea for mono only
mono_genesRanked <- monoTested %>%
  dplyr::filter(group == "Fk LNP") %>%
  mutate(piScore = logFC * -log10(padj)) %>%
  arrange(desc(piScore)) %>% 
  dplyr::select(feature, piScore)

mono_genesRanked <- tibble::deframe(mono_genesRanked)

fgseaRes_mono <- fgsea(fgsea_sets, stats = mono_genesRanked)
fgseaResTidy_mono <- fgseaRes_mono %>%
  as_tibble() %>%
  arrange(desc(NES))


plotFancyEnrichment <- function(ranks, tidyRanks, sets, pathwayName, title = pathway) {
  pathwayStats <- tidyRanks %>% filter(pathway == pathwayName)
  
  print(pathwayStats)
  
  pathwayAnnot <- paste0("Adj p = ",
    round(pathwayStats[1, "padj"], digits = 3),
    "\nNES = ",
    round(pathwayStats[1, "NES"], digits = 3))
  
  g <- plotEnrichment(sets[[pathwayName]], ranks) +
    theme(
      axis.text = element_text(color = "#000000", size = BASEPTFONTSIZE),
      axis.title = element_text(color = "#000000", size = BASEPTFONTSIZE),
      plot.title = element_text(color = "#000000", size = BASEPTFONTSIZE, hjust = 0.5)) +
    labs(x = "Rank", y = "Enrichment Score", title = title) +
    annotate("text", x = Inf, y = Inf, label = pathwayAnnot, vjust = 2, hjust = 1, size = 2)
  
  return(g)
}

cd8Ras <- plotFancyEnrichment(
  cd8Tem_genesRanked,
  fgseaResTidy_cd8Tem,
  fgsea_sets,
  "BIOCARTA_RAS_PATHWAY",
  "CD8 Tem cells (BIOCARTA_RAS_PATHWAY)")

nkRas <- plotFancyEnrichment(
  nk_genesRanked,
  fgseaResTidy_nk,
  fgsea_sets,
  "BIOCARTA_RAS_PATHWAY",
  "NK cells (BIOCARTA_RAS_PATHWAY)")

monoRas <- plotFancyEnrichment(
  mono_genesRanked,
  fgseaResTidy_mono,
  fgsea_sets,
  "BIOCARTA_RAS_PATHWAY",
  "Mono cells (BIOCARTA_RAS_PATHWAY)")

cd8CTL <- plotFancyEnrichment(
  cd8Tem_genesRanked,
  fgseaResTidy_cd8Tem,
  fgsea_sets,
  "BIOCARTA_CTL_PATHWAY",
  "CD8 Tem cells (BIOCARTA_CTL_PATHWAY)")

nkCTL <- plotFancyEnrichment(
  nk_genesRanked,
  fgseaResTidy_nk,
  fgsea_sets,
  "BIOCARTA_CTL_PATHWAY",
  "NK cells (BIOCARTA_CTL_PATHWAY)")

monoCTL <- plotFancyEnrichment(
  mono_genesRanked,
  fgseaResTidy_mono,
  fgsea_sets,
  "BIOCARTA_CTL_PATHWAY",
  "Mono cells (BIOCARTA_CTL_PATHWAY)")

saveFinalFigure <- function(
  plot,
  prefixDir = "../outs",
  fn,
  devices = c("png", "pdf"),
  addTimestamp = TRUE,
  gheight,
  gwidth) {
  
  if (!is.vector(devices)) {
    devices <- c(devices)
  }
  
  for (d in devices) {
    
    if (addTimestamp) {
      currentTime <- format(Sys.time(), "%Y-%m-%d_%H-%M-%S")
      gfn <- glue("{prefixDir}/{d}/{fn}_{currentTime}.{d}")
      
    } else {
      gfn <- glue("{prefixDir}/{d}/{fn}.{d}")
    }
    
    
    if (d == "rds") {
      saveRDS(plot, gfn)
    } else if (d == "pdf") {
      ggsave(gfn, plot = plot, dpi = "retina", device = cairo_pdf, width = gwidth, height = gheight, units = "in")
    } else {
      ggsave(gfn, plot = plot, dpi = "retina", device = d, width = gwidth, height = gheight, units = "in")  
    }
  }
}


layout <- c(
  patchwork::area(1, 1, 3, 10), # a-c umaps
  patchwork::area(4, 1, 6, 5), # d 
  patchwork::area(4, 6, 6, 10), # g
  patchwork::area(7, 1, 9, 10) # g + h
)

plotTagTheme <- theme(
  plot.tag = element_text(size = 10, face = "plain", family = "sans"))

subplotTheme <- theme(
  plot.title.position = "plot",
  plot.margin = unit(c(2,2,2,2), "pt"),
)

# rasterize fig F
for (i in c(1:6)) {
  figG[[i]] <- rasterize(figG[[i]], layers = "Point", dpi = 300, scale = 0.5, dev = "ragg_png")
}

p <- wrap_elements(plot = figA + figB + figC) +
  wrap_elements(full = figD + figE + figF, clip = FALSE) +
  wrap_elements(plot = figG + theme(plot.margin = margin(t = 5, b = 15))) +
  wrap_elements(plot = (cd8Ras + nkRas + monoRas) / (cd8CTL + nkCTL + monoCTL) + plot_layout(axis_titles = "collect")) +
  plot_annotation(tag_levels = list(LETTERS[1:8])) +
  plot_layout(design = layout) &
  plotTagTheme &
  subplotTheme

saveFinalFigure(
  plot = p,
  prefixDir = "outs",
  fn = "sup_fig_v2",
  devices = c("pdf", "png"),
  addTimestamp = TRUE,
  gwidth = 8.5,
  gheight = 10)


save.image("rdata/2025-09-09_revisions.rdata")






