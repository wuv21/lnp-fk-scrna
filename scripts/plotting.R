makeFancyVlnPlot <- function(
  seu,
  geneOfInterest,
  height = 3,
  width = 25,
  returnPlot = FALSE
) {
  
  expData <- FetchData(seu, layer = "data", assay = "RNA", vars = geneOfInterest)
  tmp <- as.data.frame(expData) %>%
    mutate(
      pool_type = factor(seu$pool_type, levels = names(POOLCOLORS)),
      cell_type = seu$predicted.celltype.l2) %>%
    ggplot(aes(x = cell_type, y = !!as.symbol(geneOfInterest), fill = pool_type)) +
    geom_jitter(mapping = aes(group = pool_type),
      size = 1,
      alpha = 0.3,
      position = position_jitterdodge(dodge.width = 0.95, jitter.width = 0.2)) +
    geom_violin(
      position = position_dodge(width = 0.95),
      alpha = 0.6,
      draw_quantiles = c(0.5)) +
    scale_fill_manual(values = POOLCOLORS, drop = FALSE) +
    theme_bw() +
    labs(
      title = geneOfInterest,
      x = "Reference annotated cell type",
      y = "Expression level") +
    theme(
      panel.grid = element_blank(),
      plot.title.position = "plot",
      plot.title = element_text(hjust = 0),
      legend.position = "bottom",
      legend.justification = "center"
    )
  
  savePlot(tmp, paste0(geneOfInterest, "_vlnPlot"), devices = "png", gheight = height, gwidth = width)
  
  if (returnPlot) {
    return(tmp)
  } else {
    return(NULL)
  }
}