# module load bioconductor/3.19/R-4.4.0 gdal geos gsl udunits/2.2.28 imagemagick/7.1.1 python
library(Seurat)
library(clustree)
library(ggplot2)
library(fgsea)
library(stringr)
library(cowplot)


colors_20 <- c("#1f77b4", "#aec7e8", "#ff7f0e", "#ffbb78", "#2ca02c", "#98df8a", "#d62728",
"#ff9896", "#9467bd", "#c5b0d5", "#8c564b", "#c49c94", "#e377c2", "#f7b6d2",
"#7f7f7f", "#c7c7c7", "#bcbd22", "#dbdb8d", "#17becf", "#9edae5")

plot_stats <- function(obj, pdf_name){
  pdf(pdf_name)
    # shows the distribution of the transcripts per cells
    print(ggplot(obj@meta.data,aes( x=nCount_RNA, fill= Phenotype)) + 
        geom_density(alpha = 0.3) + 
		    scale_fill_manual(values=c(colors_20)) +
        scale_x_log10() + 
        theme_classic() +
        ylab("Cell density") +
        geom_vline(xintercept = 500) + ggtitle('UMISpercell'))
      print(ggplot(obj@meta.data,aes( x=nFeature_RNA, fill= Phenotype)) + 
        geom_density(alpha = 0.3) + 
		    scale_fill_manual(values=c(colors_20)) +
        scale_x_log10() + 
        theme_classic() +
        ylab("Cell density") +
        geom_vline(xintercept = 500) + ggtitle('Genespercell'))
    # Visualize the distribution of genes detected per cell via boxplot
    print(ggplot(obj@meta.data, aes(x=Phenotype, y=log10(nFeature_RNA), fill=Phenotype)) + 
        geom_boxplot() + 
		    scale_fill_manual(values=c(colors_20)) +
        theme_classic() +
        theme(axis.text.x = element_text(angle = 45, vjust = 1, hjust=1)) +
        theme(plot.title = element_text(hjust=0.5, face="bold")) +
        ggtitle("NCells vs NGenes"))
    # correlation between genes detected and number of UMIs and determine whether strong presence of cells with low numbers of genes/UMIs
    print(ggplot(obj@meta.data, aes(x=nCount_RNA, y=nFeature_RNA, color=mitoRatio)) + 
        geom_point() + 
        scale_color_gradient(low = "gray90", high = "black", limits=c(0,1)) +
        stat_smooth(method=lm) +
        scale_x_log10() + 
        scale_y_log10() + 
        theme_classic() +
        geom_vline(xintercept = 500) +
		geom_hline(yintercept = 5000) +
        geom_hline(yintercept = 250) + ggtitle(paste0('UMIvsGENESpercell  Ncell:: ', ncol(obj))))

	print(cowplot::plot_grid(
		ggplot(obj@meta.data, aes(x=orig.ident, y=nFeature_RNA, fill=orig.ident, group=orig.ident)) + 
			geom_violin(trim=TRUE, scale = 'width') + scale_fill_manual(values=c(colors_20)) +
			theme_bw() + theme(legend.position="none", strip.background =element_blank()),
		ggplot(obj@meta.data, aes(x=orig.ident, y=nCount_RNA, fill=orig.ident, group=orig.ident)) + 
			geom_violin(trim=TRUE, scale = 'width') + scale_fill_manual(values=c(colors_20)) +
			theme_bw() + theme(legend.position="none", strip.background =element_blank()),
		ggplot(obj@meta.data, aes(x=orig.ident, y=mitoRatio, fill=orig.ident, group=orig.ident)) + 
			geom_violin(trim=TRUE, scale = 'width') + scale_fill_manual(values=c(colors_20)) +
			theme_bw() + theme(legend.position="none", strip.background =element_blank()),
		ggplot(obj@meta.data, aes(x=orig.ident, y=RPSRatio, fill=orig.ident, group=orig.ident)) + 
			geom_violin(trim=TRUE, scale = 'width') + scale_fill_manual(values=c(colors_20)) +
			theme_bw() + theme(legend.position="none", strip.background =element_blank()),
		ggplot(obj@meta.data, aes(x=orig.ident, y=log10GenesPerUMI, fill=orig.ident, group=orig.ident)) + 
			geom_violin(trim=TRUE, scale = 'width') + scale_fill_manual(values=c(colors_20)) +
			theme_bw() + theme(legend.position="none", strip.background =element_blank()),
		nrow=2))
	dev.off()
}

get_CellCycleGenes_per_PCs <- function(PCAs){
  plotter <- data.frame(PC=NULL, CellCycleGenes=NULL)
  for(pc in colnames(PCAs)[1:20]){
    b <- names(sort(abs(PCAs[,pc]), decreasing=TRUE)[1:50])
    plotter <- rbind(plotter,data.frame(PC=pc, CellCycleGenes=sum(b %in% c(cc.genes$g2m.genes, cc.genes$s.genes))))
  }
  p <- ggplot(plotter, aes(x=PC, y=CellCycleGenes, fill=PC)) + geom_bar(alpha=0.8, stat="identity") + 
  theme_classic() + theme(legend.position='none', axis.text.x = element_text(angle = 45, vjust = 0.5, hjust=1)) + 
  scale_fill_manual(values=colors_20)
  return(p)
}

how_many_PCs <- function(obj, pdf_name){
  # determine the correct PC number
  # Determine percent of variation associated with each PC
  pct <- obj[["pca"]]@stdev / sum(obj[["pca"]]@stdev) * 100
  # Calculate cumulative percents for each PC
  cumu <- cumsum(pct)
  # Determine which PC exhibits cumulative percent greater than 90% and % variation associated with the PC as less than 5
  co1 <- which(cumu > 90 & pct < 5)[1]
  # Determine the difference between variation of PC and subsequent PC
  co2 <- sort(which((pct[1:length(pct) - 1] - pct[2:length(pct)]) > 0.1), decreasing = T)[1] + 1
  # last point where change of % of variation is more than 0.1%.
  # Minimum of the two calculation
  pcs <- min(co1, co2)
  plot_df <- data.frame(pct = pct, 
           cumu = cumu, 
           rank = 1:length(pct))
  # Elbow plot to visualize 
  pdf(pdf_name)
  print(ggplot(plot_df, aes(cumu, pct, label = rank, color = rank > pcs)) + 
  geom_text() + 
  geom_vline(xintercept = 90, color = "grey") + 
  geom_hline(yintercept = min(pct[pct > 5]), color = "grey") +
  theme_bw())
  dev.off()
  return(pcs)
}

get_cell_distribution <- function(dataset){
	n_clusters <- nrow(dataset)
	if( n_clusters < 20){
		colors <- colors_20
	}else{
		colors <- colorRampPalette(colors_20)(n_clusters)
	}
	p <- ggplot(dataset, aes(x=Cluster, y=Ncells, fill=Cluster)) + geom_bar(alpha=0.8, stat="identity") + 
	theme_bw()  + theme(legend.position='none') + scale_fill_manual(values=c(colors))
	return(p)
}

get_cells_per_cluster <- function(obj){
  n_cells <- FetchData(obj, vars = c(paste0('RNA_snn_res.', seq(0.2,1.2, by=0.2)))) 
  n_cells <- apply(n_cells, 2, table)
  results <- data.frame(Res=NULL, Cluster=NULL, Ncells=NULL)
  for (name in names(n_cells)){
    tmp <- setNames(as.data.frame(t(n_cells[[name]])), c('Res', 'Cluster', 'Ncells'))
    tmp$Res <- name
    results <- rbind(results, tmp)
  }
  return(results)
}
plot_cluster <- function(cluster, plotdata = plotter){
    p <- ggplot() + 
        geom_point(data= plotdata[plotdata$RNA_snn_res.0.6 != cluster, ], mapping = aes(x=umap30_1, y=umap30_2), color='gray85', size=1) + 
        geom_point(data= plotdata[plotdata$RNA_snn_res.0.6 == cluster, ], mapping = aes(x=umap30_1, y=umap30_2), color='red', size=2) + 
        theme_void() + 
        ggtitle(paste0('Cluster ', cluster)) +     
        theme(plot.title = element_text(hjust = 0.5), legend.position = 'none')
    return(p)
}

plot_marker_UMAP <- function(gene, plotdata = plotter){
    tmp_plotter <- plotdata[order(plotdata[[gene]], decreasing = FALSE), ]
    p <- ggplot(tmp_plotter, aes(x=umap30_1, y=umap30_2, color=.data[[gene]])) + 
        geom_point(size=1.5, stroke=0) + 
        theme_void() + 
        scale_color_distiller(palette = "PuBu", direction = 1)  +
        ggtitle(gene) +     
        theme(
          plot.title = element_text(hjust = 0.5), 
          plot.background = element_rect(linetype = "solid"),
          legend.position = 'none')
    return(p)
}

plot_marker_violin <- function(gene, plotdata = plotter){
    p <- ggplot(plotter, aes(x=RNA_snn_res.0.6, y=.data[[gene]], fill=RNA_snn_res.0.6)) + 
        geom_violin(trim=TRUE, scale = 'width') + scale_color_manual(values=c(colors_20)) +
			  # theme_bw() + theme(legend.position="none", strip.background =element_blank()),
        theme_classic() + 
        scale_fill_manual(values = colors_20)  +
        ggtitle(gene) + 
        theme(
          plot.title = element_text(hjust = 0.5), 
          plot.background = element_rect(linetype = "solid"),
          legend.position = 'none')
    return(p)
}


# Load the data
data <- Read10X("./Data/PBMC/filtered_gene_bc_matrices/hg19/")
seurat_obj <- CreateSeuratObject(counts = data, project = "pbmc3k", min.cells = 3, min.features = 200)

# QC metrics
seurat_obj$log10GenesPerUMI <- log10(seurat_obj$nFeature_RNA) / log10(seurat_obj$nCount_RNA)
seurat_obj$mitoRatio <- PercentageFeatureSet(object = seurat_obj, pattern = "^MT-")
seurat_obj$RPSRatio  <- PercentageFeatureSet(object = seurat_obj, pattern = "^RP[SL]")
seurat_obj$mitoRatio <- seurat_obj@meta.data$mitoRatio / 100
seurat_obj$RPSRatio  <- seurat_obj@meta.data$RPSRatio / 100
seurat_obj$Phenotype <- seurat_obj$orig.ident

plot_stats(seurat_obj, './Plots/Prefilter.pdf')

filtered_seurat <- subset(x = seurat_obj, 
            subset= 
            (nCount_RNA >= 1000) & # discard cells with less than 1000 reads
            (nFeature_RNA >= 300) & # discard cells with less than 300 genes
            (log10GenesPerUMI > 0.80) & # discard cells with high number of genes detected per UMI
            (mitoRatio < 0.20))


plot_stats(filtered_seurat, './Plots/Postfilter.pdf')

# CC analysis ##################################################################
seurat_phase <- NormalizeData(filtered_seurat)
seurat_phase <- CellCycleScoring(seurat_phase, 
            g2m.features = cc.genes$g2m.genes, 
            s.features = cc.genes$s.genes)
seurat_phase <- FindVariableFeatures(seurat_phase, 
            selection.method = "vst",
            nfeatures = 2000, 
            verbose = FALSE)
# Scale the counts
seurat_phase <- ScaleData(seurat_phase)
seurat_phase <- RunPCA(seurat_phase, features = c(cc.genes$s.genes, cc.genes$g2m.genes))
seurat_phase <- RunUMAP(seurat_phase, reduction = "pca", dims = 1:30)
pdf('./Plots/OriginCellCycle.pdf')
print(DimPlot(seurat_phase,
    reduction = "pca",
    group.by= "Phase"))
print(DimPlot(seurat_phase,
    reduction = "pca",
    group.by= "Phase",
    split.by = "Phase"))
print(get_CellCycleGenes_per_PCs(Loadings(seurat_phase[['pca']])))
print(FeaturePlot(seurat_phase, features = c( 'S.Score', 'G2M.Score'), order = TRUE) & NoLegend())
dev.off()



seurat_phase <- ScaleData(seurat_phase, vars.to.regress = c("S.Score", "G2M.Score"))
seurat_phase <- RunPCA(object = seurat_phase)
seurat_phase <- RunUMAP(seurat_phase, reduction = "pca", dims = 1:30)
pdf('./Plots/RegressedCellCycle.pdf')
print(DimPlot(seurat_phase,
    reduction = "pca",
    group.by= "Phase", split.by='Phenotype'))
print(DimPlot(seurat_phase,
    reduction = "pca",
    group.by= "Phase",
    split.by = "Phase"))
print(get_CellCycleGenes_per_PCs(Loadings(seurat_phase[['pca']])))
print(FeaturePlot(seurat_phase, features = c( 'S.Score', 'G2M.Score'), order = TRUE) & NoLegend())
dev.off()

## Kahoot do we need to normalize by CC?

################################################################################

# Decide on the number of PCs to use, and run dimensionality reduction and clustering

filtered_seurat <- NormalizeData(filtered_seurat)
filtered_seurat <- CellCycleScoring(filtered_seurat, 
            g2m.features = cc.genes$g2m.genes, 
            s.features = cc.genes$s.genes)
# filtered_seurat <- ScaleData(filtered_seurat, vars.to.regress = c("S.Score", "G2M.Score"))
filtered_seurat <- ScaleData(filtered_seurat)
filtered_seurat <- FindVariableFeatures(filtered_seurat, selection.method = "vst", nfeatures = 2000, verbose = FALSE)
filtered_seurat <- RunPCA(object = filtered_seurat)

pdf('./Plots/Dims4umap.pdf', width=12, height=10)
print(ElbowPlot(filtered_seurat))
print(DimHeatmap(filtered_seurat, dims = 1:10, cells = 500, balanced = TRUE))
print(DimHeatmap(filtered_seurat, dims = 11:20, cells = 500, balanced = TRUE))
print(VizDimLoadings(filtered_seurat, dims = 1:12, reduction = "pca"))
# print(VizDimLoadings(filtered_seurat, dims = 11:20, reduction = "pca"))
dev.off()

PCA_dims <- how_many_PCs(filtered_seurat,'./Plots/NumPCs.pdf')

filtered_seurat <- FindNeighbors(object = filtered_seurat, dims = 1:PCA_dims)
filtered_seurat <- FindClusters(object = filtered_seurat, resolution = c(0.1, 0.4, 0.6, 0.8, 1.0,1.5))

message('RUN UMAP')
filtered_seurat <- RunUMAP(filtered_seurat, reduction = "pca", dims = 1:2, reduction.name = paste0("umap_2" ), reduction.key = paste0("umap_",PCA_dims ))
filtered_seurat <- RunUMAP(filtered_seurat, reduction = "pca", dims = 1:4, reduction.name = paste0("umap_4" ), reduction.key = paste0("umap_",PCA_dims ))
filtered_seurat <- RunUMAP(filtered_seurat, reduction = "pca", dims = 1:PCA_dims, reduction.name = paste0("umap_",PCA_dims ), reduction.key = paste0("umap_",PCA_dims ))
filtered_seurat <- RunUMAP(filtered_seurat, reduction = "pca", dims = 1:30, reduction.name = "umap_30", reduction.key = "umap_30")
filtered_seurat <- RunUMAP(filtered_seurat, reduction = "pca", dims = 1:50, reduction.name = "umap_50", reduction.key = "umap_50")

pdf('./Plots/Umap_Dimss.pdf', 8,8)
  cowplot::plot_grid(
  DimPlot(filtered_seurat,  reduction =  "umap_2" , group.by = "Phenotype",  cols = colors_20) + ggtitle('UMAP with 2 PCs') + theme(legend.position="none"),
  DimPlot(filtered_seurat,  reduction =  "umap_4" , group.by = "Phenotype",  cols = colors_20) + ggtitle('UMAP with 4 PCs') + theme(legend.position="none"),
  DimPlot(filtered_seurat,  reduction =  paste0("umap_",PCA_dims ) , group.by = "Phenotype",  cols = colors_20) + ggtitle(paste0('UMAP with ', PCA_dims, ' PCs')) + theme(legend.position="none"),
  DimPlot(filtered_seurat,  reduction = "umap_30", group.by = "Phenotype",  cols = colors_20) + ggtitle('UMAP with 30 PCs') + theme(legend.position="none"),
  DimPlot(filtered_seurat,  reduction = "umap_50", group.by = "Phenotype",  cols = colors_20) + ggtitle('UMAP with 50 PCs') + theme(legend.position="none"),
  nrow=2)
dev.off()

pdf('./Plots/QC_Stats.pdf')
  print(DimPlot(filtered_seurat,  reduction = "umap_30", group.by = "orig.ident",  cols = colors_20) ) 
  features <-  c('nFeature_RNA', 'nCount_RNA', 'mitoRatio', 'RPSRatio', 'log10GenesPerUMI')
  print(FeaturePlot(filtered_seurat, features = features, reduction = "umap_30", order = TRUE) & NoLegend())
dev.off()

pdf('./Plots/AllResUmaps.pdf', height = 8)
print(clustree(filtered_seurat@meta.data, prefix = "RNA_snn_res."))
populations <- get_cells_per_cluster(filtered_seurat)
for (res in (paste0('RNA_snn_res.', seq(0.4,1.0, by=0.2)))){
  if(!res %in% names(filtered_seurat@meta.data)){
    next
  }
  message(res)
  Idents(object = filtered_seurat) <- res
  n_clusters <- length(levels(populations[populations$Res == res,'Cluster']))

  print(
    cowplot::plot_grid(
    DimPlot(filtered_seurat,
      reduction = "umap_30",
      label = TRUE,
      pt.size = 1.5, 
      label.size = 6,
      group.by = res,
      cols= colors_20) + ggtitle(paste0('Resolution::',res)),
    get_cell_distribution(populations[populations$Res == res,]),
    nrow=2, rel_heights = c(3,1)
    )
  )
}
dev.off()




# Based on blindly DEG genes
Idents(filtered_seurat) <- 'RNA_snn_res.0.6'
markers <- FindAllMarkers(filtered_seurat, only.pos = TRUE, logfc.threshold = 0.25) #min.pct = 0.25
markers <- markers[markers$p_val_adj < 0.05, ]
# remove mitochondrial and ribosomal genes if we are not interested in them
markers <- markers[!grepl('^RP[SL]', markers$gene), ]
markers <- markers[!grepl('^MT-', markers$gene), ]
markers <- split(markers, f = markers$cluster)

genes_2_plot <- list()
for(cluster in names(markers)){
  tmp <- markers[[cluster]]
  tmp <- tmp[order(tmp$avg_log2FC, decreasing = TRUE), ]
  genes_2_plot[[cluster]] <-  tmp[1:5, 'gene']
}

pdf('./Plots/Markers_UMAP.pdf', width=3*8, height=3*8)
plotter <- FetchData(filtered_seurat, vars = c( unlist(genes_2_plot) ,  'umap30_1', 'umap30_2', 'RNA_snn_res.0.6'))
cowplot::plot_grid(
    cowplot::plot_grid(plotlist = c(list(plot_cluster('0')), lapply(genes_2_plot[['0']], plot_marker_UMAP)), ncol=6),
    cowplot::plot_grid(plotlist = c(list(plot_cluster('1')), lapply(genes_2_plot[['1']], plot_marker_UMAP)), ncol=6),
    cowplot::plot_grid(plotlist = c(list(plot_cluster('2')), lapply(genes_2_plot[['2']], plot_marker_UMAP)), ncol=6),
    cowplot::plot_grid(plotlist = c(list(plot_cluster('3')), lapply(genes_2_plot[['3']], plot_marker_UMAP)), ncol=6),
    cowplot::plot_grid(plotlist = c(list(plot_cluster('4')), lapply(genes_2_plot[['4']], plot_marker_UMAP)), ncol=6),
    cowplot::plot_grid(plotlist = c(list(plot_cluster('5')), lapply(genes_2_plot[['5']], plot_marker_UMAP)), ncol=6),
    cowplot::plot_grid(plotlist = c(list(plot_cluster('6')), lapply(genes_2_plot[['6']], plot_marker_UMAP)), ncol=6),
    cowplot::plot_grid(plotlist = c(list(plot_cluster('6')), lapply(genes_2_plot[['7']], plot_marker_UMAP)), ncol=6),
nrow=8)
dev.off()


marker_list <- list(
  Naive_CD4_T= c('IL7R' , 'CCR7'),
	CD14_Mono = c('CD14' ,  'LYZ'),
  B = c('MS4A1' , 'CD79A'),
  CD8_T = c('CD8A' , 'CD8B'),
  FCGR3A_Mono = c('FCGR3A' ,  'MS4A7'),
  NK = c('GNLY' ,  'NKG7'),
  DC = c('FCER1A' ,  'CST3'),
  Platelet = c('PPBP')
)

plotter <- FetchData(filtered_seurat, vars = c( unlist(marker_list) ,  'umap30_1', 'umap30_2', 'RNA_snn_res.0.6'))
pdf('./Plots/Markers_UMAP_Canonical.pdf')
for (ct in names(marker_list)){
  markers <- marker_list[[ct]]
  print(cowplot::plot_grid(
      cowplot::plot_grid(plotlist =lapply(c(markers), plot_marker_UMAP), ncol = length(markers)) + ggtitle(ct),
      cowplot::plot_grid(plotlist =lapply(c(markers), plot_marker_violin), ncol = length(markers)),
    nrow=2, rel_heights = c(3,2)))
}
dev.off()



# Two clusters are very similar in terms of their marker genes. We can merge them and re-plot the UMAP to see if they are really similar.
# or we can study their differences in more detail by looking at the DE genes between them and the GSEA.
# Naive_CD4_T <- clusters 0 and 1

markers_0Vs1 <- FindMarkers(filtered_seurat, ident.1 = 0, ident.2 = 1, logfc.threshold = 0.25, min.pct = 0.25)
markers_0Vs1 <- markers_0Vs1[markers_0Vs1$p_val_adj < 0.05, ]
genes_ranked <- markers_0Vs1[order(markers_0Vs1$avg_log2FC, decreasing = TRUE),]
genes_ranked <- setNames(genes_ranked$avg_log2FC, rownames(genes_ranked))


pathways <- fgsea::gmtPathways('./Data/c5.go.bp.v2026.1.Hs.symbols.gmt')
gsea <- fgsea::fgseaMultilevel(pathways = pathways, stats = genes_ranked)
gsea <- gsea[gsea$padj < 0.05, ]

pdf('./Plots/GSEA_0vs1.pdf', width=8, height=10)
ggplot(gsea, aes(x=reorder(pathway, NES), y=NES, fill=NES > 0)) + 
  geom_point(size = 8, shape = 21) + 
  coord_flip() + 
  theme_bw() + 
  scale_x_discrete(labels = function(x) stringr::str_wrap(gsub('_', ' ', x), width = 25)) +
  scale_fill_manual(values = c("#3288BD", "#9E0142")) +
  theme(legend.position = 'none') + 
  ggtitle('GSEA of cluster 0 vs cluster 1')
dev.off()





pdf('./Plots/DE_1vs1.pdf', width=8, height=8)
markers <-  c("CD3D", "CD4", "CD8A")
plotter <- FetchData(filtered_seurat, vars = c(markers,  'umap30_1', 'umap30_2', 'RNA_snn_res.0.6'))
  print(cowplot::plot_grid(
      cowplot::plot_grid(plotlist =lapply(c(markers), plot_marker_UMAP), ncol = length(markers)) ,
      cowplot::plot_grid(plotlist =lapply(c(markers), plot_marker_violin), ncol = length(markers)),
    nrow=2, rel_heights = c(3,2)))
dev.off()