set.seed(42)

colors_20 <- c("#1f77b4", "#aec7e8", "#ff7f0e", "#ffbb78", "#2ca02c", "#98df8a", "#d62728",
"#ff9896", "#9467bd", "#c5b0d5", "#8c564b", "#c49c94", "#e377c2", "#f7b6d2",
"#7f7f7f", "#c7c7c7", "#bcbd22", "#dbdb8d", "#17becf", "#9edae5")


n_cells <- 5000

# Unimodal distribution (good dataset)
nFeatures_unimodal <- rnorm(n_cells, mean = 2000, sd = 300)
nFeatures_unimodal <- round(pmax(nFeatures_unimodal, 200))  # avoid negative values

# Bimodal distribution (cells + low-quality droplets)
nFeatures_high <- rnorm(n_cells * 0.7, mean = 2000, sd = 300)
nFeatures_low  <- rnorm(n_cells * 0.3, mean = 800,  sd = 150)

nFeatures_bimodal <- round(pmax(c(nFeatures_high, nFeatures_low), 200))



all_cells <- rbind(
	data.frame(Phenotype = rep("A", n_cells), nFeature_RNA = nFeatures_unimodal), 
	data.frame(Phenotype = rep("B", n_cells), nFeature_RNA = nFeatures_bimodal))

pdf("./Plots/Test.pdf", width=6, height=4)
	ggplot(all_cells, aes(x=Phenotype, y=nFeature_RNA, fill=Phenotype, group=Phenotype)) + 
			geom_violin(trim=TRUE, scale = 'width') + 
			geom_boxplot(width=0.05, fill="white") +
			scale_fill_manual(values=c("#1f77b4", "#ff7f0e")) +
			theme_bw() + theme(legend.position="none", strip.background =element_blank())
dev.off()






data <- GetAssayData(object = filtered_seurat, assay = "RNA", layer = "data")
sd_genes <- apply(data, 1, sd)
mean_genes <- apply(data, 1, mean)
var_genes <- apply(data, 1, var)
pdf('./Plots/MeanVsSD.pdf')
ggplot(data.frame(mean = mean_genes, sd = sd_genes), aes(x=mean, y=sd)) + geom_point() + theme_bw()
ggplot(data.frame(mean = mean_genes, var_genes = var_genes), aes(x=mean, y=var_genes)) + geom_point() + theme_bw()
dev.off()


set.seed(1)

# number of cells
n_cells <- 200
cells <- 1:n_cells

# 1. Housekeeping gene: stable expression
gene_house <- rnorm(n_cells, mean = 8, sd = 0.3)

# 2. Cell type marker: expressed only in subset
gene_marker <- rnorm(n_cells, mean = 0.5, sd = 0.2)
marker_cells <- 80:140
gene_marker[marker_cells] <- rnorm(length(marker_cells), mean = 10, sd = 0.5)

# 3. Lowly expressed noisy gene
gene_noisy <- abs(rnorm(n_cells, mean = 0.2, sd = 1.5))

plotter <- data.frame(
  Cell = cells,
  Housekeeping = gene_house,
  Marker = gene_marker,
  Noisy = gene_noisy
)

plotter <- reshape2::melt(plotter, id.vars = 'Cell', variable.name = 'Gene', value.name = 'Expression') 

pdf('./Plots/SimulatedGenes.pdf', height=5, width=7)
ggplot(plotter, aes(x=Cell, y=Expression, color=Gene)) + 
geom_line() + 
scale_color_brewer(palette = "Set1") +
facet_wrap(~Gene, ncol=1) +
theme_bw() + theme(legend.position = 'none')
dev.off()






# Load the data
data <- Read10X("./Data/mouse_brain/filtered_feature_bc_matrix/")
seurat_obj <- CreateSeuratObject(counts = data, project = "mouse_brain", min.cells = 3, min.features = 200)

# QC metrics
seurat_obj$log10GenesPerUMI <- log10(seurat_obj$nFeature_RNA) / log10(seurat_obj$nCount_RNA)
seurat_obj$mitoRatio <- PercentageFeatureSet(object = seurat_obj, pattern = "^Mt")
seurat_obj$RPSRatio  <- PercentageFeatureSet(object = seurat_obj, pattern = "^Rp[sl]")
seurat_obj$mitoRatio <- seurat_obj@meta.data$mitoRatio / 100
seurat_obj$RPSRatio  <- seurat_obj@meta.data$RPSRatio / 100
seurat_obj$Phenotype <- seurat_obj$orig.ident
plot_stats(seurat_obj, './Plots/Prefilter.pdf')
filtered_seurat <- subset(x = seurat_obj, 
            subset= 
            (nCount_RNA >= 1000) &
			(nCount_RNA <= 20000) & # discard cells with less than 1000 reads
            (nFeature_RNA >= 1200) & # discard cells with less than 300 genes
            (log10GenesPerUMI > 0.80) & # discard cells with high number of genes detected per UMI
            (mitoRatio < 0.20))
plot_stats(filtered_seurat, './Plots/Postfilter.pdf')

filtered_seurat <- NormalizeData(filtered_seurat)
filtered_seurat <- ScaleData(filtered_seurat)
filtered_seurat <- FindVariableFeatures(filtered_seurat, selection.method = "vst", nfeatures = 2000, verbose = FALSE)
filtered_seurat <- RunPCA(object = filtered_seurat)

filtered_seurat <- FindNeighbors(object = filtered_seurat, dims = 1:20)
filtered_seurat <- FindClusters(object = filtered_seurat, resolution = c(0.1, 0.5, 1.0, 1.5))
filtered_seurat <- RunUMAP(filtered_seurat, reduction = "pca", dims = 1:30)


plotter <- FetchData(filtered_seurat, vars = c("umap_1", "umap_2", "RNA_snn_res.0.1", "RNA_snn_res.1.5"))

pdf('./Plots/DimRed.pdf', width=5, height=8)
UMAP_centroids_1 <- setNames(data.frame(aggregate(cbind(umap_1, umap_2) ~ `RNA_snn_res.0.1`, data = plotter, mean)), 
                    c('RNA_snn_res.0.1', 'umap_1', 'umap_2'))
UMAP_centroids_2 <- setNames(data.frame(aggregate(cbind(umap_1, umap_2) ~ `RNA_snn_res.1.5`, data = plotter, mean)), 
                    c('RNA_snn_res.1.5', 'umap_1', 'umap_2'))
cowplot::plot_grid(
ggplot(plotter, aes(x=umap_1, y=umap_2, color=RNA_snn_res.0.1)) + 
	geom_point(size=0.5, stroke=0) +
	scale_color_manual(values = colors_20) +
	guides(color = guide_legend('Clusters', nrow = 2, override.aes = list(size = 3))) +
	geom_text(data=UMAP_centroids_1, 
  			aes(x=umap_1, y=umap_2, label=RNA_snn_res.0.1),
            size = 3, color = 'black', fontface = 'bold', show.legend = FALSE ) +
	theme_classic() + theme(legend.position = 'bottom') 
	, 
	ggplot(plotter, aes(x=umap_1, y=umap_2, color=RNA_snn_res.1.5)) + 
		geom_point(size=0.5, stroke=0) +
		scale_color_manual(values = sample(colorRampPalette(colors_20)(length(unique(plotter$RNA_snn_res.1.5)))))+
		guides(color = guide_legend('Clusters', nrow = 4, override.aes = list(size = 3))) +
		geom_text(data=UMAP_centroids_2, 
				aes(x=umap_1, y=umap_2, label=RNA_snn_res.1.5),
				size = 3, color = 'black', fontface = 'bold', show.legend = FALSE ) +
		theme_classic() + theme(legend.position = 'bottom')
	,nrow=2)
dev.off()

pdf('./Plots/Clustree_brain.pdf')
clustree(filtered_seurat@meta.data, prefix = "RNA_snn_res.")
# pseudo <- GetAssay(AggregateExpression(filtered_seurat, group.by = "RNA_snn_res.1.5", return.seurat = TRUE))$data
# ComplexHeatmap::Heatmap(cor(pseudo, method = "spearman"))
dev.off()
