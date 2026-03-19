library(Seurat)
library(clustree)
library(ggplot2)


colors_20 <- c("#1f77b4", "#aec7e8", "#ff7f0e", "#ffbb78", "#2ca02c", "#98df8a", "#d62728",
"#ff9896", "#9467bd", "#c5b0d5", "#8c564b", "#c49c94", "#e377c2", "#f7b6d2",
"#7f7f7f", "#c7c7c7", "#bcbd22", "#dbdb8d", "#17becf", "#9edae5")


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





exp.mat <- read.table(file = "./Data/CC_example/nestorawa_forcellcycle_expressionMatrix.txt",
    header = TRUE, as.is = TRUE, row.names = 1)
seurat_object <- CreateSeuratObject(counts = Matrix::Matrix(as.matrix(exp.mat), sparse = TRUE))

# A list of cell cycle markers, from Tirosh et al, 2015, is loaded with Seurat.  We can
# segregate this list into markers of G2/M phase and markers of S phase
s.genes <- cc.genes$s.genes
g2m.genes <- cc.genes$g2m.genes

# Create our Seurat object and complete the initalization steps
seurat_object <- NormalizeData(seurat_object)
seurat_object <- FindVariableFeatures(seurat_object, selection.method = "vst")
seurat_object <- ScaleData(seurat_object, features = rownames(seurat_object))


seurat_object <- RunPCA(seurat_object, ndims.print = 6:10, nfeatures.print = 10)
seurat_object <- CellCycleScoring(seurat_object, s.features = s.genes, g2m.features = g2m.genes, set.ident = TRUE)
seurat_object <- RunPCA(seurat_object, features = c(s.genes, g2m.genes))


pdf("./Plots/CC_PCA_raw.pdf", width=6, height=4)
	plotter <- FetchData(seurat_object, vars = c("PC_1", "PC_2", "Phase"))
	ggplot(plotter, aes(x = PC_1, y = PC_2, color = Phase)) + 
	geom_point(size =1) + scale_color_brewer(palette = "Set1") +
	theme_classic()
	ggplot(plotter, aes(x = PC_1, y = PC_2, color = Phase)) + 
	geom_point(size =1) + scale_color_brewer(palette = "Set1") +
	facet_wrap(~Phase) +
	theme_classic()
	
	get_CellCycleGenes_per_PCs(Loadings(seurat_object[['pca']]))
dev.off()

# This may take a while.... 10 min recease?
seurat_object <- ScaleData(seurat_object, vars.to.regress = c("S.Score", "G2M.Score"), features = rownames(seurat_object))
seurat_object <- RunPCA(seurat_object, features = VariableFeatures(seurat_object), nfeatures.print = 10)

pdf("./Plots/CC_PCA_corrected.pdf", width=6, height=4)
	plotter <- FetchData(seurat_object, vars = c("PC_1", "PC_2", "Phase"))
	ggplot(plotter, aes(x = PC_1, y = PC_2, color = Phase)) + 
	geom_point(size =1) + scale_color_brewer(palette = "Set1") +
	theme_classic()
	ggplot(plotter, aes(x = PC_1, y = PC_2, color = Phase)) + 
	geom_point(size =1) + scale_color_brewer(palette = "Set1") +
	facet_wrap(~Phase) +
	theme_classic()
		
	get_CellCycleGenes_per_PCs(Loadings(seurat_object[['pca']]))
dev.off()


