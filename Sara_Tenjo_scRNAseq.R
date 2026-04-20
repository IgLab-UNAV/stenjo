# scRNAseq analysis script
# Library loading
library(Seurat)
library(SeuratData)
library(SeuratObject)
library(dplyr)
library(patchwork)
library(glmGamPoi)
library(ggplot2)
library(sctransform)
library(Matrix)
library(scales)
library(cowplot)
# Set max memory to 4 Gb:
options(future.globals.maxSize = 4000 * 1024^2)
#-------------------------------------------------------------------------------------------------------
source('funciones.R')
source('Annotation_markers.R')
# getwd()
folder <- "CD36_dim"
muestra <- "pBIC10"
### INPUT FROM SCALEBIO.RNA####
P31 <- readRDS("~/TFG/SingleCell_pBIC_pBIC10/P31.rds")
objeto<- as.Seurat(P31, counts = "counts", data = "logcounts")
objeto
head(objeto)
# Change orig.ident:
objeto$orig.ident <- folder
objeto$orig.ident <- folder

objeto$Sample <- muestra
head(objeto)
#-------------------------------------------------------------------------------------------------------
# Visualizations and filtering of each duplicate:
# Add to meta.data the number of genes per UMI for each cell to metadata:
objeto$log10GenesPerUMI <- log10(objeto$nFeature_RNA) / log10(objeto$nCount_RNA)
# Compute percentage of mitochondrial reads (mitoRatio) and add to meta.data:
objeto$mitoRatio <- PercentageFeatureSet(object = objeto, pattern = "^mt-")
summary(objeto$mitoRatio) # Must be converted to %
objeto$mitoRatio <- objeto@meta.data$mitoRatio / 100
head(objeto)
# Make 'Sample' the default identity:
Idents(objeto) <- "Sample"
# Check
levels(Idents(objeto))
#-------------------------------------------------------------------------------------------------------
# We are now going to perform some visualizations in order to get an idea of the #thresholds
# for filtering. First, create the 'metadata' dataframe:
metadata <- objeto@meta.data
# Visualize the number UMIs/transcripts per cell with threshold at 800 UMIs
metadata %>% 
  ggplot(aes(color=Sample, x=nCount_RNA, fill= Sample)) + 
  geom_density(alpha = 0.2) + 
  scale_x_log10() + 
  theme_classic() +
  ylab("Cell density") +
  geom_vline(xintercept = 2000)
# -------------------------------------------------------------------------------------------------------
# Visualize the distribution of genes detected per cell via histogram, with threshold at 700 genes:
metadata %>% 
  ggplot(aes(color=Sample, x=nFeature_RNA, fill= Sample)) + 
  geom_density(alpha = 0.2) + 
  theme_classic() +
  scale_x_log10() +
  geom_vline(xintercept = 750)
# -------------------------------------------------------------------------------------------------------
# Visualize the overall complexity of the gene expression by visualizing the genes detected per UMI (novelty score)
# with threshold at 0.83:
metadata %>%
  ggplot(aes(x=log10GenesPerUMI, color = Sample, fill=Sample)) +
  geom_density(alpha = 0.2) +
  theme_classic() +
  geom_vline(xintercept = 0.77)
# -------------------------------------------------------------------------------------------------------
# Visualize the distribution of mitochondrial gene expression detected per cell (threshold at 0.05%):
metadata %>% 
  ggplot(aes(color=Sample, x=mitoRatio, fill=Sample)) + 
  geom_density(alpha = 0.2) + 
  # scale_x_log10() +
  theme_classic() +
  geom_vline(xintercept = 0.05)
library(scater)
example_sce <- addPerCellQC(P31, 
                            subsets=list(Mito=grep("mt-", rownames(P31))))
plotColData(example_sce, x = "sum", y="detected") 
plotColData(example_sce, x = "sum", y="subsets_Mito_percent")
plotTSNE(example_sce)
# -------------------------------------------------------------------------------------------------------
# Visualize the correlation between genes detected and number of UMIs and determine whether strong presence of cells
# with low numbers of genes/UMIs. Thresholds at 1000 genes and 1200 UMIs:
metadata %>% 
  ggplot(aes(x=nCount_RNA, y=nFeature_RNA, color=mitoRatio)) + 
  geom_point() + 
  scale_colour_gradient(low = "gray90", high = "black") +
  stat_smooth(method=lm) +
  scale_x_log10() + 
  scale_y_log10() + 
  theme_classic() +
  geom_vline(xintercept = 2800) +
  geom_hline(yintercept = 750) +
  facet_wrap(~orig.ident)
# We see some cells in the bottom that could be filtered.
# -------------------------------------------------------------------------------------------------------
# Filter out low quality cells using selected thresholds - these will change with experiment
# In the tutorial, they use 500 counts and 250 genes, I customize the thresholds here:
filtered_seurat <- subset(x = objeto, 
                          subset= (nCount_RNA > 2000) & 
                            (nFeature_RNA > 750) & 
                            (log10GenesPerUMI > 0.77) & 
                            (mitoRatio < 0.05))

# -------------------------------------------------------------------------------------------------------
filtered_seurat

summary(filtered_seurat@meta.data$mitoRatio) # There should not be any cell with > the threshold

# -------------------------------------------------------------------------------------------------------
# Now let's extract the counts matrix in order to filter out cells with zero counts:
counts <- LayerData(object = objeto, assay = 'RNA', layer = "counts")
dim(counts)
# Output a logical matrix specifying for each gene on whether or not there are more than zero counts per cell
nonzero <- counts >= 1
nonzero[1:5,1:3]
# Sums all TRUE values from this matrix and returns TRUE if there are >=50 TRUE values per gene (i.e. more than
# 50 cells with at least one count). Check how many genes are left:
table(Matrix::rowSums(nonzero) >= 5)
# Keep those genes only:
keep_genes <- Matrix::rowSums(nonzero) >= 5
table(keep_genes)
# Select those genes in the counts matrix:
filtered_counts <- counts[keep_genes, ]
# Create again the Seurat objet only with these genes:
objeto <- CreateSeuratObject(filtered_counts, meta.data = filtered_seurat@meta.data)
dim(objeto)
head(objeto)
Idents(objeto) <- "Sample"
levels(Idents(objeto))
# Check distirbution fo values in both samples:
VlnPlot(objeto, features = c("nFeature_RNA", "nCount_RNA", "log10GenesPerUMI", "mitoRatio"),
        ncol = 4) 
# -------------------------------------------------------------------------------------------------------
# Visualize again as above for nFeature, nCount and mitoRatio:
metadata <- objeto@meta.data

ggplot(metadata) +
  geom_point(aes(x=nCount_RNA, y=nFeature_RNA, fill=mitoRatio > 0.05), shape=21, alpha=0.4)+
  stat_smooth(aes(x=nCount_RNA, y=nFeature_RNA, fill=mitoRatio > 0.05), method=lm, color='darkcyan')+
  scale_x_log10() +
  scale_y_log10() +
  theme_classic() +
  facet_grid(.~Sample) +
  geom_vline(xintercept = 200,color="blue",linetype="dotted")+
  geom_hline(yintercept= 200,color="blue", linetype="dotted")

# -------------------------------------------------------------------------------------------------------
# Compute the proportion of counts of each gene per cell.
# Use sparse matrix operations (if your dataset is large, doing matrix divisions the regular way will take a very long time).
counts <- LayerData(object = objeto, assay = 'RNA', layer = "counts")
dim(counts)
counts@x <- counts@x / rep.int(colSums(counts), diff(counts@p)) * 100
# Show the 20 top genes (% counts per cell):
most_expressed <- order(Matrix::rowSums(counts), decreasing = T)[20:1]
boxplot(as.matrix(t(counts[most_expressed, ])),
        cex = 0.1, las = 1, xlab = "Percent counts per cell",
        col = (scales::hue_pal())(20)[20:1], horizontal = TRUE)

# No mitochondrial (only mt-Nd4) or ribosomal genes are responsible for cells with high % of UMIs, so fine.
# -------------------------------------------------------------------------------------------------------
# CELL-CYCLE SCORING ####
#Normalize and scale. This will create the 'data' layer (normalize) and scale.data layer (scale) in the 'RNA' assay:
objeto <- NormalizeData(objeto)
objeto
# Perform cell cycle scoring after Log-normalization. We use the in-built list of genes involved in
# cell cycle (cc.genes) from Seurat (an alternative would be using the cell.cycle.markers.R script):
str(cc.genes)
g2m.features = cc.genes$g2m.genes
s.features = cc.genes$s.genes
# Package "babelgene" should be installed previously:
s.features <- babelgene::orthologs(s.features, species = "mouse")$symbol
g2m.features <- babelgene::orthologs(g2m.features, species = "mouse")$symbol
seurat_phase <- CellCycleScoring(objeto,
                                 g2m.features = g2m.features,
                                 s.features = s.features)
# ATTENTION: we create a new Seurat object. We will pass the annotations to 'objeto' #later.
head(seurat_phase@meta.data)
VlnPlot(seurat_phase, features = c("S.Score", "G2M.Score"), group.by = "Sample", ncol = 2, pt.size = .1)
# Identify the 2000 most variable genes, scale, view, perform PCA and compare cell cycle phases:
seurat_phase <- FindVariableFeatures(seurat_phase, 
                                     selection.method = "vst",
                                     nfeatures = 2000, 
                                     verbose = FALSE)
# Identify the 15 most highly variable genes
ranked_variable_genes <- VariableFeatures(seurat_phase)
top_genes <- ranked_variable_genes[1:15]
top_genes

# Plot the average expression and variance of these genes With labels to indicate which genes are in the top 15
p <- VariableFeaturePlot(seurat_phase)
LabelPoints(plot = p, points = top_genes, repel = TRUE)
# Scale
seurat_phase <- ScaleData(seurat_phase)
seurat_phase # Check the new 'scale.data' layer
# Perform PCA
seurat_phase <- RunPCA(seurat_phase, verbose = F)

# Plot the PCA colored by cell cycle phase
DimPlot(seurat_phase,
        reduction = "pca",
        split.by = "Phase")
# -------------------------------------------------------------------------------------------------------
# Check quartile values of mitoRatio
summary(seurat_phase@meta.data$mitoRatio)
# Turn mitoRatio into categorical factor vector based on quartile values:
seurat_phase@meta.data$mitoFr <- cut(seurat_phase@meta.data$mitoRatio, 
                                     breaks=c(-Inf, 0.0107476, 0.0143538, 0.0196838, Inf), 
                                     labels=c("Low","Medium","Medium high", "High"))

DimPlot(seurat_phase,
        reduction = "pca",
        split.by = "mitoFr")
# That shows that cells with High mitoRatio (apoptosis) are mostly in G1. 
# Decide to regress by mitoRatio and Phase when performing SCTransform later.
# -------------------------------------------------------------------------------------------------------
table(rownames(objeto@meta.data) == rownames(seurat_phase@meta.data)) # check that both objects have the same cell names
# Now add the 'Phase' column from 'seurat_phase' to 'objeto'
objeto@meta.data$Phase <- seurat_phase@meta.data$Phase
objeto # Note that 'objeto' is normalized but NOT scaled.
head(objeto)

# -------------------------------------------------------------------------------------------------------
## DoubletFinder####
# Run PCA and UMAP on objeto (they were run above on seurat-phase)
# objeto <- readRDS(paste0(folder,"/",muestra,".rds"))
# Calculate the 2000 most variable genes:
dblts <- FindVariableFeatures(objeto,
                              selection.method = "vst",
                              nfeatures = 2000, 
                              verbose = FALSE)
# objeto is normalized, not scaled, so scale before PCA:
dblts
dblts <- ScaleData(dblts)
dblts
dblts <- RunPCA(dblts, verbose = F, npcs = 50)
DimPlot(dblts, reduction = "pca")
dblts <- RunUMAP(dblts, dims = 1:50, verbose = F)
DimPlot(dblts, reduction = "umap")
# -------------------------------------------------------------------------------------------------------
suppressMessages(library(DoubletFinder))
# Can run parameter optimization with paramSweep (takes a looooong time)
sweep.res <- paramSweep(dblts)
sweep.stats <- summarizeSweep(sweep.res, GT = FALSE)
bcmvn <- find.pK(sweep.stats)
# We have to choose the pK corresponding to the highest BCmetric:
View(bcmvn)
# define the expected number of doublet cells (I choose 1% for Scalebio, it's 4% for Cellranger)
nExp <- round(ncol(dblts) * 0.04) # expect 1% doublets
dblts <- doubletFinder(dblts, pN = 0.25, pK = 0.01, nExp = nExp, PCs = 1:50)

# name of the DF prediction can change depending on parameters, so extract the correct column name.
colnames(dblts@meta.data)
DF.name <- colnames(dblts@meta.data)[grepl("DF.classifications_0.25_0.01_332", colnames(dblts@meta.data))]
DF.name
table(dblts@meta.data$DF.classifications_0.25_0.01_332) #or whatever DF.name is.
wrap_plots(
  DimPlot(dblts) + NoAxes(),
  DimPlot(dblts, group.by = DF.name) + NoAxes(),
  ncol = 2
)
# Check that doublets have higher nFeature values than singletons:
VlnPlot(dblts, features = "nFeature_RNA", group.by = DF.name, pt.size = .1)
# Filter out doublets
dblts <- dblts[, dblts@meta.data[, DF.name[1]] == "Singlet"]
dim(dblts)
# Use cell IDs to subset original object 'objeto':
dblts@meta.data |> rownames() |> length()
objeto <- subset(objeto, cells = rownames(dblts@meta.data))
objeto
# -------------------------------------------------------------------------------------------------------
# -------------------ANNOTATION ----------------- ####
levels(objeto)
objeto@meta.data |>  head()
# Check that RNA is default assay.
objeto <- SCTransform(objeto,
                      vars.to.regress = c("Phase","mitoRatio"),
                      vst.flavor = "v2")
# Run PCA
objeto <- RunPCA(objeto, verbose = F)
# Plot PCA
PCAPlot(objeto)  
# Run UMAP
objeto <- RunUMAP(objeto,
                  dims = 1:50,
                  reduction = "pca")
objeto
# Plot UMAP                             
DimPlot(objeto, reduction = 'umap', alpha = 0.6,
        label = TRUE, repel = T, label.size = 4, split.by = 'identity') + NoAxes()
# Determining the number of PCs by hand is time-consuming, the elbowplot should be a better approach:
ElbowPlot(object = objeto, ndims = 50)
objeto <- FindNeighbors(object = objeto, dims = 1:50)
# Determine the clusters for various resolutions                                
objeto <- FindClusters(object = objeto, resolution = c(0.05,0.1,0.15, 0.4))
objeto@meta.data |> head()
DimPlot(objeto, reduction = 'umap', alpha = 0.6, group.by = 'SCT_snn_res.0.15',
        label = TRUE, repel = T, label.size = 4,cols = c25) + NoAxes()
# -------------------------------------------------------------------------------------------------------
# MANUAL ANNOTATION
# Use list of known celltype markers

DotPlot(objeto, genes.manual, scale.max = 50,
        assay = "RNA", group.by = 'SCT_snn_res.0.15') + RotatedAxis()
# 
DotPlot(objeto, genes.claude, assay = "RNA",  scale.max = 50,
        group.by = 'SCT_snn_res.0.15') + RotatedAxis()
#-------------------------------------------------------------------------------------------------------
#Confirm also with a more quantitative approach:
Idents(objeto) <- 'SCT_snn_res.0.15'
levels(Idents(objeto))
cell.assign(objeto,manual.markers,"SCT_snn_res.0.15")
cell.assign(objeto,claude.markers,"SCT_snn_res.0.15")
# And with other lists of markers:
nombre <- "Panglao_scBeacon.txt" # Or 
nombre <- "Azi2023_Tonsil-L1.txt"
csv2list(nombre) # This function takes csv files and makes the 'lista' object
cell.assign(objeto,lista,"SCT_snn_res.0.15")
# -------------------------------------------------------------------------------------------------------
# FindAllMarkers compares each cluster against all others in ALL conditions pooled #together:
all.markers <- FindAllMarkers(object = objeto, 
                              only.pos = TRUE,
                              logfc.threshold = 0.1)  
head(all.markers)
table(all.markers$cluster)
all.markers %>% group_by(cluster) %>% dplyr::filter(avg_log2FC > 1) %>% slice_head(n = 50) %>% ungroup() -> top50.markers.df
head(top50.markers.df)
table(top50.markers.df$cluster)
DoHeatmap(subset(objeto, downsample = 100), features = top50.markers.df$gene) + NoLegend()
clusters <- top50.markers.df$gene
nombre <- "PanglaoDB_Augmented_2021.txt" # Or
nombre <- "CellMarker_2024.txt" # Works also well
nombre <- "HuBMAP_ASCTplusB_augmented_2022.txt" # Pretty good
cell.enrichment(clusters,nombre,50)
# -------------------------------------------------------------------------------------------------------
some.markers <- FindMarkers(objeto, ident.1 = 1, ident.2 = 2, test.use = "MAST", logfc.threshold = 1)
head(some.markers)

sig.markers <- dplyr::filter(some.markers, p_val_adj < 0.05 & abs(avg_log2FC) > 2)
sig.markers
degs <- rownames(sig.markers)
DoHeatmap(subset(objeto), features = degs)
# Now rename Idents:
Idents(objeto) <- 'SCT_snn_res.0.15'
levels(Idents(objeto))
objeto <- RenameIdents(object = objeto,
                       "0" = "CD8 T",
                       "1" = "DCs",
                       "2" = "PC",
                       "3" = "Healthy B cells",
                       "4" = "CD4 T",
                       "5" = "Tumoral",
                       "6" = "Monocytes",
                       "7" = "Mep",
                       "8" = "Macrophages",
                       "9" = "NK")
levels(Idents(objeto))
DimPlot(objeto, reduction = 'umap', alpha = 0.6,
        label = TRUE, repel = T, label.size = 4, cols = c25) + NoAxes()

DimPlot(objeto, reduction = 'UMAP', alpha = 0.6, group.by = 'individual_cell_types',
        label = TRUE, repel = T, label.size = 4,cols = c25, split.by = 'identity') + NoAxes()

DimPlot(objeto, reduction = 'umap', alpha = 0.6, group.by = 'detailed_cell_type',
        label = TRUE, repel = T, label.size = 4) + NoAxes()

DimPlot(objeto, reduction = 'umap', alpha = 0.6, group.by = 'sara_anot',
        label = TRUE, repel = T, label.size = 4) + NoAxes()

DimPlot(objeto, reduction="TSNE", group.by="sara_anot", label=TRUE, repel=T, 
        label.size = 4) + NoAxes()

DotPlot(objeto, genes.manual, scale.max = 50,
        assay = "RNA") + RotatedAxis()
# 
# Assign to new column and clean
objeto$sara_anot <- Idents(objeto)
colnames(objeto@meta.data)
# objeto@meta.data <- objeto@meta.data[,-c(13:16)]
head(objeto@meta.data)
FeaturePlot(object = objeto, features = "Cd36", reduction = "umap")

#-------------------------------------------------------------------------------------------------------
# Set 'RNA' as default assay if necessary:
DefaultAssay(objeto) <- "RNA"
levels(Idents(objeto))
Idents(objeto) <- 'orig.ident'
objeto@meta.data |>  head()
# -------------------------------------------------------------------------------------------------------
# Check annotations for non-integrated:
objeto <- ScaleData(objeto)
objeto <- FindVariableFeatures(objeto)
objeto <- RunPCA(objeto, verbose = F)
objeto <- RunUMAP(objeto,
                  dims = 1:50,
                  reduction = "pca")
objeto <- RunTSNE(objeto, dims = 1:50, reduction = "pca")
# Recluster to check number of clusters
objeto <- FindNeighbors(object = objeto, dims = 1:50)
objeto <- FindClusters(object = objeto, resolution = c(0.1, 0.2, 0.4, 0.6))
objeto@meta.data %>% head()
objeto
DimPlot(objeto, reduction = 'umap', alpha = 0.6, group.by = 'RNA_snn_res.0.4',
        label = TRUE, repel = T, label.size = 4) + NoAxes()
DimPlot(objeto, reduction = 'umap', alpha = 0.6, group.by = 'Sample',
        label = TRUE, repel = T, label.size = 4) + NoAxes()
DimPlot(objeto, reduction = 'umap', alpha = 0.6, group.by = 'Manual',
        label = TRUE, repel = T, label.size = 4) + NoAxes()
DimPlot(objeto, reduction = 'umap', alpha = 0.6, group.by = 'SingleR',
        label = TRUE, repel = T, label.size = 4) + NoAxes()
# -------------------------------------------------------------------------------------------------------
##INTEGRATION##
# Original reductions are lost, so recluster. Split into two Seurat objects by Sample:
split_seurat <- SplitObject(objeto, split.by = "Sample")
split_seurat
# 
# Loop to SCT normalize each Sample separately:
for (i in 1:length(split_seurat)) {
  split_seurat[[i]] <- SCTransform(split_seurat[[i]],
                                   vars.to.regress = c("Phase","mitoRatio"),
                                   vst.flavor = "v2")
}
split_seurat
# NOTE THAT THE TOP 10 VARIABLE GENES ARE NOT IDENTICAL IN THE SCT ASSAY (now Active)
split_seurat[[1]]@assays$SCT@var.features |>  head(20)
split_seurat[[2]]@assays$SCT@var.features |>  head(20)
#
# 
# Now integrate split_seurat from a list of 2 into a single object with the default CCA integration:
# Select the most variable features to use for integration
integ_features <- SelectIntegrationFeatures(object.list = split_seurat,
                                            nfeatures = 3000)
# Prepare the SCT list object for integration
split_seurat <- PrepSCTIntegration(object.list = split_seurat,
                                   anchor.features = integ_features)
# Find best buddies - can take a while to run
integ_anchors <- FindIntegrationAnchors(object.list = split_seurat,
                                        normalization.method = "SCT", 
                                        anchor.features = integ_features,
                                        reduction = "cca")
# Integrate across conditions
seurat_integrated <- IntegrateData(anchorset = integ_anchors,
                                   normalization.method = "SCT")
seurat_integrated
head(seurat_integrated@meta.data)
# 
# Run PCA
seurat_integrated <- RunPCA(seurat_integrated, verbose = F)
# Plot PCA
PCAPlot(seurat_integrated, group.by = "Sample")  
# Run UMAP
seurat_integrated <- RunUMAP(seurat_integrated, 
                             dims = 1:50,
                             reduction = "pca",
                             reduction.name = "umap.cca")
seurat_integrated
Idents(seurat_integrated) <- 'orig.ident'
levels(Idents(seurat_integrated))
# Check the original annotations (done separately before integration)
DimPlot(seurat_integrated, alpha = 0.4, reduction = 'umap.cca',
        label = T, repel = T, group.by = 'Sample')+ NoAxes()                           
DimPlot(seurat_integrated, alpha = 0.4, reduction = 'umap.cca',
        label = T, repel = T, group.by = 'Manual')+ NoAxes()                           
DimPlot(seurat_integrated, alpha = 0.4, reduction = 'umap.cca',
        label = T, repel = T, group.by = 'SingleR')+ NoAxes()                           
# 
# Now we should consider whether to annotate again.

#------------------------------------------------------------------------------------------------------- 
# Recluster and reannotate integrated object #
seurat_integrated
DefaultAssay(seurat_integrated) <- 'integrated'
levels(seurat_integrated)
seurat_integrated@meta.data |> head() #REMEMBER THAT 'Manual' CONTAINS THE ORIGINAL ANNOTATIONS
# BUT IT IS NOT A FACTOR UNTIL IT HAS BEEN MADE 'IDENTS'. SO:
Idents(seurat_integrated) <- 'Manual'
levels(seurat_integrated)
seurat_integrated$Manual <- Idents(seurat_integrated)
levels(seurat_integrated$Manual)
str(seurat_integrated@meta.data)
# 
# CLUSTERING 
# Determine the number of PCs by the elbowplot, but we can always get 50 anyway
ElbowPlot(object = seurat_integrated, ndims = 50)
seurat_integrated <- FindNeighbors(object = seurat_integrated, dims = 1:50)
seurat_integrated <- FindClusters(object = seurat_integrated, resolution = c(0.1, 0.2, 0.4, 0.6))
seurat_integrated@meta.data %>% head()
DimPlot(seurat_integrated, group.by = 'integrated_snn_res.0.6',
        reduction = "umap.cca", alpha = 0.6,
        label = TRUE, repel = T, label.size = 4)
# Compare with original annotations (in 'Manual')
DimPlot(seurat_integrated, group.by = 'integrated_snn_res.0.1',
        reduction = "umap.cca",alpha = 0.6,
        label = TRUE, repel = T, label.size = 4)
# 
# Re-annotate:
DotPlot(seurat_integrated, genes.manual, scale.max = 75,
        assay = "SCT", group.by = 'integrated_snn_res.0.1') + RotatedAxis() # assay='integrated' misses lots of genes
DotPlot(seurat_integrated, genes.manual, scale.max = 75,
        assay = "SCT", group.by = 'Manual',
        split.by = 'Sample', 
        cols = c('firebrick','blue')) + RotatedAxis() # assay='integrated' misses lots of genes
# 
levels(seurat_integrated)
Idents(seurat_integrated) <- 'integrated_snn_res.0.1'
seurat_integrated <- RenameIdents(object = seurat_integrated,
                                  "0" = "CD8 T",
                                  "1" = "Healthy B cells",
                                  "2" = "Macrophages",
                                  "3" = "Tumoral",
                                  "4" = "CD4 T",
                                  "5" = "Monocytes",
                                  "6" = "Mep",
                                  "7" = "DCs",
                                  "8" = "NK",
                                  "9" = "Mep"),
seurat_integrated$sara_anot_v2 <- Idents(seurat_integrated)

DimPlot(seurat_integrated,
        reduction = "tsne", alpha = 0.6,
        label = TRUE, repel = T, label.size = 4, group.by = "detailed_cell_type", split.by = "orig.ident")
DimPlot(seurat_integrated,reduction = "umap.cca", alpha = 0.6, label = T, repel = T,
        label.size = 4, group.by = "sara_anot_v2", split.by = "orig.ident")
DimPlot(seurat_integrated,reduction = "tsne", alpha = 0.4, label = F, repel = T,
        label.size = 4, group.by = "sara_anot_v2", split.by = "orig.ident", pt.size = 1.5) + NoAxes()
plot_cd36 <- FeaturePlot(seurat_integrated, features = "Cd36", split.by = "orig.ident", reduction = "tsne", pt.size = 1.5,alpha = 0.3) + NoAxes()
gradient_scale <-scale_color_gradientn(
  colors = c("lightgrey", "salmon", "firebrick"),
  limits = c(-1, 3.22),    
  oob = scales::squish, guide = guide_colorbar(
    title = "Cd36",
    barwidth = 1,
    barheight = 6,
    ticks = TRUE
  ))  
library(patchwork)
wrap_plots(lapply(plot_cd36, function(x) x + gradient_scale))

# FindAllMarkers compares each cluster against all others in ALL conditions pooled together:
#
all.markers <- FindAllMarkers(object = seurat_integrated, 
                              only.pos = TRUE,
                              logfc.threshold = 0.1)  
head(all.markers)
table(all.markers$cluster)
# After lots of comparison between log2FC of 1 vs. 2, and top 50 vs. top100 genes,
# I decide to stick to log2FC > 1 and top50 genes (sorted by adj_p.val) which works best in Enrichr:
all.markers %>% group_by(cluster) %>% dplyr::filter(avg_log2FC > 1) %>% slice_head(n = 50) %>% ungroup() -> top50.markers.df
head(top50.markers.df)
# Check number of genes that pass threshold in each cluster:
table(top50.markers.df$cluster)
# Show top 50 markers for each cluster in a heatmap:
DoHeatmap(subset(seurat_integrated, downsample = 100), features = top50.markers.df$gene) + NoLegend()
# Explore DotPlots for DE genes:
for(i in seq(from = 1, to = length(top50.markers.df$gene), by = 50)) {
  print(DotPlot(seurat_integrated, 
                features = top50.markers.df$gene[i:(i+49)], 
                scale.max = 75,) + RotatedAxis())
}
# -------------------------------------------------------------------------------------------------------
# Using clusterProfiler::enricher on Cell-type signatures:
clusters <- top50.markers.df$gene
nombre <- "PanglaoDB_Augmented_2021.txt" # Or
nombre <- "CellMarker_2024.txt" # Works also well
nombre <- "HuBMAP_ASCTplusB_augmented_2022.txt" # Pretty good
cell.enrichment(clusters,nombre,50)
# For mouse IDs:
nombre <- "m8.all.v2024.1.Mm.symbols.gmt" # Does not work very well
cell.enrichment.mouse(clusters,nombre,50)

#### --- CLEAN AND SAVE --- ####
head(seurat_integrated@meta.data)
colnames(seurat_integrated@meta.data)
seurat_integrated@meta.data <- seurat_integrated@meta.data[,-c(12:16)]
head(seurat_integrated@meta.data)
levels(seurat_integrated)

# -------------------------------------------------------------------------------------------------------
# Save 'seurat_integrated':
saveRDS(seurat_integrated, file = paste0("~/.int.final.v2.rds"))
# 
gc()

#-------------------------------------------------------------------------------------------------------
## Bar chart ##
library(tidyverse)
library(ggplot2)

# Extract metadata from your Seurat object
meta <- seurat_integrated@meta.data

# Calculate percentage of each cell type per sample, grouped by treatment
cell_counts <- meta %>%
  group_by(orig.ident, sara_anot_v2) %>%   # adjust column names to match yours
  summarise(count = n(), .groups = "drop")

cell_totals <- meta %>%
  group_by(orig.ident) %>%
  summarise(total = n(), .groups = "drop")

cell_pct <- cell_counts %>%
  left_join(cell_totals, by = "orig.ident") %>%
  mutate(percentage = (count / total) * 100)

cell_summary <- cell_pct %>%
  group_by(orig.ident, sara_anot_v2) %>%
  summarise(
    mean_pct = mean(percentage),
    sem = sd(percentage) / sqrt(n()),
    .groups = "drop" )

# Plot
ggplot(cell_summary, aes(x = sara_anot_v2, y = mean_pct, fill = orig.ident)) +
  geom_bar(stat = "identity", position = position_dodge(width = 0.8),
           alpha = 0.85, width = 0.7) +
  geom_errorbar(aes(ymin = mean_pct - sem, ymax = mean_pct + sem),
                position = position_dodge(width = 0.8),
                width = 0.25, linewidth = 0.6) +
  # Overlay individual sample points
  geom_point(data = cell_pct,
             aes(x = sara_anot_v2, y = percentage, fill = orig.ident),
             position = position_jitterdodge(jitter.width = 0.15, dodge.width = 0.8),
             shape = 21, size = 1.8, alpha = 0.7) +
  labs(
    title = "Normalized Cell Type Composition by Treatment",
    x = "Cell Type",
    y = "Mean Percentage of Total Cells (%)",
    fill = "Treatment"
  ) +
  theme_classic() +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1),
    legend.position = "right"
  )
Functions
csv2list <- function(x){
  csv <- read.csv(x, header = F)
  rownames(csv) <- csv$V1
  csv <- csv[,-1]
  print(csv)
  lista <- as.list(as.data.frame(t(csv)))
  for (i in 1:length(lista)){
    lista[[i]]
    lista[[i]][lista[[i]]==""] <- NA #insert NA in order to remove empty cells
    # print(lista[i])
    lista[[i]] <- na.omit(lista[[i]])
    # symbols must be converted to mouse:
    lista[[i]] <- unique(babelgene::orthologs(as.vector(lista[[i]]), species = "mouse")$symbol)
    # print(lista[i])
  }
  print(lista)
  assign("lista", lista, envir = .GlobalEnv)
}

#-------------------------------------------------------------------------------------------------------
cell.assign <- function(obj,lista,columna){
  for (i in 1:length(lista)){
    print('**********************************************')
    print(paste("Cell type:", (names(lista)[i])))
    obj <- AddModuleScore(obj, lista[i], assay = 'SCT', seed = 123)
    maximo <- -1
    res <- data.frame(columna = NULL, Score = NULL)
    #print('Average scores:')
    for (j in levels(obj@meta.data[[columna]])){
      #print(j)
      temp <- dplyr::filter(obj@meta.data, obj@meta.data[[columna]] == j)
      #print(mean(temp$Cluster1))
      res <- rbind(res, data.frame(Cluster = j, Score = mean(temp$Cluster1)))
    }
    print(res)
    print('............................................')
    maximo <- dplyr::filter(res, Score == max(res$Score))
    print(paste("Top score is:", maximo$Cluster))
    print('............................................')
  }
}

#-------------------------------------------------------------------------------------------------------
cell.enrichment <- function(clusters,nombre,n){
  x <- -1
  for (i in seq(1, length(clusters), n)) {
    x <- x+1
    chunk <- clusters[i:(i+(n-1))]
    print(paste0("Cluster: ",x))
    print(chunk)
    print('**********************************************')
    geneset <- clusterProfiler::read.gmt(nombre)
    # Careful, genes must be in Uppercase!!
    ora <- clusterProfiler::enricher(gene = toupper(chunk), pvalueCutoff = 0.05, TERM2GENE = geneset)
    print(ora[1:15,c(6,8)])
    print('............................................')
    print('')
    print('............................................')
  } 
}

#-------------------------------------------------------------------------------------------------------
cell.enrichment.mouse <- function(clusters,nombre,n){
  x <- -1
  for (i in seq(1, length(clusters), n)) {
    x <- x+1
    chunk <- clusters[i:(i+(n-1))]
    print(paste0("Cluster: ",x))
    print(chunk)
    print('**********************************************')
    geneset <- clusterProfiler::read.gmt(nombre)
    # Careful, genes must be in Uppercase!!
    ora <- clusterProfiler::enricher(gene = chunk, pvalueCutoff = 0.05, TERM2GENE = geneset)
    print(ora[1:15,c(6,7)])
    print('............................................')
    print('')
    print('............................................')
  } 
}
#-------------------------------------------------------------------------------------------------------
cell.assign.singleR.main <- function(obj){
  DefaultAssay(obj) <- "RNA"
  obj <- JoinLayers(obj)
  counts <- LayerData(object = obj, assay = 'RNA', layer = "data")
  ref <- celldex::ImmGenData()
  preds <<- SingleR::SingleR(test = counts,
                            ref = ref,
                            labels =ref$label.main)
  print(summary(is.na(preds$pruned.labels)))
}


cell.assign.singleR.fine <- function(obj){
  DefaultAssay(obj) <- "RNA"
  obj <- JoinLayers(obj)
  counts <- LayerData(object = obj, assay = 'RNA', layer = "data")
  ref <- celldex::ImmGenData()
  preds <<- SingleR::SingleR(test = counts,
                             ref = ref,
                             labels =ref$label.fine)
  print(summary(is.na(preds$pruned.labels)))
}
#-------------------------------------------------------------------------------------------------------
Annotation markers
# Functions are loaded in main scripts.
c20 <- c(
  "dodgerblue2", "#E31A1C", # red
  "green4",
  "#6A3D9A", # purple
  "#FF7F00", # orange
  "gray30", "gold1",
  "skyblue2", "#FB9A99", # lt pink
  "palegreen2",
  "#CAB2D6", # lt purple
  "#FDBF6F", # lt orange
  "green1", "khaki2",
  "maroon", "orchid1", "deeppink1",
  "blue1", "steelblue4", "darkturquoise"
  )
# -------------------------------------------------------------------------------------------------------
c25 <- c(
  "dodgerblue2", "#E31A1C", # red
  "green4",
  "#6A3D9A", # purple
  "#FF7F00", # orange
  "gray30", "gold1",
  "skyblue2", "#FB9A99", # lt pink
  "palegreen2",
  "#CAB2D6", # lt purple
  "#FDBF6F", # lt orange
  "gray80", "khaki2",
  "maroon", "orchid1", "deeppink1",
  "blue1", "steelblue4", "darkturquoise",
  "green1", "yellow4", "yellow3", "darkorange4", "brown"
)
#------------------------------------------------------------------------------------------------------- 
# List of known celltype markers
manual.markers <- list()
manual.markers[["Btum"]] <- c('Cd19', 'Ms4a1', 'Cd79a','Jchain','Myc','Bcl2','Nfkb2')
manual.markers[["CD4"]] <- c('Cd3e', 'Cd4')
manual.markers[["CD8"]] <- c('Cd8a')
manual.markers[["Treg"]] <- c('Il2ra', 'Foxp3')
manual.markers[["NK"]] <- c('Klrk1', 'Ncr1', 'Klrd1')
manual.markers[["DC"]] <- c('Itgax', 'Itgam')
manual.markers[["MDSC"]] <- c('Ly6g','Ly6c2') #pan-Itgam-hi, Ly6g hi in PMN-MDSC, Ly6c2 hi in M-MDSC
manual.markers[["MACRO"]] <- c('Msr1', 'Adgre1', 'Ly6c1')
manual.markers[["Mep"]] <- c("Gata1","Gypa","Prdx2",'Hba-a1')
manual.markers[["CYTO"]] <- c('Prf1','Nkg7','Ccl4','Cst7','Gzma','Gzmb','Ifng','Ccl3')
manual.markers[["EXH"]] <- c('Pdcd1','Cd274','Tigit','Lag3','Havcr2','Ctla4')
genes.manual = unlist(manual.markers) |> unique()

# -------------------------------------------------------------------------------------------------------
# Claude markers
claude.markers <- list()
# B cells
claude.markers[["Bcell"]] <- c('Cd19', 'Ms4a1', 'Pax5')
claude.markers[["Pro-B"]] <- c('Cd79a', 'Cd79b','Ebf1')
claude.markers[["Mature-B"]] <- c('Cd38','Cr2')
claude.markers[["B-act"]] <- c('Fcer2a', 'Cd40')
claude.markers[["PC"]] <- c('Sdc1', 'Xbp1','Jchain')
# CD4
claude.markers[["CD4"]] <- c('Cd3e','Cd4') 
claude.markers[["Treg"]] <- c('Il2ra','Foxp3')
# CD8
claude.markers[["CD8"]] <- c('Cd8a','Runx3','Eomes') #Eomes in Memory
# Naive-Memory-Effector-Exhaustion
claude.markers[["Mem"]] <- c('Il7r','Bcl2','Cd44') #Cd44 is high in Memory, low in Naive
claude.markers[["CM"]] <- c('Sell','Ccr7')
claude.markers[["EM"]] <- c('Klrg1','Tbx21','Id2')
claude.markers[["Cyt"]] <- c('Prf1','Gzma','Gzmb','Fasl')
claude.markers[["Exh"]] <- c('Pdcd1','Tigit','Lag3','Havcr2')
# NK
claude.markers[["NK"]] <- c('Nkg7','Ncr1','Klrb1c','Klrd1','Klrk1') 
claude.markers[["NKT"]] <- c('Zbtb16')
claude.markers[["ILC"]] <- c('Rora')
# DC
claude.markers[["DC"]] <- c('Itgax','Zbtb46') 
claude.markers[["DC1"]] <- c('Xcr1','Clec9a')
claude.markers[["DC2"]] <- c('Sirpa','Cd4')
claude.markers[["pDC"]] <- c('Tcf4','Siglech','Ccr9','Bst2')
# Mono/Macro
claude.markers[["Mono/Macro"]] <- c('Adgre1','Itgam','Csf1r') 
claude.markers[["Mono"]] <- c('Ccr2','S100a9','Sell','Ly6c2')
claude.markers[["Macro"]] <- c('Cx3cr1','Nr4a1','Itgal','Cd36','Treml4')
claude.markers[["TAM"]] <- c('Mrc1','Pparg','Spic','Nr1h3')
# 
genes.claude = unlist(claude.markers) |> unique()

#-------------------------------------------------------------------------------------------------------
# SingleR
 
objeto <- seurat_integrated
objeto <- microenv
cell.assign.singleR.main(objeto) #takes long time... Can also use '...singleR.fine'
table(rownames(preds) == rownames(objeto@meta.data))
objeto@meta.data$SingleR <- preds$pruned.labels
objeto
DimPlot(objeto, alpha = 0.3, reduction = 'umap', cols = c25,
        label = T, repel = T, group.by = 'SingleR')+ NoAxes()
DimPlot(objeto, alpha = 0.3, reduction = 'umap',
        label = T, repel = T, group.by = 'Manual')+ NoAxes()
#  -------------------------------------------------------------------------------------------------------
  cell_markers <- list()
    # Immune Cells
    # T Lymphocytes
cell_markers [["LT"]]<- c("Cd3d", "Cd3e", "Cd3g", "Cd2", "Trac")
cell_markers [["CD4"]]<- c("Cd4", "Il7r", "Ccr7")
cell_markers [["CD8"]]<- c("Cd8a", "Cd8b", "Ccl5", "Gzmk")
cell_markers [["Treg"]]<- c("Foxp3", "Il2rA", "Ctla4")
cell_markers [["LT_NAIVE"]]<- c("Ccr7", "Sell", "Tcf7", "Lef1")
cell_markers [["LT_MEM"]]<- c("Il7r", "Cd44", "S100a4")
cell_markers [["LTH1"]]<- c("Tbx21", "Ifng", "Il12rb2")
cell_markers [["LTH2"]]<- c("Gata3", "Il4", "Il13")
cell_markers [["LTH17"]]<- c("Rorc", "Il17a", "Il23r")
cell_markers [["LT_EXH"]]<- c("Pdcd1", "Havcr2", "Lag3", "Tigit")
    # B lymphocytes
cell_markers [["LB"]]<- c("Cd79a", "Cd79b", "Ms4a1", "Cd19")
cell_markers [["LB_NAIVE"]]<- c("Ighd", "Ighm", "Il4r", "Tcl1a")
cell_markers [["LB_MEM"]]<- c("Cd27", "Tnfrsf13b", "Ighg1")
cell_markers [["PC"]]<- c("Sdc1", "Xbp1", "Mzb1", "Jchain", "Igha1")
cell_markers [["GC"]]<- c("Bcl6", "Aicda")

   # Myeloid 
cell_markers [["MONO"]]<- c("Cd14", "Fcgr3A", "S100a8", "S100a9")
cell_markers [["MACRO"]]<- c("Cd68", "Msr1", "Mrc1", "Marco")
cell_markers [["M1"]]<- c("Il1b", "Tnf", "Il6", "Cxcl10")
cell_markers [["M2"]]<- c("Mrc1", "Cd163", "Arg1", "Tgfb1")
cell_markers [["DC"]]<- c("Fcer1a", "Clec10a", "Cd1c", "Cd1e")
cell_markers [["pDC"]]<- c("Lilra4", "Clec4c", "Irf7", "Tcf4")
cell_markers [["DC1"]]<- c("Clec9a", "Xcr1", "Batf3")
cell_markers [["DC2"]]<- c("Cd1c", "Fcer1a", "Clec10a")
cell_markers [["NEUTRO"]]<- c("Fcgr3b", "Csf3r", "S100a8", "S100a9", "Cxcr2")
cell_markers [["MAST"]]<- c("Tpsab1", "Tpsb2", "Cpa3", "Hdc", "Kit")
cell_markers [["BASO"]]<- c("Clc", "Ms4a3", "Fcer1a", "Hdc")

cell_markers [["NK"]]<- c("Ncam1", "Nkg7", "Gnly", "Klrd1", "Fcgr3a")

    # Stromal Cells
 
cell_markers [["FIBRO"]]<- c("Col1a1", "Col1a2", "Dcn", "Lum", "Vim")
cell_markers [["MYOFIB"]]<- c("Acta2", "Tagln", "Myh11")
cell_markers [["ENDOTH"]]<- c("Pecam1", "Cdh5", "Vwf", "Cldn5")
cell_markers [["LYN_ENDOTH"]]<- c("Pdpn", "Prox1", "Lyve1")
cell_markers [["PERICYT"]]<- c("Pdgrfb", "Mcam", "Rgs5", "Notch3")

    # Stem/Progenitor cells

cell_markers [["HSCs"]]<- c("Cd34", "Kit", "Thy1")
cell_markers [["MSCs"]]<- c("Eng", "Thy1", "Nt5e")
     
  genes.marker = unlist(cell_markers) |> unique()
  