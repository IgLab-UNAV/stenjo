# RNAseq analysis script
# Library loading
library(Rsubread)
library(dplyr)
library(tidyverse)
library(ggplot2)
library(ggVennDiagram)
library(plotly)
library(edgeR)
library(Glimma)
library(pheatmap)
library(clusterProfiler)
library(enrichplot)
library(org.Mm.eg.db) # data base used to change gene symbols
library(BiocParallel)
library(AnnotationDbi)
library(pathview)
#-------------------------------------------------------------------------------------------------------
buildindex(basename = "ncbi_m39",
reference="~/GCF_000001635.27_GRCm39_genomic.fna")
align(index="~/ncbi_m39", readfile1="~/pBIC_108_R1_001.clean.fastq.gz",
readfile2="~/pBIC_108_R2_001.clean.fastq.gz",
output_file="~/pBIC_108.bam", nthreads = 20)

bamfiles <- list.files(path="C:/Users/this_working_directory",pattern = ".bam")
anotacion <- list.files(path="C:/Users/ this_working_directory ",pattern = ".gff$")
lista_counts <- featureCounts(files = bamfiles,  annot.ext="~/GCF_000001635.27_GRCm39_genomic.gff",
                        isGTFAnnotationFile=TRUE, countMultiMappingReads = FALSE,
                        GTF.featureType="exon", GTF.attrType="gene",
                        useMetaFeatures=TRUE, strandSpecific = 0, isPairedEnd = TRUE,
requireBothEndsMapped=TRUE
counts <- lista_counts$counts
duplicated(rownames(counts)) |>  table()
colnames(counts) <- c("PBIC_8", "PBIC_9", "PBIC_11","PBIC_36_2",
                      "PBIC_36_3","YC_P1","YC_P2","YC_T2")
#-------------------------------------------------------------------------------------------------------
grep("Igh", rownames(counts))
rownames(counts) [grep("Igh", rownames(counts))]
Igh <- counts[grep("Igh", rownames(counts)) , ]
dim(Igh)
Igh <- Igh[-216,]
Igk <- counts[grep("Igk", rownames(counts)), ]
Igl <- counts[grep("Igl", rownames(counts)), ] # no todos son Igl, quitar Iglon
Igl <- Igl[-1,]
Igs <- rbind(Igh,Igk,Igl)

barplot(colSums(Igs), names=colnames(Igs),las=1, col = c(rep("orange",3),
                                                         rep("blue",2),rep("purple",3)))
# Define genes as a vector or data frame, not a matrix
Igs <- rownames(Igs)
length(Igs)

# Check same number of Ig genes
rownames(counts) %in% Igs |> table()

# To remove Ig genes from the ‘counts’ matrix
counts.clean <- counts[(rownames(counts) %in% Igs) == FALSE, ] |> as.data.frame()
dim(counts.clean)
barplot(colSums(counts.clean), ylim = c(0, 2e07), names = colnames(counts.clean),
las = 0, col = c(rep("orange",3),rep("blue",2), rep("purple",3)), main = "Total counts")
# Remove genes with zero counts
objeto.dge <- DGEList(counts.clean, remove.zeros = TRUE)
dim(objeto.dge)
length(objeto.dge)
objeto.dge$samples
#Samples contains the names of sample and the group of each
#-------------------------------------------------------------------------------------------------------
# Library size and normalization factors.
objeto.dge$samples$group <- factor(c(rep("pBIC",3),rep("pBIC_36",2), rep("YC", 3)))

colSums(objeto.dge$counts)
#-------------------------------------------------------------------------------------------------------
# FILTERING THE MATRIX
filtrados <- filterByExpr(objeto.dge)

table(filtrados)

dge.filtrado <- objeto.dge[filtrados, , keep.lib.sizes = F]
dim(dge.filtrado)

# Check before and after filtering
objeto.dge$samples
dge.filtrado$samples

# Check library size must coincide with colsums in counts table
colSums(dge.filtrado$counts)

barplot(dge.filtrado$samples$lib.size, names=rownames(dge.filtrado$samples), ylim = 
c(0,2e07),
col = c(rep("purple",3),rep("blue",2),rep("green3",3)), main = "Total counts
after filtering")
#-------------------------------------------------------------------------------------------------------
# NORMALIZATION
dge.final <- normLibSizes(dge.filtrado)
dge.final$samples

plotMDS(dge.final, labels = rownames(dge.final$samples), col=c(rep("black",3),
rep("red",2), rep("pink",3)), pch = 19)
glimmaMDS(dge.final, html = "./MDS.html")

# Calculating differentially expressed genes

group <- factor(c(rep("pBIC", 3), rep("pBIC_36", 2), rep("YC", 3)))
design <- model.matrix(~0 + group)
disp <- estimateDisp(dge.final, design = design, robust =TRUE)
sqrt(disp$common.dispersion)
plotBCV(disp)
#-------------------------------------------------------------------------------------------------------
# For samples with low amount of DEGs, an exact test is acceptable
pbic36_pbic_exact <- exactTest(disp, pair = c("pBIC_36", "pBIC"))#this is pBIC relative to PBIC36
dim(pbic36_pbic_exact)
head(pbic36_pbic_exact$table, 10)
pbic36_pbic_exact$table$FDR <- p.adjust(pbic36_pbic_exact$table$PValue, method = "fdr")
head(pbic36_pbic_exact$table, 10)
dplyr::arrange(pbic36_pbic_exact$table, FDR) |> head(10)
table(pbic36_pbic_exact$table$FDR < 0.05)

degs_pbic36.pbic_exact <- pbic36_pbic_exact
degs_pbic36.pbic_exact$table$TRUE_DEGS <- degs_pbic36.pbic_exact$table$FDR < 
0.05
degs_pbic36.pbic_exact <-
degs_pbic36.pbic_exact[degs_pbic36.pbic_exact$table$TRUE_DEGS=="TRUE
", ]
degs_pbic36.pbic_exact

decideTests(pbic36_pbic_exact)
summary(decideTests(pbic36_pbic_exact))
degs_exact <- decideTests(pbic36_pbic_exact, adjust.method = 'fdr', p.value = 0.05, lfc=1)
summary(degs_exact)
plotMD(pbic36_pbic_exact, status = degs_exact)
df_exact$minusLog10FDR <- -log10(df_exact$FDR)
lfc_cutoff <- 1
fdr_cutoff <- 0.05
df_exact$diffexpressed <- "NO"
df_exact$diffexpressed[df_exact$logFC > lfc_cutoff & df_exact$FDR < fdr_cutoff] <- "UP"
df_exact$diffexpressed[df_exact$logFC < -lfc_cutoff & df_exact$FDR < fdr_cutoff] <- "DOWN"
ggplot(data = df_exact, aes(x = logFC, y = minusLog10FDR, col = diffexpressed)) +
  geom_point(alpha = 0.4, size = 1.5) +
  theme_minimal() +
  scale_color_manual(values = c("blue", "grey", "red"),
                     labels = c("Downregulated", "Not significant", "Upregulated")) +
  geom_vline(xintercept = c(-lfc_cutoff, lfc_cutoff), col = "red", linetype = "dashed") +
  geom_hline(yintercept = -log10(fdr_cutoff), col = "red", linetype = "dashed") +
  labs(title = "Volcano Plot", x = "log2(Fold Change)", y = "-log10(FDR)") +
  theme(panel.grid.major = element_blank(), panel.grid.minor = element_blank(),
        panel.background = element_blank(),axis.line = element_line(colour = "black"))
#-------------------------------------------------------------------------------------------------------
# Otherwise, continue with QLFit
colnames(design) <- levels(group)
fit <- glmQLFit(disp, design)
my_contrasts <- makeContrasts(
pBICvsYC = pBIC - YC,
pBIC_36vsYC = pBIC_36 - YC,
pBIC_36vspBIC = pBIC_36 - pBIC,
levels = design
)

qlf.pbicvsyc <- glmQLFTest(fit, contrast = my_contrasts[, "pBICvsYC"])

qlf.pbic36vsyc <- glmQLFTest(fit, contrast = my_contrasts[, "pBIC_36vsYC"])

qlf.pbic36vspbic <- glmQLFTest(fit, contrast = my_contrasts[, "pBIC_36vspBIC"])

qlf.pbicvsyc$table["Gcsam",]

topTags(qlf.pbic36vspbic)

topTags(qlf.pbic36vsyc)

topTags(qlf.pbicvsyc)


head(qlf.pbic36vspbic$table, 10)
head(qlf.pbic36vsyc$table,10)
head(qlf.pbicvsyc$table,10)

#-------------------------------------------------------------------------------------------------------
dplyr::arrange(qlf.pbic36vspbic$table, PValue) %>% head(10)
arrange(qlf.pbic36vspbic$table, desc(logFC)) %>% head(10)

dplyr::arrange(qlf.pbicvsyc$table, PValue) %>% head(10)
arrange(qlf.pbicvsyc$table, desc(logFC)) %>% head(10)

dplyr::arrange(qlf.pbic36vsyc$table, PValue) %>% head(10)
arrange(qlf.pbic36vsyc$table, desc(logFC)) %>% head(10)
#-------------------------------------------------------------------------------------------------------
qlf.pbic36vsyc$table$FDR <- p.adjust(qlf.pbic36vsyc$table$PValue, method = "fdr")
head(qlf.pbic36vsyc$table, 10)

qlf.pbicvsyc$table$FDR <- p.adjust(qlf.pbicvsyc$table$PValue, method = "fdr")
head(qlf.pbicvsyc$table, 10)

qlf.pbic36vspbic$table$FDR <- p.adjust(qlf.pbic36vspbic$table$PValue, method = "fdr")
head(qlf.pbic36vspbic$table, 10)

dplyr::arrange(qlf.pbic36vsyc$table, FDR) |> head(10)
dplyr::arrange(qlf.pbicvsyc$table, FDR) |> head(10)
dplyr::arrange(qlf.pbic36vspbic$table, FDR) |> head(10)

table(qlf.pbic36vsyc$table$FDR < 0.05)
table(qlf.pbicvsyc$table$FDR < 0.05)
table(qlf.pbic36vspbic$table$FDR < 0.05) 

degs_yc_pbic <- decideTests(qlf.pbicvsyc, adjust.method = 'fdr')
head(degs_yc_pbic)

degs_yc_pbic36 <- decideTests(qlf.pbic36vsyc, adjust.method = 'fdr')
head(degs_yc_pbic36)


degs_pbic_pbic36 <- decideTests(qlf.pbic36vspbic, adjust.method = 'fdr') 
head(degs_pbic_pbic36)

#-------------------------------------------------------------------------------------------------------

up_yc_pbic <- rownames(degs_yc_pbic[degs_yc_pbic > 0,])
down_yc_pbic <- rownames(degs_yc_pbic[degs_yc_pbic < 0,])
all.degs_yc_pbic <- rownames(degs_yc_pbic[degs_yc_pbic != 0,])

up_yc_pbic36 <- rownames(degs_yc_pbic36[degs_yc_pbic36 > 0,])
down_yc_pbic36 <- rownames(degs_yc_pbic36[degs_yc_pbic36 < 0,])
all.degs_yc_pbic36 <- rownames(degs_yc_pbic36[degs_yc_pbic36 != 0,])

up_pbic_pbic36 <- rownames(degs_pbic_pbic36[degs_pbic_pbic36 > 0,])
down_pbic_pbic36 <- rownames(degs_pbic_pbic36[degs_pbic_pbic36 < 0,])
all.degs_pbic_pbic36 <- rownames(degs_pbic_pbic36[degs_pbic_pbic36 != 0,])

common.degs <- intersect(all.degs_yc_pbic, all.degs_yc_pbic36)

#-------------------------------------------------------------------------------------------------------
write.table(all.degs_yc_pbic, quote = F, row.names = F, col.names = F, file = "./alldegsYCpBIC.txt")
plotMD(qlf.pbicvsyc, status = degs_yc_pbic, main = "pBIC vs YC")

write.table(all.degs_yc_pbic36, quote = F, row.names = F, col.names = F, file = "./alldegsYCpBIC36.txt")
plotMD(qlf.pbic36vsyc, status = degs_yc_pbic36, main = "pBIC36 vs YC")

write.table(all.degs_pbic_pbic36, quote = F, row.names = F, col.names = F, file = "./alldegspBICpBIC36.txt")
plotMD(qlf.pbic36vspbic, status = degs_pbic_pbic36,
       main = "pBIC36 vs pBIC", )

#-------------------------------------------------------------------------------------------------------

glimmaMD(qlf.pbicvsyc, dge = dge.final, status = degs_yc_pbic,
         main="pBIC vs. YC", html = "./MDplotYCpBIC.html")

glimmaMD(qlf.pbic36vsyc, dge = dge.final, status = degs_yc_pbic36,
         main="pBIC36 vs. YC", html = "./MDplotYCpBIC36.html")

glimmaMD(qlf.pbic36vspbic, dge = dge.final, status = degs_pbic_pbic36,
         main="pBIC36 vs. pBIC", html = "./MDplotpBICpBIC36.html")

#-------------------------------------------------------------------------------------------------------

glimmaVolcano(qlf.pbicvsyc, dge = dge.final, status = degs_yc_pbic,
              main="pBIC vs. YC", html = "./VolcanoYCpBIC.html")

glimmaVolcano(qlf.pbic36vsyc, dge = dge.final, status = degs_yc_pbic36,
              main="pBIC36 vs. YC", html = "./VolcanoYCpBIC36.html")

glimmaVolcano(qlf.pbic36vspbic, dge = dge.final, status = degs_pbic_pbic36,
              main="pBIC36 vs. pBIC", html = "./VolcanopBICpBIC36.html")
#-------------------------------------------------------------------------------------------------------
cuentas <- cpm(dge.final$counts, log=F)
boxplot(cuentas, ylab="Counts", notch=TRUE) # la distribución de estos valores es muy cercano a 0 y luego tiene una cola lejana

# Transform into logarithmic distribution for normalization
logcuentas <- cpm(dge.final$counts, log=T)

boxplot(logcuentas,  xlab="", ylab="Log2 counts per million", notch= TRUE, las=1,
        col=c(rep("turquoise",3), rep("tomato",3), rep("purple",3)))
abline(h=mean(logcuentas), col="firebrick", lty=2)

#-------------------------------------------------------------------------------------------------------
heatgenes_yc_pbic <- logcuentas[all.degs_yc_pbic,]
dim(heatgenes_yc_pbic)

heatgenes_yc_pbic36 <- logcuentas[all.degs_yc_pbic36,]
dim(heatgenes_yc_pbic36)

heatgenes_pbic_pbic36 <- logcuentas[all.degs_pbic_pbic36,]
dim(heatgenes_pbic_pbic36)

heatgenes_common <- logcuentas[common.degs,]
dim(heatgenes_common)

genes_SCF_score <-c("Acat","Cd36","Fasn","Hadhb","Hmgcr","Plin3")
genes_presentacion <- c("Acat1","Cd36","Lipa","Slc25a20","Hadhb")
genes_metab_facho <-c("Acat1","Asah1","Cptp","Cyb5r3","Dhcr24","Ebp","Fasn",
                      "Hadhb","Hmgcr", "Npc1","Scp2","Sod1")
genes_transp_facho <-c("Abcc1", "Abcg1","Acsl5","Cd36", "Cd68", "Commd3", 
                       "Lamtor1", "Lipa", "Plin2", "Plin3", "Washc3")

genes_modelo <- c("Itpkb", "Bcl6", "Mybl1", "Dennd3", "Nek6", 
                  "Lmo2", "Irag2", "Sh3bp5", "Irf4", "Pim1", "Entpd1", "Blnk", "Ccnd2", 
                  "Etv6", "Fut8", "Bmf", "Il16", "Ptpn1")
all.degs_SCF <- counts[(rownames(counts) %in% genes_SCF_score) == TRUE,] |> as.data.frame()
logcuentas_SCF <-cpm(all.degs_SCF, log = T)

all.degs_presentacion <- counts[(rownames(counts)%in% genes_presentacion)== TRUE, ] |> as.data.frame()
logcuentas_presentacion <- cpm(all.degs_presentacion, log = T)

all.degs_metabf <- counts[(rownames(counts)%in% genes_metab_facho)==TRUE,] |> as.data.frame()
logcuentas_metabf <- cpm(all.degs_metabf, log = T)

all.degs_transpf <- counts[(rownames(counts)%in% genes_transp_facho)==TRUE,] |> as.data.frame()
logcuentas_transpf <- cpm(all.degs_transpf, log = T)

all.degs_modelo <- fit$counts[(rownames(fit$counts) %in% genes_modelo) == TRUE, ] |> as.data.frame()
orden <- c("Itpkb", "Bcl6", "Mybl1", "Dennd3", "Nek6", 
           "Lmo2", "Irag2", "Sh3bp5", "Irf4", "Pim1", "Entpd1", "Blnk", "Ccnd2", 
           "Etv6", "Fut8", "Bmf", "Il16", "Ptpn1")
all.degs_modelo_ordenado <- all.degs_modelo[match(orden, 
rownames(all.degs_modelo)), ]
all.degs_Igs <- counts[(rownames(counts) %in% Igs) == TRUE, ] |> as.data.frame()
logcuentas_Igs <- cpm(all.degs_Igs, log=T)
logcuentas_modelo <- cpm(all.degs_modelo_ordenado, log=T)

#-------------------------------------------------------------------------------------------------------

annot <- data.frame(Group = dge.final$samples$group,
                    row.names = rownames(dge.final$samples))
annot

pheatmap(heatgenes_yc_pbic[, c(1:3, (ncol(heatgenes_yc_pbic)-
2):ncol(heatgenes_yc_pbic))], scale = "row", fontsize = 10,
show_rownames = F, fontsize_col = 8, angle_col = 0,
annotation_colors = list(Group = c(pBIC = 'maroon4', YC="sienna3")),
color = colorRampPalette(c("red", "black", "green4"))(100),
treeheight_col = 6, treeheight_row = 8,annotation_col = annot[c(1:3, 
(nrow(annot)-3):nrow(annot)), , drop = FALSE],
main = "pBIC vs. YC")

pheatmap(heatgenes_yc_pbic36[, c(7:4, (ncol(heatgenes_yc_pbic36)))], 
scale = "row", fontsize = 10,
annotation_colors = list(Group = c(YC="sienna3",pBIC_36 = 'deepskyblue4')),
color = colorRampPalette(c("red", "black", "green4"))(100),
show_rownames = F, fontsize_col = 8, angle_col = 0,
treeheight_col = 6, treeheight_row = 8,annotation_col = annot[c(7:4, 
(nrow(annot)-3):nrow(annot)), , drop = FALSE],
main = "pBIC36 vs. YC")

pheatmap(heatgenes_common, scale = "row", fontsize = 10,
         show_rownames = F, fontsize_col = 8, angle_col = 0,
         treeheight_col = 8, annotation_col = annot,
         treeheight_row = 0,
         color = colorRampPalette(c("deepskyblue3", "white", "red"))(100),
         annotation_colors = list(Group = c(pBIC = 'red4', pBIC_36="royalblue4", YC =
         'gray')))

# --------------------------------------------------------------------------------------------------------

venn_list <- list(
  "pBIC vs YC" = all.degs_yc_pbic,
  "pBIC36 vs YC" = all.degs_yc_pbic36,
  "pBIC vs pBIC36"   = all.degs_pbic_pbic36
)
ggVennDiagram(venn_list,
              label = "count",         # show gene counts per region
              label_alpha = 0) +       # remove label background
  scale_fill_gradient(low = "white", high = "steelblue") +
  scale_color_manual(values = c("black", "black", "black")) +
  theme(legend.position = "none")

# GC genes: Itpkb, Bcl6, Mybl1, Dennd3, Nek6, Lmo2, Lrmp, -- Lrmp has annother #name: Irag2
#ABC genes: Sh3bp5, Irf4, Pim1, Entpd1, Blnk, Ccnd2, Etv6, Fut8, Bmf, Il16, Ptpn1

pheatmap(logcuentas_modelo, scale = "row", fontsize = 10,
         show_colnames = F, fontsize_col = 8, angle_col = 0, cluster_rows = F,
         treeheight_col = 8, treeheight_row = 0, annotation_col = annot,
         color = colorRampPalette(c("deepskyblue3", "white", "red"))(100),
         annotation_colors = list(Group = c(pBIC = 'green4', pBIC_36="green2", YC = 'gray'), main = "pBIC vs. YC"))

pheatmap(logcuentas_Igs, scale = "row", fontsize = 10,
         show_rownames = F, fontsize_col = 8, angle_col = 0, cluster_rows = F,
         treeheight_col = 8, treeheight_row = 0, annotation_col = annot,
         color = colorRampPalette(c("deepskyblue3", "white", "red"))(100),
         annotation_colors = list(Group = c(pBIC = 'green4', pBIC_36="green2", YC = 'gray'), = "pBIC vs. YC"))

pheatmap(logcuentas_SCF, scale = "row", fontsize = 10,
         show_rownames = T, fontsize_col = 8, angle_col = 0, cluster_rows = T,
         treeheight_col = 8, treeheight_row = 0, annotation_col = annot,
         color = colorRampPalette(c("deepskyblue3", "white", "red"))(100),
         annotation_colors = list(Group = c(pBIC = 'green4', pBIC_36="green2", YC = 'gray'), main = "pBIC vs. YC"))

pheatmap(logcuentas_metabf, scale = "row", fontsize = 10,
         show_rownames = T, fontsize_col = 8, angle_col = 0, cluster_rows = T,
         treeheight_col = 8, treeheight_row = 0, annotation_col = annot,
         color = colorRampPalette(c("deepskyblue3", "white", "red"))(100),
         annotation_colors = list(Group = c(pBIC = 'green4', pBIC_36="green2", YC = 'gray'), main = "pBIC vs. YC"))

pheatmap(logcuentas_presentacion, scale = "row", fontsize = 10,
         show_rownames = T, fontsize_col = 8, angle_col = 0, cluster_rows = T,
         treeheight_col = 8, treeheight_row = 0, annotation_col = annot,
         color = colorRampPalette(c("deepskyblue3", "white", "red"))(100),
         annotation_colors = list(Group = c(pBIC = 'green4', pBIC_36="green2", YC = 'gray'), main = "pBIC vs. YC"))

pheatmap(logcuentas_transpf, scale = "row", fontsize = 10,
         show_rownames = T, fontsize_col = 8, angle_col = 0, cluster_rows = T,
         treeheight_col = 8, treeheight_row = 0, annotation_col = annot,
         color = colorRampPalette(c("deepskyblue3", "white", "red"))(100),
         annotation_colors = list(Group = c(pBIC = 'green4', pBIC_36="green2", YC = 'gray'), main = "pBIC vs. YC"))

#-------------------------------------------------------------------------------------------------------
# GSEA ANALYSIS
yc_pbic.gsea <- qlf.pbicvsyc$table |>  dplyr::arrange(desc(logFC))
yc_pbic36.gsea <- qlf.pbic36vsyc$table |>  dplyr::arrange(desc(logFC))

head(yc_pbic.gsea)
tail(yc_pbic.gsea)

head(yc_pbic36.gsea)
tail(yc_pbic36.gsea)

rangos.hgnc <- yc_pbic.gsea$logFC
names(rangos.hgnc) <- rownames(yc_pbic.gsea)

rangos.hgnc36 <- yc_pbic36.gsea$logFC
names(rangos.hgnc36) <- rownames(yc_pbic36.gsea)

duplicated(names(rangos.hgnc)) |>  table()
head(rangos.hgnc)

duplicated(names(rangos.hgnc36)) |>  table()
head(rangos.hgnc36)

is.na(names(rangos.hgnc)) |> table()
is.na(names(rangos.hgnc36)) |> table()

barplot(rangos.hgnc, ylim = c(-15,15))
barplot(rangos.hgnc36, ylim = c(-15,15))

# As a better and more significant statistic, use sign(logFC)*log10(p-value)

rangos.hgnc_pval <- as.data.frame(topTags(qlf.pbicvsyc, n = Inf, sort.by = "none"))
rangos.hgnc36_pval <- as.data.frame(topTags(qlf.pbic36vsyc, n = Inf, sort.by = "none"))

rangos.hgnc_pval$signFCpv <- sign(rangos.hgnc_pval$logFC) * (-log10(rangos.hgnc_pval$PValue))
rangos.hgnc36_pval$signFCpv <- sign(rangos.hgnc36_pval$logFC) * (-log10(rangos.hgnc36_pval$PValue))

rangos.hgnc_pval <- setNames(rangos.hgnc_pval$signFCpv, rownames(rangos.hgnc_pval))
rangos.hgnc_pval <- sort(rangos.hgnc_pval, decreasing = TRUE)

rangos.hgnc36_pval <- setNames(rangos.hgnc36_pval$signFCpv, rownames(rangos.hgnc36_pval))
rangos.hgnc36_pval <- sort(rangos.hgnc36_pval, decreasing = TRUE)

parameters <- SnowParam(workers= 10, "SOCK", progressbar = FALSE, exportglobals = FALSE)

mm.H <- read.gmt("~/mh.all.v2026.1.Mm.symbols.gmt")

head(mm.H, 10)
unique(mm.H$term) |> length()
unique(mm.H$term)


gsea.mm.H <- GSEA(rangos.hgnc, TERM2GENE = mm.H, eps = 1e-50)
gsea.mm.H_36 <- GSEA(rangos.hgnc36, TERM2GENE = mm.H, eps = 1e-50)

gsea.mm.H_pval <- GSEA(rangos.hgnc_pval, TERM2GENE = mm.H, eps = 1e-50)
gsea.mm.H_36_pval <- GSEA(rangos.hgnc36_pval, TERM2GENE = mm.H, eps = 1e-50)

dim(gsea.mm.H)
view(gsea.mm.H)

dim(gsea.mm.H_36)
view(gsea.mm.H_36)

dim(gsea.mm.H_pval)
view(gsea.mm.H_pval)

dim(gsea.mm.H_36_pval)
view(gsea.mm.H_36_pval)

gsea.mm.H[,c(5,7)] 
gsea.mm.H_36[,c(5,7)] 
#-------------------------------------------------------------------------------------------------------
gsea.mm.H[,c(5,7)] |> dplyr::arrange(desc(NES)) 
gsea.mm.H <- dplyr::arrange(gsea.mm.H, desc(NES))

gsea.mm.H_36[,c(5,7)] |> dplyr::arrange(desc(NES)) 
gsea.mm.H_36 <- dplyr::arrange(gsea.mm.H_36, desc(NES))

gsea.mm.H_pval[,c(5,7)] |> dplyr::arrange(desc(NES)) 
gsea.mm.H_pval <- dplyr::arrange(gsea.mm.H_pval, desc(NES))

gsea.mm.H_36_pval[,c(5,7)] |> dplyr::arrange(desc(NES)) 
gsea.mm.H_36_pval <- dplyr::arrange(gsea.mm.H_36_pval, desc(NES))

#-------------------------------------------------------------------------------------------------------
gseaplot(gsea.mm.H, geneSetID = 3, title = gsea.mm.H[3,1])
gseaplot2(gsea.mm.H, geneSetID = 3, title = gsea.mm.H[3,1])
gseaplot2(gsea.mm.H, geneSetID = c(1,2,3), title = "GSEA in HALLMARKS", base_size = 10)
gseaplot2(gsea.mm.H, geneSetID = c(1,2,3), title = "GSEA in HALLMARKS", pvalue_table = T,
          subplots = 1:2, base_size = 10, rel_heights = c(1,1,0))
dotplot(gsea.mm.H, showCategory=15, x="NES")

gseaplot2(gsea.mm.H_pval, geneSetID = c(1,26), title = "GSEA in HALLMARKS", base_size = 10)
dotplot(gsea.mm.H_pval, showCategory=15, x= "NES")

gseaplot2(gsea.mm.H_36_pval, geneSetID = c(1,6), title = "GSEA in HALLMARKS", base_size = 10)
dotplot(gsea.mm.H_36_pval, showCategory=15, x="NES")

gseaplot(gsea.mm.H_36, geneSetID = 3, title = gsea.mm.H_36[3,1])
gseaplot2(gsea.mm.H_36, geneSetID = 3, title = gsea.mm.H_36[3,1])
gseaplot2(gsea.mm.H_36, geneSetID = c(1,2,3), title = "GSEA in HALLMARKS", base_size = 10)
gseaplot2(gsea.mm.H_36, geneSetID = c(1,2,3), title = "GSEA in HALLMARKS", pvalue_table = T,
          subplots = 1:2, base_size = 10, rel_heights = c(1,1,0))
dotplot(gsea.mm.H_36, showCategory=15, x= "NES")
#-------------------------------------------------------------------------------------------------------
# ranked by NES
dotplot(gsea.mm.H, x = 'NES', showCategory = 15, label_format=80, font.size = 10)

gsea.mm.H[,c(5,7)]

genes_gsea_oxphos <-geneInCategory(gsea.mm.H)[[14]]

all.degs_oxfosgsea <- counts[(rownames(counts)%in% genes_gsea_oxphos)==TRUE,] |> as.data.frame()
logcuentas_oxfosgsea <- cpm(all.degs_oxfosgsea, log = T)
pheatmap(logcuentas_oxfosgsea, scale = "row", fontsize = 10,
         show_rownames = T, fontsize_col = 8, angle_col = 0, cluster_rows = T,
         treeheight_col = 8, treeheight_row = 0, annotation_col = annot,
         color = colorRampPalette(c("deepskyblue3", "white", "red"))(100),
         annotation_colors = list(Group = c(pBIC = 'green4', pBIC_36="green2", YC = 'gray'), main = "pBIC vs. YC"))

dotplot(gsea.mm.H_36, x = 'NES', showCategory = 15, label_format=80, font.size = 10)

gsea.mm.H[,c(5,7)]

geneInCategory(gsea.mm.H)[[1]]

MYCgenes.H <- geneInCategory(gsea.mm.H)[["HALLMARK_MYC_TARGETS_V1"]]
Colesterolgenes.H <- geneInCategory(gsea.mm.H)[["HALLMARK_CHOLESTEROL_HOMEOSTASIS"]]
ROSgenes.H <- geneInCategory(gsea.mm.H)[["HALLMARK_REACTIVE_OXYGEN_SPECIES_PATHWAY"]]

logcuentas_col <-logcuentas[Colesterolgenes.H,]
pheatmap(logcuentas_col, scale = "row", fontsize = 10,
         show_rownames = T, fontsize_col = 8, angle_col = 0, cluster_rows = T,
         treeheight_col = 8, treeheight_row = 0, annotation_col = annot,
         color = colorRampPalette(c("deepskyblue3", "white", "red"))(100),
         annotation_colors = list(Group = c(pBIC = 'green4', pBIC_36="green2", YC = 'gray'), main = "pBIC vs. YC"))

logcuentas_ros <-logcuentas[ROSgenes.H,]

pheatmap(logcuentas_ros, scale = "row", fontsize = 10,
         show_rownames = T, fontsize_col = 8, angle_col = 0, cluster_rows = T,
         treeheight_col = 8, treeheight_row = 0, annotation_col = annot,
         color = colorRampPalette(c("deepskyblue3", "white", "red"))(100),
         annotation_colors = list(Group = c(pBIC = 'green4', pBIC_36="green2", YC = 'gray'), main = "pBIC vs. YC"))
heatgenes_MYC_genes <- logcuentas[MYCgenes.H,]

pheatmap(heatgenes_MYC_genes, scale = "row", fontsize = 10,
         show_rownames = T, fontsize_col = 8, angle_col = 0, cluster_rows = T,
         treeheight_col = 8, treeheight_row = 0, annotation_col = annot,
         color = colorRampPalette(c("deepskyblue3", "white", "red"))(100),
         annotation_colors = list(Group = c(pBIC = 'green4', pBIC_36="green2", YC = 'gray'), main = "pBIC vs. YC"))

#-------------------------------------------------------------------------------------------------------

mmGO <- read.gmt("~/m5.go.bp.v2026.1.Mm.symbols.gmt")
head(mmGO)
dim(mmGO)
unique(mmGO$term) |> length()
unique(mmGO$gene) |> length()

gsea.mmGO <- GSEA(rangos.hgnc, TERM2GENE = mmGO, eps = 1e-50)
gsea.mmGO_36 <- GSEA(rangos.hgnc36, TERM2GENE = mmGO, eps = 1e-50)

gsea.mmGO_pval <- GSEA(rangos.hgnc, TERM2GENE = mmGO, eps = 1e-50)
gsea.mmGO_36_pval <- GSEA(rangos.hgnc36, TERM2GENE = mmGO, eps = 1e-50)

dim(gsea.mmGO)
gsea.mmGO[,c(5,7)] %>% head()

dim(gsea.mmGO_36)
gsea.mmGO_36[,c(5,7)] %>% head()

dim(gsea.mmGO_pval)
gsea.mmGO_pval[,c(5,7)] %>% head()

dim(gsea.mmGO_36_pval)
gsea.mmGO_36_pval[,c(5,7)] %>% head()
#-------------------------------------------------------------------------------------------------------
gsea.mmGO[,c(5,7)] %>% arrange(desc(NES))

gsea.mmGO <- gsea.mmGO %>% arrange(desc(NES))
dim(gsea.mmGO)

gseaplot2(gsea.mmGO, geneSetID = 310 ) #"El más negativo" el geneSetID es la categoria que queremos representar


gsea.mmGO_36[,c(5,7)] %>% arrange(desc(NES))

gsea.mmGO_36 <- gsea.mmGO_36 %>% arrange(desc(NES))
dim(gsea.mmGO_36)

gseaplot2(gsea.mmGO_36, geneSetID = 201 )

gsea.mmGO_pval[,c(5,7)] %>% arrange(desc(NES))

gsea.mmGO_pval <- gsea.mmGO_pval %>% arrange(desc(NES))
dim(gsea.mmGO_pval)

gseaplot2(gsea.mmGO_pval, geneSetID = 377 )

gsea.mmGO_36_pval[,c(5,7)] %>% arrange(desc(NES))

gsea.mmGO_36_pval <- gsea.mmGO_36_pval %>% arrange(desc(NES))
dim(gsea.mmGO_36_pval)

gseaplot2(gsea.mmGO_36_pval, geneSetID = 175 )

#-------------------------------------------------------------------------------------------------------

dotplot(gsea.mmGO,x="NES", showCategory=50, font.size=8, label_format=60)
dotplot(gsea.mmGO_36,x="NES", showCategory=50, font.size=8, label_format=60)
dotplot(gsea.mmGO_pval,x="NES", showCategory=50, font.size=8, label_format=60)
dotplot(gsea.mmGO_36_pval,x="NES", showCategory=50, font.size=8, label_format=60)
# But clusterProfiler also has a dedicated GSEA for GOs (gseGO), 
# which is the only method that allows the use of “simplify” later

#-------------------------------------------------------------------------------------------------------
gseaBP <- gseGO(rangos.hgnc, OrgDb = org.Mm.eg.db, # con esto le decimos que use los simbolos de raton
                keyType = "SYMBOL", # estudiar lo que es keyTYPE, es importante
                ont = "BP",
                pAdjustMethod = "BH", pvalueCutoff = 0.05, eps = 0, BPPARAM = parameters)

gseaBP_36 <- gseGO(rangos.hgnc36, OrgDb = org.Mm.eg.db, 
                keyType = "SYMBOL", 
                ont = "BP",
                pAdjustMethod = "BH", pvalueCutoff = 0.05, eps = 0, BPPARAM = parameters)

gseaBP_pval <- gseGO(rangos.hgnc_pval, OrgDb = org.Mm.eg.db, 
                   keyType = "SYMBOL", 
                   ont = "BP",
                   pAdjustMethod = "BH", pvalueCutoff = 0.05, eps = 0, BPPARAM = parameters)

gseaBP_36_pval <- gseGO(rangos.hgnc36_pval, OrgDb = org.Mm.eg.db, 
                   keyType = "SYMBOL", 
                   ont = "BP",
                   pAdjustMethod = "BH", pvalueCutoff = 0.05, eps = 0, BPPARAM = parameters)

dim(gseaBP)

head(gseaBP[,c(2,5,7)])

dim(gseaBP_36)

head(gseaBP_36[,c(2,5,7)])

dim(gseaBP_pval)

head(gseaBP_pval[,c(2,5,7)])

dim(gseaBP_36_pval)

head(gseaBP_36_pval[,c(2,5,7)])
#-------------------------------------------------------------------------------------------------------
# We get too many, so we can group together those GOs that are similar/or reference the same paths:
gseaBPs <- simplify(gseaBP, cutoff=0.35, by="p.adjust", select_fun=min)
gseaBPs_36 <- simplify(gseaBP_36, cutoff=0.35, by="p.adjust", select_fun=min)# simplify solo funciona para gseaGO
gseaBPs_pval <- simplify(gseaBP_pval, cutoff=0.35, by="p.adjust", select_fun=min)
gseaBPs_36_pval <- simplify(gseaBP_36_pval, cutoff=0.35, by="p.adjust", select_fun=min)

head(gseaBPs[,c(2,5,7)])
dim(gseaBPs)

head(gseaBPs_36[,c(2,5,7)])
dim(gseaBPs_36)

head(gseaBPs_pval[,c(2,5,7)])
dim(gseaBPs_pval)

head(gseaBPs_36_pval[,c(2,5,7)])
dim(gseaBPs_36_pval)

gseaBPs <- dplyr::arrange(gseaBPs, desc(NES))
gseaBPs[,c(2,5)]

gseaBPs_36 <- dplyr::arrange(gseaBPs_36, desc(NES))
gseaBPs_36[,c(2,5)]

gseaBPs_pval <- dplyr::arrange(gseaBPs_pval, desc(NES))
gseaBPs_pval[,c(2,5)]

gseaBPs_36_pval <- dplyr::arrange(gseaBPs_36_pval, desc(NES))
gseaBPs_36_pval[,c(2,5)]

gseaplot2(gseaBPs, 1:3, pvalue_table=T, base_size=12)
gseaplot2(gseaBPs_36, 1:3, pvalue_table=T, base_size=12)

gseaplot2(gseaBPs_pval, 1:3, pvalue_table=T, base_size=12)
gseaplot2(gseaBPs_36_pval, 1:3, pvalue_table=T, base_size=12)

dotplot(gseaBPs, x = 'NES', showCategory=40, label_format=80, font.size = 10)
dotplot(gseaBPs_36, x = 'NES', showCategory=40, label_format=80, font.size = 10)
dotplot(gseaBPs_pval, x = 'NES', showCategory=40, label_format=80, font.size = 10)
dotplot(gseaBPs_36_pval, x = 'NES', showCategory=40, label_format=80, font.size = 10)

# -------------------------------------------------------------------------------------------------------gseaBPs.emap <- pairwise_termsim(gseaBPs) 
emapplot(gseaBPs.emap)#enrichment map plot

gseaBPs.emap_36 <- pairwise_termsim(gseaBPs_36) 
emapplot(gseaBPs.emap_36)

#-------------------------------------------------------------------------------------------------------
# Now for Molecular Functions
gseaMF <- gseGO(rangos.hgnc, OrgDb = org.Mm.eg.db, keyType = "SYMBOL", ont = "MF",
                pAdjustMethod = "BH", pvalueCutoff = 0.05, eps = 0, BPPARAM = parameters)
gseaMF[,c(2,5,7)] |> arrange(desc(NES))
dim(gseaMF)

gseaMF_36 <- gseGO(rangos.hgnc36, OrgDb = org.Mm.eg.db, keyType = "SYMBOL", ont = "MF",
                pAdjustMethod = "BH", pvalueCutoff = 0.05, eps = 0, BPPARAM = parameters)
gseaMF_36[,c(2,5,7)] |> arrange(desc(NES))
dim(gseaMF_36)

gseaMF_pval <- gseGO(rangos.hgnc_pval, OrgDb = org.Mm.eg.db, keyType = "SYMBOL", ont = "MF",
                pAdjustMethod = "BH", pvalueCutoff = 0.05, eps = 0, BPPARAM = parameters)
gseaMF_pval[,c(2,5,7)] |> arrange(desc(NES))
dim(gseaMF_pval)

gseaMF_36_pval <- gseGO(rangos.hgnc36_pval, OrgDb = org.Mm.eg.db, keyType = "SYMBOL", ont = "MF",
                   pAdjustMethod = "BH", pvalueCutoff = 0.05, eps = 0, BPPARAM = parameters)
gseaMF_36_pval[,c(2,5,7)] |> arrange(desc(NES))
dim(gseaMF_36_pval)

gseaMFs <- simplify(gseaMF, cutoff=1, by="p.adjust", select_fun=min)
dim(gseaMFs)

gseaMFs_36 <- simplify(gseaMF_36, cutoff=1, by="p.adjust", select_fun=min)
dim(gseaMFs_36)

gseaMFs_pval <- simplify(gseaMF_pval, cutoff=1, by="p.adjust", select_fun=min)
dim(gseaMFs)

gseaMFs_36_pval <- simplify(gseaMF_36_pval, cutoff=1, by="p.adjust", select_fun=min)
dim(gseaMFs_36)

dotplot(gseaMFs, x = 'enrichmentScore', showCategory=40, label_format=80, font.size = 10)
cnetplot(gseaMFs)

dotplot(gseaMFs_36, x = 'enrichmentScore', showCategory=40, label_format=80, font.size = 10)
cnetplot(gseaMFs_36)

dotplot(gseaMFs_pval, x = 'enrichmentScore', showCategory=40, label_format=80, font.size = 10)
cnetplot(gseaMFs_pval)

dotplot(gseaMFs_36_pval, x = 'enrichmentScore', showCategory=40, label_format=80, font.size = 10)
cnetplot(gseaMFs_36_pval)

gseaMFs.emap <- pairwise_termsim(gseaMFs)
emapplot(gseaMFs.emap)

gseaMFs.emap_36 <- pairwise_termsim(gseaMFs_36)
emapplot(gseaMFs.emap_36)

ribosome.genes <- geneInCategory(gseaMFs)[["GO:0006119"]]
intersect(all.degs_yc_pbic, ribosome.genes)
intersect(all.degs_yc_pbic36, ribosome.genes)

#-------------------------------------------------------------------------------------------------------
# Pathways from REACTOME:
mmCP = read.gmt("~/m2.cp.reactome.v2026.1.Mm.symbols.gmt") 
dim(mmCP)

gseaCP <- GSEA(rangos.hgnc, TERM2GENE = mmCP, eps = 1e-50, BPPARAM = parameters)
dim(gseaCP)
View(gseaCP@result)
gseaCP[,c(5,7)]

gseaCP_36 <- GSEA(rangos.hgnc36, TERM2GENE = mmCP, eps = 1e-50, BPPARAM = parameters)
dim(gseaCP_36)
View(gseaCP_36@result)
gseaCP_36[,c(5,7)]

gseaCP_pval <- GSEA(rangos.hgnc_pval, TERM2GENE = mmCP, eps = 1e-50, BPPARAM = parameters)
dim(gseaCP_pval)
View(gseaCP_pval@result)
gseaCP_pval[,c(5,7)]

gseaCP_36_pval <- GSEA(rangos.hgnc36_pval, TERM2GENE = mmCP, eps = 1e-50, BPPARAM = parameters)
dim(gseaCP_36_pval)
View(gseaCP_36_pval@result)
gseaCP_36_pval[,c(5,7)]


gseaCP <- dplyr::arrange(gseaCP, desc(NES))
gseaCP[,c(1,5)]

gseaCP_36 <- dplyr::arrange(gseaCP_36, desc(NES))
gseaCP_36[,c(1,5)]

gseaCP_pval <- dplyr::arrange(gseaCP_pval, desc(NES))
gseaCP_pval[,c(1,5)]

gseaCP_36_pval <- dplyr::arrange(gseaCP_36_pval, desc(NES))
gseaCP_36_pval [,c(1,5)]

#-------------------------------------------------------------------------------------------------------

gseaplot(gseaCP, geneSetID = 3, title = gseaCP[3,1])
gseaplot2(gseaCP, geneSetID = c(1,2,3), title = "GSEA in HALLMARKS", base_size = 10)
gseaplot2(gseaCP, geneSetID = c(1,2,3), title = "GSEA in HALLMARKS", pvalue_table = T,
          subplots = 1:2, base_size = 10, rel_heights = c(1,1,0))
dotplot(gseaCP, x = 'NES', showCategory = 15, label_format=80, font.size = 10)
geneInCategory(gseaCP)[[1]] %>% sort()

gseaplot(gseaCP_36, geneSetID = 3, title = gseaCP_36[3,1])
gseaplot2(gseaCP_36, geneSetID = c(1,2,3), title = "GSEA in HALLMARKS", base_size = 10)
gseaplot2(gseaCP_36, geneSetID = c(1,2,3), title = "GSEA in HALLMARKS", pvalue_table = T,
          subplots = 1:2, base_size = 10, rel_heights = c(1,1,0))
dotplot(gseaCP_36, x = 'NES', showCategory = 15, label_format=80, font.size = 10)
geneInCategory(gseaCP_36)[[1]] %>% sort()

gseaplot(gseaCP_pval, geneSetID = 3, title = gseaCP_pval[3,1])
gseaplot2(gseaCP_pval, geneSetID = c(1,2,3), title = "GSEA in HALLMARKS", base_size = 10)
gseaplot2(gseaCP_pval, geneSetID = c(1,2,3), title = "GSEA in HALLMARKS", pvalue_table = T,
          subplots = 1:2, base_size = 10, rel_heights = c(1,1,0))
dotplot(gseaCP_pval, x = 'NES', showCategory = 15, label_format=80, font.size = 10)
geneInCategory(gseaCP)[[1]] %>% sort()

gseaplot(gseaCP_36_pval, geneSetID = 3, title = gseaCP_36_pval[3,1])
gseaplot2(gseaCP_36_pval, geneSetID = c(1,2,3), title = "GSEA in HALLMARKS", base_size = 10)
gseaplot2(gseaCP_36_pval, geneSetID = c(1,2,3), title = "GSEA in HALLMARKS", pvalue_table = T,
          subplots = 1:2, base_size = 10, rel_heights = c(1,1,0))
dotplot(gseaCP_36_pval, x = 'NES', showCategory = 15, label_format=80, font.size = 10)
geneInCategory(gseaCP_36_pval)[[1]] %>% sort()

#-------------------------------------------------------------------------------------------------------
# FOR KEGG
keys(org.Mm.eg.db) # identificadores de genes en gene IDs

# La base de datos para traducirlos de unos a otros tiene la opción
# keyTypes (filas), y en las columnas los tipos de clave

columns(org.Mm.eg.db)
# nos interesa ENTRZID que es el identificador de GENE

misclaves <- head(keys(org.Mm.eg.db))

AnnotationDbi::select(org.Mm.eg.db, keys = misclaves, columns = c("SYMBOL","ENTREZID","GENENAME","ENSEMBL"))
#-------------------------------------------------------------------------------------------------------
# Id conversion

AnnotationDbi::mapIds(org.Mm.eg.db, keys = misclaves, column = "SYMBOL", keytype = "ENTREZID") 

entrezids <- mapIds(org.Mm.eg.db, keys = names(rangos.hgnc), column = 'ENTREZID', keytype='SYMBOL')
length(entrezids)
head(entrezids)
tail(entrezids)
table(names(entrezids) == names(rangos.hgnc))
# They should be identical They are already ranked because we had ranked rangos.hgnc

rangos.entrez <- rangos.hgnc
names(rangos.entrez) <- entrezids

rangos.entrez_36 <- rangos.hgnc36
names(rangos.entrez_36) <- entrezids

rangos.entrez_pval <- rangos.hgnc_pval
names(rangos.entrez_pval) <- entrezids

rangos.entrez_36_pval <- rangos.hgnc36_pval
names(rangos.entrez_36_pval) <- entrezids

# Remove rows with empty ENTREZID (if any):
table(is.na(names(rangos.entrez)))
rangos.entrez <- rangos.entrez [na.omit(names(rangos.entrez))]
# table(duplicated(rangos.entrez))
table(is.na(names(rangos.entrez_36)))
rangos.entrez_36 <- rangos.entrez [na.omit(names(rangos.entrez_36))]

table(is.na(names(rangos.entrez_pval)))
rangos.entrez_pval <- rangos.entrez [na.omit(names(rangos.entrez_pval))]

table(is.na(names(rangos.entrez_36_pval)))
rangos.entrez_36_pval <- rangos.entrez [na.omit(names(rangos.entrez_36_pval))]

head(rangos.entrez)
tail(rangos.entrez)

barplot(rangos.entrez, ylim = c(-15,15)) # para comprobar que esté ordenado
barplot(rangos.entrez_36, ylim = c(-15,15))


gsea.KEGG <- gseKEGG(rangos.entrez, organism = 'mmu', pvalueCutoff = 0.05, pAdjustMethod = "BH",
                     minGSSize = 10, maxGSSize = 500)
gsea.KEGG_36 <- gseKEGG(rangos.entrez_36, organism = 'mmu', pvalueCutoff = 0.05, pAdjustMethod = "BH",
                     minGSSize = 10, maxGSSize = 500)

gsea.KEGG_pval <- gseKEGG(rangos.entrez_pval, organism = 'mmu', pvalueCutoff = 0.05, pAdjustMethod = "BH",
                     minGSSize = 10, maxGSSize = 500)
gsea.KEGG_36_pval <- gseKEGG(rangos.entrez_36_pval, organism = 'mmu', pvalueCutoff = 0.05, pAdjustMethod = "BH",
                        minGSSize = 10, maxGSSize = 500)

dim(gsea.KEGG) 
gsea.KEGG <- dplyr::arrange(gsea.KEGG, desc(NES))
gsea.KEGG[,c(2,5,7)]

dim(gsea.KEGG_36) 
gsea.KEGG_36 <- dplyr::arrange(gsea.KEGG_36, desc(NES))
gsea.KEGG_36[,c(2,5,7)]

dim(gsea.KEGG_pval) 
gsea.KEGG_pval <- dplyr::arrange(gsea.KEGG_pval, desc(NES))
gsea.KEGG_pval[,c(2,5,7)]

dim(gsea.KEGG_36_pval) 
gsea.KEGG_36_pval <- dplyr::arrange(gsea.KEGG_36_pval, desc(NES))
gsea.KEGG_36_pval[,c(2,5,7)]

gseaplot2(gsea.KEGG, geneSetID = c(1,35), title = "GSEA in KEGG", base_size = 10)
gseaplot2(gsea.KEGG_36, geneSetID = c(1,37), title = "GSEA in KEGG", base_size = 10)

dotplot(gsea.KEGG, x = 'NES', showCategory = 50, label_format=100, font.size = 8, size = "NES")
dotplot(gsea.KEGG_36, x = 'NES', showCategory = 50, label_format=100, font.size = 8, size = "NES")
