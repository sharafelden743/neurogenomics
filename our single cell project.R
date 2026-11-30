###load male data , using read mtx or read 10x
library(Seurat) 
library(dplyr)
library(patchwork)
male_wt = ReadMtx(mtx = "GSE313890_RAW/male/wt/GSM9377137_M_WT_1_filteredmatrix.mtx.gz"
                  ,cells = "GSE313890_RAW/male/wt/GSM9377137_M_WT_1_filteredbarcodes.tsv.gz"
                  ,features = "GSE313890_RAW/male/wt/GSM9377137_M_WT_1_filteredfeatures.tsv.gz")
male_het = ReadMtx(mtx = "GSE313890_RAW/male/het/GSM9377135_M_HET_1_filteredmatrix.mtx.gz"
                   ,cells = "GSE313890_RAW/male/het/GSM9377135_M_HET_1_filteredbarcodes.tsv.gz"
                    ,features = 'GSE313890_RAW/male/het/GSM9377135_M_HET_1_filteredfeatures.tsv.gz')
####load female data 
female_wt = ReadMtx(mtx = "GSE313890_RAW/female/wt/GSM9377132_F_WT_2_filteredmatrix.mtx.gz"
                    ,cells ='GSE313890_RAW/female/wt/GSM9377132_F_WT_2_filteredbarcodes.tsv.gz'
                    ,features = "GSE313890_RAW/female/wt/GSM9377132_F_WT_2_filteredfeatures.tsv.gz")
female_het = ReadMtx(mtx = 'GSE313890_RAW/female/het/GSM9377128_F_HET_1_filteredmatrix.mtx.gz'
                     ,cells = 'GSE313890_RAW/female/het/GSM9377128_F_HET_1_filteredbarcodes.tsv.gz'
                     ,features = 'GSE313890_RAW/female/het/GSM9377128_F_HET_1_filteredfeatures.tsv.gz')
####creating seurat objects  
male_wt = CreateSeuratObject(counts = male_wt , project = 'maleWT',min.cells = 3 ,min.features = 200)
male_het =CreateSeuratObject(counts = male_het ,project = 'maleHET',min.cells = 3,min.features = 200)
female_wt = CreateSeuratObject(counts = female_wt ,project = 'femaleWT',min.cells = 3,min.features = 200)
female_het = CreateSeuratObject(counts = female_het , project = 'femaleHET',min.cells = 3 , min.features = 200)
head(male_wt@meta.data)
head(male_het@meta.data)
head(female_wt@meta.data)
head(female_het@meta.data)
####calculate mitochondrial DNA % (remember , mus musculus mitochondrial genes start with ^mt- NOT ^MT-)
male_wt[['percent.mt']] = PercentageFeatureSet(male_wt,pattern = "^mt-")
male_het[['percent.mt']] = PercentageFeatureSet(male_het ,pattern = "^mt-")
female_wt[['percent.mt']] = PercentageFeatureSet(female_wt ,pattern = "^mt-")
female_het[['percent.mt']] = PercentageFeatureSet(female_het,pattern = "^mt-")
summary(male_wt$percent.mt)
##VIOLINplot
VlnPlot(male_wt,features = c("nFeature_RNA","nCount_RNA",'percent.mt'),ncol = 3)
VlnPlot(male_het,features = c("nFeature_RNA","nCount_RNA",'percent.mt'),ncol = 3)
VlnPlot(female_wt,features = c("nFeature_RNA","nCount_RNA",'percent.mt'),ncol = 3)
VlnPlot(female_het,features = c("nFeature_RNA","nCount_RNA",'percent.mt'),ncol = 3)
###featureplots for all 
##male_wt 
plot1 =FeatureScatter(male_wt,feature1 = "nFeature_RNA" ,feature2 = 'percent.mt')
plot2 = FeatureScatter(male_wt,feature1 ="nCount_RNA",feature2 = 'percent.mt' )
plot3 =FeatureScatter(male_wt,feature1 ="nFeature_RNA",feature2 = "nCount_RNA" )
plot1 + plot2 +plot3
##maleHET
plot4 =FeatureScatter(male_het,feature1 = "nFeature_RNA" ,feature2 = 'percent.mt')
plot5 = FeatureScatter(male_het,feature1 ="nCount_RNA",feature2 = 'percent.mt' )
plot6 =FeatureScatter(male_het,feature1 ="nFeature_RNA",feature2 = "nCount_RNA" )
plot4+plot5+plot6
##femaleWT
plot7 =FeatureScatter(female_wt,feature1 = "nFeature_RNA" ,feature2 = 'percent.mt')
plot8 = FeatureScatter(female_wt,feature1 ="nCount_RNA",feature2 = 'percent.mt' )
plot9 =FeatureScatter(female_wt,feature1 ="nFeature_RNA",feature2 = "nCount_RNA" )
plot7+plot8+plot9
##FEMALE HET
plot10 =FeatureScatter(female_het,feature1 = "nFeature_RNA" ,feature2 = 'percent.mt')
plot11 = FeatureScatter(female_het,feature1 ="nCount_RNA",feature2 = 'percent.mt' )
plot12 =FeatureScatter(female_het,feature1 ="nFeature_RNA",feature2 = "nCount_RNA" )
plot10 +plot11+plot12
###fitering
male_wt<- subset(male_wt, subset = nFeature_RNA > 200 & nFeature_RNA < 2500 & percent.mt < 5)
  male_het <- subset(male_het, subset = nFeature_RNA > 200 & nFeature_RNA < 2500 & percent.mt < 5)
  female_wt<- subset(female_wt, subset = nFeature_RNA > 200 & nFeature_RNA < 2500 & percent.mt < 5)  
  female_het <- subset(female_het, subset = nFeature_RNA > 200 & nFeature_RNA < 2500 & percent.mt < 5)  
  dim(male_wt)
dim(male_het)  
dim(female_wt)
dim(female_het)
###data normalisation
male_wt = NormalizeData(male_wt)
male_het =NormalizeData(male_het)
female_wt = NormalizeData(female_wt)
female_het = NormalizeData(female_het)
###variable feature selection
male_wt = FindVariableFeatures(male_wt,selection.method = 'vst',nfeatures = 2000)
male_het = FindVariableFeatures(male_het,selection.method = 'vst',nfeatures = 2000)
female_wt = FindVariableFeatures(female_wt,selection.method = 'vst',nfeatures = 2000)
female_het = FindVariableFeatures(female_het ,selection.method = 'vst',nfeatures = 2000)
##identify top10 variable features 
top10male_wt = head(VariableFeatures(male_wt),10)
top10male_het = head(VariableFeatures(male_het),10)
top1ofemaleWT =head(VariableFeatures(female_wt),10)
top10female_het = head(VariableFeatures(female_het),10)
###plot variablefeatures with & without labeling (merging both plots didnt work)
VFPLOT1 = VariableFeaturePlot(male_wt)
VFPLOT2 = LabelPoints(plot = VFPLOT1 ,points = top10male_wt,repel = TRUE)
VFPLOT1
VFPLOT2

vfplot3 =VariableFeaturePlot(male_het)
vfplot4 = LabelPoints(plot = vfplot3 ,points = top10male_het,repel = TRUE)
vfplot3
vfplot4

vfplot5 = VariableFeaturePlot(female_wt)
vfplot6 = LabelPoints(plot = vfplot5,points = top1ofemaleWT,repel = TRUE)
vfplot5
vfplot6

vfplot7 = VariableFeaturePlot(female_het)
vfplot8 = LabelPoints(plot = vfplot7,points = top10female_het,repel = TRUE)
vfplot7
vfplot8

####scaling data 
# prior to dimensional reduction techniques like PCA. The ScaleData() function:
#Shifts the expression of each gene, so that the mean expression across cells is 0
#Scales the expression of each gene, so that the variance across cells is 1
#This step gives equal weight in downstream analyses, so that highly-expressed genes do not dominate
allgenesmale_wt = rownames(male_wt)
male_wt = ScaleData(male_wt,features = allgenesmale_wt)

allgenesmale_het = rownames(male_het)
male_het = ScaleData(male_het,features = allgenesmale_het)

allgenesfemale_wt = rownames(female_wt)
female_wt =ScaleData(female_wt,features = allgenesfemale_wt)

allgenes_female_het = rownames(female_het)
female_het = ScaleData(female_het , features = allgenes_female_het)


###merge/combine data for easier visualisations
combined <- merge(
  male_wt,
  y = c(male_het, female_wt, female_het),
  add.cell.ids = c(
    "MaleWT",
    "MaleHET",
    "FemaleWT",
    "FemaleHET"
  )
)
combined <- JoinLayers(combined)
combined
table(combined$orig.ident)
dim(combined)
combined <- NormalizeData(combined)

combined <- FindVariableFeatures(
  combined,
  selection.method = "vst",
  nfeatures = 2000
)

combined <- ScaleData(combined)
####pcaplots & other visualisation
combined = RunPCA(combined,features = VariableFeatures(object = combined))
DimPlot(combined,reduction = 'pca') + NoLegend()
VizDimLoadings(combined , dims = 1:2 ,reduction = 'pca')

DimHeatmap(combined,dims = 1:15 ,cells = 500 , balanced = TRUE)
ElbowPlot(combined)
###CLUSTERING 
combined = FindNeighbors(combined,dims = 1:10)
combined = FindClusters(combined,resolution = 0.5)
head(Idents(combined))
table(Idents(combined))
combined = RunUMAP(combined,dims = 1:10)
DimPlot(combined , reduction = 'umap')
###find markers of each 12 cluster,arrange and filter them by pvalue adjusted,view first20
##we are exploring , then finding all markers for file
##for example cluster 2
cluster2markers = FindMarkers(combined,ident.1 = 2)
cluster2markers = cluster2markers%>%
  filter(p_val_adj < 0.05) %>% arrange(p_val_adj)
head(cluster2markers,20)
##also we would explore the most abundant clusters , as we see clusters 0,1,2
cluster0markers = FindMarkers(combined,ident.1 = 0)
cluster0markers <- cluster0markers%>%
  filter(p_val_adj < 0.05) %>%
  arrange(p_val_adj)
head(cluster0markers,20)
###cluster1
cluster1markers = FindMarkers(combined ,ident.1 = 1)
cluster1markers = cluster1markers %>%
  filter(p_val_adj < 0.05) %>% arrange(p_val_adj)
head(cluster1markers,20)
###finding all markers in our clusters and identify top 20marker in every cluster
allMARKERS = FindAllMarkers(combined,only.pos = TRUE)
allMARKERS %>% group_by(cluster) %>% dplyr::filter(avg_log2FC >1 , p_val_adj<0.05)
print(allMARKERS,20)
#additional for top20 each cluster 
top20markereverycluster = allMARKERS %>% group_by(cluster) %>% dplyr::filter(avg_log2FC >1 , p_val_adj<0.05) %>% 
  arrange(desc(avg_log2FC)) %>% slice_head(n=20) 
##selected markers table for visualisation خطوه اضافيه
selected_markers <- allMARKERS %>%
  filter(
    avg_log2FC > 1,
    p_val_adj < 0.05,
    pct.1 >= 0.25,
    pct.2 <= 0.25
  ) %>%
  group_by(cluster) %>%
  arrange(
    desc(avg_log2FC),
    desc(pct.1 - pct.2),
    .by_group = TRUE
  ) %>%
  slice_head(n = 5) %>%
  ungroup()
head(selected_markers$gene , 65)
###violinplot ,dot plot(for some ofthem) and feature plot using selected markers of each cluster
#cluster0
VlnPlot(combined,features = c("Gm43221","Gm42962","9130015G15Rik"),pt.size = 0)
DotPlot(combined,features = c("Gm43221","Gm42962","9130015G15Rik")) + RotatedAxis()
FeaturePlot(combined,features = c("Gm43221","Gm42962","9130015G15Rik"))
##cluster1
VlnPlot(combined,features = c("Gm2244","Plod1","Zbed5-ps","Gm42477","Gm43713"))
FeaturePlot(combined,features = c("Gm2244","Plod1","Zbed5-ps","Gm42477","Gm43713"))
DotPlot(combined,features = c("Gm2244","Plod1","Zbed5-ps","Gm42477","Gm43713"))+RotatedAxis()
##cluster2 
VlnPlot(combined ,features = c( "Cebpa","Aif1","Rhob" ,"Ccl9","Rgs2"))
FeaturePlot(combined ,features = c( "Cebpa","Aif1","Rhob" ,"Ccl9","Rgs2"))
DotPlot(combined ,features = c( "Cebpa","Aif1","Rhob" ,"Ccl9","Rgs2"))+RotatedAxis()
##cluster3 
VlnPlot(combined ,features = c("Sostdc1", "Enpp2" ,"Wfdc2","Prlr", "Ecrg4" ))
FeaturePlot(combined,features = c("Sostdc1", "Enpp2" ,"Wfdc2","Prlr", "Ecrg4" ) )
DotPlot(combined,features = c("Sostdc1", "Enpp2" ,"Wfdc2","Prlr", "Ecrg4" )) +RotatedAxis()
##cluster4
VlnPlot(combined,features = c("Krt18","Wdr86","Otx2","Nme5" ,"Drc7"))
FeaturePlot(combined,features = c("Krt18","Wdr86","Otx2","Nme5" ,"Drc7"))       
###cluster5 
VlnPlot(combined,features = c("Cd74","Ifi27l2a","Cxcl16","Emp3","Sh3bgrl3"))
FeaturePlot(combined,features = c("Cd74","Ifi27l2a","Cxcl16","Emp3","Sh3bgrl3"))
##cluster6 
VlnPlot(combined,features = c( "Spta1","Hbb-bt","Hbq1b","Trim10","Slc4a1"))
FeaturePlot(combined,features = c( "Spta1","Hbb-bt","Hbq1b","Trim10","Slc4a1"))
###i fed up , that's enough , let's do a heatmap
### iwill try using the top 20 marker for this heatmap
DoHeatmap(combined , features = top20markereverycluster$gene)+ NoLegend()
####so noisy , so we will do heatmap of top 10
top10markerallclusters = allMARKERS %>%
  filter(avg_log2FC > 1, p_val_adj < 0.05) %>%
  group_by(cluster) %>%
  arrange(desc(avg_log2FC), .by_group = TRUE) %>%
  slice_head(n = 10) %>%
  ungroup()

genes_heatmap <- unique(top10markerallclusters$gene)

genes_heatmap <- intersect(genes_heatmap, rownames(combined))

combined <- ScaleData(combined, features = genes_heatmap)

DoHeatmap(combined, features = genes_heatmap) + NoLegend()


DoHeatmap(combined,features = top10markerallclusters$gene) +NoLegend()
####cell type annotation by single R (instead of searching multiple papers)
BiocManager::install(c("SingleR", "celldex"))
library(SingleR)
library(celldex)
library(SingleCellExperiment)
### downloading a reference ( since we are working on mus musculus scRNA data) 
##very important : the reference i'm using is a general rna seq ref, not specific for neurotranscriptomic data
reference = MouseRNAseqData()
table(reference$label.main)
###convert seurat object into a single cell experiment
SCE = as.SingleCellExperiment(combined)
###predicting cell types by markers found
predictions = SingleR(test = SCE ,ref = reference ,labels = reference$label.main ,clusters = combined$seurat_clusters)
predictions$labels
###commbine predictions with our umap
clusterannotations = predictions$labels
names(clusterannotations) = levels(combined)
combined$SingleR_label = clusterannotations[as.character(combined$seurat_clusters)] 
###there is a problem
levels(combined)
clusterannotations
names(clusterannotations)
length(clusterannotations[as.character(combined$seurat_clusters)])
combined$SingleR_label <- unname(
  clusterannotations[as.character(combined$seurat_clusters)]
)
table(combined$SingleR_label)
### final umap with annotations 
DimPlot(combined,group.by = "SingleR_label" ,label = TRUE ,repel = TRUE)
####additional but important : comparing clusters with single r labels 
#this will give us a table of clusters and no of cells that single R clasified them into a cell type
table(cluster = combined$seurat_clusters ,cellType =combined$SingleR_label)
###percentage of each cell type in all clusters 
prop.table(table(cluster = combined$seurat_clusters ,cellType =combined$SingleR_label),margin = 1)
###singleR FOR EACH CELL (TO CHECK CELL ANNOTTIONS)
predictions_cell <- SingleR(
  test = SCE,
  ref = reference,
  labels = reference$label.main
)
combined$SingleR_cell_label <- predictions_cell$labels

table(
  cluster = combined$seurat_clusters,
  cellType = combined$SingleR_cell_label
)
prop.table(
  table(
    cluster = combined$seurat_clusters,
    cellType = combined$SingleR_cell_label
  ),
  margin = 1
)
round(
  prop.table(
    table(
      cluster = combined$seurat_clusters,
      cellType = combined$SingleR_cell_label
    ),
    margin = 1
  ) * 100,
  2
)
##ALSO  we will explore markers in cluster 8 (ا 33.58% Epithelial cells,.24.63% Neurons,20.15% Astrocytes, 11.94% Microglia,6.72% Fibroblasts)
cluster8_markers <- FindMarkers(
  combined,
  ident.1 = 8
)

cluster8_markers <- cluster8_markers %>%
  filter(p_val_adj < 0.05) %>%
  arrange(desc(avg_log2FC))

head(cluster8_markers, 20)
markers_cluster8 <- c(
  "Ccdc153", "Sntn", "Fam183b", "Foxj1", "Tmem212",
  "Aqp4", "Gfap", "Aldoc", "Slc1a3",
  "Snap25", "Syt1", "Rbfox3", "Map2",
  "Acta2", "Tagln", "Pdgfrb", "Rgs5"
)

DotPlot(
  combined,
  features = markers_cluster8,
  group.by = "seurat_clusters"
) + RotatedAxis()
