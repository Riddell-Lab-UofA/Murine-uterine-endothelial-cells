#Setting up Seurat Objects
library(dplyr)
library(Seurat)
library(tibble)
library(ggplot2)
library(patchwork)
library(DESeq2)
library(clusterProfiler)
library(org.Mm.eg.db)
library(AnnotationDbi)
library(EnhancedVolcano)
library(scCustomize)

Young_Diestrus <- readRDS(file="D:/scRNAseq/Winkler et al 2024 deposited data_mouse_uterus/integrated with Garcia Rivas 2025/RDS/fourMoDiestrus")
Young_Preg_GD55 <- readRDS(file="D:/scRNAseq/Winkler et al 2024 deposited data_mouse_uterus/integrated with Garcia Rivas 2025/RDS/fourMoPregnantGD5")
Young_Preg_GD65 <- readRDS(file="D:/scRNAseq/Winkler et al 2024 deposited data_mouse_uterus/integrated with Garcia Rivas 2025/RDS/DY_E65.rds")
Young_Preg_GD105 <- readRDS(file="D:/scRNAseq/Winkler et al 2024 deposited data_mouse_uterus/integrated with Garcia Rivas 2025/RDS/D9Y_E105.rds")
NineMo_Diestrus <- readRDS(file="D:/scRNAseq/Winkler et al 2024 deposited data_mouse_uterus/integrated with Garcia Rivas 2025/RDS/nineMoDiestrus")
TwelveMo_Diestrus <- readRDS(file="D:/scRNAseq/Winkler et al 2024 deposited data_mouse_uterus/integrated with Garcia Rivas 2025/RDS/twelveMoDiestrus")

saveRDS(EC_subsetmerged, file = "J:/Wendy/Mouse AUP4423/Bioinformatics/NEW Winkler et al 2024 deposited data_mouse_uterus/integrated with Garcia Rivas 2025/RDS/ECsubclustermerged")
EC_subsetmerged <- readRDS(file = "J:/Wendy/Mouse AUP4423/Bioinformatics/NEW Winkler et al 2024 deposited data_mouse_uterus/integrated with Garcia Rivas 2025/RDS/ECsubclustermerged")

integrated <- readRDS(file = "J:/Wendy/Mouse AUP4423/Bioinformatics/NEW Winkler et al 2024 deposited data_mouse_uterus/integrated with Garcia Rivas 2025/RDS/integrated")

####Merging datasets together - Winkler 2024 + Garcia Rivas 2025####
integrated <- merge(x=Young_Diestrus, y=c(Young_Preg_GD55,Young_Preg_GD65,Young_Preg_GD105,
                                            NineMo_Diestrus,TwelveMo_Diestrus))

#Filtering the datasets
integrated[['percent.mt']] <- PercentageFeatureSet(integrated, pattern = '^MT-')
VlnPlot(integrated, features = c('nFeature_RNA','nCount_RNA','percent.mt'))

#Joining the layers 
integrated[['RNA']] <- JoinLayers(integrated[['RNA']])

#Pre-processing data
integrated <- NormalizeData(integrated, normalization.method = 'LogNormalize', scale.factor = 10000)
integrated <- FindVariableFeatures(integrated, selection.method = 'vst', nfeatures = 2000)
top10 <- head(VariableFeatures(integrated), 10)
LabelPoints(plot = VariableFeaturePlot(integrated), points = top10, repel = T)

#Scaling the data
all.genes <- rownames(integrated)
integrated <- ScaleData(integrated, features = all.genes)

#add metadata columns
young <- 'Young'
aged <- 'Aged'
diestrus <- 'Diestrus'
pregnant5_5 <- 'Pregnant GD5_5'
pregnant6_5 <- 'Pregnant GD6_5'
pregnant10_5 <- 'Pregnant GD10_5'

integrated$age <- integrated$orig.ident
integrated$age[integrated$orig.ident == 'E105'] <- young
integrated$age[integrated$orig.ident == 'twelveMoDiestrus5'] <- aged

integrated$uterinestatus <- integrated$orig.ident
integrated$uterinestatus[integrated$orig.ident == 'twelveMoDiestrus5'] <- diestrus
integrated$uterinestatus[integrated$orig.ident == 'fourMoPregnantGD5_7'] <- pregnant5_5
integrated$uterinestatus[integrated$orig.ident == 'E65'] <- pregnant6_5
integrated$uterinestatus[integrated$orig.ident == 'E105'] <- pregnant10_5

#Dimension reduction
integrated <- RunPCA(integrated, features = VariableFeatures(object = integrated))
ElbowPlot(integrated)

#Making the UMAP
integrated <- FindNeighbors(integrated, dims = 1:15)
integrated <- FindClusters(integrated, resolution = 1)
integrated <- RunUMAP(integrated, dims = 1:15)

p1 <- DimPlot(integrated, reduction = 'umap', label = T)
p2 <- DimPlot(integrated, group.by = 'orig.ident', label = T)

#Integrate layers
integrated[['RNA']] <- split(integrated[['RNA']],f = integrated$orig.ident)
integrated <- IntegrateLayers(integrated, method = CCAIntegration, orig.reduction = 'pca', new.reduction = 'integration.cca')
integrated[['RNA']] <- JoinLayers(integrated[['RNA']])

#Making the UMAP Part 2 Electric Boogaloo
integrated <- FindNeighbors(integrated, reduction = 'integration.cca', dims = 1:15)
integrated <- FindClusters(integrated, resolution = 1, cluster.name = 'cca.clusters')
integrated <- RunUMAP(integrated, reduction = 'integration.cca', dims = 1:15, reduction.name = 'umap.cca')

p1 <- DimPlot(integrated, reduction = 'umap.cca', label = T) + NoLegend()
p2 <- DimPlot(integrated, reduction = 'umap.cca', group.by = 'orig.ident')

#Identifying clusters
p3 <- FeaturePlot(integrated, features = c('Dcn','Itgb1','Thy1','Vim','Pdgfra','Pdgfrb'),
                  reduction = 'umap.cca')
cluster_28_markers <- FindMarkers(integrated, ident.1 = '28', only.pos = T)
write.csv(cluster_28_markers, file ='D:/scRNAseq/Winkler et al 2024 deposited data_mouse_uterus/integrated with Garcia Rivas 2025/gene lists for clusterID/cluster_28_markers.csv')

new.cluster.IDs <- c('Stromal cells','Stromal cells','Stromal cells','Stromal cells','Stromal cells','Stromal cells',
                     'Stromal cells', 'NK cells','Stromal cells','Stromal cells','Stromal cells','Stromal cells',
                     'DC','Macrophages','Stromal cells','Stromal cells','Activated NK/T cells','Epithelial cells',
                     'EC','Macrophages','Epithelial cells','T cells','Macrophages','SMC','NK cells','Macrophages',
                     'Stromal cells','Mast cells','DC')
names(new.cluster.IDs) <- levels(integrated)
integrated <- RenameIdents(integrated, new.cluster.IDs)
labelled_UMAP <- DimPlot(integrated, reduction = 'umap.cca', label = F, pt.size = 0.5) + NoLegend() + xlab('umap 1') + ylab ('umap 2')
LabelClusters(labelled_UMAP, id = 'ident', fontface = 'bold', box = F, repel=T, size = 7)

FeaturePlot(integrated, features = c('Pecam1','Vegfa','Vegfc','Kdr','Flt4','Adamts3','Ccbe1'), reduction = 'umap.cca')
VlnPlot(integrated, features = c('Pecam1','Vegfa','Vegfc','Kdr','Flt4','Adamts3','Ccbe1'), pt.size = 0)
RidgePlot(integrated, features = c('Pecam1','Vegfa','Vegfc','Kdr','Flt4','Adamts3','Ccbe1'))
DotPlot(integrated, features = c('Pecam1','Erg','Vegfa','Vegfc','Kdr','Flt4','Angpt2','Tek'))+RotatedAxis()+scale_color_gradient2(
  low = 'springgreen4', high ='mediumorchid3', mid = 'mistyrose')
DotPlot(integrated, features = c('Dcn','Cdh1','Epcam','Pecam1','Cdh5','Acta2','Ptprc','H2-Ab1','Cd14','Mitf','Cd3d','Cd3g','Eomes','Ncr1','Gzmd','Cd8a'))+RotatedAxis()+scale_color_gradient2(
  low = 'springgreen4', high ='mediumorchid3', mid = 'mistyrose')



DotPlot(integrated, features = c('Pecam1','Vegfa','Vegfc','Kdr','Flt4','Adamts3','Ccbe1','Angpt2','Tek'))+RotatedAxis()+scale_color_gradient2(
  low = 'springgreen4', high ='mediumorchid3', mid = 'mistyrose')
DotPlot(integrated, features = c('Pecam1','Kdr','Cdh5','Angpt2','Tek'))+RotatedAxis()+scale_color_gradient2(low = 'springgreen4', high ='mediumorchid3', mid = 'mistyrose')

DimPlot(integrated, reduction = 'umap.cca', group.by = 'age')
DimPlot (integrated, reduction = 'umap.cca', group.by = 'uterinestatus')

saveRDS(integrated, file = "E:/scRNAseq/Winkler et al 2024 deposited data_mouse_uterus/integrated with Garcia Rivas 2025/RDS/integrated")

#uterine status

earlypreg <- 'Early Gestation'
midpreg <- 'Mid Gestation'
notpreg <- 'Non-Pregnant'
integrated$gestation <- integrated$uterinestatus
integrated$gestation[integrated$uterinestatus == 'Diestrus'] <- notpreg
integrated$gestation[integrated$uterinestatus == 'Pregnant GD5_5'] <- earlypreg
integrated$gestation[integrated$uterinestatus == 'Pregnant GD6_5'] <- earlypreg
integrated$gestation[integrated$uterinestatus == 'Pregnant GD10_5'] <- midpreg

gestation_layers <- c('Non-Pregnant','Early Gestation','Mid Gestation') #for violin plots
gestation_layers <- c('Mid Gestation','Early Gestation','Non-Pregnant') 
Idents(integrated) <- integrated$gestation
Idents(integrated) <- factor(Idents(integrated),levels = gestation_layers)

VlnPlot(integrated, features = c('Vegfa','Vegfc','Angpt2'), pt.size = 0, ncol = 4)
DotPlot(integrated, features = c('Vegfa','Vegfc','Angpt2'))+RotatedAxis()+scale_color_gradient2(
  low = 'springgreen4', high ='mediumorchid3', mid = 'mistyrose')


####subcluster EC#####

VlnPlot(EC_subsetmerged, features = c('nFeature_RNA','nCount_RNA','percent.mt'))

EC_subcluster <- subset(x= integrated, subset = Pecam1>0.1 & Ptprc==0, idents = 'EC')
FeaturePlot(EC_subcluster, features = c('Pecam1','Ptprc'), reduction = 'umap.cca')
DimPlot(EC_subcluster, reduction = 'umap.cca', label = T)

EC_subcluster <- NormalizeData(EC_subcluster, normalization.method = 'LogNormalize', scale.factor = 10000)
EC_subcluster <- FindVariableFeatures(EC_subcluster, selection.method = 'vst', nfeatures = 2000)
EC_subcluster <- ScaleData(EC_subcluster, features = all.genes)
EC_subcluster <- RunPCA(EC_subcluster)
ElbowPlot(EC_subcluster)

EC_subcluster <- FindNeighbors(EC_subcluster, dims = 1:12)
EC_subcluster <- FindClusters(EC_subcluster, resolution = 1)
EC_subcluster <- RunUMAP(EC_subcluster, dims = 1:12)

DimPlot(EC_subcluster, reduction = 'umap', label = T)
DimPlot(EC_subcluster, reduction = 'umap', group.by = 'age')
DimPlot(EC_subcluster, reduction = 'umap', group.by = 'uterinestatus')

saveRDS(EC_subcluster, file = "D:/scRNAseq/Winkler et al 2024 deposited data_mouse_uterus/integrated with Garcia Rivas 2025/RDS/EC_subcluster")

#Further integration of EC subclusters

Idents(EC_subcluster) <- EC_subcluster$orig.ident
Idents(EC_subcluster)
EC_subsetWinkler <- subset(x= EC_subcluster, idents = c('fourMoDiestrus1', 'fourMoDiestrus2','fourMoDiestrus3',
                                                        'fourMoPregnantGD5_1', 'fourMoPregnantGD5_2','fourMoPregnantGD5_3',
                                                        'fourMoPregnantGD5_4','fourMoPregnantGD5_5','fourMoPregnantGD5_6',
                                                        'fourMoPregnantGD5_7','nineMoDiestrus2','nineMoDiestrus3',
                                                        'twelveMoDiestrus1','twelveMoDiestrus2','twelveMoDiestrus3',
                                                        'twelveMoDiestrus4','twelveMoDiestrus5'))

EC_subsetGarciaRivas <- subset(x= EC_subcluster, idents = c('E65','E105'))
saveRDS(EC_subsetWinkler, file ="D:/scRNAseq/Winkler et al 2024 deposited data_mouse_uterus/integrated with Garcia Rivas 2025/RDS/EC_subclusterWinkler")
saveRDS(EC_subsetGarciaRivas, file ="D:/scRNAseq/Winkler et al 2024 deposited data_mouse_uterus/integrated with Garcia Rivas 2025/RDS/EC_subclusterGarciaRivas")

EC_subsetWinkler <- readRDS(file="D:/scRNAseq/Winkler et al 2024 deposited data_mouse_uterus/integrated with Garcia Rivas 2025/RDS/EC_subclusterWinkler")
EC_subsetGarciaRivas <- readRDS(file = "D:/scRNAseq/Winkler et al 2024 deposited data_mouse_uterus/integrated with Garcia Rivas 2025/RDS/EC_subclusterGarciaRivas")

EC_subsetmerged <- merge(x=EC_subsetWinkler, y=EC_subsetGarciaRivas)
VlnPlot(EC_subsetmerged, features = c('nFeature_RNA','nCount_RNA','percent.mt'))

EC_subsetmerged[['integrated']] <- NULL
EC_subsetmerged[['RNA']]$data <- NULL
EC_subsetmerged[['RNA']]$scale.data.1 <- NULL
EC_subsetmerged[['RNA']]$scale.data.2 <- NULL

EC_subsetmerged <- NormalizeData(EC_subsetmerged, normalization.method = 'LogNormalize', scale.factor = 10000)
EC_subsetmerged <- FindVariableFeatures(EC_subsetmerged, selection.method = 'vst', nfeatures = 2000)
top10 <- head(VariableFeatures(EC_subsetmerged), 10)
LabelPoints(plot = VariableFeaturePlot(EC_subsetmerged), points = top10, repel = T)

all.genes <- rownames(EC_subsetmerged)
EC_subsetmerged <- ScaleData(EC_subsetmerged, features = all.genes)

EC_subsetmerged <- RunPCA(EC_subsetmerged, features = VariableFeatures(object = EC_subsetmerged))
ElbowPlot(EC_subsetmerged)

#EC_subsetmerged[['RNA']] <- split(EC_subsetmerged[['RNA']],f = EC_subsetmerged$orig.ident)
EC_subsetmerged <- IntegrateLayers(EC_subsetmerged, method = CCAIntegration, orig.reduction = 'pca', new.reduction = 'integration.cca')
EC_subsetmerged[['RNA']] <- JoinLayers(EC_subsetmerged[['RNA']])

#Making the UMAP Part 4 Electric Boogaloo
EC_subsetmerged <- FindNeighbors(EC_subsetmerged, reduction = 'integration.cca', dims = 1:11)
EC_subsetmerged <- FindClusters(EC_subsetmerged, resolution = 0.5, cluster.name = 'cca.clusters')
EC_subsetmerged <- RunUMAP(EC_subsetmerged, reduction = 'integration.cca', dims = 1:11, reduction.name = 'umap.cca')

DimPlot(EC_subsetmerged, reduction = 'umap.cca', label = T)
DimPlot(EC_subsetmerged, reduction = 'umap.cca', group.by = 'orig.ident') + xlab('umap 1') + ylab ('umap 2')
DimPlot(EC_subsetmerged, reduction = 'umap.cca', group.by = 'age') + xlab('umap 1') + ylab ('umap 2')
DimPlot(EC_subsetmerged, reduction = 'umap.cca', group.by = 'uterinestatus') + xlab('umap 1') + ylab ('umap 2')

#add metadata columns
earlypreg <- 'Early Gestation'
midpreg <- 'Mid Gestation'
notpreg <- 'Non-Pregnant'
EC_subsetmerged$gestation <- EC_subsetmerged$orig.ident
EC_subsetmerged$gestation[EC_subsetmerged$orig.ident == 'twelveMoDiestrus5'] <- notpreg
EC_subsetmerged$gestation[EC_subsetmerged$orig.ident == 'E65'] <- earlypreg
EC_subsetmerged$gestation[EC_subsetmerged$orig.ident == 'E105'] <- midpreg

#Identifying EC specific subclusters
q1 <- FeaturePlot(EC_subsetmerged, features = c('Mki67','Pcna','Pgr','Lyve1','Prox1','Efnb2','Sox17','Ackr1','Nr2f2',
                                                'Ephb4','Sele','Selp','Icam1','Vcam1'),
                  reduction = 'umap.cca')
cluster_6_ECmarkers <- FindMarkers(EC_subsetmerged, ident.1 = '6', only.pos = T)
write.csv(cluster_6_ECmarkers, file ='D:/scRNAseq/Winkler et al 2024 deposited data_mouse_uterus/integrated with Garcia Rivas 2025/gene lists for clusterID/cluster_6_ECmarkers.csv')

new.ECcluster.IDs <- c('Proliferative','Venous','Arterial','Lymphatic','Activated',
                     'PGR+','Remodelling SpA')
names(new.ECcluster.IDs) <- levels(EC_subsetmerged)
EC_subsetmerged <- RenameIdents(EC_subsetmerged, new.ECcluster.IDs)
labelled_ECUMAP <- DimPlot(EC_subsetmerged, reduction = 'umap.cca', label = F, pt.size = 1.5, label.size = 5) + NoLegend() + xlab('umap 1') + ylab ('umap 2')
LabelClusters(labelled_ECUMAP, id = 'ident', fontface = 'bold', box = F, repel=T, size = 7)

####proportion EC over gestation####
EC_subsetmerged$clusterNames <- Idents(EC_subsetmerged)
table_ECsubcluster <- table(EC_subsetmerged$clusterNames, EC_subsetmerged$gestation)
table_ECsubcluster <- as.data.frame(table_ECsubcluster)

table_ECsubcluster <- table_ECsubcluster %>% 
  rename(ECsubtype = Var1, gestation = Var2)

write.csv(table_ECsubcluster, file = "J:/Wendy/Mouse AUP4423/Bioinformatics/NEW Winkler et al 2024 deposited data_mouse_uterus/integrated with Garcia Rivas 2025/outputs/MurineUterineEC_subtypeacrossgestation.csv")

#####Visualizing EC expression####
palette <- colorRampPalette(c('seagreen3','mistyrose','mediumorchid3'))

VlnPlot(EC_subsetmerged, features = c('Efnb2','Sox17','Ackr1','Nr2f2','Ephb4','Lyve1'))
RidgePlot(EC_subsetmerged, features = c('Efnb2','Sox17','Ackr1','Nr2f2','Ephb4','Lyve1'))
DotPlot(EC_subsetmerged, features = c('Mki67','Pcna','Pgr','Lyve1','Prox1','Efnb2','Sox17','Jag1','Gja4','Ackr1','Nr2f2',
                                      'Ephb4','Sele','Selp','Icam1','Vcam1'))+RotatedAxis()+scale_color_gradient2(
                                        low = 'springgreen4', high ='mediumorchid3', mid = 'mistyrose')


VlnPlot(EC_subsetmerged, features = c('Vegfa','Vegfc','Kdr','Flt4','Adamts3','Ccbe1'))
RidgePlot(EC_subsetmerged, features = c('Vegfa','Vegfc','Kdr','Flt4','Adamts3','Ccbe1'))
DotPlot(EC_subsetmerged, features = c('Vegfa','Vegfc','Kdr','Flt4','Adamts3','Ccbe1'))+RotatedAxis()+scale_color_gradient2(
        low = 'springgreen4', high ='mediumorchid3', mid = 'mistyrose')

VlnPlot(EC_subsetmerged, features = c('Angpt2','Angpt1','Tek','Tie1'))
RidgePlot(EC_subsetmerged, features = c('Angpt2','Angpt1','Tek','Tie1'))
DotPlot(EC_subsetmerged, features = c('Angpt2','Angpt1','Tek','Tie1'))+RotatedAxis()+scale_color_gradient2(
  low = 'springgreen4', high ='mediumorchid3', mid = 'mistyrose')


DotPlot(EC_subsetmerged, features = c('Pgr','Hand2','Twist2','Col1a1','Pdgfra','Acta2','Slit3','Robo1','Robo4'))+RotatedAxis()+scale_color_gradient2(
  low = 'springgreen4', high ='mediumorchid3', mid = 'mistyrose')

VlnPlot(EC_subsetmerged, features = c('Dll4','Notch4','Notch1'))
FeaturePlot(EC_subsetmerged, features = c('Slit3','Robo1','Robo4'), reduction = 'umap.cca')


####group by gestation group
#subset OUT the lymphatics
EC_subsetGestation <- subset(x=EC_subsetmerged, idents= c('Proliferative','Venous','Arterial',
                                                          'Activated','PGR+','Remodelling SpA'))

gestationlayers <- c('Non-Pregnant','Early Gestation','Mid Gestation')

Idents(EC_subsetGestation) <- 'gestation'
Idents(EC_subsetGestation) <- factor(Idents(EC_subsetGestation),levels = gestationlayers)

DimPlot(EC_subsetGestation, reduction = 'umap.cca')
VlnPlot(EC_subsetGestation, features = c('Vegfa','Vegfc','Kdr','Flt4','Adamts3','Ccbe1'))
VlnPlot(EC_subsetGestation, features = c('Angpt2','Angpt1','Tek','Tie1'))

DotPlot(EC_subsetGestation, features = c('Vegfa','Vegfc','Kdr','Flt4','Adamts3','Ccbe1'))+RotatedAxis()+scale_color_gradient2(
  low = 'springgreen4', high ='mediumorchid3', mid = 'mistyrose')
DotPlot(EC_subsetGestation, features = c('Angpt2','Angpt1','Tek','Tie1'))+RotatedAxis()+scale_color_gradient2(
  low = 'springgreen4', high ='mediumorchid3', mid = 'mistyrose')


VlnPlot(EC_subsetGestation, features = c('Dll4','Notch4','Notch1'))

#looking at percentage of cells expressing 
percent <- Percent_Expressing(EC_subsetGestation, features = c('Dll4','Notch4','Notch1'))
percent

#To get average gene expression of a gene per cell cluster
averageexpression <- DotPlot(object = EC_subsetGestation, features = c('Kdr','Flt4','Adamts3'))
averageexpression$data
#####new angiocrine signalling plots - Oct 2026####
####clusterID genes
DotPlot(EC_subsetmerged, features = c('Pecam1','Cdh5','Erg','Cd34',
                                      'Efnb2','Sox17',
                                      'Ackr1','Nr2f2','Ephb4',
                                      'Lyve1','Prox1',
                                      'Sele','Selp','Vcam1','Icam1',
                                      'Mki67','Pcna',
                                      'Pgr','Hand2','Twist2','Col1a1','Pdgfra','Slit3','Robo1','Robo4'))+RotatedAxis()+scale_color_gradient2(
                                        low = 'springgreen4', high ='mediumorchid3', mid = 'mistyrose')

####angiocrine signalling across EC subtypes 
EC_subsetmerged$clusterNames <- Idents(EC_subsetmerged)

clusterslayers <- c('Arterial','Venous','Lymphatic','Activated','Proliferative','Remodelling SpA','PGR+') #for violin plots
clusterslayers <- c('PGR+','Remodelling SpA','Proliferative','Activated','Lymphatic','Venous','Arterial') #for dot plots
Idents(EC_subsetmerged) <- EC_subsetmerged$clusterNames
Idents(EC_subsetmerged) <- factor(Idents(EC_subsetmerged),levels = clusterslayers)

DotPlot(EC_subsetmerged, features = c('Vegfa','Vegfc','Vegfd','Fgf2','Hgf','Hbegf',
                                      'Pdgfa','Pdgfb','Pdgfc','Pdgfd','Edn1','Tgfb1','Tgfb2',
                                      'Angpt2','Cxcl2','Cxcl8','Cxcl10','Cxcl12','Ccl2','Ccl5',
                                      'Il1a','Il1b','Il5','Il6','Il15'))+RotatedAxis()+scale_color_gradient2(
                                        low = 'springgreen4', high ='mediumorchid3', mid = 'mistyrose') #angiocrines and chemokines

DotPlot(EC_subsetmerged, features = c('Flt1','Kdr','Flt4','Nrp1','Nrp2','Ptprb','Adamts3','Ccbe1',
                                      'Tie1','Tek','Itga1','Itga2','Itga5','Itgav','Itgb1','Itgb3','Itgb5'))+RotatedAxis()+scale_color_gradient2(
                                        low = 'springgreen4', high ='mediumorchid3', mid = 'mistyrose') #VEGF and ANGPT receptors 
VlnPlot(EC_subsetmerged, features = c('Slit3','Robo1','Robo4'), pt.size = 0, ncol = 4)
VlnPlot(EC_subsetmerged, features = c('Angpt2','Tie1','Tek'), pt.size = 0, ncol = 4)
VlnPlot(EC_subsetmerged, features = c('Vegfa','Vegfc','Kdr','Flt4'), pt.size = 0, ncol = 4)
####angiocrine signalling across gestation
gestationlayers <- c('Non-Pregnant','Early Gestation','Mid Gestation') #for violin plots
gestationlayers <- c('Mid Gestation','Early Gestation','Non-Pregnant') #for dot plots
Idents(EC_subsetGestation) <- EC_subsetGestation$gestation
Idents(EC_subsetGestation) <- factor(Idents(EC_subsetGestation),levels = gestationlayers)

DotPlot(EC_subsetGestation, features = c('Vegfa','Vegfc','Vegfd','Fgf2','Hgf','Hbegf',
                                      'Pdgfa','Pdgfb','Pdgfc','Pdgfd','Edn1','Tgfb1','Tgfb2',
                                      'Angpt2','Cxcl2','Cxcl8','Cxcl10','Cxcl12','Ccl2','Ccl5',
                                      'Il1a','Il1b','Il5','Il6','Il15'))+RotatedAxis()+scale_color_gradient2(
                                        low = 'springgreen4', high ='mediumorchid3', mid = 'mistyrose') #angiocrines and chemokines

DotPlot(EC_subsetGestation, features = c('Flt1','Kdr','Flt4','Nrp1','Nrp2','Ptprb','Adamts3','Ccbe1',
                                      'Tie1','Tek','Itga1','Itga2','Itga5','Itgav','Itgb1','Itgb3','Itgb5'))+RotatedAxis()+scale_color_gradient2(
                                        low = 'springgreen4', high ='mediumorchid3', mid = 'mistyrose') #VEGF and ANGPT receptors 

VlnPlot(EC_subsetGestation, features = c('Slit3','Robo1','Robo4'), pt.size = 0, ncol = 4)
VlnPlot(EC_subsetGestation, features = c('Angpt2','Tie1','Tek'), pt.size = 0, ncol = 4)
VlnPlot(EC_subsetGestation, features = c('Vegfa','Vegfc','Kdr','Flt4'), pt.size = 0, ncol = 4)