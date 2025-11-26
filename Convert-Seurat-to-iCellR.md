#### How to convert from a Seurat 5 object

- Get the raw data

```r
library(iCellR)
library(Seurat)

objectName <- readRDS("../my.seurat.rds")

my.data <- as.data.frame(as.matrix(objectName@assays$RNA@layers$counts))
rownames(my.data) <- rownames(objectName@assays$RNA@features@.Data)
colnames(my.data) <- rownames(objectName@assays$RNA@cells@.Data)

head(my.data)[1:3]
```

- Get PCA, UMAP and clusters

```r
myPCA <- as.data.frame(objectName@reductions$pca@cell.embeddings)
head(myPCA)

myUMAP <- as.data.frame(objectName@reductions$umap@cell.embeddings)
colnames(myUMAP) <- c("V1","V2")
head(myUMAP)

MyClust <- as.data.frame(objectName@active.ident)
colnames(MyClust) <- "clusters"
head(MyClust)
```

To add condition names, modify the row names in the raw data and the column names in the PCA, UMAP, and cluster data before creating the iCellR object. Conditions in iCellR are defined or displayed in the column names of the data and are separated by an underscore `(_)` sign. 

```r 
###### Optional but good to do
# get the cell IDs
MyUMIs <- colnames(my.data)

# clean the UMIs if they have "_". Replace "_" with "." 

MyUMIs <- gsub("-",".",MyUMIs)
MyUMIs <- gsub("_",".",MyUMIs)

# if you want to get the condition names and add them to the rownames, find them in the meta data 
# meta.data <- (objectName@meta.data)

# replace UMIs with corrected names and added conditions if needed
rownames(myPCA) <- MyUMIs
rownames(myUMAP) <- MyUMIs
rownames(MyClust) <- MyUMIs
colnames(my.data) <- MyUMIs
```


- Make iCellR object 
```r
my.obj <- make.obj(my.data)

# make the raw data to also be the main data
my.obj@main.data <- my.obj@raw.data

# normalize the main data using iCellR normalization
# my.obj <- norm.data(my.obj, norm.method = "ranked.glsf", top.rank = 500) 

my.obj@pca.data <- myPCA
my.obj@umap.data <- myUMAP
my.obj@best.clust <- MyClust

# Alternatively you re-run PCA and UMAP if needed. 

my.obj
```
Now you can use iCellR for the rest of the analysis. 
