 Convert from Seurat 5:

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
- Make iCellR object 
```r
my.obj <- make.obj(my.data)

my.obj@main.data <- my.obj@raw.data
my.obj

my.obj@umap.data <- myUMAP
my.obj@best.clust <- MyClust
my.obj@pca.data <- myPCA
```

To add condition names, modify the row names in the raw data and the column names in the PCA, UMAP, and cluster data before creating the iCellR object.



