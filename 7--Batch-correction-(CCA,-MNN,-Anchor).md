# How to perform canonical correlation analysis (CCA) for sample alignment 

```r
# this function runs Seurat in the background but only works best if you have 2 samples. 
# If you have more than 2 samples it's best to run the commands explained in the next code block MNN.
# After CCA just replace the pca.data slot of iCellR with CCA results from Seurat. 

# We recommand running MNN alignment instead of CCA

library(iCellR)
library(Seurat)

# download sample 1
sample.file.url = "https://genome.med.nyu.edu/results/external/iCellR/data/sample1_for_CCA.tsv.gz"

download.file(url = sample.file.url, 
     destfile = "sample1_for_CCA.tsv.gz", 
     method = "auto")  


# download sample 2
sample.file.url = "https://genome.med.nyu.edu/results/external/iCellR/data/sample2_for_CCA.tsv.gz"

download.file(url = sample.file.url, 
     destfile = "sample2_for_CCA.tsv.gz", 
     method = "auto")  

# Read both samples 
S1 <- read.table("sample1_for_CCA.tsv.gz")
head(S1)[1:5]

S2 <- read.table("sample2_for_CCA.tsv.gz")
head(S2)[1:5]

# aggregate both samples  
my.data <- data.aggregation(samples = c("S1","S2"), condition.names = c("S1","S2"))

# make object
my.obj <- make.obj(my.data)

# QC
my.obj <- qc.stats(my.obj,
s.phase.genes = s.phase, 
g2m.phase.genes = g2m.phase)

# filter
my.obj <- cell.filter(my.obj)

## CCA 

require(devtools)
install_version("Seurat", version = "2.3.4", repos = "http://cran.us.r-project.org")
library(Seurat)

# this function runs Seurat in the background but only works best if you have 2 samples. 
# If you have more than 2 samples it's best to run the commands explained in the next code block MNN.
# After CCA just replace the pca.data slot of iCellR with CCA results from Seurat. 

my.obj <- run.cca(my.obj,
	top.vari.genes = 1000,
	cc.number = 30,
	dims.align = 1:20,
	normalize.data = TRUE,
	scale.data = TRUE,
	normalization.method = "LogNormalize",
	scale.factor = 10000,
	display.progress = TRUE)

################ Normalize, gene stats and gene model for PCA
my.obj <- norm.data(my.obj, norm.method = "ranked.glsf", top.rank = 500) 
my.obj <- gene.stats(my.obj, which.data = "main.data")
my.obj <- make.gene.model(my.obj)

###### See data without CCA
my.obj <- run.pca(my.obj, method = "gene.model", gene.list = my.obj@gene.model,data.type = "main",batch.norm = F)

my.obj <- run.umap(my.obj, dims = 1:10, method = "umap-learn") 

UMAP_NoCCA <- cluster.plot(my.obj,plot.type = "umap",cell.color = "black",col.by = "conditions",cell.transparency = 0.5,interactive = F)

PCA <- cluster.plot(my.obj,plot.type = "pca",cell.color = "black",col.by = "conditions",cell.transparency = 0.5,interactive = F)

##### See data with CCA
# replace PCA with CCA
attributes(my.obj)$pca.data <- my.obj@cca.data

my.obj <- run.umap(my.obj, dims = 1:10, method = "umap-learn") 

UMAP_CCA <- cluster.plot(my.obj,plot.type = "umap",cell.color = "black",col.by = "conditions",cell.transparency = 0.5,interactive = F)

Aligned_CCA <- cluster.plot(my.obj,plot.type = "pca",cell.color = "black",col.by = "conditions",cell.transparency = 0.5,interactive = F)

# plot
library(gridExtra)
png('Compare.png', width = 8, height = 8, units = 'in', res = 300)
grid.arrange(UMAP_NoCCA,PCA,UMAP_CCA,Aligned_CCA)
dev.off()

```
Before and After CCA

<p align="center">
  <img src="https://github.com/rezakj/scSeqR/blob/master/doc/Compare.png" />
</p>


# How to perform mutual nearest neighbor (MNN) sample alignment 

```r
library(iCellR)

# download sample 1
sample.file.url = "https://genome.med.nyu.edu/results/external/iCellR/data/sample1_for_CCA.tsv.gz"

download.file(url = sample.file.url, 
     destfile = "sample1_for_CCA.tsv.gz", 
     method = "auto")  


# download sample 2
sample.file.url = "https://genome.med.nyu.edu/results/external/iCellR/data/sample2_for_CCA.tsv.gz"

download.file(url = sample.file.url, 
     destfile = "sample2_for_CCA.tsv.gz", 
     method = "auto")  

# Read both samples 
S1 <- read.table("sample1_for_CCA.tsv.gz")
head(S1)[1:5]

S2 <- read.table("sample2_for_CCA.tsv.gz")
head(S2)[1:5]

# aggregate both samples  
my.data <- data.aggregation(samples = c("S1","S2"), condition.names = c("S1","S2"))

# make object
my.obj <- make.obj(my.data)

# QC
my.obj <- qc.stats(my.obj,
s.phase.genes = s.phase, 
g2m.phase.genes = g2m.phase)

# filter
my.obj <- cell.filter(my.obj)
my.obj <- gene.stats(my.obj, which.data = "main.data")

my.obj <- make.gene.model(my.obj, my.out.put = "data",
	dispersion.limit = 1.5,
	base.mean.rank = 500,
	no.mito.model = T,
	mark.mito = T,
	interactive = F,
	no.cell.cycle = T,
	out.name = "gene.model")
	
###### Run MNN 
# This would automatically run all the samples in your experiment 

library(scran)
my.obj <- run.mnn(my.obj,
    top.rank = 500,
    k=20,
    d=50)

# detach the scran pacakge after MNN as it masks some of the functions 
detach("package:scran", unload=TRUE)

# or 
#my.obj <- run.mnn(my.obj,
#    method = "gene.model",
#    gene.list = my.obj@gene.model,
#    k=20,
#    d=50)

# By running MNN alignment you replace the PCA data slot and there is no need to run PCA. 
# If you run PCA, MNN results will be replaced. (Do only if you want to see the results before and after MNN)

# detach scran
detach("package:scran", unload=TRUE)

# normaliza the main data for iCellR analyses
my.obj <- norm.data(my.obj, norm.method = "ranked.glsf", top.rank = 500)

## run tSNE 
my.obj <- run.pc.tsne(my.obj, dims = 1:10)
my.obj <- run.umap(my.obj, dims = 1:10, method = "umap-learn")

cluster.plot(my.obj,plot.type = "tsne",col.by = "conditions",interactive = F)

cluster.plot(my.obj,plot.type = "umap",col.by = "conditions",interactive = F)
```

Before and After MNN analysis

<p align="center">
  <img src="https://github.com/rezakj/scSeqR/blob/master/doc/MNN.png" />
</p>


# How to perform Seurat's anchor (integration) sample alignment 

```r
library(iCellR)

# download sample 1
sample.file.url = "https://genome.med.nyu.edu/results/external/iCellR/data/sample1_for_CCA.tsv.gz"

download.file(url = sample.file.url, 
     destfile = "sample1_for_CCA.tsv.gz", 
     method = "auto")  


# download sample 2
sample.file.url = "https://genome.med.nyu.edu/results/external/iCellR/data/sample2_for_CCA.tsv.gz"

download.file(url = sample.file.url, 
     destfile = "sample2_for_CCA.tsv.gz", 
     method = "auto")  

# Read both samples 
S1 <- read.table("sample1_for_CCA.tsv.gz")
head(S1)[1:5]

S2 <- read.table("sample2_for_CCA.tsv.gz")
head(S2)[1:5]

# aggregate both samples  
my.data <- data.aggregation(samples = c("S1","S2"), condition.names = c("S1","S2"))

# make object
my.obj <- make.obj(my.data)

# QC
my.obj <- qc.stats(my.obj,
s.phase.genes = s.phase, 
g2m.phase.genes = g2m.phase)

# filter
my.obj <- cell.filter(my.obj)
my.obj <- gene.stats(my.obj, which.data = "main.data")

my.obj <- make.gene.model(my.obj, my.out.put = "data",
	dispersion.limit = 1.5,
	base.mean.rank = 500,
	no.mito.model = T,
	mark.mito = T,
	interactive = F,
	no.cell.cycle = T,
	out.name = "gene.model")
	
###### Run Anchor 
# This would automatically run all the samples in your experiment 

library(Seurat)
my.obj <- run.anchor(my.obj,
    top.rank = 500,
    normalization.method = "LogNormalize",
    scale.factor = 10000,
    selection.method = "vst",
    nfeatures = 2000,
    dims = 1:20)

# By running Anchor alignment you replace the PCA data slot and there is no need to run PCA. 
# If you run PCA, Anchor results will be replaced. (Do only if you want to see the results before and after MNN)

# normaliza the main data for iCellR analyses
my.obj <- norm.data(my.obj, norm.method = "ranked.glsf", top.rank = 500)

## run tSNE 
my.obj <- run.pc.tsne(my.obj, dims = 1:10)
my.obj <- run.umap(my.obj, dims = 1:10, method = "umap-learn")

cluster.plot(my.obj,plot.type = "tsne",col.by = "conditions",interactive = F)

cluster.plot(my.obj,plot.type = "umap",col.by = "conditions",interactive = F)
```

Before and After Anchor analysis

<p align="center">
  <img src="https://github.com/rezakj/scSeqR/blob/master/doc/Anchor.png" />
</p>
