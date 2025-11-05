- Download and unzip a publicly available sample [PBMC](https://en.wikipedia.org/wiki/Peripheral_blood_mononuclear_cell) scRNA-Seq data.

```r
# Set your working directory to the location where the file will be downloaded
setwd("/your/download/directory")

# Save the URL of the PBMC 3k dataset as an object
sample.file.url = "https://cf.10xgenomics.com/samples/cell/pbmc3k/pbmc3k_filtered_gene_bc_matrices.tar.gz"

# Download the file from the URL and save it in the working directory
download.file(url = sample.file.url, 
     destfile = "pbmc3k_filtered_gene_bc_matrices.tar.gz", 
     method = "auto")  

# Unzip the downloaded tar.gz file 
untar("pbmc3k_filtered_gene_bc_matrices.tar.gz")

# Check the contents of the unzipped folder to ensure successful extraction
list.files()
```
