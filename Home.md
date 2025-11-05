How to install iCellR
        
```r
# Install the iCellR package

# Option 1: Install from CRAN (recommended for stable releases)
install.packages("iCellR")

# Option 2: Install the latest development version from GitHub
# Uncomment the lines below to use these steps:
# library(devtools)
# install_github("rezakj/iCellR")

# Option 3: Alternatively, clone the repository and install manually:
# Run this command in your terminal to clone the GitHub repository:
# git clone https://github.com/rezakj/iCellR.git

# Then, install the package manually from the cloned directory:
# install.packages('iCellR/', repos = NULL, type = "source")
```

### Download a sample data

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
***