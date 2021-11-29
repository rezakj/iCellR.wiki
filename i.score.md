# How to use i.score to rank/score the cells:  

This data is from this publication (GEO number: GSE156246 and pubmed id: TBD (accepted in Cancer Discovery))

All the codes here are for reproducibility and a how to guide to run i.score function in iCellR. 

Download the samples from here: https://genome.med.nyu.edu/results/external/iCellR/i.score/ 

## Download a sample data

- Download and unzip a publicly available sample [PBMC](https://en.wikipedia.org/wiki/Peripheral_blood_mononuclear_cell) scRNA-Seq data.

```r
# set your working directory 
setwd("/your/download/directory")

# save the URL as an object
sample.file.url = "https://genome.med.nyu.edu/results/external/iCellR/i.score/BT474_DTP.Robj"

# download the file
download.file(url = sample.file.url, 
     destfile = "BT474_DTP.Robj", 
     method = "auto")  
```




