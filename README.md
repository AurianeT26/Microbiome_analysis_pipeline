# Microbiome\_analysis\_pipeline



pipeline is still in construction



Personnal project developped using

* Rstudio
* the NCCR microbioms course 2026: “Advanced methods in microbial community analysis” https://zenodo.org/records/22047245
* Perplexity AI tool for researcher
* the posit community forum
* R for Data Science (2e edition)





## 16S\_filtering\_trimming



Used reads (.fastq.gz files) from 3 males patients ERR13464089, ERR13464090 and ERR13465687 https://www.ebi.ac.uk/ena/browser/view/PRJEB41059 to set up script



\#setup work environment

if (!requireNamespace("here", quietly = TRUE)) {

&#x20; BiocManager::install("here")

}

library(here)



`here` is an alternative to using `setwd()` (set working directory) dependent on the way files are organized. Creates paths relative to the top level directory (careful on where you put your script!)



The `if (!requireNamespace(”X”, quietly = True)) { BiocManager : : install (”X”)` function is used to speed the script by checking if the package X is already installed to avoid installing it again

