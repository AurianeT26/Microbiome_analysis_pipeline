Used reads (.fastq.gz files) from 3 males patients ERR13464089, ERR13464090 and ERR13465687 EMBL-EBI ENA Browser to set up script

#setup work environment
if (!requireNamespace("here", quietly = TRUE)) {
  BiocManager::install("here")
}
library(here)

`here` is an alternative to using `setwd()` (set working directory) dependent on the way files are organized. Creates paths relative to the top level directory (careful on where you put your script!)

The `if (!requireNamespace(”X”, quietly = True)) { BiocManager : : install (”X”)` function is used to speed the script by checking if the package X is already installed to avoid installing it again
