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



\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_

\#setup work environment

if (!requireNamespace("here", quietly = TRUE)) {

&#x20; BiocManager::install("here")

}

library(here)

\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_



`here` is an alternative to using `setwd()` (set working directory) dependent on the way files are organized. Creates paths relative to the top level directory (careful on where you put your script!)



The `if (!requireNamespace(”X”, quietly = True)) { BiocManager : : install (”X”)` function is used to speed the script by checking if the package X is already installed to avoid installing it again



\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_

\#install packages

if (!requireNamespace("BiocManager", quietly = TRUE))

&#x20; install.packages("BiocManager")

if (!requireNamespace("dada2", quietly = TRUE)) {

&#x20; BiocManager::install("dada2")

}

\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_



DADA2 is a package comprise in BiocManager used to infer exact amplicon sequence variants (ASVs) from high-throughput amplicon sequencing data (replace OTU). Input is demultiplexed fastq files, outputs is sequence variants and their sample wise abundances after removing substitution and chimera errors. Taxonomic classification is available with implementation of RDP naive Bayesian classifier and species-level assignment to 16S rRNA gene fragments by exact matching.



https://bioconductor.org/packages/3.24/bioc/vignettes/dada2/inst/doc/dada2-intro.html



\*\*Cite to use:\*\* “Callahan BJ, McMurdie PJ, Rosen MJ, Han AW, Johnson AJA, Holmes SP (2016). “DADA2: High-resolution sample inference from Illumina amplicon data.” \*Nature Methods\*, \*\*13\*\*, 581-583. doi:10.1038/nmeth.3869.”



\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_

\#load required libraries

rm(list=ls()) 

library(dada2)

library(ShortRead)

library(Biostrings)

library(tidyverse)

\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_



ShortRead is a bioconductor package including functions for filtering and trimming reads and for generating quality assessment reports. Data are represented as DNAStringSet-derived objects



https://bioconductor.org/packages/3.24/bioc/vignettes/ShortRead/inst/doc/Overview.html



Biostrings is a bioconductor package used for for fast manipulation of large biological sequences or sets of sequences.



https://bioconductor.org/packages/3.24/bioc/html/Biostrings.html



The tidyverse library includes packages such as ggplot2, dplyr, tidyr, readr, purrr, tibble, stringr, forcats and lubridate.



https://tidyverse.org/packages/



| ggplot2 | create graphics |

| --- | --- |

| dplyr | data manipulation |

| tidyr | tidy data |

| readr | read rectangular data (csv, tsv, fwf) |

| purrr | set of tools for working with fucntions and vectors  |

| tibble | re-imagining data frame  |

| stringr | set of functions to easily work with strings  |

| forcats | tools to solve common pb with factors  |

| lubridate | set of functions for working with date-times |



\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_

\#define paths, core variables and create directories

my\_root <- "."

my\_plots <- here::here("results", "plots", "filtering\_and\_trimming")

common\_files <- here::here("data")



dir.create(my\_plots, showWarnings = F, recursive = T)

\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_



Assign working directory “.” to my\_root variable 



Use here package to create a file path (…/results/plots/filtering\_and\_trimming) starting from the project root folder and another file path pointing to a “data” folder 



Create a directory “my\_plot” at the end of the my-plot path created before with here.



`showWarnings = F`: Prevents R from displaying a warning message if the folders already exist.



`recursive = T`: Automatically creates any missing parent folders along the path (results and plots) before creating Filtering\_and\_trimming.



\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_

\# define primer sequences

fwd.primer <- "CCTACGGGNGGCWGCAG"

rev.primer <- "GACTACHVGGGTATCTAATCC"

fwd.primer.rev <- as.character(reverseComplement(DNAStringSet(fwd.primer)))

rev.primer.rev <- as.character(reverseComplement(DNAStringSet(rev.primer)))

\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_



Assign forward and reverse primer sequence to variable of the same name.



Assign reverse complement forward and reverse primer sequence to variable of the same name.



`DNAStringSet()` converts plain text DNA sequence (stored in both fwd and rev primer variables) into a biological sequence object R recognizes as DNA.



`reverseComplement()` flips the DNA sequence backward and swaps each base for its complement.



`as.character()` converts the DNA object back into a text string (so can directly use it for primer trimming)



| FASTQ read | Biological forward primer | Biological reverse primer |

| --- | --- | --- |

| R1 | `fwd.primer` | `rev.primer.rev` (reverse complement) |

| R2 | `fwd.primer.rev` (reverse complement) | `rev.primer` |

