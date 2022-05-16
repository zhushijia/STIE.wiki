# STIE: Single cell level deconvolution, convolution and clustering by aligning spatial transcriptome to the nuclear morphology

## Contents
1. [STIE dependent packages](https://github.com/zhushijia/STAR2bSMRT/wiki#1-load-star2bsmrt-dependent-tools-and-r-packages)
1. [STIE input data](https://github.com/zhushijia/STAR2bSMRT/wiki#2-star2bsmrt-isoseq-long-read-input)
1. [STIE parameter setting](https://github.com/zhushijia/STAR2bSMRT/wiki#3-star2bsmrt-parameter-setting)
1. [STIE running example](https://github.com/zhushijia/STAR2bSMRT/wiki#4-running-example)

## Description
The 10X Visium spot-based spatial transcriptome profiling, due to its higher throughput, less custom protocol, and steadily increasing spot resolution, has been the most predominant commercially available technique. However, by using both real and simulated spatial transcriptomic data, we found that regardless of resolution (up to 5 μm in spot diameter), a large proportion of spots still partially cover multiple cells simultaneously, suggesting the intrinsic non-single-cell level of the spot-based spatial transcriptomics. To this end, we present STIE, an EM algorithm that aligns the spatial transcriptome data to the matched histology image-based nucleus segmentation, mutually draws information from spatial transcriptome and nuclear morphology to optimize their models jointly, and recovers missing cells from up to ~70% gap area between spots via neighborhood information and morphological similarity, thereby enabling the real single-cell level and whole-slide scale deconvolution, convolution and clustering for both low- and high-resolution spots. As opposed to the spot/subspot level clustering, whose signature is a mixture of cell types and can even miss cell types, the signature by STIE clustering largely matches the single cell type derived from single-cell RNAseq data. Further, the resolved single cells with spatial information retained, enabled us to address the critical relevant questions, including bona fide spot-capturing area, additional contribution of cellular morphology to cell typing, spatial cell type colocalization, and spatial cell-cell interaction. 


## 1. Load STIE dependent tools and R packages
STAR2bSMRT depends on STARlong, STARshort, samtools, bedtools, and kallisto (optional). 
```{r}
STARlong_PATH="/STARlong/STAR/source/"
STARshort_PATH="/STARshort/STAR/source/"
samtools_PATH="/samtools/bin/"
bedtools_PATH="/BEDTools/bin/"
kallisto_PATH="/kallisto/bin/"
export PATH=$PATH:$STARlong_PATH:$STARshort_PATH:$samtools_PATH:$bedtools_PATH:$kallisto_PATH
```

Open R console, and import the STAR2bSMRT dependent R packages. 
```{r}
library( Biostrings )
library( foreach )
library( doMC )
library( STAR2bSMRT )
```
> [Back to above](https://github.com/zhushijia/STAR2bSMRT/wiki#contents)

## 2. STIE parameters

STIE has two hyperparameters, 𝝺 and 𝝲, representing the shrinkage penalty for nuclear morphology, and the area surrounding the center of the spot, respectively. 
1. `𝝺` penalizes the difference between gene expression- and nuclear morphology-predicted cell type proportion, and accordingly, STIE chooses  to tweak the weights of contribution between gene expression and cellular morphology to the final model fitting. 
1. `𝝲` by modulating 𝝲, STIE aims to find the group of cells, which are covered by the spot and can best fit the gene expression of the spot.

STIE takes the followings as input:  
* `nuclear morphology` the nuclear morphological features of nuclei
* `nuclear coordinates` the spatial coordinates of nuclei
* `spot-level gene expression` the gene expression on spots
* `cell-type transcriptomic signature` the cell-type signature derived from scRNA-seq data

> [Back to above](https://github.com/zhushijia/STAR2bSMRT/wiki#contents)


## 4. Running example
The testing datasets could be downloaded from the GEO [GSE137127](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE137127) (NRXN1-alpha target short read Illumina RNAseq), and SRA [PRJNA563972](https://www.ncbi.nlm.nih.gov/sra/PRJNA563972) (NRXN1-alpha targeted long read Isoseq).

Followed is one running example:

```{r}
########################################################################
######## set required information for STAR2bSMRT
########################################################################
genomeDir="/hg19/genomeDir"             # STAR mapper genome index
genomeFasta = "/hg19/hg19.fa"           # genome reference fasta file  
chrom = "chr2"                          # NRXN1-alpha located chromosome
s = 50147488                            # 
e = 51259537                            # NRXN1-alpha rough genomic ranges (s, e), to cover reads falling in
thresSR=c(1:100)                        # searching range of short read support 
thresDis=c(0:30)                        # searching range of distance of short-read and long-read junctions
adjustNCjunc=TRUE                       # to minimize the number of non-canonical junction sites
fixedMatchedLS=FALSE                    # repeatedly update 
useSJout=FALSE                          # 
fuzzyMatch=100                          # allow fuzzy matching
outputDir="/NRXN1_alpha/Cont1_2607"     # the output saving directory 
system( paste("mkdir -p", outputDir) )

########################################################################
# The long read and short read input
########################################################################
# the polished high-quality isoforms used as input
LRphqv="/Isoseq/2607/polished_high_qv_consensus_isoforms.fasta"

# the paired-end short reads as input 
SR1="/Illumina/2607/2607.R1.fastq.gz"
SR2="/Illumina/2607/2607.R2.fastq.gz"

########################################################################
# run STAR2bSMRT_NRXN, specially designed for 
# NRXN1-alpha splicing isoform detection
########################################################################
STAR2bSMRT_NRXN( genomeDir=genomeDir, genomeFasta=genomeFasta, LRphqv=LRphqv, LRflnc=NULL, LRnfl=NULL,
                 SR1=SR1, SR2=SR2, useSJout=useSJout,  adjustNCjunc=adjustNCjunc, 
                 thresSR=thresSR, thresDis=thresDis, outputDir=outputDir, 
                 fixedMatchedLS=fixedMatchedLS, fuzzyMatch=fuzzyMatch, 
                 chrom=chrom , s=s , e=e , cores=10 )
    
```
> [Back to above](https://github.com/zhushijia/STAR2bSMRT/wiki#contents)
