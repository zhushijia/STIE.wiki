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


## 3. Single cell deconvolution
We take the mouse brain hippocampus as example. The data is downloaded from the [10X public data](https://github.com/zhushijia/STAR2bSMRT/wiki#contents). 

Followed is one running example:

```{r}
#### calculate spot radius: fct = spot_radius / spot_center_distance
fct <- (55/2)/100 
spot_radius <- calculate_spot_radius(spot_coordinates, fct)

#### here, we use two morphological features
features = c("Area", "Round")

#### get cells within each spot based on cellular coordinates and spot coordinates
cells_on_spot <- get_cells_on_spot( cell_coordinates=morphology_fts, spot_coordinates, 2.3*spot_radius)

```

Run STIE and plot the result

```{r}
#### run STIE
result <- STIE(ST_expr, Signature, 
               cells_on_spot, features, 
               lambda=0, steps=30, 
               known_signature=TRUE, known_cell_types=FALSE)

cell_types = result$cell_types
contour2 = cell_contour[ match(names(cell_types), names(cell_contour)) ]
colors = c("magenta", "blue", "green", "black", "orange", "cyan")
plot_sub_image(im=im, w=5400, h=4100, xoff=8200, yoff=11200, 
               x_scale=0.2, spot_coordinates=spot_coordinates, 
               contour=contour2, cell_types=cell_types, color_use=colors, plot_spot=F, plot_cell=T, 
               axis_tick=0, axis_col='grey'  )


```
> [Back to above](https://github.com/zhushijia/STAR2bSMRT/wiki#contents)











#### run STIE
result <- STIE(ST_expr, Signature, 
               cells_on_spot, features, 
               lambda=0, steps=30, 
               known_signature=TRUE, known_cell_types=FALSE)

```
> [Back to above](https://github.com/zhushijia/STAR2bSMRT/wiki#contents)

## 3. Single cell clustering
We take the mouse brain hippocampus as example. The data is downloaded from the [10X public data](https://github.com/zhushijia/STAR2bSMRT/wiki#contents). 

Followed is one running example:

```{r}
#### get cells within each spot based on cellular coordinates and spot coordinates
cells_on_spot <- get_cells_on_spot( cell_coordinates=morphology_fts, spot_coordinates, 2.3*spot_radius)

#### run STIE
result <- STIE(ST_expr, Signature, 
               cells_on_spot, features, 
               lambda=0, steps=30, 
               known_signature=FALSE, known_cell_types=FALSE)

```
> [Back to above](https://github.com/zhushijia/STAR2bSMRT/wiki#contents)




