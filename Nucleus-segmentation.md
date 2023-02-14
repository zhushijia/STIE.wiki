# STIE: Single-cell level deconvolution, convolution and clustering in spatial transcriptomics by aligning spatial transcriptome to the nuclear morphology

## Contents
1. [Nucleus segmentation based on H&E image](https://github.com/zhushijia/STIE/wiki#3-nucleus-segmentation-based-on-he-image)
* 1. [Installation of “Multi-Organ Nucleus Segmentation model”](https://github.com/zhushijia/STIE/wiki#31-installation-of-multi-organ-nucleus-segmentation-model)


<img width="690" alt="Screen Shot 2023-02-14 at 2 04 58 PM" src="https://user-images.githubusercontent.com/5418417/218849516-a596e475-84fd-449d-814e-d619736436d9.png">

https://imagej.net/software/fiji/

Currently, we only tested it in Linux, so, let us go through the corresponding installments in Linux.
 
```{r}
# download the zip file, unzip, and go to the ImageJ directory
wget --no-check-certificate https://downloads.imagej.net/fiji/latest/fiji-linux64.zip
unzip fiji-linux64.zip

# run ImageJ
.ImageJ/ImageJ
```

<img width="840" alt="Screen Shot 2023-02-14 at 2 06 43 PM" src="https://user-images.githubusercontent.com/5418417/218850079-c80bdd1e-dc41-4f67-901f-4b2e77a33652.png">


* 1. [Nucleus segmentation in STIE](https://github.com/zhushijia/STIE/wiki#32-nucleus-segmentation-in-stie)



```{r}
# download the zip file, unzip, and go to the ImageJ directory
wget --no-check-certificate https://github.com/deepimagej/deepimagej-plugin/releases/download/2.1.15/DeepImageJ_-2.1.15.jar
wget --no-check-certificate https://github.com/deepimagej/deepimagej-plugin/releases/download/2.1.15/dependencies_2115.zip
unzip dependencies_2115.zip

mv DeepImageJ_-2.1.15.jar Fiji.app/plugins/.
mv dependencies_2115/dependencies_2.1.15/* Fiji.app/jars/.

# run ImageJ
./ImageJ

```












## 3. Nucleus segmentation based on H&E image
STIE takes as input (but is not limited to) the nucleus segmentation implemented in the DeepImageJ, called “Multi-Organ Nucleus Segmentation model.” It is proposed by “Multi-Organ Nucleus Segmentation Challenge”, to train the generalized nucleus segmentation model in H&E stained tissue images. Following up, the nucleus location along with the nucleus morphological features were extracted for every single nucleus. 

### 3.1 Installation of “Multi-Organ Nucleus Segmentation model.”
Please follow the following steps to install
1. download and install [imageJ](https://imagej.nih.gov/ij/download.html)
1. install imageJ plugin [deepImageJ](https://deepimagej.github.io/deepimagej/download.html)
1. install imageJ plugin [starDist](https://imagej.net/plugins/stardist), if not yet
1. install ["Multi-Organ Nucleus Segmentation model"](https://bioimage.io/#/?type=all&tags=multi-organ) in deepImageJ

### 3.2 Nucleus segmentation in STIE

To reduce memory consumption, we run the `split_image()` function to split the large H&E images into small images of 3000x3000 pixels. To avoid that cells are split on the image boundary, each split image has four 100-pixel margins overlapping with its adjacent ones. The overlapped cells are checked from the four 100-pixel margins based on their location distance and cell diameter. The larger cell among overlapped cells was kept for the following analysis. 
Following up, the deepImageJ “Multi-Organ Nucleus Segmentation model” is run for each split image. The cell location and morphology features were extracted for every single cell using ImageJ ROI Manager. The imageJ macro was incorporated into `run_imageJ_plugin()` function to perform the nucleus segmentation. 
The installation location of `ImageJ/Fiji.app/ImageJ-linux64` in above steps will be used in the `run_imageJ_plugin()` function to run the imageJ macro. Moreover, the user should specify a folder `feature_dir` to save the intermediate results. 

```{r}
library(magick)
library(EBImage)

## split image & run imageJ plugin
split_image(image=image_path, split_dir=feature_dir, 
            w=3000, h=3000, margin=100, x_scale=1 )

## if spot_coordinates specified, then only split image covered by the spots
# split_image(image=image_path, split_dir=feature_dir, 
#             spot_coordinates = spot_coordinates,
#             w=3000, h=3000, margin=100, x_scale=1 )

run_imageJ_plugin(
        imageJ = "/archive/SCCC/Hoshida_lab/s184554/Code/github/ImageJ/Fiji.app/ImageJ-linux64",
        plugin_macro = NULL,
        split_image_dir = feature_dir, 
        pattern="jpg$" )
```

After running the above codes, the segmentation results will be generated for each split image, including morphological values and masking images.

![split_image](https://user-images.githubusercontent.com/5418417/169028287-8543a548-a332-4850-be6f-f7deceb2bceb.jpg)

Next, we aggregate the results from the split images, and remove the redundancy from the overlapping margins. 

```{r}
cell_info <- merge_feature( feature_dir )
morphology_fts <- cell_info$cell_feature
cell_contour <- cell_info$cell_contour
morphology_fts$pixel_x <- morphology_fts$X
morphology_fts$pixel_y <- morphology_fts$Y

## merge_feature may take some time, so, it is recommended to save it,
## and load it once the users rerun the STIE later on
save(cell_info, file=paste0(feature_dir,"/cell_info.RData"))
```
> [Back to above](https://github.com/zhushijia/STIE/wiki#contents)
