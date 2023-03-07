
## Nucleus segmentation from the H&E image
STIE takes as input (but is not limited to) the nucleus segmentation implemented in the DeepImageJ, called “Multi-Organ Nucleus Segmentation model.” It is proposed by “Multi-Organ Nucleus Segmentation Challenge”, to train the generalized nucleus segmentation model in H&E stained tissue images. Following up, the nucleus location along with the nucleus morphological features were extracted for every single nucleus. 

### 1. Installation of “Multi-Organ Nucleus Segmentation model by DeepImageJ”

With no need to install, users only need to download and unzip [Fiji_MultiOrgan](https://www.dropbox.com/s/6mmix9l9i2cskww/Fiji_MultiOrgan.zip?dl=0) in one step, 
which works for Linux with X11. 

The above file has included the following installments:
1. download and install [ImageJ/Fiji](https://imagej.net/software/fiji/)
1. install imageJ plugin [deepImageJ](https://deepimagej.github.io/deepimagej/download.html)
1. install imageJ plugin [starDist](https://imagej.net/plugins/stardist)
1. install ["Multi-Organ Nucleus Segmentation model"](https://bioimage.io/#/?type=all&tags=multi-organ) in deepImageJ

Thus, users can go to the folder of "Fiji_MultiOrgan", and run Fiji as a test. Please keep in mind the absolute path of `Fiji_MultiOrgan/ImageJ-linux64`, which will be used to run the imageJ macro below.

```{r}
cd Fiji_MultiOrgan
./ImageJ-linux64
```

<img width="1218" alt="Screen Shot 2023-02-21 at 2 19 28 AM" src="https://user-images.githubusercontent.com/5418417/220287744-3e51baea-1444-45e1-b4b8-afea6b58bd1d.png">

Users may also want to tweak the memory and threads for ImageJ, in case the memory is insufficient when processing large images.
Select `Edit > Options > Memory&Threads...` from the menu bar.

<img width="1637" alt="Screen Shot 2023-02-21 at 1 57 14 AM" src="https://user-images.githubusercontent.com/5418417/220283017-bdb4b165-d8bf-45e7-96e0-7d54d6cbcd08.png">



### 2 Split the large image and segment the nucleus for split images

To reduce memory consumption, STIE runs the `split_image()` function to split the large H&E images into small images of 3000x3000 pixels. To avoid cells being split on the image boundary, each split image has four 100-pixel margins overlapping with its adjacent ones. The overlapped cells are checked from the four 100-pixel margins based on their location distance and cell diameter. The larger cell among overlapped cells was kept for the following analysis. 
Following up, the deepImageJ “Multi-Organ Nucleus Segmentation model” is run for each split image. The cell location and morphology features were extracted for every single cell using ImageJ ROI Manager. The imageJ macro was incorporated into `run_imageJ_plugin()` function to perform the nucleus segmentation. 
The absolute path of `Fiji_MultiOrgan/ImageJ-linux64` in the above installation will be used in the `run_imageJ_plugin()` function to run the imageJ macro. Moreover, the user should specify a folder `split_dir` to save the intermediate results. 


Two high-resolution images used as examples, [CytAssist_FFPE_Mouse_Brain_Rep1_tissue_image.tif](https://cf.10xgenomics.com/samples/spatial-exp/2.0.0/CytAssist_FFPE_Mouse_Brain_Rep1/CytAssist_FFPE_Mouse_Brain_Rep1_tissue_image.tif) and [CytAssist_FFPE_Mouse_Brain_Rep2_tissue_image.tif](https://cf.10xgenomics.com/samples/spatial-exp/2.0.0/CytAssist_FFPE_Mouse_Brain_Rep2/CytAssist_FFPE_Mouse_Brain_Rep2_tissue_image.tif) of two mouse brain consecutive sections are downloaded from the 10X Genomics public data: [section 1](https://www.10xgenomics.com/resources/datasets/mouse-brain-coronal-section-1-ffpe-2-standard) and [section 2](https://www.10xgenomics.com/resources/datasets/mouse-brain-coronal-section-2-ffpe-2-standard). 

```{r}
library(STIE)
library(magick)
library(EBImage)

## split image & run imageJ plugin
## image_path specifies the path to the high-resolution H&E image
split_image(image=image_path, split_dir=split_dir, 
            w=3000, h=3000, margin=100, x_scale=1 )

## if spot_coordinates specified, then only split image covered by the spots
# split_image(image=image_path, split_dir=split_dir, 
#             spot_coordinates = spot_coordinates,
#             w=3000, h=3000, margin=100, x_scale=1 )


## run imageJ macro on each split image in the split_dir
run_imageJ_plugin(
        imageJ = "/archive/SCCC/Hoshida_lab/s184554/Code/github/ImageJ/Fiji_MultiOran/ImageJ-linux64",
        plugin_macro = NULL,
        split_image_dir = split_dir, 
        pattern="tif$" )
```

After running the above codes, the segmentation results will be generated for each split image, including morphological values and masking images.
<img width="1606" alt="Screen Shot 2023-02-21 at 1 50 05 AM" src="https://user-images.githubusercontent.com/5418417/220281563-d426ca77-7076-41e1-a374-1452077e1095.png">

<img width="1273" alt="Screen Shot 2023-02-21 at 1 50 11 AM" src="https://user-images.githubusercontent.com/5418417/220281576-e9848300-d523-43f6-9b80-8b4683108c69.png">


### 3 Aggregate information from split images

Next, we aggregate the results from the split images and remove the redundancy from the overlapping margins. 

```{r}
cell_info <- merge_feature( split_dir )
morphology_fts <- cell_info$cell_feature
cell_contour <- cell_info$cell_contour
morphology_fts$pixel_x <- morphology_fts$X
morphology_fts$pixel_y <- morphology_fts$Y

## merge_feature may take some time, so, it is recommended to save it,
## and load it once the users rerun the STIE later on
save(cell_info, file=paste0(split_dir,"/cell_info.RData"))
```

> [Back to above](https://github.com/zhushijia/STIE/wiki#contents)
