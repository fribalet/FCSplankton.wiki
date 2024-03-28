**Created by Kelsy Cain**

## Download the package
1. Clone the FCSplankton git repository into your computer. This will create a FCSplankton-master folder containing the files needed for analysis and data curation in the root of the computer. Open the terminal and type:

```
git clone https://github.com/fribalet/FCSplankton.git
```

2. Install FCSplankton package and its dependencies: `flowCore` (for reading flow cytometry files), `splancs` (for interactively gating cytograms), `tidyverse` (for manipulating data), and `viridis` (for plotting) packages if they are not already installed. In R, type

``` 
library(devtools)
install_github(“fribalet/FCSplankton”)
```

## Required Data 
`FCSplankton` package requires raw `.fcs` files and a text file, `metadata.txt`, containing sample metadata which includes, but is not limited to: date/time (%Y-%m-%dT%H:%M:%S), latitude (decimal degrees), longitude (decimal degrees), sample volume (microliter), etc.

## File Naming
`gating.R` utilizes informed manual gating. Informed manual gating displays unstained gating parameters to better inform the gating of stained samples. It also works when re-analyzing a sample. It will display the previous gates to help guide new gating parameters. Informed manual gating relies on files having a consistent naming scheme which includes a unique naming prefix followed by an identical numeric index indicating it is the same sample. 

* If you have a sample which is run unstained and stained, the unstained and stained files should each have a unique naming prefix with an identical numeric index indicating it is the same sample. E.g. `sample_005.fcs` for unstained file and `sybr_005.fcs` for the stained file.  

## File Path Formatting
Before starting the analysis, ensure your data is saved in the following file path format to ensure compatibility with the `FCSplankton` analysis pipeline. 
```
/Project_Folder
    metadata.txt
    /plots
    /unstained
        /raw
            sample_001.fcs
        gating.R
    /stained
        /raw
            sybr_001.fcs
        gating.R
```
