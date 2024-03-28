Now that the gating parameters are set and all the samples have been analyzed using gating.R, you can now begin curating the cytometry data by generating the particle size distribution (PSD). To do this, open [PSD.R](https://github.com/fribalet/FCSplankton/blob/master/PSD_to_CMAP.R). 
## Load Data
1. Load the required packages.
```
library(tidyverse)
library(FCSplankton)
```

2. Set working directory. `setwd("PATH/TO/PROJECT/")`

3. Select whether the samples are unstained or stained `unstained <- TRUE # or FALSE`.

4. Load mie lookup table. 
```
mie <- as.data.frame(read.csv(system.file("scatter", paste0("calibrated-mieINFLUX.csv"),package="FCSplankton")))
mie[1:3,] ## NOTE: Leo and Penny are included in the same Mie lookup table. 
```

5. Read `metadata.txt` file. 
``` 
meta <- read_csv("metadata.txt",col_types = cols(date = col_character()))
meta[1:3,]
```

6. Read the first few lines of the metadata, `meta[1:3,]`, to know how to parse the metadata. Parse the `metadata.txt` columns and create a new metadata data frame. Add/remove columns as needed, just make sure all columns parsed are included in the metadata tibble. 
``` 
# add required columns (filename, volume and comments) from metadata
file <- paste0(meta$file,".fcs") # format  sample name to filename (.fcs)
time <- meta$time
sample <- meta$sample
station <- meta$station
cast <- meta$cast
lat <- meta$lat
lon <- meta$lon
depth <- meta$depth
replicate <- meta$replicate
volume <- meta$volume
stain <- meta$stain
flag <- meta$flag
comments <- meta$comments

# create new metadata
metadata <- tibble(file, time, sample, station, cast, lat, lon, depth, replicate, volume, stain, flag, comments)
metadata[1:3,]
``` 

## Create and bin particle size distribution (PSD) data
1. Set the PSD bins and bin widths.
``` 
m <- 137
v_min <- 0.002
delta_v_inv <- 11 # define the width of each bin
breaks <- round(v_min*2^(((1:m)+1)*delta_v_inv^-1),4) # log 2 spaced binning
print(breaks)
``` 

2. Load saved gating parameters and generate PSD binned by light scatter based cellular carbon quota values. 
### Note on cell size and carbon quota conversions:
Cell size and carbon quota conversions are done using forward light scatter values and the Mie Theory. The result gives lower, middle, and upper estimates of cell diameter and carbon content (Qc) values based on high, middle, and low indexes of refraction, respectively. See [fsc-size-calibration](https://github.com/seaflow-uw/fsc-size-calibration) and [fsc-poc-calibration](https://github.com/seaflow-uw/fsc-poc-calibration) for more information about the conversion from light scattering measured by an Influx flow cytometer to cell diameter and carbon content. 

`mieINFLUX.csv` is the Mie theory lookup table with scatter values for cell diameter, and carbon content conversions calibrated for the Armbrust Lab’s Influx flow cytometers. 

Note: Make sure you are using the correct instrument for proper Mie-theory conversion (`"Qc_Penny_lwr"` or `"Qc_Leo_lwr"`).

```
if(unstained){folder <- "unstained"
}else{folder <- c("unstained","stained")}

distribution <- tibble()

for(folder_name in folder){
  # Read FCS
  file_list <- list.files(paste0(folder_name,"/raw"), pattern = ".fcs$", full.names=T)

  # load one file
  this_file <- file_list[1]
  fcs <- read_influx(this_file, transformation = TRUE) # create a dataframe WITH log-amplified data)

  # replace number by column indice of FSC, 692, 580 and 530 respectively
  id <- c(13,23,19,17)
  names(fcs)[id]
  names_pmt <- names(fcs)[id] # original names of FSC, 692, 580 and 530 respectively

  ## PSD
  for (this_file in file_list){

    # Read data
    print(paste(this_file))
    fcs <- read_influx(this_file, transformation = TRUE) # create a flowFrame WITH transformation (for log-amplified data)

    # change header
    id <- match(names_pmt, names(fcs))
    names(fcs)[id] <- c("scatter", "red", "orange", "green")

    # Load gating parameters
    previous <- sub("raw","gating",paste0(this_file, ".RData"))
    if(file.exists(previous)) load(previous)

    # Assign "beads" label to particles
    fcs <- classify_fcs(fcs, gates.log[][1])

    # Normalize to beads
    beads <- fcs[which(fcs$pop == "beads"),]
    fcs$norm.scatter <- fcs$scatter / mean(beads$scatter)
    fcs$norm.orange <- fcs$orange / mean(beads$orange)
    fcs$norm.red <- fcs$red / mean(beads$red)
    fcs$norm.green <- fcs$green / mean(beads$green)

    # Apply gates and label particles according to 'gates.log'
    fcs <- try(classify_fcs(fcs, gates.log))
    if(class(fcs) == "try-error") next

    # Convert scatter to Qc
    id <- findInterval(fcs$norm.scatter, mie$scatter)
    id[which(id == 0)] <- 1
    fcs$quotas <- mie[id, "Qc_Penny_lwr"]

    # Select wanted and remove unwanted populations
    if(folder == "unstained") fcs.pop <- dplyr::filter(fcs, pop != "unknown" & pop != "beads")
    if(folder == "stained") fcs.pop <- dplyr::filter(fcs, pop== "bacteria")

    # create PSD
    psd <- fcs.pop %>%
      group_by(pop, breaks = cut(quotas, breaks = c(breaks,Inf), right=FALSE), .drop=F) %>%
      count(breaks) %>%
      pivot_wider(names_from = breaks, values_from = n)
    psd <- psd %>% add_column(file = basename(this_file), .before = 1)
    distribution <- dplyr::bind_rows(distribution, psd)
  }

  # Merge sample metadata with PSD
  DIST <- as_tibble(merge(distribution, metadata, by="file", all.x=TRUE))

  # convert breaks to geometric mean values
  clmn <- grep("^\\[.*?)$", names(DIST))

  # calculate abundance in each size class bin
  DIST[,clmn] <-  DIST[,clmn] / DIST[["volume"]]

  
}
```

## Data correction 
When SYBR staining samples, heterotrophic bacteria and Prochlorococcus populations can be difficult to deconvolve, even with the informed manual gating, so they are often gated together. If this is the case, make sure to gate all stained samples the same way. FCSplankton can correct the bacteria population data by leveraging the PSD. Specifically, each gated populations PSD is binned by forward scatter values, then the unstained Prochlorococcus PSD is removed from the stained bacteria + Prochlorococcus PSD, and gives corrected bacteria abundance and light scatter based measurements. This data correction is made under the assumption that staining these populations doesn’t significantly change the particle counts or scatter values. 

1. Get PSD bin column names `clmn <- grep("^\\[.*?)$", names(DIST))`. 

2. Remove unstained prochlorococcus PSD from the bacteria + prochlorococcus PSD.
```
PSD_all <- cyano_psd <- DIST %>%
  dplyr::filter(stain!=1) # Only include unstained populations. Bacteria samples will be added back during the correction step.

pro <- DIST%>%
  dplyr::filter(pop == "prochloro" & stain!=1)

# Bacteria population correction
if(unstained == FALSE){
  bact <- hetero <- DIST %>%
    dplyr::filter(pop == "bacteria")

  # find matching sample numbers
  id.pro <- match(bact$sample, pro$sample, nomatch=0)
  id.bact <- which(id.pro != 0)

  # sanity check
  bact$sample[id.bact] == pro$sample[id.pro]

  # Remove Pro population from bacteria PSD - NOTE: this Assumes staining does not impact scatter values
  clmn <- grep("^\\[.*?)$", names(bact))
  hetero[id.bact,clmn] <- bact[id.bact,clmn] - pro[id.pro, clmn]
  hetero <- hetero[id.bact, ]
  hetero[,clmn][hetero[,clmn] < 0] <- 0
  hetero <- dplyr::select(hetero,-sample)
  hetero[1:3,]

  PSD_all <- rbind(cyano_psd, hetero) # Combine unstained PSD with corrected bacteria PSD
}

PSD_all[1:3,]
```

## Format and save PSD data.
1. Calculate the geometric mean Qc for each size class.
```
clmn <- grep(")", names(PSD_all))
b <- strsplit(sub("\\[","",sub("\\)","",colnames(PSD_all)[clmn])),",")
Qc_geom_mean <- unlist(list(lapply(b, function(x) sqrt(mean(as.numeric(x))*max(as.numeric(x))))))
```

2. Convert PSD data frame to long format. 
```
PSD_long <- PSD_all %>%
  pivot_longer(
    cols = (clmn),
    names_to = "Qc",
    values_to = "abundance_per_bin",
    values_drop_na = TRUE
  )
```

3. Remove infinite values from PSD bin breaks.
```
PSD_long$Qc <- as.numeric(PSD_long$Qc)
PSD_long$Qc[sapply(PSD_long$Qc, is.infinite)] <- NA
PSD <- dplyr::filter(PSD_long,abundance_per_bin != 0)
```

4. Calculate biomass (µgC/L) per bin.
```
PSD$biomass_per_bin <- PSD$Qc * PSD$abundance_per_bin # (pgC/cell * cell/µL)
```

5. Find closest equivilent spherical diameter matches to the carbon quota from the Mie lookup table for each particle.
```
mie <- as.data.frame(read.csv(system.file("scatter", paste0("calibrated-mieINFLUX.csv"),package="FCSplankton")))
id <- findInterval(PSD$Qc, mie$"Qc_Penny_lwr", all.inside = TRUE)
PSD[,"esd"] <- mie[id,"diam_Penny_lwr"]
PSD[1:3,]
```

6. Save PSD data as a .csv file.
```
PSD[1:3,]
project <- basename(getwd())
write_csv(PSD,file = paste0("Influx_", project,"_PSD.csv"))
```
 
The next step is to curate the PSD into a single excel spreadsheet formatted specifically for Simons CMAP ingestion. Code available [here](https://github.com/fribalet/FCSplankton/blob/master/PSD_to_CMAP.R). 