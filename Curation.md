Now that the gating parameters are set and all the samples have been analyzed using gating.R, you can now curate the cytometry data with sample metadata and begin visualizing the data. To do this open the Jupyter notebook curation.ipynb. The Jupyter notebook requires [IRkernel](https://irkernel.github.io/). 

## Load Data
1. Load the required packages.
```
library(tidyverse)
library(FCSplankton)
library(openxlsx)
```
2. Select whether the samples are unstained or stained `unstained <- TRUE # or FALSE`.

3. Read `summary.csv` and `metadata.txt` files. Filter stained `summary.csv` to only include “bacteria” population data. If samples are stained, merge the stained and unstained `summary.csv`. If not, only read the unstained `summary.csv`. 
```
if(unstained){
    summary <- read_csv("./unstained/summary.csv") # load unstained summary data 
}else{
    stained_summary_all <- read_csv("./stained/summary.csv") # load stained summary data   
    stained_summary <- dplyr::filter(stained_summary_all, stained_summary_all$population == "bacteria")
    unstained_summary <- read_csv("./unstained/summary.csv")
}

meta <- read_csv("metadata.txt",col_types = cols(date = col_character()))

if(unstained == FALSE){
  summary <- merge(unstained_summary, stained_summary, all=TRUE)
  summary[1:3,]
}
``` 
Above filters the stained `summary.csv` to only include “bacteria” population data. You can include all stained file populations you require by removing the filter and reading the stained `summary.csv` as `stained_summary`.

4.	Read the first few lines of the metadata, `meta[1:3,]`, to know how to parse the metadata. Parse the `metadata.txt` columns and create a new metadata data frame. Add/remove columns as needed, just make sure all columns parsed are included in the metadata tibble. 
``` 
# add required columns (filename, volume and comments) from metadata
file <- paste0(meta$file,".fcs") # format  sample name to filename (.fcs)
time <- meta$date
lat <- meta$lat
lon <- meta$lon
depth <- meta$depth
replicate <- meta$replicate
volume <- meta$volume
stain <- meta$stain
flag <- meta$flag
comments <- meta$comments

# create new metadata
metadata <- tibble(file, time, lat, lon, depth, replicate, volume, stain, flag, comments)
``` 

5.	Merge `metadata` and `summary_table` data. 
``` 
all <- merge(summary, metadata, by="file")
all[1:3,]
``` 

## Data Correction
Stained samples bacteria and Prochlorococcus populations sometimes need to be gated together as a single population when the populations can be difficult to deconvolve, even with the informed manual gating. If this is the case, make sure to gate all stained samples the same way. FCSplankton can correct the bacteria population data by removing the Prochlorococcus unstained count and scatter values from the stained bacteria/Prochlorococcus sample values. This data correction is made under the assumption that staining these populations doesn’t significantly change the count or scatter values. 

If you gate bacteria and Prochlorococcus populations separately, calculate abundance values `all$abundance <- all$count / all$volume`, skip the bacteria count correction, and run `new.all <- all`.

1. Calculate abundance values `all$abundance <- all$count / all$volume`.

2. Plot abundance and scatter values before correction.
```
all %>%
    dplyr::filter(population != "beads") %>%
    ggplot(aes(abundance, -depth, col=population)) + 
    geom_point() + 
    facet_grid(population ~ lat, scale="free_x") + 
    theme_bw() +
    xlab("Abundance (cells uL-1)") + 
    ylab("Depth (m)")

all %>%
    dplyr::filter(population != "beads" & population != "unknown" & depth < 20) %>%
    dplyr::group_by(lat, population) %>%
    dplyr::summarize(sd = sd(scatter),
              avg=mean(scatter)) %>%
    ggplot(aes(lat, avg, col=population)) +
    geom_point(size=3) +
    geom_linerange(aes(ymin=avg-sd, ymax=avg+sd)) +
    facet_grid(population ~ ., scale="free_y") + 
    theme_bw() +
    ylab("Scatter (normalized to beads)")
```

3. Correct bacteria count, abundance, and scatter values by removing Prochlorococcus populations. 
```
new.all <- all

if(unstained == FALSE){

  pro <- subset(all, population == "prochloro")
  bact <- subset(all, population == "bacteria")

  for (i in 1:nrow(pro)){
    file_number <- regmatches(pro$file[i], regexpr(pattern = "[0-9].*fcs" , text = pro$file[i]))  # removes prefix from the current file so the stained and unstained files will be identical
    
    matching_file_id <- grep(file_number, bact$file) # find the file in stained samples that matches the file number
    
    id <- which(all$file == bact$file[matching_file_id] & all$population == "bacteria") # return the index of the file that matches the Pro file numbner
    
    if(length(id) !=0) new.all$abundance[id] <- all$abundance[id] - pro$abundance[i]
    
    if(length(id) !=0) new.all$count[id] <- new.all$abundance[id] * new.all$volume[i] # calculate bacteria particle count based off abundance and volume
      
     if(length(id) !=0) new.all$scatter[id] <- (((all$scatter[id]*all$abundance[id])-(pro$scatter[i]*pro$abundance[i]))/ new.all$abundance[id]) # calculate bacteria scatter: assumes adding staining does not change scatter
  }
}
```

4. Plot the corrected variables to ensure the correction worked. 
```
new.all %>%
    dplyr::filter(population != "beads") %>%
    ggplot(aes(abundance, -depth, col=population)) + 
    geom_point() + 
    facet_grid(population ~ lat, scale="free_x") + 
    theme_bw() +
    xlab("Corrected abundance (cells uL-1)") + 
    ylab("Depth (m)")

new.all %>%
    dplyr::filter(population != "beads" & population != "unknown" & depth < 20) %>%
    dplyr::group_by(lat, population) %>%
    dplyr::summarize(sd = sd(scatter),
              avg=mean(scatter)) %>%
    ggplot(aes(lat, avg, col=population)) +
    geom_point(size=3) +
    geom_linerange(aes(ymin=avg-sd, ymax=avg+sd)) +
    facet_grid(population ~ ., scale="free_y") + 
    theme_bw() +
    ylab("Corrected scatter (normalized to beads)")
```

## Size and carbon content conversion
Cell size and carbon content conversions are done using light scatter values and the Mie Theory. The result gives lower, middle, and upper estimates of cell diameter and carbon content values based on high, middle, and low indexes of refraction, respectively. See [fsc-size-calibration](https://github.com/seaflow-uw/fsc-size-calibration) and [fsc-poc-calibration](https://github.com/seaflow-uw/fsc-poc-calibration) for more information about the conversion from light scattering measured by an Influx flow cytometer to cell diameter and carbon content. 
`mieINFLUX.csv` is the Mie theory lookup table with scatter values for cell diameter, and carbon content conversions calibrated for the Armbrust Lab’s Influx flow cytometers. 

1. Read Mie theory lookup table `mieINFLUX.csv`. NOTE: Two different Influx flow cytometers, Leo and Penny, are included in the same Mie lookup table. Choose the column index for the correct instrument that samples were run on.
```
mie <- read.csv(system.file("scatter", paste0("calibrated-mieINFLUX.csv"),package="FCSplankton"))

mie[1:3,] 
```
2. Convert the scatter values to cell diameter and carbon content values by finding the closest scatter value match. Save the cell diameter and carbon content values to `new.all`. NOTE: Be sure to select the correct instrument the samples were analyzed on. 
```
# find closest matches in Mie lookup table
id <- findInterval(new.all$scatter, mie$scatter)

  for(i in 1:length(id)){
      ## choose the correct column index for Influx instrument (Leo 2-7 or Penny 8-13)
      new.all$diam_mid[[i]] <- mie[id[i],2]
      new.all$diam_upr[[i]] <- mie[id[i],3]
      new.all$diam_lwr[[i]] <- mie[id[i],4]
      new.all$Qc_mid[[i]] <- mie[id[i],5]
      new.all$Qc_upr[[i]] <- mie[id[i],6]
      new.all$Qc_lwr[[i]] <- mie[id[i],7]
    }

new.all[1:3,]
```

## Plotting
Create a `/plots` folder within the `/Project_Folder` to save plots to. 
1. Being plotting `abundance`, `scatter`, `red` fluorescence, and `orange` fluorescence values. Filter data and customize plots according to sample metadata and any experimental information. Below is an example of a surface abundance plot and an abundance depth profile. Change the value within `dplyr::summarize()`, y-axis label, and image file name to plot and save `scatter`, `red`, or `orange` profiles. 
```
new.all %>%
    dplyr::filter(population != "beads" & population != "unknown" & depth < 20 & flag == 0) %>%
    dplyr::group_by(lat, population) %>%
    dplyr::summarize(sd = sd(abundance),
              avg=mean(abundance)) %>%
    ggplot(aes(lat, avg, col=population)) +
    geom_errorbar(aes(ymin=avg-sd, ymax=avg+sd), color = "black",  size = .3, width=.1) +
    geom_point(size=3) +
    facet_grid(population ~ ., scale="free_y") + 
    theme_bw() +
    ylab("Abundance (cells uL-1)")
 ggsave("surface_abundance.png", path = "./plots")

new.all %>%
    dplyr::filter(population != "beads" & population != "unknown" & flag == 0) %>%
    dplyr::group_by(lat, depth, population) %>%
    dplyr::summarize(avg=mean(abundance)) %>%
    ggplot(aes(lat, -depth)) + 
    geom_point(aes(colour=avg), size=4) + 
    viridis::scale_colour_viridis(name="Abundance (cells uL-1)",option ="D") +
    facet_grid(population ~ .) + 
    theme_bw() +
    xlab("Latitude") + 
    ylab("Depth (m)")
 ggsave("abundance_depth_profile.png", path = "./plots")
```

2. Mie theory conversion uses a range of indexes of refraction to get a lower, middle, and upper estimate of the cell diameter and carbon content. Plot the range of estimates for cell diameter and carbon content. 
```
new.all %>%
    dplyr::filter(population != "beads" & population != "unknown" & depth < 20 & flag == 0) %>%
    dplyr::group_by(lat, population) %>%
    dplyr::summarize(avg=(mean(diam_mid)),
              avg_lwr=mean(diam_lwr),
              avg_upr=mean(diam_upr)) %>%
    ggplot(aes(lat, avg, col=population)) +
    geom_point(size=2) +
    geom_linerange(aes(ymin=avg_lwr, ymax=avg_upr)) +
    facet_grid(population ~ ., scale="free_y") +
    theme_bw() +
    ylab("Cell size (um)")
 ggsave("surface_cell_size_RI_range.png", path = "./plots")

new.all %>%
    dplyr::filter(population != "beads" & population != "unknown" & depth < 20 & flag == 0) %>%
    dplyr::group_by(lat, population) %>%
    dplyr::summarize(avg=(mean(Qc_mid)),
              avg_lwr=mean(Qc_lwr),
              avg_upr=mean(Qc_upr)) %>%
    ggplot(aes(lat, avg, col=population)) +
    geom_point(size=2) +
    geom_linerange(aes(ymin=avg_lwr, ymax=avg_upr)) +
    facet_grid(population ~ ., scale="free_y") +
    theme_bw() +
    ylab("Carbon content (picogram carbon per cell)")
 ggsave("surface_carbon_content_RI_range.png", path = "./plots")
```

3. Select the appropriate index of refraction value that best estimates each population's cell diameter and carbon content. 
```
# select specific refractive indexes for each populations
lwr <- new.all %>%
      dplyr::filter(population == "picoeuk" | population == "prochloro" | population == "synecho" | population == "bacteria") %>%
      dplyr::select(-diam_mid, -diam_upr, -Qc_mid, -Qc_upr) %>%
      dplyr::rename(cell_diameter = diam_lwr, carbon_content = Qc_lwr)

mid <- new.all %>%
      dplyr::filter(population == "unknown" | population == "beads" | population == "croco") %>%
      dplyr::select(-diam_lwr, -diam_upr, -Qc_lwr, -Qc_upr) %>%
      dplyr::rename(cell_diameter = diam_mid, carbon_content = Qc_mid)

RI.all <- merge(lwr, mid, all = TRUE)
```

4. Plot the cell diameter and carbon content estimates based on a single index of refraction.  
```
RI.all %>%
    dplyr::filter(population != "beads" & population != "unknown" & depth < 20 & flag == 0) %>%
    dplyr::group_by(lat, population) %>%
    dplyr::summarize(avg=(mean(cell_diameter)),
              sd=sd(cell_diameter)) %>%
    ggplot(aes(lat, avg, col=population)) +
    geom_errorbar(aes(ymin=avg-sd, ymax=avg+sd), color = "black",  size = .3, width=.1) +
    geom_point(size=2) +
    facet_grid(population ~ ., scale="free_y") +
    theme_bw() +
    ylab("Cell size (um)")
 ggsave("surface_cell_size.png", path = "./plots")

RI.all %>%
    dplyr::filter(population != "beads" & population != "unknown" & depth < 20 & flag == 0) %>%
    dplyr::group_by(lat, population) %>%
    dplyr::summarize(avg=(mean(carbon_content)),sd=sd(carbon_content)) %>%
    ggplot(aes(lat, avg, col=population)) +
    geom_errorbar(aes(ymin=avg-sd, ymax=avg+sd), color = "black",  size = .3, width=.1) +
    geom_point(size=2) +
    facet_grid(population ~ ., scale="free_y") +
    theme_bw() +
    ylab("Carbon content (picogram carbon per cell)")
 ggsave("surface_carbon_content.png", path = "./plots")
```
5. Calculate and plot biomass values. 

```
biomass.all <- RI.all 
biomass.all$biomass <- biomass.all$abundance * biomass.all$carbon_content

biomass.all %>%
    dplyr::filter(population != "beads" & population != "unknown" & depth == 15)  %>%
    dplyr::group_by(lat, population) %>%
    dplyr::summarize(avg=(mean(biomass))) %>%
    ggplot(aes(fill = population, x = lat, y = avg)) +
    geom_bar(position= "stack", stat = "identity", width=.1, color="black", size = .2) +
    ylab("Total biomass (microgram carbon per liter)")
 ggsave("total_biomass.png", path = "./plots")
```

## Save data
1. Save the data as an excel spreadsheet that meets the standards for data submission into [Simons Collaborative Marine Atlas Project (CMAP)](https://simonscmap.com/datasubmission/guide). This pivots the `new.all` data frame from a long format to a wide format, selects a single index of refraction for each population to get one cell diameter and carbon content estimate for each file, and calculates biomass values. 
```
project <- basename(getwd())
cruise <- "" # Cruise ID (ex. KM1906); leave blank if samples were not collected during a cruise
cruise_nickname <- "" # Cruise nickname commonly referred to (ex. Gradients 2, Gradients 2017); leave blank if samples were not collected during a cruise

cmap_convert(data = new.all , cruise, cruise_nickname, project, version = "v1.0")
```
