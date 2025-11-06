# MTP
Code and data for the MTP carbon and biodiversity analysis across the 9 core sites.



# Data


# Analysis
 
 The manuscript is presented here as a .Rmd file so all of the R code used should be rendering inline already. However, additional scripts were used to explore and analyze the data, and you can find a logical progression of scripts here with just the code.
 
Set your set your working directory to the top of this repository's tree if you haven't already, as I use relative file paths.
### 1. Load climate data.

```
source("./scripts/joining_aridity.R")
```

### . Introductory Figures
### . Vegetation

#### Data prep
There are a jumble of scripts I used to explore my data in `./scripts/exploratory`. Files are named descriptively. The vegetation data is processed from raw digitized notes from the field in the following script:

```
source("./scripts/vegData.R")
```
#### Models
`vegAnalysis.R` shows my work with notes, distribution tests, and so on. If you are simply trying to load the models, the following code is much cleaner:

```
source("./scrips/vegModels.R")
```

#### Veg Figures and Tables
Simple figures from the data can be found in:

```
source("./scrips/vegFigures.R")
```

I built functions that created all of the model figures. As such, the figures are created by calling the functions contained in the script below.

```
source("./scrips/vegModelPlots.R")
```

Other iterations of those figure scripts, and the model output tables, can be found in `reportChunks.R`. This script is a general repository of code used to create manuscript-level figures and tables.

### . Carbon
