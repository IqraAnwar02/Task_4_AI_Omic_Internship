if (!requireNamespace("BiocManager", quietly = TRUE)) 
  install.packages("BiocManager")
url("https://bioconductor.org")
install.packages("BiocManager", repos = "https://cloud.r-project.org")

# Install Bioconductor packages
BiocManager::install(c("GEOquery","affy","arrayQualityMetrics"))
n
# Install CRAN packages for data manipulation
install.packages("dplyr")

# Load Required Libraries
library(GEOquery)             # Download GEO datasets (series matrix, raw CEL files)
library(affy)                 # Pre-processing of Affymetrix microarray data (RMA normalization)
library(arrayQualityMetrics)  # QC reports for microarray data
library(dplyr)         
file.exists("D:/r file practice/module 3b/Series_Data/GSE149955_series_matrix.txt.gz")
gse_data <- getGEO(filename = "D:/r file practice/module 3b/Series_Data/GSE149955_series_matrix.txt.gz")
class(gse_data)
names(gse_data)
expression_data <- exprs(gse_data)
feature_data <- fData(gse_data)
phenotype_data <- pData(gse_data)

sum(is.na(phenotype_data$source_name_ch1)) 

untar("Raw_Data/GSE149955_RAW.tar", exdir = "Raw_Data/CEL_Files")

raw_data <- ReadAffy(celfile.path = "Raw_Data/CEL_Files")
raw_data
dir.create("D:/r file practice/module 3b/results")

subset_data <- raw_data[, 1:20]  # first 20 samples
arrayQualityMetrics(
  expressionset = subset_data,
  outdir = "D:/r file practice/module 3b/results/QC_Raw_Data",
  force = TRUE,
  do.logtransform = TRUE
)

normalized_data <- rma(raw_data)


arrayQualityMetrics(expressionset = normalized_data,
                    outdir = "D:/r file practice/module 3b/results/QC_Normalized_Data",
                    force = TRUE)
processed_data <- as.data.frame(exprs(normalized_data))
dim(processed_data) 

row_median <- rowMedians(as.matrix(processed_data))
row_median

dev.new(width=8, height=6)

hist(row_median,
     breaks = 50,
     freq = FALSE,
     main = "Median Intensity Distribution",
     xlab = "Median Intensity",
     col = "skyblue",
     border = "white")

threshold <- 3.5 
abline(v = threshold, col = "black", lwd = 2) 

indx <- row_median > threshold 
filtered_data <- processed_data[indx, ] 

colnames(filtered_data) <- rownames(phenotype_data)
processed_data <- filtered_data 


class(phenotype_data$source_name_ch1) 

groups <- factor(phenotype_data$source_name_ch1,
                 levels = c("Normal fibroblast from NSCLC patient 20101228",
                            "Cancer associated fibroblast from NSCLC patient 20101228"),
                 labels = c("normal", "cancer"))
class(groups)
levels(groups)

# Boxplot PDF
pdf("D:/r file practice/module 3b/results/Boxplot_Normalized.pdf", width = 10, height = 6)

boxplot(exprs(normalized_data),
        main = "Boxplot of Normalized Data",
        xlab = "Samples",
        ylab = "Expression",
        col = "lightblue",
        las = 2,        # rotate sample labels
        outline = FALSE) # hide outlier points

dev.off()

n_transcripts <- nrow(processed_data)
n_transcripts


save.image(file = "D:/r file practice/module 3b/assignment_workspace.RData")



