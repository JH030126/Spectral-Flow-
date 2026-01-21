#Total code for spectral flow

#Packages required for this analysis: Spectre, ggplot2, dplyr, data.table, lme4, lmertest, emmeans

# Set PrimaryDirectory

dirname(rstudioapi::getActiveDocumentContext()$path)            
setwd(dirname(rstudioapi::getActiveDocumentContext()$path))    
getwd()
PrimaryDirectory <- getwd()
PrimaryDirectory

# Set input directory

setwd(PrimaryDirectory)
dir.create('../data', showWarnings = FALSE)
setwd("../data/")
InputDirectory <- getwd()
setwd(PrimaryDirectory)

# Set metadatadi

setwd(PrimaryDirectory)
dir.create('../metadata', showWarnings = FALSE)
setwd("../metadata/")
MetaDirectory <- getwd()
setwd(PrimaryDirectory)

# Create output directory

setwd(PrimaryDirectory)
dir.create("Output_Spectre", showWarnings = FALSE)
setwd("Output_Spectre")
OutputDirectory <- getwd()
setwd(PrimaryDirectory)


set.seed(100)   


# Checking everything is ok with the data

check <- do.list.summary(data.list)

check$name.table 
check$ncol.check 
check$nrow.check 

data.list[[1]]

# Merge data

cell.dat <- Spectre::do.merge.files(dat = data.list)
cell.dat

# Read in metadata  

setwd(MetaDirectory)

meta.dat <- fread("sample.details.csv")


##Add metadata and set some preferences

# Add metadata to data.table

sample.info <- meta.dat[,c(1:5)]
sample.info

cell.dat <- do.add.cols(cell.dat, "FileName", sample.info, "File Name", rmv.ext = TRUE)
cell.dat

# Define cellular columns

as.matrix(names(cell.dat))

cellular.cols <- names(cell.dat)[c(1:30)]
as.matrix(cellular.cols)

# Define clustering columns    

as.matrix(names(cell.dat))

cluster.cols <- names(cell.dat)[c(1:30)]
as.matrix(cluster.cols)

# Define other columns

as.matrix(names(cell.dat))

exp.name <- "FlowExperiment"

sample.col <- "FileName"
group.col <- "Group"
batch.col <- "Batch"
patient.col <- "Patient"
time.col <- "Time"


# Subsample targets per group

data.frame(table(cell.dat[[group.col]])) # Check number of cells per sample.

as.matrix(unique(cell.dat[[group.col]]))

cell.dat <- cell.dat %>%
  mutate(Group = ifelse(Group == "", "Reference", Group))


#aligning batches


sample.info

as.matrix(unique(cell.dat[[sample.col]]))

refs <- c(
  "Batch 10_Reference 10_CD45+",
  "Batch 2_Reference 2_CD45+",
  "Batch 3_Reference 3_CD45+",
  "Batch 4_Reference 4_CD45+",
  "Batch 5_Reference 5_CD45+",
  "Batch 6_Reference 6_CD45+",
  "Batch 7_Reference 7_CD45+",
  "Batch 8_Reference 8_CD45+",
  "Batch 9_Reference 9_CD45+",
  "MC Samples_B1-Reference_CD45+"
)
refs

ref.dat <- do.filter(cell.dat, sample.col, refs)

ref.dat[[sample.col]] <- droplevels(ref.dat[[sample.col]])

ref.dat
summary(ref.dat$FileName)

sum(is.na(ref.dat$FileName))

sapply(ref.dat[, cluster.cols, with = FALSE], function(x) sum(is.na(x)))


ReferenceFlowsom <- run.flowsom(ref.dat, cluster.cols, xdim = 10, ydim = 10, meta.k = 40)

fwrite(ReferenceFlowsom, "clustered_ref.csv")
exp <- do.aggregate(ReferenceFlowsom, cellular.cols, by = "FlowSOM_metacluster")

make.pheatmap(file.name = "FlowSOM_clusters_ref.pdf", exp, "FlowSOM_metacluster",
              cellular.cols, transpose = FALSE, dendrograms = "both",
              standard.colours = "YlGnBu", plot.title = "")

cell.sub.ref <- do.subsample(dat = ReferenceFlowsom, targets = rep(3000,10), sample.col)
ReferenceUMAP <- run.umap(cell.sub.ref, cluster.cols, neighbours = 80, n_components = 2, min_dist = 0.7, metric = "euclidean")

make.colour.plot(ReferenceUMAP, "UMAP_X", "UMAP_Y", "FlowSOM_metacluster", col.type ='factor',
                 add.label = TRUE, dot.size = 0.7, title = "", save.to.disk = TRUE)

make.colour.plot(ReferenceUMAP, "UMAP_X", "UMAP_Y", batch.col, col.type ='factor',
                 add.label = TRUE, dot.size = 0.7, title = "", save.to.disk = TRUE)

#FlowSOM for Samples

#Making dataframe for all samples excluding references

nonref.dat <- cell.dat[!(cell.dat[[sample.col]] %in% refs), ]
unique(nonref.dat[[sample.col]])

nonref.dat[[sample.col]] <- droplevels(nonref.dat[[sample.col]])

#Running FlowSOM for samples

FlowsomSamples <- run.flowsom(nonref.dat, cluster.cols, xdim = 10, ydim = 10, meta.k = 40)
fwrite(FlowsomSamples, "clustered_Samples.csv")

FlowsomExp <- do.aggregate(FlowsomSamples, cellular.cols, by = "FlowSOM_metacluster")

make.pheatmap(file.name = "FlowSOM_clusters.pdf", FlowsomExp, "FlowSOM_metacluster",
              cellular.cols, transpose = FALSE, dendrograms = "both",
              standard.colours = "YlGnBu", plot.title = "")

cell.sub.samples <- do.subsample(dat = FlowsomSamples, targets = rep(3000,92), sample.col)
FlowsomSamplesUMAP <- run.umap(cell.sub.samples, cluster.cols, neighbours = 80, n_components = 2, min_dist = 0.7, metric = "euclidean")

make.colour.plot(FlowsomSamplesUMAP, "UMAP_X", "UMAP_Y", "FlowSOM_metacluster", col.type ='factor',
                 add.label = TRUE, dot.size = 0.7, title = "", save.to.disk = TRUE)

make.colour.plot(FlowsomSamplesUMAP, "UMAP_X", "UMAP_Y", batch.col, col.type ='factor',
                 add.label = TRUE, dot.size = 0.7, title = "", save.to.disk = TRUE)


#Annotation Code

setwd(MetaDirectory)
FlowsomSamples <- fread("clustered_Samples.csv")
#FlowsomSamplesUMAP <- fread("UMAP_Samples.csv")

cluster_annotation <- data.frame(FlowSOM_metacluster = c(1,2,3,4,5,6,7,8,9,10,11,12,13,14,15,16,17,18,19,20,21,22,23,24,25,26,27,28,29,30,31,32,33,34,35,36, 37, 38, 39, 40),
                                 annotation = c("Naive CD4 T-Cells",
                                                "Long-Lived Central Memory CD4 T-Cells",
                                                "Early-Like Effector CD4 T-Cells",
                                                "Central Memory CD8 T-Cells",
                                                "Naive CD8 T-Cells",
                                                "Activated Early Effector CD8 T-Cells",
                                                "CD8 TemRAs",
                                                "CD4- CD8- T-Cells",
                                                "Differentiated Early Effector CD8 T-Cells",
                                                "Exhausted Naive CD4 Precursors",
                                                "CD4- CD8- T-Cells",
                                                "CD4 TemRAs",
                                                "Senescent CD8 TemRAs",
                                                "CX3CR1+ Classical Monocytes",
                                                "Regulatory T-Cells",
                                                "Activated Central Memory CD4 T-Cells",
                                                "Terminal Effector CD4 T-Cells",
                                                "Senescent Terminal Effector CD4 T-Cells",
                                                "Senescent Terminal Effector CD8 T-Cells",
                                                "Active Intermediate Monocytes",
                                                "Long-Lived Early-Like Effector CD4 T-Cells",
                                                "Early NK Cells",
                                                "γδ T-Cells",
                                                "Senescent γδ T-Cells",
                                                "NKT-Cells",
                                                "CX3CR1- Classical Monocytes",
                                                "Basophils",
                                                "Senescent Early NK Cells",
                                                "Terminal Effector γδ T-Cells",
                                                "cDC2-like Dendritic Cells",
                                                "Immature cDC1-Like Dendritic Cells",
                                                "Plasmacytoid DCs",
                                                "Activated Early NK Cells",
                                                "Mature NK Cells",
                                                "Senescent Mature NK Cells",
                                                "Patrolling Monocytes",
                                                "Plasma Cells",
                                                "Naive B-Cells",
                                                "Memory B-Cells",
                                                "NA"))



FlowsomSamples <- merge(FlowsomSamples, cluster_annotation, 
                        by = "FlowSOM_metacluster")

#table(FlowsomSamples$annotation)
#summary(FlowsomSamples)
#table(FlowsomSamples$Group_Time, useNA = "ifany")

#Mixed Effects Model of Results

FlowsomSamples[annotation == "CD4- CD8- T-Cells",
               annotation := "Double Negative T-Cells"]
FlowsomSamples[annotation %in% c("cDC2-like Dendritic Cells",
                                 "Immature cDC1-Like Dendritic Cells"),
               annotation := "Conventional Dendritic Cells"]
FlowsomSamples[annotation %in% c("CX3CR1+ Classical Monocytes",
                                 "CX3CR1- Classical Monocytes"),
               annotation := "Classical Monocytes"]

#Filtering out NA group


# Count cells per sample per cluster
cluster_countsWithNA <- FlowsomSamples[, .N, by = .(FileName, annotation)]

#Filtering out NA group
cluster_counts <- cluster_countsWithNA[annotation != "NA"]

# Total cells per sample
sample_totals <- FlowsomSamples[, .N, by = FileName]

# Merge totals
cluster_counts <- merge(cluster_counts, sample_totals, by = "FileName")

# Compute proportions
cluster_counts[, proportion := N.x / N.y]

cluster_counts <- merge(cluster_counts, unique(FlowsomSamples[, .(FileName, Patient, Group, Time)]),
                        by = "FileName")
#Ensure Group, time and Patient are factors
cluster_counts$Group   <- factor(cluster_counts$Group)
cluster_counts$Time    <- factor(cluster_counts$Time)
cluster_counts$Patient <- factor(cluster_counts$Patient)

#Check proportions of each cluster
cluster_summary <- cluster_counts[, .(
  mean_percent   = mean(proportion) * 100,
  median_percent = median(proportion) * 100,
  sd_percent     = sd(proportion) * 100
), by = annotation]

cluster_summary[order(-mean_percent)]

#Code for Boxplots
setwd(OutputDirectory)
cluster_counts[, GroupTime := paste0(Group, "_", Time)]
cluster_counts[, GroupTime := factor(
  GroupTime,
  levels = c(
    "ICI Baseline", "ICI Followup",
    "VEGFI Baseline", "VEGFI Followup",
    "VEGFI ICI_Baseline", "VEGFI ICI_Followup"
  )
)]
my_cols <- c(
  "ICI Baseline" = "red",
  "ICI Followup" = "blue",
  "VEGFI Baseline" = "red",
  "VEGFI Followup" = "blue",
  "VEGFI ICI_Baseline" = "red",
  "VEGFI ICI_Followup" = "blue"
)
clusters <- unique(cluster_counts$annotation)

for (cl in clusters) {
  
  df <- cluster_counts[annotation == cl]
  
  # Median line value (in percent)
  med <- median(df$proportion * 100)
  
  p <- ggplot(df, aes(x = GroupTime, y = proportion * 100, fill = GroupTime)) +
    geom_boxplot(outlier.shape = NA, alpha = 0.8) +
    geom_jitter(width = 0.15, alpha = 0.4, color = "black") +
    scale_fill_manual(values = my_cols) +
    theme_minimal(base_size = 12) +
    theme(
      axis.text.x = element_text(angle = 45, hjust = 1),
      legend.position = "none", plot.title = element_text(hjust = 0.5)
      
    ) +
    labs(
      title = cl,
      x = "Group and Timepoint",
      y = "Percent of total cells (%)"
    )
  
  ggsave(paste0("boxplot_", cl, ".pdf"), p, width = 8, height = 4)
}

#Just checking no proportions = 0
zero_matrix <- cluster_counts[, .(
  zeros = sum(proportion == 0),
  total = .N,
  zero_fraction = sum(proportion == 0) / .N
), by = annotation]

zero_matrix

levels(cluster_counts$Group)
levels(cluster_counts$Time)
levels(cluster_counts$Patient)

#Check model works on one cluster

cluster <- "Naive CD4 T-Cells"

df <- cluster_counts[annotation == cluster]

model <- lmer(proportion ~ Group * Time + (1 | Patient), data = df)

summary(model)
anova(model)

#Run LMEM on all clusters

results <- list()

clusters <- unique(cluster_counts$annotation)

for (cl in clusters) {
  
  df <- cluster_counts[annotation == cl]
  
  model <- lmer(proportion ~ Group * Time + (1 | Patient), data = df)
  
  # Extract p-values from ANOVA
  pvals <- anova(model)
  
  results[[cl]] <- data.frame(
    cluster = cl,
    Group_p = pvals["Group", "Pr(>F)"],
    Time_p = pvals["Time", "Pr(>F)"],
    Group_Time_p = pvals["Group:Time", "Pr(>F)"]
  )
}

results <- rbindlist(results)
results

#Benjamini-Hochberg FDR Correction Pairwise on Clusters Significant for Group_Time in the LMEM

sig_clusters <- results$cluster[results$Group_Time_p < 0.05]
sig_clusters

pairwise_list <- list()

for (cl in sig_clusters) {
  
  df_cl <- cluster_counts[annotation == cl]
  
  mod_cl <- lmer(proportion ~ Group * Time + (1 | Patient), data = df_cl)
  
  # Compare baseline vs follow-up WITHIN each treatment group
  pw <- emmeans(mod_cl, pairwise ~ Time | Group)
  
  tab <- as.data.frame(pw$contrasts)
  tab$cluster <- cl
  
  pairwise_list[[cl]] <- tab
}

pairwise_table <- rbindlist(pairwise_list)

pairwise_table[, p_adj := p.adjust(p.value, method = "BH")]

pairwise_table


getwd()
setwd(OutputDirectory)

fwrite(results, "LMEM_results_raw.csv")
fwrite(pairwise_table, "Pairwise_TimeComparisons_FDRcorrected.csv")
