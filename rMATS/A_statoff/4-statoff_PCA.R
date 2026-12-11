library(maser)
library(dplyr)
library(tidyverse)
library(stringr)
library(ggrepel)
library(patchwork)
library(pheatmap)

#setwd("/Users/mariacarazo/Biodonostia/GB/BIOD/rMATS_analysis/")

# ---- Data cleaning ----

# load data
options(readr.num_columns = 0)
rmats_out <- "rmats_out_statoff" #path of rMATS without final "/"
events <- c("A3SS", "A5SS", "MXE", "RI", "SE")
sample.names <- read_delim("design.tab") 
colors <- c("Disease" = "orange", "Control" = "grey")
conditions <- unique(sample.names$GroupName)

columns <- list(
  SE = c("geneSymbol", "IJC_SAMPLE_1", "IncLevel1", "exonStart_0base", "exonEnd", "upstreamES", "upstreamEE", "downstreamES", "downstreamEE"),
  MXE = c("geneSymbol", "IJC_SAMPLE_1", "IncLevel1", "1stExonStart_0base", "1stExonEnd", "2ndExonStart_0base", "2ndExonEnd", "upstreamES", "upstreamEE"),
  A3SS = c("geneSymbol", "IJC_SAMPLE_1", "IncLevel1", "longExonStart_0base", "longExonEnd", "shortES", "shortEE", "flankingES", "flankingEE"),
  A5SS = c("geneSymbol", "IJC_SAMPLE_1", "IncLevel1", "longExonStart_0base", "longExonEnd", "shortES", "shortEE", "flankingES", "flankingEE"),
  RI = c("geneSymbol", "IJC_SAMPLE_1", "IncLevel1", "riExonStart_0base", "riExonEnd", "upstreamES", "upstreamEE", "downstreamES", "downstreamEE")
)

.dfs <- list()

for (event in events) {
  .dfs[[event]] <- read_tsv(
    paste0(rmats_out, "/output/", event, ".MATS.JC.txt"),
    col_select = columns[[event]],
    show_col_types = F
  ) %>% dplyr::rename_with(function(.) {
    c("gene", "counts1", "PSI1", ".id1", ".id2", ".id3", ".id4", ".id5", ".id6")
  }) %>%
    mutate(
      rn = paste0(
        gene, "_", event, "_", .id1, "-", .id2,
        "-", .id3, "-", .id4, "-", .id5, "-", .id6
      )
    ) %>%
    dplyr::select(c(counts1, PSI1, rn)) %>%
    rowwise() %>%
    mutate(cnts1 = mean(as.numeric(str_split_1(counts1, ",")))) %>%
    separate_wider_delim(
      cols = "PSI1",
      delim = ",",
      names = sample.names %>% pull(SampleName),
      names_repair = "universal"
    )  %>%
    filter(cnts1 >= 20) %>%
    distinct(rn, .keep_all = T) %>%
    column_to_rownames(var = "rn") %>%
    dplyr::select(-c(counts1, cnts1)) %>%
    mutate(across(everything(), ~ {
      # Convert to numeric, leaving NAs as is
      as.numeric(str_replace_all(., "[^0-9.]", ""))
    })) %>%
    as.matrix() 
  #print(.dfs[[event]])
}


PSI.mat <- do.call(rbind, .dfs)

PSI.mat %>% as.data.frame() %>% rownames_to_column("EventID") %>%
  write_delim(
  file = paste0(rmats_out, "/PSI_table.tab"),
  delim = "\t"
)

############# PCA FUNCTIONS

variance_25_function <- function(psis.matrix) {
  # get PSI matrix
  #psi.matrix <- psis_df %>% as.matrix()
  
  # get variance
  variance <- rowVars(psis.matrix) 
  variance <- variance / if_else(rowMeans(psis.matrix) != 0, rowMeans(psis.matrix), 1)
  variance[is.na(variance)] <- 0
  
  threshold <- quantile(variance)[4] # 25% 190k = 47k
  keep <- which(variance >= threshold)
  
  psis_df_25 <- as.data.frame(psis.matrix[keep,])
  return (psis_df_25)
}

PCA_function <- function(psis, groups, text) {
  psis.matrix <- psis %>% 
    #dplyr::filter(EVENT %in% target_genes) %>%
    #dplyr::select(all_of(selected_cols)) %>% 
    dplyr::select(where(is.numeric)) %>% 
    t() %>%  # assuming columns => samples, rows => genes
    as.matrix()
  
  #psis.matrix <- log2(psis.matrix + 1)
  psis.matrix <- psis.matrix[, colSums(psis.matrix != 0) > 0]
  PCs <- prcomp(psis.matrix, scale. = TRUE, center = TRUE)
  PCs$var <- PCs$sdev^2
  PCs$energy <- round(PCs$var / sum(PCs$var) * 100, 2)
  # Create PCA dataframe and include sample names as a new column
  pca.plot1 <- data.frame(
    PC1 = PCs$x[, 1],
    PC2 = PCs$x[, 2],
    PC3 = PCs$x[, 3],
    SampleName = rownames(PCs$x)) %>%
    left_join(groups, by = "SampleName")
  
  if (text == TRUE) {
    pca.plot2 <- ggplot() +
      geom_point(data = pca.plot1, aes(x = PC1, y = PC2, col = GroupName), size = 4, alpha = 0.7) + # Adjust point transparency
      geom_text_repel(data = pca.plot1, aes(x = PC1, y = PC2, label = SampleName, col = GroupName), 
                      size = 3.5, alpha = 0.8, max.overlaps = 10) + # Use ggrepel to prevent overlap
      geom_hline(yintercept = 0, linetype = "dashed", color = "black") + # Line at y = 0
      geom_vline(xintercept = 0, linetype = "dashed", color = "black") + # Line at x = 0
      xlab(paste0("PC1 (", PCs$energy[1], "% variance)")) + # Label with percentage variance for PC2
      ylab(paste0("PC2 (", PCs$energy[2], "% variance)")) + # Label with percentage variance for PC1
      #scale_color_manual(values = c("Astrocytoma_G2" = "#00FF00", "Oligodendroglioma_G2" = "#3399FF", "Glioblastoma" = "#CC0066")) +
      theme_minimal()
  } else {
    pca.plot2 <- ggplot() +
      geom_point(data = pca.plot1, aes(x = PC1, y = PC2, col = GroupName), size = 4, alpha = 0.7) + # Adjust point transparency
      #geom_text_repel(data = pca.plot1, aes(x = PC1, y = PC2, label = SampleName), 
      #                size = 3.5, alpha = 0.8, max.overlaps = 10) + # Use ggrepel to prevent overlap
      geom_hline(yintercept = 0, linetype = "dashed", color = "black") + # Line at y = 0
      geom_vline(xintercept = 0, linetype = "dashed", color = "black") + # Line at x = 0
      xlab(paste0("PC1 (", PCs$energy[1], "% variance)")) + # Label with percentage variance for PC2
      ylab(paste0("PC2 (", PCs$energy[2], "% variance)")) + # Label with percentage variance for PC1
      #scale_color_manual(values = c("Astrocytoma_G2" = "#00FF00", "Oligodendroglioma_G2" = "#3399FF", "Glioblastoma" = "#CC0066")) +
      theme_minimal()
  }
  # Plot with points and sample names
  pca.plot2
  
}

outdir <- paste0(rmats_out, "/PCA_plots/")

psis_df_25 <- variance_25_function(PSI.mat)
p25 <- PCA_function(psis_df_25, design, TRUE) + scale_color_manual(values = colors) + ggtitle("PCA of all events PSI values (25% variance)")
p25
ggsave(filename = file.path(glue(outdir, str_interp("PCA_rmatsPSI.pdf"))),
       device = "pdf",
       plot = p25, width = 250, height = 250,  units = "mm")


SE_psis_data <- PSI.mat[grepl("_SE_", rownames(PSI.mat)), ]
psis_df_SE_25 <- variance_25_function(SE_psis_data)
p25_SE <- PCA_function(psis_df_SE_25, design, TRUE)+ scale_color_manual(values = colors) + ggtitle("PCA of SE events PSI values (25% variance)")
p25_SE
ggsave(filename = file.path(glue(outdir, str_interp("PCA_rmatsPSI_SE.pdf"))),
       device = "pdf",
       plot = p25_SE, width = 250, height = 250,  units = "mm")

MXE_psis_data <- PSI.mat[grepl("_MXE_", rownames(PSI.mat)), ]
psis_df_MXE_25 <- variance_25_function(MXE_psis_data)
p25_MXE <- PCA_function(psis_df_MXE_25, design, TRUE)+ scale_color_manual(values = colors) + ggtitle("PCA of MXE events PSI values (25% variance)")
p25_MXE
ggsave(filename = file.path(glue(outdir, str_interp("PCA_rmatsPSI_MXE.pdf"))),
       device = "pdf",
       plot = p25_MXE, width = 250, height = 250,  units = "mm")

RI_psis_data <- PSI.mat[grepl("_RI_", rownames(PSI.mat)), ]
psis_df_RI_25 <- variance_25_function(RI_psis_data)
p25_RI <- PCA_function(psis_df_RI_25, design, TRUE)+ scale_color_manual(values = colors) + ggtitle("PCA of RI events PSI values (25% variance)")
p25_RI
ggsave(filename = file.path(glue(outdir, str_interp("PCA_rmatsPSI_RI.pdf"))),
       device = "pdf",
       plot = p25_RI, width = 250, height = 250,  units = "mm")


A3SS_psis_data <- PSI.mat[grepl("_A3SS_", rownames(PSI.mat)), ]
psis_df_A3SS_25 <- variance_25_function(A3SS_psis_data)
p25_A3SS <- PCA_function(psis_df_A3SS_25, design, TRUE)+ scale_color_manual(values = colors) + ggtitle("PCA of A3SS events PSI values (25% variance)")
p25_A3SS
ggsave(filename = file.path(glue(outdir, str_interp("PCA_rmatsPSI_A3SS.pdf"))),
       device = "pdf",
       plot = p25_A3SS, width = 250, height = 250,  units = "mm")


A5SS_psis_data <- PSI.mat[grepl("_A5SS_", rownames(PSI.mat)), ]
psis_df_A5SS_25 <- variance_25_function(A5SS_psis_data)
p25_A5SS <- PCA_function(psis_df_A5SS_25, design, TRUE)+ scale_color_manual(values = colors) + ggtitle("PCA of A5SS events PSI values (25% variance)")
p25_A5SS
ggsave(filename = file.path(glue(outdir, str_interp("PCA_rmatsPSI_A5SS.pdf"))),
       device = "pdf",
       plot = p25_A5SS, width = 250, height = 250,  units = "mm")


pca_combined <- (
  (p25 | p25_SE) /
    (p25_MXE | p25_RI) /
    (p25_A3SS | p25_A5SS)
) +
  plot_layout(guides = "collect") +
  plot_annotation(
    title = "PCA de valores PSI (25% de varianza)"
  ) &
  theme(
    legend.position = "bottom",
    legend.direction = "horizontal",
    legend.title = element_blank(),
    plot.title = element_text(hjust = 0.5, size = 16),
    plot.margin = margin(8, 8, 8, 8),
    axis.title = element_text(size = 11),
    axis.text = element_text(size = 9)
  )

pca_combined

ggsave(
  filename = file.path(outdir, "PCA_rmatsPSI_combined.pdf"),
  plot = pca_combined,
  device = "pdf",
  width = 340,
  height = 420,
  units = "mm",
  limitsize = FALSE
)

event_types <- c("SE", "MXE", "RI", "A3SS", "A5SS")
event_counts <- c(
  dim(SE_psis_data)[1],
  dim(MXE_psis_data)[1],
  dim(RI_psis_data)[1],
  dim(A3SS_psis_data)[1],
  dim(A5SS_psis_data)[1]
)

# Crear un gráfico de pastel
pie(
  event_counts,
  labels = paste(event_types, "(", event_counts, ")", sep = ""),
  main = "Distribución de Eventos por Tipo",
  col = c("skyblue", "orange", "lightgreen")
)


