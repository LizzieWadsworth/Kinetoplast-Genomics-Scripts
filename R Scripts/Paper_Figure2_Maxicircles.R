library(ggplot2)
library(ggpubr)
library(factoextra)
library(dplyr)
library(cowplot)
library(gt)
library(flextable)

# Maxicircle types graph 
maxi_types <- read.csv("Sandfly_all_maxicircle_types.csv")

maxi_types[,2:3] %>%
  gt(rowname_col = "Hybrid") |> 
  tab_row_group(
    label = "FV1 x LV39", 
    rows = matches("^fl")
  ) |>
  tab_row_group(
    label = "FV1 x LLM320", 
    rows = matches("^Lim")
  ) |>
  tab_row_group(
    label = "FV1 x L747", 
    rows = matches("^LMA")
  ) |>
  tab_row_group(
    label = "FV1 x Kub", 
    rows = matches("^Km")
  ) |>
  tab_row_group(
    label = "Kub x L747", 
    rows = matches("^KL")
  ) |>
  row_group_order(groups = c("FV1 x LV39", "FV1 x LLM320","FV1 x L747", "FV1 x Kub", "Kub x L747"))
  
myft <- flextable(maxi_types)
myft <- set_header_labels(myft, Maxicircle.type = "Maxicircle type")
myft <- merge_v(myft,j = ~ Cross)
myft <- theme_box(myft)
myft

# Flat SNP graph 
#read in SNPs
sl <- read.table("L747_HYG.filtered.SNPs", header = F)
fv1 <- read.table("FV1.filtered.SNPs", header = F)
llm <- read.table("LLM320.filtered.SNPs", header = F)
lv <- read.table("LV39.filtered.SNPs", header = F)
kub <- read.table("LtKub.filtered.SNPs", header = F)

cpam <- c('blue', 'green', 'orange', 'red')
names(cpam) <- c('A', 'T', 'C', 'G')

make_plot <- function(lab, db) {
  newdb <- db%>% filter(V1 %in% (3000:4000))
  
  ggplot() +
    scale_x_continuous(name="x", expand = c(0,0)) +
    scale_y_continuous(name="y", limits = c(0, 100), expand = c(0,0)) +
    ggtitle(lab) +
    theme_classic() +
    theme(plot.title = element_text(size = 10, hjust = 0.5)) +
    geom_segment(data=newdb, aes(x = V1, y = 0, xend = V1, yend = (V3 * 100), col = V2), show.legend = TRUE, inherit.aes = FALSE) +
    geom_rect(mapping=aes(xmin=3000, xmax=4000, ymin=0, ymax=100), fill = alpha("white",0), color="black", size = 0.5) +
    scale_color_manual(values=cpam) +
    guides(color=guide_legend("Alt Base")) + 
    theme(axis.title.x = element_blank()) + 
    theme(axis.title.y = element_blank())
}

plt1 <- make_plot("L747", sl)
plt2 <- make_plot("FV1", fv1)
plt3 <- make_plot("LLM320", llm)
plt4 <- make_plot("LV39", lv)
plt5 <- make_plot("Kub", kub)

myplot <- ggarrange(plt2, plt4, plt3, plt1, plt5,
                    common.legend = TRUE, legend="right",
                    ncol = 1, nrow = 5)
parent_maxi_snp_graphs <- annotate_figure(myplot,
                           bottom = text_grob("Location against Leishmania tropica reference maxicircle", 
                                              face = "italic"),
                           left = text_grob("% frequency of SNP", rot = 90, face = "italic")
)
parent_maxi_snp_graphs

cpam <- c( "darkorange", "red", "blue4", "violetred4", "darkgreen", "red4", "green",
           "turquoise", "deeppink1", "tan4", "purple")
#"darkorange" FV1 ### "red" LLM320 ### "blue4" L747 ### "violetred4" MA37 ###
#"darkgreen", LV39 ### "red4" Kub ### "green" LimH ### "turquoise", LMA ###
#"deeppink1",KM ### "tan4", fl ### "purple" KL ###)
names(cpam) <- c('FV1', 'LLM320', 'L747', 'MA37', 'LV39', 'Kub', 'Hybrid:FV1xLLM320', 'Hybrid:L747xFV1', 
                 'Hybrid:KubxFV1', 'Hybrid:FV1xLV39', 'Hybrid:KubxL747')
df <- read.csv("Paper_Maxi_SNP_dataframe_2.csv", header = TRUE, row.names = 1)

# Function to generate the PCA for any cross
generate_PCA <- function(target){
  target_df <- filter(df, type %in% target)  # filter by type 
  target_df_active <- target_df[,-1]
  wl.pca <- prcomp(target_df_active)
  groups <- as.factor(target_df$type)
  #ppi <- 300
  #png("Lim_PCA_Maxicircles.png", width=12*ppi, height=6*ppi, res=ppi)
  target_graph <- fviz_pca_ind(wl.pca,
                        habillage = target_df$type,
                        palette = cpam,
                        #legend.title = "Groups",
                        label="ind",
                        addEllipses = FALSE, 
                        repel = TRUE,     # Avoid text overlapping
                        invisible = "quali", 
                        legend = "none",
                        pointshape = 16, 
                        labelsize = 3, 
                        font.x = c(10,"plain","black"),
                        font.y = c(10,"plain","black"), 
                        title = target[3], 
                        geom = c("point", "text")
  ) +xlim(-3, 3)
  return(target_graph)
}


# Generate the PCA for each cross
# Hybrid:L747xFV1
target <- c("FV1", "L747", "Hybrid:L747xFV1")
LF_pca <- generate_PCA(target)
LF_pca

# Hybrid:KubxL747
target <- c("Kub", "L747", "Hybrid:KubxL747")
KL_pca <- generate_PCA(target)
KL_pca

# Hybrid:KubxFV1
target <- c("Kub", "FV1", "Hybrid:KubxFV1")
KF_pca <- generate_PCA(target)
KF_pca

# Hybrid:FV1xLLM320
target <- c("FV1", "LLM320", "Hybrid:FV1xLLM320")
LIM_pca <- generate_PCA(target)
LIM_pca

# Hybrid:Hybrid:FV1xLV39
target <- c("FV1", "LV39", "Hybrid:FV1xLV39")
FL_pca <- generate_PCA(target)
FL_pca

# All maxicircle SNP - just for legend 
# All maxicircle SNPs
df_one_example <- df[-4,]
df.active <- df_one_example[,-1]
df.look <- df_one_example[c(1, 44),]
wl.pca <- prcomp(df.active)
groups <- as.factor(df_one_example$type)
# graph to use
all_maxi_pca <- fviz_pca_ind(wl.pca,
             habillage = groups,
             geom = "point",
             palette = cpam,
             legend.title = "Strains",
             label="ind",
             addEllipses = FALSE, 
             repel = TRUE,     # Avoid text overlapping
             invisible = "quali", 
             pointshape = 16
) 
all_maxi_pca

legend_pca <- get_legend(all_maxi_pca + theme(legend.position="right"))

prow <- plot_grid( LF_pca,
                   KL_pca,
                   KF_pca,
                   align = 'vh',
                   labels = c("A", "B", "C"),
                   hjust = -1,
                   nrow = 3
)
p <- plot_grid(prow, legend_pca, nrow = 1, ncol = 2)
p



myft <- flextable(maxi_types)
myft <- set_header_labels(myft, Maxicircle.type = "Maxicircle type")
myft <- merge_v(myft,j = ~ Cross)
myft <- theme_box(myft)
myft

grob_ft <- gen_grob(myft, scaling="full")

p_table <- plot_grid(parent_maxi_snp_graphs, NULL, grob_ft, nrow = 1, ncol = 3, labels = c("A", "B", ""), rel_widths = c(1, 0.05, 1))
p_table

pall <-  plot_grid(LF_pca,
                   KL_pca,
                   KF_pca, 
                   FL_pca, 
                   LIM_pca,
                   legend_pca,
                   nrow = 3,
                   ncol = 2, 
                   labels = c("B", "C", "D", "E", "F", "G"))

pall

pone <-  plot_grid(parent_maxi_snp_graphs,
                   KL_pca, 
                   nrow = 2,
                   ncol = 1, 
                   labels = c("A", "B"), 
                   rel_heights = c(3, 1)
)

pone

ptwo <- plot_grid(LIM_pca,
                  LF_pca,
                  FL_pca,
                  KF_pca, 
                  nrow = 4,
                  ncol = 1, 
                  labels = c("C", "D", "E", "F"))

ptwo

pthree <- plot_grid(pone, 
                    ptwo, 
                    legend_pca, 
                    nrow = 1, 
                    ncol = 3,
                    rel_widths = c(1, 1, 0.3))

pthree
# Export image with dimensions 1200x1200

