library(ggplot2)
library(ggpubr)
library(factoextra)
library(dplyr)
library(cowplot)
library(corrplot)
library(tidyr)
library(GGally)

cpam <- c('blue', 'green', 'orange', 'red')
names(cpam) <- c('A', 'T', 'C', 'G')

make_plot <- function(lab, db) {
  x_window_left <- 9000
  x_window_right <- 10000
  newdb <- db%>% filter(V1 %in% (x_window_left:x_window_right))
  
  ggplot() +
    scale_x_continuous(name="x", expand = c(0,0)) +
    scale_y_continuous(name="y", limits = c(0, 100), expand = c(0,0)) +
    ggtitle(lab) +
    theme_classic() +
    theme(plot.title = element_text(size = 10, hjust = 0.5)) +
    geom_segment(data=newdb, aes(x = V1, y = 0, xend = V1, yend = (V3 * 100), col = V2), show.legend = TRUE, inherit.aes = FALSE) +
    geom_rect(mapping=aes(xmin=x_window_left, xmax=x_window_right, ymin=0, ymax=100), fill = alpha("white",0), color="black", size = 0.5) +
    scale_color_manual(values=cpam) +
    guides(color=guide_legend("Alt Base")) + 
    theme(axis.title.x = element_blank()) + 
    theme(axis.title.y = element_blank())
}
####### Maxicircle SNP graphs ############
dm20 <- read.table("DM20.SNPs", header = F)
dm259 <- read.table("DM259.SNPs", header = F)
jpcm5 <- read.table("JPCM5.SNPs", header = F)
plt1 <- make_plot("DM20", dm20)
plt2 <- make_plot("DM259", dm259)
plt3 <- make_plot("JPCM5", jpcm5)

myplot <- ggarrange(plt3, plt1, plt2,
                    common.legend = TRUE, legend="right",
                    ncol = 1, nrow = 3)
parent_maxi_snp_graphs <- annotate_figure(myplot,
                                          bottom = text_grob("Location against Leishmania donovani\nreference maxicircle", 
                                                             face = "italic"),
                                          left = text_grob("% frequency of SNP", rot = 90, face = "italic")
)
parent_maxi_snp_graphs

########### Maxicircle PCA ###################
cpam <- c("blue", "yellow4", "black", "red", "green4", "grey50")
names(cpam) <- c('Parent_A', 'Parent_B', 'Shared', 'Hybrid', 'DM481', 'Outgroup')
All_types <- c('Parent_A', 'Parent_B', 'Hybrid', 'DM481', 'Outgroup')
df <- read.csv("Wild_Maxi_SNP_dataframe.csv", header = TRUE, row.names = 1)
df$type <- factor(df$type, levels = c('Parent_A', 'Parent_B', 'Hybrid', 'DM481', 'Outgroup'))

df.active <- df[,-1]
df_parent.a <- df[c(1:3, 8:12),]
df_parent.b <- df[4:7,]
wl.pca <- prcomp(df.active)
groups <- as.factor(df$type)
# graph to use
wild_maxi_snp <- fviz_pca_ind(wl.pca,
                            habillage = df$type,
                            palette = cpam,
                            #legend.title = "Groups",
                            label="ind",
                            addEllipses = FALSE, 
                            repel = TRUE,     # Avoid text overlapping
                            invisible = "quali",
                            font.x = c(10,"plain","black"),
                            font.y = c(10,"plain","black"), 
                            legend = "none",
                            title = "", 
                            axes.linetype=NA
) 

wild_maxi_snp

# pca without text to generate legend
wild_pca_justpoint <- fviz_pca_ind(wl.pca,
                                 habillage = df$type,
                                 palette = cpam,
                                 legend.title = "Strains",
                                 label="ind",
                                 addEllipses = FALSE, 
                                 repel = TRUE,     # Avoid text overlapping
                                 invisible = "quali",
                                 font.x = c(10,"plain","black"),
                                 font.y = c(10,"plain","black"), 
                                 geom = c("point"), 
                                 #pointshape = 16, 
                                 legend = "bottom"
) 

wild_pca_justpoint

legend_pca <- get_legend(wild_pca_justpoint + theme(legend.position="bottom"))

cpam.locs <- c('red', 'brown', 'green', 'blue', 'purple', 'pink')
names(cpam.locs) <- c('CSB1', 'CSB2', 'CSB3', 'Forward repeat', 'Reverse repeat', 'gRNA')
cpam.len <- c("blue", "yellow", "black", "red", "green", "grey")
names(cpam.len) <- c('Parent_A', 'Parent_B', 'Shared', 'Hybrid', 'DM481', 'Outgroup')

df.locs <- read.csv('Wild_Mini_locations.csv', row.names = 1)
df.grnas <- read.table('gRNA_locations.txt', col.names = c('mO','mini_num', 'mRNA', 'gs1', 'ge1'), header = F)

max.len <- as.integer(max(df.locs$len, na.rm=T))
mini.no <- nrow(df.locs)
minicircle_structure <-  ggplot() +
  scale_x_continuous(name="Minicircle class", expand = c(0,0), breaks = c(1, 50, 100, 150, 200, 250, 300, 332)) +
  scale_y_continuous(name="Distance from CSB1 (nt)", expand = c(0,0), breaks = c(1, 100, 200, 300, 400, 500, 600, 700, 800, 900, 1000)) +
  geom_rect(mapping=aes(xmin=0, xmax=mini.no, ymin=0, ymax=max.len),  fill = "white", color="black", size = 0.5, alpha=1) +
  geom_segment(data=df.locs, aes(x = mini_num, y = len, xend = mini_num, yend = max.len), show.legend = FALSE, alpha = 0.25, color = 'grey') +  
  geom_segment(data=df.locs, aes(x = mini_num, y = len, xend = mini_num, yend = (len+1)), show.legend = FALSE, alpha = 0.25, color = 'black') +  
  geom_segment(data=df.locs, aes(x = mini_num, y = s, xend = mini_num, yend = csb1, col = 'CSB1'), show.legend = TRUE) +
  geom_segment(data=df.locs, aes(x = mini_num, y = csb2s, xend = mini_num, yend = csb2e, col = 'CSB2'), show.legend = TRUE) +
  geom_segment(data=df.locs, aes(x = mini_num, y = csb3s, xend = mini_num, yend = csb3e, col = 'CSB3'), show.legend = TRUE) +
  geom_segment(data=df.grnas, aes(x = mini_num, y = gs1, xend = mini_num, yend = ge1, col = 'gRNA'), show.legend = TRUE) +
  scale_color_manual(values = cpam.locs, name = "") +
  theme(legend.position = "bottom")

minicircle_structure

make_len_plot <- function(df, title) {
  temp_plt <- ggplot(df, aes(x = sample, y = len, fill = type)) +
    geom_point(size = 1) +
    geom_violin(trim=FALSE) +
    scale_fill_manual(values = cpam.len, name = "") + 
    theme_minimal() +
    theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
    labs(x = "", y = "Minicircle length (bp)") +
    theme(plot.margin=unit(c(0.2,0.2,0.2,1),"cm")) + 
    stat_compare_means(method = "anova", label.y=855, label.x="DM297")
}
make_num_plot <- function(df, title) {
  temp_plt <- ggplot(df, aes(x = sample, fill = ori)) +
    scale_fill_manual(values = cpam.len, name = "") + 
    geom_bar(stat = 'count', col = 'black') + 
    theme_minimal() +
    theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
    labs(x = "", y = "Number of minicircle classes") + 
    theme(plot.margin=unit(c(0.2,0.2,0.2,1),"cm")) +
    guides(fill = guide_legend(ncol = 1))
  
}
lw <- read.table('Leish_wild_length_table.txt', col.names = c('sample', 'type', 'mini', 'len', 'ori'))
lw$sample <- factor(lw$sample, levels = c('DM20', 'DM297', 'LV9', 'DM256', 'DM257', 'DM259', 'DM559', 'DM19', 'DM295', 'DM299', 'DM62', 'DM481', 'JPCM5'))
lw$type <- factor(lw$type, levels = c('Parent_A', 'Parent_B', 'Hybrid', 'DM481', 'Outgroup'))
lw$ori <- factor(lw$ori, levels = c('Parent_A', 'Parent_B', 'Shared', 'Hybrid', 'DM481', 'Outgroup'))

lw_len <- make_len_plot(lw, 'Leish Wild') 
lw_num <- make_num_plot(lw, 'Leish Wild')


group_mean<- aggregate(x= lw$len,
                       # Specify group indicator
                       by = list(lw$sample),      
                       # Specify function (i.e. mean)
                       FUN = mean)
print(group_mean)

count(lw, "sample")

lw_no_outgroup <- subset(lw, sample != "JPCM5")
pairwise_t_test_result <- pairwise.t.test(lw_no_outgroup$len, lw_no_outgroup$sample, pool.sd = FALSE, p.adjust.method = "none")
pairwise_t_test_result
res_aov <- aov(len ~ sample, data = lw_no_outgroup)

oneway.test(len ~ sample, data = lw)

############## Copynumber graphs ###########
cpam.ori <- c("blue", "yellow3", "black", "red", "green", "grey")
names(cpam.ori) <- c('Parent_A', 'Parent_B', 'Shared', 'Hybrid', 'DM481', 'Outgroup')
CopyDf <- read.csv('Leish_wild_copynumber_table_all_samples.csv', row.names = 1)

make_plot_compare_hybrids <- function(df, hybrid1, hybrid2) {
  temp_df <- df[,c(hybrid1, hybrid2, "origin")] 
  #temp_df[,1:2] <- lapply(temp_df[,1:2], function(x) ifelse(x<0.1, 0.0, x))
  temp_df2 <- temp_df[,1:2]
  remove_0s <- temp_df[rowSums(temp_df2) > 0.1, ]
  df_for_graph <- as.data.frame(lapply(remove_0s, unlist))
  total_minis_H1 <- sum(df_for_graph[,hybrid1])
  total_minis_H2 <- sum(df_for_graph[,hybrid2])
  df_for_graph$Hybrid1 <- (df_for_graph[,hybrid1] / total_minis_H1) * 10000
  df_for_graph$Hybrid2 <- (df_for_graph[,hybrid2] / total_minis_H2) * 10000
  #df_for_graph$Hybrid1 <- df_for_graph[,hybrid1] 
  #df_for_graph$Hybrid2 <- df_for_graph[,hybrid2]
  df_for_graph$origin <- factor(df_for_graph$origin, levels = c('Parent_A', 'Parent_B', 'Shared', 'Hybrid', 'DM481', 'Outgroup'))
  temp_plt <- ggplot(df_for_graph, aes(x=Hybrid1, y=Hybrid2, col= origin, fill = origin)) +
    geom_point(size=2, shape=21, color = 'black') +
    guides(fill = guide_legend(ncol = 1)) +
    scale_color_manual(values=cpam.ori, name = "", drop = FALSE) +
    scale_fill_manual(values=cpam.ori, name = "", drop = FALSE) +
    xlab(hybrid1) + ylab(hybrid2) +
    #stat_cor(label.x.npc = "center", show.legend = FALSE) + 
    theme_minimal() +
    stat_cor(inherit.aes = FALSE, data = df_for_graph, aes(x=Hybrid1, y=Hybrid2), label.x.npc = "center", show.legend = FALSE) +
    geom_smooth(method = "lm", formula = "y ~ x", color = "black",
                inherit.aes = FALSE, data = df_for_graph, aes(x=Hybrid1, y=Hybrid2))
}
copyplot1 <- make_plot_compare_hybrids(CopyDf, 'DM19', 'DM299') # two hybrids, not significant
copyplot2 <- make_plot_compare_hybrids(CopyDf, 'DM299', 'DM62') # same hybrid pre and post treatment
copyplot3 <- make_plot_compare_hybrids(CopyDf, 'DM259', 'DM559') # two parent B significant
copyplot4 <- make_plot_compare_hybrids(CopyDf, 'DM297', 'LV9') # two parent A not significant


# bring plots together 
maxi_snp_pca <- plot_grid( parent_maxi_snp_graphs,
                           wild_maxi_snp,
                           legend_pca,
                           labels = c("A", "B", ""),
                           nrow = 3, 
                           ncol = 1, 
                           rel_heights = c(1, 1, 0.2)
)
maxi_snp_pca

num_and_len <- plot_grid(lw_num,
                         lw_len, 
                         labels = c("D", "E"), 
                         nrow = 2, 
                         ncol = 1
  
)

top_panel <- plot_grid(maxi_snp_pca, minicircle_structure, num_and_len,
                       nrow = 1,
                       ncol = 3, 
                       labels = c("","C",""))


bottom_panel <- ggarrange(copyplot1, copyplot2, copyplot3,
                    common.legend = TRUE, legend="right", 
                    labels = c("F", "G", "H"),
                    ncol = 3, nrow = 1) 

Final_figure <- plot_grid(top_panel, bottom_panel, nrow = 2, ncol = 1, rel_heights = c(2, 1))
Final_figure
