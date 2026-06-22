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

pp247 <- read.table("PCF_247_Parent.Maxi_SNPs.frq.final", header = F)
bp386 <- read.table("BSF_386_Parent.Maxi_SNPs.frq.final", header = F)
pp927 <- read.table("PCF_927_Parent.Maxi_SNPs.frq.final", header = F)

base_col <- function(baselist) {
  mylist = c()
  for(base in baselist) {
    if(base == 1) {
      mylist = c(mylist, "blue") 
    }
    else if(base == 2) {
      mylist = c(mylist, "red") 
    }
    else if(base == 3) {
      mylist = c(mylist, "orange")
    }
    else if(base == 4) {
      mylist = c(mylist, "green") 
    }
  }
  return(mylist)
  
}

make_plot <- function(lab, db) {
  ggplot() +
    scale_x_continuous(name="x", expand = c(0,0)) +
    scale_y_continuous(name="y", limits = c(0, 100), expand = c(0,0)) +
    ggtitle(lab) +
    theme_classic() +
    theme(plot.title = element_text(size = 10, hjust = 0.5)) +
    geom_rect(mapping=aes(xmin=0, xmax=16500, ymin=0, ymax=100),  fill = "white", color="black", size = 0.5, alpha=1) +
    geom_segment(data=db, aes(x = V2, y = 0, xend = V2, yend = (V4 * 100), col = base_col(V3)), show.legend = TRUE, inherit.aes = FALSE) +
    scale_color_manual(values=c('blue', 'green', 'orange', 'red'), labels = c('A', 'T', 'C', 'G')) +
    guides(color=guide_legend("Alt Base")) + 
    theme(axis.title.x = element_blank()) + 
    theme(axis.title.y = element_blank())
}

plt1 <- make_plot("Tbg386", bp386)
plt2 <- make_plot("Tbb247", pp247)
plt3 <- make_plot("Tbb927", pp927)

myplot <- ggarrange(plt1, plt2, plt3,
                    common.legend = TRUE, legend="right",
                    ncol = 1, nrow = 3)
maxicircle_snps <- annotate_figure(myplot,
                           bottom = text_grob("Location against EATRO1125 Reference maxicircle", 
                                              face = "italic"),
                           left = text_grob("% frequency of SNP", rot = 90, face = "italic")
)

maxicircle_snps

df <- read.csv("Tb_Maxi_SNP_dataframe.csv", header = TRUE, row.names = 1)
df.active <- df[,-1]
wl.pca <- prcomp(df.active)
groups <- as.factor(df$type)
tb_maxi_pca <- fviz_pca_ind(wl.pca,
             habillage = df$type,
             palette = c("green", "salmon", "gold", "magenta", "cyan"),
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
tb_maxi_legend <- fviz_pca_ind(wl.pca,
             habillage = df$type,
             palette = c("green", "salmon", "gold", "magenta", "cyan"),
             legend.title = "Groups",
             label="none",
             addEllipses = FALSE, 
             repel = TRUE,     # Avoid text overlapping
             invisible = "quali",
             legend = "bottom"
)

legend_pca <- get_legend(tb_maxi_legend + theme(legend.position="bottom"))

maxi_snp_pca <- plot_grid( maxicircle_snps,
                           tb_maxi_pca,
                           legend_pca,
                           labels = c("A", "B", ""),
                           nrow = 3, 
                           ncol = 1, 
                           rel_heights = c(1, 1, 0.2)
)
maxi_snp_pca

df.locs <- read.csv('Mini_locs_with_gRNAs.csv', row.names = 1)
df.len <- read.table("mini_origin.txt", sep = '\t', col.names = c("mO", "Origin", "Length"))
df.num <- read.csv("bar_chart_numbers.txt", header = FALSE, col.names = c("sample", "type", "minicircles"))
cpam.locs <- c('red', 'brown', 'green', 'deepskyblue1', 'deepskyblue4', 'pink')
names(cpam.locs) <- c('CSB1', 'CSB2', 'CSB3', 'Forward repeat', 'Reverse repeat', 'gRNA')
cpam.len <- c("orange", "magenta", "deepskyblue", "green", "red3", "grey", "black")
names(cpam.len) <- c('Tbb247', 'Tbb927', 'Tbg386', 'Xg386', 'Xb927', 'Shared')

All_types <- c('Tbb247', 'Tbb927', 'Tbg386', 'Xg386', 'Xb927', 'Shared')
make_len_plot <- function(df) {
  temp_plt <- ggplot(df, aes(x = sample, y = len, fill = type)) +
    geom_point(size = 1) +
    geom_violin(trim=FALSE) +
    scale_fill_manual(values = cpam.len, name = "") + 
    theme_minimal() +
    theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
    labs(x = "", y = "Minicircle length (bp)") +
    theme(plot.margin=unit(c(0.2,0.2,0.2,1.5),"cm")) +
    stat_compare_means(method = "anova", label.x="Tbg386")
  
}
make_num_plot <- function(df) {
  temp_plt <- ggplot(df, aes(x = sample, fill = ori)) +
    scale_fill_manual(values = cpam.len, name = "") + 
    geom_bar(stat = 'count', col = 'black') + 
    theme_minimal() +
    theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
    labs(x = "", y = "Number of minicircle classes") + 
    theme(plot.margin=unit(c(0.2,0.2,0.2,1.5),"cm"))# +
    #guides(fill = guide_legend(nrow = 2))
  
}
tb <- read.table('Tbmating_length_table.txt', col.names = c('sample', 'type', 'mini', 'len', 'ori'))
tb$sample <- factor(tb$sample, levels = c('Tbb247', 'Tbg386', 'Tbb927', 'H196', 'H34', 'H384', 'H387', 'H71', 'H89', 'H92'))
tb$type <- factor(tb$type, levels = c('Tbb247', 'Tbb927', 'Tbg386', 'Xg386', 'Xb927'))
tb$ori <- factor(tb$ori, levels = c('Tbb247', 'Tbb927', 'Tbg386', 'Xg386', 'Xb927', 'Shared'))

tb_len <- make_len_plot(tb) 
tb_num <- make_num_plot(tb)

group_mean<- aggregate(x= tb$len,
                       # Specify group indicator
                       by = list(tb$sample),      
                       # Specify function (i.e. mean)
                       FUN = mean)
group_mean

num_and_len <- plot_grid(tb_num, tb_len, 
                         nrow = 2,
                         ncol = 1, 
                         labels = c("D", "E")
                         )

#plot 1 Minicircle locs 
max.len <- as.integer(max(df.locs$len, na.rm=T))
mini.no <- nrow(df.locs)
#png("Minicircle_features.png", width=5*ppi, height=6*ppi, res=ppi)
#plt1 <- ggplot(df, aes(y = len))
minicircle_structure <-  ggplot() +
  scale_x_continuous(name="Minicircle class", expand = c(0,0), breaks = c(1, 250, 500, 750, 1000, 1248)) +
  scale_y_continuous(name="Distance from CSB1 (nt)", expand = c(0,0), breaks = c(1, 100, 200, 300, 400, 500, 600, 700, 800, 900, 1000, 1100, 1200, 1300)) +
  #theme(plot.title = element_text(size = 10, hjust = 0.5)) +
  geom_rect(mapping=aes(xmin=0, xmax=mini.no, ymin=0, ymax=max.len),  fill = "white", color="black", size = 0.5, alpha=1) +
  geom_segment(data=df.locs, aes(x = mini_num, y = len, xend = mini_num, yend = max.len), show.legend = FALSE, alpha = 0.1, color = 'grey') +  
  geom_segment(data=df.locs, aes(x = mini_num, y = (len - 1), xend = mini_num, yend = len), show.legend = FALSE, alpha = 0.1, color = 'black') +  
  geom_segment(data=df.locs, aes(x = mini_num, y = s, xend = mini_num, yend = csb1, col = 'CSB1'), show.legend = TRUE) +
  geom_segment(data=df.locs, aes(x = mini_num, y = csb2s, xend = mini_num, yend = csb2e, col = 'CSB2'), show.legend = TRUE) +
  geom_segment(data=df.locs, aes(x = mini_num, y = csb3s, xend = mini_num, yend = csb3e, col = 'CSB3'), show.legend = TRUE) +
  geom_segment(data=df.locs, aes(x = mini_num, y = gs1, xend = mini_num, yend = ge1, col = 'gRNA'), show.legend = TRUE) +
  geom_segment(data=df.locs, aes(x = mini_num, y = gs2, xend = mini_num, yend = ge2, col = 'gRNA'), show.legend = TRUE) +
  geom_segment(data=df.locs, aes(x = mini_num, y = gs3, xend = mini_num, yend = ge3, col = 'gRNA'), show.legend = TRUE) +
  geom_segment(data=df.locs, aes(x = mini_num, y = gs4, xend = mini_num, yend = ge4, col = 'gRNA'), show.legend = TRUE) +
  geom_segment(data=df.locs, aes(x = mini_num, y = gs5, xend = mini_num, yend = ge5, col = 'gRNA'), show.legend = TRUE) +
  geom_segment(data=df.locs, aes(x = mini_num, y = fwd_s1, xend = mini_num, yend = fwd_e1, col = 'Forward repeat'), show.legend = TRUE) +
  geom_segment(data=df.locs, aes(x = mini_num, y = fwd_s2, xend = mini_num, yend = fwd_e2, col = 'Forward repeat'), show.legend = TRUE) +
  geom_segment(data=df.locs, aes(x = mini_num, y = fwd_s3, xend = mini_num, yend = fwd_e3, col = 'Forward repeat'), show.legend = TRUE) +
  geom_segment(data=df.locs, aes(x = mini_num, y = fwd_s4, xend = mini_num, yend = fwd_e4, col = 'Forward repeat'), show.legend = TRUE) +
  geom_segment(data=df.locs, aes(x = mini_num, y = rev_s1, xend = mini_num, yend = rev_e1, col = 'Reverse repeat'), show.legend = TRUE) +
  geom_segment(data=df.locs, aes(x = mini_num, y = rev_s2, xend = mini_num, yend = rev_e2, col = 'Reverse repeat'), show.legend = TRUE) +
  geom_segment(data=df.locs, aes(x = mini_num, y = rev_s3, xend = mini_num, yend = rev_e3, col = 'Reverse repeat'), show.legend = TRUE) +
  geom_segment(data=df.locs, aes(x = mini_num, y = rev_s4, xend = mini_num, yend = rev_e4, col = 'Reverse repeat'), show.legend = TRUE) +
  scale_color_manual(values = cpam.locs, name = "") +
  theme(legend.position = "bottom")

top_panel = plot_grid(
  maxi_snp_pca, 
  minicircle_structure, 
  num_and_len, 
  nrow = 1, 
  ncol = 3, 
  labels = c("", "C", "")
)

p1b <- read.table('BSF_247_Parent.mO_copynumber', col.names = c('mO','Tbb247_BSF'))
p1p <- read.table('PCF_247_Parent.mO_copynumber', col.names = c('mO','Tbb247_PCF'))
p2p <- read.table('PCF_927_Parent.mO_copynumber', col.names = c('mO','Tbb927_PCF'))
p3b <- read.table('BSF_386_Parent.mO_copynumber', col.names = c('mO','Tbg386_BSF'))
p3p <- read.table('PCF_386_Parent.mO_copynumber', col.names = c('mO','Tbg386_PCF'))
h34 <- read.table('BSF_H34.mO_copynumber', col.names = c('mO','H34'))
h196 <- read.table('BSF_H196.mO_copynumber', col.names = c('mO','H196'))
#h89 <- read.table('BSF_H89.mO_copynumber', col.names = c('mO','H89_BSF'))
h89 <- read.table('BSF_H89.mO_copynumber', col.names = c('mO','H89'))
h92 <- read.table('BSF_H92.mO_copynumber', col.names = c('mO','H92'))
h384 <- read.table('PCF_H384.mO_copynumber', col.names = c('mO','H384'))
h387 <- read.table('PCF_H387.mO_copynumber', col.names = c('mO','H387'))
h71 <- read.table('PCF_H71.mO_copynumber', col.names = c('mO','H71'))
h87 <- read.table('PCF_H87.mO_copynumber', col.names = c('mO','H89_PCF'))
origin <- read.table('mini_origin.txt', col.names = c('mO', 'origin', 'len'))
ori_db <- origin[,c(1,2)]
pmc1 <- Reduce(function(x,y) merge(x = x, y = y, by = 'mO', all = TRUE), list(p1b, p1p, p3b, p3p, h34, h196, h384, h387,h71,h89,h92,h87,ori_db))
pmc2 <- Reduce(function(x,y) merge(x = x, y = y, by = 'mO', all = TRUE), list(h89, h87))
# turn all NA values to 0s for each cross 
pmc1[is.na(pmc1)] = 0
pmc2[is.na(pmc2)] = 0

cpam.ori <- c("orange", "magenta", "deepskyblue", "grey", "black")
names(cpam.ori) <- c('Tbb247', 'Tbb927', 'Tbg386', 'Hybrid_only', 'Shared')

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
  df_for_graph$origin <- factor(df_for_graph$origin, levels = c('Tbb247', 'Tbb927', 'Tbg386', 'Hybrid_only', 'Shared'))
  df_for_stat_lines <- filter(df_for_graph, origin %in%  c('Tbb247', 'Tbb927', 'Tbg386'))
  df_for_stat_lines$origin <- factor(df_for_stat_lines$origin, levels = c('Tbb247', 'Tbb927', 'Tbg386'))
  temp_plt <- ggplot(df_for_graph, aes(x=Hybrid1, y=Hybrid2, col= origin, fill = origin)) +
    geom_point(size=2, shape=21, color = 'black') +
    guides(fill = guide_legend(ncol = 1)) +
    scale_color_manual(values=cpam.ori, name = "", drop = FALSE) +
    scale_fill_manual(values=cpam.ori, name = "", drop = FALSE) +
    xlab(hybrid1) + ylab(hybrid2) +
    #stat_cor(label.x.npc = "center", show.legend = FALSE) + 
    theme_minimal() +
    #stat_cor(label.x.npc = "left", show.legend = FALSE) + 
    stat_cor(inherit.aes = FALSE, data = df_for_stat_lines, aes(x=Hybrid1, y=Hybrid2, col= origin), label.x.npc = "center", show.legend = FALSE) +
    #geom_smooth(method='lm', formula= y~x)
    geom_smooth(method = "lm", formula = "y ~ x", color = "black",
                inherit.aes = FALSE, data = df_for_stat_lines, aes(x=Hybrid1, y=Hybrid2, col= origin, fill = origin))
}

make_plot_compare_hybrids_nolegend <- function(df, hybrid1, hybrid2) {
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
  df_for_graph$origin <- factor(df_for_graph$origin, levels = c('Tbb247', 'Tbb927', 'Tbg386', 'Hybrid_only', 'Shared'))
  df_for_stat_lines <- filter(df_for_graph, origin %in%  c('Tbb247', 'Tbb927', 'Tbg386'))
  df_for_stat_lines$origin <- factor(df_for_stat_lines$origin, levels = c('Tbb247', 'Tbb927', 'Tbg386'))
  temp_plt <- ggplot(df_for_graph, aes(x=Hybrid1, y=Hybrid2, col= origin, fill = origin)) +
    geom_point(size=2, shape=21, color = 'black') +
    guides(fill = guide_legend(ncol = 1)) +
    xlab(hybrid1) + ylab(hybrid2) +
    #stat_cor(label.x.npc = "center", show.legend = FALSE) + 
    theme_minimal() +
    #stat_cor(label.x.npc = "left", show.legend = FALSE) + 
    stat_cor(inherit.aes = FALSE, data = df_for_stat_lines, aes(x=Hybrid1, y=Hybrid2, col= origin), label.x.npc = "center", show.legend = FALSE) +
    #geom_smooth(method='lm', formula= y~x)
    geom_smooth(method = "lm", formula = "y ~ x", color = "black",
                inherit.aes = FALSE, data = df_for_stat_lines, aes(x=Hybrid1, y=Hybrid2, col= origin, fill = origin), show.legend = FALSE) +
    scale_color_manual(values=c("Tbb247" = "orange", "Tbb927" = "magenta", "Tbg386" = "deepskyblue", "Hybrid_only" = "grey", "Shared" = "black"), name = "", drop = FALSE, guide = "none") +
    scale_fill_manual(values=c("Tbb247" = "orange", "Tbb927" = "magenta", "Tbg386" = "deepskyblue", "Hybrid_only" = "grey", "Shared" = "black"), name = "", drop = FALSE, guide = "none") +
    theme(legend.position = "none")
}

make_plot_compare_hybrids_2 <- function(df, hybrid1, hybrid2) {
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
  df_for_graph$origin <- factor(df_for_graph$origin, levels = c('Tbb247', 'Tbb927', 'Tbg386', 'Hybrid_only', 'Shared'))
  df_for_stat_lines <- filter(df_for_graph, origin %in%  c('Tbb247', 'Tbb927'))
  df_for_stat_lines$origin <- factor(df_for_stat_lines$origin, levels = c('Tbb247', 'Tbb927', 'Tbg386'))
  temp_plt <- ggplot(df_for_graph, aes(x=Hybrid1, y=Hybrid2, col= origin, fill = origin)) +
    geom_point(size=2, shape=21, color = 'black') +
    guides(fill = guide_legend(ncol = 1)) +
    xlab(hybrid1) + ylab(hybrid2) +
    #stat_cor(label.x.npc = "center", show.legend = FALSE) + 
    theme_minimal() +
    #stat_cor(label.x.npc = "left", show.legend = FALSE) + 
    stat_cor(inherit.aes = FALSE, data = df_for_stat_lines, aes(x=Hybrid1, y=Hybrid2, col= origin), label.x.npc = "center", show.legend = FALSE) +
    #geom_smooth(method='lm', formula= y~x)
    geom_smooth(method = "lm", formula = "y ~ x", color = "black",
                inherit.aes = FALSE, data = df_for_stat_lines, aes(x=Hybrid1, y=Hybrid2, col= origin, fill = origin), show.legend = FALSE) +
    scale_color_manual(values=c("Tbb247" = "orange", "Tbb927" = "magenta", "Tbg386" = "deepskyblue", "Hybrid_only" = "grey", "Shared" = "black"), name = "", drop = FALSE) +
    scale_fill_manual(values=c("Tbb247" = "orange", "Tbb927" = "magenta", "Tbg386" = "deepskyblue", "Hybrid_only" = "grey", "Shared" = "black"), name = "", drop = FALSE) 
}
copyplot1 <- make_plot_compare_hybrids_nolegend(pmc1, 'H196', 'H34') # two Xg386
copyplot2 <- make_plot_compare_hybrids_nolegend(pmc1, 'H89', 'H92') # two Xb927
copyplot3 <- make_plot_compare_hybrids_2(pmc1, 'H34', 'H92') # one Xg386 x one Xb927

copyplotlegend <- get_legend(copyplot3)

rm_legend <- function(p){p + theme(legend.position = "none")}
copyplot1 <- copyplot1 + theme(legend.position = "none")
copyplot2 <- rm_legend(copyplot2)
bottom_panel <- ggarrange(copyplot1, copyplot2, copyplot3,
                          common.legend = FALSE, 
                          labels = c("F", "G", "H", ""),
                          ncol = 3, nrow = 1, widths = c(0.3, 0.3, 0.4)) 

bottom_panel

Final_figure <- plot_grid(top_panel, bottom_panel, nrow = 2, ncol = 1, rel_heights = c(2, 1))
Final_figure
