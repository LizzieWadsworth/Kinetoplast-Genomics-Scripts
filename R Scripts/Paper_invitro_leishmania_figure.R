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

cpam.locs <- c('red', 'brown', 'green', 'blue', 'purple', 'pink2')
names(cpam.locs) <- c('CSB1', 'CSB2', 'CSB3', 'Forward repeat', 'Reverse repeat', 'gRNA')
cpam.len <- c('red3',"chartreuse3", "yellow2", "grey")
names(cpam.len) <- c('iL747', 'iMA37', 'iLMA', 'Shared')
cpam.num <- c('red3',"chartreuse3", "yellow2")
names(cpam.num) <- c('iL747', 'iMA37', 'iLMA')

il <- read.table("L747.filtered.SNPs", header = F)
im <- read.table("MA37.filtered.SNPs", header = F)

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
####### Maxicircle SNP graphs ############
plt1 <- make_plot("L747", il)
plt2 <- make_plot("MA37", im)

myplot <- ggarrange(plt1, plt2, 
                    common.legend = TRUE, legend="right",
                    ncol = 1, nrow = 2)
parent_maxi_snp_graphs <- annotate_figure(myplot,
                                          bottom = text_grob("Location against Leishmania tropica\nreference maxicircle", 
                                                             face = "italic"),
                                          left = text_grob("% frequency of SNP", rot = 90, face = "italic")
)
parent_maxi_snp_graphs

# Maxicircle SNP graph

cpam <- c('turquoise2',"green2", "darkorchid2")
names(cpam) <- c('L747', 'MA37', 'Hybrid:L747xMA37')
df <- read.csv("Maxi_SNP_dataframe.csv", header = TRUE, row.names = 1)
df$type <- factor(df$type, levels = c('L747', 'MA37', 'Hybrid:L747xMA37'))

df.active <- df[,-1]
wl.pca <- prcomp(df.active)
groups <- as.factor(df$type)
# graph to use
iv_maxi_snp <- fviz_pca_ind(wl.pca,
             habillage = df$type,
             palette = cpam,
             #legend.title = "Groups",
             label="ind",
             addEllipses = FALSE, 
             repel = TRUE,     # Avoid text overlapping
             invisible = "quali",
             font.x = c(10,"plain","black"),
             font.y = c(10,"plain","black"), 
             title = 'Hybrid:L747xMA37', 
             geom = c("point", "text"), 
             pointshape = 16, 
             legend = "none", 
             axes.linetype=NA
) + ylim(-0.1, 0.1) 

iv_maxi_snp 

# pca without text to generate legend
iv_pca_justpoint <- fviz_pca_ind(wl.pca,
                            habillage = df$type,
                            palette = cpam,
                            legend.title = "Strains",
                            label="ind",
                            addEllipses = FALSE, 
                            repel = TRUE,     # Avoid text overlapping
                            invisible = "quali",
                            font.x = c(10,"plain","black"),
                            font.y = c(10,"plain","black"), 
                            title = 'Hybrid:L747xMA37', 
                            geom = c("point"), 
                            pointshape = 16, 
                            legend = "bottom"
) 

iv_pca_justpoint

legend_pca <- get_legend(iv_pca_justpoint + theme(legend.position="bottom"))

pone <- plot_grid( parent_maxi_snp_graphs,
                   iv_maxi_snp,
                   legend_pca,
                   labels = c("A", "B", ""),
                   nrow = 3, 
                   ncol = 1, 
                   rel_heights = c(1, 1, 0.2)
)
pone

df1 <- read.csv('Invitro_Mini_locations.csv')
df2 <- read.table('Invitro_All_gRNA_locations.txt', col.names = c('mO','mini_num', 'mRNA', 'gs1', 'ge1'), header = F)
max.len <- as.integer(max(df1$len, na.rm=T))
mini.no <- nrow(df1)

minicircle_structure <-  ggplot() +
  scale_x_continuous(name="Minicircle class\n Sorted by length", expand = c(0,0), breaks = c(1, 75, 150, 206)) +
  scale_y_continuous(name="Distance from CSB1 (nt)", expand = c(0,0)) +
  #theme(plot.title = element_text(size = 10, hjust = 0.5)) +
  geom_rect(mapping=aes(xmin=0, xmax=mini.no, ymin=0, ymax=max.len),  fill = "white", color="black", size = 0.5, alpha=1) +
  geom_segment(data=df1, aes(x = mini_num, y = len, xend = mini_num, yend = max.len), show.legend = FALSE, alpha = 0.25, color = 'grey') +  
  geom_segment(data=df1, aes(x = mini_num, y = len, xend = mini_num, yend = len+1), show.legend = FALSE, alpha = 0.25, color = 'black') +  
  geom_segment(data=df1, aes(x = mini_num, y = s, xend = mini_num, yend = csb1, col = 'CSB1'), show.legend = TRUE) +
  geom_segment(data=df1, aes(x = mini_num, y = csb2s, xend = mini_num, yend = csb2e, col = 'CSB2'), show.legend = TRUE) +
  geom_segment(data=df1, aes(x = mini_num, y = csb3s, xend = mini_num, yend = csb3e, col = 'CSB3'), show.legend = TRUE) +
  #geom_segment(data=df3, aes(x = mini_num, y = start1, xend = mini_num, yend = end1, col = type), show.legend = TRUE) +
  geom_segment(data=df2, aes(x = mini_num, y = gs1, xend = mini_num, yend = ge1, col = 'gRNA'), show.legend = TRUE) +
  scale_color_manual(values = cpam.locs, name = "Feature") +
  theme(legend.position = "bottom")

minicircle_structure

# Graph for lengths

cpam.len <- c( "hotpink", "orange", "red4", "chartreuse4", "steelblue1", "darkblue", 
               'red2',"chartreuse2", "cyan", "plum1", "mediumorchid2", "mediumseagreen", "yellow2", "yellow3", "grey")
names(cpam.len) <- c('FV1', 'LLM320', 'sL747', 'sMA37', 'LV39', 'Kub', 'L747', 'MA37', 'FL', 'Lim', 'KL', 'KM', 'LMA', 'sLMA', 'Shared')
All_types <- c('FV1', 'LV39', 'LLM320',   'Kub', 'sL747', 'sMA37', 'L747', 'MA37',  
               'LMA',  'sLMA', 'KL', 'FL', 'Lim', 'KM')


make_len_plot <- function(df, title) {
  temp_plt <- ggplot(df, aes(x = sample, y = len, fill = type)) +
    geom_point(size = 1) +
    geom_violin(trim=FALSE) +
    scale_fill_manual(values = cpam.len, name = "") + 
    theme_minimal() +
    theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
    labs(x = "", y = "") +
    #ylim(780,920) +
    theme(plot.margin=unit(c(0.2,0.2,0.2,1),"cm")) +
    #stat_compare_means(comparisons = list(c("L747", "LMA-H9"), c("LMA-O4", "LMA-H9"), c("LMA-O4", "MA37"), c("LMA-IIIA", "MA37"), c("L747", "MA37")), method = "t.test")
    stat_compare_means(comparisons = list(c("L747", "MA37")), method = "t.test", label.y = 890)
}
make_num_plot <- function(df, title) {
  temp_plt <- ggplot(df, aes(x = sample, fill = ori)) +
    scale_fill_manual(values = cpam.len, name = "") + 
    geom_bar(stat = 'count', col = 'black') + 
    theme_minimal() +
    theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
    labs(x = "", y = "") + 
    theme(plot.margin=unit(c(0.2,0.2,0.2,1),"cm"))
  
}

ilma <- read.table('iLMA_length_table.txt', col.names = c('sample', 'type', 'mini', 'len', 'ori'))
iLMAhybrids <- c('L747', 'LMA_IIIA', 'LMA_H9', 'LMA_O4', 'MA37')
ilma$sample <- factor(ilma$sample, levels = unique(ilma$sample))
ilma$type <- factor(ilma$type, levels = c('L747', 'LMA', 'MA37'))
ilma$ori <- factor(ilma$ori, levels = c('L747', 'LMA', 'MA37', 'Shared'))

ilma_num <- make_num_plot(ilma, 'LMA Parents and Hybrids')
ilma_len <- make_len_plot(ilma, 'LMA Parents and Hybrids')
ilma_len

group_mean<- aggregate(x= ilma$len,
                       # Specify group indicator
                       by = list(ilma$sample),      
                       # Specify function (i.e. mean)
                       FUN = mean)
group_mean

# Proportions graphs 

cpam = c('blue2', 'orange2', 'darkgreen')
names(cpam) = c("Parent", "Both", "Hybrid")

cpam.parent <- c( "hotpink", "orange", "red4", "chartreuse4", "steelblue1", "darkblue", 
                  'red2',"chartreuse2", "black")
names(cpam.parent) <- c('FV1', 'LLM320', 'sL747', 'sMA37', 'LV39', 'Kub', 'L747', 'MA37', 'Shared')

cpam_dark.parent <- c( "hotpink4", "orange3", "red4", "chartreuse4", "steelblue4", "darkblue", 
                       'red2',"chartreuse2", "black")
names(cpam_dark.parent) <- c('FV1', 'LLM320', 'sL747', 'sMA37', 'LV39', 'Kub', 'L747', 'MA37', 'Shared')



CopyDf <- read.csv('Leish_lab_copynumber_table_all_samples.csv', row.names = 1)

LMAhybrids <- c('LMA_IIIA', 'LMA_H9', 'LMA_O4')

make_sample_df <- function(startdf, hybrid, parent1, parent2) {
  smalldf <- startdf[,c(hybrid, "origin")]
  remove0s <- smalldf[smalldf[,1] > 0.1, ]
  uniques <- unique(remove0s$origin)
  for (u in uniques) {
    r <- ifelse(grepl('_', u, fixed=TRUE), 
                ifelse(grepl(parent1, u), 
                       ifelse(grepl(parent2, u),'Shared', parent1), parent2), ifelse(grepl(parent1, u), parent1, parent2))
    remove0s$origin <- lapply(remove0s$origin, function(x) {
      gsub(u, r, x)
    })
  }
  remove0s$sample <- hybrid
  total_minis <- sum(remove0s[,1])
  remove0s$copynumber <- (remove0s[,1] / total_minis) * 10000
  #remove0s$copynumber <- remove0s[,1]
  remove0s$mO <- row.names(remove0s)
  df_for_graph <- as.data.frame(lapply(remove0s, unlist))
  df_to_merge1 <- df_for_graph[,c(2:5)]
}

roundUpNice <- function(x, nice=c(1,2,4,5,8,10)) {
  if(length(x) != 1) stop("'x' must be of length 1")
  10^floor(log10(x)) * nice[[which(x <= 10^floor(log10(x)) * nice)[[1]]]]
}

ggplot_all_samples <- function(startdf, hybridlist, parent1, parent2) {
  culmdf <- data.frame(origin=integer(),
                       sample=integer(),
                       copynumber=double(),
                       mO=integer() )
  for (h in hybridlist) {
    tempdf <- make_sample_df(startdf, h, parent1, parent2)
    culmdf <- rbind(culmdf, tempdf)
  }
  #upper_quantile <- quantile(culmdf$copynumber, 0.9)
  #upper_lim <- roundUpNice(upper_quantile)
  upper_lim <- 200
  culmdf$copynumber <- sapply(culmdf$copynumber, function(x) ifelse(x>upper_lim, upper_lim, x))
  testplt <- ggplot(culmdf, aes(x = sample, y = copynumber, fill = origin)) +
    geom_boxplot() +
    scale_y_continuous(limits = c(0, upper_lim)) +
    scale_fill_manual(values = cpam.parent, name = "") +
    theme_minimal() +
    theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
    labs(x = "", y = "") + 
    theme(plot.margin=unit(c(1,0.2,1,0.2),"cm"))
}

ggpie_all_samples <- function(startdf, hlist, parent1, parent2) {
  copy_info <- data.frame(origin=integer(), copynumber=double(),
                          sample=integer())
  p = 1
  for (h in hlist) {
    tempdf <- make_sample_df(startdf, h, parent1, parent2)
    factors <- unique(tempdf$origin)
    for (f in factors) {
      small_df <- tempdf[which(tempdf$origin==f), ] 
      copynumber_contribution <- sum(small_df$copynumber)
      copy_info[p, 1] = f
      copy_info[p, 2] = copynumber_contribution
      copy_info[p, 3] = h
      p = p + 1
    }
  }
  testplt <- ggplot(copy_info, aes(x = "", y = copynumber, fill = origin)) +
    geom_bar(width = 1, stat = "identity", color = 'black', size = 0.5)+
    coord_polar("y", start = 0) +
    theme_minimal() +
    xlab("") + ylab("") + 
    facet_wrap(~factor(sample, levels = hlist), nrow = 1) +
    theme(axis.text = element_blank(),
          axis.ticks = element_blank(),
          panel.grid  = element_blank()
          #strip.text.x = element_blank()
    ) +
    scale_fill_manual(values = cpam.parent, name = "", guide=FALSE) 
}

iLMA_plt <- ggplot_all_samples(CopyDf, LMAhybrids, 'L747', 'MA37')
iLMA_pie <- ggpie_all_samples(CopyDf, LMAhybrids, 'L747', 'MA37')

make_plot_colors <- function(df, hybrid1, hybrid2, parent1, parent2) {
  temp_df <- df[,c(hybrid1, hybrid2, "origin")] 
  #temp_df[,1:2] <- lapply(temp_df[,1:2], function(x) ifelse(x<0.1, 0.0, x))
  temp_df2 <- temp_df[,1:2]
  remove_0s <- temp_df[rowSums(temp_df2) > 0.1, ]
  uniques <- unique(remove_0s$origin)
  # for (u in uniques) {
  #   print(u)
  #   r <- ifelse(grepl('_', u, fixed=TRUE), 
  #               ifelse(grepl(parent1, u), ifelse(grepl(parent2, u),'Shared', parent1), parent2), ifelse(grepl(parent1, u), parent1, parent2))
  #   print(r)
  #   #remove_0s$origin <- lapply(remove_0s$origin, function(x) {
  #   #  gsub(u, r, x)
  #   #})
  #   remove_0s$origin <- gsub(u, r, remove_0s$origin)
  # }
  # gsub seemed to hit problem if iL747_sL747 done before iL747_iMA37_sL747
  remove_0s$origin <- gsub("iL747_iMA37_sL747", "Shared", remove_0s$origin)
  remove_0s$origin <- gsub("iMA37_Kub", "MA37", remove_0s$origin)
  remove_0s$origin <- gsub("iL747_sL747", "L747", remove_0s$origin)
  remove_0s$origin <- gsub("iMA37", "MA37", remove_0s$origin)
  uniques <- unique(remove_0s$origin)
  print(uniques)
  df_for_graph <- as.data.frame(lapply(remove_0s, unlist))
  total_minis_H1 <- sum(df_for_graph[,hybrid1])
  total_minis_H2 <- sum(df_for_graph[,hybrid2])
  df_for_graph$Hybrid1 <- (df_for_graph[,hybrid1] / total_minis_H1) * 10000
  df_for_graph$Hybrid2 <- (df_for_graph[,hybrid2] / total_minis_H2) * 10000 
  #  df_for_graph$Hybrid1 <- df_for_graph[,hybrid1] 
  #  df_for_graph$Hybrid2 <- df_for_graph[,hybrid2]
  temp_plt <- ggplot(df_for_graph, aes(x=Hybrid1, y=Hybrid2, fill= origin, color=origin)) +
    geom_smooth(method='lm', formula= y~x) +
    geom_point(size=2, shape=21, color = 'black') +
    scale_fill_manual(values=cpam.parent, name = "") +
    scale_color_manual(values=cpam_dark.parent, name = "") +
    xlab(hybrid1) + ylab(hybrid2) +
    stat_cor(label.x.npc = "left", show.legend = FALSE) + 
    theme_minimal() 
  #stat_cor(inherit.aes = FALSE, data = only_inherited_p1_minis, aes(x=Parents, y=Hybrid), label.x.npc = "center", show.legend = FALSE)
}

h1_colors <- make_plot_colors(CopyDf, "LMA_H9", "LMA_O4", "L747", "MA37")
h2_colors <- make_plot_colors(CopyDf, "L747", "LMA_O4", "L747", "MA37")
h3_colors <- make_plot_colors(CopyDf, "LMA_IIIA", "MA37", "L747", "MA37")
h4_colors <- make_plot_colors(CopyDf, "LMA_H9", "MA37", "L747", "MA37")
h5_colors <- make_plot_colors(CopyDf, "L747", "MA37", "L747", "MA37")

# Combine with legend from h1
colors_plot <- ggarrange(h1_colors, h2_colors, h3_colors,
                    common.legend = TRUE, legend="right",
                    ncol = 3, nrow = 1, 
                    labels = c("F", "G", "H"))


################ Correlelogram #################### 
get_pvalue_pair <- function(df, hybrid1, hybrid2) {
  temp_df <- df[,c(hybrid1, hybrid2, "origin")] 
  temp_df2 <- temp_df[,1:2]
  remove_0s <- temp_df[rowSums(temp_df2) > 0.1, ]
  df_for_graph <- as.data.frame(lapply(remove_0s, unlist))
  df_for_graph$Hybrid1 <- df_for_graph[,hybrid1] 
  df_for_graph$Hybrid2 <- df_for_graph[,hybrid2]
  cor.test(x = df_for_graph[,4], y = df_for_graph[,5])
}

# Correlelograms should be done for each cross individually 
# Start with sLMA as you have clones
make_correlelogram <- function(df, samplelist) {
  CopyDf_subset <- df[, samplelist]
  Correlation_prot_outcome <- cor(CopyDf_subset, use = "pairwise")
  significance_prot_outcomea <- cor.mtest(CopyDf_subset, conf.level = .95)
  pvaluematrix <- significance_prot_outcomea$p
  i.col = 1
  for (i in samplelist) {
    j.col = 1
    for (j in samplelist) {
      cor_values <- get_pvalue_pair(df, i, j)
      Correlation_prot_outcome[i, j] <- cor_values$estimate
      pval = 0
      pval = ifelse(cor_values$estimate < 0.2, 10, cor_values$p.value)
      pvaluematrix[i.col, j.col] <- pval
      j.col = j.col + 1
    }
    i.col = i.col + 1
  }
  corrplot(Correlation_prot_outcome,
           #order = "hclust", 
           method = "circle", #type = "upper",
           tl.srt = 45, tl.cex=0.8, cl.cex=1, tl.col = "black", type = "lower",
           col=colorRampPalette(c("blue","white","red"))(200), 
           p.mat = pvaluematrix, 
           insig = "blank",
           sig.level = c(.001, .01, .05), pch.cex = 0.5, pch.col = "white",
           addCoef.col = "black",
           number.cex = 0.4)
}

iLMA_samples <- c('MA37', 'L747', 'LMA_IIIA', 'LMA_H9', 'LMA_O4') 
plt1 <- make_correlelogram(CopyDf, iLMA_samples)
plt1


# Final graphs together 
pone <- plot_grid( parent_maxi_snp_graphs,
                   iv_maxi_snp,
                   legend_pca,
                   labels = c("A", "B", ""),
                   nrow = 3, 
                   ncol = 1, 
                   rel_heights = c(1, 1, 0.2)
)
pone
mini_len_num <- plot_grid(ilma_num, ilma_len,
                   labels = c("D", "E"),
                   nrow = 2, 
                   ncol = 1
                   #rel_heights = c(1, 1, 0.2)
)

colors_plot

Final_graph <- plot_grid(pone, minicircle_structure, mini_len_num, 
                         labels = c("", "C", ""),
                         ncol = 3, 
                         nrow = 1
)

Final_graph_2 <- plot_grid(Final_graph, colors_plot, 
                           nrow = 2, ncol = 1, 
                           rel_heights = c(2, 1))
# SNPs and PCA
Final_graph_2


