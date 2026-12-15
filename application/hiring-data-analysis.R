library(rstudioapi)
library(readr)
library(dplyr)
library(ggplot2)
library(igraph)
setwd("/Users/mos/Desktop/cp-code-clean/Application_clean_betting")
source("source.R")
setwd(dirname(rstudioapi::getSourceEditorContext()$path))


# read_matrix
mat2 <- as.matrix(read_csv("CS General Adjacency Matrix.csv",
                           col_names = FALSE))

colnames(mat2) <- NULL
mat2 <- unname(mat2)
A <- mat2
N <- ncol(A)

# read_school_name
Dataset_4_CS_vertexlist <- read_delim("Dataset 4. ComputerScience_vertexlist_2.0.txt", 
                                      "\t", escape_double = FALSE, trim_ws = TRUE)
Dataset_6_History_vertexlist <- read_delim("Dataset 6. History_vertexlist_2.0.txt", 
                                           "\t", escape_double = FALSE, trim_ws = TRUE)
Dataset_2_Business_vertexlist <- read_delim("Dataset 2. Business_vertexlist.txt", 
                                            "\t", escape_double = FALSE, trim_ws = TRUE)

schools <- Dataset_4_CS_vertexlist$institution
schoolindx <- Dataset_4_CS_vertexlist$'# u'
region <- Dataset_4_CS_vertexlist$Region
ranks <- Dataset_4_CS_vertexlist$pi
ranks <- rank(ranks, ties.method = "first")
pub_pri <- Dataset_4_CS_vertexlist$`PuPr--`



# overlaps_of_three_fields
institutions_business <- Dataset_2_Business_vertexlist$institution
institutions_cs <- Dataset_4_CS_vertexlist$institution
institutions_history <- Dataset_6_History_vertexlist$institution
overlap_institutions <- Reduce(intersect, list(institutions_business, institutions_cs, institutions_history))
overlap_institutions <- overlap_institutions[-78]
ordered_overlap_institutions <- institutions_cs[institutions_cs %in% overlap_institutions]


# compute_scores
# truncate A
A[A>4] <- 4
# construct_split1&2
set.seed(68)
M <- matrix(rbinom(N^2, 1, 0.8), N, N)

# SPLIT1_hatC_hatP
A_eg <- A
A_eg_split1 <- A_eg * M
A_eg_split1_withna <- A_eg
A_eg_split1_withna[M == 0] <- NA

# rank cv
d_select_vec <- rep(NA, 10)
for(i_rank in 1:length(d_select_vec)){
  d_select_vec[i_rank] <- ECV.directed.Rank(A_eg_split1, ceiling((N)^(1/3)))$sse.rank
}
d_select <- max(2,getmode(d_select_vec))
scores_eg <- partition_score_split1(type='er', X=A_eg_split1_withna, r=d_select, c=0.1)
ss_eg <- scores_eg$senderScore
sr_eg <- scores_eg$receiverScore

# threshold for reference
rhat <- d_select + 5
evectors <- irlba(A_eg_split1, nu=rhat,nv=rhat)
Uk <- evectors$u
Vk <- evectors$v
dk <- evectors$d
Ehat <- A_eg_split1 - (Uk%*%diag(dk)%*%t(Vk))
Ehat_withna <- Ehat
Ehat_withna[M == 0] <- NA
sigma_tilde_withna <- max(sqrt(pmax(colMeans(Ehat_withna^2, na.rm = TRUE),
                                    rowMeans(Ehat_withna^2, na.rm = TRUE)) / 2))
cr_threshold <- (1/3) * (log(N))^0.001 * (log(N) * sigma_tilde_withna + 1 / sqrt(N)) / sqrt(N-1)
cs_threshold <- (1/3) * (log(N))^0.001 * (log(N) * sigma_tilde_withna + 1 / sqrt(N)) / sqrt(N-1)
network_contents_pred <- partitions(ss = ss_eg, sr = sr_eg, ts = cs_threshold, tr = cr_threshold)


#'@-figure-1-cloumn-1

graph <- graph_from_adjacency_matrix(A, mode = "directed", weighted = TRUE)
vertex_colors <- rep(rgb(1, 0.65, 0, alpha = 0.66), 205)
vertex_colors[c(network_contents_pred$Ps,network_contents_pred$P)] <- rgb(0.68, 0.85, 0.90, alpha = 0.86)
vertex_frame_colors <- rep(rgb(0.98, 0.5, 0.45, alpha = 0.66), 205)
vertex_frame_colors[c(network_contents_pred$Ps,network_contents_pred$P)] <- rgb(0.27, 0.51, 0.71, alpha = 0.86)
vertex_shapes <- rep("circle", 205)
vertex_shapes[c(network_contents_pred$Ps,network_contents_pred$P)] <- "square"
set.seed(3)
l <- layout_with_fr(graph)
plot.igraph(graph, 
            vertex.color=vertex_colors,
            vertex.frame.color=vertex_frame_colors,
            vertex.size=4, 
            vertex.label=NA,
            vertex.shape = vertex_shapes,
            vertex.shape = as.factor(vertex_colors),
            edge.curved = 0.3,
            edge.width=0.2,
            edge.arrow.size=0.1,
            edge.arrow.width=0.2,
            edge.arrow.color="gray",
            edge.color="gray",
            layout=l)

vertex_colors <- rep(rgb(1, 0.65, 0, alpha = 0.66), 205)
vertex_colors[c(network_contents_pred$Pr,network_contents_pred$P)] <- rgb(0.68, 0.85, 0.90, alpha = 0.86)
vertex_frame_colors <- rep(rgb(0.98, 0.5, 0.45, alpha = 0.66), 205)
vertex_frame_colors[c(network_contents_pred$Pr,network_contents_pred$P)] <- rgb(0.27, 0.51, 0.71, alpha = 0.86)
vertex_shapes <- rep("circle", 205)
vertex_shapes[c(network_contents_pred$Pr,network_contents_pred$P)] <- "square"
plot.igraph(graph, 
            vertex.color=vertex_colors,
            vertex.frame.color=vertex_frame_colors,
            vertex.size=4, 
            vertex.label=NA,
            vertex.shape = vertex_shapes,
            edge.curved = 0.3,
            edge.width=0.2,
            edge.arrow.size=0.1,
            edge.arrow.width=0.2,
            edge.arrow.color="gray",
            edge.color="gray",
            layout=l)



# overlaps_of_three_fields_cs_core
overlap_institutions_in_cs_core <- Reduce(intersect, list(overlap_institutions, institutions_cs[network_contents_pred$Core]))
ordered_overlap_institutions_in_cs_core <- institutions_cs[institutions_cs %in% overlap_institutions_in_cs_core]



#'@-figure-7-column-1

cs_P_save <- Dataset_4_CS_vertexlist$institution[network_contents_pred$P]
cs_Core_save <- Dataset_4_CS_vertexlist$institution[network_contents_pred$Core]
cs_all <- Dataset_4_CS_vertexlist$institution[1:205]
categ <- rep("normal", N)
categ[as.numeric(ranks[1:N]) <= 10] <- "top"
categ[network_contents_pred$P] <- "cs-p"
df <- data.frame(rowScore = ss_eg, columnScore = sr_eg,
                 Region = region[1:N],
                 Ranks = (as.numeric(ranks[1:N]))^(-0.8),
                 Type = pub_pri[1:N],
                 name = schools[1:N],
                 Category = categ
)

ggplot(df, aes((rowScore)^(1/3), (columnScore)^(1/3), color = Category, size = Ranks)) +
  geom_point(alpha = 0.6) +
  scale_color_manual(labels = c("CS-P", "", "Top"), values = c("salmon", "gray", "steelblue1")) +
  xlab("Sender Score") +
  ylab("Receiver Score") +
  ggtitle("Computer science") +
  xlim(-0.05, 1.25) +
  ylim(0.10, 0.93) +
  theme_bw() +
  theme(axis.text.y = element_text(size = 13),
        axis.title.y = element_text(vjust = 0.8, size = 13),
        axis.text.x = element_text(size = 13),
        axis.title.x = element_text(vjust = 0.8, size = 13),
        legend.title = element_text(size = 12),
        legend.text = element_text(size = 12,),
        plot.title = element_text(hjust = 0.5)
  ) +
  geom_hline(yintercept = (cr_threshold)^(1/3), linetype='dashed', color = "gold2") +
  geom_vline(xintercept = (cs_threshold)^(1/3), linetype='dashed',color = "gold2") +
  guides(size = FALSE, label = FALSE,
         color = guide_legend(override.aes=list(label = "", size = 2.5)))



# SPLIT2_test_null_hypothesis

A_eg_split2 <- A_eg * (1 - M)
A_eg_split2_withna <- A_eg / max(A_eg)
A_eg_split2_withna[M == 1] <- NA
vec <- as.numeric(ranks[1:N])
B1 <- order(vec)[1:10]

P_pred <- union(network_contents_pred$Ps, network_contents_pred$P)
P_in_split2 <- A_eg_split2_withna[P_pred,] 
P_in_split2_vec <- na.omit(c(P_in_split2))
t_sample <- floor(length(P_in_split2_vec) / 10)

#'@-table-1-pvalue-for-cs-sending-behavior

set.seed(1)
betting_test_pval( hatP = union(network_contents_pred$Ps, network_contents_pred$P), 
              B = union(network_contents_pred$Ps, network_contents_pred$P),
              mask = M,
              t = min(t_sample, 100), 
              alpha = 0.1, 
              sender_score = ss_eg, 
              receiver_score = sr_eg,
              split1_withna = A_eg_split1_withna,
              split2_withna = A_eg_split2_withna)

set.seed(1)
betting_test_pval( hatP = union(network_contents_pred$Ps, network_contents_pred$P), 
                   B = B1,
                   mask = M,
                   t = min(t_sample, 100), 
                   alpha = 0.1, 
                   sender_score = ss_eg, 
                   receiver_score = sr_eg,
                   split1_withna = A_eg_split1_withna,
                   split2_withna = A_eg_split2_withna)

set.seed(1)
betting_test_pval( hatP = union(network_contents_pred$Ps, network_contents_pred$P), 
                   B = network_contents_pred$P,
                   mask = M,
                   t = min(t_sample, 100), 
                   alpha = 0.1, 
                   sender_score = ss_eg, 
                   receiver_score = sr_eg,
                   split1_withna = A_eg_split1_withna,
                   split2_withna = A_eg_split2_withna)



# p-values for figure 8
dele_top <- 39
cs_send_p_val <- rep(NA,dele_top)
set.seed(1)
for (ooo in 1:dele_top) {
  cs_Core_iter <- ordered_overlap_institutions_in_cs_core[ooo:39]
  cs_Core_in_cs <- which(Dataset_4_CS_vertexlist$institution %in% cs_Core_iter)
  cs_send_p_val[ooo] <- betting_test_pval( hatP = union(network_contents_pred$Ps, 
                                                        network_contents_pred$P), 
                                           B = cs_Core_in_cs,  
                                           mask = M,
                                           t = min(t_sample, 100), 
                                           alpha = 0.1, 
                                           sender_score = ss_eg, 
                                           receiver_score = sr_eg,
                                           split1_withna = A_eg_split1_withna,
                                           split2_withna = A_eg_split2_withna)
}


P_pred <- union(network_contents_pred$Pr, network_contents_pred$P)
P_in_split2 <- t(A_eg_split2_withna)[P_pred,] 
P_in_split2_vec <- na.omit(c(P_in_split2))
t_sample <- floor(length(P_in_split2_vec) / 10)


#'@-table-1-pvalue-for-cs-receiving-behavior

set.seed(1)
betting_test_pval( hatP = union(network_contents_pred$Pr, network_contents_pred$P), 
              B = union(network_contents_pred$Pr, network_contents_pred$P),  
              mask = t(M),
              t = min(t_sample, 100), 
              alpha = 0.1, 
              sender_score = ss_eg, 
              receiver_score = sr_eg,
              split1_withna = t(A_eg_split1_withna),
              split2_withna = t(A_eg_split2_withna))

set.seed(1)
betting_test_pval( hatP = union(network_contents_pred$Pr, network_contents_pred$P), 
                   B = B1,  
                   mask = t(M),
                   t = min(t_sample, 100), 
                   alpha = 0.1, 
                   sender_score = ss_eg, 
                   receiver_score = sr_eg,
                   split1_withna = t(A_eg_split1_withna),
                   split2_withna = t(A_eg_split2_withna))

set.seed(1)
betting_test_pval( hatP = union(network_contents_pred$Pr, network_contents_pred$P), 
                   B = network_contents_pred$P,  
                   mask = t(M),
                   t = min(t_sample, 100), 
                   alpha = 0.1, 
                   sender_score = ss_eg, 
                   receiver_score = sr_eg,
                   split1_withna = t(A_eg_split1_withna),
                   split2_withna = t(A_eg_split2_withna))



# p-values for figure 8
dele_top <- 39
cs_rece_p_val <- rep(NA,dele_top)
set.seed(1)
for (ooo in 1:dele_top) {
  cs_Core_iter <- ordered_overlap_institutions_in_cs_core[ooo:39]
  cs_Core_in_cs <- which(Dataset_4_CS_vertexlist$institution %in% cs_Core_iter)
  cs_rece_p_val[ooo] <- betting_test_pval( hatP = union(network_contents_pred$Pr, 
                                                        network_contents_pred$P), 
                                           B = cs_Core_in_cs,  
                                           mask = t(M),
                                           t = min(t_sample, 100), 
                                           alpha = 0.1, 
                                           sender_score = ss_eg, 
                                           receiver_score = sr_eg,
                                           split1_withna = t(A_eg_split1_withna),
                                           split2_withna = t(A_eg_split2_withna))
}



#'@========================================
#'@================BSchool=================
#'@========================================

# read_matrix
mat2 <- as.matrix(read_csv("Business General Adjacency Matrix.csv",
                           col_names = FALSE))
colnames(mat2) <- NULL
mat2 <- unname(mat2)
A <- mat2
N <- ncol(A)
# read_school_name
Dataset_2_Business_vertexlist <- read_delim("Dataset 2. Business_vertexlist.txt", 
                                            "\t", escape_double = FALSE, trim_ws = TRUE)
schools <- Dataset_2_Business_vertexlist$institution
schoolindx <- Dataset_2_Business_vertexlist$'# u'
pub_pri <- Dataset_2_Business_vertexlist$`PuPr--`
region <- Dataset_2_Business_vertexlist$Region
ranks <- Dataset_2_Business_vertexlist$USN2012
cs_P_in_bs <- which(Dataset_2_Business_vertexlist$institution %in% cs_P_save)

# compute_scores
# truncate A
A[A>4] <- 4
# construct_split1&2
set.seed(68)
M <- matrix(rbinom(N^2, 1, 0.5), N, N)

# SPLIT1_hatC_hatP
A_eg <- A
A_eg_split1 <- A_eg * M
A_eg_split1_withna <- A_eg
A_eg_split1_withna[M == 0] <- NA

# rank cv
d_select_vec <- rep(NA, 10)
for(i_rank in 1:length(d_select_vec)){
  d_select_vec[i_rank] <- ECV.directed.Rank(A_eg_split1, ceiling((N)^(1/3)))$sse.rank
}
d_select <- max(2,getmode(d_select_vec))
scores_eg <- partition_score_split1(type='er', X=A_eg_split1_withna, r=d_select, c=0.1)
ss_eg <- scores_eg$senderScore
sr_eg <- scores_eg$receiverScore

# threshold for reference
rhat <- d_select + 5
evectors <- irlba(A_eg_split1, nu=rhat,nv=rhat)
Uk <- evectors$u
Vk <- evectors$v
dk <- evectors$d
Ehat <- A_eg_split1 - (Uk%*%diag(dk)%*%t(Vk))
Ehat_withna <- Ehat
Ehat_withna[M == 0] <- NA
sigma_tilde_withna <- max(sqrt(pmax(colMeans(Ehat_withna^2, na.rm = TRUE),
                                    rowMeans(Ehat_withna^2, na.rm = TRUE)) / 2))
cr_threshold <- (1/1.54) * (log(N))^0.001 * (log(N) * sigma_tilde_withna + 1 / sqrt(N)) / sqrt(N-1)
cs_threshold <- (1/3) * (log(N))^0.001 * (log(N) * sigma_tilde_withna + 1 / sqrt(N)) / sqrt(N-1)
network_contents_pred <- partitions(ss = ss_eg, sr = sr_eg, ts = cs_threshold, tr = cr_threshold)


#'@-figure-1-cloumn-2

graph <- graph_from_adjacency_matrix(A, mode = "directed", weighted = TRUE)
vertex_colors <- rep(rgb(1, 0.65, 0, alpha = 0.66), 112)
vertex_colors[c(network_contents_pred$Ps,network_contents_pred$P)] <- rgb(0.68, 0.85, 0.90, alpha = 0.86)
vertex_frame_colors <- rep(rgb(0.98, 0.5, 0.45, alpha = 0.66), 112)
vertex_frame_colors[c(network_contents_pred$Ps,network_contents_pred$P)] <- rgb(0.27, 0.51, 0.71, alpha = 0.86)
vertex_shapes <- rep("circle", 112)
vertex_shapes[c(network_contents_pred$Ps,network_contents_pred$P)] <- "square"
set.seed(3)
l <- layout_with_fr(graph)
plot.igraph(graph, 
            vertex.color=vertex_colors,
            vertex.frame.color=vertex_frame_colors,
            vertex.size=4, 
            vertex.label=NA,
            vertex.shape = vertex_shapes,
            edge.curved = 0.3,
            edge.width=0.2,
            edge.arrow.size=0.1,
            edge.arrow.width=0.2,
            edge.arrow.color="gray",
            edge.color="gray",
            layout=l)

vertex_colors <- rep(rgb(1, 0.65, 0, alpha = 0.66), 112)
vertex_colors[c(network_contents_pred$Pr,network_contents_pred$P)] <- rgb(0.68, 0.85, 0.90, alpha = 0.86)
vertex_frame_colors <- rep(rgb(0.98, 0.5, 0.45, alpha = 0.66), 112)
vertex_frame_colors[c(network_contents_pred$Pr,network_contents_pred$P)] <- rgb(0.27, 0.51, 0.71, alpha = 0.86)
vertex_shapes <- rep("circle", 112)
vertex_shapes[c(network_contents_pred$Pr,network_contents_pred$P)] <- "square"
plot.igraph(graph, 
            vertex.color=vertex_colors,
            vertex.frame.color=vertex_frame_colors,
            vertex.size=4, 
            vertex.label=NA,
            vertex.shape = vertex_shapes,
            edge.curved = 0.3,
            edge.width=0.2,
            edge.arrow.size=0.1,
            edge.arrow.width=0.2,
            edge.arrow.color="gray",
            edge.color="gray",
            layout=l)


#'@-figure-7-column-2

categ <- rep("normal", N)
rank_num <- suppressWarnings(
  as.numeric(as.character(ranks[seq_len(N)]))
)
categ[!is.na(rank_num) & rank_num <= 10] <- "top"
categ[cs_P_in_bs] <- "cs-p"
rank_num <- suppressWarnings(as.numeric(as.character(ranks[1:N])))
df <- data.frame(rowScore = ss_eg, columnScore = sr_eg,
                 Region = region[1:N],
                 Ranks = rank_num^(-0.8),
                 Type = pub_pri[1:N],
                 name = schools[1:N],
                 Category = categ
)

ggplot(df, aes((rowScore)^(1/3), (columnScore)^(1/3), color = Category, size = Ranks)) +
  geom_point(alpha = 0.6, na.rm = TRUE) +
  scale_color_manual(labels = c("CS-P", "", "Top"), values = c("salmon", "gray", "steelblue1")) +
  xlab("Sender Score") +
  ylab("Receiver Score") +
  ggtitle("Business") +
  theme_bw() +
  xlim(-0.05, 1.25) +
  ylim(0.35, 1.21) +
  theme(axis.text.y = element_text(size = 13),
        axis.title.y = element_text(vjust = 0.8, size = 13),
        axis.text.x = element_text(size = 13),
        axis.title.x = element_text(vjust = 0.8, size = 13),
        legend.title = element_text(size = 12),
        legend.text = element_text(size = 12,),
        plot.title = element_text(hjust = 0.5)
  ) +
  geom_hline(yintercept = (cr_threshold)^(1/3), linetype='dashed', color = "gold2") +
  geom_vline(xintercept = (cs_threshold)^(1/3), linetype='dashed',color = "gold2") +
  guides(size = FALSE, label = FALSE, 
         color = guide_legend(override.aes=list(label = "", size = 2.5)))



# SPLIT2_test_null_hypothesis

A_eg_split2 <- A_eg * (1 - M)
A_eg_split2_withna <- A_eg / max(A_eg)
A_eg_split2_withna[M == 1] <- NA
vec <- suppressWarnings(as.numeric(as.character(ranks[seq_len(N)])))
B1 <- head(order(vec, na.last = NA), 10)

P_pred <- union(network_contents_pred$Ps, network_contents_pred$P)
P_in_split2 <- A_eg_split2_withna[P_pred,] 
P_in_split2_vec <- na.omit(c(P_in_split2))
t_sample <- floor(length(P_in_split2_vec) / 10)


#'@-table-1-pvalue-for-BSchool-sending-behavior

set.seed(1)
betting_test_pval( hatP = union(network_contents_pred$Ps, network_contents_pred$P), 
                   B = union(network_contents_pred$Ps, network_contents_pred$P),  
                   mask = M,
                   t = min(t_sample, 100), 
                   alpha = 0.1, 
                   sender_score = ss_eg, 
                   receiver_score = sr_eg,
                   split1_withna = A_eg_split1_withna,
                   split2_withna = A_eg_split2_withna)

set.seed(1)
betting_test_pval( hatP = union(network_contents_pred$Ps, network_contents_pred$P), 
                   B = B1,
                   mask = M,
                   t = min(t_sample, 100), 
                   alpha = 0.1, 
                   sender_score = ss_eg, 
                   receiver_score = sr_eg,
                   split1_withna = A_eg_split1_withna,
                   split2_withna = A_eg_split2_withna)

set.seed(1)
betting_test_pval( hatP = union(network_contents_pred$Ps, network_contents_pred$P), 
                   B = cs_P_in_bs, 
                   mask = M,
                   t = min(t_sample, 100), 
                   alpha = 0.1, 
                   sender_score = ss_eg, 
                   receiver_score = sr_eg,
                   split1_withna = A_eg_split1_withna,
                   split2_withna = A_eg_split2_withna)

# p-values for figure 8
dele_top <- 39
bs_send_p_val <- rep(NA,dele_top)
set.seed(1)
for (ooo in 1:dele_top) {
  cs_Core_iter <- ordered_overlap_institutions_in_cs_core[ooo:39]
  cs_Core_in_bs <- which(Dataset_2_Business_vertexlist$institution %in% cs_Core_iter)
  bs_send_p_val[ooo] <- betting_test_pval( hatP = union(network_contents_pred$Ps, 
                                                        network_contents_pred$P), 
                                           B = cs_Core_in_bs,  
                                           mask = M,
                                           t = min(t_sample, 100), 
                                           alpha = 0.1, 
                                           sender_score = ss_eg, 
                                           receiver_score = sr_eg,
                                           split1_withna = A_eg_split1_withna,
                                           split2_withna = A_eg_split2_withna)
}


P_pred <- union(network_contents_pred$Pr, network_contents_pred$P)
P_in_split2 <- t(A_eg_split2_withna)[P_pred,] 
P_in_split2_vec <- na.omit(c(P_in_split2))
t_sample <- floor(length(P_in_split2_vec) / 10)

#'@-table-1-pvalue-for-BSchool-reveiving-behavior

set.seed(1)
betting_test_pval( hatP = union(network_contents_pred$Pr, network_contents_pred$P), 
                   B = union(network_contents_pred$Pr, network_contents_pred$P),
                   mask = t(M),
                   t = min(t_sample, 100), 
                   alpha = 0.1, 
                   sender_score = ss_eg, 
                   receiver_score = sr_eg,
                   split1_withna = t(A_eg_split1_withna),
                   split2_withna = t(A_eg_split2_withna))

set.seed(1)
betting_test_pval( hatP = union(network_contents_pred$Pr, network_contents_pred$P), 
                   B = B1,
                   mask = t(M),
                   t = min(t_sample, 100), 
                   alpha = 0.1, 
                   sender_score = ss_eg, 
                   receiver_score = sr_eg,
                   split1_withna = t(A_eg_split1_withna),
                   split2_withna = t(A_eg_split2_withna))

set.seed(1)
betting_test_pval( hatP = union(network_contents_pred$Pr, network_contents_pred$P), 
                   B = cs_P_in_bs,
                   mask = t(M),
                   t = min(t_sample, 100), 
                   alpha = 0.1, 
                   sender_score = ss_eg, 
                   receiver_score = sr_eg,
                   split1_withna = t(A_eg_split1_withna),
                   split2_withna = t(A_eg_split2_withna))


# p-values for figure 8
dele_top <- 39
bs_rece_p_val <- rep(NA,dele_top)
set.seed(1)
for (ooo in 1:dele_top) {
  cs_Core_iter <- ordered_overlap_institutions_in_cs_core[ooo:39]
  cs_Core_in_bs <- which(Dataset_2_Business_vertexlist$institution %in% cs_Core_iter)
  bs_rece_p_val[ooo] <- betting_test_pval( hatP = union(network_contents_pred$Pr,
                                                        network_contents_pred$P),
                                           B = cs_Core_in_bs,
                                           mask = t(M),
                                           t = min(t_sample, 100),
                                           alpha = 0.1,
                                           sender_score = ss_eg,
                                           receiver_score = sr_eg,
                                           split1_withna = t(A_eg_split1_withna),
                                           split2_withna = t(A_eg_split2_withna))
}


#'@========================================
#'@================History=================
#'@========================================

# read_matrix
mat2 <- as.matrix(read_csv("History General Adjacency Matrix.csv",
                           col_names = FALSE))
colnames(mat2) <- NULL
mat2 <- unname(mat2)
A <- mat2
N <- ncol(A)
# read_school_name
Dataset_6_History_vertexlist <- read_delim("Dataset 6. History_vertexlist_2.0.txt", 
                                           "\t", escape_double = FALSE, trim_ws = TRUE)
schools <- Dataset_6_History_vertexlist$institution
schoolindx <- Dataset_6_History_vertexlist$'# u'
region <- Dataset_6_History_vertexlist$Region
ranks <- Dataset_6_History_vertexlist$USN2009
pub_pri <- Dataset_6_History_vertexlist$`PuPr--` 
cs_P_in_history <- which(Dataset_6_History_vertexlist$institution %in% cs_P_save)

# compute_scores
# truncate A
A[A>4] <- 4

# construct_split1&2
set.seed(68)
M <- matrix(rbinom(N^2, 1, 0.5), N, N)


# SPLIT1_hatC_hatP
A_eg <- A
A_eg_split1 <- A_eg * M
# Set elements in A to NA where the corresponding element in M is 0
A_eg_split1_withna <- A_eg
A_eg_split1_withna[M == 0] <- NA

# rank cv
d_select_vec <- rep(NA, 10)
for(i_rank in 1:length(d_select_vec)){
  d_select_vec[i_rank] <- ECV.directed.Rank(A_eg_split1, ceiling((N)^(1/3)))$sse.rank
}
d_select <- max(2,getmode(d_select_vec))

scores_eg <- partition_score_split1(type='er', X=A_eg_split1_withna, r=d_select, c=0.1)
ss_eg <- scores_eg$senderScore
sr_eg <- scores_eg$receiverScore

# threshold for reference
rhat <- d_select + 5
evectors <- irlba(A_eg_split1, nu=rhat,nv=rhat)
Uk <- evectors$u
Vk <- evectors$v
dk <- evectors$d
Ehat <- A_eg_split1 - (Uk%*%diag(dk)%*%t(Vk))
Ehat_withna <- Ehat
Ehat_withna[M == 0] <- NA
sigma_tilde_withna <- max(sqrt(pmax(colMeans(Ehat_withna^2, na.rm = TRUE),
                                    rowMeans(Ehat_withna^2, na.rm = TRUE)) / 2))
cr_threshold <- (1/3) * (log(N))^0.001 * (log(N) * sigma_tilde_withna + 1 / sqrt(N)) / sqrt(N-1)
cs_threshold <- (1/3) * (log(N))^0.001 * (log(N) * sigma_tilde_withna + 1 / sqrt(N)) / sqrt(N-1)
network_contents_pred <- partitions(ss = ss_eg, sr = sr_eg, ts = cs_threshold, tr = cr_threshold)

#'@-figure-1-cloumn-3

graph <- graph_from_adjacency_matrix(A, mode = "directed", weighted = TRUE)
vertex_colors <- rep(rgb(1, 0.65, 0, alpha = 0.66), 144)
vertex_colors[c(network_contents_pred$Ps,network_contents_pred$P)] <- rgb(0.68, 0.85, 0.90, alpha = 0.86)
vertex_frame_colors <- rep(rgb(0.98, 0.5, 0.45, alpha = 0.66), 144)
vertex_frame_colors[c(network_contents_pred$Ps,network_contents_pred$P)] <- rgb(0.27, 0.51, 0.71, alpha = 0.86)
vertex_shapes <- rep("circle", 144)
vertex_shapes[c(network_contents_pred$Ps,network_contents_pred$P)] <- "square"
set.seed(3)
l <- layout_with_fr(graph)
plot.igraph(graph, 
            vertex.color=vertex_colors,
            vertex.frame.color=vertex_frame_colors,
            vertex.size=4, 
            vertex.label=NA,
            vertex.shape = vertex_shapes,
            edge.curved = 0.3,
            edge.width=0.2,
            edge.arrow.size=0.1,
            edge.arrow.width=0.2,
            edge.arrow.color="gray",
            edge.color="gray",
            layout=l)

vertex_colors <- rep(rgb(1, 0.65, 0, alpha = 0.66), 144)
vertex_colors[c(network_contents_pred$Pr,network_contents_pred$P)] <- rgb(0.68, 0.85, 0.90, alpha = 0.86)
vertex_frame_colors <- rep(rgb(0.98, 0.5, 0.45, alpha = 0.66), 144)
vertex_frame_colors[c(network_contents_pred$Pr,network_contents_pred$P)] <- rgb(0.27, 0.51, 0.71, alpha = 0.86)
vertex_shapes <- rep("circle", 144)
vertex_shapes[c(network_contents_pred$Pr,network_contents_pred$P)] <- "square"
plot.igraph(graph, 
            vertex.color=vertex_colors,
            vertex.frame.color=vertex_frame_colors,
            vertex.size=4, 
            vertex.label=NA,
            vertex.shape = vertex_shapes,
            edge.curved = 0.3,
            edge.width=0.2,
            edge.arrow.size=0.1,
            edge.arrow.width=0.2,
            edge.arrow.color="gray",
            edge.color="gray",
            layout=l)


#'@-figure-7-column-3

categ <- rep("normal", N)
categ[as.numeric(ranks[1:N]) <= 10] <- "top"  
categ[cs_P_in_history] <- "cs-p"
df <- data.frame(rowScore = ss_eg, columnScore = sr_eg,
                 Region = region[1:N],
                 Ranks = (as.numeric(ranks[1:N]))^(-0.8),
                 Type = pub_pri[1:N],
                 name = schools[1:N],
                 Category = categ
)

ggplot(df, aes((rowScore)^(1/3), (columnScore)^(1/3), color = Category, size = Ranks)) +
  geom_point(alpha = 0.6) +
  scale_color_manual(labels = c("CS-P", "", "Top"), values = c("salmon", "gray", "steelblue1")) +
  xlab("Sender Score") +
  ylab("Receiver Score") +
  ggtitle("History") +
  theme_bw() +
  xlim(-0.05, 1.28) +
  # ylim(0.13, 1.10) +
  theme(axis.text.y = element_text(size = 13),
        axis.title.y = element_text(vjust = 0.8, size = 13),
        axis.text.x = element_text(size = 13),
        axis.title.x = element_text(vjust = 0.8, size = 13),
        legend.title = element_text(size = 12),
        legend.text = element_text(size = 12,),
        plot.title = element_text(hjust = 0.5)
  ) +
  scale_y_continuous(labels = function(x) sprintf("%.2f", x)) +
  geom_hline(yintercept = (cr_threshold)^(1/3), linetype='dashed', color = "gold2") +
  geom_vline(xintercept = (cs_threshold)^(1/3), linetype='dashed',color = "gold2") +
  guides(size = FALSE, label = FALSE, 
         color = guide_legend(override.aes=list(label = "", size = 2.5)))


# SPLIT2_test_null_hypothesis

A_eg_split2 <- A_eg * (1 - M)
A_eg_split2_withna <- A_eg / max(A_eg)
A_eg_split2_withna[M == 1] <- NA
vec <- as.numeric(ranks[1:N])
B1 <- order(vec)[1:10]

P_pred <- union(network_contents_pred$Ps, network_contents_pred$P)
P_in_split2 <- A_eg_split2_withna[P_pred,] 
P_in_split2_vec <- na.omit(c(P_in_split2))
t_sample <- floor(length(P_in_split2_vec) / 10)


#'@-table-1-pvalue-for-history-sending-behavior

set.seed(1)
betting_test_pval( hatP = union(network_contents_pred$Ps, network_contents_pred$P), 
                   B = union(network_contents_pred$Ps, network_contents_pred$P),
                   mask = M,
                   t = min(t_sample, 100), 
                   alpha = 0.1, 
                   sender_score = ss_eg, 
                   receiver_score = sr_eg,
                   split1_withna = A_eg_split1_withna,
                   split2_withna = A_eg_split2_withna)

set.seed(1)
betting_test_pval( hatP = union(network_contents_pred$Ps, network_contents_pred$P), 
                   B = B1,
                   mask = M,
                   t = min(t_sample, 100), 
                   alpha = 0.1, 
                   sender_score = ss_eg, 
                   receiver_score = sr_eg,
                   split1_withna = A_eg_split1_withna,
                   split2_withna = A_eg_split2_withna)


set.seed(1)
betting_test_pval( hatP = union(network_contents_pred$Ps, network_contents_pred$P), 
                   B = cs_P_in_history,
                   mask = M,
                   t = min(t_sample, 100), 
                   alpha = 0.1, 
                   sender_score = ss_eg, 
                   receiver_score = sr_eg,
                   split1_withna = A_eg_split1_withna,
                   split2_withna = A_eg_split2_withna)

# p-values for figure 8
dele_top <- 39
hist_send_p_val <- rep(NA,dele_top)
set.seed(1)
for (ooo in 1:dele_top) {
  cs_Core_iter <- ordered_overlap_institutions_in_cs_core[ooo:39]
  cs_Core_in_hist <- which(Dataset_6_History_vertexlist$institution %in% cs_Core_iter)
  hist_send_p_val[ooo] <- betting_test_pval( hatP = union(network_contents_pred$Ps, 
                                                          network_contents_pred$P), 
                                             B = cs_Core_in_hist,  
                                             mask = M,
                                             t = min(t_sample, 100), 
                                             alpha = 0.1, 
                                             sender_score = ss_eg, 
                                             receiver_score = sr_eg,
                                             split1_withna = A_eg_split1_withna,
                                             split2_withna = A_eg_split2_withna)
}


#'@-figure-8-1st-plot

plot(c(0:(dele_top-1)), hist_send_p_val, pch = 16, type = "l", 
     col = "lightslateblue", ylim = c(0,0.8), lwd = 2, lty = 6,
     ylab = "p-value", xlab = expression("Index i for " * italic(B[i])),
     xlim = c(0,40), main = "Sending behavior")
lines(c(0:(dele_top-1)), bs_send_p_val, col = "orange1", lwd = 2, lty = 1)
lines(c(0:(dele_top-1)), cs_send_p_val, col = "steelblue2", lwd = 2, lty = 5)
abline(h = 0.05, lty = 2, lwd = 1.5, col = "lightcoral")
legend("topleft", legend = c("History", "Business", "Computer science"),
       col = c("lightslateblue", "orange1", "steelblue2"), lty = c(6, 1, 5), lwd = 2, 
       bty = "n")



P_pred <- union(network_contents_pred$Pr, network_contents_pred$P)
P_in_split2 <- t(A_eg_split2_withna)[P_pred,] 
P_in_split2_vec <- na.omit(c(P_in_split2))
t_sample <- floor(length(P_in_split2_vec) / 10)


#'@-table-1-pvalue-for-history-reveiving-behavior

set.seed(1)
betting_test_pval( hatP = union(network_contents_pred$Pr, network_contents_pred$P), 
                   B = union(network_contents_pred$Pr, network_contents_pred$P),
                   mask = t(M),
                   t = min(t_sample, 100), 
                   alpha = 0.1, 
                   sender_score = ss_eg, 
                   receiver_score = sr_eg,
                   split1_withna = t(A_eg_split1_withna),
                   split2_withna = t(A_eg_split2_withna))

set.seed(1)
betting_test_pval( hatP = union(network_contents_pred$Pr, network_contents_pred$P), 
                   B = B1,
                   mask = t(M),
                   t = min(t_sample, 100), 
                   alpha = 0.1, 
                   sender_score = ss_eg, 
                   receiver_score = sr_eg,
                   split1_withna = t(A_eg_split1_withna),
                   split2_withna = t(A_eg_split2_withna))


set.seed(1)
betting_test_pval( hatP = union(network_contents_pred$Pr, network_contents_pred$P), 
                   B = cs_P_in_history,
                   mask = t(M),
                   t = min(t_sample, 100), 
                   alpha = 0.1, 
                   sender_score = ss_eg, 
                   receiver_score = sr_eg,
                   split1_withna = t(A_eg_split1_withna),
                   split2_withna = t(A_eg_split2_withna))


#'@_topdown_with_selecting_overlap_of_three_fields
dele_top <- 39
hist_rece_p_val <- rep(NA,dele_top)
set.seed(1)
for (ooo in 1:dele_top) {
  cs_Core_iter <- ordered_overlap_institutions_in_cs_core[ooo:39]
  cs_Core_in_hist <- which(Dataset_6_History_vertexlist$institution %in% cs_Core_iter)
  hist_rece_p_val[ooo] <- betting_test_pval( hatP = union(network_contents_pred$Pr, 
                                                          network_contents_pred$P), 
                                             B = cs_Core_in_hist,  
                                             mask = t(M),
                                             t = min(t_sample, 100), 
                                             alpha = 0.1, 
                                             sender_score = ss_eg, 
                                             receiver_score = sr_eg,
                                             split1_withna = t(A_eg_split1_withna),
                                             split2_withna = t(A_eg_split2_withna))
}


#'@-figure-8-2nd-plot

plot(c(0:(dele_top-1)), hist_rece_p_val, pch = 16, type = "l", 
     col = "lightslateblue", ylim = c(0,0.39), lwd = 2, lty = 6,
     ylab = "p-value", xlab = expression("Index i for " * italic(B[i])),
     xlim = c(0,40), main = "Receiving behavior")
lines(c(0:(dele_top-1)), bs_rece_p_val, col = "orange1", lwd = 2, lty = 1)
lines(c(0:(dele_top-1)), cs_rece_p_val, col = "steelblue2", lwd = 2, lty = 5)
abline(h = 0.05, lty = 2, lwd = 1.5, col = "lightcoral")






