library(rstudioapi)
setwd(dirname(rstudioapi::getSourceEditorContext()$path))
source("source.R")

l1_val <- 0
l2_val <- 0
l3_val <- 0
c_val <- 0.3
nps_eg <- 100
nc_eg <- 500
npr_eg <- 200
np_eg <- 200
sim_type <- 'configuration'
K <- 100

result_degree_sender <- matrix(0, nc_eg+nps_eg+npr_eg+np_eg+1, 2)
result_degree_receiver <- matrix(0, nc_eg+nps_eg+npr_eg+np_eg+1, 2)
result_pagerank_sender <- matrix(0, nc_eg+nps_eg+npr_eg+np_eg+1, 2)
result_pagerank_receiver <- matrix(0, nc_eg+nps_eg+npr_eg+np_eg+1, 2)
result_directed_sender <- matrix(0, nc_eg+nps_eg+npr_eg+np_eg+1, 2)
result_directed_receiver <- matrix(0, nc_eg+nps_eg+npr_eg+np_eg+1, 2)
result_undirected_sender <- matrix(0, nc_eg+nps_eg+npr_eg+np_eg+1, 2)
result_undirected_receiver <- matrix(0, nc_eg+nps_eg+npr_eg+np_eg+1, 2)
result_cclust_TPR_FPR_sender <- matrix(0, 1, 2)
result_cclust_TPR_FPR_receiver <- matrix(0, 1, 2)
result_ase_TPR_FPR_sender <- matrix(0, 1, 2)
result_ase_TPR_FPR_receiver <- matrix(0, 1, 2)
result_dirThresh_TPR_FPR_sender <- matrix(0, 1, 2)
result_dirThresh_TPR_FPR_receiver <- matrix(0, 1, 2)
result_dirThresh_known_count_TPR_FPR_sender <- matrix(0, 1, 2)
result_dirThresh_known_count_TPR_FPR_receiver <- matrix(0, 1, 2)

set.seed(68)
info_W_eg <- gen_info_part(mtd=3, nps=nps_eg, nc=nc_eg, npr=npr_eg, l1=l1_val, l2=l2_val, l3=l3_val)
full_W_eg <- gen_W(type=sim_type, infoPart=info_W_eg, nps=nps_eg, nc=nc_eg, npr=npr_eg, np=np_eg,
                   c=c_val, ds.seed=apply(info_W_eg, 1, sum), dr.seed=apply(info_W_eg, 2, sum), 
                   pro=1)  #'@set-kappa(pro)={0.5,0.75,1}-for-plots
full_W_eg <- full_W_eg*0.08 
for(k in 1:K){
  A_eg <- gen_A(model_type=3, full_W_eg, p=1)
  d_select_vec <- rep(NA, 5)
  for(i_rank in 1:length(d_select_vec)){
    d_select_vec[i_rank] <- ECV.directed.Rank(A_eg, ceiling((nps_eg+nc_eg+npr_eg+np_eg)^(1/3)))$sse.rank
  }
  d_select <- max(2,getmode(d_select_vec))
  scores_eg <- partition_score_binary(type=sim_type, A=A_eg, r=d_select, c=0.1)
  ss_eg <- scores_eg$senderScore
  sr_eg <- scores_eg$receiverScore
  
  degree_ss_eg <- rowSums(A_eg)
  degree_sr_eg <- colSums(A_eg)
  
  pagerank_ss_eg <- pagerank(A=A_eg, eps=1e-08, d=0.85, E=rep(1/nrow(A_eg), nrow(A_eg)))
  pagerank_sr_eg <- pagerank(A=t(A_eg), eps=1e-08, d=0.85, E=rep(1/nrow(A_eg), nrow(A_eg)))
  
  res_degree <- ROC(ss=degree_ss_eg, sr=degree_sr_eg, nps=nps_eg, nc=nc_eg, npr=npr_eg, np=np_eg, plot=FALSE, correct=TRUE)
  result_degree_sender <- result_degree_sender + res_degree$FPR_TPR_sender
  result_degree_receiver <- result_degree_receiver + res_degree$FPR_TPR_receiver
  
  res_pagerank <- ROC(ss=pagerank_ss_eg, sr=pagerank_sr_eg, nps=nps_eg, nc=nc_eg, npr=npr_eg, np=np_eg, plot=FALSE, correct=TRUE)
  result_pagerank_sender <- result_pagerank_sender + res_pagerank$FPR_TPR_sender
  result_pagerank_receiver <- result_pagerank_receiver + res_pagerank$FPR_TPR_receiver
  
  res_directed <- ROC(ss=ss_eg, sr=sr_eg, nps=nps_eg, nc=nc_eg, npr=npr_eg, np=np_eg, plot=FALSE, correct=TRUE)
  result_directed_sender <- result_directed_sender + res_directed$FPR_TPR_sender
  result_directed_receiver <- result_directed_receiver + res_directed$FPR_TPR_receiver
  
  res_cclust <- lrSC(nps=nps_eg, nc=nc_eg, npr=npr_eg, np=np_eg, A=A_eg, k=2, d=d_select, normal=FALSE)
  result_cclust_TPR_FPR_sender <- result_cclust_TPR_FPR_sender + c(res_cclust$TPR_s, res_cclust$FPR_s)
  result_cclust_TPR_FPR_receiver <- result_cclust_TPR_FPR_receiver + c(res_cclust$TPR_r, res_cclust$FPR_r)
  
  res_ase <- adjSpeEmb(nps=nps_eg, nc=nc_eg, npr=npr_eg, np=np_eg, A=A_eg, k=2, d=d_select)
  result_ase_TPR_FPR_sender <- result_ase_TPR_FPR_sender + c(res_ase$TPR_s, res_ase$FPR_s)
  result_ase_TPR_FPR_receiver <- result_ase_TPR_FPR_receiver + c(res_ase$TPR_r, res_ase$FPR_r)
  
  rhat <- d_select + 5
  evectors <- irlba(A_eg, nu=rhat,nv=rhat)
  Uk <- evectors$u
  Vk <- evectors$v
  dk <- evectors$d
  Ehat <- A_eg - (Uk%*%diag(dk)%*%t(Vk))
  sigma_tilde <- max(sqrt(pmax(colSums(Ehat^2),rowSums(Ehat^2)) / (2*ncol(A_eg))))
  res_dirThresh <- sr_threshold(type=sim_type, nps=nps_eg, nc=nc_eg, npr=npr_eg, np=np_eg, ss=ss_eg, rs=sr_eg,
                                c=sigma_tilde, A=A_eg)
  result_dirThresh_TPR_FPR_sender <- result_dirThresh_TPR_FPR_sender + c(res_dirThresh$TPR_s, res_dirThresh$FPR_s)
  result_dirThresh_TPR_FPR_receiver <- result_dirThresh_TPR_FPR_receiver + c(res_dirThresh$TPR_r, res_dirThresh$FPR_r)
  
  res_dirThresh_known_count <- sr_threshold_known_count(nps=nps_eg, nc=nc_eg, npr=npr_eg, np=np_eg, ss=ss_eg, rs=sr_eg)
  result_dirThresh_known_count_TPR_FPR_sender <- result_dirThresh_known_count_TPR_FPR_sender + c(res_dirThresh_known_count$TPR_s, res_dirThresh_known_count$FPR_s)
  result_dirThresh_known_count_TPR_FPR_receiver <- result_dirThresh_known_count_TPR_FPR_receiver + c(res_dirThresh_known_count$TPR_r, res_dirThresh_known_count$FPR_r)
  
  A_eg_syme <- (A_eg + t(A_eg)) / 2 
  
  if(sim_type == 'er'){
    undirected_sr_eg <- Ours.ER.function(A_eg_syme, d_select)  
  }else{
    undirected_sr_eg <- Ours.Config.function(A_eg_syme, d_select)
  }
  
  if(sim_type == 'er'){
    undirected_ss_eg <- Ours.ER.function(t(A_eg_syme), d_select)
  }else{
    undirected_ss_eg <- Ours.Config.function(t(A_eg_syme), d_select)
  }
  
  res_undirected <- ROC(ss=undirected_ss_eg, sr=undirected_sr_eg, nps=nps_eg, nc=nc_eg, npr=npr_eg, np=np_eg, plot=FALSE, correct=TRUE)
  result_undirected_sender <- result_undirected_sender + res_undirected$FPR_TPR_sender
  result_undirected_receiver <- result_undirected_receiver + res_undirected$FPR_TPR_receiver
  
}


result_degree_sender <- result_degree_sender / K
result_degree_receiver <- result_degree_receiver / K
result_pagerank_sender <- result_pagerank_sender / K
result_pagerank_receiver <- result_pagerank_receiver / K
result_directed_sender <- result_directed_sender / K
result_directed_receiver <- result_directed_receiver / K
result_undirected_sender <- result_undirected_sender / K
result_undirected_receiver <- result_undirected_receiver / K
result_cclust_TPR_FPR_sender <- result_cclust_TPR_FPR_sender / K
result_cclust_TPR_FPR_receiver <- result_cclust_TPR_FPR_receiver / K
result_ase_TPR_FPR_sender <- result_ase_TPR_FPR_sender / K
result_ase_TPR_FPR_receiver <- result_ase_TPR_FPR_receiver / K
result_dirThresh_TPR_FPR_sender <- result_dirThresh_TPR_FPR_sender / K
result_dirThresh_TPR_FPR_receiver <- result_dirThresh_TPR_FPR_receiver / K
result_dirThresh_known_count_TPR_FPR_sender <- result_dirThresh_known_count_TPR_FPR_sender / K
result_dirThresh_known_count_TPR_FPR_receiver <- result_dirThresh_known_count_TPR_FPR_receiver / K


par(mfcol=c(2,3))

#'@-run-the-following-coe-three-times-for-kappa={0.5,0.75,1}
#'@-below-is-the-sampe-code-for-kappa=1

par(mar=c(4.1, 4.1, 2.1, 1.1)) 
plot(c(0,1), c(0,1), type='n', xlab='', ylab='', cex.lab=1.2, cex.axis=1.2, 
     main=expression(paste("Informative sender, ", kappa, " = 1")))
title(ylab="True Positive", line=2.3, cex.lab=1.2)
title(xlab="False Positive", line=2.3, cex.lab=1.2)
lines(result_directed_sender, col='red', lwd=2, lty=1)
lines(result_degree_sender, col=4, lwd=2, lty=4)
lines(result_pagerank_sender, col=5, lwd=2, lty=3)
lines(result_undirected_sender, col='orange', lwd=2, lty=2)
points(result_cclust_TPR_FPR_sender[1,2], result_cclust_TPR_FPR_sender[1,1], col='steelblue4', pch=8, lwd=2)
points(result_ase_TPR_FPR_sender[1,2], result_ase_TPR_FPR_sender[1,1], col='gold4', pch=6, lwd=2)
points(result_dirThresh_TPR_FPR_sender[1,2], result_dirThresh_TPR_FPR_sender[1,1], col='darkred', pch=1, lwd=2)
legend('bottomright', legend=c('Degree', 'PageRank', 'Undirected-CP', 'Directed-CP', 'Threshold','Co-clustering', 'ASE'), col=c(4, 5, 'orange', 'red', 'darkred', 'steelblue4', 'gold4', 'darkred'), lty=c(4,3,2,1,0,0,0,0), pch=c(-1, -1, -1, -1, 1, 8, 6, 1), lwd=2, cex=0.83, bg='white')
abline(a=0, b=1, lty=3, col='gray', lwd=1.5)


par(mar=c(4.1, 4.1, 2.1, 1.1)) 
plot(c(0,1), c(0,1), type='n', xlab='', ylab='', cex.lab=1.2, cex.axis=1.2, 
     main=expression(paste("Informative receiver, ", kappa, " = 1")))
title(ylab="True Positive", line=2.3, cex.lab=1.2)
title(xlab="False Positive", line=2.3, cex.lab=1.2)
lines(result_directed_receiver, col='red', lwd=2, lty=1)
lines(result_degree_receiver, col=4, lwd=2, lty=4)
lines(result_pagerank_receiver, col=5, lwd=2, lty=3)
lines(result_undirected_receiver, col='orange', lwd=2, lty=2)
points(result_cclust_TPR_FPR_receiver[1,2], result_cclust_TPR_FPR_receiver[1,1], col='steelblue4', pch=8, lwd=2)
points(result_ase_TPR_FPR_receiver[1,2], result_ase_TPR_FPR_receiver[1,1], col='gold4', pch=6, lwd=2)
points(result_dirThresh_TPR_FPR_receiver[1,2], result_dirThresh_TPR_FPR_receiver[1,1], col='darkred', pch=1, lwd=2)
abline(a=0, b=1, lty=3, col='gray', lwd=1.5)



