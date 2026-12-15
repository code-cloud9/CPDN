library(rstudioapi)
setwd(dirname(rstudioapi::getSourceEditorContext()$path))
source("source.R")

l1_val <- 0
l2_val <- 0
l3_val <- 0
c_val <- NA
nps_eg <- 0
nc_eg <- 0
npr_eg <- 0
np_eg <- 1000
sim_type <- 'er'
K <- 100
result_cclust_TPR_FPR_receiver <- matrix(0, 1, 2)
result_ase_TPR_FPR_receiver <- matrix(0, 1, 2)
result_dirThresh_TPR_FPR_receiver <- matrix(0, 1, 2)

set.seed(68)
c_val <- 0.4*0.8
full_W_eg <- matrix(c_val, np_eg, np_eg)
full_W_eg <- full_W_eg*0.1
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
  
  res_cclust <- lrSC_all_P(nps=nps_eg, nc=nc_eg, npr=npr_eg, np=np_eg, A=A_eg, k=2, d=d_select, normal=FALSE)
  result_cclust_TPR_FPR_receiver <- result_cclust_TPR_FPR_receiver + c(0, res_cclust$FPR_r)
  
  res_ase <- adjSpeEmb_all_P(nps=nps_eg, nc=nc_eg, npr=npr_eg, np=np_eg, A=A_eg, k=2, d=d_select)
  result_ase_TPR_FPR_receiver <- result_ase_TPR_FPR_receiver + c(0, res_ase$FPR_r)
  
  rhat <- d_select + 5
  evectors <- irlba(A_eg, nu=rhat,nv=rhat)
  Uk <- evectors$u
  Vk <- evectors$v
  dk <- evectors$d
  Ehat <- A_eg - (Uk%*%diag(dk)%*%t(Vk))
  sigma_tilde <- max(sqrt(pmax(colSums(Ehat^2),rowSums(Ehat^2)) / (2*ncol(A_eg))))
  res_dirThresh <- sr_threshold_all_P(type=sim_type, nps=nps_eg, nc=nc_eg, npr=npr_eg, np=np_eg, ss=ss_eg, rs=sr_eg,
                                c=sigma_tilde, A=A_eg)
  result_dirThresh_TPR_FPR_receiver <- result_dirThresh_TPR_FPR_receiver + c(0, res_dirThresh$FPR_r)
}

result_cclust_TPR_FPR_receiver <- result_cclust_TPR_FPR_receiver / K
result_ase_TPR_FPR_receiver <- result_ase_TPR_FPR_receiver / K
result_dirThresh_TPR_FPR_receiver <- result_dirThresh_TPR_FPR_receiver / K

#'@-table-S2-column-2-accuracy

1-result_cclust_TPR_FPR_receiver
1-result_ase_TPR_FPR_receiver
1-result_dirThresh_TPR_FPR_receiver







