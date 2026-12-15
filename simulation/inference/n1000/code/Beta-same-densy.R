library(doParallel)
source("source.R")

l1_val <- 0
l2_val <- 0
l3_val <- 0
c_val <- NA

nps_eg <- 100
nc_eg <- 500
npr_eg <- 200
np_eg <- 200
np_eg <- 200
N <- nps_eg + nc_eg + npr_eg + np_eg

sim_type <- 'er'

c_ratios <- c(0, 0.2, 0.4, 0.6, 0.8)
n_reps <- 1000
estimated_P <- TRUE

print('=================')
print('power')
print('=================')

set.seed(68)
for (c_ratio in c_ratios){

  print(paste('sig =', c_ratio))

  sig <- c_ratio
  c_val <- 0.5
  set.seed(68)
  part_1 <- (nc_eg + npr_eg) %/% 2
  part_2 <- nc_eg + npr_eg - part_1
  info_W_eg <- matrix(mapply(runif, n = 1,
                             min = c(rep((0.9 + sig) * c_val, (nps_eg+nc_eg)*part_1),
                                     rep((0.9 - sig) * c_val, (nps_eg+nc_eg)*part_2)),
                             max = c(rep((1.1 + sig) * c_val, (nps_eg+nc_eg)*part_1),
                                     rep((1.1 - sig) * c_val, (nps_eg+nc_eg)*part_2))),
                      nrow = nc_eg+npr_eg, byrow = TRUE)
  info_W_eg <- info_W_eg[sample(nrow(info_W_eg)), ]

  full_W_eg <- gen_W(type=sim_type, infoPart=info_W_eg, nps=nps_eg, nc=nc_eg, npr=npr_eg, np=np_eg,
                     c=c_val, ds.seed=NA, dr.seed=NA, pro=NA)
  full_W_eg <- full_W_eg * 1.0
  mu_para <- as.vector(full_W_eg)
  Sigma_matrix <- matrix(mapply(runif, n = 1,
                                min = mu_para * (1-mu_para) / 2,
                                max = mu_para * (1-mu_para)),
                         nrow = N)
  var_para <- as.vector(Sigma_matrix)
  a_para <- ((1 - mu_para) / var_para - 1 / mu_para) * mu_para ^ 2
  b_para <- a_para * (1 / mu_para - 1)

  rej_save <- foreach(i = 1:n_reps, .combine = 'c') %dopar% {

    A_eg <- matrix(rbeta(N^2, a_para, b_para), nrow = N)

    M <- matrix(rbinom(N^2, 1, 0.5), N, N)

    if (estimated_P) {

      A_eg_split1 <- A_eg * M
      A_eg_split1_withna <- A_eg
      A_eg_split1_withna[M == 0] <- NA

      d_select_vec <- rep(NA, 5)
      for(i_rank in 1:length(d_select_vec)){
        d_select_vec[i_rank] <- ECV.directed.Rank(A_eg_split1, ceiling((N)^(1/3)))$sse.rank
      }
      d_select <- max(2,getmode(d_select_vec))

      scores_eg <- partition_score_split1(type=sim_type, X=A_eg_split1_withna, r=d_select, c=0.1)
      ss_eg <- scores_eg$senderScore
      sr_eg <- scores_eg$receiverScore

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
      cs_thresh <- (1/1.5) * (log(N))^0.001 * (log(N) * sigma_tilde_withna + 1 / sqrt(N)) / sqrt(N-1)
      cr_thresh <- (1/1.5) * (log(N))^0.001 * (log(N) * sigma_tilde_withna + 1 / sqrt(N)) / sqrt(N-1)

      network_contents_pred <- partitions(ss = ss_eg, sr = sr_eg, ts = cs_thresh, tr = cr_thresh)

      A_eg_split2_withna <- A_eg / max(A_eg)
      A_eg_split2_withna[M == 1] <- NA

      P_pred <- union(network_contents_pred$Ps, network_contents_pred$P)

      if (length(P_pred) == 0) {

        return(NA)

      } else{

        P_in_split2 <- A_eg_split2_withna[P_pred,]
        P_in_split2_vec <- na.omit(c(P_in_split2))
        t_sample <- floor(length(P_in_split2_vec) / 10)

        betting_test( hatP = union(network_contents_pred$Ps, network_contents_pred$P),
                      B = c(101:110),
                      mask = M,
                      t = min(t_sample, 100),
                      alpha = 0.1,
                      sender_score = ss_eg,
                      receiver_score = sr_eg,
                      split1_withna = A_eg_split1_withna,
                      split2_withna = A_eg_split2_withna)
      }

    } else {

      A_eg_split1 <- A_eg * M
      A_eg_split1_withna <- A_eg
      A_eg_split1_withna[M == 0] <- NA

      d_select_vec <- rep(NA, 5)
      for(i_rank in 1:length(d_select_vec)){
        d_select_vec[i_rank] <- ECV.directed.Rank(A_eg_split1, ceiling((N)^(1/3)))$sse.rank
      }
      d_select <- max(2,getmode(d_select_vec))

      scores_eg <- partition_score_split1(type=sim_type, X=A_eg_split1_withna, r=d_select, c=0.1)
      ss_eg <- scores_eg$senderScore
      sr_eg <- scores_eg$receiverScore

      A_eg_split2_withna <- A_eg / max(A_eg)
      A_eg_split2_withna[M == 1] <- NA

      betting_test( hatP = union(c(1:nps_eg), c((nps_eg + nc_eg + npr_eg + 1):N)),
                    B = c(101:110),
                    mask = M,
                    t = 100,
                    alpha = 0.1,
                    sender_score = ss_eg,
                    receiver_score = sr_eg,
                    split1_withna = A_eg_split1_withna,
                    split2_withna = A_eg_split2_withna)
    }

  }

  print(sum(rej_save == 1) / n_reps)
  print(sum(na.omit(rej_save) == 1) / n_reps)
  print(n_reps - length(na.omit(rej_save)))

}
