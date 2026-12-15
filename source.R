library(irlba)


gen_info_part <- function(mtd, nps, nc, npr, l1=3, l2=4, l3=0){
  ###'@param mtd: generating method
  ###'@param nc: number of nodes in C:=core
  ###'@param nps: number of nodes in Ps
  ###'@param npr: number of nodes in Pr
  ###'@param l1: poisson parameter in a_i
  ###'@param l2: poisson parameter in b_j
  ###'@param l3: add a constant
  ###'@param l4: scale a_i+b_j
  
  if (mtd == 6) {
    N <- nps + nc + npr
    W <- outer(runif(N)*l1*2,runif(N)*l2*2,"+") + l3
    W[(nps+1):N,1:(N-npr)]
  } else if (mtd == 2) {
    N <- nps + nc + npr
    W <- outer(rpois(N, l1),rpois(N, l2),"+") + l3
    W[(nps+1):N,1:(N-npr)]
  } else if (mtd == 1) {
    N <- nps + nc + npr
    W <- outer(1.4*runif(N)+l1-0.7,1.6*runif(N)+l2-0.8,"+") + l3
    W[(nps+1):N,1:(N-npr)]
  } else if (mtd == 3){
    N <- nps + nc + npr
    x <- runif(N)
    W <- sapply(x, function(y){sin(5*pi*(x+2*y-1)+1)/2+0.5})
    W[(nps+1):N,1:(N-npr)]
  } else if (mtd == 4){
    N <- nps + nc + npr
    x <- runif(N)
    W <- sapply(x, function(y){1/(1+exp(15*(0.8*abs(y-x))^(4/5)-0.1))})
    W[(nps+1):N,1:(N-npr)] 
  } else if (mtd == 5){
    N <- nps + nc + npr
    x <- runif(N)
    W <- sapply(x, function(y){(30/(1+exp(15*(0.8*abs(y-x))^(4/5)-0.1)))})
    W[(nps+1):N,1:(N-npr)]
  }
  
}


gen_W <- function(type=c('configuration', 'er'), infoPart, nps, nc, npr, np, c, ds.seed, dr.seed, pro=0.8){
  ###'@param type: periphery type
  ###'@param infoPart: outcome from gen_info_part() 
  ###'@param nc: number of nodes in C:=core
  ###'@param nps: number of nodes in Ps
  ###'@param npr: number of nodes in Pr
  ###'@param np: number of nodes in P
  ###'@param c: constant for ER type model
  ###'@param ds.seed;dr.seed: sender or receiver degree seed
  ###'@param pro: for "configuration-type": periphery avg col/row weight : core avg col/row weight
  
  N <- nps + nc + npr + np
  if( type == 'er' ){
    W <- matrix(c, N, N)
  }else{
    ds1 <- apply(infoPart, 1, sum)
    dr1 <- apply(infoPart, 2, sum)
    ds2_temp <- sample(ds.seed, (nps+np), replace=TRUE)
    ds2 <- ds2_temp*mean(ds1)*pro/mean(ds2_temp)
    dr2_temp <- sample(dr.seed, (npr+np), replace=TRUE)
    dr2 <- dr2_temp*mean(dr1)*pro/mean(dr2_temp)
    W <- c(ds2[1:nps], ds1, ds2[(nps+1):(nps+np)]) %*% t(c(dr1, dr2)) / sum(ds1)
  }
  W[(nps+1):(nps+nc+npr),1:(nps+nc)] <- infoPart
  W
}


gen_A <- function(model_type, W, p=0.8){
  if (model_type == 1) {
    N <- ncol(W)
    A <- matrix(rpois(N^2, as.vector(W)), nrow = N)
    A
  } else if (model_type == 2){
    N <- ncol(W)
    A <- matrix(ifelse(rbinom(N^2, size = 1, prob = p) > 0, 0, rpois(N^2, as.vector(W))), nrow = N)
    A
  } else if (model_type == 3){
    N <- ncol(W)
    A <- matrix(rbinom(N^2, size = 1, as.vector(W)), nrow = N)
    A
  }
}


ECV.directed.Rank <- function(A,max.K,B=3,holdout.p=0.2,weighted=TRUE){
  n <- nrow(A)
  edge.index <- 1:n^2
  edge.n <- length(edge.index)
  holdout.index.list <- list()
  holdout.n <- floor(holdout.p*edge.n)
  
  for(j in 1:B){
    holdout.index.list[[j]] <- sample(x=edge.n,size=holdout.n)
  }
  result <- lapply(holdout.index.list,missing.directed.Rank.fast.all,A=A,max.K=max.K,p.sample=1-holdout.p,weighted=weighted)
  sse.mat <- roc.auc.mat <- matrix(0,nrow=B,ncol=max.K)
  
  for(b in 1:B){
    roc.auc.mat[b,] <- result[[b]]$roc.auc
    sse.mat[b,] <- result[[b]]$sse
  }
  
  if(!weighted){
    auc.seq <- colMeans(roc.auc.mat)
  }else{
    auc.seq <- rep(NA,max.K)
  }
  sse.seq <- colMeans(sse.mat)
  return(list(sse.rank=which.min(sse.seq),auc.rank=which.max(auc.seq),auc=auc.seq,sse=sse.seq))
}


missing.directed.Rank.fast.all <- function(holdout.index,A,max.K,p.sample=NULL,weighted=TRUE){
  n <- nrow(A)
  A.new <- A
  A.new[holdout.index] <- NA
  if(is.null(p.sample)){
    p.sample <- 1-length(holdout.index)/n^2
  }
  degrees <- colSums(A.new,na.rm=TRUE)
  no.edge <- 0
  no.edge <- sum(degrees==0)
  
  Omega <- which(is.na(A.new))
  imputed.A <- list()
  sse <- roc.auc <- rep(0,max.K)
  SVD.result <- iter.SVD.core.fast.all(A.new,max.K,p.sample=p.sample)
  
  for(k in 1:max.K){
    tmp.est <- SVD.result[[k]]
    A.approx <- tmp.est$A.thr
    response <- A[Omega]
    predictors <- A.approx[Omega]
    if(!weighted){
      aa <- roc(predictions=predictors,labels=factor(response))
      roc.auc[k] <- auc(aa)
    }
    sse[k] <- mean((response-predictors)^2)
    imputed.A[[k]] <- A.approx
  }
  return(list(roc.auc=roc.auc,imputed.A=imputed.A,Omega=Omega,sse=sse))
}


iter.SVD.core.fast.all <- function(A,Kmax,tol=1e-5,max.iter=100,sparse=TRUE,init=NULL,verbose=FALSE,tau=0,p.sample=1){
  if(sparse) A <- Matrix(A,sparse=TRUE)
  avg.p <- mean(as.numeric(A),na.rm=TRUE)
  cap <- 1
  A[which(is.na(A))] <- 0
  A <- A/p.sample
  svd.new <- irlba(A,nu=Kmax,nv=Kmax)
  result <- list()
  for(K in 1:Kmax){
    if(K==1){
      A.new <- svd.new$d[1]*matrix(svd.new$u[,1],ncol=1)%*%t(matrix(svd.new$v[,1],ncol=1))
    }else{
      A.new <- A.new + svd.new$d[K]*matrix(svd.new$u[,K],ncol=1)%*%t(matrix(svd.new$v[,K],ncol=1))
    }
    A.new.thr <- A.new
    A.new.thr[A.new < 0+tau] <- 0+tau
    A.new.thr[A.new >cap] <- cap
    tmp.SVD <- list(u=svd.new$u[,1:K],v=svd.new$v[,1:K],d=svd.new$d[1:K])
    result[[K]] <- list(iter=NA,SVD=tmp.SVD,A=A.new,err.seq=NA,A.thr=A.new.thr)
  }
  return(result)
}


getmode <- function(v){
  uniqv <- unique(v)
  uniqv[which.max(tabulate(match(v, uniqv)))]
}


USVT_est <- function(A, r){
  ###'@param A: adjacency matrix
  ###'@param r: approximation rank for smoothing
  
  eA = svd(A)
  od = sort(eA$d,decreasing=TRUE)
  thr = od[r]
  idxthr = which(eA$d>=thr)
  
  if (length(idxthr)==1){
    W = outer(eA$u[,idxthr],eA$v[,idxthr])*eA$d[idxthr]
  } else {
    W = (eA$u[,idxthr] %*% diag(eA$d[idxthr]) %*% t(eA$v[,idxthr]))
  }
  W[which(W<=0)] <- 0
  W
}


USVT_binary_est <- function(A, r){
  ###'@param A: adjacency matrix
  ###'@param r: approximation rank for smoothing
  
  eA = svd(A)
  od = sort(eA$d,decreasing=TRUE)
  thr = od[r]
  idxthr = which(eA$d>=thr)
  
  if (length(idxthr)==1){
    W = outer(eA$u[,idxthr],eA$v[,idxthr])*eA$d[idxthr]
  } else {
    W = (eA$u[,idxthr] %*% diag(eA$d[idxthr]) %*% t(eA$v[,idxthr]))
  }
  W[which(W>=1)] <- 1
  W[which(W<=0)] <- 0
  W
}


partition_score <- function(type=c('configuration', 'er'), A, r, c=0.1){
  ###'@param type: algorithm type
  ###'@param A: adjacency matrix
  ###'@param r: approximation rank for smoothing
  ###'@param c: lower bound for degree sum
  
  W <- USVT_est(A, r)
  if( type == 'er' ){
    s_w <- apply(W, 1, sd, na.rm=TRUE)
    r_w <- apply(W, 2, sd, na.rm=TRUE)
    list(senderScore = s_w, receiverScore = r_w, W = W)
  }else{
    ds <- apply(A, 1, sum, na.rm = TRUE)
    ds[ds==0] <- c
    dr <- apply(A, 2, sum, na.rm = TRUE)
    dr[dr==0] <- c
    D_s <- diag(1 / ds)
    D_r <- diag(1 / dr)
    s_w <- apply(W %*% D_r, 1, sd, na.rm = TRUE)
    r_w <- apply(D_s %*% W, 2, sd, na.rm = TRUE)
    list(senderScore = s_w, receiverScore = r_w, W = W)
  }
}


partition_score_binary <- function(type=c('configuration', 'er'), A, r, c=0.1){
  ###'@param type: algorithm type
  ###'@param A: adjacency matrix
  ###'@param r: approximation rank for smoothing
  ###'@param c: lower bound for degree sum
  
  W <- USVT_binary_est(A, r)
  if( type == 'er' ){
    s_w <- apply(W, 1, sd, na.rm=TRUE)
    r_w <- apply(W, 2, sd, na.rm=TRUE)
    list(senderScore = s_w, receiverScore = r_w, W = W)
  }else{
    ds <- apply(A, 1, sum, na.rm = TRUE)
    ds[ds==0] <- c
    dr <- apply(A, 2, sum, na.rm = TRUE)
    dr[dr==0] <- c
    D_s <- diag(1 / ds)
    D_r <- diag(1 / dr)
    s_w <- apply(W %*% D_r, 1, sd, na.rm = TRUE)
    r_w <- apply(D_s %*% W, 2, sd, na.rm = TRUE)
    list(senderScore = s_w, receiverScore = r_w, W = W)
  }
}


partitions <- function(ss, sr, ts, tr){
  ###'@param ss: scores of senders 
  ###'@param sr: scores of receivers
  ###'@param ss: threshold of senders 
  ###'@param sr: threshold of receivers
  
  N <- length(ss)
  idx_set <- c(1:N)
  P_Ps <- which(ss < ts)
  P_Pr <- which(sr < tr)
  Core <- idx_set[!idx_set %in% union(P_Ps, P_Pr)]   
  P <- intersect(P_Ps, P_Pr)
  Ps <- P_Ps[!P_Ps %in% P] 
  Pr <- P_Pr[!P_Pr %in% P] 
  list(Core = Core, Ps = Ps, Pr = Pr, P = P)
}


ROC <- function(ss, sr, nps, nc, npr, np, plot=FALSE, correct=FALSE){
  ###'@param ss: scores of senders 
  ###'@param sr: scores of receivers
  ###'@param nc: number of nodes in C:=core
  ###'@param nps: number of nodes in Ps
  ###'@param npr: number of nodes in Pr
  ###'@param np: number of nodes in P
  # plot: if true, a ROC curve will be plotted; otherwise, only AUC is returned.
  # correct: if true, the AUC is always greater than 0.5
  
  idx_s <- c(rep(FALSE, nps), rep(TRUE, (nc + npr)), rep(FALSE, np))  
  idx_r <- c(rep(TRUE, (nc + nps)), rep(FALSE, (np + npr)))  
  
  ss <- as.numeric(ss)
  n1_s <- sum(idx_s)
  n2_s <- length(ss) - n1_s
  o_s <- order(ss, decreasing = TRUE)
  score_s <- ss[o_s]
  idx_s <- idx_s[o_s]
  TPR_s <- rep(0, length(ss)+1)
  FPR_s <- rep(0, length(ss)+1)
  for(i in 1:length(score_s)){
    TPR_s[i+1] <- sum(idx_s[1:i]) / n1_s
    FPR_s[i+1] <- sum(!idx_s[1:i]) / n2_s
  }
  auc_s = sum(diff(FPR_s) * TPR_s[-length(TPR_s)])
  if(correct & auc_s < 0.5){
    auc_s = 1 - auc_s
    TPR_s = 1 - TPR_s[length(TPR_s):1]
    FPR_s = 1 - FPR_s[length(FPR_s):1]
  }

  sr <- as.numeric(sr)
  n1_r <- sum(idx_r)
  n2_r <- length(sr) - n1_r
  o_r <- order(sr, decreasing = TRUE)
  score_r <- sr[o_r]
  idx_r <- idx_r[o_r]
  TPR_r <- rep(0, length(sr)+1)
  FPR_r <- rep(0, length(sr)+1)
  for(i in 1:length(score_r)){
    TPR_r[i+1] <- sum(idx_r[1:i]) / n1_r
    FPR_r[i+1] <- sum(!idx_r[1:i]) / n2_r
  }
  auc_r = sum(diff(FPR_r) * TPR_r[-length(TPR_r)])
  if(correct & auc_r < 0.5){
    auc_r = 1 - auc_r
    TPR_r = 1 - TPR_r[length(TPR_r):1]
    FPR_r = 1 - FPR_r[length(FPR_r):1]
  }
  if(plot){
    par(mfrow=c(1,2))
    plot(FPR_s, TPR_s, type = 'l', main = "sender score")
    text(0.75,0.2, paste('AUC =', auc_s))
    plot(FPR_r, TPR_r, type = 'l', main = "receiver score")
    text(0.75,0.2, paste('AUC =', auc_r))
  }
  
  list('AUC_sender' = auc_s, 'FPR_TPR_sender' = cbind(FPR_s, TPR_s),
       'AUC_receiver' = auc_r, 'FPR_TPR_receiver' = cbind(FPR_r, TPR_r))
}


sr_threshold <- function(type=c('configuration', 'er'), nps, nc, npr, np, ss, rs, c, A){
  N <- nps + nc + npr + np
  if( type == 'er' ){
      ct_s <- (1/2.5) * (log(N))^0.001 * (log(N) * c + 1 / sqrt(N)) / sqrt(N-1)  
      ct_r <- (1/2.5) * (log(N))^0.001 * (log(N) * c + 1 / sqrt(N)) / sqrt(N-1)  
  }else{
      ct_s <- (2.5) * (log(N))^0.001 * ((log(N) * c + 1 / sqrt(N) + sqrt(log(N))) / max(A) / N) / sqrt(N-1) 
      ct_r <- (2.5) * (log(N))^0.001 * ((log(N) * c + 1 / sqrt(N) + sqrt(log(N))) / max(A) / N) / sqrt(N-1)
  }

  TPR_s <- length(intersect(which(ss>ct_s), c((nps + 1):(nps + nc + npr)))) / (nc + npr)
  FPR_s <- length(intersect(which(ss>ct_s), c(c(1:nps), c((nps + nc + npr + 1):(nps + nc + npr + np))))) / (np + nps)
  TPR_r <- length(intersect(which(rs>ct_r), c(1:(nps + nc)))) / (nc + nps)
  FPR_r <- length(intersect(which(rs>ct_r), c((nps + nc + 1):(nps + nc + npr + np)))) / (np + npr)
  
  list(TPR_s = TPR_s, 
       FPR_s = FPR_s,
       TPR_r = TPR_r,
       FPR_r = FPR_r)
}


sr_threshold_missing_Pr <- function(type=c('configuration', 'er'), nps, nc, npr, np, ss, rs, c, A){
  N <- nps + nc + npr + np
  if( type == 'er' ){
    ct_s <- (1/2.5) * (log(N))^0.001 * (log(N) * c + 1 / sqrt(N)) / sqrt(N-1)  
    ct_r <- (1/2.5) * (log(N))^0.001 * (log(N) * c + 1 / sqrt(N)) / sqrt(N-1)  
  }else{
    ct_s <- (2.5) * (log(N))^0.001 * ((log(N) * c + 1 / sqrt(N) + sqrt(log(N))) / max(A) / N) / sqrt(N-1)  
    ct_r <- (2.5) * (log(N))^0.001 * ((log(N) * c + 1 / sqrt(N) + sqrt(log(N))) / max(A) / N) / sqrt(N-1)
  }
  TPR_r <- length(intersect(which(rs>ct_r), c(1:(nps + nc)))) / (nc + nps)
  list(TPR_r = TPR_r)
}


sr_threshold_all_P <- function(type=c('configuration', 'er'), nps, nc, npr, np, ss, rs, c, A){
  N <- nps + nc + npr + np
  if( type == 'er' ){
    ct_s <- (1/2.5) * (log(N))^0.001 * (log(N) * c + 1 / sqrt(N)) / sqrt(N-1)  
    ct_r <- (1/2.5) * (log(N))^0.001 * (log(N) * c + 1 / sqrt(N)) / sqrt(N-1)  
  }else{
    ct_s <- (2.5) * (log(N))^0.001 * ((log(N) * c + 1 / sqrt(N) + sqrt(log(N))) / max(A) / N) / sqrt(N-1) 
    ct_r <- (2.5) * (log(N))^0.001 * ((log(N) * c + 1 / sqrt(N) + sqrt(log(N))) / max(A) / N) / sqrt(N-1)
  }
  FPR_r <- length(intersect(which(rs>ct_r), c((nps + nc + 1):(nps + nc + npr + np)))) / (np + npr)
  list(FPR_r = FPR_r)
}


sr_threshold_known_count <- function(nps, nc, npr, np, ss, rs){
  N <- nps + nc + npr + np
  ct_s <- sort(ss)[(nps + np)]
  ct_r <- sort(rs)[(npr + np)]
  TPR_s <- length(intersect(which(ss>ct_s), c((nps + 1):(nps + nc + npr)))) / (nc + npr)
  FPR_s <- length(intersect(which(ss>ct_s), c(c(1:nps), c((nps + nc + npr + 1):(nps + nc + npr + np))))) / (np + nps)
  TPR_r <- length(intersect(which(rs>ct_r), c(1:(nps + nc)))) / (nc + nps)
  FPR_r <- length(intersect(which(rs>ct_r), c((nps + nc + 1):(nps + nc + npr + np)))) / (np + npr)
  
  list(TPR_s = TPR_s, 
       FPR_s = FPR_s,
       TPR_r = TPR_r,
       FPR_r = FPR_r)
}


# ****************************
# Undirected method
# ****************************
Ours.ER.function <- function(A, r=3){
  r = max(r, 2)
  svd.fit.A = irlba(A, nv=r+3, nu=r+3, maxit=100000)
  Sigma = diag(svd.fit.A$d[1:r], nrow=r)
  u = svd.fit.A$u[,1:r,drop=FALSE]
  v = svd.fit.A$v[,1:r,drop=FALSE]
  v_ = t( t(v) - apply(v, 2, mean) )
  temp.mat = Sigma %*% t(v_) %*% v_ %*% Sigma
  retval = sapply(1:nrow(A), function(i){u[i,,drop=FALSE] %*% temp.mat %*% t(u[i,,drop=FALSE])})
  return(sqrt(retval))
}


Ours.Config.function <- function(A, d=3){
  d = max(d, 2)
  svd.fit = irlba(A, nv=min(d+3, nrow(A)), maxit = 10000)
  A.recon = svd.fit$u[,1:d,drop=FALSE] %*% diag(svd.fit$d[1:d], nrow=d) %*% t( svd.fit$v[,1:d,drop=FALSE] )
  A.recon.normal = A.recon %*% diag( 1/rowSums(A) )
  apply(A.recon.normal, 1, sd) * sqrt(nrow(A)-1)
}


# ****************************
# Page rank
# ****************************
pagerank <- function(A, eps=1e-08, d=0.85, E=rep(1/nrow(A), nrow(A))){
  v <- runif(ncol(A))
  v <- v/sum(v)
  last_v <- rep(1,ncol(A))*100
  A <- as.matrix(A)
  for(i in 1:ncol(A)){
    s <- sum(A[,i])
    if(s!=0){
      A[,i] <- A[,i] / s
    }
  }
  while(sqrt(sum((v-last_v)^2)) > eps){
    last_v <- v
    v <- d* A %*% v + (1-d)* E
  }
  as.numeric(v)
}


# *************
# Co-clustering
# *************
lrSC <- function(nps, nc, npr, np, A, k=2, d, normal=FALSE) {
  SVD <- irlba(A, nv = d+1, nu = d+1)
  V <- SVD$v[,1:d, drop=FALSE]
  U <- SVD$u[,1:d, drop=FALSE]
  if (normal) {
    Vnorm <- apply(V, 1, function(x) sqrt(sum(x^2)))
    V <- V/(0.001 + Vnorm)
    Unorm <- apply(U, 1, function(x) sqrt(sum(x^2)))
    U <- U/(0.001 + Unorm)
  }
  km_r <- kmeans(V, centers = k, iter.max = 20)
  km_s <- kmeans(U, centers = k, iter.max = 20)

  TPR_s <- length(intersect(which(km_s$cluster==1), c((nps + 1):(nps + nc + npr)))) / (nc + npr)
  FPR_s <- length(intersect(which(km_s$cluster==1), c(c(1:nps), c((nps + nc + npr + 1):(nps + nc + npr + np))))) / (np + nps)
  TPR_r <- length(intersect(which(km_r$cluster==1), c(1:(nps + nc)))) / (nc + nps)
  FPR_r <- length(intersect(which(km_r$cluster==1), c((nps + nc + 1):(nps + nc + npr + np)))) / (np + npr)
  
  if(TPR_r < FPR_r){
    TPR_r <- 1 - TPR_r
    FPR_r <- 1 - FPR_r
  }
  
  if(TPR_s < FPR_s){
    TPR_s <- 1 - TPR_s
    FPR_s <- 1 - FPR_s
  }
  
  list(TPR_s = TPR_s, 
       FPR_s = FPR_s,
       TPR_r = TPR_r,
       FPR_r = FPR_r)
  }


lrSC_missing_Pr <- function(nps, nc, npr, np, A, k=2, d, normal=FALSE) {
  SVD <- irlba(A, nv = d+1, nu = d+1)
  V <- SVD$v[,1:d, drop=FALSE]
  U <- SVD$u[,1:d, drop=FALSE]
  if (normal) {
    Vnorm <- apply(V, 1, function(x) sqrt(sum(x^2)))
    V <- V/(0.001 + Vnorm)
    Unorm <- apply(U, 1, function(x) sqrt(sum(x^2)))
    U <- U/(0.001 + Unorm)
  }
  km_r <- kmeans(V, centers = k, iter.max = 20)
  km_s <- kmeans(U, centers = k, iter.max = 20)
  
  TPR_r <- length(intersect(which(km_r$cluster==1), c(1:(nps + nc)))) / (nc + nps)
  
  if(TPR_r < 0.5){
    TPR_r <- 1 - TPR_r
  }
  
  list(TPR_r = TPR_r)
}


lrSC_all_P <- function(nps, nc, npr, np, A, k=2, d, normal=FALSE) {
  SVD <- irlba(A, nv = d+1, nu = d+1)
  V <- SVD$v[,1:d, drop=FALSE]
  U <- SVD$u[,1:d, drop=FALSE]
  if (normal) {
    Vnorm <- apply(V, 1, function(x) sqrt(sum(x^2)))
    V <- V/(0.001 + Vnorm)
    Unorm <- apply(U, 1, function(x) sqrt(sum(x^2)))
    U <- U/(0.001 + Unorm)
  }
  km_r <- kmeans(V, centers = k, iter.max = 20)
  km_s <- kmeans(U, centers = k, iter.max = 20)
  
  FPR_r <- length(intersect(which(km_r$cluster==1), c((nps + nc + 1):(nps + nc + npr + np)))) / (np + npr)
  
  if(FPR_r > 0.5){
    FPR_r <- 1 - FPR_r
  }
  
  list(FPR_r = FPR_r)
}


# **********
# ASE method
# **********
adjSpeEmb <- function(nps, nc, npr, np, A, k=2, d) {
  SVD <- irlba(A, nv = d+1, nu = d+1)
  V <- SVD$v[,1:d, drop=FALSE]
  U <- SVD$u[,1:d, drop=FALSE]
  sigv <- SVD$d[1:d]
  Vemb <- V %*% diag(sqrt(sigv))
  Uemb <- U %*% diag(sqrt(sigv))
  km_r <- kmeans(Vemb, centers = k, iter.max = 20)
  km_s <- kmeans(Uemb, centers = k, iter.max = 20)
  
  TPR_s <- length(intersect(which(km_s$cluster==1), c((nps + 1):(nps + nc + npr)))) / (nc + npr)
  FPR_s <- length(intersect(which(km_s$cluster==1), c(c(1:nps), c((nps + nc + npr + 1):(nps + nc + npr + np))))) / (np + nps)
  TPR_r <- length(intersect(which(km_r$cluster==1), c(1:(nps + nc)))) / (nc + nps)
  FPR_r <- length(intersect(which(km_r$cluster==1), c((nps + nc + 1):(nps + nc + npr + np)))) / (np + npr)
  
  if(TPR_r < FPR_r){
    TPR_r <- 1 - TPR_r
    FPR_r <- 1 - FPR_r
  }
  
  if(TPR_s < FPR_s){
    TPR_s <- 1 - TPR_s
    FPR_s <- 1 - FPR_s
  }
  
  list(TPR_s = TPR_s, 
       FPR_s = FPR_s,
       TPR_r = TPR_r,
       FPR_r = FPR_r)
}


adjSpeEmb_missing_Pr <- function(nps, nc, npr, np, A, k=2, d) {
  SVD <- irlba(A, nv = d+1, nu = d+1)
  V <- SVD$v[,1:d, drop=FALSE]
  U <- SVD$u[,1:d, drop=FALSE]
  sigv <- SVD$d[1:d]
  Vemb <- V %*% diag(sqrt(sigv))
  Uemb <- U %*% diag(sqrt(sigv))
  km_r <- kmeans(Vemb, centers = k, iter.max = 20)
  km_s <- kmeans(Uemb, centers = k, iter.max = 20)
  
  TPR_r <- length(intersect(which(km_r$cluster==1), c(1:(nps + nc)))) / (nc + nps)
  
  if(TPR_r < 0.5){
    TPR_r <- 1 - TPR_r
  }
  
  list(TPR_r = TPR_r)
}


adjSpeEmb_all_P <- function(nps, nc, npr, np, A, k=2, d) {
  SVD <- irlba(A, nv = d+1, nu = d+1)
  V <- SVD$v[,1:d, drop=FALSE]
  U <- SVD$u[,1:d, drop=FALSE]
  sigv <- SVD$d[1:d]
  Vemb <- V %*% diag(sqrt(sigv))
  Uemb <- U %*% diag(sqrt(sigv))
  km_r <- kmeans(Vemb, centers = k, iter.max = 20)
  km_s <- kmeans(Uemb, centers = k, iter.max = 20)
  
  FPR_r <- length(intersect(which(km_r$cluster==1), c((nps + nc + 1):(nps + nc + npr + np)))) / (np + npr)
  
  if(FPR_r > 0.5){
    FPR_r <- 1 - FPR_r
  }
  
  list(FPR_r = FPR_r)
}


# ************
# CP inference
# ************
USVT_est_split1 <- function(X, r){
  ###'@param X: adjacency matrix missing value set to be NA
  ###'@param r: approximation rank for smoothing
  
  Mrescal = X
  Y = Mrescal
  Y[is.na(Mrescal)] = 0.0
  eA = svd(Y)
  od = sort(eA$d,decreasing=TRUE)
  thr = od[r]
  idxthr = which(eA$d>=thr)
  phat = (sum(!is.na(X))/length(X))
  if (length(idxthr)==1){
    W = (outer(eA$u[,idxthr],eA$v[,idxthr])*eA$d[idxthr]) / phat
  } else {
    W = (eA$u[,idxthr] %*% diag(eA$d[idxthr]) %*% t(eA$v[,idxthr])) / phat
  }
  W[which(W<=0)] <- 0
  W
}


USVT_est_split1_binary <- function(X, r){
  ###'@param X: adjacency matrix missing value set to be NA
  ###'@param r: approximation rank for smoothing
  
  a = min(X[!is.na(X)])
  b = max(X[!is.na(X)])
  m = nrow(X)
  n = ncol(X)
  Mrescal = ((X - array((a+b)/2, c(m,n)))/((b-a)/2))
  
  Y = Mrescal
  Y[is.na(Mrescal)] = 0.0
  eA = svd(Y)
  od = sort(eA$d,decreasing=TRUE)
  thr = od[r]
  idxthr = which(eA$d>=thr)
  phat = (sum(!is.na(X))/length(X))
  
  if (length(idxthr)==1){
    W = (outer(eA$u[,idxthr],eA$v[,idxthr])*eA$d[idxthr]) / phat
  } else {
    W = (eA$u[,idxthr] %*% diag(eA$d[idxthr]) %*% t(eA$v[,idxthr])) / phat
  }
  W[which(W<=-1)] <- -1
  W[which(W>=1)] <- 1
  
  result = ((W*((b-a)/2)) + array((a+b)/2, c(m,n)))
  result
}


partition_score_split1 <- function(type=c('configuration', 'er'), X, r, c=0.1){
  ###'@param type: algorithm type
  ###'@param A: adjacency matrix missing value set to be NA
  ###'@param r: approximation rank for smoothing
  ###'@param c: lower bound for degree sum
  
  W <- USVT_est_split1(X, r)
  if( type == 'er' ){
    s_w <- apply(W, 1, sd, na.rm=TRUE)
    r_w <- apply(W, 2, sd, na.rm=TRUE)
    list(senderScore = s_w, receiverScore = r_w, W = W)
  }else{
    ds <- apply(A, 1, sum, na.rm = TRUE)
    ds[ds==0] <- c
    dr <- apply(A, 2, sum, na.rm = TRUE)
    dr[dr==0] <- c
    D_s <- diag(1 / ds)
    D_r <- diag(1 / dr)
    s_w <- apply(W %*% D_r, 1, sd, na.rm = TRUE)
    r_w <- apply(D_s %*% W, 2, sd, na.rm = TRUE)
    list(senderScore = s_w, receiverScore = r_w, W = W)
  }
}


partition_score_split1_binary <- function(type=c('configuration', 'er'), X, r, c=0.1){
  ###'@param type: algorithm type
  ###'@param A: adjacency matrix missing value set to be NA
  ###'@param r: approximation rank for smoothing
  ###'@param c: lower bound for degree sum
  
  W <- USVT_est_split1_binary(X, r)
  if( type == 'er' ){
    s_w <- apply(W, 1, sd, na.rm=TRUE)
    r_w <- apply(W, 2, sd, na.rm=TRUE)
    list(senderScore = s_w, receiverScore = r_w, W = W)
  }else{
    ds <- apply(A, 1, sum, na.rm = TRUE)
    ds[ds==0] <- c
    dr <- apply(A, 2, sum, na.rm = TRUE)
    dr[dr==0] <- c
    D_s <- diag(1 / ds)
    D_r <- diag(1 / dr)
    s_w <- apply(W %*% D_r, 1, sd, na.rm = TRUE)
    r_w <- apply(D_s %*% W, 2, sd, na.rm = TRUE)
    list(senderScore = s_w, receiverScore = r_w, W = W)
  }
}


betting_test <- function(hatP, B, mask, t, alpha, sender_score, receiver_score, 
                         split1_withna, split2_withna){
  
  signMatrix <- matrix(rep(rowMeans(split1_withna, na.rm = TRUE), ncol(split1_withna)), 
                       nrow = nrow(split1_withna), ncol = ncol(split1_withna)) -
    mean(split1_withna[hatP,], na.rm = TRUE)
  signMatrix[mask == 1] <- NA 
  signband <- signMatrix[B,] 
  sign_vec <- na.omit(c(signband))
  
  Bband <- split2_withna[B,] 
  B_vec <- na.omit(c(Bband))
  
  ordering_matrix <- outer(sender_score, receiver_score, FUN = "*")
  ordering_matrix[mask == 1] <- NA 
  ordering_band <- ordering_matrix[B,]
  ordering_vec <- na.omit(c(ordering_band))
  
  top_indices <- order(ordering_vec, decreasing = TRUE)[1:t]
  top_t_B <- B_vec[top_indices]
  top_t_sign <- sign_vec[top_indices]
  
  P_in_split2 <- split2_withna[hatP,] 
  P_vec <- na.omit(c(P_in_split2))
  P_vec <- sample(P_vec)
  
  k <- floor(length(P_vec) / length(top_t_B))
  
  M_marting <- 1
  for (i in 1:t) {
    lambda <- min(sqrt(8*log(2/alpha)/i/log(i+1)),1)
    M_marting <- M_marting * (1 + sign(top_t_sign[i]) * lambda * 
                                (top_t_B[i] - mean(P_vec[(k*(i-1) + 1):(i*k)]))
    )
    if (M_marting > 1 / alpha){
      return(1)
      break
    }
  }
  return(0)
}


betting_test_pval <- function(hatP, B, mask, t, alpha, sender_score, receiver_score, 
                         split1_withna, split2_withna){
  
  signMatrix <- matrix(rep(rowMeans(split1_withna, na.rm = TRUE), ncol(split1_withna)), 
                       nrow = nrow(split1_withna), ncol = ncol(split1_withna)) -
    mean(split1_withna[hatP,], na.rm = TRUE)
  signMatrix[mask == 1] <- NA 
  signband <- signMatrix[B,] 
  sign_vec <- na.omit(c(signband))
  
  Bband <- split2_withna[B,] 
  B_vec <- na.omit(c(Bband))
  t <- min(length(B_vec), 100)
  ordering_matrix <- outer(sender_score, receiver_score, FUN = "*")
  ordering_matrix[mask == 1] <- NA 
  ordering_band <- ordering_matrix[B,]
  ordering_vec <- na.omit(c(ordering_band))
  
  top_indices <- order(ordering_vec, decreasing = TRUE)[1:t]
  top_t_B <- B_vec[top_indices]
  top_t_sign <- sign_vec[top_indices]
  
  P_in_split2 <- split2_withna[hatP,] 
  P_vec <- na.omit(c(P_in_split2))
  P_vec <- sample(P_vec) 
  
  k <- floor(length(P_vec) / length(top_t_B))

  p_val <- 1
  M_marting <- 1
  for (i in 1:t) {
    lambda <- min(sqrt(8*log(2/alpha)/i/log(i+1)),1)
    M_marting <- M_marting * (1 + sign(top_t_sign[i]) * lambda * 
                                (top_t_B[i] - mean(P_vec[(k*(i-1) + 1):(i*k)]))
    )
    p_val <- min(p_val, 1 / M_marting)
  }
  return(p_val)
}





