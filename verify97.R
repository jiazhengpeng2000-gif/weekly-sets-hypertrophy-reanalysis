source("utf8.R")
# Refit both curves to the saved trial contrasts using only base R.
Y=read.csv('draws97.csv'); counts=read.csv('prospective97.csv')
stopifnot(nrow(Y)==3000,nrow(counts)==6,all(Y$truth==rep(c('Root','Cap24'),each=1500)))
C=cbind(-1,diag(2)); H=tcrossprod(C)/2
S=C%*%diag(.006/c(20,15,15))%*%t(C)
root=drop(C%*%sqrt(c(13,25,37)));root=root/root[2]
U=as.matrix(Y[,seq(3,17,2)]);V=as.matrix(Y[,seq(4,18,2)])
stats=function(u,v)cbind(rowSums(u^2),rowSums(u*v),rowSums(v^2),rowSums(u)^2,rowSums(u)*rowSums(v),rowSums(v)^2)
# Integrate the common regression coefficient by a rank-one Gaussian update.
score=function(x,n){
 i=seq_len(n-1);M=matrix(0,n,n);M[cbind(i,i+1)]=i/sqrt(4*i*i-1)
 eig=eigen(M+t(M),symmetric=TRUE)
 t=.09*(1+eig$values); w=log(eig$vectors[1,]^2)+dnorm(t,0,.03,log=TRUE)
 ij=expand.grid(i=1:n,j=1:n)
 terms=t(vapply(seq_len(n*n),function(l){
  i=ij$i[l];j=ij$j[l]
  L=chol(S+t[i]^2*H+t[j]^2*tcrossprod(x))
  B=chol2inv(L);z=drop(B%*%x)
  c(B[1,1],2*B[1,2],B[2,2],z[1]^2,2*prod(z),z[2]^2,sum(x*z),sum(log(diag(L))),w[i]+w[j])
 },numeric(9)))
 joint=function(u,v){
  k=ncol(u);d=100+k*terms[,7]
  mat=cbind(-terms[,1:3]/2,terms[,4:6]/(2*d),terms[,9]-k*terms[,8]-.5*log(d/100))
  a=cbind(stats(u,v),1)
  unlist(lapply(split(1:nrow(a),ceiling(seq_len(nrow(a))/250)),function(ix){
   b=tcrossprod(a[ix,,drop=FALSE],mat)
   mx=b[cbind(seq_along(ix),max.col(b,ties.method='first'))]
   mx+log(rowSums(exp(b-mx)))
  }),use.names=FALSE)
 }
 full=joint(U,V)
 Reduce('+',lapply(1:8,function(j)full-joint(U[,-j],V[,-j])))
}
for(n in c(18,32)){
 v=(score(root,n)-score(c(1,1),n))*ifelse(Y$truth=='Root',1,-1)
 err=max(abs(v-Y[[paste0('gap',n)]]))
 stopifnot(err<1e-9,all(abs(v)>1e-9))
 for(label in c('Root','Cap24','both')){
  q=if(label=='both')v else v[Y$truth==label]
  obs=c(length(q),sum(q>0),sum(q>=4),sum(abs(q)<4),sum(q<= -4))
  ref=counts[counts$nodes==n & counts$truth==label,3:7]
  stopifnot(nrow(ref)==1,all(obs==unlist(ref)))
 }
 cat(n,"nodes, maximum absolute signed gap error",format(err,digits=10),", count error 0\n")
}
