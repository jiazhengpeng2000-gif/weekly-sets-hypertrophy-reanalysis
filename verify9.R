source("utf8.R")
# Rebuild contrasts from the public arm table in base R.
a=read.csv("full.csv",check.names=FALSE);a$post.mean[a$es.id==44]=65.57067;a$post.mean[a$es.id==46]=81.74976
a=subset(a,sets.week.fractional>0&frequency.fractional>0&hyp.whole.or.fiber=="whole"&!grepl("circumference",measure,ignore.case=TRUE))
a$paper=paste0(a$first.author,a$year)
a$key=interaction(a$number,a$pool.id,a$frequency.fractional,drop=TRUE)
a=a[ave(a$sets.week.fractional,a$key,FUN=function(x)length(unique(x)))>1,]
stopifnot(nrow(a)==99)
a$weeks[a$number==51]=10
a$n[match(c(82,83,87),a$es.id)]=c(11,9,9)
a$se=with(a,sqrt(((pre.sd/pre.mean)^2+(post.sd/post.mean)^2-2*ri*pre.sd*post.sd/post.mean/pre.mean)/n))
stopifnot("Hammarström2020"%in%a$paper,length(unique(a$paper))==17)
for(cut in c(18,24)){
 g=subset(a,sets.week.fractional>=cut)
 g=g[ave(g$sets.week.fractional,g$key,FUN=function(x)length(unique(x)))>=2,]
 stopifnot(all(c(length(unique(g$paper)),length(unique(g$key)))==if(cut==18)c(5,10) else c(3,5)))
}
pair=read.csv("pairs9.csv");z=read.csv("replicates.csv")
for(i in seq_len(nrow(pair))){
 h=pair[i,];x=z[[h$first]]-z[[h$second]]
 p=mean((x>1e-9)[z$truth==h$first]);q=mean((x< -1e-9)[z$truth==h$second])
 stopifnot(max(abs(c(p,q,(p+q)/2)-c(h$p_first,h$p_second,h$balanced)))<1e-12)
}
ff=read.csv("folds9.csv");out=list()
for(n in c(40,80)){
 M=matrix(0,n,n);i=1:(n-1);M[cbind(i,i+1)]=i/sqrt(4*i*i-1)
 q=eigen(M+t(M),symmetric=TRUE);u=.09*(q$values+1);p=q$vectors[1,]^2*dnorm(u,0,.03);p=p/sum(p)
 lw=as.vector(log(outer(p,p)))
 evidence=function(x){w=lw-.5*(x[,1]-x[,2]^2/(100+x[,3])+log1p(x[,3]/100));max(w)+log(sum(exp(w-max(w))))}
 for(m in c("sqrt","linear"))for(cap in c(0,18,24))for(kind in (if(cap==0)"parent" else c("common","mean"))){
 f=if(m=="linear")identity else function(x)sqrt(1+x)
 Q=lapply(split(a,a$paper),function(g){
  k=nrow(g);g=g[order(g$key,g$sets.week.fractional),]
  lo=match(g$key,g$key);j=which(lo!=1:k)
  C=diag(k)[j,,drop=FALSE]-diag(k)[lo[j],,drop=FALSE]
  W=g$sets.week.fractional
  x=function(w)(g$weeks/10)*f(w)/(f(18)-f(3))
  Z=C%*%cbind(log(g$post.mean/g$pre.mean),x(if(cap==0) W else pmin(W,cap)),x(W))
  V=outer(g$se,g$se)*outer(g$number,g$number,"==")*(.5+.5*outer(g$pool.id,g$pool.id,"=="))*ifelse(outer(g$group,g$group,"=="),1,ifelse(g$design=="between",0,.5))
  S=C%*%V%*%t(C);H=tcrossprod(C)/2
  if(kind=="common")Z[,3]=Z[,2]
  # Whiten by Cholesky, then update the rank-one covariance.
  do.call(rbind,lapply(u,function(v){
   L=chol(S+v^2*H);D=crossprod(backsolve(L,Z,transpose=TRUE))
   b=u^2/(1+D[3,3]*u^2)
   cbind(2*sum(log(diag(L)))+length(j)*log(2*pi)+D[1,1]+log1p(D[3,3]*u^2)-b*D[1,3]^2,D[1,2]-b*D[1,3]*D[2,3],D[2,2]-b*D[2,3]^2)
  }))
 })
 for(case in c("full","omit")){
  P=if(case=="full")Q else Q[names(Q)!="Radaelli2015"]
  total=Reduce("+",P)
  for(k in names(P)){
   val=evidence(total)-evidence(total-P[[k]])
   id=which(ff$paper==k & ff$sample==case & ff$nodes==n & ff$parent==m & ff$cap==cap & ff$type==kind)
   stopifnot(length(id)==1)
   out[[length(out)+1]]=data.frame(ff[id,],R=val,error=val-ff$score[id])
  }
 }
 }
}
z=do.call(rbind,out);write.csv(z,"verify9.csv",row.names=FALSE)
print(tapply(abs(z$error),list(z$type,z$nodes),max))
stopifnot(nrow(z)==660,max(abs(z$error))<1e-10)
