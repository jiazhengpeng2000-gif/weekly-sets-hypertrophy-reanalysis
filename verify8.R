# Rebuild contrasts from the public arm table in base R.
a=read.csv("full.csv",check.names=FALSE);a$post.mean[a$es.id==44]=65.57067;a$post.mean[a$es.id==46]=81.74976
a=subset(a,sets.week.fractional>0&frequency.fractional>0&hyp.whole.or.fiber=="whole"&!grepl("circumference",measure,ignore.case=TRUE))
a$paper=paste0(a$first.author,a$year)
a$key=interaction(a$number,a$pool.id,drop=TRUE)
a=a[ave(a$sets.week.fractional,a$key,FUN=function(x)length(unique(x)))>1,]
stopifnot(nrow(a)==113)
n=40;M=matrix(0,n,n);i=1:(n-1);M[cbind(i,i+1)]=i/sqrt(4*i*i-1)
q=eigen(M+t(M),symmetric=T);u=.09*(q$values+1);p=q$vectors[1,]^2*dnorm(u,0,.03);p=p/sum(p)
gr=expand.grid(a=u^2,b=u^2);lw=as.vector(log(outer(p,p)))
a$weeks[a$number==51]=10
a$n[match(c(82,83,87),a$es.id)]=c(11,9,9)
a$se=with(a,sqrt(((pre.sd/pre.mean)^2+(post.sd/post.mean)^2-2*ri*pre.sd*post.sd/post.mean/pre.mean)/n))
ff=read.csv("folds8.csv")
ff=subset(ff,!model%in%c("power","knot"))
out=list()
for(an in c(24,18))for(m in unique(ff$model[ff$anchor==an])){
 f=switch(m,zeroL=identity,zeroR=function(x)sqrt(1+x),sqrt=function(x)sqrt(1+x),linear=identity,sqrtcap18=function(x)sqrt(1+pmin(x,18)),sqrtcap24=function(x)sqrt(1+pmin(x,24)))
 Q=lapply(split(a,a$paper),function(g){
  k=nrow(g);g=g[order(g$key,g$sets.week.fractional,g$frequency.fractional),]
  lo=match(g$key,g$key);j=which(lo!=1:k)
  C=diag(k)[j,,drop=FALSE]-diag(k)[lo[j],,drop=FALSE]
  W=g$sets.week.fractional
  Z=C%*%cbind(log(g$post.mean/g$pre.mean),(g$weeks/10)*f(W)/(f(an)-f(3)),log(g$frequency.fractional),g$frequency.fractional,0)
  V=outer(g$se,g$se)*outer(g$number,g$number,"==")*(.5+.5*outer(g$pool.id,g$pool.id,"=="))*ifelse(outer(g$group,g$group,"=="),1,ifelse(g$design=="between",0,.5))
  S=C%*%V%*%t(C);H=tcrossprod(C)/2;B=tcrossprod(Z[,2])
  if(m%in%c("zeroR","zeroL")) Z[,2]=0
  t(vapply(1:nrow(gr),function(i){
   L=chol(S+gr$a[i]*H+gr$b[i]*B)
   D=crossprod(backsolve(L,Z,transpose=TRUE))
   D[1,1]=D[1,1]+2*sum(log(diag(L)))+length(j)*log(2*pi)
   as.vector(D)
  },numeric(25)))
 })
 for(ad in c("log","linear","none")){
  i=match(ad,c("log","linear","none"))+2
  evidence=function(x){
   h=100+x[,7];k=100+x[,6*i-5];b=x[,2];d=x[,i];z=x[,5*(i-1)+2]
   det=h*k-z^2
   w=lw-.5*(x[,1]-(k*b*b-2*z*b*d+h*d*d)/det+log(det/10000))
   max(w)+log(sum(exp(w-max(w))))
  }
  for(s in c("full","omit","trained")){
   stopifnot(all(tapply(a$train.status,a$paper,function(x)length(unique(x)))==1))
   P=switch(s,full=Q,omit=Q[names(Q)!="Radaelli2015"],trained=Q[names(Q)%in%a$paper[a$train.status=="trained"]])
   total=Reduce("+",P)
   for(k in names(P)){
    val=evidence(total)-evidence(total-P[[k]])
    id=which(ff$paper==k & ff$sample==s & ff$anchor==an & ff$model==m & ff$adjust==ad)
    stopifnot(length(id)==1)
    out[[length(out)+1]]=data.frame(ff[id,],R=val,error=val-ff$score[id])
   }
  }
 }
}
z=do.call(rbind,out);write.csv(z,"verify8.csv",row.names=FALSE)
print(c(nrow(z),max(abs(z$error))))
stopifnot(nrow(z)==nrow(ff),max(abs(z$error))<1e-10)
