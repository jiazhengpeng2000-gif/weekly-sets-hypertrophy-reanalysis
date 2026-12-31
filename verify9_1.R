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
out=list()
check=function(test,id,r,ref){
 r=as.numeric(r);ref=as.numeric(ref)
 stopifnot(length(r)==length(ref),length(r)>0,all(is.finite(r-ref)))
 out[[length(out)+1]]<<-data.frame(test,id,component=seq_along(r),R=r,python=ref,error=abs(r-ref))
}
# Independent high vs lower arm computations. Both training groups are parallel.
h=read.csv("high9_1.csv")
s=split(subset(a,sets.week.fractional>=24),droplevels(subset(a,sets.week.fractional>=24)$key))
s=Filter(function(x)length(unique(x$sets.week.fractional))>=2,s)
stopifnot(length(s)==5,nrow(h)==5)
for(g in s){
 g=g[order(g$sets.week.fractional),];stopifnot(all(g$design=="between"),nrow(g)==2)
 v=diff(log(g$post.mean)-log(g$pre.mean));se=sqrt(sum(g$se^2))
 j=which(h$lowID==g$es.id[1]&h$highID==g$es.id[2]);stopifnot(length(j)==1)
 check("high",g$es.id[1],c(g$sets.week.fractional,g$pre.mean,v,se,v+c(-1,1)*1.96*se),unlist(h[j,5:12]))
}
q=read.csv("standardPairs9_1.csv");z=read.csv("replicates_standard.csv")
stopifnot(nrow(q)==5)
for(i in 1:5){
 u=q$first[i];v=q$second[i]
 win=function(x,y){
  t=z[z$truth==x,];stopifnot(nrow(t)==300)
  d=t[[x]]-t[[y]];mean((d>1e-9)+.5*(abs(d)<=1e-9))
 }
 p=c(win(u,v),win(v,u));check("pairs",i,c(p,mean(p)),unlist(q[i,3:5]))
}
# Independently reconstruct schedule B data and integrate the two competing
# predictive densities using the same normal variates. Drop common constants.
t=subset(read.csv("prospective.csv"),design=="B"&rival%in%c("18","24")&beta==.06&N==60&K==8&r==.5&selection==0&nodes==18)
stopifnot(nrow(t)==2,all(t$reps==1500),all(t$ties==0))
replay=function(){
 n=18; M=matrix(0,n,n);i=1:(n-1);M[cbind(i,i+1)]=i/sqrt(4*i*i-1)
 q=eigen(M+t(M),symmetric=TRUE);u=.09*(q$values+1);p=q$vectors[1,]^2*dnorm(u,0,.03)
 w=as.vector(log(outer(p,p)))
 S=diag(.006/15,2)+.006/20;H=diag(.5,2)+.5
 g=as.matrix(read.csv("draws9_1.csv"));E=g[,1:2]%*%chol(S+.02^2*H)
 make=function(x){
  x=x/x[2]
  stats=do.call(rbind,lapply(u,function(i)do.call(rbind,lapply(u,function(j){
   V=S+i^2*H+j^2*tcrossprod(x);A=solve(V);b=A%*%x
   c(A[1,1],2*A[1,2],A[2,2],b,sum(x*b),log(det(V)))
  }))))
  function(Y){
   a=matrix(Y[,1],1500,8,byrow=TRUE);b=matrix(Y[,2],1500,8,byrow=TRUE)
   X=cbind(rowSums(a*a),rowSums(a*b),rowSums(b*b),rowSums(a),rowSums(b))
   joint=function(X,k){
    h=100+k*stats[,6];l=w-.5*(k*stats[,7]+log(h))
    mat=tcrossprod(X[,1:3],stats[,1:3])
    v=tcrossprod(X[,4:5],stats[,4:5])
    z=sweep(.5*(sweep(v^2,2,h,"/")-mat),2,l,"+")
    mx=z[cbind(seq_len(nrow(z)),max.col(z,ties.method="first"))]
    mx+log(rowSums(exp(z-mx)))
   }
   val=8*joint(X,8)
   for(i in 1:8)val=val-joint(X-cbind(a[,i]^2,a[,i]*b[,i],b[,i]^2,a[,i],b[,i]),7)
   val
  }
 }
 x=(sqrt(c(25,37))-sqrt(13))/3
 f=make(x);h=make(c(1,1))
 gap=function(x){
  Y=E+outer(.06+.015*g[,3],x)
  f(Y)-h(Y)
 }
 a=gap(x)
 for(i in 1:2){
  cap=as.numeric(t$rival[i]);b=gap(rep((cap-12)/(cap-3),2))
  stopifnot(all(abs(c(a,b))>1e-9))
  p=c(mean(a>0),mean(b<0))
  check("bridge",cap,c(p,mean(p)),unlist(t[i,c("root","alternative","balanced")]))
 }
}
replay()
n=40
 M=matrix(0,n,n);i=1:(n-1);M[cbind(i,i+1)]=i/sqrt(4*i*i-1)
 q=eigen(M+t(M),symmetric=TRUE);u=.09*(q$values+1);p=q$vectors[1,]^2*dnorm(u,0,.03);p=p/sum(p)
 lw=as.vector(log(outer(p,p)))
 evidence=function(x){w=lw-.5*(x[,1]-x[,2]^2/(100+x[,3])+log1p(x[,3]/100));max(w)+log(sum(exp(w-max(w))))}
# Each block is whitened once at each additive SD. Random-slope SD is integrated below.
make=function(g){
 k=nrow(g);g=g[order(g$key,g$sets.week.fractional),]
 lo=match(g$key,g$key);j=which(lo!=1:k)
 C=diag(k)[j,,drop=FALSE]-diag(k)[lo[j],,drop=FALSE]
 V=outer(g$se,g$se)*outer(g$number,g$number,"==")*(.5+.5*outer(g$pool.id,g$pool.id,"=="))*ifelse(outer(g$group,g$group,"=="),1,ifelse(g$design=="between",0,.5))
 S=C%*%V%*%t(C);H=tcrossprod(C)/2
 R=lapply(u,function(v)chol(S+v^2*H))
 dets=sapply(R,function(L)2*sum(log(diag(L)))+length(j)*log(2*pi))
 B=do.call(rbind,lapply(R,function(L)backsolve(L,C,transpose=TRUE)))
 y=B%*%log(g$post.mean/g$pre.mean)
 dot=function(x,y)colSums(matrix(x*y,ncol=n))
 W=g$sets.week.fractional
 function(m,cap,kind,an){
  f=if(m=="linear")identity else function(w)sqrt(1+w)
  x=function(w)B%*%((g$weeks/10)*f(w)/(f(min(cap,an))-f(3)))
  X=x(pmin(W,cap));Z=if(kind=="mean")x(W) else X
  s=outer(u^2,dot(Z,Z));b=rep(u^2,n)/(1+c(s))
  yz=rep(dot(y,Z),each=n);xz=rep(dot(X,Z),each=n)
  cbind(rep(dets+dot(y,y),each=n)+log1p(c(s))-b*yz^2,rep(dot(y,X),each=n)-b*yz*xz,rep(dot(X,X),each=n)-b*xz^2)
 }
}
blocks=lapply(split(a,a$paper),make)
theta=seq(6.125,89.875,.25)
L=sapply(theta,function(k)evidence(Reduce("+",lapply(blocks,function(b)b("linear",k,"common",24)))))
grid=read.csv("grid9_1.csv");stopifnot(all(grid$knot==theta))
check("grid","logEvidence",L,grid$logEvidence)
h=read.csv("knot9_1.csv")
for(U in c(45,60,90)){
 t=theta[theta<U];v=L[theta<U];p=exp(v-max(v));p=p/sum(p)
 ci=approx(cumsum(p)-p/2,t,c(.025,.5,.975))$y
 check("knot",U,c(ci,sum(p[t>45])),unlist(h[h$upper==U,2:5]))
}
scores=read.csv("scores9_1.csv");est=read.csv("paired9_1.csv")
stopifnot(nrow(scores)==162,nrow(est)==10)
st=subset(a,paper=="Starkey1996");ind=st$measure=="40% Posterior Thigh MT"&st$n==14
stopifnot(sum(ind)==1,st$pre.sd[ind]==11.1,all(st$n==ifelse(st$sets.week.fractional==3,14,17)))
st$pre.sd[ind]=11.3
st$se=with(st,sqrt(((pre.sd/pre.mean)^2+(post.sd/post.mean)^2-2*ri*pre.sd*post.sd/post.mean/pre.mean)/n))
for(i in seq_len(nrow(est))){
 case=est$sample[i];m=est$model[i]
 omit=switch(case,noR="Radaelli2015",noS="Starkey1996",neither=c("Starkey1996","Radaelli2015"),character(0))
 P=blocks[!names(blocks)%in%omit];if(case=="sd113")P$Starkey1996=make(st)
 fold=function(kind){
  Q=lapply(P,function(b)b(m,if(kind=="parent")Inf else 18,kind,18))
  total=Reduce("+",Q)
  sapply(Q,function(x)evidence(total)-evidence(total-x))
 }
 r=fold("parent");co=fold("common");me=fold("mean")
 f=subset(scores,sample==case&model==m);f=f[match(names(P),f$paper),]
 check("scores",paste(case,m),c(r,co,me,me-co),unlist(f[,4:7]))
 delta=function(x)c(sum(x),sd(x)*sqrt(length(x)))
 check("paired",paste(case,m),c(length(P),delta(co-r),delta(me-r),delta(me-co)),unlist(est[i,3:9]))
}
allchecks=do.call(rbind,out);print(tapply(allchecks$error,allchecks$test,max))
write.csv(allchecks,"verify9_1.csv",row.names=FALSE)
stopifnot(max(allchecks$error)<1e-10)
