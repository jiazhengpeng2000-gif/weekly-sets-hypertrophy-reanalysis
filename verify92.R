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
# Independent Gauss-Legendre integration, with outcome blocks whitened by Cholesky.
F=read.csv("kernels92.csv",row.names=1,check.names=FALSE)
Z=read.csv("tails92.csv")
cache=list()
predict92=function(tag,scale=.03,top=.18,n=40,rho=1){
 M=matrix(0,n,n);i=1:(n-1);M[cbind(i,i+1)]=i/sqrt(4*i*i-1)
 q=eigen(M+t(M),symmetric=TRUE);u=top*(q$values+1)/2;p=q$vectors[1,]^2*dnorm(u,0,scale);p=p/sum(p)
 lw=as.vector(log(outer(p,p)))
 ev=function(T){w=lw-.5*(T[,1]+log1p(T[,3]/100)-T[,2]^2/(100+T[,3]));max(w)+log(sum(exp(w-max(w))))}
 Q=lapply(split(a,a$paper),function(g){
  k=nrow(g);g=g[order(g$key,g$sets.week.fractional),]
  lo=match(g$key,g$key);j=which(lo!=seq_len(k))
  C=diag(k)[j,,drop=FALSE]-diag(k)[lo[j],,drop=FALSE]
  W=g$sets.week.fractional
  V=outer(g$se,g$se)*outer(g$number,g$number,"==")*(.5+.5*outer(g$pool.id,g$pool.id,"=="))*ifelse(outer(g$group,g$group,"=="),1,ifelse(g$design=="between",0,.5))
  S=C%*%V%*%t(C);H=tcrossprod(C)/2
  x=function(m)C%*%((g$weeks/10)*switch(m,R=sqrt(1+W)/3,L=W/21,Z=W*0))
  A=C%*%log(g$post.mean/g$pre.mean);X=x(substr(tag,1,1));B=x(substr(paste0(tag,"Z"),2,2))
  G=tcrossprod(B)*(rho+(1-rho)*outer(lo[j],lo[j],"=="))
  do.call(rbind,lapply(u,function(v){
   L=chol(S+v^2*H)
   D=backsolve(L,cbind(A,X),transpose=TRUE)
   T=solve(t(L));e=eigen(T%*%G%*%t(T),symmetric=TRUE)
   Y=t(e$vectors)%*%D;r=1+outer(u^2,e$values)
   v1=1/r
   cbind(length(j)*log(2*pi)+2*sum(log(diag(L)))+rowSums(log(r))+v1%*%Y[,1]^2,v1%*%(Y[,1]*Y[,2]),v1%*%Y[,2]^2)
  }))
 })
 T=Reduce("+",Q);sapply(Q,function(x)ev(T)-ev(T-x))
}
out=list()
for(i in 1:nrow(Z)){
 z=Z[i,];m=z$spec
 v=predict92(m,z$sd);b=predict92(m,z$sd,.36,80)
 key=if(z$sd==.03)m else paste0(m,"wide")
 err=max(abs(F[names(v),key]-if(z$sd==.03)v else b))
 out[[i]]=data.frame(key,fold_error=err,total_error=max(abs(c(sum(v),sum(b),max(abs(v-b)))-unlist(z[3:5]))))
}
for(m in c("RR","LL"))for(r in c(0,.5)){
 v=predict92(m,rho=r);key=paste0(m,r)
 out[[length(out)+1]]=data.frame(key,fold_error=max(abs(F[names(v),key]-v)),total_error=0)
}
res=do.call(rbind,out);print(res);stopifnot(max(res[,2:3])<1e-10)
write.csv(res,"verify92.csv",row.names=FALSE)
x=read.csv("replicates_u18.csv");s=read.csv("pairs92.csv")
for(i in 1:5){
 j=s$a[i];k=s$b[i];d=x[[j]]-x[[k]]
 stopifnot(abs((mean(d[x$truth==j]>0)+mean(d[x$truth==k]<0))/2-s$balanced[i])<1e-12)
}
G=read.csv("extended92.csv");d=read.csv("duration92.csv")
for(i in 1:3){
 z=subset(G,g<d$upper[i]);p=exp(z$logev-max(z$logev));p=p/sum(p)
 ci=function(x){y=tapply(p,x,sum);approx(c(0,cumsum(y)),c(-.025+min(x),as.numeric(names(y))+.025),c(.025,.5,.975))$y}
 stopifnot(max(abs(c(ci(z$g),ci(z$power),sum(p[z$g>1.5]),sum(p[z$g>d$upper[i]-.1]))-unlist(d[i,-1])))<1e-10)
}
r=read.csv("reports92.csv")
stopifnot(sum(r$proxyN[r$track=="matched"])==464,sum(r$proxyN[r$track!="matched"])==588)
m=read.csv("contrasts92.csv")
val=function(j){
 k=strsplit(j,"-",fixed=TRUE)[[1]]
 v=F[[k[1]]]
 if(length(k)>1)v=v-F[[k[2]]]
 v
}
for(i in 1:nrow(m)){
 x=val(m$first[i])-val(m$second[i])
 stopifnot(abs(sum(x)-m$delta[i])<1e-10,abs(sd(x)*sqrt(length(x))-m$se[i])<1e-10)
}
