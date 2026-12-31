# Rebuild contrasts from the public arm table in base R.
a=read.csv("full.csv",check.names=FALSE);a$post.mean[a$es.id==44]=65.57067;a$post.mean[a$es.id==46]=81.74976
a=subset(a,sets.week.fractional>0&frequency.fractional>0&hyp.whole.or.fiber=="whole"&!grepl("circumference",measure,ignore.case=TRUE))
a$paper=paste0(a$first.author,a$year)
a$key=interaction(a$number,a$pool.id,a$frequency.fractional,drop=TRUE)
a=a[ave(a$sets.week.fractional,a$key,FUN=function(x)length(unique(x)))>1,]
stopifnot(nrow(a)==99)
n=40;M=matrix(0,n,n);i=1:(n-1);M[cbind(i,i+1)]=i/sqrt(4*i*i-1)
q=eigen(M+t(M),symmetric=T);u=.09*(q$values+1);p=q$vectors[1,]^2*dnorm(u,0,.03);p=p/sum(p)
gr=expand.grid(a=u^2,b=u^2);lw=as.vector(log(outer(p,p)))
orig=a
out=list()
jobs=expand.grid(an=c(24,18),case=c("Delta","deposit"),gamma=1,stringsAsFactors=FALSE)
for(r in seq_len(nrow(jobs))){
 an=jobs$an[r];case=jobs$case[r];gam=jobs$gamma[r]
 a=orig
 a$weeks[a$number==51]=10
 {
   a$n[match(c(82,83,87),a$es.id)]=c(11,9,9)
   for(key in unique(a$pool.id[a$number==18])){
    ix=which(a$pool.id==key)
    a$pooled.pre.sd[ix]=sqrt(weighted.mean(a$pre.sd[ix]^2,a$n[ix]-1))
   }
 }
 a$se=with(a,sqrt(((pooled.pre.sd/post.mean)^2+(post.sd/pre.mean)^2-2*ri*pooled.pre.sd*post.sd/post.mean/pre.mean)/n))
 # Frozen v3 SE for reconstructed graph means.
 keep=orig$number==7; a$se[keep]=orig$se[keep]
 if(case=="Delta") a$se=with(a,sqrt(((pre.sd/pre.mean)^2+(post.sd/post.mean)^2-2*ri*pre.sd*post.sd/post.mean/pre.mean)/n))
 a$scale=1
 if(an==24){
  cc=read.csv("curvature.csv");cc=cc[cc$case==case,]
  vv=read.csv("covariance.csv");vv=vv[vv$case==case,]
  dif=list()
  for(paper in unique(cc$paper)){
   g=a[a$paper==paper,];W=g$sets.week.fractional
   V=outer(g$se,g$se)*outer(g$number,g$number,"==")*(.5+.5*outer(g$pool.id,g$pool.id,"=="))*ifelse(outer(g$group,g$group,"=="),1,ifelse(g$design=="between",0,.5))
   Z=log(g$post.mean/g$pre.mean)
   sub=cc[cc$paper==paper,];A=B=matrix(0,nrow(sub),nrow(g))
   for(i in seq_len(nrow(sub))){
    ix=which(g$key==g$key[match(sub$id1[i],g$es.id)])
    ix=ix[order(W[ix])];stopifnot(length(ix)==3,all(g$es.id[ix]==as.numeric(sub[i,c("id1","id2","id3")])))
    h=diff(W[ix]);A[i,ix]=c(-h[2]/sum(h),1,-h[1]/sum(h))
    B[i,ix]=c(1/h[1],-sum(1/h),1/h[2])
   }
   for(k in c("D","K")){
    X=if(k=="D") A else B
    est=as.vector(X%*%Z);cov=X%*%V%*%t(X)
    w=vv[vv$paper==paper,];ii=cbind(match(w$i,sub$id1),match(w$j,sub$id1))
    dif[[length(dif)+1]]=data.frame(track=case,paper=paper,quantity=k,i=sub$id1,j=NA,value=est,error=est-sub[[k]])
    dif[[length(dif)+1]]=data.frame(track=case,paper=paper,quantity=paste0("Sigma",k),i=w$i,j=w$j,value=cov[ii],error=cov[ii]-w[[paste0("S",k)]])
   }
  }
  if(case=="Delta") allcur=do.call(rbind,dif) else allcur=rbind(allcur,do.call(rbind,dif))
 }
 ff=read.csv("folds7.csv");ff=ff[ff$anchor==an & ff$case==case & ff$gamma==gam,]
for(m in unique(ff$model)[!unique(ff$model)%in%c("power","power2","knot")]){
 f=switch(m,log=log1p,Emax=function(x)x/(10+x),cap12=function(x)pmin(x,12),null=identity,zeroL=identity,zeroR=function(x)sqrt(1+x),offset=identity,rootNoise=function(x)sqrt(1+x),sqrt=function(x)sqrt(1+x),linear=identity,cap18=function(x)pmin(x,18),cap24=function(x)pmin(x,24),sqrtcap18=function(x)sqrt(1+pmin(x,18)),sqrtcap24=function(x)sqrt(1+pmin(x,24)))
 P=split(a,a$paper)
 Q=lapply(P,function(g){
  k=nrow(g);g=g[order(g$key,g$sets.week.fractional),]
  lo=match(g$key,g$key);j=which(lo!=1:k)
  C=diag(k)[j,,drop=F]-diag(k)[lo[j],,drop=F]
  W=g$sets.week.fractional
  Z=C%*%cbind(g$scale*log(g$post.mean/g$pre.mean),(g$weeks/10)^gam*f(W)/(f(an)-f(3)))
  V=outer(g$se,g$se)*outer(g$number,g$number,"==")*(.5+.5*outer(g$pool.id,g$pool.id,"=="))*ifelse(outer(g$group,g$group,"=="),1,ifelse(g$design=="between",0,.5))
  S=C%*%V%*%t(C);H=tcrossprod(C)/2;B=tcrossprod(Z[,2])
  if(m=="null") B=B*0
  if(m=="offset") B=matrix(1,length(j),length(j))
  if(m %in% c("offset","zeroR","zeroL","null")) Z[,2]=0
  t(vapply(1:nrow(gr),function(i){
   L=chol(S+gr$a[i]*H+gr$b[i]*B)
   D=crossprod(backsolve(L,Z,transpose=T))
   c(2*sum(log(diag(L)))+length(j)*log(2*pi)+D[1,1],D[1,2],D[2,2])
  },numeric(3)))
 })
 evidence=function(x){w=lw-.5*(x[,1]-x[,2]^2/(100+x[,3])+log1p(x[,3]/100));max(w)+log(sum(exp(w-max(w))))}
 total=Reduce("+",Q)
 for(k in names(Q)){
  val=evidence(total)-evidence(total-Q[[k]])
  out[[length(out)+1]]=data.frame(case=case,gamma=gam,anchor=an,model=m,paper=k,R=val,error=val-ff$score[ff$model==m&ff$paper==k])
 }
}
}
z=do.call(rbind,out);write.csv(z,"verify7.csv",row.names=FALSE);print(max(abs(z$error)));stopifnot(nrow(z)==nrow(unique(z[,1:5])),nrow(z)==782,max(abs(z$error))<1e-9)
write.csv(allcur,"verify7_curves.csv",row.names=FALSE)
print(tapply(abs(allcur$error),allcur$quantity,max))
stopifnot(max(abs(allcur$error))<1e-12,nrow(allcur)==224)
