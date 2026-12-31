from core7 import *
def pool(data,key,factor=1,n=64):
 # Outcome-specific deviations and a shared publication effect.
 u,w=np.polynomial.legendre.leggauss(n);u=3*(1+u)
 l=np.log(w)-.5*u*u;l-=ls(l)
 scale=(.03 if key=='D' else .006)*factor
 v=(u*scale)**2
 prior=.1 if key=='D' else .02
 H=prior**-2;B=0.;T=np.add.outer(l,l)
 for y,S in data:
  V=S+v[:,None,None,None]+v[None,:,None,None]*np.eye(len(y))
  U=np.linalg.inv(V)
  H=H+U.sum((-1,-2));B=B+(U@y).sum(-1)
  T=T-.5*(np.linalg.slogdet(V)[1]+(U@y*y).sum(-1))
 mu=B/H;s=H**-.5
 t=T+.5*(B*mu-np.log(H));p=np.exp(t-ls(t))
 def cdf(x):return (p*ndtr((x-mu)/s)).sum()
 return [*[brentq(lambda x:cdf(x)-q,-2,2) for q in [.025,.5,.975]],1-cdf(0)]
def run():
 rows=[];cov=[];summ=[];pub=[]
 for case in ['Delta','deposit']:
  D=sample(case);bags={'D':{},'K':{}};arms=pd.read_csv('arms.csv')
  for paper,y,S,H,w,C,t,f in D:
   a=arms[arms.paper==paper];A=[];B=[];info=[]
   for l in np.where((C<0).sum(0)==2)[0]:
    i,j=np.flatnonzero(C[:,l]<0);ix=[l,C[i].argmax(),C[j].argmax()];x=w[ix];d,e=np.diff(x)
    assert min(d,e)>0
    p=np.zeros(len(y));p[i]=1;p[j]=-d/(d+e)
    A.append(p);B.append(-p*(1/d+1/e))
    info.append([a.iloc[l].measure,*a.id.values[ix],*x])
   if not A:continue
   Dv=np.array(A)@y;Kv=np.array(B)@y
   SD=np.array(A)@S@np.array(A).T;SK=np.array(B)@S@np.array(B).T
   for i,q in enumerate(info):
    rows.append([case,paper,i,*q,Dv[i],np.sqrt(SD[i,i]),Kv[i],np.sqrt(SK[i,i])])
    for j in range(len(A)):cov.append([case,paper,q[1],info[j][1],SD[i,j],SK[i,j]])
   for k,h,Z in [('D',Dv,SD),('K',Kv,SK)]:
    bags[k][paper]=(h,Z);pub.append([case,paper,k,len(h),h.mean(),np.sqrt(Z.sum())/len(h)])
  for k,bag in bags.items():
   assert len(bag)==6 and sum(len(v[0]) for v in bag.values())==15
   for omit in ['none',*bag.keys()]:
    for factor in ([.5,1.,2.] if omit=='none' else [1.]):
     V=[v for p,v in bag.items() if p!=omit]
     summ.append([case,k,omit,factor,*pool(V,k,factor)])
 for f,data,h in [('curvature',rows,'case paper i outcome id1 id2 id3 w1 w2 w3 D sed K sek'),('covariance',cov,'case paper i j SD SK'),('pool',summ,'case metric omit scale lo med hi positive'),('papers',pub,'case paper metric count est se')]:
  pd.DataFrame(data,columns=h.split()).to_csv(f+'.csv',index=False)
if __name__=='__main__':run()
