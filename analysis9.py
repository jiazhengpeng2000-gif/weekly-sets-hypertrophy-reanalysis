from core7 import *
from curvature import pool
from itertools import combinations
def save(k,rows,h):pd.DataFrame(rows,columns=h.split()).to_csv(k+'.csv',index=False)
a=pd.read_csv('arms.csv')
ost=a[a.paper=='Ostrowski1997'][['id','n','W','pre.mean','pre.sd','post.mean','post.sd']].sort_values('W')
assert np.array_equal(ost.values[:,1:],[[9,2,930,213,993,247],[9,4,940,163,987,239],[9,5,44,4,45,3],[9,8,860,144,973,197],[9,10,43,5,45,4],[9,20,42,4,44,3]])
ost.to_csv('ostrowski9.csv',index=False)
r=[]
for cut in [18,24]:
 for k,g in a[a.W>=cut].groupby(['paper','number','pool','F']):
  if g.W.nunique()>1:r.append([cut,*k,g.measure.iloc[0],'/'.join(map(str,sorted(set(g.W))))])
 print(cut,len(set(x[1] for x in r if x[0]==cut)),sum(x[0]==cut for x in r))
save('coverage9',r,'cut paper number pool F outcome sets')
r=[]
for m,w in combinations(mods[:10],2):
 z=pd.read_csv('replicates.csv')
 def acc(m,w):
  g=z[z.truth==m];h=g[m]-g[w];assert len(g)==300
  return ((h>1e-9)+.5*(abs(h)<=1e-9)).mean()
 p,q=acc(m,w),acc(w,m)
 r.append([m,w,p,q,(p+q)/2,np.sqrt((p*(1-p)+q*(1-q))/1200)])
save('pairs9',r,'first second p_first p_second balanced mcse')
def score(D,m,slope,n):
 u,v,l=prior(n,True);T=[]
 for z in D:
  p,y,S,H,*_=z;x=pred(z,m,18);w=pred(z,slope,18)
  V=S+u[:,None,None,None]**2*H+v[:,None,None]**2*np.outer(w,w)
  B=np.linalg.inv(V)
  T.append([len(y)*np.log(2*np.pi)+np.linalg.slogdet(V)[1]+y@B@y,y@B@x,x@B@x])
 def ev(A,b,h):return ls(l-.5*(A+np.log1p(h/100)-b*b/(h+100)),axis=(-2,-1))
 Q=np.stack(T,axis=1);s=Q.sum(1)
 return ev(*s)-ev(*(s[:,None]-Q))
r=[];f=[]
for case in ['full','omit']:
 D=[z for z in sample() if case=='full' or z[0]!='Radaelli2015']
 for n in [40,80]:
  for parent in ['sqrt','linear']:
   base_score=score(D,parent,parent,n)
   for c in [0,18,24]:
    m=(('sqrt' if parent=='sqrt' else '')+'cap'+str(c)) if c else parent
    for typ in (['common','mean'] if c else ['parent']):
     h=score(D,m,m if typ=='common' else parent,n)
     if typ!='mean':assert np.max(abs(h-fit(D,m,18,n=n)[1]))<1e-10
     r.append([case,n,parent,c,typ,h.sum(),*pair(h-base_score)])
     f.extend([[case,n,parent,c,typ,z[0],v] for z,v in zip(D,h)])
save('platform9',r,'sample nodes parent cap type elpd delta se')
save('folds9',f,'sample nodes parent cap type paper score')
r=[]
for cap in [1,.99,.95,.90]:
 D=sample();k=d.paper=='Brigatto2022';changed=sum(d.loc[k,'ri']>cap)
 v=d.loc[k,'pre.sd']/d.loc[k,'pre.mean'];w=d.loc[k,'post.sd']/d.loc[k,'post.mean']
 d.loc[k,'se']=np.sqrt((v*v+w*w-2*v*w*d.loc[k,'ri'].clip(upper=cap))/d.loc[k,'n'])
 D=blocks('review');bags=[[],[]]
 for p,y,S,H,W,C,t,freq in D:
  A=[];B=[]
  for i in np.flatnonzero((C<0).sum(0)==2):
   j,l=np.flatnonzero(C[:,i]<0);a1,b1=np.diff(W[[i,C[j].argmax(),C[l].argmax()]])
   q=np.zeros(len(y));q[j]=1;q[l]=-a1/(a1+b1);A.append(q);B.append(-q*(1/a1+1/b1))
  if A:
   for X,bag in zip([np.array(A),np.array(B)],bags):bag.append((X@y,X@S@X.T))
 t=-1+(np.arange(150)+.5)/30
 ll=np.array([fit(D,'bc'+str(x),summary=False)[0] for x in t])
 def gap(m,h):return pair(fit(D,m,h)[1]-fit(D,'sqrt',h)[1])
 r.append([cap,changed,*pool(bags[0],'D')[:3],*pool(bags[1],'K')[:3],*gap('linear',24),*gap('sqrtcap18',18),*gap('sqrtcap24',18),*quant(t,np.exp(ll-ls(ll)))])
save('brigatto9',r,'cap changed dlo D dhi klo K khi linear se r18 se18 r24 se24 lo power hi')
