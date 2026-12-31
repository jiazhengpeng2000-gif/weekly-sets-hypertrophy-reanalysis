from core7 import *
from multiprocessing import Pool
def dataset(case):
 sample()
 a=data('review').copy()
 ix=a.id.isin([201,202,203,204,207,208,209,210])
 assert ix.sum()==8 and (a.loc[ix,'design']=='within').all()
 if case not in ['archive','withoutVV']:
  a.loc[ix,'vi']*=a.loc[ix,'n']/21
  a.loc[ix,'se']=np.sqrt(a.loc[ix,'vi'])
  a.loc[ix,'n']=21
 if case=='trained':a=a[a['train.status']=='trained']
 if case=='omit':a=a[a.paper!='Radaelli2015']
 if case=="withoutVV":a=a[a.paper!="Van Vossel2023"]
 a=a[a.groupby(['number','pool']).W.transform('nunique')>1]
 assert a.groupby(['number','pool']).measure.nunique().max()==1
 out=[]
 for p,g in a.groupby('paper'):
  g=g.sort_values(['number','pool','W','F','id']).reset_index(drop=True)
  j=g.groupby(['number','pool']).W.transform('idxmin').values
  C=(np.eye(len(g))-np.eye(len(g))[j])[j!=g.index]
  def eq(k):return np.equal.outer(g[k].values,g[k].values)
  V=np.outer(g.se,g.se)*eq('number')*(.5+.5*eq('pool'))*np.where(eq('group'),1,np.where((g.design=='between').values[:,None],0,.5))
  assert np.allclose(V,V.T)
  S=C@V@C.T;assert np.linalg.eigvalsh(S).min()>0
  out.append((p,C@g.yi.values,S,C@C.T/2,g.W.values,C,g.weeks.values,g.F.values))
 return out,a
def job(case):
 D,a=dataset(case);u,v,l=prior(40,True);cache=[]
 for p,y,S,H,w,C,t,f in D:
  U=np.linalg.inv(S+u[:,None,None]**2*H)
  Y=np.array([y,C@np.log(f),C@f,np.zeros_like(y)]).T
  cache.append((U,U@Y,Y.T@U@Y,len(y)*np.log(2*np.pi)-np.linalg.slogdet(U)[1]))
 def calc(m,an):
  Z=[]
  for z,(U,G,B,L) in zip(D,cache):
   x=pred(z,m,an);h=U@x@x;b=x@G
   den=1+h[:,None]*v*v;r=v*v/den
   bx=b*0 if m.startswith('zero') else b;h=h*0 if m.startswith('zero') else h
   Z.append((L[:,None]+np.log(den)+B[:,0,0,None]-r*b[:,0,None]**2,bx[:,0,None]/den,h[:,None]/den,
    B[:,0,1:].T[:,:,None]-r*(b[:,0,None]*b[:,1:]).T[:,:,None],bx[:,1:].T[:,:,None]/den,
    np.diagonal(B,axis1=1,axis2=2)[:,1:].T[:,:,None]-r*b[:,1:].T[:,:,None]**2))
  A,B,H,E,J,K=[np.stack(k) for k in zip(*Z)]
  def ev(a,b,h,e,j,k,summary=False):
   q=k+100;d=h+100-j*j/q;mu=(b-j*e/q)/d
   g=l-.5*(a+np.log(q*d/1e4)-e**2/q-mu**2*d)
   t=ls(g,axis=(-2,-1))
   if not summary:return t
   mass=np.exp(g-t[:,None,None])
   def ci(mean,sd):
    return [brentq(lambda x:np.sum(pi*ndtr((x-mm)/ss))-p,-5,5) for pi,mm,ss in zip(mass,mean,sd) for p in [.025,.5,.975]]
   return t,np.c_[np.reshape(ci(mu,1/np.sqrt(d)),(3,3)),np.reshape(ci((e-j*mu)/q,np.sqrt(1/q+(j/q)**2/d)),(3,3))]
  T=[A[:,None],B[:,None],H[:,None],E,J,K];s=[x.sum(0) for x in T]
  lm,ci=ev(*s,True)
  if m.startswith('zero'):ci[:,:3]=0
  ci[2,3:]=0
  return lm,lm[:,None]-ev(*[x-y for x,y in zip(s,T)]).T,ci
 rows=[];folds=[]
 for an in [24,18]:
  res={m:calc(m,an) for m in (['sqrt','linear','zeroR','zeroL'] if an==24 else ['sqrt','sqrtcap18','sqrtcap24'])}
  if an==24:
   for key,prefix,lo,hi,n in [('power','bc',-1,4,150),('knot','k',6,45,156)]:
    theta=lo+(np.arange(n)+.5)*(hi-lo)/n
    q=[calc(prefix+str(j),an) for j in theta]
    M,F=[np.stack(x) for x in list(zip(*q))[:2]];t=ls(M,axis=0)
    res[key]=(t-np.log(n),t[:,None]-ls(M[:,:,None]-F,axis=0),np.array([[*quant(theta,p),np.nan,np.nan,np.nan] for p in np.exp(M-t).T]))
  for m,(_,F,ci) in res.items():
   ref='linear' if m=='zeroL' else 'sqrt'
   for i,b in enumerate(['log','linear','none']):
    rows.append([case,b,len(D),len(a)-sum(len(z[1]) for z in D),sum(len(z[1]) for z in D),an,m,F[i].sum(),ref,*pair(F[i]-res[ref][1][i]),*ci[i]])
    folds.extend([[case,b,an,m,z[0],s] for z,s in zip(D,F[i])])
 return rows,folds
if __name__=='__main__':
 D,a=dataset('full')
 a[['paper','id','number','pool','W','F','weeks','n','measure','train.status']].to_csv('eligible96.csv',index=False)
 h=a[a.paper=='Van Vossel2023'][['id','n','delta.sd','delta.se']].copy()
 h['implied_n']=(h['delta.sd']/h['delta.se'])**2
 h.to_csv('denominators96.csv',index=False)
 with Pool(3) as p: r=p.map(job,['full','omit','trained','archive','withoutVV'])
 for b,k,h in zip(zip(*r),['estimates96','folds96'],['sample adjust papers groups contrasts anchor model elpd ref delta se lo med hi flo fmed fhi','sample adjust anchor model paper score']):
  pd.DataFrame(sum(b,[]),columns=h.split()).to_csv(k+'.csv',index=False)
