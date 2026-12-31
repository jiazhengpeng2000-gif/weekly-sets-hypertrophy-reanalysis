"""Incremental analyses on the matched records. No changes to the archive."""
from core7 import *
def save(name,rows,cols):
 pd.DataFrame(rows,columns=cols.split()).to_csv(name+'9_1.csv',index=False)
D=sample()
a=pd.read_csv('arms.csv')
rows=[]
for pub,y,S,H,W,C,t,F in D:
 g=a[a.paper==pub].reset_index(drop=True)
 assert np.array_equal(W,g.W)
 for i,j in zip(*np.triu_indices(len(y),1)):
  if C[i].argmin()!=C[j].argmin():continue
  l,h=C[i].argmax(),C[j].argmax()
  if not 24<=W[l]<W[h]:continue
  e=np.eye(len(y))[j]-np.eye(len(y))[i]
  v=e@y;s=np.sqrt(e@S@e)
  rows.append([pub,g.measure[l],g.id[l],g.id[h],W[l],W[h],g['pre.mean'][l],g['pre.mean'][h],v,s,v-1.96*s,v+1.96*s])
assert len(rows)==5
save('high',rows,'paper site lowID highID W1 W2 pre1 pre2 estimate se lower upper')
theta=np.arange(6.125,90,.25)
ll=np.array([fit(D,'k'+str(c),summary=False)[0] for c in theta])
assert np.ptp(ll[theta>45])<1e-11
r=[]
for u in [45,60,90]:
 t=theta[theta<u];v=ll[:len(t)];p=np.exp(v-ls(v))
 r.append([u,*quant(t,p),p[t>45].sum()])
save('knot',r,'upper lo median hi above45')
save('grid',zip(theta,ll),'knot logEvidence')
# Publication-level deletion requires refitting every fold.
def calc(D,model,random):
 u,v,l=prior(40,True);T=[]
 for z in D:
  paper,y,S,H=z[:4];x=pred(z,model,18);w=pred(z,random,18)
  V=S+u[:,None,None,None]**2*H+v[:,None,None]**2*np.outer(w,w)
  B=np.linalg.inv(V)
  T.append([len(y)*np.log(2*np.pi)+np.linalg.slogdet(V)[1]+y@B@y,y@B@x,x@B@x])
 def ev(A,b,h):return ls(l-.5*(A+np.log1p(h/100)-b*b/(h+100)),axis=(-2,-1))
 Q=np.stack(T,axis=1);s=Q.sum(1)
 return ev(*s)-ev(*(s[:,None]-Q))
r=[];f=[]
for case,omit in [('all',[]),('noR',['Radaelli2015']),('noS',['Starkey1996']),('neither',['Starkey1996','Radaelli2015']),('sd113',[])]:
 if case=='sd113':
  k=(d.paper=='Starkey1996')&(d.measure=='40% Posterior Thigh MT')&(d.n==14)
  assert k.sum()==1 and d.loc[k,'pre.sd'].item()==11.1
  x=11.3/d.loc[k,'pre.mean'];b=d.loc[k,'post.sd']/d.loc[k,'post.mean']
  d.loc[k,'se']=np.sqrt((x*x+b*b-2*d.loc[k,'ri']*x*b)/14)
  D=blocks('review')
 ds=[z for z in D if z[0] not in omit]
 for m,c in [('sqrt','sqrtcap18'),('linear','cap18')]:
  base=calc(ds,m,m);co=calc(ds,c,c);me=calc(ds,c,m)
  r.append([case,m,len(ds),*pair(co-base),*pair(me-base),*pair(me-co)])
  f.extend([[case,m,z[0],*vals] for z,*vals in zip(ds,base,co,me,me-co)])
save('paired',r,'sample model publications common seC mean seM difference se')
save('scores',f,'sample model paper parent common mean difference')
g=pd.read_csv('replicates_standard.csv');r=[]
for m,w in [('sqrt','linear'),('sqrt','sqrtcap18'),('sqrt','sqrtcap24'),('linear','cap18'),('linear','cap24')]:
 def win(i,j):
  z=g[g.truth==i];assert len(z)==300
  h=z[i]-z[j];return ((h>1e-9)+.5*(abs(h)<=1e-9)).mean()
 p,q=win(m,w),win(w,m);r.append([m,w,p,q,(p+q)/2])
save('standardPairs',r,'first second p q balanced')
# Preserve only common standard normal draws for independent R replay of schedule B.
rng=np.random.default_rng(4005)
Z=rng.standard_normal((1500,8,2));b=rng.standard_normal((1500,8,1))
np.savetxt('draws9_1.csv',np.concatenate([Z,b],axis=2).reshape(-1,3),delimiter=',',header='z1,z2,z3',comments='')
