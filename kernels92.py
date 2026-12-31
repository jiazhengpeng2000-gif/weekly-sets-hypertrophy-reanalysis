from core7 import *
D=sample()
def score(m,k,rho=1,scale=.03,top=.18,n=40,flip=False):
 u,l=np.polynomial.legendre.leggauss(n);u=(1+u)*top/2;l=np.log(l)-.5*(u/scale)**2;l-=ls(l)
 v=u if k else np.array([0]);w=np.add.outer(l,l if k else [0])
 T=[]
 for z in D:
  p,y,S,H,W,C,t,f=z
  x=pred(z,m) if m else y*0
  b=pred(z,k) if k else y*0
  pool=(C<0).argmax(1)
  G=np.outer(b,b)*(rho+(1-rho)*np.equal.outer(pool,pool))
  if flip:
   A=np.eye(len(x))
   for i in np.unique(pool):
    j=np.flatnonzero(pool==i);A[j,j[-1]]=-1
   x=A@x;y=A@y;S=A@S@A.T;H=A@H@A.T;G=A@G@A.T
  V=S+H*u[:,None,None,None]**2+G*v[:,None,None]**2
  B=np.linalg.inv(V)
  T.append([len(y)*np.log(2*np.pi)+np.linalg.slogdet(V)[1]+y@B@y,y@B@x,x@B@x])
 def ev(A,b,h):return ls(w-.5*(A+np.log1p(h/100)-b*b/(h+100)),axis=(-2,-1))
 Q=np.stack(T,axis=1);s=Q.sum(1)
 return ev(*s)-ev(*(s[:,None]-Q))
f={};rows=[]
for tag,m,k in [('RR','sqrt','sqrt'),('LR','linear','sqrt'),('RL','sqrt','linear'),('LL','linear','linear'),('ZR',None,'sqrt'),('ZL',None,'linear'),('Z',None,None)]:
 f[tag]=score(m,k)
 assert max(abs(f[tag]-score(m,k,flip=True)))<1e-10
 for sd in [.03,.06]:
  a=score(m,k,scale=sd);b=score(m,k,scale=sd,top=.36,n=80)
  rows.append([tag,sd,a.sum(),b.sum(),max(abs(a-b))])
  if sd==.06:f[tag+'wide']=b
 if tag in ['RR','LL']:
  for r in [0,.5]:f[tag+str(r)]=score(m,k,r)
z=pd.DataFrame(f,index=[x[0] for x in D])
z.index.name='paper';z.to_csv('kernels92.csv')
for m,k in [('RR','sqrt'),('LL','linear'),('ZR','zeroR'),('ZL','zeroL'),('Z','null')]:assert np.allclose(f[m],fit(D,k)[1],rtol=0,atol=1e-10)
df=pd.DataFrame(rows,columns='spec sd bound18 bound36 maxFold'.split());df.to_csv('tails92.csv',index=False)
out=[]
for a,b in [('LL','RR'),('ZL','ZR'),('LR','RR'),('LL','RL'),('RL','RR'),('LL','LR'),('LL0','RR0'),('LL0.5','RR0.5'),('LLwide','RRwide')]:
 out.append([a,b,*pair(f[a]-f[b])])
out.append(['LL-ZL','RR-ZR',*pair(f['LL']-f['ZL']-f['RR']+f['ZR'])])
pd.DataFrame(out,columns=['first','second','delta','se']).to_csv('contrasts92.csv',index=False)
