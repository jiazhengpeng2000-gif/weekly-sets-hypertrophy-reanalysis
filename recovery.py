from core7 import *
from multiprocessing import Pool
M=mods[:10];R=300
def run(job):
 i,track=job
 D=sample(track);m=M[i];rng=np.random.default_rng(27191+i)
 _,__,(_,b,__,u,v)=fit(D,m)
 Y=[]
 for z in D:
  x=pred(z,m);V=z[2]+u*u*z[3]+v*v*np.outer(x,x)
  Y.append(b*x+rng.standard_normal((R,len(x)))@np.linalg.cholesky(V).T)
 L=[]
 for f in M:
  p=np.concatenate([fit(D,f,sim=[a[k:k+25] for a in Y]) for k in range(0,R,25)])
  D1=[(z[0],a[0],*z[2:]) for z,a in zip(D,Y)]
  assert np.max(abs(p[0]-fit(D1,f)[1]))<1e-9
  L.append(p)
 L=np.stack(L,axis=1);s=L.sum(-1)
 order=np.argsort(-s,axis=1)
 rows=[]
 for j in range(R):
  h,k=order[j,:2];d=L[j,h]-L[j,k];gap,se=pair(d)
  rows.append([m,j,M[h],M[k],gap,se,*s[j]])
 print(m,flush=True)
 return rows
if __name__=='__main__':
 for track in ['Delta','deposit']:
  suffix='' if track=='Delta' else '_deposit'
  with Pool(3) as pool:r=pool.map(run,[(i,track) for i in range(len(M))])
  a=pd.DataFrame(sum(r,[]),columns=['truth','rep','winner','second','gap','se']+M)
  a.to_csv('replicates'+suffix+'.csv',index=False)
  rows=[]
  for t in M:
   z=a[a.truth==t]
   for w in M:
    out=[]
    for h in range(3):
     p=((z.winner==w)&(z.gap>=h*z.se)).mean();out.extend([p,np.sqrt(p*(1-p)/R)])
    rows.append([t,w,*out])
  pd.DataFrame(rows,columns='truth winner first mc0 one mc1 two mc2'.split()).to_csv('recovery'+suffix+'.csv',index=False)
 