from core7 import *
from multiprocessing import Pool
from scipy.stats import norm as normal
designs={'A':[12,36],'B':[12,24,36],'C':[18,36],'P':[18,36],'D':[18,27,36],'E':[12,18,36],'F':[12,30,36],'G':[12,18,24,36]}
def loo(Y,S,H,x,n):
 a,l=grid(n);l=l-.5*(a/.03)**2
 V=S+np.repeat(a,n)[:,None,None]**2*H+np.tile(a,n)[:,None,None]**2*np.outer(x,x)
 B=np.linalg.inv(V);z=B@x
 T=np.einsum('bti,btj->bij',Y,Y);A=Y.sum(1);K=Y.shape[1]
 def joint(t,s,k):
  h=100+k*(z@x)
  c=np.add.outer(l,l).ravel()-k/2*np.linalg.slogdet(V)[1]-.5*np.log(h/100)
  return ls(c-.5*t.reshape(len(t),-1)@B.reshape(len(B),-1).T+.5*(s@z.T)**2/h,axis=1)
 full=joint(T,A,K)
 return sum(full-joint(T-y[:,:,None]*y[:,None,:],A-y,K-1) for y in Y.transpose(1,0,2))
def run(job):
 code,rival,beta,N,K,r,sel,rep,n=job
 w=np.array(designs[code]);k=len(w);paired=code=='P'
 eff=N*.75 if paired else (N/k)*np.where(w>=24,.75,1.)
 C=np.eye(k)[1:]-np.eye(k)[0];H=C@C.T/2
 Q=.006*((1-r)*np.eye(k)+r if paired else np.eye(k))
 S=C@(Q/eff)@C.T;V=S.copy();bias=np.zeros(k-1)
 if sel:
  # keep latent selection score above its first quartile, with the specified
  # correlation to high-dose potential response. Paired limbs share retention.
  t=normal.ppf(.25);h=normal.pdf(t)/.75
  if paired:
   a=sel*Q[:,-1]/np.sqrt(.006);bias=C@a*h;V=C@(Q-h*(h-t)*np.outer(a,a))@C.T/eff
  else:
   a=sel*np.sqrt(.006)*(w>=24);bias=C@a*h;V=C@np.diag((.006-h*(h-t)*a*a)/eff)@C.T
 alt='Emax' if rival=='sat' else 'k'+str(rival)
 X=np.array([C@norm(m,w) for m in ['sqrt',alt]])
 seed={'P':4003,'C':4004,'B':4005}.get(code,4100+ord(code))
 rng=np.random.default_rng(seed)
 E=rng.normal(size=(rep,K,k-1))@np.linalg.cholesky(V+.02**2*H).T+bias
 b=beta+.015*rng.normal(size=(rep,K,1))
 Y=np.concatenate([E+(.70 if paired else 1)*b*x for x in X])
 xx=[x/x[-1] if x[-1]>0 else x for x in X]
 if np.allclose(*xx,rtol=0,atol=1e-12):gap=np.zeros(2*rep)
 else:gap=loo(Y,S,H,xx[0],n)-loo(Y,S,H,xx[1],n)
 v=gap.reshape(2,rep)*np.array([[1],[-1]]);a=(v>1e-9)+.5*(abs(v)<=1e-9)
 return [*job,*a.mean(1),a.mean(),a.mean(0).std(ddof=1)/np.sqrt(rep),(abs(v)<=1e-9).mean(),bias[-1]]
if __name__=='__main__':
 jobs=[]
 for code in designs:
  for rival in [15,18,21,24,27,30,'sat']:
   jobs.append((code,rival,.06,60,8,.5,0,1500,18))
   if rival in [18,24,'sat']:
    jobs.append((code,rival,.06,60,8,.5,0,1500,32))
    if code in ['B','C','D','P']:
     for i in [(.03,.09),(30,120),(4,16),(.3,.7),(-.5,.5)]:
      if i[0]==.3 and code!='P':continue
      for a in i:
       q=[.06,60,8,.5,0];q[[.03,30,4,.3,-.5].index(i[0])]=a
       jobs.append((code,rival,*q,1500,18))
 with Pool(4) as p:rows=p.map(run,jobs,chunksize=1)
 pd.DataFrame(rows,columns='design rival beta N K r selection reps nodes root alternative balanced mcse ties bias'.split()).to_csv('prospective.csv',index=False)
