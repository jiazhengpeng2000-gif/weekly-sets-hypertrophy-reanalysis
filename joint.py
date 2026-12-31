from core7 import *
from multiprocessing import Pool
def go(job):
 c,g=job;D=sample('deposit' if c=='deposit' else 'Delta')
 if c=='short':D=[z for z in D if z[0]!='Radaelli2015']
 out=[]
 for x in -1+(np.arange(100)+.5)*.05:
  (a,b,h),l,u,v=kernel(D,'bc'+str(x),24,g)
  A=a.sum(0);B=b.sum(0);H=h.sum(0)
  L=ls(l-.5*(A+np.log1p(.01*H)-B**2/(H+100)))
  out.append([c,g,x,L])
 return out
if __name__=='__main__':
 with Pool(4) as p:r=p.map(go,[(c,g) for c in ['Delta','short','deposit'] for g in -.5+(np.arange(40)+.5)*.05],chunksize=1)
 z=pd.DataFrame(sum(r,[]),columns=['sample','g','power','logev'])
 rows=[]
 for c,y in z.groupby('sample'):
  for mode in ['uniform','normal','bounded']:
   w=y.logev.to_numpy().copy();g=y.g.to_numpy();x=y.power.to_numpy()
   if mode=='normal':w-=.5*((g-.5)/.5)**2+.5*((x-.5)/1.)**2
   if mode=='bounded':w[(g<0)|(g>1)|(x>2)]=-np.inf
   p=np.exp(w-ls(w));z.loc[y.index,mode]=p
   def q(a):
    a0,j=np.unique(a,return_inverse=True);b=np.bincount(j,weights=p);return np.interp([.025,.5,.975],np.r_[0,b[b>0].cumsum()],np.r_[a0[b>0][0]-.025,a0[b>0]+.025])
   cor=np.cov(g,x,aweights=p)
   rows.append([c,mode,*q(g),*q(x),cor[0,1]/np.sqrt(cor[0,0]*cor[1,1])])
 z.to_csv('joint_grid.csv',index=False)
 pd.DataFrame(rows,columns='case prior glo gmed ghi llo lmed lhi corr'.split()).to_csv('joint.csv',index=False)
