from prospective import *
a=pd.read_csv('arms.csv')
out=[]
for rule in ['direct','fractional','all']:
 for _,g in a.groupby(['number','pool','F']):
  w=sorted(set(g['sets.week.'+rule]))
  if sum(x>=24 for x in w)>=2:out.append([rule,g.paper.iloc[0],g.measure.iloc[0],g['upper.lower'].iloc[0],*w[-2:]])
pd.DataFrame(out,columns='rule paper measure region lo hi'.split()).to_csv('high93.csv',index=False)
u=[];v=[]
for case,sd in [('Delta',.05),('Delta',.1),('Delta',.2),('raw',.1)]:
 D=sample(case)
 for an in [24,18]:
  fits={m:fit(D,m,an,sd=sd) for m in (['sqrt','linear','log','Emax','cap12'] if an==24 else ['sqrt','linear','sqrtcap18','sqrtcap24','cap18','cap24'])}
  for m,(_,f,s) in fits.items():
   ref='linear' if m.startswith('cap') else 'sqrt'
   u.append([case,sd,an,m,s[1],f.sum(),ref,*pair(f-fits[ref][1])])
   for z,h in zip(D,f):v.append([case,sd,an,m,z[0],h])
pd.DataFrame(u,columns='case sd anchor model median score ref delta se'.split()).to_csv('priors93.csv',index=False)
pd.DataFrame(v,columns='case sd anchor model paper score'.split()).to_csv('folds93.csv',index=False)
# Match mean and slope SD at the endpoints, preserving design-specific sampling loss.
def matched(job):
 code,c=job
 w=np.array(designs[code]);C=np.eye(3)[1:]-np.eye(3)[0];H=C@C.T/2
 S=C@np.diag(.006/(20*np.where(w>=24,.75,1)))@C.T
 rng=np.random.default_rng(9301)
 E=rng.normal(size=(1500,8,2))@np.linalg.cholesky(S+.02**2*H).T
 b=.06+.015*rng.normal(size=(1500,8,1))
 X=[C@np.sqrt(1+w),C@np.minimum(w,c)]
 x,y=[z/z[-1] for z in X];Y=np.concatenate([E+b*x,E+b*y])
 gap=(loo(Y,S,H,x,32)-loo(Y,S,H,y,32)).reshape(2,-1)*np.array([[1],[-1]])
 h=(gap>1e-9)+.5*(abs(gap)<=1e-9)
 return pd.DataFrame(dict(design=code,cap=c,rep=range(1500),root=gap[0],captrue=gap[1])),[code,c,*h.mean(1),h.mean(),h.mean(0).std(ddof=1)/np.sqrt(1500)]
if __name__=='__main__':
 with Pool(3) as p:q=p.map(matched,[(code,c) for code in 'BEF' for c in range(15,31,3)])
 pd.concat([j for j,r in q]).to_csv('matched_draws93.csv',index=False)
 pd.DataFrame([r for j,r in q],columns='design cap root rival balanced mcse'.split()).to_csv('matched93.csv',index=False)
