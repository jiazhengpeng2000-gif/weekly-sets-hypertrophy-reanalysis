from core7 import *
records=[]
def tally(name,a,b,v,w):
 for direction,q in [('A',v),('B',w),('both',np.r_[v,w])]:
  assert np.isfinite(q).all() and not (q==0).any()
  records.append([name,a,b,direction,len(q),sum(q>0),sum(q>=4),sum(abs(q)<4),sum(q<=-4)])
for tag in ['','_standard','_u18']:
 r=pd.read_csv('replicates'+tag+'.csv')
 for a,b in [('sqrt','linear'),('sqrt','sqrtcap18'),('sqrt','sqrtcap24'),('linear','cap18'),('linear','cap24')]:
  gap=r[a]-r[b]
  tally(tag[1:] or 'fitted',a,b,gap[r.truth==a].values,-gap[r.truth==b].values)
for (a,b),g in pd.read_csv('matched_draws93.csv').groupby(['design','cap']):
 tally('prospective',a,str(b),g.root.values,g.captrue.values)
pd.DataFrame(records,columns='scenario A B direction N positive right4 close wrong4'.split()).to_csv('separation96.csv',index=False)
D=sample(save=True)
a=pd.read_csv('arms.csv').set_index('id')
out=[]
for track,file in [('fractional','high9_1'),('total','upper94')]:
 for z in pd.read_csv(file+'.csv').itertuples():
  g=a.loc[[z.lowID,z.highID]]
  assert g.pool.nunique()==1 and g.F.nunique()==1 and (g.design=='between').all()
  assert np.allclose(g['sets.week.'+('fractional' if track=='fractional' else 'all')],[z.W1,z.W2])
  x=g['pre.sd']/g['pre.mean'];y=g['post.sd']/g['post.mean']
  point=np.diff(np.log(g['post.mean']/g['pre.mean']))[0]
  for r in ['archive',.90,.80,.70]:
   rho=g.ri if r=='archive' else g.ri*0+r
   se=np.sqrt(((x*x+y*y-2*rho*x*y)/g.n).sum())
   if r=='archive':assert np.allclose([point,se],[z.estimate,z.se],rtol=0,atol=1e-12)
   out.append([track,z.paper,z.site,z.lowID,z.highID,r,*rho,point,se,point-1.96*se,point+1.96*se])
pd.DataFrame(out,columns='track paper site low high r r1 r2 point se lower upper'.split()).to_csv('intervals96.csv',index=False)
