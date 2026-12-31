from multi import *
import re
blind=pd.read_csv('blind_extraction.csv',dtype=str,keep_default_na=False)
assert blind.shape==(96,29) and blind.paper.nunique()==9
assert set(blind[blind.paper.eq('Mitchell2012')].weeks)=={'10'}
base=d.copy()
assert set(base.query('number==51').id)==set(range(162,168))
assert set(base.query('number==51').weeks)=={12}
ns={}
for j,i in enumerate([77,81,85,78,82,86,79,83,87,80,84,88],44):
 r=blind.iloc[j];z=base[base.id==i].iloc[0]
 assert float(r.pre_mean)==z['pre.mean'] and float(r.post_mean)==z['post.mean']
 if int(r.post_n)!=z.n:ns[i]=int(r.post_n)
assert ns=={82:11,83:9,87:9}
ci={15:{},17:{}};crows=[]
for j,i in enumerate([1,2,3]):
 z=base[base.id.isin([i,i+3])];h=blind.iloc[36+j*2]
 for k,(_,row) in enumerate(z.iterrows()):
  b=blind.iloc[37+2*j-k]
  assert all(float(b[f])==row[g] for f,g in [('pre_mean','pre.mean'),('post_mean','post.mean'),('pre_dispersion','pre.sd'),('post_dispersion','post.sd'),('post_n','n')])
 ll,uu=map(float,re.search(r'95% CI = ([-.0-9]+) to ([-.0-9]+)',h.paired_covariance).groups())
 w=z.n-1
 def pool(a):return np.sqrt((w*z[a]**2).sum()/w.sum())
 x,y=pool('pre.sd'),pool('post.sd')
 for df in [17,15]:
  se=(uu-ll)/2/t.ppf(.975,df)
  sd=se/np.sqrt((1/z.n).sum())
  rho=(x*x+y*y-sd*sd)/(2*x*y)
  assert -1<rho<1
  ci[df].update({i:rho,i+3:rho})
  crows.append([i,i+3,h.site,ll,uu,df,x,y,se,sd,rho])
pd.DataFrame(crows,columns='low_id high_id site lower upper df pooled_pre pooled_post se_diff sd_change r'.split()).to_csv('ci_reconstruction.csv',index=False)
def setup(case):
 d.loc[:,:]=base
 if case=='raw':return blocks('raw')
 d.loc[d.number==51,'weeks']=10
 for i,n in ns.items():d.loc[d.id==i,'n']=n
 for p in d.loc[d.id.isin(ns),'pool'].unique():
    z=d[d.pool==p];w=z.n-1
    d.loc[z.index,'pooled.pre.sd']=np.sqrt((w*z['pre.sd']**2).sum()/w.sum())
 if case.startswith(('C','D')):
  k=d.number==1
  d.loc[k,'ri']=.9 if '90' in case else d.loc[k,'id'].map(ci[int(case[1:3])])
 a=d['pooled.pre.sd']/d['post.mean'];b=d['post.sd']/d['pre.mean']
 v=(a*a+b*b-2*d.ri*a*b)/d.n
 affected=(d.n!=base.n)|(d.ri!=base.ri)|(d['pooled.pre.sd']!=base['pooled.pre.sd'])
 d.loc[affected,'vi']=v[affected];d.loc[affected,'se']=np.sqrt(v[affected])
 assert (d.se>0).all() and np.allclose(d.se**2,d.vi)

 if case.startswith('cross') or case in ['weeks12','weeks26','rondelta']:
  from extra import extra
  return extra(case)
 ds=blocks(case,{'r0':0,'r8':.8}.get(case,.5),{'c0':0,'c8':.8}.get(case,.5),case=='freq',case=='corrected')
 if case.startswith('omit'):ds=[z for z in ds if not z[0].startswith({'omit26':'Radaelli','omit66':'Enes','omitLongo':'Longo'}[case])]
 return ds
