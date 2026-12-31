from multi import *
# Post-lock extensions. Opposite leg allocation LI/VLI-SI and VSI-LI/SI implies positive cross-number contrast covariance.
def extra(case):
 ds=blocks()
 for i,b in enumerate(ds):
  name,y,S,H,w,C,t,f=b
  if name=='Longo2022' and case.startswith('cross'):
   rho=float(case[5:])
   assert np.allclose(w,[4.6,6,6,9])
   se=d.set_index('id').se
   S[0,1]=S[1,0]=rho*(se[7]*se[9]+se[8]*se[10])
   assert S[0,1]>0
   assert np.linalg.eigvalsh(S).min()>0
  if name=='Enes2023' and case=='weeks12':
   t[:]=12
   w[:]=np.select([w<25,w<32],[22,32],default=37)
  if name=='Radaelli2015' and case=='weeks26':t[:]=26
  if name=='Ronnestad2007' and case=='rondelta':
   e=data('review').query('number==7').sort_values(['pool','W'])
   se=e.se.to_numpy().copy()
   for k,(_,row) in enumerate(e.iterrows()):
    if row.id in (44,46):
     a=row['pooled.pre.sd']/(row['pre.mean']*np.exp(row.yi));b=row['post.sd']/row['pre.mean']
     se[k]=np.sqrt((a*a+b*b-2*row.ri*a*b)/row.n)
   R=np.equal.outer(e.group.values,e.group.values)*(.5+.5*np.eye(len(e)))
   S[:]=C@(R*np.outer(se,se))@C.T
 return ds
