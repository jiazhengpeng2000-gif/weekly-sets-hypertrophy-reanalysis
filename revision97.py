"""Collect Table 4 B/24 scores without changing prospective.py or its RNG."""
import numpy as np
import pandas as pd
import prospective as p
from unittest.mock import patch
archive=pd.read_csv('prospective.csv')
rows=[]
for n in (18,32):
    fits=[]
    original=p.loo
    def record(Y,S,H,x,nodes):
        score=original(Y,S,H,x,nodes)
        fits.append((Y,score))
        return score
    with patch.object(p,'loo',record):
        job=('B',24,.06,60,8,.5,0,1500,n)
        result=p.run(job) # B sets seed 4005 inside run
    ref=archive.query("design=='B' and rival=='24' and beta==.06 and N==60 and K==8 and r==.5 and selection==0 and reps==1500 and nodes==@n")
    np.testing.assert_allclose(result[9:],ref.iloc[0,9:].astype(float),atol=1e-13,rtol=0)
    Y=fits[0][0]
    if n==18:
        Y0=Y.copy()
        out=pd.DataFrame(Y.reshape(3000,16),columns=[f'y{i}_{w}' for i in range(1,9) for w in [24,36]])
        out.insert(0,'batch',np.tile(np.arange(1,1501),2))
        out.insert(0,'truth',np.repeat(['Root','Cap24'],1500))
    else: np.testing.assert_array_equal(Y,Y0)
    gap=(fits[0][1]-fits[1][1])*np.where(out.truth=='Root',1,-1)
    assert (abs(gap)>1e-9).all()
    out['gap'+str(n)]=gap
    for label in ['Root','Cap24','both']:
        v=gap if label=='both' else gap[out.truth==label]
        rows.append([n,label,len(v),sum(v>0),sum(v>=4),sum(abs(v)<4),sum(v<=-4)])
z=pd.DataFrame(rows,columns='nodes truth N positive right4 close wrong4'.split())
np.testing.assert_array_equal(z.iloc[:3,2:].values,z.iloc[3:,2:].values)
out.to_csv('draws97.csv',index=False)
z.to_csv('prospective97.csv',index=False)
print(z)
