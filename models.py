import numpy as np,pandas as pd
from scipy.special import logsumexp,ndtr
from scipy.optimize import brentq
fs=dict(sqrt=lambda x:np.sqrt(1+x),linear=lambda x:x,log=np.log1p,Emax=lambda x:x/(10+x),**{'cap'+str(t):lambda x,t=t:np.minimum(t,x) for t in [12,18,24]},null=lambda x:x*0)
