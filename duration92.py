from joint import *
if __name__=='__main__':
 with Pool(3) as pool:
  new=pool.map(go,[('Delta',1.5+(i+.5)*.05) for i in range(40)])
 a=pd.read_csv('joint_grid.csv').query('sample=="Delta"').iloc[:,:4]
 a=pd.concat([a,pd.DataFrame(sum(new,[]),columns=a.columns)],ignore_index=True)
 a.to_csv('extended92.csv',index=False)
 rows=[]
 for hi in [1.5,2.5,3.5]:
  z=a[a.g<hi]
  w=np.exp(z.logev-ls(z.logev))
  def q(v):
   p=w.groupby(v).sum()
   return np.interp([.025,.5,.975],np.r_[0,p.cumsum()],np.r_[p.index[0]-.025,p.index+.025])
  rows.append([hi,*q(z.g),*q(z.power),w[z.g>1.5].sum(),w[z.g>hi-.1].sum()])
 pd.DataFrame(rows,columns='upper g025 g50 g975 l025 l50 l975 above15 last10'.split()).to_csv('duration92.csv',index=False)
