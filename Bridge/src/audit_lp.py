"""Independent two-variable LP at both endpoints in untransformed recipe units."""
import numpy as np,pandas as pd
from scipy.optimize import linprog
def run():
 df=pd.read_csv('data/robust_grid.csv')
 cc=pd.read_csv('data/count_limits.csv')
 out=[]
 for row in df.itertuples():
  D=cc[cc.B==row.B]
  if row.model!='all':D=D[D['map']==row.model]
  C,t=D.c_B.iloc[0],D.t_B.iloc[0]
  a=[[1,0],[434.57,363.66],[-row.T,1]];b=[.40,200,0]
  for d in (1-row.epsilon,1+row.epsilon):
   a.append([-d,0]);b.append(-row.count_floor*C)
   for v in D.itertuples():
    base=v.p+v.c_B*(v.g*v.t_B+v.b*v.x_B-v.a)/.27
    a.append([d*v.a/.27,-d*v.g/.27]);b.append(d*v.p-base-row.margin)
  sol=linprog([0,1],a,b,method='highs')
  assert sol.status in (0,2)
  pred=sol.success
  val=(1+row.epsilon)*sol.fun/(C*t) if sol.success else np.nan
  for d in (1-row.epsilon,1+row.epsilon):
   a.append([0,d]);b.append(row.beta*C*t)
  j=linprog([-1,0],a,b,method='highs')
  assert j.status in (0,2)
  m=-(1-row.epsilon)*j.fun/C if j.success else np.nan
  out.append(dict(index=row.Index,ref=row.B,model=row.model,free_ok=pred==row.feasible,cap_ok=j.success==row.within,ratio_lp=val,error_I=abs(val-row.iodine_min),count_lp=m,error_count=abs(m-row.fmax)))
 q=pd.DataFrame(out);q.to_csv('results/lp_check.csv',index=False)
 print(q[['free_ok','cap_ok']].sum(),q[['error_I','error_count']].max(),len(q))
 assert q.free_ok.all() and q.cap_ok.all() and max(q.error_I.max(),q.error_count.max())<1e-7
if __name__=='__main__':run()
