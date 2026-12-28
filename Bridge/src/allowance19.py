"""Relaxation of matching needed to clear a necessary count floor, not a patterning prediction."""
import pandas as pd
from kernel19 import A,C
from scipy.optimize import linprog
def main():
 v=pd.read_csv('data/count_limits.csv').query("B=='B25s'")
 low=pd.read_csv('results/threshold19.csv').iloc[0].rho_req
 grid=pd.read_csv('results/sweep19.csv').query("g==0.9 and excluded==1").rho.max()
 out=[]
 for kind,rho in [('moment',low),('simulation',grid)]:
  e=.0025;l,u=1-e,1+e;z=rho/A;y=C*.25*l/u
  assert y<z<.4*l and 434.57*z+363.66*y<200*l
  for j in v.itertuples():
   alpha=j.p+j.w/.27
   gap=alpha-(l*j.p+(j.g*y-j.a*z)/.27)
   out.append(dict(test=kind,map=j.map,z=z,y=y,alpha=alpha,gap=gap,gap_pct=100*gap/alpha))
  for frac in (True,False):
   mat=[[1,0,0],[434.57,363.66,0],[-1,1,0],[0,u,0],[-l,0,0]]
   rhs=[.4,200,0,C*.25,-z]
   for j in v.itertuples():
    a=j.p+j.w/.27
    mat.append([l*j.a/.27,-l*j.g/.27,-a if frac else -1])
    rhs.append(l*j.p-a)
   f=linprog([0,0,1],mat,rhs)
   assert f.success
   val=max(r['gap_pct']/100 if frac else r['gap'] for r in out if r['test']==kind)
   assert abs(f.fun-val)<1e-11
 pd.DataFrame(out).to_csv('results/allowance19.csv',index=False,float_format='%.13g')
if __name__=='__main__':main()
