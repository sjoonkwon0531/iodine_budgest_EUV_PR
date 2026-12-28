import pandas as pd,numpy as np
from scipy.special import rel_entr
from scipy.optimize import brentq
from kernel19 import C,A
from pathlib import Path
def save(rows,name):
 df=pd.DataFrame(rows)
 df.to_csv('results/'+name+'.csv',index=False,float_format='%.13g')
 print(df.to_string(index=False))
def run():
 s=pd.read_csv('data/raw_direct19.csv')
 assert len(s)==96 and not s.duplicated(['recipe','seed','dose_factor']).any()
 d=[]
 for (k,f),x in s.groupby(['recipe','dose_factor']):
  assert x.seed.tolist()==list(range(19101,19125))
  assert x['missing'].between(0,1).all() and (x.CD.isna()==(x.n_traces==0)).all()
  d.append(dict(film=k,dose_multiplier=f,n=len(x),available=x.CD.count(),CD=x.CD.mean(),LWR=x.LWR.mean(),missing_pct=100*x.missing.mean(),field_sd_pct=100*x.missing.std(),n_lost=round(x.missing.sum()*1200),total=len(x)*1200))
 save(d,'direct19')
 e=pd.read_csv('data/raw_envelope19.csv')
 assert e.seed.tolist()==list(range(20001,22049)) and (e.positions==1200).all()
 x=e.blocked_right/e.positions
 save([dict(n=len(e),mean_right=x.mean(),sd=x.std(),lower=x.mean()-np.sqrt(np.log(20)/(2*len(x))),mean_either=(e.blocked_either/e.positions).mean())],'envelope19')
 a=pd.read_csv('data/raw_sweep19.csv')
 c=pd.read_csv('data/count_limits.csv').query("B=='B25s'")
 assert len(a)==2048*14 and (a.positions==1200).all()
 for g in (.90,1.):
  assert np.all(np.diff(a[a.activity==g].pivot(index='seed',columns='rho',values='blocked_right'),axis=1)<=0)
 res=[]
 for (g,rho),f in a.groupby(['activity','rho']):
  assert f.seed.tolist()==list(range(23001,25049))
  x=f.blocked_right/f.positions; q=x.mean()
  def fn(t):return rel_entr(q,t)+rel_entr(1-q,1-t)-np.log(14/.05)/len(x)
  p=brentq(fn,1e-32,q,xtol=1e-18) if q>1e-6 and fn(1e-32)>0 else 0
  z=rho/A
  def imin(e):return max((v.a*z+v.w+.27*v.p*e)/v.g for v in c.itertuples())*(1+e)/((1-e)*C*.25)
  res.append(dict(g=g,rho=rho,n=len(x),q=q,lower=p,excluded=int(p>.0025),count=z/C,beta_025=imin(.0025),beta_zero=imin(0)))
 save(res,'sweep19')
if __name__=='__main__':run()
