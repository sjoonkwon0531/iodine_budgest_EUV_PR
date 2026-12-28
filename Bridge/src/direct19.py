"""Requires make native in the legacy archive. Run from Bridge with PYTHONPATH set by Makefile."""
import sys,csv
from pathlib import Path
import numpy as np
from multiprocessing import Pool
from experiment import D,run,read_field,get_fields
import os
C=.371557979765
a=.06782812598409; b=.3804719772063; g=.9083213681965; p=4.427790009827
e=.0025;l=1-e;u=1+e;w=C*(g*.25+.1*b-a)
y=.25*C*l/u; z=(g*y-w-.27*p*e)/a; z9=.9*C; y9=(w+.27*p*e+a*z9)/g
cases={'B25s':D['B25s'],'Rmax':run.des('Rmax',c=z/l,xT=y/z),'R90':run.des('R90',c=z9/l,xT=y9/z9)}
def sim(q):
 k,fac,seed=q
 d=34.6263409641*fac;v=cases[k]
 par,t=get_fields(k,seed,d,v,n=960,lx=200)
 row=read_field(par,t,v,True)
 return dict(recipe=k,dose_factor=fac,seed=seed,dose=d,c=v['c'],xT=v['xT'],rho=par.rho_pag,alpha=par.alpha_um,**row)
if __name__=='__main__':
 jobs=[(k,fac,seed) for seed in range(19101,19125) for k,fac in [('B25s',1),('Rmax',1),('Rmax',2),('R90',1)]]
 with Pool(int(os.getenv('WORKERS','4'))) as pl,open('data/raw_direct19.csv','w',newline='') as f:
  for j,row in enumerate(pl.imap(sim,jobs)):
   if j==0:
    out=csv.DictWriter(f,fieldnames=list(row));out.writeheader()
   out.writerow(row)
   if j%8==7:f.flush();print(j+1,flush=True)
