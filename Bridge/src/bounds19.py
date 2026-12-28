"""Analytical test and alternative implementations of the heat operator."""
import numpy as np
import pandas as pd
from scipy.optimize import brentq
from scipy.special import iv
from kernel19 import *
from pathlib import Path
def realspace(m,L,N,z,nx):
 # independent repeated 1D convolutions of the readout weights,
 # followed by the time-time Gram matrix of their 3D products
 a=(L*m)**2/(2*N)
 taps=np.exp(-2*a)*iv(np.arange(4 if m==1 else 12),2*a)
 if m==2:taps=taps[taps>=1.e-10]
 taps/=2*taps.sum()-taps[0]
 def chain(n,start,ref):
  mat=np.zeros((n,n))
  for k,w in enumerate(taps):
   for i in range(n):
    for j in ([i-k,i+k] if k else [i]):
     j=(j if 0<=j<n else -j-1 if j<0 else 2*n-j-1) if ref else j%n
     mat[i,j]+=w
  x=np.zeros(n);x[m*start:m*start+m]=1./m
  h=[]
  for i in range(N):x=x@mat;h.append(x)
  w=np.stack(h);assert np.max(abs(w.sum(1)-1))<3e-12
  return w@w.T
 return m**3*np.mean(chain(nx*m,0,False)*chain(48*m,0,False)*chain(22*m,z,True))
def run():
 cc=pd.read_csv('data/count_limits.csv')
 sub=cc[cc.B=='B25s']
 aa=sub.set_index('map').loc['atom_sum']
 middle=.0025
 def zhi(v,e,adverse=0.):return (v.g*C*.25*(1-e)/(1+e)-v.w-.27*(v.p*e-adverse))/v.a
 def ymin(v,e,z):return (v.w+.27*v.p*e+v.a*z)/v.g
 def need(e,z):return max(ymin(v,e,z) for v in sub.itertuples())*(1+e)/((1-e)*C*.25)
 assert abs(zhi(aa,middle)-zmax)<1e-10
 x=[]
 for nx,m,N in [(200,1,960),(80,1,480),(80,2,480),(200,2,960)]:
  for L in (5.5,6.5):
   R=matrix(nx,m,L,N)
   for z in (5,11,16):
    v=factor(R,m,z)
    v2=realspace(m,L,N,z,nx)
    assert abs(v-v2)<1.e-12
    for d in (1-middle,1,1+middle):
     rho=A*d*zmax/(1-middle)
     x.append(dict(length=nx,h=1/m,N=N,L=L,layer=z,d=d,V=v,V_real=v2,difference=v-v2,rho=rho,b11=prob(rho,v),b12=prob(rho,v,k=12),req_rho=req(v)))
 df=pd.DataFrame(x)
 df.to_csv('results/kernel_check.csv',index=False,float_format='%.15g')
 v=df.V.max();print('max V',v,'all density lower',df.b11.min(),df.b12.min())
 # Uniform upper bound with a conservative upward rounding.
 assert v<.000968
 v=.000968
 reqR=req(v);zreq=reqR/A
 cut=brentq(lambda e:zhi(aa,e)-zreq,0,.0035)
 critical=need(middle,zreq)
 qhi=A*zmax*(1+middle)/(1-middle);r=.0025**(1/11)
 gtop=np.log(2)/(.12725*60*(qhi+np.sqrt(qhi*v*r/(1-r))))
 err=(zreq-zmax)*aa.a/.27
 print('threshold, req rho, zreq, f, beta, eps, error, gcrit',limit,reqR,zreq,zreq/C,critical,cut,err,gtop)
 print('bound',prob(qhi,v),prob(qhi,v,k=12),prob(A*zmax,v))
 assert .25*C*(1-middle)/(1+middle)<zreq
 assert zreq*434.57+363.66*max(ymin(w,middle,zreq) for w in sub.itertuples())<200*(1-middle)
 pd.DataFrame([dict(Vupper=v,rho_max=qhi,theta=limit,rho_req=reqR,z_req=zreq,count_floor=zreq/C,beta_min=critical,epsilon_limit=cut,atom_allowance=err,g_limit=gtop,bound_all=prob(qhi,v),bound_all12=prob(qhi,v,k=12),bound_low=prob(A*zmax,v))]).to_csv('results/threshold19.csv',index=False)
 arr=[]
 for e in [*np.arange(0,.003501,.00001),.003526622172069]:
  z=zhi(aa,e)
  assert all(z<=zhi(c,e)+1.e-12 for c in sub.itertuples())
  arr.append([e,z/C,A*z,prob(A*z,v),need(e,zreq)])
 pd.DataFrame(arr,columns=['epsilon','optical_ceiling','rho_low','right_lower_low','necessary_beta']).to_csv('results/bound_curve.csv',index=False)
 cases=[]
 for c in sub.itertuples():
  z=zhi(c,middle)
  for g in (.8,.90,.95,1.0,1.1):
   t=limit*.90/g
   cases.append([c.map,g,z/C,A*z,prob(A*z,v,t),prob(A*z*(1+middle)/(1-middle),v,t)])
 pd.DataFrame(cases,columns=['map','g','f','rho_low','b_low','b_all']).to_csv('results/activity.csv',index=False)
if __name__=='__main__':run()
