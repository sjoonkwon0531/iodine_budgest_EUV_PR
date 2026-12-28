"""Positive, normalized in real arithmetic. Exact grid operators with archived tap cutoffs."""
import numpy as np
from scipy.special import ive
from scipy.fft import fft,ifft,dct,idct
A=1.20*.602214076
C=200/538.274
limit=np.log(2)/(.12725*.9*60)
zmax=.112870105823
def eig(n,m,L,N,ref=False):
 a=(L*m)**2/(2*N)
 j=np.arange(4 if m==1 else 12)
 w=ive(j,2*a)
 if m==2:w[w<1e-10]=0
 w=w/(w[0]+2*w[1:].sum())
 return w[0]+2*np.cos((1 if ref else 2)*np.pi*np.outer(np.arange(n)/n,j[1:]))@w[1:]
def matrix(nx,m,L,N):
 t=eig(nx*m,m,L,N)[:,None,None]*eig(48*m,m,L,N)[None,:,None]*eig(22*m,m,L,N,True)[None,None,:]
 assert np.max(np.abs(t))<1+1e-13 and t.min()>0
 t[0,0,0]=1
 out=np.ones_like(t)
 mask=t!=1
 out[mask]=t[mask]*(-np.expm1(N*np.log(t[mask])))/(N*(1-t[mask]))
 return out
def apply(field,R):
 a=dct(field,type=2,axis=2,norm='ortho')
 b=ifft(ifft(fft(fft(a,axis=0),axis=1)*R,axis=0),axis=1).real
 return idct(b,type=2,axis=2,norm='ortho')
def factor(R,m,z):
 nx,ny,nz=R.shape
 def av(n):return np.abs(np.exp(2j*np.pi*np.outer(np.arange(m),np.arange(n)/n)).mean(0))**2
 bz=2*np.cos(np.pi*np.outer(np.arange(m*z,m*z+m)+.5,np.arange(nz)/nz)).mean(0)**2
 bz[0]=1
 return np.mean(R**2*av(nx)[:,None,None]*av(ny)[None,:,None]*bz[None,None,:])*m**3
def prob(q,v,th=limit,k=11):
 delta=np.maximum(th-q,0.)
 return (delta**2/(delta**2+q*v))**k
def req(v,th=limit,k=11,target=.0025):
 r=target**(1/k);b=v*r/(1-r)
 return (2*th/(np.sqrt(b+4*th)+np.sqrt(b)))**2
