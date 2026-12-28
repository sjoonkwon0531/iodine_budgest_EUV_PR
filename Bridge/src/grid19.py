from kernel19 import *
from scipy.fft import rfft2,irfft2
from multiprocessing import Pool
import os,csv
def init():
 global R
 R=matrix(200,1,5.5,960)[:,:25,:]
def calc(seed):
 rng=np.random.default_rng(seed)
 u=0.;P=np.zeros((200,48,22));rows=[]
 for rho in [.095,.100,.105,.110,.115,.120,.125]:
  P+=rng.poisson(rho-u,P.shape);u=rho
  b=dct(P,type=2,axis=2,norm='ortho')
  h=idct(irfft2(rfft2(b,axes=(0,1))*R,axes=(0,1)),type=2,axis=2,norm='ortho')
  right=h[:,:,[5,11,16]].reshape(200,2,24,3)[:,:,13:,:].max(axis=2)
  for g in (.90,1.):rows.append((seed,rho,g,int((right<limit*.90/g).sum()),right.size))
 return rows
if __name__=='__main__':
 with Pool(int(os.getenv('WORKERS','3')),initializer=init) as p,open('data/raw_sweep19.csv','w',newline='') as f:
  w=csv.writer(f);w.writerow(['seed','rho','activity','blocked_right','positions'])
  for s,rows in enumerate(p.imap(calc,range(23001,25049))):
   w.writerows(rows)
   if (s+1)%128==0:f.flush();print(s+1,flush=True)
