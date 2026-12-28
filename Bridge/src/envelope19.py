from kernel19 import *
from scipy.fft import rfft2,irfft2
import csv
def run():
 R=matrix(200,1,5.5,960)[:,:25,:]
 rho=A*zmax*1.0025/.9975
 with open('data/raw_envelope19.csv','w',newline='') as f:
  out=csv.writer(f);out.writerow(['seed','rho','blocked_right','blocked_either','positions','field_max'])
  for seed in range(20001,22049):
   P=np.random.default_rng(seed).poisson(rho,(200,48,22))
   b=dct(P,type=2,axis=2,norm='ortho')
   h=idct(irfft2(rfft2(b,axes=(0,1))*R,axes=(0,1)),type=2,axis=2,norm='ortho')
   s=h[:,:,[5,11,16]].reshape(200,2,24,3)
   right=s[:,:,13:,:].max(axis=2)<limit
   left=s[:,:,:12,:].max(axis=2)<limit
   out.writerow([seed,rho,right.sum(),(left|right).sum(),right.size,h.max()])
   if seed%256==0:print(seed,flush=True)
if __name__=='__main__':run()
