import unittest,sys
from pathlib import Path
import numpy as np,pandas as pd
from scipy.special import iv
from scipy.ndimage import convolve1d
from scipy.stats import binom
from scipy.optimize import brentq
sys.path.insert(0,'src')
from kernel19 import matrix,apply,factor,limit,C,A,prob
def load(q):return pd.read_csv('results/'+q+'.csv')
class NewTests(unittest.TestCase):
 def test_lp(self):
  a=load('lp_check')
  self.assertEqual(len(a),7200);self.assertTrue(a.free_ok.all() and a.cap_ok.all())
  self.assertLess(max(a.error_I.max(),a.error_count.max()),1e-10)
 def test_constraints(self):
  tbl=pd.read_csv('data/count_limits.csv').query("B=='B25s'")
  obs=pd.read_csv('data/raw_direct19.csv')
  for name,b,f in [('Rmax',1,.3037752167089),('R90',1.178982998593,.9)]:
   row=obs.loc[obs.recipe==name].iloc[0];c=row.c;n=c*row.xT
   self.assertAlmostEqual(n*1.0025,b*C*.25,10);self.assertAlmostEqual(.9975*c/C,f,10)
   self.assertLess(434.57*c+363.66*n,200)
   for m in tbl.itertuples():
    self.assertGreaterEqual(.9975*(m.p+(m.g*n-m.a*c)/.27)+1e-11,m.p+m.w/.27)
 def test_moments(self):
  k=load('kernel_check');self.assertEqual(len(k),72)
  self.assertTrue((abs(k.V_real-k.V)<1e-12).all())
  self.assertLess(k.V.max(),.000968);self.assertGreater(k.b12.min(),.09)
 def test_critical(self):
  x=load('threshold19').iloc[0]
  self.assertAlmostEqual(prob(x.rho_req,.000968),.0025,11)
  self.assertGreater(x.bound_all,.11);self.assertLess(x.bound_all,.111)
  self.assertAlmostEqual(x.rho_req/(A*C),x.count_floor,11)
  self.assertAlmostEqual(x.beta_min,1.0093272533,9)
  self.assertGreater(prob(x.rho_req-.00001,.000968),.0025)
  self.assertLess(prob(x.rho_req+.00001,.000968),.0025)
 def test_finite_space_fft(self):
  # Actual dimensions at depth. Use an independent real-space diffusion loop.
  z=np.random.default_rng(42).poisson(.10,(80,48,22)).astype(float)
  a=5.5**2/(2*480);w=iv(abs(np.arange(-3,4)),2*a);w/=w.sum()
  avg=np.zeros_like(z);q=z.copy()
  for _ in range(480):
   for axis,mode in enumerate(['wrap','wrap','reflect']):q=convolve1d(q,w,axis=axis,mode=mode)
   avg+=q/480
  y=apply(z,matrix(80,1,5.5,480))
  self.assertLess(np.max(np.abs(y-avg)),2e-12)
 def test_replay_saturation(self):
  x=pd.read_csv('data/raw_envelope19.csv')
  mat=matrix(200,1,5.5,960)
  for i in [0,696,2047]:
   q=x.iloc[i];u=np.random.default_rng(int(q.seed)).poisson(q.rho,(200,48,22))
   a=apply(u,mat);b=a[:,:,[5,11,16]].reshape(200,2,24,3)
   self.assertEqual((b[:,:,13:,:].max(2)<limit).sum(),q.blocked_right)
   self.assertAlmostEqual(a.max(),q.field_max,9)
 def test_replay_14(self):
  x=pd.read_csv('data/raw_sweep19.csv')
  mat=matrix(200,1,5.5,960)
  for seed in (23015,24990):
   rng=np.random.default_rng(seed);v=0;P=np.zeros((200,48,22))
   for rho,rows in x[x.seed==seed].groupby('rho'):
    P+=rng.poisson(rho-v,P.shape);v=rho
    q=apply(P,mat)[:,:,[5,11,16]].reshape(200,2,24,3)[:,:,13:,:].max(2)
    for r in rows.itertuples():self.assertEqual((q<limit*.9/r.activity).sum(),r.blocked_right)
 def test_direct(self):
  x=load('direct19')
  self.assertEqual(x.n_lost.tolist(),[107,211,28800,28792])
  self.assertTrue(x[x.film=='Rmax'].CD.isna().all())
  self.assertTrue((x.missing_pct>.25).all())
 def test_kl(self):
  d=load('sweep19')
  for r in d.itertuples():
   if r.q>.0025:
    L=2048*(r.q*np.log(r.q/.0025)+(1-r.q)*np.log((1-r.q)/.9975))
    self.assertEqual(r.excluded,L>np.log(14/.05))
   else:self.assertFalse(r.excluded)
  self.assertEqual(d[d.excluded==1].groupby('g').rho.max().tolist(),[.110,.100])
 def test_incumbent(self):
  z=load('threshold19').iloc[0]
  w=load('sweep19').query('g==0.9 and rho==0.11').iloc[0]
  self.assertGreater(w.beta_025,1.03178);self.assertGreater(w.lower,.00392)
  self.assertAlmostEqual(z.epsilon_limit,.00192570984,9)
 def test_nonmonotone_cases(self):
  x=load('activity')
  self.assertEqual(x.query("map=='base_proxy' and g==0.9").iloc[0].b_all,0.)
  self.assertLess(x.query("map=='atom_sum' and g==1").iloc[0].b_all,.0025)
 def test_stored_samples(self):
  a=pd.read_csv('data/raw_direct19.csv');b=pd.read_csv('data/raw_envelope19.csv');c=pd.read_csv('data/raw_sweep19.csv')
  self.assertTrue(set(a.seed).isdisjoint(b.seed) and set(b.seed).isdisjoint(c.seed))
  self.assertEqual((len(a),len(b),len(c)),(96,2048,28672))
  self.assertTrue(np.all(np.diff(np.sort(b.seed))==1))
  self.assertTrue(np.all(c.groupby('seed').size()==14))
if __name__=='__main__':unittest.main()
