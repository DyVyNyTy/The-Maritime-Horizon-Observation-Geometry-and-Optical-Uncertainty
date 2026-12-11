"""Stage 31: synthetic two-aperture coherence, not field data.
Gaussian apparent angular components, incoherent intensity mixture, common Kolmogorov transfer.
"""
import numpy as np
from scipy.optimize import least_squares
from scipy.integrate import trapezoid
import csv
from pathlib import Path
L=550e-9
B=np.array([.1,.25,.5,1,2,4,8,12,16,20])*1e-3
TRAIN=np.array([0,2,4,6,8]); TEST=np.array([1,3,5,7,9])
def H(b,s): return np.exp(-2*(np.pi*b*s/L)**2)
def C(b,r): return np.exp(-3.44*(b/r)**(5/3))
def V(b,p,r,s): return C(b,r)*(p+(1-p)*H(b,s))
# Fourier transform numerical control, normalized Gaussian angular density
th=np.linspace(-.008,.008,200001); sig=.001
pdf=np.exp(-.5*(th/sig)**2)/(sig*np.sqrt(2*np.pi))
for b in B[:6]:
    assert abs(trapezoid(pdf*np.cos(2*np.pi*b*th/L),th)-H(b,sig))<1e-12
assert np.allclose(V(B,1,.02,.001),C(B,.02))
assert np.allclose(V(B,.3,.02,0),V(B,0,.02,0))
rng=np.random.default_rng(3101); rows=[]
# Fit blind parameters from alternate baselines; compare a halo-only competitor.
# Both fits use the same broad parameter range (r0 5-100 mm, sigma 1-3000 urad).
for sigma in [1e-3,1e-4,1e-5,1e-6]:
 for p in [0,.1,.3,.8]:
  truth=V(B,p,.02,sigma)
  def f(x,b,flat=False):
   if flat: return V(b,0,np.exp(x[0]),np.exp(x[1]))
   return V(b,x[0],np.exp(x[1]),np.exp(x[2]))
  fits=[]
  for flat in [False,True]:
   lo=[np.log(.005),np.log(1e-6)]; hi=[np.log(.1),np.log(.003)]
   if not flat: lo=[0]+lo; hi=[1]+hi
   sol=min((least_squares(lambda x:f(x,B[TRAIN],flat)-truth[TRAIN],([.3] if not flat else [])+[np.log(.02),np.log(s)],bounds=(lo,hi),gtol=1e-13,ftol=1e-13,xtol=1e-13) for s in [1.1e-6,1e-5,1e-4,1e-3]),key=lambda x:np.linalg.norm(x.fun))
   fits.append((sol,np.sqrt(np.mean((f(sol.x,B[TEST],flat)-truth[TEST])**2))))
  # Calibrated r0=20mm, known halo width, linear least squares, 10000 trials.
  a=C(B,.02)*(1-H(B,sigma)); base=V(B,0,.02,sigma)
  n=rng.normal(0,.005,(10000,len(B)))
  phat=p+n@a/(a@a)
  # conservative lower bound at b=2mm, with visibility lower bound (3 sigma), r0 interval 18-22mm, halo width >=100 urad
  b=.002; v=V(b,p,.02,sigma); hmax=H(b,1e-4); bound=max(0,(max(0,v-.015)/C(b,.022)-hmax)/(1-hmax))
  rows.append(dict(sigma_urad=sigma*1e6,point_fraction=p,visibility_2mm=v,fit_fraction=fits[0][0].x[0],full_holdout_rms=fits[0][1],halo_only_holdout_rms=fits[1][1],known_calibration_sd=np.std(phat),analytic_sd=.005/np.linalg.norm(a),lower_bound_if_halo_ge_100urad=bound))
with Path(__file__).with_name('horizon_coherence_results.csv').open('w',newline='') as o:
 w=csv.DictWriter(o,fieldnames=rows[0]);w.writeheader();w.writerows(rows)
for row in rows: print(' '.join(f'{k}={v:.6g}' for k,v in row.items()))
print('baselines (mm)',B*1000);print('p=.3 broad halo visibility',V(B,.3,.02,.001));print('turbulence alone',C(B,.02))
print('PASS: 6 Fourier controls, point limit, zero-width degeneracy; 160000 independent noise trials')
