"""Stage 33: bounded-error linear inverse experiment. No raw field data.
All unknown gradients/curvature normalized by Kref. Source data synthetic.
Field illustration uses a deliberately broad approximate plot envelope, not a confidence interval.
"""
import numpy as np
from scipy.optimize import linprog
from pathlib import Path
import csv
K=1/6371000.; d=11400.; c=299792458.
waves=np.array([400,450,550,650,850,1064])
truth=np.array([1.,-.20,.03])
def disp(w):
 s=(1000./np.asarray(w))**2
 a=5792105/(238.0185-s)+167917/(57.362-s)
 b=1.022*(295.235+2.6422*s-.032380*s*s+.004028*s**3)
 return np.array([a,b])
ref=disp(550)
M=np.array([np.r_[1.,disp(w)/ref] for w in waves]); y=M@truth
scale=K*d*1e6 # reciprocal angle difference in urad per normalized Q
rows=[]
def solve(A,Y,E,bounds):
 B=np.vstack([A,-A]); h=np.r_[Y+E,-Y+E]
 z=np.array([1.,0.,0.]); lo=linprog(z,A_ub=B,b_ub=h,bounds=bounds,method='highs',options={'presolve':False}); hi=linprog(-z,A_ub=B,b_ub=h,bounds=bounds,method='highs',options={'presolve':False})
 def val(r,sign):
  if r.status==3:return sign*np.inf
  if r.status==2:return np.nan
  assert r.success,r.message
  assert np.max(B@r.x-h)<1e-7
  return r.x[0]
 flat=linprog(np.zeros(3),A_ub=B,b_ub=h,bounds=[(0,0),*bounds[1:]],method='highs',options={'presolve':False})
 assert flat.status in (0,2)
 return val(lo,-1),val(hi,1),flat.success
for name,idx in [('green',[2]),('RGB',[1,2,3]),('six',list(range(6))),('violet_IR',[0,5])]:
 for wet in [None,.01,.1,1.,3.]:
  for noise in [0.1,1.,3.,10.]:
   bounds=[(None,None),(None,None),(None,None) if wet is None else (truth[2]-wet,truth[2]+wet)]
   lo,hi,flat=solve(M[idx],y[idx],np.full(len(idx),noise/scale),bounds)
   rows.append(dict(kind='synthetic',design=name,angular_bound_urad=noise,vapor_halfwidth_Kref=wet,Kmin=lo,Kmax=hi,flat_feasible=flat))
# exact certificate for any two colors + bounded wet contribution
A=M[[0,5]]; weights=np.linalg.solve(A[:,:2].T,[1,0]); wetcoef=weights@A[:,2]
center=weights@y[[0,5]]-wetcoef*truth[2]
for noise in [.1,1.,3.,10.]:
 half=np.sum(abs(weights))*noise/scale+abs(wetcoef)*.01
 lo,hi,_=solve(A,y[[0,5]],np.full(2,noise/scale),[(None,None),(None,None),(.02,.04)])
 assert np.allclose([lo,hi],[center-half,center+half],atol=1e-8)
 print('two color certificate',noise,lo,hi)
print('weights',weights,'wetcoef',wetcoef,'scale',scale)
# Minimum allowed vapor deviation permitting K=0 for a given measurement bound.
for noise in [.1,1.,3.,10.]:
 # variables Gd,Gw,t; t>=abs(Gw-truth[2]); K fixed 0
 B=np.vstack([np.column_stack([M[:,1:],np.zeros(6)]),np.column_stack([-M[:,1:],np.zeros(6)]),[0,1,-1],[0,-1,-1]])
 h=np.r_[y+noise/scale,-y+noise/scale,truth[2],-truth[2]]
 r=linprog([0,0,1],A_ub=B,b_ub=h,bounds=[(None,None),(None,None),(0,None)],method='highs',options={'presolve':False})
 print('minimum wet deviation',noise,r.x if r.success else r.message)
 rows.append(dict(kind='flat_threshold',design='six',angular_bound_urad=noise,vapor_halfwidth_Kref=r.x[2] if r.success else np.inf,flat_feasible=r.success))
# FATMOSE Fig 11(a), near ASTD zero: illustrative broad envelope -1.50 to -1.20 mrad.
# Not digitized points or reported uncertainty. Source heights and baseline published.
D=15700.; dh=8.7-14.5; alow=-1.50e-3; ahigh=-1.20e-3
qlo=2*(dh-D*ahigh)/D**2/K; qhi=2*(dh-D*alow)/D**2/K
print('field Q envelope',qlo,qhi,'in m^-1',qlo*K,qhi*K)
for gmax in [-.1,0,.2,.5,.8,1.0]:
 gmin=-.5
 lo,hi=qlo-gmax,qhi-gmin
 print('field',gmax,lo,hi,lo<=0<=hi)
 rows.append(dict(kind='field_illustration',design='AOA envelope',gradient_min_Kref=gmin,gradient_max_Kref=gmax,Kmin=lo,Kmax=hi,flat_feasible=lo<=0<=hi))
# Analytic interval control and repeated-measurement null direction.
lo,hi,flat=solve(M[[2]],y[[2]],np.array([1/scale]),[(None,None)]*3)
print("green control",lo,hi,flat)
assert np.isneginf(lo) and np.isposinf(hi) and flat
# Adversarial misspecified bounds: actual K=0 with same observed Q, shifted dry G.
# A green-only measurement cannot detect this if the atmospheric bounds are wrong.
assert abs(M[2]@np.array([0.,.8,.03])-y[2])<1e-14
keys=list(dict.fromkeys(k for r in rows for k in r))
with Path(__file__).with_name('horizon_feasible_bounds_results.csv').open('w',newline='') as f:
 w=csv.DictWriter(f,fieldnames=keys);w.writeheader();w.writerows(rows)
for r in rows:
 if r['kind']=='synthetic' and r['angular_bound_urad']==1. and r['vapor_halfwidth_Kref'] in [None,.01,.1,1.]:print(r)
print('PASS',len(rows),'records')
