"""Stage 32: synthetic local, first-order common-path observability.
No field data. SI units except explicit urad/ps; gradients in units of Kref.
Timing is a height-differential group delay with known geometric baseline and
common phase-ray geometry, to first order in refractivity and curvature.
"""
import numpy as np, csv, itertools
from pathlib import Path
from scipy.stats import chi2
K=1/6371000.; c=299792458.; d=11400.; scale=K*d*1e6
waves=np.array([400,450,550,650,850,1064]); truth=np.array([1.,-.20,.03])
def dispersion(w):
 s=(1000./np.asarray(w))**2
 a=5792105/(238.0185-s)+167917/(57.362-s)
 b=1.022*(295.235+2.6422*s-.032380*s*s+.004028*s**3)
 da=5792105/(238.0185-s)**2+167917/(57.362-s)**2
 db=1.022*(2.6422-2*.032380*s+3*.004028*s*s)
 return np.array([a,b]),np.array([a+2*s*da,b+2*s*db])
ref=dispersion(550)[0]
def angle(w,dist=d):return K*dist*1e6*np.r_[1.,dispersion(w)[0]/ref]
def delay(w,h,dist=d):return K*dist*h/c*1e12*np.r_[1.,dispersion(w)[1]/ref]
# row, noise (native measurement units); each angle is a reciprocal angular difference,
# not a per-endpoint instrument precision. Group delay noise per differential observation.
obs={f'A{w}':(angle(w),1.) for w in waves}
obs.update({f'T{h}':(delay(550,h),.1) for h in (20,40)})
obs['W']=(np.array([0.,0.,1.]),.01)
obs['D']=(np.array([0.,1.,0.]),.01)
# No mechanical surveying included in candidate fits.
def mat(names):return np.array([obs[n][0]/obs[n][1] for n in names])
def info(M):
 u,s,v=np.linalg.svd(M,full_matrices=True); rank=np.linalg.matrix_rank(M)
 null=v[rank:,:]; identifiable=np.linalg.norm(null[:,0])<1e-9
 P=np.linalg.pinv(M); sd=np.linalg.norm(P[0]) if identifiable else np.inf
 return rank,sd,P,s
sets={'green':['A550'],'green_repeated_100':['A550']*100,'RGB':['A450','A550','A650'],'six_angles':[f'A{w}' for w in waves], 'green_delay':['A550','T20'],'RGB_delay':['A450','A550','A650','T20'],'six_delay':[f'A{w}' for w in waves]+['T20'],'green_wet':['A550','W'],'green_delay_wet':['A550','T20','W'],'blue_IR_wet':['A400','A1064','W'],'six_wet':[f'A{w}' for w in waves]+['W'],'green_both_anchors':['A550','W','D'],'six_delay_wet':[f'A{w}' for w in waves]+['T20','W']}
rng=np.random.default_rng(3201); rows=[]
for name,ns in sets.items():
 M=mat(ns); rank,sd,P,s=info(M); mc=np.nan
 if np.isfinite(sd):
  e=rng.normal(size=(40000,len(ns)))@P[0];mc=np.std(e);assert abs(mc/sd-1)<.025
 rows.append(dict(kind='design',name=name,measurements=len(ns),rank=rank,curvature_sd_pct=100*sd,mc_sd_pct=100*mc))
 print(name,rank,100*sd,100*mc)
# all subsets of available angle channels, timing at 20m, and wet anchor; exclude dry anchor for meaningful spectral test.
candidates=[f'A{w}' for w in waves]+['T20','W']
for k in range(1,len(candidates)+1):
 best=None
 for ns in itertools.combinations(candidates,k):
  rank,sd,_,_=info(mat(ns))
  if best is None or sd<best[0]:best=(sd,ns,rank)
 rows.append(dict(kind='best_subset',name='+'.join(best[1]),measurements=k,rank=best[2],curvature_sd_pct=100*best[0]));print('best',k,best)
# Unknown common angular offset in urad and common differential timing offset in ps.
# With all same distance, angular offset has exactly the same wavelength shape as curvature.
def nuisance(ns):
 return np.array([np.r_[obs[n][0],float(n.startswith('A')),float(n.startswith('T'))]/obs[n][1] for n in ns])
for name,ns in [('six_delay_wet_offsets',sets['six_delay_wet']),('six_two_delays_wet_offsets',sets['six_delay_wet']+['T40'])]:
 M=nuisance(ns);rank,sd,P,s=info(M);print(name,rank,100*sd);rows.append(dict(kind='nuisance',name=name,measurements=len(ns),rank=rank,curvature_sd_pct=100*sd))
# Second independent reciprocal baseline with shared angle offset; two delays with shared delay offset.
ns=sets['six_delay_wet']+['T40']; M=nuisance(ns); M=np.vstack([M,np.r_[angle(550,6000.),1.,0.]])
rank,sd,P,s=info(M);print('second baseline',rank,100*sd);rows.append(dict(kind='nuisance',name='second_baseline_and_two_delays',measurements=len(M),rank=rank,curvature_sd_pct=100*sd))
# Held-out test: fit angles at 400/1064 and W, hold out remaining wavelengths and timing.
train=sets['blue_IR_wet']; hold=['A450','A550','A650','A850','T20']; X=mat(train); Y=mat(hold); P=np.linalg.pinv(X)
# Predictive residual covariance includes fit uncertainty and independent holdout noise.
for name,bias in [('correct',0.),('wet_anchor_bias_0.1Kref',.1)]:
 biasvec=np.array([0.,0.,bias/obs['W'][1]])
 n=40000; tr=X@truth+biasvec+rng.normal(size=(n,len(train))); est=tr@P.T
 residual=est@Y.T-(Y@truth+rng.normal(size=(n,len(hold))))
 cov=np.eye(len(hold))+Y@P@P.T@Y.T
 stat=np.einsum('ij,jk,ik->i',residual,np.linalg.inv(cov),residual)
 rate=np.mean(stat>chi2.ppf(.95,len(hold))); kbias=np.mean(est[:,0]-1)
 print(name,'bias %',100*kbias,'heldout rejection %',100*rate)
 rows.append(dict(kind='holdout',name=name,curvature_bias_pct=100*kbias,holdout_rejection_pct=100*rate))
 if name=='correct': assert abs(rate-.05)<.006
# A coherent/angular image subsystem, independent of K in this parameterization.
# p: narrow fraction; log r0; log sigma; total normalized intensity T.
# Visibility is Fourier of angular distribution under model assumptions, not an independent
# data source if derived from same intensity samples. Here use actual hypothetical visibility rows only.
b=np.array([.1,.25,.5,1,2,4,8,12,16,20])*1e-3; l=550e-9
for sigma in [1e-3,1e-6,0.]:
 p=.3;r=.02; C=np.exp(-3.44*(b/r)**(5/3));H=np.exp(-2*(np.pi*b*sigma/l)**2)
 V=C*(p+(1-p)*H)
 J=np.column_stack([C*(1-H),V*3.44*(5/3)*(b/r)**(5/3),C*(1-p)*H*(-4*(np.pi*b*sigma/l)**2)])/.005
 J=np.vstack([np.column_stack([J,np.zeros(len(b))]),[0,0,0,100.]])
 geom=mat(sets['six_wet']);joint=np.block([[geom,np.zeros((len(geom),4))],[np.zeros((len(J),3)),J]])
 rank,sd,P,s=info(joint);assert abs(sd-info(geom)[1])<1e-10
 print('joint image sigma',sigma,'rank',rank,'K sigma %',100*sd,'image singular values',np.linalg.svd(J,compute_uv=False))
 rows.append(dict(kind='joint',name=f'halo_{sigma*1e6:g}_urad',rank=rank,curvature_sd_pct=100*sd))
assert info(mat(['A550']*100))[0]==1
assert info(mat(['A550','T20']))[0]==2
assert info(mat(['A550','W','D']))[0]==3
keys=list(dict.fromkeys(k for row in rows for k in row))
with Path(__file__).with_name('horizon_joint_observability_results.csv').open('w',newline='') as f:
 w=csv.DictWriter(f,fieldnames=keys);w.writeheader();w.writerows(rows)
print('PASS',len(rows),'records')
