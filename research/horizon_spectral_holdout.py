"""Stage 30: first-order common-path spectral inverse problem, synthetic only.
Ciddor standard phase dispersion shapes (not full density calculation).
All gradients normalized by Kref, measured angle differences in microradians.
"""
import numpy as np, csv
from pathlib import Path
from scipy.stats import chi2
KREF=1/6371000.; DIST=11400.; SCALE=KREF*DIST*1e6
WAVELENGTHS=np.array([450,550,650,400,850,1064])
s=(1000/WAVELENGTHS)**2
D=5792105/(238.0185-s)+167917/(57.362-s)
W=1.022*(295.235+2.6422*s-.032380*s*s+.004028*s**3)
D/=D[1]; W/=W[1]
A=np.column_stack([np.ones(len(s)),D,W])
truth=np.array([1.,-.20,.03]); q=A@truth; angles=SCALE*q
# Fit RGB only, predict unseen wavelengths. Each angle is a reciprocal slope difference.
train=np.arange(3); hold=np.arange(3,6)
models={'curved_free':(A,np.zeros(6)), 'planar_dry_wet_free':(A[:,1:],np.zeros(6)), 'planar_wet_known':(A[:,1:2],W*truth[2])}
rows=[]
for name,(M,offset) in models.items():
    fit=np.linalg.lstsq(M[train],q[train]-offset[train],rcond=None)[0]
    pred=M@fit+offset; err=(pred-q)*SCALE
    print(name,'fit',fit,'RGB residual',err[train], 'holdout',err[hold], 'holdout RMS',np.sqrt(np.mean(err[hold]**2)))
    for i,w in enumerate(WAVELENGTHS):rows.append(dict(kind='holdout',model=name,wavelength_nm=w,split='fit' if i<3 else 'holdout',truth_urad=angles[i],prediction_urad=pred[i]*SCALE,residual_urad=err[i]))
# Exact green match with dry gradient only adjusted, wet known.
pred=(truth[0]+truth[1])*D+truth[2]*W
print('green-only planar residual', (pred-q)*SCALE)
for i,w in enumerate(WAVELENGTHS):rows.append(dict(kind='green_only',model='planar_wet_known',wavelength_nm=w,split='fit' if i==1 else 'holdout',truth_urad=angles[i],prediction_urad=pred[i]*SCALE,residual_urad=(pred[i]-q[i])*SCALE))
# Monte Carlo curvature estimates, independent unbiased noise plus a separate wet gradient anchor.
rng=np.random.default_rng(3012); n=50000
for count in (3,6):
    for sigma in (1.,.1,.01):
        for wet_sigma in (None,.01):
            M=A[:count]*SCALE/sigma
            obs=(angles[:count]+rng.normal(0,sigma,(n,count)))/sigma
            if wet_sigma is not None:
                M=np.vstack([M,[0,0,1/wet_sigma]])
                obs=np.column_stack([obs,(truth[2]+rng.normal(0,wet_sigma,n))/wet_sigma])
            P=np.linalg.pinv(M); estimates=obs@P.T; sd=np.linalg.norm(P[0]); empirical=np.std(estimates[:,0]-1)
            assert abs(empirical/sd-1)<.02
            print(count,sigma,wet_sigma,'K error %',100*sd,100*empirical)
            rows.append(dict(kind='noise',model='wet_anchor' if wet_sigma else 'free',channels=count,noise_urad=sigma,wet_anchor_sigma_Kref=wet_sigma,curvature_sigma_percent=100*sd,mc_sigma_percent=100*empirical))
# Predictive separation using RGB fit of planar free model, known noise and independent test noise.
M=A[:,1:]; P=np.linalg.pinv(M[train]); H=M[hold]@P; delta=(H@q[train]-q[hold])*SCALE; C=np.eye(3)+H@H.T
print('holdout standardized separation at 1 urad',np.sqrt(delta@np.linalg.solve(C,delta)))
assert np.allclose(A@np.linalg.lstsq(A,q,rcond=None)[0],q,atol=1e-12)
assert abs(pred[1]-q[1])<1e-12
keys=list(dict.fromkeys(k for row in rows for k in row))
with Path(__file__).with_name('horizon_spectral_holdout_results.csv').open('w',newline='') as f:
    writer=csv.DictWriter(f,fieldnames=keys);writer.writeheader();writer.writerows(rows)
print('PASS',len(rows),'records; 600000 reconstructions')
