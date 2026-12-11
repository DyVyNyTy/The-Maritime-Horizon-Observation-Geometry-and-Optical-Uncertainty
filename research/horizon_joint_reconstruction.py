"""Synthetic local constant-gradient optics sensitivity experiment. No field data.
All physical parameters in the fit are independent of Earth radius; reference K is
used to express uncertainty as a percentage and generate synthetic inputs.
Assumes known target heights, calibrated angles and differential water vapor
absorption retrievals, horizontally uniform linear density gradients, equal ray
curvature for the two paths at the absorption band, independent Gaussian noise.
Requires numpy. Run with Python 3; outputs horizon_joint_results.csv beside script.
"""
import numpy as np
from pathlib import Path
import csv
R=6371000.; Kref=1/R; D=11400.; W=np.array([450.,550.,650.,850.,1550.]); s=(1000/W)**2
na=1e-8*(5792105/(238.0185-s)+167917/(57.362-s))
nv=1e-8*1.022*(295.235+2.6422*s-.032380*s*s+.004028*s**3)
A,B=na/na[1],nv/nv[1]
cw=nv[1]/(1333/(461.52*293.15)) # ideal gas standard water vapor density
ca=na[1]/(101325/(287.05*288.15)) # ideal gas standard dry air density
X=np.column_stack([np.ones(5),A,B])
# unknowns normalized by Kref for conditioning: curvature, dry, vapor gradient
# 10m and 30m beacons: average ray heights differ by 10m for constant q
mean_dz=10.; angular_sigma=1e-6; sig_q=2*angular_sigma/D/Kref
# measurements are the difference of independently recovered path means.
# hypothetical density precision specified per path in g/m^3
rng=np.random.default_rng(20261210)
rows=[]
for sigma_rho in [np.inf,0.5,0.2,0.1,0.05,0.02,0.01,0.0]:
    sig_w=np.sqrt(2)*sigma_rho*1e-3/mean_dz*cw/Kref
    if sigma_rho==0:
        M=X[:,:2]/sig_q; P=np.linalg.pinv(M); cov=P@P.T
        exact_sigma=np.sqrt(cov[0,0]); mc=(rng.normal(size=(100000,5))@P.T)[:,0]
        bias0=bias1=0.
    else:
        M=X/sig_q
        if np.isfinite(sig_w): M=np.vstack([M,[0,0,1/sig_w]])
        P=np.linalg.pinv(M); cov=P@P.T
        exact_sigma=np.sqrt(cov[0,0]); mc=(rng.normal(size=(100000,len(M)))@P.T)[:,0]
        bias0,bias1=[(P@(M@np.array([k,-.13,.03])))[0]-k for k in [0,1]]
    rows.append([sigma_rho,sig_w,100*exact_sigma,100*np.std(mc,ddof=1),bias0,bias1])
# Continuum attenuation with independently unconstrained aerosol optical depths.
# Two density-sensitive absorption paths are deliberately distinct from continuum data.
# Simple example: constant beta 0.2/km and 0.1/km, at 550nm, Angstrom exponent 0.7.
# If rayleigh contribution and changes to height dependence aren't known, optical depth
# does not separately measure the refractive gradients in this toy model.
Xaug=np.block([[X,np.zeros((5,2))],[np.zeros((10,3)),np.repeat(np.eye(2),5,axis=0)*np.tile((W/550)**(-.7),2)[:,None]]])
print('dry, wet mass refractivities',ca,cw)
print('sigma per path g/m3, sigma normalized water gradient, curvature percent analytic, MC percent, exact biases')
for row in rows: print(row)
print('continuum-only independent attenuation parameters: curvature uncertainty',100*np.linalg.norm(np.linalg.pinv(Xaug)[0,:5])*sig_q)
print('required per path density precision for 10% total uncertainty:')
from scipy.optimize import brentq
def unc(s):
    sw=np.sqrt(2)*s*1e-3/mean_dz*cw/Kref
    M=np.vstack([X/sig_q,[0,0,1/sw]])
    return np.linalg.norm(np.linalg.pinv(M)[0])*100
print(brentq(lambda s:unc(s)-10,1e-6,1))
print('known vapor but 1 urad common offset curvature %',100*sig_q)
print('unmodeled differential water-density bias of .1 g/m3 approximate curvature percent',100*abs(np.linalg.pinv(X[:,:2])[0]@B)*cw*.1e-3/mean_dz/Kref)
print('dry gradient needed to replace reference curvature kg/m4',Kref/ca,'vapor gradient equivalent kg/m4',Kref/cw)
with Path(__file__).with_name('horizon_joint_results.csv').open('w',newline='') as f:
    w=csv.writer(f);w.writerow(['per_path_density_sigma_g_m3','water_gradient_sigma_reference_units','curvature_sigma_percent_analytic','curvature_sigma_percent_MC','noiseless_planar_error_reference_units','noiseless_spherical_error_reference_units']);w.writerows(rows)
