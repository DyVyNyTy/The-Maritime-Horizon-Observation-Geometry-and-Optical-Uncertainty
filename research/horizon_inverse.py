"""Synthetic inverse experiment; not a reconstruction of measured maritime data.
Uses the approximate moist-air refractivity from the previous investigation.
Run: python horizon_inverse.py (numpy, scipy required).
"""
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import least_squares
from pathlib import Path
import csv
from horizon_raytrace import R, gradient

# One metre camera, calibrated angles, multiple target elevations/distance.
d=np.array([11400]*4+[9000]*4+[20000]*4,dtype=float)
z=np.array([5,10,20,30,5,10,20,30,20,25,30,40],dtype=float)
train=np.arange(4); test=np.arange(4,12)

def forward(angles,dist,K,delta,H,offset=0.,max_step=100.):
    # Integrate in normalized path coordinate t=x/d. Clip profile below water
    # for numerical optimization only; such rays are separately flagged.
    n=len(dist)
    def rhs(t,y):
        h,v=y[:n],y[n:]
        return np.r_[dist*v,dist*(K+offset+gradient(np.maximum(h,0),delta,H))]
    sol=solve_ivp(rhs,(0,1),np.r_[np.ones(n),angles],rtol=2e-9,atol=1e-10,max_step=max_step/max(dist))
    return sol.y[:n,-1],sol.y[:n].min(axis=1)

def angles_for(dist,target,K,delta,H,offset=0,max_step=100):
    a=(target-1)/dist-0.5*(K+offset+gradient(10.,delta,H))*dist
    for _ in range(15):
        p,_=forward(a,dist,K,delta,H,offset,max_step)
        err=p-target
        if np.max(np.abs(err))<1e-8:break
        p2,_=forward(a+1e-8,dist,K,delta,H,offset,max_step)
        a-=err/((p2-p)/1e-8)
    p,c=forward(a,dist,K,delta,H,offset,max_step)
    if np.max(np.abs(p-target))>1e-5 or min(c)<=0:raise ValueError((p-target,c))
    return a

truth=angles_for(d,z,1/R,0,2)

def predict(K,delta,H,offset=0):
    return forward(truth,d,K,delta,H,offset)

def fit(Hmax,idx):
    def residual(p):
        y,_=forward(truth[idx],d[idx],0,p[0],p[1]);return y-z[idx]
    return least_squares(residual,[.5,min(5,Hmax*.9)],bounds=([0,.2],[100,Hmax]),xtol=1e-10,ftol=1e-10,gtol=1e-10).x

rows=[]
for name, K, delta,H,offset in [('sphere_truth',1/R,0,2,0),('planar_previous',0,.4092,2,0),('planar_free_gradient_offset',0,0,2,1/R)]+[(f'planar_fit_Hmax{cap}',0,*fit(cap,train),0) for cap in [2,10,50,100]]:
    p,c=predict(K,delta,H,offset); err=p-z
    print(name,'delta,H',delta,H,'train RMSE',np.sqrt(np.mean(err[train]**2)),'test RMSE',np.sqrt(np.mean(err[test]**2)),'min clearance',min(c),flush=True)
    for i in range(len(d)):
        rows.append([name,delta,H,offset,d[i],z[i],truth[i]*1e3,p[i],err[i],c[i], 'fit' if i in train else 'held_out'])
# Independent finer integration check
fine=angles_for(d,z,1/R,0,2,max_step=50)
print('max coarse/fine angular diff (microrad)',np.max(np.abs(fine-truth))*1e6)
path=Path(__file__).with_name('horizon_inverse_results.csv')
with path.open('w',newline='') as f:
    w=csv.writer(f);w.writerow(['model','delta_K','scale_height_m','additional_gradient_per_m','distance_m','synthetic_feature_height_m','synthetic_observed_angle_mrad','predicted_ray_endpoint_m','endpoint_residual_m','minimum_sampled_ray_clearance_m','partition']);w.writerows(rows)
