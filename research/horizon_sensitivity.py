"""Quasi-static synthetic thermal sensitivity; requires prior horizon_coupled.py and horizon_raytrace.py."""
import numpy as np, csv
from pathlib import Path
from scipy.integrate import quad
from scipy.optimize import minimize_scalar
from numba import njit
from horizon_coupled import lookup, ARC
from horizon_raytrace import gradient,R
@njit
def trace(a,K,g,h,dx,d=11400.):
    z=h;v=a;tau=0.;low=h;x=0.
    while x<d:
        s=min(dx,d-x); b=K+lookup(z,g);mid=z+.5*s*v+.125*s*s*b;b=K+lookup(mid,g);end=z+s*v+.5*s*s*b
        t=min(s,max(0.,-v/b)) if b>0 else 0.
        low=min(low,z,end,z+v*t+.5*b*t*t)
        if low<=0:return np.nan,np.nan,low
        tau+=s*.001*(.15+.45*np.exp(-max(0.,mid)/2));z=end;v+=s*b;x+=s
    return z,np.exp(-tau),low
@njit
def scan(aa,K,g,h,dx):
    return np.array([trace(a,K,g,h,dx)[0] for a in aa])
def run(K,dt,h,dx,da):
    zs=np.arange(0,301,.01);g=np.array([zs,np.zeros_like(zs) if dt is None else gradient(zs,dt)])
    f=lambda a:trace(a,K,g,h,dx)
    aa=np.arange(-.003,.004+da/2,da);yy=scan(aa,K,g,h,dx);i=np.nanargmin(yy);a=aa[i]
    if np.isfinite(yy[i-1]) and np.isfinite(yy[i+1]):
        a=minimize_scalar(lambda a:f(a)[0],bounds=(aa[i-1],aa[i+1]),method='bounded',options={'xatol':1e-13}).x
    elif not np.isfinite(yy[i-1]):
        lo,hi=aa[i-1],aa[i]
        for j in range(35):
            m=(lo+hi)/2
            if np.isfinite(f(m)[0]):hi=m
            else:lo=m
        a=hi
    v,_,clear=f(a)
    acc=lambda z:K+(0 if dt is None else float(gradient(z,dt)))
    dip=np.sqrt(2*quad(acc,0,h,epsabs=1e-14)[0])*ARC if min(acc(z) for z in np.linspace(0,h,101))>0 else np.nan
    row=[K,dt,h,dx,da,v,dip,clear]
    for target in [5.,10.,30.]:
        ids=np.flatnonzero(np.isfinite(yy[:-1])&np.isfinite(yy[1:])&((yy[:-1]-target)*(yy[1:]-target)<=0))
        if len(ids):
            j=ids[-1];b=aa[j]+(target-yy[j])/(yy[j+1]-yy[j])*(aa[j+1]-aa[j]);row.extend([b*ARC,f(b)[1],len(ids)])
        else:row.extend([np.nan,np.nan,0])
    return row
if __name__=='__main__':
    rows=[]
    for K,base in [(0,.4092),(1/R,0.)]:
        for h in [1.,5.,10.]:
            for p in [-.1,0,.1]:
                for dx,da in ([(20,2e-6),(5,1e-6)] if h==1 else [(20,2e-6)]):
                    r=run(K,base+p,h,dx,da);rows.append([p,*r]);print(p,*r,flush=True)
    for K in (0,1/R):
        r=run(K,None,1,5,1e-6);e=.5*K*max(0,11400-np.sqrt(2/K))**2 if K else 0
        assert abs(r[5]-e)<.002,(r,e);print('benchmark',r[5],e)
    with (Path(__file__).parent/'horizon_sensitivity_results.csv').open('w',newline='') as f:
        w=csv.writer(f);w.writerow('perturbation_K surface_curvature_per_m surface_anomaly_K camera_height_m step_m angle_step_rad lowest_reachable_m local_grazing_dip_arcmin cutoff_ray_clearance_m angle_5m_arcmin transmission_5m sampled_paths_5m angle_10m_arcmin transmission_10m sampled_paths_10m angle_30m_arcmin transmission_30m sampled_paths_30m'.split());w.writerows(rows)
