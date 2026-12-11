"""Synthetic horizontal temperature patches and paraxial ray propagation.
Run with numpy, scipy, numba. Uses approximate moist-air refractivity from prior stage,
not a measured atmosphere or fluid-dynamic simulation. Upward angle positive.
"""
from pathlib import Path
import csv
import numpy as np
from scipy.optimize import minimize_scalar, brentq
from numba import njit
R=6371000.; D=11400.; ARC=10800/np.pi
@njit
def grad(z,delta):
    ex=np.exp(-z/2); T=288.15-.0065*z+delta*ex; Tp=-.0065-delta*ex/2
    P=101325*np.exp(-z/8430); Tc=T-273.15
    e=.8*610.94*np.exp(17.625*Tc/(Tc+243.04)); ep=e*17.625*243.04/(Tc+243.04)**2*Tp
    N=.00027*288.15/101325
    return N*((-P/8430-.15*ep)/T-(P-.15*e)*Tp/T**2)/(1+N*(P-.15*e)/T)
@njit
def trace(a,K,base,patch,dx,straight=False):
    z=1.;v=a;tau=0.;x=0.;low=z
    for dt in patch:
        s=min(dx,D-x)
        b=K+(0 if straight else grad(z,dt+base));mid=z+.5*s*v+.125*s*s*b
        b=K+(0 if straight else grad(mid,dt+base));end=z+s*v+.5*s*s*b
        t=min(s,max(0.,-v/b)) if b>0 else 0.
        low=min(low,z,end,z+v*t+.5*b*t*t)
        if low<=0:return np.nan,np.nan
        tau+=s*.001*(.15+.45*np.exp(-max(0.,mid)/2));z=end;v+=s*b;x+=s
    return z,np.exp(-tau)
@njit
def scan(angles,K,base,patch,dx,straight):
    return np.array([trace(a,K,base,patch,dx,straight)[0] for a in angles])
def run(K,base,center,amp,dx,da,straight=False):
    x=(np.arange(round(D/dx))+.5)*dx
    patch=amp*np.exp(-.5*((x-center)/600.)**2)
    aa=np.arange(-.003,.005+da/2,da)
    yy=scan(aa,K,base,patch,dx,straight)
    f=lambda a:trace(a,K,base,patch,dx,straight)
    # all sampled local minima and transitions, not just one branch
    good=np.isfinite(yy); candidates=[]
    for j in np.where(good)[0]:
        if j==0 or j==len(aa)-1:continue
        if not good[j-1] or not good[j+1]:
            for k in [j-1,j+1]:
                if good[k]:continue
                valid,invalid=aa[j],aa[k]
                for _ in range(32):
                    m=(valid+invalid)/2
                    if np.isfinite(f(m)[0]):valid=m
                    else:invalid=m
                candidates.append(f(valid)[0])
        elif yy[j]<=yy[j-1] and yy[j]<=yy[j+1]:
            opt=minimize_scalar(lambda a:f(a)[0],bounds=(aa[j-1],aa[j+1]),method='bounded',options={'xatol':1e-13});candidates.append(opt.fun)
    cut=min([np.nanmin(yy)]+candidates)
    row=[K,base,center,amp,dx,da,straight,cut]
    for target in [5.,10.,30.]:
        ids=np.flatnonzero(good[:-1]&good[1:]&((yy[:-1]-target)*(yy[1:]-target)<=0))
        if len(ids):
            j=ids[-1];ang=brentq(lambda a:f(a)[0]-target,aa[j],aa[j+1],xtol=1e-14);row.extend([ang*1e6,100*f(ang)[1]])
        else:row.extend([np.nan,np.nan])
    return row
if __name__=='__main__':
    rows=[]
    for K,base in [(0,.4092),(1/R,0.)]:
        for center,amp in [(5700,0),(1800,.2),(5700,.2),(9600,.2)]:
            for dx,da in [(20,4e-6),(10,2e-6)]:
                r=run(K,base,center,amp,dx,da); rows.append(r);print(r,flush=True)
    r=run(1/R,0,5700,0,10,2e-6,True);rows.append(r)
    expected=.5/R*(D-np.sqrt(2*R))**2;assert abs(r[7]-expected)<.001,(r[7],expected)
    with Path(__file__).with_name('horizon_spatial_results.csv').open('w',newline='') as f:
        w=csv.writer(f);w.writerow('surface_curvature_per_m base_temperature_anomaly_K patch_center_m patch_peak_K step_m angle_step_rad straight_light cutoff_m angle_5m_urad transmission_5m_pct angle_10m_urad transmission_10m_pct angle_30m_urad transmission_30m_pct'.split());w.writerows(rows)
    print('straight-light benchmark',r[7],expected)
