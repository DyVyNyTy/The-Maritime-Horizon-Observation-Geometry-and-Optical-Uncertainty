"""Simplified water/sky radiance comparison. No refraction, waves, or multiple scattering.
All distances SI internally; normalized contrast assumes constant airlight equal to sky.
"""
import numpy as np
import csv
from scipy.special import roots_legendre
from scipy.optimize import brentq
from pathlib import Path
R=6371000.
ARC=180/np.pi*60
nodes,weights=roots_legendre(64)

def dip(h,R):
    return 2*np.arcsin(np.sqrt(h/(2*(R+h))))

def path(alpha,h,radius=None):
    a=np.asarray(alpha,dtype=float)
    if radius is None:
        return np.divide(h,np.sin(a),out=np.full_like(a,np.inf),where=a>0)
    # Stable quadratic root for first ray/sphere intersection
    b=(radius+h)*np.sin(a); c=h*(2*radius+h)
    q=b*b-c
    valid=(a>0)&(q>=0)
    return np.divide(c,b+np.sqrt(np.maximum(q,0)),out=np.full_like(a,np.inf),where=valid)

def contrast(alpha,h,radius=None,beta0=.2,betas=0,H=2):
    a=np.asarray(alpha,dtype=float); d=path(a,h,radius); ok=np.isfinite(d)
    out=np.zeros_like(d)
    if not np.any(ok): return out
    p=d[ok]
    if betas:
        t=p[:,None]*(nodes+1)/2
        z=h-t*np.sin(a[ok,None])
        if radius is not None:
            # z = sqrt((R+h)^2 + t^2 - 2*(R+h)*t*sin(a)) - R
            z=(h*(2*radius+h)+t*t-2*(radius+h)*t*np.sin(a[ok,None]))/(np.sqrt((radius+h)**2+t*t-2*(radius+h)*t*np.sin(a[ok,None]))+radius)
        tau=p/1000*(beta0+betas*(np.exp(-np.maximum(z,0)/H)@weights)/2)
    else: tau=p/1000*beta0
    out[ok]=np.exp(-tau)
    return out

def c(a,h,r,b0,bs): return contrast(np.array([a]),h,r,b0,bs)[0]

def flat_threshold(h,b0,bs,f,H=2):
    avg=b0+bs*H/h*(-np.expm1(-h/H))
    return np.arcsin(h*avg/1000/-np.log(f))*ARC

def main():
    dst=Path(__file__).parent
    rows=[]
    for h in [1,5,10,40]:
      for name,b0,bs in [('uniform 15 km',.2,0),('uniform 5 km',.6,0),('layered',.05,.6)]:
        a=dip(h,R)
        # avoid rounding of discriminant at tangent
        edge=c(a+1e-12,h,R,b0,bs)
        flat5=flat_threshold(h,b0,bs,.05)
        flat10=flat_threshold(h,b0,bs,.1)
        flat90=flat_threshold(h,b0,bs,.9)
        rows.append([h,name,b0,bs,a*ARC,edge,flat5,flat90-flat10,c(a,h,None,b0,bs)])
    with open(dst/'horizon_radiance_results.csv','w',newline='') as f:
      w=csv.writer(f);w.writerow(['height_m','atmosphere','beta_background_per_km','beta_surface_add_per_km','sphere_dip_arcmin','sphere_edge_relative_contrast','flat_5percent_angle_arcmin','flat_10_to_90_width_arcmin','flat_contrast_at_sphere_dip']);w.writerows(rows)
    for row in rows: print(row)
    for a in [.1,.2293,.5,1,1.5,1.926,1.94,2,3,4,6,8]:
        print('curve',a,c(a/ARC,1,None,.2,0),c(a/ARC,1,R,.2,0))
    assert abs(dip(1,R)*ARC-1.926)<.002
    assert abs(c(flat_threshold(1,.2,0,.05)/ARC,1,None,.2,0)-.05)<1e-12
    assert abs(c(flat_threshold(1,.05,.6,.05)/ARC,1,None,.05,.6)-.05)<1e-12
    assert c((dip(1,R)-1e-9),1,R,.2,0)==0
    assert abs(c(dip(1,R)+1e-12,1,R,.2,0)-np.exp(-.2*np.sqrt(2*R+1)/1000))<.0001
    print('5 checks passed')
if __name__=='__main__':main()
