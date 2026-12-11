"""Independent idealized optical benchmarks; no fit to footage.
Requires numpy and scipy. Run: python horizon_wave_optics.py
"""
import numpy as np
from scipy.special import fresnel, spherical_jn, spherical_yn
from pathlib import Path
import csv
D=11400.; R=6371000.; H=1.; W=550e-9
rows=[]
def save(kind, **kw): rows.append(dict(kind=kind,**kw))
def mie(x,m=1.333):
    n=np.arange(1,int(np.ceil(x+4*x**(1/3)+10))+1)
    def psi(t): return t*spherical_jn(n,t), spherical_jn(n,t)+t*spherical_jn(n,t,True)
    p,dp=psi(x); pm,dpm=psi(m*x)
    xi=p+1j*x*spherical_yn(n,x)
    dxi=dp+1j*(spherical_yn(n,x)+x*spherical_yn(n,x,True))
    a=(m*pm*dp-p*dpm)/(m*pm*dxi-xi*dpm)
    b=(pm*dp-m*p*dpm)/(pm*dxi-m*xi*dpm)
    return (2/x**2*np.sum((2*n+1)*(a+b).real),2/x**2*np.sum((2*n+1)*(abs(a)**2+abs(b)**2)))
# Knife-edge surrogate at minimum clearance along a straight chord over a parabolic surface.
def edge(z,lam):
    q=1/R
    x=np.clip(D/2+(H-z)/(q*D),1e-6,D-1e-6)
    c=H+(z-H)*x/D-q*x*(D-x)/2
    f=np.sqrt(lam*x*(D-x)/D)
    v=-np.sqrt(2)*c/f
    s,t=fresnel(v)
    I=((.5-t)**2+(.5-s)**2)/2
    return x,c,f,v,I
for z in [0,1,3,4,4.7,4.8,4.812059,4.9,5,6]:
    x,c,f,v,I=edge(z,W)
    save('edge',height_m=z,wavelength_nm=550,clearance_m=c,fresnel_radius_m=f,intensity_fraction=I,loss_db=-10*np.log10(I))
    print('edge',z,round(c,5),round(f,5),round(I,9),round(-10*np.log10(I),2))
# Pure water sphere with constant real index; visible only, no absorption.
for r_um in [.01,.1,.5,1,5,10,25]:
    for lam_nm in [450,550,650]:
        r=r_um*1e-6; x=2*np.pi*r/(lam_nm*1e-9); qe,qs=mie(x)
        assert abs(qe-qs)<1e-9
        if r_um==.01:
            qr=8/3*x**4*((1.333**2-1)/(1.333**2+2))**2
            assert abs(qe/qr-1)<.02
        # beta=0.141 km^-1; mass concentration in mg/m3
        mass=4*1000*r*(.141/1000)/(3*qe)*1e6
        save('mie',radius_um=r_um,wavelength_nm=lam_nm,qext=qe,qsca=qs,required_lwc_mg_m3=mass)
        if lam_nm==550: print('mie',r_um,round(qe,5),round(mass,5))
# Incoherent diffraction MTF multiplied by long exposure Kolmogorov MTF.
def mtf(aperture,period,r0):
    f=D/period; u=W*f/aperture
    a=0 if u>=1 else 2/np.pi*(np.arccos(u)-u*np.sqrt(1-u*u))
    b=np.exp(-3.44*(W*f/r0)**(5/3)) if np.isfinite(r0) else 1.
    return a,b,a*b
for p in [.1,.25,.5,1,5]:
    for ap in [.02,.1,.2,.5]:
        for r0 in [.02,.05,np.inf]:
            a,b,c=mtf(ap,p,r0)
            save('mtf',period_m=p,aperture_m=ap,fried_m=r0,aperture_mtf=a,turbulence_mtf=b,combined_mtf=c)
            if r0==.02: print('mtf',p,ap,round(c*100,4))
fields=list(dict.fromkeys(k for row in rows for k in row))
with Path(__file__).with_name('horizon_wave_optics_results.csv').open('w',newline='') as f:
    w=csv.DictWriter(f,fieldnames=fields);w.writeheader();w.writerows(rows)
print('rows',len(rows))
