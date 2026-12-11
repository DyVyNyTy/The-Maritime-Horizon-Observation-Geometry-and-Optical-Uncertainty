"""Investigation 19: ideal-gas hydrostatic dry profiles for 2D optical equivalence.
Requires numpy/scipy. No empirical weather or fluid dynamics simulation.
"""
import numpy as np
from scipy.integrate import quad
import csv
from pathlib import Path
R=6371000.; g=9.80665; Rd=287.05; cp=1004.; T0=288.15; p0=101325.; N0=277.838e-6; a=N0*Rd*T0/p0; K=1/R

def reference(z,L):
    T=T0-L*z
    p=p0*(T/T0)**(g/(Rd*L)) if L else p0*np.exp(-g*z/(Rd*T0))
    return p,T,a*p/(Rd*T)

def transformed(y,L):
    z=R*np.expm1(y/R)
    p,T,N=reference(z,L)
    # expm1 prevents cancellation of small refractivity terms.
    return N+(1+N)*np.expm1(y/R)

def state(y,L,flat):
    if not flat:
        p,T,N=reference(y,L)
        return T,p,N, -L, g/T*(g/cp-L)
    N=transformed(y,L)
    p=p0-g/a*quad(lambda v:transformed(v,L),0,y,epsabs=1e-14)[0]
    T=a*p/(Rd*N)
    z=R*np.expm1(y/R); pref,Tref,Nref=reference(z,L)
    dNref=Nref*(-g/Rd+L)/Tref
    dN=np.exp(y/R)*(1+Nref)/R+np.exp(2*y/R)*dNref
    dT=-g/Rd-T*dN/N
    return T,p,N,dT,g/T*(dT+g/cp)

rows=[]
for label,L in [('isothermal',0.),('standard_lapse',.0065)]:
    for flat in [False,True]:
        for y in [0,1,5,10,20,30,33,50,100,200]:
            T,p,N,dT,b=state(y,L,flat)
            rows.append(dict(reference=label,model='matched_planar' if flat else 'curved_reference',height_m=y,temp_C=T-273.15,pressure_Pa=p,refractivity_ppm=N*1e6,dT_dz_K_per_m=dT,buoyancy_frequency_squared_s2=b,local_buoyancy_timescale_s=1/np.sqrt(-b) if b<0 else None))
# Check hydrostatic and index reconstruction numerically.
for y in [1,10,33,100]:
    T,p,N,dT,b=state(y,.0065,True)
    assert abs(a*p/(Rd*T)-N)<1e-15
    e=.01
    dp=(state(y+e,.0065,True)[1]-state(y-e,.0065,True)[1])/(2*e)
    assert abs(dp+g*N/a)<1e-6
    assert abs((state(y+e,.0065,True)[0]-state(y-e,.0065,True)[0])/(2*e)-dT)<1e-7
# Water vapour ideal gas refractivity per partial pressure at fixed T.
sigma=1/.55
Nw=1.022e-8*(295.235+2.6422*sigma**2-.03238*sigma**4+.004028*sigma**6)
bdry=N0*T0/p0; bwet=Nw*293.15/1333.
e=610.94*np.exp(17.625*15/(15+243.04))
dN=(bdry-bwet)*e/T0
print('humidity ratio',bwet/bdry,'saturation Pa',e,'drying delta ppm',dN*1e6,'equivalent height m',dN/K)
for r in rows:
    if r['reference']=='standard_lapse':print(r['model'],r['height_m'],*[round(r[k],6) if r[k] is not None else None for k in ['temp_C','refractivity_ppm','dT_dz_K_per_m','buoyancy_frequency_squared_s2','local_buoyancy_timescale_s']])
with open(Path(__file__).with_name('horizon_admissibility_results.csv'),'w',newline='') as f:
    w=csv.DictWriter(f,fieldnames=rows[0]);w.writeheader();w.writerows(rows)
