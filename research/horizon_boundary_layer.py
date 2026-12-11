"""Investigation 20: illustrative steady MOST closure, not COARE or CFD."""
import numpy as np
from scipy.optimize import brentq
from scipy.integrate import cumulative_trapezoid
from pathlib import Path
import csv
R=6371000.; g=9.80665; Rd=287.05; cp=1004.; kap=.4; p0=101325.; Ta=288.15; zr=10.; zm=.0002; zt=.0001
A=277.838e-6*288.15/101325
s=1/.55; B=1.022e-8*(295.235+2.6422*s*s-.03238*s**4+.004028*s**6)*293.15/1333

def sat(T):
    C=T-273.15; return 610.94*np.exp(17.625*C/(C+243.04))
def qfrom(e,p): return .622*e/(p-.378*e)
def psi(zeta,m):
    zeta=np.asarray(zeta); x=(1-16*np.minimum(zeta,0))**.25
    v=(2*np.log((1+x)/2)+np.log((1+x*x)/2)-2*np.arctan(x)+np.pi/2) if m else 2*np.log((1+x*x)/2)
    return np.where(zeta>=0,-5*zeta,v)
def profile(U,delta):
    Ts=Ta+delta; qs=qfrom(.98*sat(Ts),p0); qa=qfrom(.8*sat(Ta),p0-120)
    dth=Ta+g/cp*zr-Ts
    def scales(ell):
        fm=np.log(zr/zm)-psi(zr*ell,True)+psi(zm*ell,True)
        fh=np.log(zr/zt)-psi(zr*ell,False)+psi(zt*ell,False)
        return kap*U/fm,kap*dth/fh,kap*(qa-qs)/fh
    def residual(ell):
        u,t,q=scales(ell); return ell-kap*g*(t+.61*Ta*q)/(Ta*u*u)
    ell=brentq(residual,-100.,.1); u,t,q=scales(ell)
    z=np.arange(.01,120.011,.01)
    f=np.log(z/zt)-psi(z*ell,False)+psi(zt*ell,False)
    T=Ts+t/kap*f-g/cp*z; Q=qs+q/kap*f; Tv=T*(1+.6078*Q)
    p=p0*np.exp(-g/Rd*(cumulative_trapezoid(1/Tv,z,initial=0)+z[0]/Tv[0]))
    e=Q*p/(.622+.378*Q); n=1+(A*(p-e)+B*e)/T
    grad=np.gradient(np.log(n),z,edge_order=2)
    rho=p0/(Rd*Ts*(1+.6078*qs)); H=-rho*cp*u*t; LE=-rho*2.45e6*u*q
    assert abs(np.interp(10,z,T)-Ta)<1e-8
    return z,T,e,n,grad,ell,H,LE,u

def cutoff(z,gr,K,dx=10,da=4e-6,floor=.05,d=11400):
    def trace(a):
        h=np.ones_like(a); v=a.copy(); ok=np.ones_like(a,dtype=bool); step=d/int(np.ceil(d/dx))
        for _ in range(int(np.ceil(d/dx))):
            ac=K+np.interp(h,z,gr); mid=h+.5*step*v+.125*step*step*ac
            am=K+np.interp(mid,z,gr); end=h+step*v+.5*step*step*am
            ok&=(mid>=floor)&(end>=floor); h=np.where(ok,end,0); v=np.where(ok,v+step*am,0)
        return np.where(ok,h,np.inf)
    a=np.arange(-.003,.005+da/2,da); h=trace(a); i=np.argmin(h)
    aa=np.arange(a[i]-2*da,a[i]+2*da,da/80); hh=trace(aa)
    return min(h[i],min(hh))

def main():
    rows=[]
    for delta in [0,1,3,5]:
        for U in [2,5,10]:
            z,T,e,n,gr,ell,H,LE,u=profile(U,delta)
            r=dict(SST_minus_air_K=delta,wind10_m_s=U,Obukhov_length_m=1/ell,heat_flux_W_m2=H,latent_flux_W_m2=LE,friction_velocity_m_s=u)
            for h in [1,5,10,20,33]:
                r[f'T_C_at_{h}m']=np.interp(h,z,T)-273.15; r[f'G_over_Kref_at_{h}m']=np.interp(h,z,gr)*R
            r['max_RH_0p05_to_33m']=np.max((e/sat(T))[(z>=.05)&(z<=33)])
            r['planar_cutoff_m']=cutoff(z,gr,0);r['spherical_cutoff_m']=cutoff(z,gr,1/R)
            rows.append(r);print(delta,U,*(round(r[k],4) for k in ['heat_flux_W_m2','latent_flux_W_m2','G_over_Kref_at_1m','G_over_Kref_at_5m','G_over_Kref_at_10m','G_over_Kref_at_33m','max_RH_0p05_to_33m','planar_cutoff_m','spherical_cutoff_m']),flush=True)
    for delta,U in [(0,5),(3,5),(5,2)]:
        z,T,e,n,gr,ell,H,LE,u=profile(U,delta)
        print('refine',delta,U,*[cutoff(z,gr,K,5,2e-6) for K in [0,1/R]],'floor',*[cutoff(z,gr,0,floor=f) for f in [.02,.1]],flush=True)
    expected=.05+max(0,11400-np.sqrt(2*(1-.05)*R))**2/(2*R)
    actual=cutoff(z,np.zeros_like(gr),1/R,5,2e-6);print('control',expected,actual,flush=True); assert abs(expected-actual)<.01
    with open(Path(__file__).with_name('horizon_boundary_layer_results.csv'),'w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=rows[0]);w.writeheader();w.writerows(rows)
if __name__=='__main__': main()
