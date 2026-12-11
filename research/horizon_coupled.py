"""Synthetic paraxial ray tracing with scalar radiative transfer. Requires prior horizon_raytrace.py, numpy, scipy, numba, matplotlib."""
import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq
from numba import njit
from horizon_raytrace import gradient,R
from pathlib import Path
import csv
P=Path(__file__).parent; ARC=10800/np.pi
@njit
def lookup(z,g):
    f=max(0.,min(z*100,len(g[1])-1.000001)); j=int(f); return g[1,j]+(f-j)*(g[1,j+1]-g[1,j])
@njit
def trace(angles,K,g,dx,dist=11400.,h=1.,b0=.15,bs=.45):
    water=np.zeros(len(angles)); ht=np.full(len(angles),np.nan); trans=ht.copy(); hit=ht.copy()
    for i in range(len(angles)):
        z=h; v=-angles[i]/ARC; x=0.; tau=0.
        while x<100000:
            s=min(dx,100000-x)
            if x<dist<x+s:s=dist-x
            a=K+lookup(z,g); mid=z+.5*s*v+.125*s*s*a
            a=K+lookup(mid,g); end=z+s*v+.5*s*s*a
            # exact minimum of local quadratic, then first water intersection
            t=min(s,max(0.,-v/a)) if a>0 else s
            if end<=0 or z+v*t+.5*a*t*t<=0:
                lo=0.; hi=t if z+v*t+.5*a*t*t<=0 else s
                for j in range(30):
                    m=(lo+hi)/2
                    if z+v*m+.5*a*m*m>0:lo=m
                    else:hi=m
                s=(lo+hi)/2;mid=z+.5*s*v+.125*s*s*a
                tau+=s/1000*(b0+bs*np.exp(-max(0.,mid)/2))
                hit[i]=x+s;water[i]=np.exp(-tau);break
            tau+=s/1000*(b0+bs*np.exp(-max(0.,mid)/2))
            z=end;v+=s*a;x+=s
            if abs(x-dist)<1e-7:ht[i]=z;trans[i]=np.exp(-tau)
            if x>=dist and tau>20:break
    return water,ht,trans,hit

def run(K,delta,dx=10,da=.005):
    a=np.linspace(-16,8,round(24/da)+1);z=np.arange(0,301,.01)
    g=np.array([z,np.zeros_like(z) if delta is None else gradient(z,delta)])
    w,h,t,hit=trace(a,K,g,dx)
    acc=lambda z:K+(0 if delta is None else float(gradient(z,delta)))
    edge=np.sqrt(2*quad(acc,0,1,epsabs=1e-14)[0])*ARC if min(acc(x) for x in np.linspace(0,1,101))>0 else np.nan
    i=np.searchsorted(a,edge) if np.isfinite(edge) else 0
    m=[edge,w[i-1] if i else np.nan,w[i] if i else np.nan,hit[i]/1000 if i else np.nan,np.nanmin(h)]
    features=[]
    for y in [5,10,20,30]:
        ids=np.flatnonzero(np.isfinite(h[:-1])&np.isfinite(h[1:])&((h[:-1]-y)*(h[1:]-y)<=0))
        for j in ids:
            u=(y-h[j])/(h[j+1]-h[j]); features.append((y,a[j]+u*(a[j+1]-a[j]),t[j]+u*(t[j+1]-t[j])))
    target=np.where((h>=0)&(h<=33),.8*t,w)
    return a,w,target,m,features

def main():
    integ=lambda K,dt:quad(lambda z:K+float(gradient(z,dt)),0,1,epsabs=1e-14)[0]
    delta=brentq(lambda dt:integ(0,dt)-integ(1/R,0),0,3)
    cases=[('flat straight',0,None),('sphere straight',1/R,None),('flat background',0,0),('sphere background',1/R,0),('flat hull matched',0,.4092),('flat warm',0,1),('sphere warm',1/R,1),('flat edge matched',0,delta)]
    rows=[];curves={}
    for dx,da,cc in [(20,.005,cases),(5,.002,[cases[i] for i in [1,3,4,5,7]])]:
        for name,K,dt in cc:
            a,w,t,m,features=run(K,dt,dx,da);curves[name]=(a,w,t)
            print(name,dx,dt,m,features,flush=True)
            for y,ang,tr in features:rows.append([name,dx,da,K,dt,*m,y,ang,tr])
            if name=='sphere straight':assert abs(m[-1]-(11400-np.sqrt(2*R))**2/(2*R))<.025
            if name=='flat straight':
                j=np.argmin(abs(a-1));s=1/(a[j]/ARC);avg=.15+.45*2*(1-np.exp(-.5));assert abs(w[j]-np.exp(-s/1000*avg))<1e-5
    with (P/'horizon_coupled_results.csv').open('w',newline='') as f:
        wr=csv.writer(f);wr.writerow(['case','step_m','angle_step_arcmin','surface_curvature_per_m','thermal_anomaly_K','local_grazing_dip_arcmin','water_contrast_shallower_sample','water_contrast_steeper_sample','steeper_sample_water_distance_km','min_target_height_m','target_height_m','observed_dip_arcmin','target_transmission']);wr.writerows(rows)
    import matplotlib;matplotlib.use('Agg');import matplotlib.pyplot as plt
    for idx,name,xl,xr in [(1,'water',0,5),(2,'target',-12,4)]:
        fig,ax=plt.subplots(figsize=(9,5))
        for key in ['flat straight','sphere background','flat hull matched','flat edge matched','flat warm']:
            a,*_=curves[key];v=curves[key][idx];q=(a>=xl)&(a<=xr);ax.plot(a[q],v[q],label=key)
        ax.set(xlabel='Angle below horizontal (arcminutes)',ylabel='Normalized contrast against sky',title='Coupled refraction and extinction: '+name);ax.legend();ax.grid(alpha=.2);fig.tight_layout();fig.savefig(P/f'horizon_coupled_{name}.png',dpi=160);plt.close(fig)
    print('Checks passed; edge-matched anomaly',delta,flush=True)
if __name__=='__main__':main()
