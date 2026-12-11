"""Investigation 21: equilibrium moist-air parcel mixing, not a fluid dynamics model.
Mixing fraction is imposed; liquid water is diagnosed by conservation of water and moist enthalpy.
Optical test uses straight rays, background extinction and monodisperse effective droplets.
"""
import numpy as np
from scipy.optimize import brentq
from scipy.integrate import trapezoid
import csv
from pathlib import Path
P=101325.; R=6371000.; D=11400.; CPD=1004.; CPV=1850.; CPL=4180.; L=2.501e6; RD=287.05

def sat(t): return 610.94*np.exp(17.625*t/(t+243.04))
def mixratio(e): return .622*e/(P-e)
def enthalpy(t,rv,rl=0): return CPD*t+rv*(L+CPV*t)+rl*CPL*t

def adjust(w,h):
    t=(h-L*w)/(CPD+CPV*w)
    if w<=mixratio(sat(t)): return t,w,0.
    def fun(t):
        rv=min(w,mixratio(sat(t))); return enthalpy(t,rv,w-rv)-h
    t=brentq(fun,t,t+20,xtol=1e-12); rv=mixratio(sat(t)); rl=w-rv
    assert abs(enthalpy(t,rv,rl)-h)<1e-6 and abs(rv+rl-w)<1e-12
    return t,rv,rl

def profile(delta,rh,H=2.,sea_rh=.98,dz=.005):
    z=np.arange(0,60+dz/2,dz); f=np.exp(-z/H); ta=15.; ts=ta+delta
    wa=mixratio(rh*sat(ta)); ws=mixratio(sea_rh*sat(ts)); ha=enthalpy(ta,wa); hs=enthalpy(ts,ws)
    a=np.array([adjust(w,h) for w,h in zip(wa+f*(ws-wa),ha+f*(hs-ha))]); t,rv,rl=a.T
    e=P*rv/(.622+rv); rho_d=(P-e)/(RD*(t+273.15)); lwc=rl*rho_d*1e6 # mg/m3
    return z,lwc

def transmission(z,lwc,ht,K,r=5.,n=2281):
    x=np.linspace(0,D,n); height=1+(ht-1)*x/D-K*x*(D-x)/2
    if np.min(height)<-1e-8: return 0.,float('nan')
    # Qext=2, density=1000 kg/m3: beta = 3*LWC/(2*rho*r)
    beta=.15/1000+3*np.interp(height,z,lwc)*1e-6/(2*1000*r*1e-6)
    tau=trapezoid(beta,x);return np.exp(-tau)*100,tau

def main():
    rows=[]
    for rh in [.8,.95,1.]:
        for delta in [0,3,5,10]:
            z,lwc=profile(delta,rh); i=np.argmax(lwc); row={'RH_air':rh,'water_minus_air_C':delta,'peak_LWC_mg_m3':lwc[i],'peak_height_m':z[i] if lwc[i]>0 else float('nan'),'LWC_1m':np.interp(1,z,lwc),'LWC_5m':np.interp(5,z,lwc)}
            for ht in [1,5,10,30]:
                for name,K in [('planar',0),('sphere',1/R)]: row[f'{name}_T_{ht}m_pct']=transmission(z,lwc,ht,K)[0]
            rows.append(row); print(rh,delta,'peak',round(lwc[i],4),'at',z[i], 'LWC1',round(row['LWC_1m'],3),'Tflat',*[round(row[f'planar_T_{ht}m_pct'],5) for ht in [1,5,10,30]],'Tsphere',*[round(row[f'sphere_T_{ht}m_pct'],5) for ht in [1,5,10,30]])
    z,lwc=profile(10,.95); zz,ll=profile(10,.95,dz=.0025)
    for ht in [1,5,10,30]:
        a=transmission(z,lwc,ht,0)[0]; b=transmission(zz,ll,ht,0,n=4561)[0]; assert abs(a-b)<.005
    assert abs(transmission(z,np.zeros_like(z),30,0)[0]-100*np.exp(-.15*11.4))<1e-10
    assert transmission(z,np.zeros_like(z),1,1/R)[0]==0
    with open(Path(__file__).with_name('horizon_moisture_results.csv'),'w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=rows[0]);w.writeheader();w.writerows(rows)
if __name__=='__main__':main()
