import numpy as np
R=6371000.
# A near-surface temperature anomaly decays exponentially. Pressure uses a fixed scale height.
# Approximate moist-air refractivity, not full Ciddor. All profiles hypothetical.
def gradient(z,delta,H=2.,rh=.8):
    ex=np.exp(-z/H); T=288.15-.0065*z+delta*ex; Tp=-.0065-delta*ex/H
    P=101325*np.exp(-z/8430); Tc=T-273.15
    e=rh*610.94*np.exp(17.625*Tc/(Tc+243.04)); ep=e*17.625*243.04/(Tc+243.04)**2*Tp
    N=.00027*288.15/101325
    return N*((-P/8430-.15*ep)/T-(P-.15*e)*Tp/T**2)/(1+N*(P-.15*e)/T)
# Tabulated acceleration for fast interpolation, 1 cm altitude increments.
zs=np.arange(0,201,.01)
def run(d,K,delta,dx=10,da=1e-6):
    gs=np.zeros_like(zs) if delta is None else gradient(zs,delta)
    def accel(z): return K+np.interp(z,zs,gs)
    def trace(a):
        h=np.ones_like(a); v=a.copy(); alive=np.ones_like(a,dtype=bool); tau=np.zeros_like(a)
        steps=int(np.ceil(d/dx)); step=d/steps
        for _ in range(steps):
            a0=accel(h); mid=h+.5*step*v+.125*step**2*a0
            ac=accel(mid); end=h+step*v+.5*step**2*ac
            alive&=(mid>0)&(end>0)
            tau+=step*.001*(.05+.3*np.exp(-np.maximum(mid,0)/2)) if delta is not None else 0
            h=np.where(alive,end,0); v=np.where(alive,v+step*ac,0)
        return h,alive,tau
    a=np.arange(-.002,.005+da/2,da); h,ok,tau=trace(a)
    idx=np.argmin(np.where(ok,h,np.inf)); center=a[idx]
    aa=np.arange(center-2*da,center+2*da,da/40); hh,oo,tt=trace(aa)
    ii=np.argmin(np.where(oo,hh,np.inf))
    if oo[ii] and hh[ii]<h[idx]: return hh[ii],aa[ii],np.exp(-tt[ii])
    return h[idx],a[idx],np.exp(-tau[idx])
if __name__=='__main__':
    import csv
    with open('horizon_raytrace_results.csv','w',newline='') as f:
        w=csv.writer(f); w.writerow(['distance_km','temperature_anomaly_K','geometry','step_m','lowest_reachable_m','angle_mrad','transmission_percent'])
        for d in [9000,11400,20000]:
            for delta in [None,0,1,3,-1]:
                for K in [0,1/R]:
                    for dx,da in ([(10,2e-6),(5,1e-6)] if d==11400 else [(10,2e-6)]):
                        z,a,t=run(d,K,delta,dx,da); row=[d/1000,'straight' if delta is None else delta,'planar' if K==0 else 'sphere',dx,round(z,6),round(a*1000,6),round(t*100,4)];w.writerow(row);f.flush();print(row,flush=True)
