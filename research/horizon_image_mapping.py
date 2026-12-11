import numpy as np
import csv
from horizon_raytrace import gradient, R, zs

def trace(d,K,delta,dx=5,da=0.5e-6,h0=1):
    a=np.arange(-.002,.005+da/2,da)
    h=np.full_like(a,h0); v=a.copy(); alive=np.ones_like(a,dtype=bool)
    gs=np.zeros_like(zs) if delta is None else gradient(zs,delta)
    def acc(z): return K+np.interp(z,zs,gs)
    step=d/int(np.ceil(d/dx))
    for _ in range(int(np.ceil(d/dx))):
        mid=h+.5*step*v+.125*step**2*acc(h)
        ac=acc(mid); end=h+step*v+.5*step**2*ac
        alive&=(mid>0)&(end>0)
        h=np.where(alive,end,0); v=np.where(alive,v+step*ac,0)
    return a,h,alive

def images(a,h,ok,target,d):
    ids=np.flatnonzero(ok[:-1]&ok[1:]&((h[:-1]-target)*(h[1:]-target)<0))
    return [(float((a[i]+(target-h[i])*(a[i+1]-a[i])/(h[i+1]-h[i]))*1000),float(d*(a[i+1]-a[i])/(h[i+1]-h[i]))) for i in ids]

if __name__=='__main__':
    cases=[('sphere_background',1/R,0),('planar_tuned',0,.4092),('planar_warm',0,1),('sphere_straight',1/R,None)]
    with open('/mnt/data/horizon_image_mapping.csv','w',newline='') as f:
        w=csv.writer(f); w.writerow(['case','distance_km','camera_m','target_m','angle_mrad','signed_vertical_magnification'])
        for dx,da in [(10,1e-6),(5,.5e-6)]:
            print('RESOLUTION',dx,da,flush=True)
            for name,K,delta in cases:
                d=11400.; a,h,ok=trace(d,K,delta,dx,da)
                i=np.argmin(np.where(ok,h,np.inf)); print(name,'min',h[i], 'angle',a[i]*1000,flush=True)
                for target in [4,5,8,9,10,12,15,20,30,33]:
                    im=images(a,h,ok,target,d); print(target,[(round(x,5),round(m,3)) for x,m in im],flush=True)
                    if dx==5:
                        for x,m in im:w.writerow([name,d/1000,1,target,x,m])
