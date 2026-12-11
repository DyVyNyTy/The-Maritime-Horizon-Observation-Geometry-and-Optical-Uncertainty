import numpy as np
D=15700.; H=14.5; R=6371000.; P=101325.; T0=288.15; N0=277.838e-6
for step in [10,5]:
 for name,A,B in [('power .2',.2,-1.167),('power .05',.05,-1.747),('neutral',1,0)]:
  for geom in [0,1/R]:
   def g(z):
    z=np.maximum(z,.001); T=T0+B*z**A-.006*z; lapse=B*A*z**(A-1)-.006
    n=1+N0*np.exp(-9.80665*z/(287.05*T0))*T0/T
    return geom-(n-1)/n/T*(lapse+9.80665/287.05)
   a=np.linspace(-.003,.002,10001); v=a.copy(); z=np.full_like(v,H); low=z.copy()
   for _ in range(round(D/step)):
    # velocity Verlet
    vhalf=v+g(z)*step/2; z=z+vhalf*step; low=np.minimum(low,z); v=vhalf+g(z)*step/2
   vals=[]
   for h in [5.8,8.7,9.7]:
    idx=np.where(((z[:-1]-h)*(z[1:]-h)<=0)&(low[:-1]>0)&(low[1:]>0))[0]; roots=[]
    for i in idx:
     frac=(h-z[i])/(z[i+1]-z[i]); roots.append(((a[i]+frac*(a[i+1]-a[i]))*1e3,float(min(low[i],low[i+1]))))
    vals.append(roots)
   print(step,name,geom,vals,'dy',vals[2][-1][0]-vals[0][-1][0] if vals[2] and vals[0] else None)
