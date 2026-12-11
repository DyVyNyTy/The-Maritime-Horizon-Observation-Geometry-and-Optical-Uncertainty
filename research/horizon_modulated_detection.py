"""Synthetic on/off beacon detection. No real-world calibration or data fitting."""
import csv, math
from pathlib import Path
import numpy as np
from scipy.integrate import quad
from scipy.stats import norm, skellam
from scipy.optimize import brentq
D=11400.; R=6371000.; H=1.; G=-.15/R
B=1e6; S=1e6 # background count rate, unobscured ON source rate, hypothetical
C=299792458.
ALPHA=norm.sf(5.)
rng=np.random.default_rng(2701)

def path(h,K):
    q=K+G
    a=(h-H)/D-q*D/2
    z=lambda x:H+a*x+q*x*x/2
    xs=[0.,D]
    if q>0 and 0<-a/q<D: xs.append(-a/q)
    clearance=min(map(z,xs))
    if clearance<=0: return clearance,0.
    # beta in m^-1, illustrative—not fitted to observations
    tau=quad(lambda x:(.1+.3*math.exp(-z(x)/2))/1000,0,D,epsabs=1e-11)[0]
    return clearance,math.exp(-tau)

def threshold(t):
    mu=B*t/2
    # exact Skellam null, smallest integer k with P(D>=k)<=ALPHA
    k=math.ceil(5*math.sqrt(B*t))
    while skellam.sf(k-1,mu,mu)>ALPHA: k+=1
    while skellam.sf(k-2,mu,mu)<=ALPHA: k-=1
    return k

def power(t,T,k):
    return skellam.sf(k-1,(B+S*T)*t/2,B*t/2)

rows=[]
for K,name in [(0.,'planar'),(1/R,'spherical')]:
    for h in [1,3,5,10,30]:
        z,T=path(h,K); rows.append(dict(kind='path',case=name,height_m=h,min_clearance_m=z,direct_transfer=T))
        print(name,h,round(z,4),round(T,6))
print('--- sensitivity ---')
for t in [1,10,100,1000]:
    k=threshold(t); minT=brentq(lambda T:power(t,T,k)-.95,0,.2,xtol=1e-14)
    print(t,k,minT,skellam.sf(k-1,B*t/2,B*t/2))
    rows.append(dict(kind='sensitivity',case='95% power',time_s=t,threshold=k,transfer=minT,power=.95))
    for name,td,ti in [('attenuated',.001,0),('ideal_zero',0,0),('blocked_indirect',0,.001),('very_weak',.0001,0)]:
        T=td+ti; p=power(t,T,k)
        n=100000; counts=rng.poisson((B+S*T)*t/2,n)-rng.poisson(B*t/2,n)
        mc=np.mean(counts>=k)
        assert abs(mc-p)<.008
        rows.append(dict(kind='detection',case=name,time_s=t,threshold=k,direct_transfer=td,indirect_transfer=ti,transfer=T,power=p,mc_power=mc))
        print(name,round(p,7),round(mc,7))
# Equal-length baseline, single midpath scatterer offset y (relative to chord).
# Stable computation of excess path length; vacuum approximation.
for y in [2,10,100,1000]:
    excess=2*y*y/(math.hypot(D/2,y)+D/2)
    delay=excess/C
    rows.append(dict(kind='delay',case='midpath scatter',offset_m=y,excess_path_m=excess,delay_s=delay))
    print('delay',y,delay*1e9,'ns')
assert path(1,0)[1]>0 and path(1,1/R)[1]==0
assert path(3,1/R)[1]==0 and path(5,1/R)[1]>0
assert power(100,0,threshold(100))<=ALPHA
assert power(100,.001,threshold(100))==power(100,0+.001,threshold(100))
fields=list(dict.fromkeys(k for r in rows for k in r))
with Path(__file__).with_name('horizon_modulated_detection_results.csv').open('w',newline='') as f:
    w=csv.DictWriter(f,fieldnames=fields);w.writeheader();w.writerows(rows)
print('PASS: 1.6 million Poisson trials, 34 records, controls')
