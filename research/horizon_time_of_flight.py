"""Investigation 17: exact nondispersive 2D optical metric control and
first-order dispersive reciprocal-angle + differential group-delay inversion.
Synthetic only. No atmospheric observations. Run with numpy and mpmath.
"""
import numpy as np, mpmath as mp, csv
from pathlib import Path
mp.mp.dps=50
D=11400.; C=299792458.; Kref=1/6371000.
# Ciddor standard dry air phase refractivity, wavelength in micrometres.
def phase(w):
    s=1/w**2
    return 1e-8*(5792105/(238.0185-s)+167917/(57.362-s))
def group(w):
    s=1/w**2
    return phase(w)+1e-8*2*s*(5792105/(238.0185-s)**2+167917/(57.362-s)**2)
w=.55; r=group(w)/phase(w)
# For circular geometry with homogeneous n, compare a planar exponential
# refractivity profile n(z)=n0 exp(K z). The latter maps to the former
# with transformed radii R exp(K z), giving exact optical lengths.
R=mp.mpf(6371000); d=mp.mpf(11400); n0=1+mp.mpf(str(phase(w))); c=mp.mpf(299792458)
angle=d/R
rows=[]
for a,b in [(5,5),(10,10),(20,20),(30,30),(10,30),(10,50)]:
    a,b=mp.mpf(a),mp.mpf(b)
    def length(ra,rb): return n0*mp.sqrt((ra-rb)**2+4*ra*rb*mp.sin(angle/2)**2)
    delta=length(R*mp.exp(a/R),R*mp.exp(b/R))-length(R+a,R+b)
    rows.append(dict(kind='exact_nondispersive',a=float(a),b=float(b),optical_length_difference_um=float(delta*1e6),time_difference_fs=float(delta/c*1e15)))
# Group delay difference between paths separated by dh at identical
# surface-coordinate baseline. First order: Q=K+G, B=K+rG.
# Invert K=(r Q-B)/(r-1). Unknown K and G generated independently.
rng=np.random.default_rng(172026); N=100000
K=rng.uniform(0,1.5*Kref,N); G=rng.uniform(-Kref,Kref,N)
for dh in [10,20,40,100]:
    signal=(r-1)*Kref*D*dh/C
    rows.append(dict(kind='dispersion_signal',dh=dh,time_difference_ps=signal*1e12))
    for ang_urad in [.1,1.]:
        for timing_ps in [.1,1,10,100]:
            sq=np.sqrt(2)*ang_urad*1e-6/D
            sb=np.sqrt(2)*timing_ps*1e-12*C/(D*dh)
            q=K+G+rng.normal(0,sq,N)
            B=K+r*G+rng.normal(0,sb,N)
            est=(r*q-B)/(r-1)
            pred=np.hypot(r*sq,sb)/(r-1)/Kref*100
            rms=np.sqrt(np.mean((est-K)**2))/Kref*100
            rows.append(dict(kind='inverse_noise',dh=dh,angular_urad=ang_urad,timing_ps=timing_ps,predicted_rms_pct=pred,simulated_rms_pct=rms))
# Baseline/differential path offset required for <=10% curvature bias.
for dh in [10,20,40,100]:
    rows.append(dict(kind='differential_length_tolerance',dh=dh,length_tolerance_mm=.1*(r-1)*Kref*D*dh*1000))
assert np.max(np.abs((r*(K+G)-(K+r*G))/(r-1)-K)) < 1e-19
for row in rows:
    if row['kind']=='inverse_noise': assert abs(row['simulated_rms_pct']/row['predicted_rms_pct']-1)<.015
p=Path(__file__).with_name('horizon_time_of_flight_results.csv')
with p.open('w') as f:
    writer=csv.DictWriter(f,fieldnames=list(dict.fromkeys(k for row in rows for k in row))); writer.writeheader(); writer.writerows(rows)
print('phase',phase(w),'group',group(w),'r',r,'matrix condition',np.linalg.cond([[1,1],[1,r]]))
for row in rows:
    if row['kind']!='inverse_noise' or row['dh']==20: print(row)
