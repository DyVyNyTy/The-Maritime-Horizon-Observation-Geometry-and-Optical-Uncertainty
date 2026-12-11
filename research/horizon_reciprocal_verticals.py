"""Paraxial reciprocal optical angles + independently measured vertical rotation.
Synthetic tests only; no field data or native performance claims.
Positive G bends rays upward. K is the directional curvature of the level surface.
"""
import numpy as np
import csv
from pathlib import Path
R=6371000.; K0=1/R; AS=np.pi/(180*3600)
rng=np.random.default_rng(351)
rows=[]
# q(x)=K+G(x); G/K0 = g0+g1*(2*x/d-1)+g2*P2(2*x/d-1)
# Exact integrals: mean=g0, odd weighted moment=g1/3; P2 invisible.
def angles(d,dh,k,g0,g1,g2):
    return np.array([dh/d-d*(k+g0-g1/3)/2,-dh/d-d*(k+g0+g1/3)/2])
# g2 has no effect on endpoint slopes in this prescribed-path model.
d=11400.; dh=0.
for _ in range(1000):
    k,g0,g1,g2=rng.uniform(-2,2,4)*K0
    a=angles(d,dh,k,g0,g1,g2)
    t=np.linspace(0,1,10001); u=2*t-1; q=k+g0+g1*u+g2*(3*u*u-1)/2
    numer=np.array([dh/d-d*np.trapezoid((1-t)*q,t),-dh/d-d*np.trapezoid(t*q,t)])
    assert np.max(np.abs(a-numer))<1e-10
    assert np.allclose(a,angles(d,dh,k+K0,g0-K0,g1,g2+K0),rtol=0,atol=1e-17)
    assert abs(-a.sum()/d-(k+g0))<1e-18
    assert abs(3*(a[0]-a[1]-2*dh/d)/d-g1)<1e-18
# Reciprocal angles alone vs independent vertical rotation, scaled by d K0.
M=np.array([[-.5,-.5,1/6,0],[-.5,-.5,-1/6,0]])
A=np.vstack((M,[1,0,0,0])); assert np.linalg.matrix_rank(M)==2 and np.linalg.matrix_rank(A)==3
print('rank reciprocal:',np.linalg.matrix_rank(M),'rank with independent vertical:',np.linalg.matrix_rank(A),'of 4 unknowns')
# Endpoint angles: 1 arcsec each. Independent vertical directions: 0.1 arcsec each.
for d in [4000.,11400.,15700.,23000.]:
    n=50000; k=1.; g0=-.13; g1=.5; g2=.4
    a=angles(d,0,k*K0,g0*K0,g1*K0,g2*K0)
    an=a+rng.normal(0,AS,(n,2)); theta=d*K0+rng.normal(0,.1*AS,(n,2)).sum(axis=1)
    kh=theta/(d*K0); gh=-an.sum(axis=1)/(d*K0)-kh
    sK=np.sqrt(2)*.1*AS/(d*K0); sG=np.sqrt(2*(1+.1**2))*AS/(d*K0)
    assert abs(kh.std()/sK-1)<.02 and abs(gh.std()/sG-1)<.02
    rows.append(dict(distance_m=d,rotation_arcsec=d*K0/AS,curvature_sd_pct=100*sK,mc_curvature_sd_pct=100*kh.std(),mean_gradient_sd_pct=100*sG,mc_mean_gradient_sd_pct=100*gh.std(),opposing_1arcsec_systematics_pct=100*2*AS/(d*K0)))
with Path(__file__).with_name('horizon_reciprocal_verticals_results.csv').open('w',newline='') as f:
    w=csv.DictWriter(f,fieldnames=rows[0]);w.writeheader();w.writerows(rows)
for row in rows: print(row)
print('1000 exact integral/gauge controls; 200000 synthetic noisy trials PASS')
