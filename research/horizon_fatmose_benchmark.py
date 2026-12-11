"""Investigation 23: published-summary comparison + synthetic transfer verification.
Source: de Jong et al., Optical Engineering 52, 046002 (2013), sec. 3/5,
https://doi.org/10.1117/1.OE.52.4.046002 . Not raw FATMOSE data.
All distances SI. Constant-gradient, paraxial approximation; dry-air refractivity.
"""
import math, csv, random
from pathlib import Path
D=15700.; H0=14.5; H1=8.7; K=1/6371000.; N=277.838e-6; T=288.15

def published_model(astd):
    return (.00006*astd**3+.0068*astd**2+.0618*astd-1.386)*1e-3

def gradient(lapse):
    return -N/T*(lapse+.0348)

def angle(k,g):
    return (H1-H0)/D-(k+g)*D/2

def inverse(a,k):
    g=2*((H1-H0)/D-a)/D-k
    return g,-g*T/N-.0348

# A segment maps (height, slope, radiance) -> (height+l*slope+b, slope+a, t*L+s)
# Radiance follows the direction in which segments are composed; for camera rays
# compose from emitter to receiver. Geometry terms use the direction of tracing.
def segment(l,q,beta,source):
    tau=beta*l; t=math.exp(-tau)
    return (l,q*l,q*l*l/2,t,source*(-math.expm1(-tau)))

def compose(a,b): # first a then b
    l1,a1,b1,t1,s1=a; l2,a2,b2,t2,s2=b
    return (l1+l2,a1+a2,b1+b2+l2*a1,t2*t1,t2*s1+s2)

def apply(a,state):
    l,da,b,t,s=a; z,v,L=state
    return z+l*v+b,v+da,t*L+s

def min_clearance(z,v,l,q):
    candidates=[z,z+v*l+.5*q*l*l]
    if q>0 and 0<-v/q<l:
        x=-v/q; candidates.append(z+v*x+.5*q*x*x)
    return min(candidates)

def main():
    rows=[]
    for x in [-2,0,2,4,6]:
        a=published_model(x); gf,lf=inverse(a,0); gs,ls=inverse(a,K)
        rows.append(dict(astd_K=x,published_model_mrad=a*1000,flat_required_gradient_m_inv=gf,flat_equiv_lapse_K_per_m=lf,sphere_required_gradient_m_inv=gs,sphere_equiv_lapse_K_per_m=ls))
    out=Path(__file__).with_name('horizon_fatmose_benchmark.csv')
    with out.open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=rows[0]);w.writeheader();w.writerows(rows)
    g=gradient(-.0065); a=published_model(0)
    print('published fit at ASTD=0 (mrad)',a*1000)
    for k in [0,K]:
        p=angle(k,g); print('curvature',k,'predicted mrad',p*1000,'residual urad',(p-a)*1e6,'required G and lapse',inverse(a,k))
    rng=random.Random(2301); errors=[0.,0.,0.]
    for _ in range(1000):
        segs=[segment(rng.uniform(1,50),rng.uniform(-3e-7,3e-7),rng.uniform(0,1e-3),rng.random()) for _ in range(128)]
        start=(10.,.001,.7); seq=start; combined=(0.,0.,0.,1.,0.)
        for s in segs: seq=apply(s,seq); combined=compose(combined,s)
        group=apply(combined,start)
        errors=[max(e,abs(x-y)) for e,x,y in zip(errors,seq,group)]
    assert max(errors)<1e-10
    # Both endpoint clear, yet interior intersects: must not skip unchecked blocks.
    assert abs(min_clearance(1.,-.001,4000.,5e-7))<1e-14
    assert min_clearance(1.,-.0011,4000.,5e-7)<0
    assert min_clearance(1.,.001,4000.,5e-7)>0
    print('1000 x 128 segments, max absolute differences (m, rad, normalized radiance):',errors)
    print('3 interior clearance controls PASS; no performance or Windows qualification performed')
    for sigma in [15,20,40]:
        s=sigma*1e-6*D
        print('blur sigma',sigma,'urad; projected',s,'m; MTF at periods .5,1,2,5 m:',[math.exp(-2*(math.pi*s/p)**2) for p in [.5,1,2,5]])

if __name__=='__main__':main()
