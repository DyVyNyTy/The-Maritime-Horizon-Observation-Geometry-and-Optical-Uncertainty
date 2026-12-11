"""Stage 15: synthetic reciprocal-angle curvature reconstruction.
Assumes paraxial reciprocal ray propagation with G=G(x), not a full atmospheric field.
The estimator accepts no radius, only angles, baseline, and independent gradient samples.
Reference curvature used solely to generate/report test cases. SI units internally.
Run: python horizon_blind_reconstruction.py
"""
from pathlib import Path
import csv
import numpy as np
from scipy.special import erf

D=11400.; REF=1/6371000.; N=20000
rng=np.random.default_rng(1515)

def estimate(a,b,d,gradient,x):
    # Positive elevation angles at both endpoints toward the opposite endpoint.
    return -(a+b)/d - np.trapz(gradient,x,axis=-1)/d

def estimate_oneway(a,d,dh,gradient,x):
    return 2*(dh-a*d)/d**2 - 2*np.trapz(gradient*(d-x),x,axis=-1)/d**2

def test():
    # Analytic constant-gradient oracle, including unknown endpoint height difference.
    for k in [0,0.3*REF,REF,1.4*REF]:
        g=-.23*REF; dh=.27; q=k+g
        a=dh/D-q*D/2; b=-dh/D-q*D/2
        assert abs(estimate(a,b,D,np.array([g,g]),np.array([0.,D]))-k)<1e-20
        assert abs(estimate_oneway(a,D,dh,np.array([g,g]),np.array([0.,D]))-k)<1e-20
        # The same optical angles arise from shifting geometry and gradient oppositely.
        assert abs((k+REF)+(g-REF)-q)<1e-20

def run():
    test()
    k=rng.uniform(0,1.5,N)*REF
    dh=rng.uniform(-.3,.3,N)
    baseline=rng.uniform(-.8,.8,N)*REF
    modes=np.arange(1,6)
    a=rng.normal(0,.18,(N,len(modes)))*REF
    b=rng.normal(0,.18,(N,len(modes)))*REF
    # Analytic integration of the Fourier field. The ray solution is exact for G(x).
    avg=baseline
    weighted=baseline+np.sum(b/(np.pi*modes),axis=1)
    # Additional localized unsampled gradient stress case, random center and sign.
    center=rng.uniform(.1,.9,N); width=150/D; amp=rng.choice([-1.,1.],N)*2*REF
    gauss_int=width*np.sqrt(np.pi/2)*(erf((1-center)/(np.sqrt(2)*width))+erf(center/(np.sqrt(2)*width)))
    gauss_moment=center*gauss_int+width**2*(np.exp(-center**2/(2*width**2))-np.exp(-(1-center)**2/(2*width**2)))
    noise_a=rng.normal(0,1e-6,N);noise_b=rng.normal(0,1e-6,N)
    height_error=rng.normal(0,.1,N)
    rows=[]
    def stats(label,method,n,err):
        e=err/REF*100
        rows.append([label,method,n,N,np.mean(e),np.sqrt(np.mean(e**2)),np.percentile(np.abs(e),95),np.mean(np.abs(e)<=10)*100])
    for stress in [False,True]:
        gm=avg+(amp*gauss_int if stress else 0)
        gw=weighted+(2*amp*(gauss_int-gauss_moment) if stress else 0)
        alpha=dh/D-D/2*(k+gw)+noise_a
        # Reciprocal direction has negative terminal forward slope.
        reverse=-(D*(k+gm)+(alpha-noise_a))+noise_b
        label='localized_patch' if stress else 'smooth'
        stats(label,'uncorrected_reciprocal',0,-(alpha+reverse)/D-k)
        stats(label,'oracle_path_mean',0,-(alpha+reverse)/D-gm-k)
        for n in [2,4,7,13,25,49]:
            x=np.linspace(0,D,n); u=x/D
            field=baseline[:,None]+a@np.cos(2*np.pi*modes[:,None]*u)+b@np.sin(2*np.pi*modes[:,None]*u)
            if stress: field+=amp[:,None]*np.exp(-.5*((u-center[:,None])/width)**2)
            noise=rng.normal(0,.1*REF,field.shape)
            measured=field+noise
            stats(label,'reciprocal',n,estimate(alpha,reverse,D,measured,x)-k)
            stats(label,'oneway',n,estimate_oneway(alpha,D,dh+height_error,measured,x)-k)
            stats(label,'reciprocal_bias_plus_0.2_ref',n,estimate(alpha,reverse,D,measured+.2*REF,x)-k)
    p=Path(__file__).with_name('horizon_blind_reconstruction_results.csv')
    with p.open('w',newline='') as f:
        w=csv.writer(f);w.writerow(['scenario','method','stations','trials','bias_percent_reference','rmse_percent_reference','p95_absolute_error_percent_reference','within_10_percent_reference_pct']);w.writerows(rows)
    for r in rows: print(r[0],r[1],r[2],*[round(x,3) for x in r[4:]])
    print('Analytical controls PASS; data:',p)
if __name__=='__main__': run()
