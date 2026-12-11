"""Linearized reciprocal-angle tomography, synthetic only.
Units: curvature and atmospheric gradient normalized by 1/6371000 m^-1.
Prescribed straight reference paths in local surface-relative coordinates;
not full nonlinear optical ray tracing. All path weights integrate dx/L.
"""
import numpy as np
import csv
from itertools import combinations
from pathlib import Path
NX,NZ=12,6
D,H=11400.,36.
KREF=1/6371000.
N=NX*NZ
rng=np.random.default_rng(20261210)

def weights(x0,z0,x1,z1):
    # Exact segment/cell intersection in normalized coordinates.
    t=[0.,1.]
    for a,b,k in [(x0,x1,NX),(z0,z1,NZ)]:
        if a!=b: t.extend((v-a)/(b-a) for v in np.arange(1,k)/k if 0<(v-a)/(b-a)<1)
    t=np.unique(t); m=(t[:-1]+t[1:])/2
    ix=np.clip(np.floor((x0+(x1-x0)*m)*NX).astype(int),0,NX-1)
    iz=np.clip(np.floor((z0+(z1-z0)*m)*NZ).astype(int),0,NZ-1)
    return np.bincount(iz*NX+ix,weights=np.diff(t),minlength=N)

def design(ns,nh,min_span=.15):
    x=np.linspace(0,1,ns); z=np.linspace(.025,.975,nh)
    pairs=[(a,b) for a,b in combinations(x,2) if b-a>=min_span-1e-10]
    W=np.array([weights(a,c,b,e) for a,b in pairs for c in z for e in z]); lengths=np.array([(b-a)*D for a,b in pairs for c in z for e in z]); return W,lengths

# Independent observations of the spatial mean, or individual cell gradients.
mean=np.r_[0,np.ones(N)/N][None,:]
anchor=np.c_[np.zeros(N),np.eye(N)]
null=np.r_[1.,-np.ones(N)]
rows=[]
for ns,nh,min_span in [(2,6,.15),(2,12,.15),(2,24,.15),(3,12,.15),(5,12,.15),(9,12,.15),(13,12,1/12)]:
    W,L=design(ns,nh,min_span); A=np.c_[np.ones(len(W)),W]
    assert np.max(abs(A@null))<1e-12
    rank=np.linalg.matrix_rank(A); sv=np.linalg.svd(A,compute_uv=False)
    # A noisy reciprocal angle pair: independent 1 urad per endpoint.
    sig=np.sqrt(2)*1e-6/(L*KREF)
    # Fisher covariance via SVD, for designs whose curvature is estimable even if field is not.
    for kind,M,sd in [('none',np.empty((0,N+1)),np.empty(0)),('mean_5pct',mean,np.array([.05])),('one_cell_5pct',anchor[[N//2]],np.array([.05])),('six_cells_5pct',anchor[[0,11,24,35,60,71]],np.full(6,.05)),('all_cells_5pct',anchor,np.full(N,.05))]:
        B=np.vstack([A/sig[:,None],M/sd[:,None]])
        U,s,Vt=np.linalg.svd(B,full_matrices=False); keep=s>s[0]*1e-10; rk=sum(keep)
        # full null check by projection of curvature coordinate onto row space
        e=np.r_[1.,np.zeros(N)]; proj=Vt[keep].T@(Vt[keep]@e); identifiable=np.linalg.norm(e-proj)<1e-8
        std=np.linalg.norm((Vt[keep]@e)/s[keep]) if identifiable else np.nan
        rows.append(dict(stations=ns,heights=nh,minimum_span_fraction=min_span,paths=len(W),constraint=kind,rank=rk,nullity=N+1-rk,curvature_sigma_pct=100*std,condition_nonzero=s[0]/s[keep][-1]))
    print(ns,nh,len(W),rank,[(r['constraint'],round(r['curvature_sigma_pct'],3)) for r in rows[-5:]])
# Demonstrate gauge equivalence and Monte Carlo on 5 stations / 12 heights.
W,L=design(5,12); A=np.c_[np.ones(len(W)),W]; sig=np.sqrt(2)*1e-6/(L*KREF)
x,z=np.meshgrid((np.arange(NX)+.5)/NX,(np.arange(NZ)+.5)/NZ)
g=(-.15+.5*np.sin(2*np.pi*x)*np.exp(-2*z)+.35*np.exp(-((x-.65)/.12)**2-((z-.3)/.18)**2)).ravel()
truth=np.r_[1.,g]; alt=truth-null
print('gauge max normalized difference',np.max(abs(A@truth-A@alt)))
M=mean; sd=np.array([.05]); B=np.vstack([A/sig[:,None],M/sd[:,None]])
P=np.linalg.pinv(B,rcond=1e-10); ntr=20000
# Only curvature row needed; draw exact independent noise projected to estimate in chunks.
for bias in [0.,.1]:
    errors=[]
    for _ in range(20):
        noise=rng.standard_normal((len(B),ntr//20)); noise[-1]+=bias/.05
        errors.extend(P[0]@noise)
    errors=np.array(errors); print('mean anchor bias',bias,'MC mean, std, rmse pct',100*np.mean(errors),100*np.std(errors),100*np.sqrt(np.mean(errors**2)))
# exact truth recovery for anchor and test pure zero curvature
for t in [truth,alt]:
    y=np.r_[A@t/sig,M@t/sd]; print('true, recovered',t[0],(P@y)[0])
# Test prior-imposed mean zero, with optical only, at full gradient rank.
print('g true mean',np.mean(g),'mean zero imposed K',truth[0]+np.mean(g))
with open(Path(__file__).with_name('horizon_tomography_results.csv'),'w',newline='') as f:
    w=csv.DictWriter(f,fieldnames=rows[0]); w.writeheader(); w.writerows(rows)
