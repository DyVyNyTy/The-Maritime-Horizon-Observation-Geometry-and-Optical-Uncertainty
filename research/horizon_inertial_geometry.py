"""Stage 36. Published Table 9 reanalysis and synthetic stationary gyro experiment.
Source Wang et al. Sensors 2020 20(9)2558 https://doi.org/10.3390/s20092558.
Published estimates are not raw sensor data. All synthetic curvature inputs explicit.
"""
import numpy as np, csv
from pathlib import Path
from scipy.spatial.transform import Rotation
R=6371000.; OMEGA=15.041067 # deg/hour
REF=np.array([26.04000920,34.00934964,34.19934832,34.64536500,34.80593966,39.97720000,40.12487900,40.69857790])
GEO=np.array([26.04986553,34.01732031,34.21044224,34.65423605,34.81864047,39.98227452,40.12938190,40.70085247])
FLIPS=np.array([[1,1,1],[1,-1,-1],[-1,1,-1],[-1,-1,1.]])
rng=np.random.default_rng(3601)

def inclination(w,f):
    return np.arctan2(np.sum(w*f,axis=-1),np.linalg.norm(np.cross(w,f),axis=-1))

def vectors(phi,n):
    # Each station has independently randomized instrument orientation.
    rot=Rotation.random(n,random_state=rng)
    w=rot.apply(np.tile([0,OMEGA*np.cos(phi),OMEGA*np.sin(phi)],(n,1)))
    f=rot.apply(np.tile([0,0,1.],(n,1)))
    return w,f

def measure(phi,n,case):
    w,f=vectors(phi,n)
    # Fixed per station, independent between stations, per-axis uniform bounded bias.
    bw=rng.uniform(-.005,.005,(n,3)); bf=rng.uniform(-20e-6,20e-6,(n,3))
    # 5-minute independent dwell: illustrative rate white-noise model and 5 ug force noise.
    sw=.0005/np.sqrt(5/60); sf=5e-6
    flips=FLIPS if case!='single' else FLIPS[:1]
    # In adverse case, per-axis scale error bounded by 100 ppm, independent station calibration.
    gw=rng.uniform(-100e-6,100e-6,(n,3)) if case=='flipped_scale' else 0.
    gf=rng.uniform(-100e-6,100e-6,(n,3)) if case=='flipped_scale' else 0.
    wm=np.zeros_like(w); fm=np.zeros_like(f)
    for D in flips:
        wm+=D*(D*w*(1+gw)+bw+rng.normal(0,sw,(n,3)))
        fm+=D*(D*f*(1+gf)+bf+rng.normal(0,sf,(n,3)))
    return inclination(wm/len(flips),fm/len(flips))

def main():
    rows=[]
    err=(GEO-REF)*60
    print('Table 9 geometric inclination:', 'range',GEO[-1]-GEO[0], 'ref range',REF[-1]-REF[0], 'difference arcmin',((GEO[-1]-GEO[0])-(REF[-1]-REF[0]))*60)
    print('RMS residual arcmin',np.sqrt(np.mean(err**2)),'max arcmin',np.max(abs(err)), 'constant-null RMS degrees',np.std(GEO))
    for i,(r,g) in enumerate(zip(REF,GEO),1): rows.append(dict(kind='published',site=i,reference_deg=r,inferred_deg=g,error_arcmin=(g-r)*60))
    w,f=vectors(.61,1000)
    assert np.max(np.abs(inclination(w,f)-.61))<2e-15
    bw=rng.normal(size=w.shape); bf=rng.normal(size=f.shape)
    wr=np.mean([D*(D*w+bw) for D in FLIPS],axis=0); fr=np.mean([D*(D*f+bf) for D in FLIPS],axis=0)
    assert np.max(abs(wr-w))<1e-14 and np.max(abs(fr-f))<1e-14
    assert np.max(np.abs(inclination(w*2.3,f*.4)-.61))<2e-15
    print('1000 orientation, bias reversal and common-scale controls passed')
    for d in [11400.,100000.,1000000.]:
        for case in ['single','flipped','flipped_scale']:
            a=measure(np.deg2rad(35),50000,case); b=measure(np.deg2rad(35)+d/R,50000,case)
            k=(b-a)*R/d; lo,hi=np.quantile(k,[.025,.975]); rms=np.sqrt(np.mean((k-1)**2))
            print(d,case,'rms%',100*rms,'95%',lo,hi,'mean',np.mean(k))
            rows.append(dict(kind='synthetic',baseline_m=d,case=case,n=50000,rms_percent=100*rms,q025_normalized=lo,q975_normalized=hi,mean_normalized=np.mean(k)))
    fields=list(dict.fromkeys(k for row in rows for k in row))
    with Path(__file__).with_name('horizon_inertial_geometry_results.csv').open('w',newline='') as f:
        writer=csv.DictWriter(f,fieldnames=fields);writer.writeheader();writer.writerows(rows)
if __name__=='__main__':main()
