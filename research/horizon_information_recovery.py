"""Synthetic calibrated incoherent imaging experiment; not a reconstruction of footage.
Periodic FFT convolution; zero-transmission occlusion is a geometric-optics control,
not a full wave-optical calculation. Independent Gaussian detector noise.
"""
import numpy as np
from scipy.special import ndtr
from pathlib import Path
import csv
D=11400.; lam=550e-9; dx=.05; sigma=.01
nx,nz=512,256
x=(np.arange(nx)-nx/2)*dx; z=(np.arange(nz)-40)*dx
X,Z=np.meshgrid(x,z)
# Contrast relative to a known uniform background; negative = dark, positive = bright.
hull=(Z>=0)&(Z<3)&(abs(X)<(8+Z*.7))
upper=(Z>=3)&(Z<5.5)&(abs(X)<5.5)
bridge=(Z>=5.5)&(Z<7)&(abs(X-1)<2.5)
ship=np.zeros_like(X); ship[hull]=-.35; ship[upper]=.25; ship[bridge]=.32
# Unknown hull marking: two candidate patterns differ only in a small patch below 3 m.
patch=(abs(X)<.65)&(Z>1.0)&(Z<1.5)
mark=.30*patch*np.sign(np.cos(2*np.pi*X/.5))
A=ship+mark; B=ship-mark
f=np.hypot(np.fft.fftfreq(nx,dx)[None,:],np.fft.fftfreq(nz,dx)[:,None])
def mtf(aperture,r0):
    u=np.minimum(1,lam*D*f/aperture)
    diffraction=2/np.pi*(np.arccos(u)-u*np.sqrt(1-u*u))
    return diffraction*np.exp(-3.44*(lam*D*f/r0)**(5/3))
def forward(o,T,H):return np.fft.ifft2(np.fft.fft2(o*T)*H).real
rng=np.random.default_rng(2601)
rows=[]
for name,t in [('transparent',1.),('haze_2pct',.02),('haze_0.2pct',.002),('opaque_hull',0.)]:
    T=np.where(Z<3,t,.25 if name!='transparent' else 1.)
    for ap,r0 in [(.03,.02),(.10,.02),(.10,.06)]:
        H=mtf(ap,r0); a,b=forward(A,T,H),forward(B,T,H); diff=a-b
        norm=np.linalg.norm(diff)
        if t==0: assert np.array_equal(a,b)
        for n in [1,16,256]:
            # matched filter is optimal for two known equally probable templates and iid Gaussian noise.
            snr=norm*np.sqrt(n)/(2*sigma)
            err=float(ndtr(-snr))
            trials=20000
            # Projection onto the known difference is sufficient, no need to generate full images.
            empirical=float(np.mean(rng.standard_normal(trials)<-snr))
            rows.append(dict(case=name,aperture_mm=ap*1000,r0_mm=r0*1000,frames=n,template_difference_norm=norm,optimal_error=err,monte_carlo_error=empirical))
# Ideal deconvolution of a single known 0.5m-period sinusoidal contrast component.
# For zero pupil support, an exact null mode on the grid; for opaque mask, spatial null.
for ap,r0 in [(.03,.02),(.10,.02),(.10,.06)]:
    u=lam*D/(.5*ap); h=2/np.pi*(np.arccos(u)-u*np.sqrt(1-u*u))*np.exp(-3.44*(lam*D/(.5*r0))**(5/3))
    print('MTF 0.5m period',ap,r0,h)
# Check the transfer of an exactly unsupported sinusoidal mode.
H=mtf(.03,.02); freq=np.fft.fftfreq(nx,dx); j=np.argmin(abs(freq-6)); mode=np.cos(2*np.pi*freq[j]*X)
assert H[0,j]==0
assert np.max(abs(forward(mode,1,H)))<1e-12
assert np.allclose(mtf(.1,.02)[0,0],1.)
# Check Monte Carlo against binomial standard error (5 sigma + 1 trial).
for r in rows:
    p=r['optimal_error']; assert abs(r['monte_carlo_error']-p)<=5*np.sqrt(p*(1-p)/20000)+1/20000
out=Path(__file__).with_name('horizon_information_recovery_results.csv')
with out.open('w',newline='') as file:
    w=csv.DictWriter(file,fieldnames=rows[0]);w.writeheader();w.writerows(rows)
for r in rows:
    if r['aperture_mm']==100: print(r)
print('PASS: zero-transmission null, aperture null, DC normalization, 36 Monte Carlo cases')
