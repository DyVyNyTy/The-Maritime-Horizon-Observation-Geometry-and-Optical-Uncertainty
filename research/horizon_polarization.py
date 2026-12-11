"""Synthetic single-scattering polarization experiment. No real aerosol concentration or measured path.
Mie amplitudes for homogeneous spheres in air, scipy spherical Bessel functions.
Stokes convention Q=perpendicular minus parallel to scattering plane.
"""
import csv, math
from pathlib import Path
import numpy as np
from scipy.special import spherical_jn, spherical_yn
R=6371000.; D=11400.; h=1.; wavelength=.55 # micrometers
# Equal radial heights, D surface arc length. Chord horizontal at Y=Y0.
b=(R+h)*math.sin(D/(2*R)); Y0=(R+h)*math.cos(D/(2*R))
# Upper tangent from endpoint (-b,Y0); upward slope relative to chord.
# angle from horizontal = central half angle - horizon dip.
a=D/(2*R)-math.acos(R/(R+h))
y=b*math.tan(a); theta=2*a
# stable excess length for two straight equal segments
excess=2*y*y/(math.hypot(b,y)+b)

def coeff(radius,m=1.333):
    x=2*math.pi*radius/wavelength; n=np.arange(1,math.ceil(x+4*x**(1/3)+2)+1)
    j=spherical_jn(n,x); jd=spherical_jn(n,x,True); yy=spherical_yn(n,x); yd=spherical_yn(n,x,True)
    p=x*j; pd=j+x*jd; xi=x*(j+1j*yy); xid=j+1j*yy+x*(jd+1j*yd)
    j2=spherical_jn(n,m*x); j2d=spherical_jn(n,m*x,True); pm=m*x*j2; pmd=j2+m*x*j2d
    an=(m*pm*pd-p*pmd)/(m*pm*xid-xi*pmd)
    bn=(pm*pd-m*p*pmd)/(pm*xid-m*xi*pmd)
    return n,an,bn

def amp(radius,angle):
    n,an,bn=coeff(radius); mu=math.cos(angle); pprev=0.; p=1.; s1=0j;s2=0j
    for i,aa,bb in zip(n,an,bn):
        tau=i*mu*p-(i+1)*pprev; f=(2*i+1)/(i*(i+1))
        s1+=f*(aa*p+bb*tau); s2+=f*(aa*tau+bb*p)
        pprev,p=p,((2*i+1)*mu*p-(i+1)*pprev)/i
    return s1,s2

def metrics(s1,s2):
    den=abs(s1)**2+abs(s2)**2
    d=(abs(s1)**2-abs(s2)**2)/den
    cross=abs(s1-s2)**2/(2*den) # circular opposite analyzer fraction; stable near zero
    ret=2*(s1*s2.conjugate()).imag/den
    return d,cross,ret

def rayleigh(t):
    q=math.sin(t/2)**2*2 # 1-cos(t), stable
    c=1-q; den=1+c*c
    return math.sin(t)**2/den,q*q/(2*den),0.

# Ideal shot noise: if total photons N equally divided into orthogonal input exposures,
# signed intensity asymmetry d has std ~1/sqrt(N); 5 sigma N~25/d^2.
angles=[('grazing_midpoint',theta),('offset_10m',2*math.atan(10/b)),('offset_100m',2*math.atan(100/b)),('angle_10deg',math.radians(10)),('angle_90deg',math.pi/2)]
rows=[]
for label,t in angles:
    for radius in [0,.1,1,5,25]:
        d,cross,ret=rayleigh(t) if radius==0 else metrics(*amp(radius,t))
        rows.append(dict(case=label,angle_rad=t,radius_um=radius,diattenuation=d,opposite_circular_fraction=cross,retardance_term=ret,ideal_5sigma_photons=25/d**2 if d else math.inf))
# Controls: identical forward amplitudes; Rayleigh convergence; no-energy loss identity for nonabsorbing spheres.
for rad in [.1,1,5,25]:
    s1,s2=amp(rad,0.);assert abs(s1-s2)<1e-9*max(abs(s1),1.)
    n,an,bn=coeff(rad); assert np.allclose((an+bn).real,abs(an)**2+abs(bn)**2,rtol=1e-8,atol=1e-12)
for t in [.1,.5,1.]:
    d,c,r=metrics(*amp(.0001,t)); d0,c0,_=rayleigh(t);assert abs(d-d0)<1e-6 and abs(c-c0)<1e-6
# Verify exact tangent clearance analytically via endpoint-to-line distance; within floating precision.
assert abs(Y0*math.cos(a)+b*math.sin(a)-R)<1e-8
out=Path(__file__).with_name('horizon_polarization_results.csv')
with out.open('w',newline='') as f:
    w=csv.DictWriter(f,fieldnames=rows[0]);w.writeheader();w.writerows(rows)
print('chord half length',b,'midpoint surface above chord',R-Y0,'scatter offset',y,'scatter height above surface',Y0+y-R,'arrival angle urad',a*1e6,'deflection urad',theta*1e6,'excess delay ps',excess/299792458*1e12)
for row in rows:
    if row['case'] in ['grazing_midpoint','offset_100m']: print(row)
print('PASS: 4 forward symmetry, 4 lossless coefficient controls, 3 Rayleigh limit controls, 1 geometric tangent control; 25 cases')
