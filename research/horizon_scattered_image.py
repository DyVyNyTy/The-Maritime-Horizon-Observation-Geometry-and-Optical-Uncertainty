"""Conditional lateral PSF: incoherent single Mie scattering in uniform midpoint strip.
No refraction, multiple scattering, absolute aerosol density or instrument blur.
Local shift-invariance approximation; not a fit to actual ship images.
"""
import math,csv
from pathlib import Path
import numpy as np
from scipy.special import spherical_jn,spherical_yn
R=6371000.; D=11400.; h=1.; wavelength=.55
b=(R+h)*math.sin(D/(2*R)); y=b*math.tan(D/(2*R)-math.acos(R/(R+h)))
def coeff(radius,m=1.333):
    x=2*math.pi*radius/wavelength; n=np.arange(1,math.ceil(x+4*x**(1/3)+2)+1)
    j=spherical_jn(n,x); jd=spherical_jn(n,x,True); yy=spherical_yn(n,x); yd=spherical_yn(n,x,True)
    p=x*j; pd=j+x*jd; xi=x*(j+1j*yy); xid=j+1j*yy+x*(jd+1j*yd)
    j2=spherical_jn(n,m*x); j2d=spherical_jn(n,m*x,True); pm=m*x*j2; pmd=j2+m*x*j2d
    an=(m*pm*pd-p*pmd)/(m*pm*xid-xi*pmd); bn=(pm*pd-m*p*pmd)/(pm*xid-m*xi*pmd)
    return n,an,bn

def phase(rad,mu):
    n,an,bn=coeff(rad); prev=np.zeros_like(mu); p=np.ones_like(mu); s1=np.zeros_like(mu,dtype=complex); s2=s1.copy()
    for i,a,c in zip(n,an,bn):
        tau=i*mu*p-(i+1)*prev; f=(2*i+1)/(i*(i+1))
        s1+=f*(a*p+c*tau);s2+=f*(a*tau+c*p)
        prev,p=p,((2*i+1)*mu*p-(i+1)*prev)/i
    return (abs(s1)**2+abs(s2)**2)/2

def run(rad,W,step):
    w=np.arange(0,W+step/2,step); rr=(w/2)**2+y*y; mu=(b*b-rr)/(b*b+rr)
    # w: apparent target-plane lateral position. Inverse-square on each leg.
    P=phase(rad,mu)/(1+rr/b**2)**2
    norm=np.trapz(P,w); cdf=np.cumsum((P[1:]+P[:-1])*step/2)/norm
    median=np.interp(.5,cdf,w[1:]); p90=np.interp(.9,cdf,w[1:]);
    mtf=[abs(np.trapz(P*np.cos(2*np.pi*w/p),w)/norm) for p in [.5,1,2,5,10,20,50,100]]
    return [median,p90,*mtf]

def main():
    periods=[.5,1,2,5,10,20,50,100]; rows=[]
    for rad in [1,5,25,100]:
        for W,step in [(1000,.05),(2000,.05),(2000,.025)]:
            vals=run(rad,W,step); row=dict(radius_um=rad,half_screen_m=W,step_m=step,half_energy_width_m=vals[0],p90_half_width_m=vals[1]); row.update({f'MTF_period_{p:g}m':v for p,v in zip(periods,vals[2:])}); rows.append(row)
        print(rad,rows[-1],flush=True)
    w=np.arange(0,100,.025); s=3.; P=np.exp(-w*w/(2*s*s));
    for period in [2,5,10,20,50]:
        numerical=np.trapz(P*np.cos(2*np.pi*w/period),w)/np.trapz(P,w)
        assert abs(numerical-math.exp(-2*(math.pi*s/period)**2))<1e-12
    out=Path(__file__).with_name('horizon_scattered_image_results.csv')
    with out.open('w',newline='') as f:
        writer=csv.DictWriter(f,fieldnames=rows[0]);writer.writeheader();writer.writerows(rows)
    print('PASS 5 Gaussian transform controls; 12 Mie screen runs')
if __name__=='__main__':main()
