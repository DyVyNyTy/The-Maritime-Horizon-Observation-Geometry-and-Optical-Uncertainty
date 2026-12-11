"""Synthetic 2-D paraxial focusing; not raw FATMOSE measurements.
Profiles from de Jong et al. (2013), DOI 10.1117/1.OE.52.4.046002.
Primary upright rays only, no surface reflection, scattering into beam, diffraction or transverse focusing.
"""
import csv
from pathlib import Path
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
D=15700.; H=14.5; R=6371000.; T0=288.15; N0=277.838e-6; gp=9.80665/287.05
PROFILES=[('background',1.,0.),('power_0.05',.05,-1.747),('power_0.20',.2,-1.167)]

def trace(alpha,A,B,K,step):
    def rhs(x,y):
        z,v,j,w,tau=y
        # terminate at .05 m rather than extrapolate empirical profile to zero
        z=max(z,.025); T=T0+B*z**A-.006*z; Tp=B*A*z**(A-1)-.006; Tpp=B*A*(A-1)*z**(A-2)
        N=N0*np.exp(-gp*z/T0)*T0/T; f=N/(1+N); L=-gp/T0-Tp/T
        # derivative of ln n for the pressure approximation actually used
        G=f*L; Gp=f*(1-f)*L**2+f*(-Tpp/T+(Tp/T)**2)
        beta=(.15+.45*np.exp(-z/2))/1000 # illustrative, not measured
        return [v,K+G,w,Gp*j,beta]
    def ground(x,y):return y[0]-.05
    ground.terminal=True;ground.direction=-1
    sol=solve_ivp(rhs,(0,D),(H,alpha,0.,1.,0.),rtol=1e-10,atol=1e-11,max_step=step,events=ground)
    return sol

def primary(target,A,B,K,step):
    # search from upper angle downward for first unobstructed sign change
    hi=.001; sh=trace(hi,A,B,K,step)
    for lo in np.linspace(.00095,-.003,80):
        sl=trace(lo,A,B,K,step)
        if sl.t[-1]<D:break
        if sl.y[0,-1]<=target<=sh.y[0,-1]:
            a=brentq(lambda a:trace(a,A,B,K,step).y[0,-1]-target,lo,hi,xtol=1e-15)
            s=trace(a,A,B,K,step);z,v,J,W,tau=s.y[:,-1]
            eps=1e-8
            fd=(trace(a+eps,A,B,K,step).y[0,-1]-trace(a-eps,A,B,K,step).y[0,-1])/(2*eps)
            assert abs(J-fd)/abs(J)<1e-5
            return a,J,tau,min(s.y[0]),fd
        hi,sh=lo,sl
    raise ValueError('no primary bracket')

def main():
    rows=[]
    for name,A,B in PROFILES:
        for geo,K in [('planar',0.),('sphere',1/R)]:
            for h in [5.8,8.7,9.7]:
                a,J,tau,zmin,fd=primary(h,A,B,K,100.)
                a2,J2,tau2,_,_=primary(h,A,B,K,50.)
                assert abs(a-a2)<1e-10 and abs(J/J2-1)<1e-6
                gain=D/abs(J); trans=np.exp(-tau)
                rows.append(dict(profile=name,geometry=geo,target_m=h,angle_mrad=a*1000,minimum_clearance_m=zmin,J_m_per_rad=J,gain_vertical=gain,transmission=trans,point_signal_relative_vacuum_1D=gain*trans,derivative_relative_error=abs(J-fd)/abs(J),gain_refinement_error=abs(J/J2-1)))
    # Exact analytic constant-gradient control J=D, even with nonzero constant bending.
    sol=solve_ivp(lambda x,y:[y[1],1/R,y[3],0],(0,D),[H,0,0,1],rtol=1e-12,atol=1e-12)
    assert abs(sol.y[2,-1]-D)<1e-8
    # Analytic harmonic gradient control: z''=-w^2 z, J=sin(w D)/w.
    for phase in [.2,1.,2.,3.]:
        w=phase/D; sol=solve_ivp(lambda x,y:[y[1],-w*w*y[0]],(0,D),[0,1],rtol=1e-11,atol=1e-11)
        assert abs(sol.y[0,-1]/(np.sin(phase)/w)-1)<1e-8
    p=Path(__file__).with_name('horizon_focusing_results.csv')
    with p.open('w',newline='') as f:
        wr=csv.DictWriter(f,fieldnames=rows[0]);wr.writeheader();wr.writerows(rows)
    for r in rows: print(r['profile'],r['geometry'],r['target_m'],*[round(r[k],6) for k in ['angle_mrad','minimum_clearance_m','gain_vertical','transmission','point_signal_relative_vacuum_1D']])
    print('max derivative relative error',max(r['derivative_relative_error'] for r in rows),'max refinement',max(r['gain_refinement_error'] for r in rows))
if __name__=='__main__':main()
