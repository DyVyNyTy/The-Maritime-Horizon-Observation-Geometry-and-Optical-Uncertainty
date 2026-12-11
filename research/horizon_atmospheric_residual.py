import numpy as np
from scipy.integrate import solve_bvp
from scipy.optimize import least_squares
import csv
from pathlib import Path
K=1/6371000
# G/K = background + shallow * exp(-z/2) + deep * exp(-z/10)
base=np.array([-.15,0.,0.]); truth=np.array([-.15,.65,-.20])
fat=[(15700,14.5,h) for h in (5.8,8.7,9.7)]
extra=[(5000,a,b) for a,b in [(1,1),(2,2),(5,5),(10,10),(20,20),(30,30)]]
hold=[(8000,2,5),(11400,5,10),(10000,10,20)]

def basis(z):
    return np.array([np.ones_like(z),np.exp(-z/2),np.exp(-z/10)])

def forward(links,p):
    ans=[]; minima=[]
    for d,a,b in links:
        x=np.linspace(0,1,121); q=K*(1+p[0]); z=a+(b-a)*x+.5*q*d*d*x*(x-1)
        v=b-a+q*d*d*(x-.5)
        sol=solve_bvp(lambda x,y: np.vstack([y[1],d*d*K*(1+p@basis(y[0]))]),lambda ya,yb: np.array([ya[0]-a,yb[0]-b]),x,np.vstack([z,v]),tol=1e-9,max_nodes=4000)
        if not sol.success: raise RuntimeError(sol.message)
        mn=sol.sol(np.linspace(0,1,1001))[0].min()
        ans.append(sol.y[1,0]/d*1e6); minima.append(mn)
    return np.array(ans),np.array(minima)

def jac(links,p):
    delta=1e-4
    return np.column_stack([(forward(links,p+delta*e)[0]-forward(links,p-delta*e)[0])/(2*delta) for e in np.eye(3)])

def main():
    rng=np.random.default_rng(37); rows=[]
    for label,links in [('FATMOSE_three',fat),('low_and_high_six',extra),('combined_nine',fat+extra)]:
        y,mn=forward(links,truth); J=jac(links,truth); s=np.linalg.svd(J,compute_uv=False); cov=np.linalg.inv(J.T@J); std=np.sqrt(np.diag(cov));
        # local linear reconstruction only: verify Monte Carlo against analytical covariance
        noise=rng.normal(size=(40000,len(links))); errs=noise@np.linalg.pinv(J).T; mc=errs.std(axis=0)
        assert np.max(abs(mc/std-1))<.02
        fit=least_squares(lambda p:forward(links,p)[0]-y,base,bounds=([-1,-2,-2],[1,2,2]),xtol=1e-10,gtol=1e-9,ftol=1e-10)
        assert np.max(abs(fit.x-truth))<1e-5
        hold_y,_=forward(hold,truth)
        # construct a profile along least observable direction, 0.5 in normalized gradient parameters
        _,_,V=np.linalg.svd(J,full_matrices=False); alt=truth+.5*V[-1]; y_alt,m_alt=forward(links,alt); h_alt,m_hold=forward(hold,alt)
        print(label,'angles',y,'clearance',mn,'singular',s,'std',std,'MC',mc,'fit',fit.x,'alt',alt,'fit RMS',np.sqrt(np.mean((y_alt-y)**2)),'hold RMS',np.sqrt(np.mean((h_alt-hold_y)**2)))
        assert min(mn.min(),m_alt.min(),m_hold.min())>0
        rows.append(dict(configuration=label,links=len(links),condition=s[0]/s[-1],smin_urad=s[-1],std_background=std[0],std_shallow=std[1],std_deep=std[2],mc_background=mc[0],mc_shallow=mc[1],mc_deep=mc[2],alt_background=alt[0],alt_shallow=alt[1],alt_deep=alt[2],alt_fit_rms_urad=np.sqrt(np.mean((y_alt-y)**2)),alt_holdout_rms_urad=np.sqrt(np.mean((h_alt-hold_y)**2)),min_clearance_m=mn.min()))
    # exact constant-gradient control
    p=np.array([-.15,0,0]); y,_=forward(fat,p); expected=np.array([((b-a)/d-K*(1+p[0])*d/2)*1e6 for d,a,b in fat]); assert np.max(abs(y-expected))<1e-8
    # measured slope range from FATMOSE fig9 textual description; residual at fixed geometry
    print('field residual slope G/K per kelvin',-2*60e-6/15700/K,-2*50e-6/15700/K)
    with Path(__file__).with_name('horizon_atmospheric_residual_results.csv').open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=rows[0]);w.writeheader();w.writerows(rows)
if __name__=='__main__':main()
