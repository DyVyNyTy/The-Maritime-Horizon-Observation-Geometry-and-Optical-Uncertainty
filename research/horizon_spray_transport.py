"""Synthetic neutral steady-state sea-spray optical sensitivity, not a field-data fit."""
import csv, math
from pathlib import Path
D=11.4; BG=.05; KAPPA=.4; CD=.0012; RHO=1000.; G=9.81; MU=1.81e-5

def path_factor(h,p):
    if h==1: return 1.
    if abs(p-1)<1e-10: return math.log(h)/(h-1)
    return math.expm1((1-p)*math.log(h))/((1-p)*(h-1))

def case(wind,r):
    v=2*RHO*G*(r*1e-6)**2/(9*MU)
    p=v/(KAPPA*math.sqrt(CD)*wind)
    a=path_factor(30,p)
    b=math.log(5)/(D*(1-a))
    t1=math.exp(-D*(BG+b)); t30=math.exp(-D*(BG+b*a))
    lo=max(0,-math.log(.05)/D-BG); hi=(-math.log(.25)/D-BG)/a
    return dict(wind_m_s=wind,radius_um=r,settling_m_s=v,exponent=p,upper_path_factor=a,extra_extinction_1m_km_inv=b,water_equivalent_mass_1m_mg_m3=b*r/1.5,transmission_1m=t1,transmission_30m=t30,min_extra_extinction_for_5pct=lo,max_extra_extinction_for_25pct=hi,thresholds_feasible=lo<=hi)

if __name__=='__main__':
    assert abs(path_factor(30,0)-1)<1e-12
    assert abs(path_factor(30,1)-math.log(30)/29)<1e-12
    rows=[case(w,r) for w in [2,5,10] for r in [1,5,10,25]]
    for row in rows:
        # Verify closed-form integral against a numerical midpoint quadrature.
        p=row['exponent']; n=100000
        numerical=sum((1+29*(i+.5)/n)**(-p) for i in range(n))/n
        assert abs(numerical-row['upper_path_factor'])<1e-7
        assert math.isclose(D*row['extra_extinction_1m_km_inv']*(1-row['upper_path_factor']),math.log(5),rel_tol=1e-12)
    output=Path(__file__).with_name('horizon_spray_transport_results.csv')
    with output.open('w',newline='') as f:
        writer=csv.DictWriter(f,fieldnames=rows[0].keys());writer.writeheader();writer.writerows(rows)
    print(f'{len(rows)} cases; analytical/numerical checks passed; {sum(r["thresholds_feasible"] for r in rows)} meet both thresholds for some concentration')
    for r in rows:
        if r['wind_m_s']==5: print(r)
