"""Conditional reanalysis of SAPPHIRE Fig 7 and 9 (de Jong/Fritz 2007).
DOI 10.1117/12.730396. Broad visual plot-read intervals, not raw data.
Temperature and vapour-gradient bounds are illustrative path-wide hypotheses,
not established by the single buoy. Local paraxial, ideal dry gas + vapour correction.
"""
import csv, math
from pathlib import Path
D=16200.; H=7.5; K=1/6371000.; T=298.15; g=9.80665; Rd=287.05
N=277.838e-6*288.15/T; c=N/T; hydro=g/Rd
# approximate fixed-pressure vapour correction at 550 nm, near room temperature
v=3.7e-10 # magnitude dn/de in Pa^-1
# 2006-06-21 18:00 to 2006-06-22 00:00 local, deliberately broad plot estimates
sources=[(30.9,.45,.75),(13.9,-.7,-.35),(5.5,-1.15,-.75)]
rows=[]
for h,a,b in sources:
    qlo=2*((h-H)/D-b*1e-3)/D; qhi=2*((h-H)/D-a*1e-3)/D
    tl=-qhi/c-hydro; th=-qlo/c-hydro
    for vap in [0,100,300]:
        # conditional pathwise T' interval 0 to +0.1 K/m
        glo=-c*(.1+hydro)-v*vap; ghi=-c*hydro+v*vap
        klo=qlo-ghi; khi=qhi-glo
        needed=(qlo+c*hydro)/v
        rows.append(dict(height_m=h,angle_lo_mrad=a,angle_hi_mrad=b,Qlo_m_inv=qlo,Qhi_m_inv=qhi,flat_dry_lapse_lo_K_m=tl,flat_dry_lapse_hi_K_m=th,assumed_vapor_pressure_gradient_abs_Pa_m=vap,conditional_Klo_over_ref=klo/K,conditional_Khi_over_ref=khi/K,minimum_drying_gradient_for_flat_if_T_nonnegative_Pa_m=needed))
        print(h,vap,'Q/K',qlo/K,qhi/K,'flat Tprime',tl,th,'K/Kref',klo/K,khi/K,'drying',needed)
    # test forward inverse identity
    for q in (qlo,qhi):
        alpha=(h-H)/D-q*D/2
        assert abs(2*((h-H)/D-alpha)/D-q)<1e-20
out=Path(__file__).with_name('horizon_sapphire_field_bounds.csv')
with out.open('w',newline='') as f:
    w=csv.DictWriter(f,fieldnames=rows[0]);w.writeheader();w.writerows(rows)
print('reference geometry shift mrad',K*D/2*1000,'temperature-equivalent shift',K/c,'N',N)
print('3 inverse checks (2 endpoints each) passed')
