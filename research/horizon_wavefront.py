"""Investigation 18: exact 2-D optical map, transverse phase and turbulence.
Requires mpmath. Cylindrical reference geometry, homogeneous phase index,
monochromatic scalar optics; not an Earth-shape measurement.
"""
import csv
from pathlib import Path
import mpmath as m
m.mp.dps=60
R=m.mpf(6371000); d=m.mpf(11400); n=m.mpf('1.000277838'); lam=m.mpf('550e-9'); r0=m.mpf('.02'); phi=d/R
rows=[]
for h0 in [5,10,20,30,50]:
    h=m.mpf(h0); r=R+h; b=r*m.cos(phi/2); ell=2*r*m.sin(phi/2); y=R*m.log(r/R)
    # Parameterize the physical chord by s, with radial distance sqrt(b^2+s^2).
    # The conformal map has differential scale a = radius/R.
    a=lambda s:m.sqrt(b*b+s*s)/R
    opl_c=n*ell
    opl_p=m.quad(lambda s:(n*a(s))/a(s),[-ell/2,ell/2])
    Jc=ell/n
    Jp=m.quad(lambda s:1/(n*a(s)**2),[-ell/2,ell/2])
    Jp_exact=R**2*phi/(n*b)
    assert abs(Jp-Jp_exact)<m.mpf('1e-45')
    assert abs(opl_c-opl_p)<m.mpf('1e-45')
    assert b>R
    Hc=1/Jc; Hp=1/Jp
    # Variational second derivative: min ∫n (du/ds)^2 ds, fixed transverse offset.
    for B0 in ['.01','.05','.1','.5','1','2','5']:
        B=m.mpf(B0)
        signal=(2*m.pi/lam)*(Hp-Hc)*B**2
        D=lambda rho: m.mpf('6.88')*(rho/r0)**(m.mpf(5)/3)
        noise=m.sqrt(4*D(B)-D(2*B))
        rows.append(dict(height_m=h,transformed_height_minus_physical_m=y-h,clearance_m=b-R,central_opl_m=opl_c,central_opl_difference_m=opl_p-opl_c,H_cyl_per_m=Hc,H_plane_per_m=Hp,H_difference_per_m=Hp-Hc,half_baseline_m=B,phase_second_difference_signal_rad=signal,turbulence_second_difference_rms_rad=noise,ideal_independent_samples_snr1=(noise/signal)**2))
path=Path(__file__).with_name('horizon_wavefront_results.csv')
with path.open('w',newline='') as f:
    w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows({k:m.nstr(v,22) for k,v in row.items()} for row in rows)
print(f'{len(rows)} cases; 5 exact central-path and 5 transverse quadrature checks passed. {path}')
