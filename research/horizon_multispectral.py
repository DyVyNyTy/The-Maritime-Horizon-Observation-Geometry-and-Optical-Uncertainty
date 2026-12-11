"""Synthetic paraxial constant-gradient sensitivity analysis, not a field measurement.
Requires NumPy. Ciddor (1996) standard component dispersion coefficients.
"""
import numpy as np
R = 6_371_000.0  # reference for reporting only; not used in fitting model form
D = 11_400.0
W = np.array([450., 550., 650., 850., 1550.])
s = (1000/W)**2
na = 1e-8*(5792105/(238.0185-s)+167917/(57.362-s))
nv = 1e-8*1.022*(295.235+2.6422*s-0.032380*s**2+0.004028*s**3)
A, B = na/na[1], nv/nv[1]
# Unknown vector: [surface curvature, dry-air refractivity gradient, vapor gradient]
# All three have units m^-1; q is inferred from known endpoint heights and launch angle.
print('Wavelength nm, dry-air refractivity, water-vapor refractivity, normalized dispersion A and B')
print(np.c_[W,na,nv,A,B])
print('Planar minus spherical observed target angle, matched at 550 nm, microradians:')
print(-(A-1)*D/(2*R)*1e6)
for ids, wet in [([0,4],False),([0,3,4],True),(list(range(5)),True),(list(range(5)),False)]:
    X=np.c_[np.ones(len(ids)),A[ids]]
    if wet: X=np.c_[X,B[ids]]
    inverse=np.linalg.pinv(X)
    weights=inverse[0]
    print('bands',W[ids], 'fit vapor:',wet, 'weights:',weights)
    print('1 sigma percentage of reference curvature for 0.1,1,5 microradian independent errors:', np.linalg.norm(weights)*2/D*1e-6*R*100*np.array([0.1,1,5]))
    if not wet: print('Unmodeled vapor leakage coefficient:',weights@B[ids])
    for actual in [0.,1/R]:
        q=actual + A[ids]*(-0.13/R) + (B[ids]*0.03/R if wet else 0)
        print('exact synthetic curvature ratio, input/output:',actual*R,(inverse@q)[0]*R)
