# Research report — December 2026

This is a text-accessible edition of the original ten-page research report. Page text and tables are retained; photographs and charts from the PDF are not reproduced here. For a less technical introduction, see the [main README](README.md). For the original computational files, see the [experiment index](research/README.md).

## 1. Overview

```text
  DECEMBER 2026 / CONSOLIDATED RESEARCH RECORD




  The Maritime Horizon:
  Observation, Geometry
  and Optical Uncertainty
  A synthesis of 37 investigation stages, numerical experiments,
  field-literature comparisons and computational implications.

  Central question. When a distant vessel disappears from the bottom upward, or becomes
  recognizable again under magnification or a change in observation height, what can that
  observation establish about the physical environment?

  Central conclusion. The appearance of a horizon is not identical to the geometric horizon.
  Optical observations can be non-unique; refraction and extinction must be considered.
  Independent geodetic and inertial evidence supports a curved Earth. The original footage
  cannot be uniquely reconstructed with the available measurements.

   Preserved work                                             Compilation audit

   33 Python source scripts                                   10 selected scripts rerun successfully

   31 CSV files / 927 data records                            All 10 regenerated CSVs byte-identical

   1 text result, 2 original plots                            Numerical evidence, not field measurements

   4 supplied videos and 14 still images                      Original media preserved separately

  Scope: research compilation, not a peer-reviewed publication or claim of new physical laws. The early stages are
  grouped by subject because an exact one-to-one stage numbering is not fully recoverable. All recoverable
  computational artifacts are indexed in the companion evidence package.

  Report map: 2 — Questions and footage; 3–4 — Mathematical framework; 5–7 — Experiment register; 8 — Field
  evidence; 9 — Observability and conclusions; 10 — Reproduction, limitations and references.
```

## 2. Questions that drove the investigation

```text
  RESEARCH COMPILATION / 02


  Questions that drove the
  investigation
  The original inquiry challenged an inference, not the independently established shape of Earth.
  It asked whether hull disappearance and apparent recovery alone distinguish obstruction from
  optical concealment. The working examples included ship footage, a red fishing vessel and
  reported Seabourn Odyssey ranges of 9 and 11.4 km. The nominal 1 m camera height and 33
  m ship height were estimates, not independently surveyed inputs.




  Figure 1. Preserved zoom sequence from supplied footage. It illustrates changing apparent visibility; the sequence
  does not measure refraction, clearance, or the actual submerged/hidden portion of the vessel.

  Questions: Can a shallow atmospheric layer conceal lower portions first? Can refraction
  redirect recognizable images? Does increasing magnification recover light already present or
  restore a blocked ray? Can polarization, wavelength, coherence or timing distinguish paths?
  What independent observations are needed to reject a competing explanation?
  Evidence missing: synchronized ranges and heights, calibrated camera optics, sea state and tide, atmospheric
  profiles throughout the path, aerosol extinction and calibrated image contrast.
```

## 3. The mathematical core

```text
  RESEARCH COMPILATION / 03


  The mathematical core
  Conventions: positive surface curvature K and upward ray curvature G; z is height relative to the surface; d is path
  distance.

  Geometry is not the same as hidden height
  Tangent drop: D = R − √(R² − x²) ≈ x²/(2R).

  Approximate geometric hidden height: H = max(0, d − √(2Rhₒ))²/(2R).

  The familiar eight inches per mile squared is a small-distance tangent-drop approximation, not
  a general prediction of the portion of a ship hidden from a raised observer. At 11.4 km and 1 m
  observer height, the straight-ray curved control produces about 4.812 m of hidden height.

  Combined optical curvature and non-uniqueness
  z″ = K + G(x,z), with G ≈ ∂z ln(n).

  For constant q = K + G: z(d) = hₒ + αd + qd²/2.

  K → K − δ; G → G + δ preserves q and the modeled ray.

  For example, normalized pairs (K,G) = (1,−0.13) and (0,+0.87) produce the same q. This is a
  structural ambiguity in the reduced model, not evidence that the atmosphere actually has the
  gradient required by the planar case. The transformation cannot be assumed valid for general
  three-dimensional paths or arbitrary real atmospheres.

  Exact two-dimensional optical equivalence
  y = R ln(1 + z/R); ds² = exp(2y/R)(dx² + dy²).

  Equivalent planar optical index: ñ(y) = n(z(y)) exp(y/R).

  With consistently transformed boundary conditions, the 2D optical path and scalar Helmholtz
  formulation admit a conformal equivalence. Physical heights and transverse 3D metrics do not
  remain equivalent. The wavefront study tested this distinction; the remaining transverse signal
  was small compared with assumed turbulence.

  A bounded inverse rather than a best fit
  K = 2(hₜ − hₒ − dα)/d² − Ḡ, where Ḡ = (2/d²) ∫₀ᵈ(d−x)G dx.

  A bounded independent atmospheric contribution gives a bounded curvature interval. Without
  justified atmospheric bounds, the numerical interval is only conditional.
```

## 4. Light, information and computation

```text
  RESEARCH COMPILATION / 04


  Light, information and computation
  Propagation and image formation
  Transmission T = exp(−∫ β ds); Lout = T Lin + S.

  Refraction changes the path; absorption and scattering change its intensity. Path radiance can
  reduce contrast. Aperture diffraction, turbulence and detector noise further restrict
  recoverable image detail. Zoom does not restore information that never arrives. A redirected
  ray can nevertheless carry image information.

  H(f) = Hinstrument(f) Hturbulence(f) [Td + Ts Hscatter(f)].

  This locally shift-invariant incoherent model illustrates that detecting photons is not equivalent
  to resolving a structure. It is not a universal imaging equation.

  Independent observations
  Qλ = K + Aλ Gdry + Bλ Gwet; y = Mx + ε.

  Ciddor dispersion supplies wavelength-dependent coefficients [3]. Singular-value
  decomposition tests rank and conditioning. Repeated measurements improve noise but not
  rank. Bias and uncertain calibration must be treated as unknowns, not silently omitted.

  Reciprocal angles: −(αA + αB)/d = K + (1/d)∫ G dx.

  The sum removes endpoint height difference; the difference constrains the odd spatial
  moment of the gradient if endpoint height difference is known. Independent normal orientation
  provides a separate constraint.

  Engine-facing result: composable path operators
  P = (l,a,b,t,s): (z,v,L) → (z + lv + b, v + a, tL + s).

  P₂ ∘ P₁ = (l₁+l₂, a₁+a₂, b₁+b₂+l₂a₁, t₂t₁, t₂s₁+s₂).

  The associative composition is exact in ideal arithmetic for the specified affine segment model.
  Interior clearance must still be tested; the endpoints alone cannot certify that a ray missed the
  surface. Nonlinear ray-dependent fields require a different representation or a fixed valid path.
  The earlier conversation recorded Lab PR #59 for review; this compilation did not reopen or
  modify the repository.
```

## 5. Experiment register: foundations

```text
  RESEARCH COMPILATION / 05


  Experiment register • foundations
  Stages 1–14 are grouped thematically. File stems refer to horizon_.py; associated original outputs are in the
  evidence archive. All experiments below are computational unless explicitly described otherwise.

   Question / experiment          Finding and boundary                                               Source stem(s)

   1–4: Footage and               Zoom sequence, apparent masking, tangent-drop vs                   Media; raytrace
   geometric controls             hidden-height distinction; no calibrated optical
                                  reconstruction.

   5–7: Thermal ray tracing,      At 11.4 km: 3.688 m cutoff with background curved                  raytrace;
   image mapping, inverse         refraction; planar +1 K yields 8.635 m. Matched +0.4092 K          image_mapping;
   fit                            profile yields ~3.688 m. Synthetic only.                           inverse

   8–10: Coupled radiance,        Matched cutoffs diverge in angles and contrast; changing           coupled;
   perturbations, spatial         anomaly by −0.1 K shifts modeled cutoff to 2.473 m. Patch          sensitivity; spatial
   patches                        location matters.

   11–12: Multispectral and       Dispersion weakly separates dry and wet refractivity;              multispectral;
   joint humidity inverse         independent vapor measurement can greatly improve                  joint_reconstruction
                                  conditioning.

   13–14: Wave optics and         Mie, Fresnel and turbulence models distinguish loss of             wave_optics;
   radiance                       contrast from blocked direct rays. Uniform haze over a plane       radiance
                                  generates a gradual contrast transition.

   15: Blind reconstruction       Dense independent atmospheric sampling reduces error; a            blind_reconstructio
                                  +0.2 Kref systematic gradient bias yields ~20% curvature           n
                                  bias.

   16: Optical tomography         12×6 atmospheric cells plus K; 11,232 paths still retain a         tomography
                                  curvature/gradient null direction absent an anchor.

   17: Time of flight             Phase/group dispersion can break a first-order degeneracy;         time_of_flight
                                  picosecond differential signals require stringent calibration.

   18: Wavefront test             Exact 2D conformal comparison; transverse 3D differences           wavefront
                                  survive, but modeled turbulence obscures them.

  No early-stage record constitutes a controlled observation of a flat alternative in the real world. Reference curved
  and planar environments were intentionally constructed to test distinguishability.
```

## 6. Experiment register: physical mechanisms

```text
  RESEARCH COMPILATION / 06


  Experiment register • physical
  mechanisms
   Stage / question            Finding and boundary                                             Source stem

   19: Hydrostatic             Matching planar refractivity can require ~−0.16 K/m dry          admissibility
   admissibility               lapse rates near surface, much steeper than dry adiabatic.
                               Forced shallow layers not categorically ruled out.

   20: Marine boundary layer   Simplified Monin–Obukhov model: at +5 K sea-air and 10           boundary_layer
                               m/s wind, cutoff 10.325 m planar vs 18.052 m curved.
                               Assumed profiles, not measured conditions.

   21: Condensation            Moist mixing conserves enthalpy and total water; peak 11.83      moisture
                               mg/m³ at 2.97 m for saturated air and +5 K water.
                               Prescribed mixing, not a fog forecast.

   22: Sea spray               Settling/diffusion model predicts stronger near-surface          spray_transport
                               extinction for larger particles; abundance needed for the
                               effect is not independently predicted.

   23: FATMOSE benchmark       At zero air-sea temperature difference published fitted angle    fatmose_benchmar
   & affine transfer           −1.386 mrad; planar constant dry lapse −0.169 K/m vs             k
                               curved −0.00632 K/m. Model-curve comparison, not raw
                               data.

   24: Measured-profile        Published power-law forms compared across target heights;        fatmose_profiles
   forms                       additional near-surface branches are numerically uncertain.

   25: Focusing                Ray sensitivity J measures image gain. Example low source,       focusing
                               curved power-law model: vertical gain 1.88, transmission
                               4.82%. Gain is not sharpness.

   26: Information recovery    Known-template classifier distinguishes weak nonzero             information_recove
                               signals with more independent frames; zero transfer stays at     ry
                               chance.

   27: Modulated detection     On/off Poisson detection can identify a weak signal; identical   modulated_detectio
                               indirect and direct signal counts cannot establish its path.     n

   28: Polarization            Grazing scattering ~0.0383°; Rayleigh opposite-circular          polarization
                               fraction 1.25×10⁻¹⁴. Polarization can survive indirect
                               propagation.

   29: Spatial scattering      25 μm droplet screen gives ~36 m central half-energy width;      scattered_image
                               fine detail suppressed. Absolute scattered brightness not
                               computed.
```

## 7. Experiment register: inverse reconstruction

```text
  RESEARCH COMPILATION / 07


  Experiment register • inverse
  reconstruction
   Stage / question               Finding and boundary                                              Source stem

   30: Spectral holdout           RGB inverse condition ~97,694; 1 μrad noise gives ~440%           spectral_holdout
                                  curvature uncertainty. Six bands ~74.84%; vapor anchor
                                  improves result.

   31: Spatial coherence          Narrow-vs-diffuse mixture distinguishable when halo is            coherence
                                  broad. A 1 μrad halo can mimic a point component.
                                  Coherence and angular intensity can be Fourier-equivalent
                                  under stated assumptions.

   32: Joint observability        255 subsets of eight measurements. Best three: IR angle,          joint_observability
                                  differential delay and vapor constraint, 1.973% modeled
                                  uncertainty. Calibration bias survives holdout test.

   33: Feasible bounds            At ±1 μrad, six bands alone permit zero; with a vapor             feasible_bounds
                                  constraint they can exclude zero in synthetic tests. Actual
                                  atmospheric bounds remain unverified.

   34: SAPPHIRE comparison        Published positive buoy temperature gradients conflict with       sapphire_field_bou
                                  required negative planar dry lapse for selected angle             nds
                                  intervals. Single buoy cannot constrain entire path.

   35: Reciprocal verticals       Two reciprocal observations have rank 2 for four unknowns.        reciprocal_verticals
                                  Independent vertical rotation breaks
                                  geometry/mean-gradient degeneracy.

   36: Inertial geometry          Reanalysis of eight published inclinations; four-orientation      inertial_geometry
                                  synthetic bias cancellation; independent physical vertical
                                  evidence supports curved equilibrium surface.

   37: Atmospheric residual       Holding geometry fixed, varied-height paths reduce                atmospheric_residu
                                  shallow-layer uncertainty from 86.38% to 0.579% in a              al
                                  3-coefficient model. Near-surface sampling is decisive.




  Figure 2. Recreated directly from the archived stage 37 CSV. Errors are local synthetic uncertainties, not an
  atmospheric measurement.
```

## 8. What the physical evidence supports

```text
  RESEARCH COMPILATION / 08


  What the physical evidence supports
  External evidence is distinguished from our reanalysis of it. The original instrument time series were not available in
  this compilation.

  FATMOSE, False Bay, South Africa [1]
  A 15.7 km maritime link, 14.5 m receiver and multiple source heights supplied actual
  observations of refraction and optical transmission. Our benchmark used the authors’ fitted
  curve, and later broad approximate angle ranges read from a published plot. Neither is a raw
  independently sampled dataset. The observed sensitivity of arrival angle to thermal conditions
  supports significant marine refraction.

  SAPPHIRE, Chesapeake Bay, June 2006 [2]
  A 16.2 km link and instrumented buoy supplied concurrent optical and atmospheric
  observations. Selected plot intervals yielded planar dry-air lapse requirements around −0.12 to
  −0.18 K/m. The buoy generally showed positive gradients during the chosen interval, an
  adverse result for a planar atmospheric-only explanation. The buoy’s limited horizontal and
  vertical coverage prevents unconditional reconstruction. Humidity and pressure were not fully
  constrained along all rays.

  Over-the-horizon scattering [4]
  Published maritime experiments show that indirect propagation via aerosols occurs. This
  establishes physical plausibility of scattered signals, not recovery of sharp hull imagery; our
  numerical models specifically separate those questions.

  Independent inertial observations [5]
  A stationary inertial-navigation study used gyroscopes and accelerometers at eight locations.
  The archived table of the geometric-method inclinations was reanalyzed. The inclination
  changes by 14.651° across the sampled locations; RMS disagreement with published reference
  inclinations is ~0.509 arcmin. These data are not explained by ordinary external atmospheric
  refraction. They reject parallel verticals with a common rotation axis. Equilibrium level surfaces
  are perpendicular to effective gravity, so the result independently supports curved level
  geometry. It is not our own measurement of Earth’s radius.
  Evidence weighting: physical observations and independent reference methods constrain what synthetic alternative
  atmospheres alone cannot. A degeneracy in one optical model is not a degeneracy in the complete empirical
  record.
```

## 9. Observability and conclusions

```text
  RESEARCH COMPILATION / 09


  Results that matter most




  Figure 3. Recreated from the archived stage 32 CSV. Conditional model uncertainty, assuming calibrated angular
  and timing measurements and atmospheric anchors. Logarithmic scale.

  A successful fit can still be wrong
  The stage 32 vapor-anchor bias test gave 4.51% curvature bias while holdout rejection
  remained near the nominal 5% rate (5.09% vs 4.99%). A validation set must contain
  measurements sensitive to the specific error being tested.

  Sampling matters more than simply adding precision
  Stage 37’s three high paths had limited shallow-layer sensitivity. Two synthetic profiles
  differed by 0.325 μrad RMS on fitted observations but 37.19 μrad on held-out paths. With six
  extra varied-height paths, shallow-layer uncertainty improved by ~149×. This is conditional on
  the selected atmosphere basis and noise assumptions.

  Objective disposition
  Supported: atmosphere changes maritime visibility; bottom-up disappearance alone does not
  uniquely identify all contributing mechanisms; recognizable light can follow refracted paths.
  Not supported: an atmospheric-only account of all evidence of Earth’s curvature.
  Unresolved: attribution of the original footage, and novelty of the proposed computational
  techniques. No new physical law was experimentally established.
  Broader implication: observable equivalence need not imply causal or physical equivalence. For the engine,
  reduced observable state may be useful only if future evolution and interventions preserve the distinctions that
  matter. This is a design hypothesis, not a demonstrated native optimization or a conclusion about the origin of life.
```

## 10. Reproducibility and next evidence

```text
  RESEARCH COMPILATION / 10


  Reproducibility and next evidence
  The companion ZIP contains original source, original output, selected rerun logs and a SHA-256 manifest. The four
  original videos are provided in a separate archive.

  Verification performed for this compilation
  Ten selected scripts ran in a separate working directory on the current Linux Python
  environment: FATMOSE benchmark, SAPPHIRE bounds, polarization, coherence, spectral
  holdout, joint observability, feasible bounds, reciprocal verticals, inertial geometry and
  atmospheric residual. All exited 0 and all ten generated CSVs matched the originals
  byte-for-byte. Remaining scripts are preserved but not rerun for this compilation. Prior
  numerical controls are not new field validation.
  Runtime: Python 3.13.5; NumPy 2.3.5, SciPy 1.17.0, Numba 0.65.1, mpmath 1.3.0, Matplotlib 3.10.8. Some original
  scripts assume absolute /mnt/data paths or emit relative-path output; use a disposable copy and inspect paths first.
  The original CSVs are preserved unchanged. No native Windows/C++ performance qualification was performed.

  What would advance the research
  Measure simultaneously: calibrated elevations and ranges, reciprocal arrival angles,
  independent local normals, near-water temperature/humidity/pressure at multiple heights and
  locations, extinction, sea state and calibrated image contrast. Pre-register permissible
  atmospheric bounds and hold out different observation heights and distances. Report failures
  and uncertainty rather than adjusting conditions until a preferred answer fits.

  Key external literature (selected)
  [1] de Jong et al. (2013). Validation of atmospheric propagation models in littoral waters. Optical Engineering 52,
  046002. https://doi.org/10.1117/1.OE.52.4.046002

  [2] de Jong & Fritz (2007). Refraction measurements and modeling over the Chesapeake Bay during the NATO
  (TG-51) SAPPHIRE trials, June 2006. https://doi.org/10.1117/12.730396

  [3] Ciddor (1996). Refractive index of air: new equations for the visible and near infrared. Applied Optics 35,
  1566–1573. https://doi.org/10.1364/AO.35.001566

  [4] Over-the-horizon optical propagation in a maritime environment (1980). Applied Optics 19, 11–30.
  https://doi.org/10.1364/AO.19.000011

  [5] Latitude Determination and Error Analysis for Stationary SINS in Unknow-Position Condition (2020). Sensors 20,
  2558. https://doi.org/10.3390/s20092558

  [6] NIST Engineering Metrology Toolbox: Index of Refraction of Air.
  https://emtoolbox.nist.gov/Wavelength/Abstract.asp

  Bibliography is a selected anchor set, not an exhaustive reproduction of every source considered across all 37
  stages.
```
