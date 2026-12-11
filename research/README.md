# Experiment index

Start with the [main explanation](../README.md) or the [full report](../REPORT.md). These are the original computational files, not newly collected field measurements. The table links each question to its script and available archived output.

| Question | Source | Archived output |
| --- | --- | --- |
| Hydrostatic admissibility of atmospheric alternatives | [Python](horizon_admissibility.py) | [Data](horizon_admissibility_results.csv) |
| Atmospheric recovery using known geometry and different observing heights | [Python](horizon_atmospheric_residual.py) | [Data](horizon_atmospheric_residual_results.csv) |
| Reconstruction with atmospheric bias and sampling uncertainty | [Python](horizon_blind_reconstruction.py) | [Data](horizon_blind_reconstruction_results.csv) |
| Marine temperature and wind controls; planar and curved cutoffs | [Python](horizon_boundary_layer.py) | [Data](horizon_boundary_layer_results.csv) |
| Whether narrow and diffuse signals can be distinguished | [Python](horizon_coherence.py) | [Data](horizon_coherence_results.csv) |
| Coupled ray propagation and visibility | [Python](horizon_coupled.py) | [Data](horizon_coupled_results.csv) |
| Comparison with the published FATMOSE fitted curve | [Python](horizon_fatmose_benchmark.py) | [Data](horizon_fatmose_benchmark.csv) |
| Published atmospheric profile forms | [Python](horizon_fatmose_profiles.py) | [Data](horizon_fatmose_profiles_results.txt) |
| Conditional curvature intervals under bounded atmospheric uncertainty | [Python](horizon_feasible_bounds.py) | [Data](horizon_feasible_bounds_results.csv) |
| Ray sensitivity and apparent magnification | [Python](horizon_focusing.py) | [Data](horizon_focusing_results.csv) |
| Apparent image angle and height mapping | [Python](horizon_image_mapping.py) | [Data](horizon_image_mapping.csv) |
| Published inertial inclinations and synthetic bias cancellation | [Python](horizon_inertial_geometry.py) | [Data](horizon_inertial_geometry_results.csv) |
| Noisy template recovery and the zero-information control | [Python](horizon_information_recovery.py) | [Data](horizon_information_recovery_results.csv) |
| Optically equivalent parameter combinations | [Python](horizon_inverse.py) | [Data](horizon_inverse_results.csv) |
| Measurement redundancy, calibration and observability | [Python](horizon_joint_observability.py) | [Data](horizon_joint_observability_results.csv) |
| Joint multispectral reconstruction | [Python](horizon_joint_reconstruction.py) | [Data](horizon_joint_results.csv) |
| Signal detection versus path identification | [Python](horizon_modulated_detection.py) | [Data](horizon_modulated_detection_results.csv) |
| Condensation and humid-air mixing | [Python](horizon_moisture.py) | [Data](horizon_moisture_results.csv) |
| Wavelength dependence of dry and wet refraction | [Python](horizon_multispectral.py) | See script / report |
| Polarization retention and scattering | [Python](horizon_polarization.py) | [Data](horizon_polarization_results.csv) |
| Transmission and contrast at different heights | [Python](horizon_radiance.py) | [Data](horizon_radiance_results.csv) |
| Ray trajectories and geometric versus optical cutoff | [Python](horizon_raytrace.py) | [Data](horizon_raytrace_results.csv) |
| Reciprocal sightlines and independent vertical constraints | [Python](horizon_reciprocal_verticals.py) | [Data](horizon_reciprocal_verticals_results.csv) |
| Approximate SAPPHIRE field bounds and adverse cases | [Python](horizon_sapphire_field_bounds.py) | [Data](horizon_sapphire_field_bounds.csv) |
| Spatial blur of scattered light | [Python](horizon_scattered_image.py) | [Data](horizon_scattered_image_results.csv) |
| Sensitivity to atmospheric changes | [Python](horizon_sensitivity.py) | [Data](horizon_sensitivity_results.csv) |
| Nonuniform atmospheric patches | [Python](horizon_spatial.py) | [Data](horizon_spatial_results.csv) |
| Wavelength holdout and inverse conditioning | [Python](horizon_spectral_holdout.py) | [Data](horizon_spectral_holdout_results.csv) |
| Settling and diffusion of marine aerosols | [Python](horizon_spray_transport.py) | [Data](horizon_spray_transport_results.csv) |
| Timing and dispersion | [Python](horizon_time_of_flight.py) | [Data](horizon_time_of_flight_results.csv) |
| Optical tomography and unresolved parameter directions | [Python](horizon_tomography.py) | [Data](horizon_tomography_results.csv) |
| Diffraction, scattering and turbulence | [Python](horizon_wave_optics.py) | [Data](horizon_wave_optics_results.csv) |
| Two-dimensional optical equivalence and transverse differences | [Python](horizon_wavefront.py) | [Data](horizon_wavefront_results.csv) |

## Reproduction

The scripts are preserved byte for byte. Some write to absolute `/mnt/data` paths; review the paths before running on another machine. Use a disposable working copy and the [pinned dependencies](../requirements.txt). Ten selected scripts were rerun during the report compilation, and their resulting CSVs matched the archived originals. This is a computational repeatability check, not an independent field validation. See the [original blob hashes](../ORIGINAL_TEXT_BLOB_SHA1.txt) and [archive status](../ARCHIVE_STATUS.md).
