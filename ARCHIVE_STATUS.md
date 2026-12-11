# Archive transfer status

The complete computational archive is on GitHub: 33 original Python scripts, 31 original CSV files and one original text result. All 65 files were transferred using matching Git blob SHA-1 hashes, listed in [ORIGINAL_TEXT_BLOB_SHA1.txt](ORIGINAL_TEXT_BLOB_SHA1.txt). No rounded spreadsheet extraction was substituted for original datasets.

The [report text](REPORT.md), [experiment index](research/README.md) and [source notes](SOURCES.md) are also published. The report text does not contain the original PDF graphics.

## Reproduction audit from the original compilation

The following ten scripts exited with code 0, and their regenerated CSV files matched the archived original bytes:

- [horizon_polarization.py](research/horizon_polarization.py)
- [horizon_sapphire_field_bounds.py](research/horizon_sapphire_field_bounds.py)
- [horizon_fatmose_benchmark.py](research/horizon_fatmose_benchmark.py)
- [horizon_reciprocal_verticals.py](research/horizon_reciprocal_verticals.py)
- [horizon_inertial_geometry.py](research/horizon_inertial_geometry.py)
- [horizon_joint_observability.py](research/horizon_joint_observability.py)
- [horizon_spectral_holdout.py](research/horizon_spectral_holdout.py)
- [horizon_feasible_bounds.py](research/horizon_feasible_bounds.py)
- [horizon_coherence.py](research/horizon_coherence.py)
- [horizon_atmospheric_residual.py](research/horizon_atmospheric_residual.py)

The remaining scripts were preserved without a fresh rerun. This audit is a repeatability check on simulated results, not an independent field validation.

## Original binary and media artifacts not yet published to this repository

- `Maritime_Horizon_Research_Report.pdf` (original illustrated report)
- `Maritime_Horizon_Evidence.zip` (full original evidence archive, including plots, stills, verification logs and regenerated output)
- `Maritime_Horizon_Original_Videos.zip` (four supplied videos and their hash manifest; not independently authenticated as original camera recordings)

The archives are preserved separately. Review rights to the source imagery before public redistribution. The videos should be distributed as release assets rather than ordinary Git files due to their size.
