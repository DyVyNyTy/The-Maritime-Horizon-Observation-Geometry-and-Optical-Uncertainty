# The Maritime Horizon: Observation, Geometry and Optical Uncertainty

I'm sure most people won't care, but I care. I wanted to look into something many of us were taught as a straightforward explanation of what we observe.

I'm not disputing Earth's curvature or advocating for flat Earth. I'm asking whether we actually understand what we are observing, and whether an observation, by itself, establishes what we assume it does.

If you watch a ship move away across water and its hull disappears before the upper decks, is that alone enough to tell you exactly why it disappeared? What changes when you zoom in, raise the camera or observe on a different day?

That question led to 37 stages of investigation, with 33 Python scripts and 31 numerical datasets preserved in the original research archive. 

## A few things we found

**The lower part of an object can disappear first even when the modeled water surface is flat.**

We placed a simulated observer one meter above water, looking at an object 11.4 kilometers away. We deliberately removed surface curvature to isolate the atmosphere. In an illustrative marine boundary-layer model, at a wind speed of 5 m/s, the lowest point reachable by the modeled unobstructed rays changed from about 0.05 m with equal water and reference air temperatures to 2.93 m with water 1°C warmer, and 6.43 m with water 3°C warmer. The reference air temperature was 15°C at 10 m elevation.

The surface never changed. The modeled path of the light did. These are simulated cutoffs, not measurements of a real ship, and the numerical search uses a near-water clearance floor.

**The bottom can also be harder to see without being physically blocked.**

In a separate flat-surface attenuation calculation, approximately 5% of the direct light from a point 1 m above the water reached the observer, compared with about 28% from a point 30 m above it. We prescribed greater extinction near the water. This illustrates how contrast can be lost preferentially at the bottom; it does not establish the extinction of any particular real atmosphere.

**Different conditions can produce the same optical result.**

In a simplified ray model, surface curvature and atmospheric bending contribute to the same measurable quantity. Different combinations can reproduce identical relative ray paths. That is a mathematical ambiguity, not evidence that both sets of conditions are equally likely in nature.

**Zoom is not the same thing as removing an obstruction.**

Magnification can reveal details when image-bearing light is already reaching the camera but is too small or faint to distinguish. It cannot restore a direct ray blocked by the surface. Refraction may redirect recognizable images; diffuse scattering generally degrades fine detail.

## Other researchers have studied these same effects

- [Andrew T. Young — Mirages and Green Flashes (San Diego State University)](https://aty.sdsu.edu/mirages/mirintro.html): diagrams show an inferior mirage in which the lower parts of a receding object progressively disappear.
- [Eberhard Tränkle — Simulation of inferior mirages observed at the Halligen Sea (1998)](https://opg.optica.org/ao/abstract.cfm?uri=ao-37-9-1495): photographs of maritime mirages and numerical refraction calculations using a locally flat surface. This supports our method of isolating atmospheric effects, not a global flat-Earth model.
- [Robert G. Greenler — Laboratory simulation of inferior and superior mirages (1987)](https://doi.org/10.1364/JOSAA.4.000589): a physical laboratory demonstration of mirage effects using a heated plate.
- [FATMOSE — Validation of atmospheric propagation models in littoral waters (2013)](https://doi.org/10.1117/1.OE.52.4.046002): long-distance optical and meteorological observations across False Bay. Relevant to our calculations of how temperature changes affect observed angles and visibility.
- [SAPPHIRE — Refraction measurements and modeling over Chesapeake Bay (2007)](https://doi.org/10.1117/12.730396): concurrent meteorological and optical observations, and comparisons of atmospheric models with measured arrival angles.
- [Andrew T. Young — Inferior mirages: an improved model (2015)](https://opg.optica.org/ao/abstract.cfm?uri=ao-54-4-B170): quantitative boundary-layer model for inferior mirages.

These publications support the physical mechanisms we investigated. They did not review or independently reproduce our exact numerical results.

## What this does not establish

We did not determine the actual cause of disappearance in the original ship footage. We lack calibrated camera and vessel elevations, synchronized distances, sea state and temperature/humidity/extinction measurements throughout the optical path.

We also examined evidence unfavorable to a planar interpretation. For example, [published inertial latitude measurements](https://doi.org/10.3390/s20092558) use gyroscopes and accelerometers rather than distant maritime images. They support changing local vertical directions consistent with Earth's curved level surface. Optical ambiguity in a photograph does not invalidate independent evidence for Earth's geometry.

I'm not claiming that we discovered a new physical law. Much of the physics is established. The point is that an observation and a complete explanation of that observation are not necessarily the same thing.

## The research record

The original archive contains source code, simulated results, field-literature comparisons, adverse results and verification logs. Ten selected scripts were rerun during compilation and their outputs matched the archived CSVs byte for byte. The other scripts were preserved without a fresh rerun. Some original scripts use absolute `/mnt/data` paths; inspect those paths and run in a disposable copy.

The [source notes](SOURCES.md) explain how the published literature connects to the work. All 33 original Python scripts, 31 CSV datasets and the original text result are available here, with matching archived blob hashes.

- [Read the full research report (text edition)](REPORT.md)
- [Find an experiment and its data](research/README.md)
- [Check original file hashes and archive status](ARCHIVE_STATUS.md)

I'm interested in constructive criticism, independent replication and further investigation, not defending a predetermined conclusion.

How much of what we observe do we actually understand, and how much of what we believe is an interpretation of those observations?
