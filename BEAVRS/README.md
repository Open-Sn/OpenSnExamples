# BEAVRS · From a quarter core to individual fuel pins

**Five GPU transport calculations for the first cycle of a pressurized water reactor,
compared with continuous-energy OpenMC.**

![Stepped three-dimensional cutaway of the G8 fuel assembly and cross sections of its fuel, poison and guide sites](figures/g8.png)

*Figure 1. G8 contains 264 fuel pins and 16 fixed burnable poison rods. The rendering uses
the full OpenMC lattice and physical radii at an active-fuel elevation. Successive rows
are cut at different heights to expose the materials. The colors and exposed lengths
illustrate construction. Coolant, spacer grids and the rest of the axial stack are omitted.*

## Summary

How much does the multiplication factor change when a core slice intersects steel control
rod tips? Does a 24-group calculation that agrees with Monte Carlo still agree when its
energy grid is refined? These examples use two quarter-core slices and three full-height
assembly calculations to investigate both questions. All five solve for the fundamental
eigenmode with 70 energy groups, GPU sweeps and coarse mesh finite difference (CMFD)
acceleration on a Cartesian overlay.

- **All five default cases meet the 200 pcm target.** OpenSn predicts a lower
  multiplication factor than OpenMC in every case, by 135.80 to 165.12 pcm. The consistent
  sign and magnitude warrant attention even though each comparison passes.
- **The changes between related states agree more closely.** The rod-tip slice is
  222.38 pcm below the midplane in OpenSn and 225.49 pcm below it in OpenMC.
  In the isolated H8 assembly, moving bank D from 228 to 213 steps withdrawn reduces
  the eigenvalue by 41.91 and 52.26 pcm, respectively.
- **Group count alone is a poor predictor of accuracy.** The H8 calculation at
  228 steps differs from OpenMC by −139.30 pcm with 24 groups and −146.15 pcm with
  the default 70. A second 70-group grid that subdivides the 24 bands gives −265.64 pcm.
- **The poisoned assembly is sensitive to the discretization.** At fixed
  70-group boundaries, resolving the glass in eight radial layers, doubling the
  azimuthal count and using P2 scattering together reduce the G8 discrepancy from
  319.02 to 165.12 pcm.
- **Power depends on where you look.** The midplane pin powers differ by 0.782% RMS.
  In H8 the height-integrated pin powers differ by only 0.053% RMS, while the axial
  profile differs by 1.11% RMS over the shared intervals.

[Explore the midplane](figures/midplane.html) ·
[Explore H8 in 3D](figures/h8.html) ·
[Check the saved results](#checking-the-saved-results) ·
[Run the examples](#running-opensn)

Both viewers are self-contained HTML files. Download and open them locally in a
browser. Select an assembly on the midplane map or drag H8 to rotate it and move
the cut through the fuel. Each viewer lets you select a pin and switch between OpenSn
and OpenMC. The figures below also work in a Markdown reader.

## Contents

- [Problem description](#problem-description)
- [Nuclear data and energy groups](#nuclear-data-and-energy-groups)
- [Transport and acceleration](#transport-and-acceleration)
- [Comparison with continuous-energy OpenMC](#comparison-with-continuous-energy-openmc)
- [Spatial power distributions](#spatial-power-distributions)
- [Sensitivity to the discretization](#sensitivity-to-the-discretization)
- [Computational cost](#computational-cost)
- [Conclusions](#conclusions)
- [Reproducing the results](#reproducing-the-results)

## Problem description

The [MIT BEAVRS benchmark](https://github.com/mit-crpg/BEAVRS) describes a commercial
pressurized water reactor. The models here use fresh Cycle 1 fuel at hot zero power,
566.483 K and 975 ppm soluble boron. They retain the individual fuel pins, guide tubes
and absorbers of the [OpenMC benchmark model](https://github.com/mit-crpg/BEAVRS/tree/1ccae04dc3830a5977f08ed7f5f7e1e51ded0d22/models/openmc/beavrs).
Each comparison uses a continuous-energy calculation of the corresponding reduced
model. None of the five eigenvalues is a prediction of measured criticality for the
operating three-dimensional core.

| Input | OpenSn domain | Distinguishing feature | Transport cells | CMFD cells |
|---|---|---|---:|---:|
| [`mid`](reference/mid.xml) | 2D quarter core | 220–230 cm, water below the tips | 1,317,516 | 21,122 |
| [`tip`](reference/tip.xml) | 2D quarter core | 377–378 cm, bank D steel fittings | 1,317,516 | 21,122 |
| [`assembly228`](reference/assembly228.xml) | 3D quarter of H8 | 1.6% fuel, bank D at 228 steps | 453,464 | 7,047 |
| [`assembly213`](reference/assembly213.xml) | 3D quarter of H8 | Same fuel, bank D at 213 steps | 453,464 | 7,128 |
| [`g8`](reference/g8.xml) | 3D quarter of G8 | 2.4% fuel, 16 burnable poison rods | 480,753 | 7,290 |

The input links open the corresponding OpenMC geometry. All distances are in cm.
The [OpenSn driver](beavrs.py) selects a case and constructs the mesh, material map,
boundary conditions, energy groupsets, quadrature and CMFD overlay.

### Two elevations in the core

![Quarter-core material map at the rod-tip elevation and a magnified G8 quarter mesh with Cartesian CMFD grid](figures/geometry.png)

*Figure 2. The left panel shows the actual polygonal core mesh. White pin interiors
mark the bank D tips. The white outline at the origin locates H8 and its neighbor G8.
The right panel shows G8 in its own local coordinates. Thin dark edges bound transport
cells. The lighter Cartesian lines bound CMFD cells.*

The full transverse OpenMC model contains 193 assemblies. Its symmetric variant replaces
the instruments at 58 positions with empty guide tubes so the planes `x = 0` and
`y = 0` can reflect in OpenSn. At the outside, the vacuum boundary follows the first
surface encountered, either the square at 182.78094 cm from each centerline or the
vessel outer radius of 241.3 cm. The clipped corner in Figure 2 is the intersection
of these surfaces. The mesh includes the baffle, water, barrel, angular shield panels,
downcomer, liner and vessel wherever they lie inside this boundary.

OpenMC reflects the horizontal faces of each axially uniform slab. OpenSn solves the
equivalent two-dimensional problem with no axial leakage. Neither elevation intersects
a spacer grid. At 213 steps withdrawn, the bank D bottom fittings extend from 376.90909
to 378.77909 cm. The upper slice cuts stainless steel below the silver–indium–cadmium
absorber. The other banks start above 400 cm. Changing from `mid` to `tip` replaces
water with steel inside the same radius of 0.48387 cm. The affected area in the quarter
core equals 30 complete rod interiors.

### Two assembly designs at full height

![Full-height longitudinal cuts through H8 and G8 and two enlarged views of the control rods](figures/elevations.png)

*Figure 3. The upper sections show the full 460 cm domain at the physical aspect
ratio. The bottom of the model is at the left. The white box marks the 360–416 cm
region enlarged below. Red marks the Ag–In–Cd inside the rods and white marks
their steel fittings. The sections cut the actual material maps at y = 3.85952 cm
in H8 and y = 7.85904 cm in G8. The reflected half is included.*

The 17 × 17 lattice has a pin pitch of 1.25984 cm and an assembly pitch of 21.50364 cm.
The fuel radius is 0.39218 cm. A helium gap separates the pellet from the Zircaloy-4
cladding, whose inner and outer radii are 0.40005 and 0.45720 cm. The active fuel runs
from 36.748 to 402.508 cm, a length of 365.76 cm.

**H8** is the central assembly, universe 163. Its 24 bank D rods move together.
Reducing withdrawal by 15 steps moves the lower fittings and absorbers down by
`15 × 1.58193 = 23.72895 cm` while the fuel and grids stay fixed. At 228 steps the
absorber begins 0.00004 cm above the fuel top. At 213 steps it overlaps the upper
23.72891 cm of active fuel. Both meshes have 5,153 base polygons and 88 axial layers.

**G8** lies one assembly pitch along the positive x axis from H8. Universe 271
contains lattice 270 and its original 16 burnable poison rods. Each borosilicate-glass
annulus has radii 0.24130 and 0.42672 cm and spans 40.558 to 401.238 cm. A neutron
entering the glass encounters a strong absorber, so the flux can vary appreciably
through its thickness. The default mesh divides that thickness into eight equal
radial intervals. It has 5,283 base polygons and 91 layers.

OpenMC reflects all four outer lateral faces of each isolated assembly. OpenSn also
reflects on the two center planes. The lateral boundary therefore models repetition of
the same assembly. Neither model includes exchange with unlike neighboring assemblies.
The bottom and top at 0 and 460 cm are vacuum. Axial leakage, spacer grids, end
fittings, plena and nozzles remain in the calculation.

### Materials

| Material | Density (g/cm³) | Location |
|---|---:|---|
| UO₂, 1.6% enriched | 10.31341 | H8 and other low-enrichment assemblies |
| UO₂, 2.4% enriched | 10.29748 | G8 and other intermediate-enrichment assemblies |
| UO₂, 3.1% enriched | 10.30166 | Outer core fuel |
| Borated water | 0.740582 | Coolant, moderator and unoccupied guide tubes |
| Zircaloy-4 | 6.55 | Fuel cladding and guide tubes |
| SS304 | 8.03 | Lower control rod fittings and structural components |
| Ag–In–Cd | 10.16 | Active part of bank D in the modeled height |
| Borosilicate glass | 2.26 | Fixed burnable poison annuli |

The [reference XML files](reference) give the full nuclide compositions, temperatures,
densities and thermal scattering specifications. The meshes represent circular
interfaces with equal-area polygons. The driver checks fuel and absorber volumes
after assigning material IDs. The [geometry tests](test_beavrs.py) also integrate
the prisms independently and compare every G8 poison location with the full lattice.

## Nuclear data and energy groups

The group libraries come from continuous-energy OpenMC tallies using ENDF/B-VIII.0.
The two core slices use CASMO-70 directly. Both assemblies start with SHEM-361 data.
For the default assembly libraries, each interior CASMO-70 boundary moves to the
nearest available SHEM-361 edge. The low and high limits of SHEM-361 are retained.

For material $m$, reaction $r$ and coarse band $G$, [collapse.py](collapse.py)
computes a scalar-flux-weighted macroscopic cross section

$$
\Sigma^{m}_{r,G} =
\frac{\sum_{g\in G}\phi^{m}_g\,\Sigma^{m}_{r,g}}
     {\sum_{g\in G}\phi^{m}_g}.
$$

Here $\phi^{m}_g$ is the material's track-length flux integrated over fine group $g$
in the cross-section calculation. For each scattering moment, outgoing probabilities
are summed over the destination band and the incoming group is weighted as above.
Fission-spectrum probabilities are summed over the receiving band. The script checks
weighted reaction rates and the P0 transfer rates. The eigenvalue reference does
not enter the weighting.

![H8 absorption near the 6.67 eV uranium resonance on the original 361 groups and three condensed grids](figures/resonance.png)

*Figure 4. H8 fuel macroscopic absorption on four grids. The labels give the energy
interval containing 6.67 eV and its group average. The curves are step functions of
the tabulated multigroup data. SHEM-361 itself still averages over finite intervals.*

The difference between a 0.2214 cm⁻¹ average over 4.0000–9.5000 eV and a 75.81 cm⁻¹
average over 6.5718–6.7167 eV illustrates the importance of the denominator. The
narrow band contains little of the surrounding flux. A large change in the plotted
cross section need not produce the same change in the integrated absorption rate.
Collapse conserves that rate for the weighting spectrum. The transport solve produces
a new spectrum that depends on position and leakage.

### Where the spectra come from

- **Core.** [core.h5](assets/core.h5) contains P5 scattering data. The transport
  calculation retains P3. [blocks.json](assets/blocks.json) maps mesh blocks to
  OpenMC cells, distinguishing fuel enrichment and symmetry-equivalent positions.
  The same OpenMC histories supplied the midplane reference and multigroup data.
  Shared statistics and position-specific weighting can improve agreement in
  that state. The tip case reuses the midplane spectra. It uses the SS304 cross sections of the
  burnable absorber outer cladding for the lower steel fittings. The continuous-energy
  calculation treats the fittings in their actual locations.
- **H8.** [assembly361.h5](assets/assembly361.h5) combines two P3 OpenMC models.
  A cylindrical pin cell with a white boundary supplied the fuel, helium, Zircaloy and
  water data. A stratified axial model with eight repeats per physical interval supplied
  structural materials. Seeds were 63010003 and 63020001, respectively. Both used
  20,000 particles per batch, 200 inactive and 2,000 active batches. The two bank
  positions share the data and [weighting spectra](assets/spectra.npz).
- **G8.** [generate_g8.py](generate_g8.py) tallies P3 material data for the complete
  isolated assembly with the poison present. The training run used OpenMC 0.16.0,
  seed 67123591, 20,000 particles per batch, 400 inactive and 2,000 active batches.
  The eigenvalue reference uses a separate random stream. Both calculations share
  the geometry and evaluated nuclear data.

## Transport and acceleration

OpenSn solves the steady multigroup eigenvalue equation. In operator form,

$$
(\mathcal{L}-\mathcal{S})\psi = \frac{1}{k_\mathrm{eff}}\mathcal{F}\psi .
$$

The operator $\mathcal{L}$ accounts for streaming and total collisions,
$\mathcal{S}$ returns scattered neutrons and $\mathcal{F}$ produces fission
neutrons. The dominant eigenvalue sets the multiplication factor. The amplitude of
the eigenvector is arbitrary, so the power maps below use relative normalization.

| Setting | Core slices | H8 | G8 |
|---|---|---|---|
| Spatial discretization | PWLD polygons | PWLD prisms | PWLD prisms |
| Legendre scattering order | P3 | P1 | P2 |
| Polar × azimuthal counts | 4 × 64 | 4 × 32 | 4 × 64 |
| Discrete directions | 128 in x-y | 128 | 256 |
| Groupset starts, zero based | 0, 13, 25, 36, 47, 58 | 0, 35 | 0, 18, 35, 53 |
| CMFD energy groups | 5 | 8 | 8 |

The transport discretization uses piecewise linear discontinuous (PWLD) elements,
Gauss–Legendre and Chebyshev product quadrature, polar angle aggregation and GPU
AAH sweeps. Energy groups run from fast to thermal. Each groupset takes one classical
Richardson sweep per update. The inner iteration limit printed in the log is expected
for this configuration. Power iteration drives convergence of the coupled problem.

### Cartesian CMFD overlay

Every default case uses CMFD. In the fuel, the lateral overlay follows the pin lattice.
The core extends the overlay into the reflector with roughly pin-sized cells.
The assembly overlay has 9 × 9 lateral cells, including the partial rows along the
symmetry planes. The transport mesh retains every physical interface and limits axial
layers to 6 cm. CMFD combines the 0.00004 cm interval in H8 at 228 steps and the
0.038 cm interval near the base of the G8 poison with adjacent layers.

OpenSn assigns transport cells to coarse cells by centroid and sums currents on
the actual fine faces. The fraction of interface area away from an overlay plane
was 34.67% in the core and about 0.40% in the assemblies. CMFD collapses to five
or eight groups for its correction. The next transport update still resolves all
70 groups.

### Iterative convergence

![Relative eigenvalue change and fission source change on a logarithmic scale through the final power iteration](figures/convergence.png)

*Figure 5. Changes reported by the [class03 runs](figures/iterations.csv). The two
core histories nearly coincide. The line connects the printed samples. The final
verification sweep is included in the solver count.*

The iteration tolerances are $10^{-6}$, with a limit of 300 power iterations.
The plots show successive changes, whereas the stopping tests also account for
the estimated convergence rate. The eigenvalue can appear stationary while the
source shape still changes. A final transport update without acceleration passed
in all five cases. The largest relative flux change on that update was
$6.03\times10^{-8}$.

The 3D models contain thin and optically thick intervals. The solver warns about
conditioning and slow convergence. When a coarse linear solve misses its criterion,
OpenSn skips that correction and continues iterating. The table reports the actual
counts. No skipped correction was counted as a successful CMFD update.

| Case | Power iterations | Groupset sweeps | CMFD applied / skipped | Final source change | Relative imbalance |
|---|---:|---:|---:|---:|---:|
| `mid` | 81 | 486 | 80 / 0 | 1.26 × 10⁻⁸ | −2.45 × 10⁻¹³ |
| `tip` | 81 | 486 | 80 / 0 | 1.27 × 10⁻⁸ | −1.48 × 10⁻¹¹ |
| `assembly228` | 85 | 170 | 81 / 3 | 9.23 × 10⁻⁸ | +5.85 × 10⁻¹² |
| `assembly213` | 82 | 164 | 80 / 1 | 1.02 × 10⁻⁷ | +8.28 × 10⁻¹² |
| `g8` | 80 | 320 | 77 / 2 | 9.56 × 10⁻⁸ | +9.20 × 10⁻¹² |

The [comparison script](compare.py) checks $(P-A-J_\mathrm{out}+J_\mathrm{in})/P$,
where the balance table already includes $1/k$ in production $P$. Absorption $A$
is inferred from total minus neutron-weighted P0 scattering. Multiplying reactions
can give negative net absorption in fast groups and trigger a warning. Some
fine-group scattering rows in air and helium have no sampled events. The balance
check tests consistency with the supplied data. It cannot bound the model error.
The acceptance limit of $10^{-5}$ per produced neutron is ten times the iteration
tolerance.

## Comparison with continuous-energy OpenMC

The signed difference in this example is

$$
\Delta k_\mathrm{pcm}=10^5(k_\mathrm{OpenSn}-k_\mathrm{OpenMC}).
$$

This convention uses the difference in eigenvalues. A reactivity difference would
use their reciprocals. The acceptance check uses the unrounded
[OpenMC means](reference/keff.csv), with no allowance added for Monte Carlo uncertainty.

| Case | OpenSn k | OpenMC k | OpenMC 1σ (pcm) | Difference (pcm) |
|---|---:|---:|---:|---:|
| [`mid`](validation/mid/result.json) | 1.00430833 | 1.00587970 | 4.21 | −157.14 |
| [`tip`](validation/tip/result.json) | 1.00208456 | 1.00362480 | 8.07 | −154.02 |
| [`assembly228`](validation/assembly228/result.json) | 0.99092764 | 0.99238911 | 5.77 | −146.15 |
| [`assembly213`](validation/assembly213/result.json) | 0.99050850 | 0.99186653 | 19.71 | −135.80 |
| [`g8`](validation/g8/result.json) | 0.96979530 | 0.97144649 | 11.61 | −165.12 |

![OpenSn minus OpenMC eigenvalues for the default, 24-group and alternate 70-group calculations](figures/comparison.png)

*Figure 6. The shaded part of the plotted range is within 200 pcm of zero. Circles
use the default energy boundaries. Squares show 24 groups. Diamonds show a nested
70-group grid. The whiskers include only the reported OpenMC standard error.
The last row is a separate, lower-resolution G8 calculation.*

The differences span 6.9 to 37.3 reported OpenMC standard errors. Monte Carlo
sampling uncertainty alone is an unlikely explanation for the common low bias.
The reference errors exclude uncertainties in the multigroup cross sections,
source correlation beyond the reported estimator, nuclear data and model choices.

### What changes with the control rod position?

| Change | OpenSn (pcm) | OpenMC (pcm) | OpenMC 1σ (pcm) | Difference in changes (pcm) |
|---|---:|---:|---:|---:|
| Tip slice minus midplane | −222.38 | −225.49 | 9.10 | +3.11 |
| H8 at 213 minus H8 at 228 | −41.91 | −52.26 | 20.54 | +10.34 |

The uncertainty of each change combines independent OpenMC standard errors in
quadrature. Both changes agree within one combined standard error. These are
paired comparisons. A bias common to both calculations cancels in the difference.

The two changes measure different effects. In the slice pair, steel replaces
water across the entire modeled height at the bank D locations. In H8, insertion
affects only the upper end of the fuel where the axial power is low. Neither pair
measures full-core 3D control bank worth.


## Spatial power distributions

An eigenvalue describes neutron multiplication across the entire model. To see
where fission energy is released, we repeated two 70-group GPU calculations with
pin tallies enabled. The [midplane](validation/mid/power_run.json) and
[H8 at 228 steps](validation/assembly228/power_run.json) have matching spatial
tallies from the same continuous-energy runs used for the eigenvalue comparison.

Both codes score **kappa-fission**, the recoverable energy from fission. OpenSn
integrates the scalar flux times the energy-weighted macroscopic fission cross
section over the fuel in each pin and sums over groups. The sum of the quarter-domain
pin integrals must reproduce the independent integral over all fuel to a relative
tolerance of $10^{-9}$. OpenSn then doubles the integral for each half pin on a
symmetry plane. OpenMC averages the distinct reflections of a pin in the full model.

Let $Q_i$ be the integral for one complete pin and $w_i$ the number of distinct
images, two on a symmetry axis and four away from it. The central site is a tube.
We normalize each solution separately to a mean of one over all fuel pins, then
compare their shapes.

$$
p_i = \frac{Q_i}{\sum_j w_j Q_j / \sum_j w_j},
\qquad d_i = 100\left(\frac{p_i^{\mathrm{OpenSn}}}{p_i^{\mathrm{OpenMC}}}-1\right),
\qquad \mathrm{RMS} = \sqrt{\frac{\sum_i w_i d_i^2}{\sum_i w_i}} .
$$

These dimensionless power factors describe the eigenmode at hot zero power. They
carry no absolute thermal power normalization. The 200 pcm criterion applies only
to the eigenvalues.

### Midplane pin map

![OpenSn and OpenMC relative pin powers in the quarter core, with the signed difference at every fuel site](figures/midplane.png)

*Figure 7. The first two panels share one power scale. The right panel shows
the percentage difference relative to OpenMC. Blue indicates lower OpenSn power
and red indicates higher power. The origin at lower left is the center of H8.
Blank sites in the lattice contain no fuel.*

[Inspect individual pins on the interactive midplane map](figures/midplane.html).
Select a position in the quarter core to enlarge its 17 × 17 lattice. The map
shows the 12,828 sites represented in OpenSn, including 180 half pins. Reflection gives the 50,952 fuel
pins in 193 assemblies. The enlarged map includes the reflected part of each
assembly intersected by a symmetry plane.

The pinwise RMS difference is **0.782%**. The signed differences range from
−2.96% to +3.39%. Both calculations put the highest assembly mean in D4, but
the peak pins occur in different assemblies. The table compares the same locations
in both solutions. Pin coordinates are relative to the core center.

| Location | OpenSn factor | OpenMC factor | Difference |
|---|---:|---:|---:|
| D4 assembly mean | 1.43773 | 1.43567 | +0.14% |
| D2, OpenSn peak at (80.9752, 122.72264) cm | 1.57390 | 1.55431 | +1.26% |
| D4, OpenMC peak at (86.01456, 87.2744) cm | 1.56606 | 1.57099 | −0.31% |
| B3, largest relative difference at (136.58088, 106.25836) cm | 0.68162 | 0.65926 | +3.39% |

The difference map shows a broad shift from the center toward the periphery.
For example, the H8 and G8 assembly means are 1.10% and 1.35% lower in OpenSn.
The RMS difference across the 193 assembly means is 0.639%. Averaging over 264
pins per assembly reduces the local scatter, but leaves a spatial trend. The
largest relative pin difference occurs near the edge in B3, where both calculations
predict power below the core mean.

The [OpenMC tallies](reference/mid_power.npz) resolve each physical instance
of the 56 fuel cells with a distributed cell filter. The median relative standard
error of a symmetry-averaged pin tally is 0.415%. This estimate adds the variances
of the reflected tallies and divides their sum by the square of the image count.
It neglects correlations between images and uncertainty in the common normalization.

### H8 through the active fuel

![Quarter assembly colored by OpenSn linear pin power, axial profiles from both solvers and differences over common intervals](figures/axial.png)

*Figure 8. At left, the colors give linear power in the 72 represented fuel sites.
The rendering compresses the active length by a factor of 16 and draws complete
cylinders on the symmetry planes. At right, vertical gray bands mark spacer grids.
The gold band around zero in the lower panel spans one estimated relative standard
error of the OpenMC profile in either direction.*

[Rotate the complete H8 power distribution](figures/h8.html). The viewer reflects
the quarter solution to show all 264 fuel pins. Move the cut from 36.748 to
402.508 cm to see the change from one end of the fuel to the other. Select
**Use physical proportions** to remove the viewer's tenfold axial compression.
Figure 3 shows the additional structures outside the active length.

For each pin, divide the energy release in a layer by its thickness and normalize
by the mean over all 264 pins and the 365.76 cm active length. The upper profile
averages those linear powers across the lattice on each code's original grid.
[OpenSn](validation/assembly228/pin_power.npz) resolves 66 active layers and
[OpenMC](reference/assembly228_power.npz) resolves 45. To compare like volumes,
we sum the integrals between successive shared edges and divide by their separation.
This gives 19 intervals with no interpolation. The axial RMS weights each interval
by its length.

| Distribution | OpenSn peak | OpenMC peak | RMS difference | Largest absolute difference |
|---|---:|---:|---:|---:|
| Height-integrated pin factors | 1.03319 | 1.03298 | 0.053% | 0.120% |
| Assembly mean over shared intervals | 1.50555 | 1.50414 | 1.111% | 2.476% |

The strongest interval in both calculations spans 208.134–254.616 cm. Its means
differ by only +0.094%. OpenSn predicts more relative power toward the bottom and
less toward the top. The differences reach +2.19% at 37.162–39.958 cm and −2.48%
at 400.638–402.508 cm. The latter interval has about a tenth of the mean linear
power. The opposing differences largely cancel when each pin is integrated over
height. A comparison of only the integrated pin powers would miss this axial tilt.

The OpenMC reference includes eight consecutive blocks of 250 active batches.
We repeat the symmetry averaging and normalization for each block and divide the
sample standard deviation by $\sqrt{8}$ to estimate the standard error. The median
relative estimate is 0.040% for integrated pin factors. For the axial profile it
ranges from 0.28% to 1.40%. Adjacent blocks may retain source correlations, and
normalization couples the intervals. The band gives a scale for Monte Carlo noise,
so individual excursions should be interpreted cautiously.

## Sensitivity to the discretization

### Does 70 groups improve on 24?

The following table gives signed differences from continuous-energy OpenMC in pcm.
Within each row the spatial mesh, angular quadrature, scattering order, fine library
and weighting spectra are unchanged. The groupsets change with the number of groups.
The 24-group calculations and the P1 nested grids split at 8.13027 eV.
The default assembly grid has different energy boundaries.

| Assembly calculation | [24 groups](validation24) | 70 groups, nearest CASMO edges | [70 groups, nested](sensitivity) |
|---|---:|---:|---:|
| H8, 228 steps | −139.30 | −146.15 | −265.64 |
| H8, 213 steps | −128.22 | −135.80 | −255.23 |
| G8, P2 and eight glass layers | −149.01 | −165.12 | — |
| G8, P1 and one glass layer | [−305.87](sensitivity/24/g8_p1/result.json) | [−319.02](sensitivity/70/g8_p1/result.json) | −434.37 |

The 24-group H8 correction count at 228 steps was recovered from the solver log.
The 24-group calculation is closer to the OpenMC mean for all three default assembly
cases. The difference between 24 and the default 70 groups is only 6.85 to 16.11 pcm.
**Changing the boundaries while keeping 70 groups moves H8 by about
119.5 pcm** at both bank positions. The nested grid retains every 24-group edge,
with extra resolution near resonances and thermal energies. It converges but misses
the accuracy target in all three runs shown. The dash denotes an untested combination.

There is a physical reason for a coarse library to perform well in this test. The
flux weighting already incorporates the effect of narrow energy structure on
material-integrated rates in the training problem. Increasing the number of groups
changes those weights, the scattering transfer between bands and the energy-dependent
spatial solution. Errors in the spectra, angle, space and material averaging can cancel
in an integral quantity such as k. None of the columns establishes an energy-converged
solution. Selecting a minimum group count on the basis of these eigenvalues alone
would miss the largest effect in the table.

### What changed in G8?

The optional `g8_p1` case uses the same loading, poison inventory, cross sections
and reference as `g8`. It has one glass layer, 5,045 polygons per plane, 459,095 prisms,
P1 scattering and 4 × 32 quadrature. The default uses eight glass layers, 4 × 64
quadrature and P2 scattering. The 70-group default also distributes energy over four
groupsets instead of two.

At fixed default energy boundaries, the combined changes increase k by **153.90 pcm**.
At 24 groups the increase is **156.86 pcm**. Refining the treatment of the poisoned
lattice has a larger effect here than the change from 24 groups to the default 70.
The full-height comparison cannot separate the contributions of radial resolution,
angular integration and scattering order.

## Computational cost

These are individual observed runs on `nuen-class03`. Each used four NVIDIA RTX PRO
6000 Blackwell Server Edition GPUs and four MPI ranks. The solver reported MPICH 4.3.2,
Python 3.13.17 and SuperLU_DIST in the validation environment. The installed OpenSn
executable reported `1.0.1+g91f25a2.dirty`. Its build record identifies GPU source
`91f25a26a` with local modifications and diffusion source `293ddd158`. The executable
SHA-256 was `8e6988ed5aed4dec02f00f16edebf74fa708205232ac13de6b306af0c412ace2`.
A clean checkout at the displayed commit alone may differ.

| Case | OpenSn threads per rank | Elapsed (min) | Peak host memory (GB) |
|---|---:|---:|---:|
| `mid` | 6 | 76.2 | 191.2 |
| `tip` | 6 | 41.5 | 191.2 |
| `assembly228` | 5 | 39.9 | 120.0 |
| `assembly213` | 5 | 38.0 | 120.2 |
| `g8` | 5 | 56.9 | 218.6 |

Times are from the driver, including setup and solve, without optional pin
postprocessing. The memory column gives the reported total host peak across the
four ranks. The higher scattering order and additional angular directions in G8
make its memory requirement substantial even though its cell count is close to H8.
The core pair has the same sweep count and quite different timings. Runs overlapped
other work on the machine, so the table is useful for resource planning and cannot
establish a speedup. The 24-group runs used one, six and five threads per rank for
`assembly228`, `assembly213` and G8, respectively. The two power runs used six
threads per rank. Their eigenvalues differ from the original runs by less than
0.001 pcm.

## Conclusions

The five default cases meet the stated eigenvalue criterion on the tested GPU build.
The slice and bank-position differences show that OpenSn resolves the changes between
these closely related states more accurately than the absolute multiplication factors.
The power comparisons add a separate test of the eigenvector.
Height integration hides much of the axial discrepancy in H8.
The energy experiment shows why a single favorable comparison with 24 groups is
insufficient evidence of convergence. The G8 comparison gives a practical reason to
investigate angular and radial resolution alongside energy treatment.

The model reductions still matter. The core slices omit axial leakage and use the
symmetric instrument treatment. The isolated assemblies retain leakage through the
ends but omit lateral coupling to dissimilar fuel. A full-core 3D validation would
need to put those effects back together.

## Reproducing the results

### Files

| Path | Purpose |
|---|---|
| [run.py](run.py), [beavrs.py](beavrs.py) | Sequential MPI launcher and single-case OpenSn input |
| [geometry.py](geometry.py), [assets](assets) | Meshes, material maps, axial interfaces and overlay coordinates |
| [collapse.py](collapse.py), [generate_g8.py](generate_g8.py) | Regroup the fine libraries and regenerate G8 material tallies |
| [reference](reference), [reference_power.py](reference_power.py) | OpenMC XML inputs, eigenvalue means, standard errors and pin tallies |
| [validation](validation), [validation24](validation24) | Default and 24-group OpenSn result files |
| [sensitivity](sensitivity) | Converged calculations outside the 200 pcm target |
| [pin_power.py](pin_power.py), [figures](figures) | Power integration, analysis, rendering scripts and offline viewer |
| [compare.py](compare.py), [test_beavrs.py](test_beavrs.py) | Numerical acceptance checks and geometry, data and figure tests |

### Checking the saved results

From this directory, the first two commands require only Python. The tests also use
NumPy, h5py and pytest. Neither the GPU build nor a Monte Carlo data installation
is needed to inspect the saved solutions.

```bash
python3 compare.py validation
python3 compare.py --groups 24 validation24
python3 -m pytest -q test_beavrs.py
```

The checks require the correct energy grid and case, convergence, at least one
applied CMFD correction, a final fission source change no greater than $10^{-6}$,
relative neutron imbalance no greater than $10^{-5}$ and an absolute difference
no greater than 200 pcm. The diagnostic results deliberately exercise the same
checks. These commands each report the accuracy misses and return a nonzero status.

```bash
python3 compare.py --nested sensitivity assembly228 assembly213 g8_p1
python3 compare.py --groups 24 sensitivity/24 g8_p1
python3 compare.py sensitivity/70 g8_p1
```

### Running OpenSn

Use an OpenSn CUDA build with CMFD, ParMETIS, a parallel PETSc direct solver such
as SuperLU_DIST, NumPy and mpi4py. Use the MPI and Python environment matching
the build. On class03, with four GPUs available and the executable path set for
your installation, start with one assembly or launch the complete set.

```bash
module load opensn/gcc-cuda/16.2.0
export OPENSN=/path/to/build/python/opensn
python3 run.py --output first g8
python3 run.py --output results
python3 compare.py results
```

The launcher runs the selected cases sequentially. It defaults to four ranks and
six OpenSn threads per rank. Change the rank count with `--ranks` and the thread
count with `OPENSN_NUM_THREADS`. Use a shared working directory and a fresh output
location. Each case writes `run.log` and, after convergence, `result.json`.
The compressed core mesh expands to about 92 MiB during setup.

```bash
python3 run.py --output slices mid tip
python3 run.py --groups 24 --output results24
python3 run.py --pin-power --output power
```

The last command selects `mid` and `assembly228` and writes `pin_power.npz`
beside each result. The arrays `xy[pin, coordinate]` and `z[edge]` are in cm.
The array `power[layer, pin]` holds unnormalized full-pin integrals in increasing
elevation order, with one row per 2D slice or active transport layer. The scalar
`quarter_total` holds the integral before symmetry correction. The 2D calculation
is per unit height. The plotted quantities are ratios. To run one input directly from a fresh working directory,
set `BEAVRS_CASE` (default `assembly228`) and use
`mpirun -np 4 "$OPENSN" -i /path/to/BEAVRS/beavrs.py`. The direct input reads
`BEAVRS_GROUPS` (default 70), `BEAVRS_NESTED` and `BEAVRS_PIN_POWER` (both
default 0). Set a switch to 1 to enable it.

To repeat the sensitivity runs, issue each command separately. After an accuracy
miss the launcher retains the result and continues to the next selected case,
then returns a nonzero status.

```bash
python3 run.py --nested --output nested assembly228 assembly213 g8_p1
python3 run.py --groups 24 --output coarse24 g8_p1
python3 run.py --output coarse70 g8_p1
```

### Running the OpenMC references

The XML files use ENDF/B-VIII.0 with temperature interpolation. In a separate
shell with OpenMC installed and `OPENMC_CROSS_SECTIONS` pointing at that library's
XML file, copy the chosen input into its own directory. For example,

```bash
mkdir openmc-tip
cp reference/tip.xml openmc-tip/model.xml
(cd openmc-tip && openmc -s 32)
```

Use the combined estimator in the final statepoint. The following histories
produced the [archived means and standard errors](reference/keff.csv).

| Case | OpenMC | Seed | Particles per batch | Inactive batches | Active batches |
|---|---|---:|---:|---:|---:|
| `mid` | 0.16.0 | 1 | 4,000,000 | 100 | 100 |
| `tip` | 0.16.0 | 751933 | 100,000 | 300 | 1,200 |
| `assembly228` | 0.14 with low-energy speed fix | 73199430 | 100,000 | 800 | 2,000 |
| `assembly213` | 0.16.0 | 13577293 | 30,000 | 400 | 600 |
| `g8` | 0.16.0 | 69331607 | 50,000 | 500 | 1,000 |

The midplane mean comes from the symmetric core CMFD validation study. Its XML
here reproduces the transport settings with the 56 pin tallies. The original cross-section
tallies are omitted. The 228-step reference is the uniform-source run from the November 2026
BEAVRS study. The other three means come from class03. An independent tip run
with seed 751927, 50,000 particles, 175 inactive and 300 active batches gave
1.00329460 ± 0.00022854. The longer run differs by 1.36 combined standard errors
and supplies the reference in the CSV. Versions and sampling affect exact results.

To regenerate the power references, run the `mid` and `assembly228` XML files as
above in separate directories named `openmc-mid` and `openmc-h8`. Keep all eight
active H8 statepoints. Use Python 3.11 or later with the corresponding OpenMC
Python bindings and shared library.

```bash
python3 reference_power.py mid openmc-mid
python3 reference_power.py assembly228 openmc-h8
```

The extractor writes `mid_power.npz` and `assembly228_power.npz` in the respective
run directories. The midplane extractor uses the bundled list of pin coordinates and
queries the new model for the cell instance at each reflected position. The H8
extractor differences successive cumulative tally sums to recover the eight blocks.
It checks the mesh total against a separate global tally. Use the resulting files
in a copy of `reference/` to replot with new Monte Carlo data.

### Rebuilding the cross sections

The transport libraries are included. To regenerate the G8 fine-group data, run
`python3 /path/to/BEAVRS/generate_g8.py --threads 20` in an empty directory
with the OpenMC Python package and data library configured. Copy `g8_361.h5`
and `g8_spectra.npz` into `assets/` before regrouping. The script also accepts
`--export-only` to repeat the export from a completed `statepoint.2400.h5`.

In a working copy of the example, run `python3 collapse.py` with NumPy and
h5py to rebuild `h8_70.h5`, `g8_70.h5`, `assembly.h5` (24-group H8),
`g8_24.h5` and the two `*_nested70.h5` files. Energy edges are in eV.
Cross sections are in inverse cm. Transfer data are ordered by incident
group, outgoing group and Legendre moment. The supplied H8 and core parent
libraries are inputs to this example.

The `material_map.npz`, `g8_map.npz` and `g8_p1_map.npz` files hold physical
interface heights in `axial_edges_cm` and material IDs in `block_ids[layer, column]`.
Columns correspond to zero-based BlockIDs in `base.vtu`, `g8.vtu` and
`g8_p1.vtu`, respectively. The core uses `core.obj.gz` with `blocks.json`.

### Displaying the interactive maps on a website

Each viewer is a standalone HTML page. Serve [midplane.html](figures/midplane.html)
or [h8.html](figures/h8.html) as `text/html` on a static site, link to it directly
or embed it. All data, styles and scripts are inside the file. The page needs a
browser with JavaScript and Canvas enabled. If your site enforces a content security
policy, it must allow the viewer's embedded scripts and styles.

```html
<iframe src="figures/midplane.html" title="BEAVRS midplane pin power"
        style="width:100%;height:960px;border:0" loading="lazy"></iframe>
```

Use `figures/h8.html` and an appropriate title for the assembly. On narrow screens
the panels stack vertically. A direct link gives mobile readers more space.

### Regenerating the figures

The static plots use NumPy, h5py and Matplotlib. Both HTML viewers use only local data. The analysis reads the
bundled arrays, so it can run on a laptop. To analyze a rerun, use a copy of
this directory and replace the two `validation/<case>/pin_power.npz` files
with the corresponding outputs from `run.py --pin-power`.

```bash
python3 figures/power.py
python3 figures/plots.py geometry elevations resonance convergence comparison midplane axial
python3 figures/viewer.py
```

The convergence figure uses [iterations.csv](figures/iterations.csv). To
extract a fresh history from the five logs, run `python3 figures/history.py results`
and use the resulting `iterations.csv` in `figures/`. Figure 1 additionally uses
Blender in background mode. The following commands were tested with Blender 5.3.1.

```bash
blender -b --python-exit-code 1 -P figures/assembly.py
python3 figures/plots.py g8
```

## License

The OpenSn example code is distributed under the MIT license. The benchmark and
OpenMC notices are in [LICENSE-BEAVRS](LICENSE-BEAVRS) and
[LICENSE-OpenMC](LICENSE-OpenMC).
