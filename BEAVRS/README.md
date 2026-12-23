# BEAVRS quarter-core slices and full-height fuel assemblies

## Summary

OpenSn solves two radial slices of the first BEAVRS core and three full-height
assembly cases. The slices compare the core midplane with the elevation of the
bank D steel tips. The assembly cases compare two positions of bank D in H8 and
test a second fuel enrichment with 16 burnable poison rods in G8. All five use
70 energy groups, GPU sweeps and coarse mesh finite difference (CMFD) acceleration
on a Cartesian overlay.

**All multigroup cross sections come from one-dimensional OpenMC calculations.**
Three cylindrical fuel pins supply the fuel data. A fourth cylinder contains a
burnable poison rod. Two slab calculations supply structural data. The same six
models serve all five cases. The core and assembly OpenMC runs provide independent
comparisons of multiplication factors and power distributions. The OpenSn inputs
need only the meshes, material maps and cross sections in [assets](assets).

OpenSn predicts lower multiplication factors in all five cases. The
differences from continuous-energy OpenMC range from **−174 to −112 pcm**,
within the 200 pcm target. The calculated change from the midplane to the
tip slice differs from OpenMC by 3.23 pcm. The midplane pin powers show a radial shift, with an RMS
difference of **1.19%**. In H8, the RMS difference is **0.053%** for
height-integrated pin powers and **1.11%** for the axial profile.

How much of the difference comes from the transport calculation? With the
same 70-group, transport-corrected isotropic data in both codes, OpenSn and
OpenMC differ by **+19 ± 10 pcm** in H8. Changing OpenMC from continuous
energy to those group data shifts k by **−180 ± 12 pcm**. The
[matched calculation](#matched-multigroup-openmc-calculation) separates
these two effects for one assembly and scattering approximation.

The [midplane map](figures/midplane.html) and [H8 axial sections](figures/h8.html)
show the two matched power comparisons. Download either HTML file and open it
locally to inspect individual pins.

![Stepped three-dimensional cutaway of the G8 fuel assembly and cross sections of its fuel, poison and guide sites](figures/g8.png)

*Figure 1. G8 contains 264 fuel pins and 16 fixed burnable poison rods. The rendering uses
the full OpenMC lattice and physical radii at an active-fuel elevation. Successive rows
are cut at different heights to expose the materials. The colors and exposed lengths
illustrate construction. Coolant, spacer grids and the rest of the axial stack are omitted.*

## Contents

- [Problem description](#problem-description)
- [Nuclear data and energy groups](#nuclear-data-and-energy-groups)
  - [One-dimensional cross-section models](#one-dimensional-cross-section-models)
- [Transport and acceleration](#transport-and-acceleration)
- [Comparison with continuous-energy OpenMC](#comparison-with-continuous-energy-openmc)
  - [Matched multigroup OpenMC calculation](#matched-multigroup-openmc-calculation)
- [Spatial power distributions](#spatial-power-distributions)
- [Sensitivity to the discretization](#sensitivity-to-the-discretization)
  - [G8 transverse mesh refinement](#g8-transverse-mesh-refinement)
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
cells. The lighter Cartesian lines bound CMFD cells. The white square marks
the four sites shown at three mesh resolutions in [Figure 9](#g8-transverse-mesh-refinement).*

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

### One-dimensional cross-section models

[generate_1d.py](generate_1d.py) uses the benchmark [compositions](assets/materials.xml)
and ENDF/B-VIII.0 at 566.483 K. Every calculation tallies material reaction rates,
scalar flux and scattering moments through P3 on the SHEM-361 grid. Fuel tallies
also supply the fission spectrum, neutron production and recoverable fission energy.
The selection in [assemble_xs.py](assemble_xs.py) depends on the material and its
local environment. [core_data.py](core_data.py) maps the 103 mesh labels in
each core slice to 16 distinct datasets.

| Model | Geometry and boundary conditions | Data retained | Seed |
|---|---|---|---:|
| `pin16` | Cylindrical 1.6% fuel pin | Fuel, gap, clad, moderator | 63010003 |
| `pin24` | Cylindrical 2.4% fuel pin | Fuel, gap, clad, moderator | 63010011 |
| `pin31` | Cylindrical 3.1% fuel pin | Fuel, gap, clad, moderator | 63010012 |
| `poison` | Cylindrical G8 poison rod surrounded by a fuel annulus | Air, stainless steel, glass | 63010015 |
| `vessel` | Reflected slab with fuel, water and two steels | SS304, carbon steel | 63010008 |
| `axial` | Layered H8 slab with vacuum ends | SS304, Ag–In–Cd, Inconel, and the water and steel below the lower nozzle | 63020001 |

For each fuel pin the outer moderator radius is the pitch divided by $\sqrt{\pi}$.
This preserves the area of a square lattice cell. The poison cell retains the
physical rod and guide tube radii. Around the guide tube, concentric annuli contain
the fuel, gap, cladding and moderator areas of eight adjacent 2.4% fuel sites.
The four radial models have reflecting ends and a white outer surface. Particles
return through that surface with a diffuse angular distribution. This avoids
specular trajectories that repeatedly miss the fuel in a circular cell.

The vessel slab extends from 0 to 2.6 cm. Its interfaces at 0.45, 1.1, 1.6 and
2.1 cm separate 3.1% fuel, water, SS304, water and carbon steel. These layers
provide spectra for the reflector and vessel materials. The [axial slab](assets/axial.json)
preserves each material's volume fraction within each H8 axial interval. Eight
repeats of a symmetric stack of pure materials fill each interval. Reflection on
the lateral faces removes transverse leakage. G8 reuses the H8 grid and lower
structure data.

Each enrichment has one fuel dataset. The 56 position labels identify mesh regions
and OpenMC tally cells. Guide tubes and interior water use the 2.4%
pin environment. Water in the reflector uses the 3.1% pin data, an approximation
to the spectrum at the edge of the fuel. The steel rod tips use the SS304 data from the poison cell.
Their shape and location are still explicit in the transport calculation.

The advantage of these approximations is reuse. Moving a rod or changing the
loading pattern requires no new cross-section tally if the compositions and
temperatures stay fixed. The main limitation is the assumed spectrum. The
returning current in an isolated cell cannot represent leakage into the
reflector or exchange with a dissimilar assembly. Likewise, the poison model
preserves neighboring fuel inventory but loses its direction dependence.

The SHEM-361 data show how much these spectra differ. Each column below gives
the fraction of the material integral below the 0.624999 eV group edge. The
absorption fraction weights the flux in each band by its absorption cross section.

| Material in the 1D calculation | Fraction of flux | Fraction of absorption |
|---|---:|---:|
| 1.6% fuel | 21.05% | 62.89% |
| 2.4% fuel | 17.17% | 62.15% |
| 3.1% fuel | 14.74% | 61.09% |
| G8 poison glass | 9.45% | 80.42% |

Increasing enrichment reduces the fraction of low-energy neutrons in the fuel.
The effect of energy weighting is particularly strong in the glass. Less than
a tenth of its flux accounts for four fifths of its absorption. This is why
the glass uses its own spectrum. A single glass spectrum still averages over
the flux depression through the annulus. Refining the transport mesh can
resolve spatial variation in the group fluxes but cannot recover variations
within each energy group.

### Energy condensation

All five default cases use the same 70 energy intervals. Interior CASMO-70
boundaries move to the nearest SHEM-361 edges. The endpoints retain the entire
SHEM-361 range. The 24-group and nested 70-group calculations use the same
fine data and fluxes.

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
5.90 × 10⁻⁸.

The 3D models contain thin and optically thick intervals. The solver warns about
conditioning and slow convergence. When a coarse linear solve misses its criterion,
OpenSn skips that correction and continues iterating. The table reports the actual
counts. No skipped correction was counted as a successful CMFD update.

| Case | Power iterations | Groupset sweeps | CMFD applied / skipped | Final source change | Relative imbalance |
|---|---:|---:|---:|---:|---:|
| `mid` | 79 | 474 | 78 / 0 | 1.37 × 10⁻⁸ | +5.29 × 10⁻¹² |
| `tip` | 78 | 468 | 77 / 0 | 1.49 × 10⁻⁸ | −1.02 × 10⁻¹¹ |
| `assembly228` | 85 | 170 | 81 / 3 | 9.23 × 10⁻⁸ | +5.85 × 10⁻¹² |
| `assembly213` | 82 | 164 | 80 / 1 | 1.02 × 10⁻⁷ | +8.28 × 10⁻¹² |
| `g8` | 80 | 320 | 78 / 1 | 9.53 × 10⁻⁸ | +6.07 × 10⁻¹² |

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
| [`mid`](validation/mid/result.json) | 1.00472760 | 1.00587970 | 4.21 | −115.21 |
| [`tip`](validation/tip/result.json) | 1.00250500 | 1.00362480 | 8.07 | −111.98 |
| [`assembly228`](validation/assembly228/result.json) | 0.99092764 | 0.99238911 | 5.77 | −146.15 |
| [`assembly213`](validation/assembly213/result.json) | 0.99050850 | 0.99186653 | 19.71 | −135.80 |
| [`g8`](validation/g8/result.json) | 0.96970251 | 0.97144649 | 11.61 | −174.40 |

![OpenSn minus OpenMC eigenvalues for the default, 24-group and alternate 70-group calculations](figures/comparison.png)

*Figure 6. The shaded part of the plotted range is within 200 pcm of zero. Circles
use the default energy boundaries. Squares show 24 groups. Diamonds show a nested
70-group grid. The whiskers include only the reported OpenMC standard error.
The last row is a separate, lower-resolution G8 calculation.*

The differences span 6.9 to 27.4 reported OpenMC standard errors.
The reference errors exclude uncertainties in the multigroup cross sections,
source correlation beyond the reported estimator, nuclear data and model choices.

### What changes with the control rod position?

| Change | OpenSn (pcm) | OpenMC (pcm) | OpenMC 1σ (pcm) | Difference in changes (pcm) |
|---|---:|---:|---:|---:|
| Tip slice minus midplane | −222.26 | −225.49 | 9.10 | +3.23 |
| H8 at 213 minus H8 at 228 | −41.91 | −52.26 | 20.54 | +10.34 |

The uncertainty of each change combines independent OpenMC standard errors in
quadrature. Both changes agree within one combined standard error. These are
paired comparisons. A bias common to both calculations cancels in the difference.

The two changes measure different effects. In the slice pair, steel replaces
water across the entire modeled height at the bank D locations. In H8, insertion
affects only the upper end of the fuel where the axial power is low. Neither pair
measures full-core 3D control bank worth.

### Matched multigroup OpenMC calculation

A separate calculation of H8 at 228 steps uses the same [70-group P0 data](assets/h8_p0.h5)
in OpenSn and OpenMC. It isolates the transport comparison from the change in
energy treatment. The default H8 result above uses P1 scattering.

[check_p0.py](check_p0.py) subtracts the **within-group** P1 transfer coefficient
from the total cross section and the diagonal P0 coefficient for each incident
group. This leaves total minus within-group scattering unchanged. The correction
uses only the diagonal P1 element. Summing the entire P1 row would make many
water self-scattering terms negative on this energy grid. The code checks that
all corrected transfer coefficients are nonnegative.

OpenSn uses a neutron-weighted transfer matrix $S$. To reproduce that operator in
OpenMC, each scattering event from group $g$ gets a weight multiplier of
$\sum_h S_{gh}/(\Sigma_{t,g}-\Sigma_{a,g})$. A row with zero transfer is pure
removal in both models. The total and scattering cross sections here include
the correction. Its inputs come entirely from the 1D libraries.

[OpenSn](diagnostics/p0/result.json) gives **0.99078215** and
[multigroup OpenMC](diagnostics/p0/openmc.json) gives **0.99058899 ± 0.00010400**.
OpenMC 0.16.0 used 50,000 particles per batch, 600 inactive and 1,000 active batches
with seed 7139081. The two differences below add to the corrected P0 result
relative to continuous energy. Their statistical uncertainties are correlated
because the same multigroup estimate enters with opposite signs.

| Difference | Δk (pcm) | OpenMC 1σ (pcm) |
|---|---:|---:|
| OpenSn P0 minus OpenMC P0 | +19.32 | 10.40 |
| OpenMC P0 minus continuous-energy OpenMC | −180.01 | 11.89 |
| OpenSn P0 minus continuous-energy OpenMC | −160.70 | 5.77 |

Most of the 161 pcm shortfall is present in OpenMC before switching
transport methods. With the group data held fixed the two codes differ by
1.86 reported standard errors. The sign of that difference partly offsets
the larger negative shift. The latter includes the choice of 1D spectra,
energy condensation and the corrected P0 scattering approximation.

The comparison includes polygonal versus circular interfaces, spatial and angular
discretization, and Monte Carlo sampling. It cannot distinguish angular from
spatial error. The residual for this isotropic model also cannot be subtracted
from the P1 comparison as an exact correction.

## Spatial power distributions

The [midplane run](validation/mid/power_run.json) and the
[H8 run at 228 steps](validation/assembly228/power_run.json) include pin tallies.
The matching OpenMC tallies come from the continuous-energy runs used for
the eigenvalue comparisons.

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

The pinwise RMS difference is **1.190%**. The signed differences range
from −3.65% to +4.28%. The table compares the same locations in both
solutions. Pin coordinates are relative to the core center.

| Location | OpenSn factor | OpenMC factor | Difference |
|---|---:|---:|---:|
| D4 assembly mean | 1.43813 | 1.43567 | +0.17% |
| B4, OpenSn peak at (122.72264, 80.9752) cm | 1.57906 | 1.55231 | +1.72% |
| D4, OpenMC peak at (86.01456, 87.2744) cm | 1.56687 | 1.57099 | −0.26% |
| B3, largest relative difference at (136.58088, 106.25836) cm | 0.68744 | 0.65926 | +4.28% |

The RMS difference across the 193 assembly means is 1.083%. The
differences at H8 and G8 are −1.75% and −2.08%, respectively.
Both codes predict the highest assembly mean in D4. OpenSn gives less
power near the center and more near the periphery. The assembly averaging
removes some pin-to-pin variation but leaves most of the RMS difference.
Matching k alone would give little indication of this radial shift.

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

### Do 70 groups improve on 24?

The following table gives signed differences from continuous-energy OpenMC in pcm.
Within each row the spatial mesh, angular quadrature, scattering order, fine library
and weighting spectra are unchanged. The groupsets change with the number of groups.
The 24-group calculations and the P1 nested grids split at 8.13027 eV.
The default 70-group grid has different energy boundaries.

| Assembly calculation | [24 groups](validation24) | 70 groups, nearest CASMO edges | [70 groups, nested](sensitivity) |
|---|---:|---:|---:|
| H8, 228 steps | −139.30 | −146.15 | −265.64 |
| H8, 213 steps | −128.22 | −135.80 | −255.23 |
| G8, P2 and eight glass layers | −129.48 | −174.40 | — |
| G8, P1 and one glass layer | [−286.29](sensitivity/24/g8_p1/result.json) | [−328.28](sensitivity/70/g8_p1/result.json) | −438.69 |

The 24-group H8 correction count at 228 steps was recovered from the solver log.
For the three default assembly configurations the 24-group grid gives k
closer to continuous-energy OpenMC. Switching from 24 groups to the default
70 shifts k by −6.85 and −7.58 pcm in H8 and −44.92 pcm in G8. The same
change shifts the lower-resolution G8 result by −41.99 pcm.

**Changing the boundaries while keeping 70 groups moves H8 by about
119.5 pcm** at both bank positions. The nested grid retains every 24-group edge,
with extra resolution near resonances and thermal energies. It converges but misses
the accuracy target in all three runs shown. The dash denotes an untested combination.

There is a physical reason for a coarse library to perform well in this test. The
flux weighting already incorporates the effect of narrow energy structure on
material-integrated rates in the 1D problem. Increasing the number of groups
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

At fixed default energy boundaries, the combined changes increase k by **153.89 pcm**.
At 24 groups the increase is **156.81 pcm**. Refining the treatment of the poisoned
lattice has a larger effect here than the change from 24 groups to the default 70.
The full-height comparison cannot separate the contributions of radial resolution,
angular integration and scattering order.

### G8 transverse mesh refinement

![Three transverse G8 meshes at identical scale showing fuel, gap, clad, poison glass and the pin-sized CMFD overlay](figures/refinement.png)

*Figure 9. The lower pair shows a fuel pin and an adjacent poison rod. Dashed
circles trace the physical fuel and outer glass radii. White squares mark the
CMFD overlay. The colored polygons are transport cells.*

The 3D mesh uses eight sectors with equal-area polygonal interfaces. Preserving
area preserves the material inventory, but it does not preserve the angular
distribution of chord lengths. The fuel boundary of an equal-area octagon
extends about 5.4% beyond the pellet radius at a vertex. Sixteen sectors reduce
that discrepancy to 1.3%.

The [G8 slab](reference/g8_slice.xml) isolates the transverse effect at 225 cm.
All three meshes resolve the glass in eight radial layers. The second mesh
doubles the sector count. The third retains 16 sectors and adds fuel interfaces
at depths of 0.02, 0.06, 0.14 and 0.30 cm from the pellet surface. All use the
same P2 scattering, 4 × 64 quadrature, 70 groups, CMFD grid and reflecting faces.
The OpenMC slab covers 220–230 cm with reflecting ends.

Continuous-energy OpenMC gives 0.97633483 ± 0.00018744.
The last column compares successive OpenSn solutions with all physics settings fixed.

| Transverse mesh | Cells | OpenSn k | Δk from OpenMC (pcm) | Change (pcm) |
|---|---:|---:|---:|---:|
| [8 sectors](diagnostics/g8_slice8/result.json) | 5,283 | 0.97462634 | −170.85 | — |
| [16 sectors](diagnostics/g8_slice16/result.json) | 9,809 | 0.97477494 | −155.99 | +14.86 |
| [16 sectors, graded fuel](diagnostics/g8_slice_fine/result.json) | 14,081 | 0.97462942 | −170.54 | −14.55 |

The first refinement increases k by 14.86 pcm. The extra fuel rings then
lower it by 14.55 pcm. Comparing only the first and last grids would hide
both effects. These changes are small compared with the 156–171 pcm difference
from continuous-energy OpenMC. They do not explain the low eigenvalue on their
own. The same Monte Carlo estimate appears in all three rows, so its sampling
error cancels in the last column.

The full 3D G8 model has 91 axial layers. Extruding the finest transverse mesh
through the same layers would increase the cell count from 480,753 to 1,281,371.
The eight-sector 3D solve already uses 218.6 GB of host memory, so we retain
that mesh for the full-height example on class03. The slab test measures
transverse sensitivity at one elevation. It cannot establish
the axial error or the mesh error near structural interfaces.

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
| `mid` | 6 | 43.9 | 191.0 |
| `tip` | 6 | 53.7 | 190.9 |
| `assembly228` | 5 | 39.9 | 120.0 |
| `assembly213` | 5 | 38.0 | 120.2 |
| `g8` | 5 | 43.9 | 218.6 |

Times are from the driver, including setup and solve, without optional pin
postprocessing. The memory column gives the reported total host peak across the
four ranks. The higher scattering order and additional angular directions in G8
make its memory requirement substantial even though its cell count is close to H8.
The runs overlapped other work on the machine. The table indicates resource
requirements, and timings can vary with machine load. The 24-group runs used
one, six and five threads per rank for H8 at 228 steps, H8 at 213 steps and G8,
respectively. Both power calculations used six threads per rank. The eigenvalues with
and without pin tallies agree within 0.001 pcm in each case.

The `pin24`, `pin31`, `poison` and `vessel` jobs ran concurrently on class03,
with one 12-thread process per model. They took 17–23 minutes apiece, including
inactive batches. These costs apply once for the supplied compositions. Both H8 cases
use the same pin and axial slab data, and the core slices share all their
material data. The longer continuous-energy reference calculations are needed
only to repeat the comparisons.

## Conclusions

Six 1D calculations supply material data for all five problems, including
the G8 burnable poison rods. A change in bank position requires no new
cross-section calculation. The two core slices reproduce the change in k
to 3.23 pcm even though both absolute values are low by over 110 pcm.

The H8 check points to the group data and scattering treatment as the
larger contribution to the corrected P0 discrepancy. The G8 mesh study
shows that nearly equal eigenvalues on two meshes can hide compensating
changes in polygon shape and fuel resolution. Moving energy boundaries
can also have a larger effect than increasing the number of groups.

For spatial power, the two informative comparisons are the radial pattern
in the core and the axial shape in H8. Averaging over pins leaves a radial
trend in the core. Integrating over height nearly cancels the axial
differences in H8.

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
| [generate_1d.py](generate_1d.py), [assemble_xs.py](assemble_xs.py) | Generate and select 1D material data |
| [collapse.py](collapse.py), [core_data.py](core_data.py) | Condense the energy groups and assign data to core regions |
| [check_p0.py](check_p0.py), [diagnostics](diagnostics) | Matched multigroup check and saved diagnostics |
| [reference](reference), [reference_power.py](reference_power.py) | OpenMC XML inputs, eigenvalue means, standard errors and pin tallies |
| [validation](validation), [validation24](validation24) | Default and 24-group OpenSn result files |
| [sensitivity](sensitivity) | Energy grid and G8 sensitivity calculations |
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
produced the [five reference eigenvalues](reference/keff.csv) and the separate G8 slab estimate.

| Case | OpenMC | Seed | Particles per batch | Inactive batches | Active batches |
|---|---|---:|---:|---:|---:|
| `mid` | 0.16.0 | 1 | 4,000,000 | 100 | 100 |
| `tip` | 0.16.0 | 751933 | 100,000 | 300 | 1,200 |
| `assembly228` | 0.14 with low-energy speed fix | 73199430 | 100,000 | 800 | 2,000 |
| `assembly213` | 0.16.0 | 13577293 | 30,000 | 400 | 600 |
| `g8` | 0.16.0 | 69331607 | 50,000 | 500 | 1,000 |
| [G8 slab](diagnostics/g8_slice_openmc.json) | 0.16.0 | 76561397 | 25,000 | 150 | 800 |

The midplane mean comes from the symmetric core CMFD validation study. Its XML
includes the 56 distributed pin tallies. None of these full-geometry runs supplies
multigroup data. The 228-step reference is the uniform-source run from the November 2026
BEAVRS study. The remaining references come from class03. An independent tip run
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
run directories. The midplane extractor derives pin coordinates from the lattice and
queries the new model for the cell instance at each reflected position. The H8
extractor differences successive cumulative tally sums to recover the eight blocks.
It checks the mesh total against a separate global tally. Use the resulting files
in a copy of `reference/` to replot with new Monte Carlo data.

### Rebuilding the cross sections

For regrouping alone, run `python3 collapse.py` and then
`python3 check_p0.py --build` in a working copy. These steps use only NumPy,
h5py and the saved fine-group data. The H8, G8 and outer fuel libraries are
`assembly361.h5`, `g8_361.h5` and `outer_361.h5`. Their normalized flux arrays
are in `spectra.npz`, `g8_spectra.npz` and `outer_spectra.npz`, respectively.
The scripts store each material's flux from high to low energy. The group
boundaries in HDF5 are in increasing energy order.

OpenSn can run directly with the supplied libraries. To repeat all six 1D
calculations, use a working copy with OpenMC 0.16.0 and ENDF/B-VIII.0 configured.
Run the following from the example directory. Each generator creates a fresh
case directory. The last three commands replace files under `assets/`.

```bash
for model in pin16 pin24 pin31 poison vessel axial
do
    python3 generate_1d.py "$model" --threads 12 || exit 1
done
python3 assemble_xs.py
python3 collapse.py
python3 check_p0.py --build
```

All six cases use 20,000 particles per batch, 200 inactive batches and 2,000
active batches. The supplied H8 components come from the original pin and slab
calculations (OpenMC 0.14.0, 20 threads). The other four used OpenMC 0.16.0
with 12 threads per model. To reuse the supplied H8 data, omit `pin16` and
`axial` and use `python3 assemble_xs.py --reuse-h8`. To repeat only the export
for a finished model, append `--export-only` to its generator command. Retain the model's
summary and final statepoint.

The transfer estimator normalizes each nonempty analog scattering row to the
track-length total minus absorption after removing neutron multiplicity. The
same factor multiplies every moment and outgoing group, retaining neutron
multiplicity in the exported matrix. Rows with no observed scattering stay zero.
The generator reports their counts. After condensation to 70 groups, helium
has one such row in H8, two in G8 and one in the outer library. Air has five
in G8. These rows act as removal. All other materials have sampled scattering
in every coarse group. The collapse checks weighted reaction and
P0 transfer rates. Energy edges are in eV. Macroscopic cross sections are in
inverse cm. Transfer data use incident group, outgoing group and moment order.

### Repeating the mesh and multigroup checks

Use fresh directories for each diagnostic. In the OpenSn environment, run the
following from the example directory.

```bash
example=$PWD
for model in g8_slice8 g8_slice16 g8_slice_fine
do
    mkdir "$model" || exit 1
    (cd "$model" && BEAVRS_CASE="$model" mpirun -np 4 "$OPENSN" -i "$example/beavrs.py") || exit 1
done
mkdir h8-p0
(cd h8-p0 && BEAVRS_CASE=assembly228 BEAVRS_P0=1 mpirun -np 4 "$OPENSN" -i "$example/beavrs.py")
```

For the matched OpenMC run, use the OpenMC Python environment in a separate
shell. This run uses only the P0 library. It needs no continuous-energy data.

```bash
mkdir h8-mg
(cd h8-mg && python3 ../check_p0.py --threads 4)
```

### Mesh and material files

The `material_map.npz`, `g8_map.npz` and `g8_p1_map.npz` files hold physical
interface heights in `axial_edges_cm` and material IDs in `block_ids[layer, column]`.
Columns correspond to zero-based BlockIDs in `base.vtu`, `g8.vtu` and
`g8_p1.vtu`, respectively. The two finer G8 meshes follow the same convention.
The core uses `core.obj.gz` with `blocks.json`. The keys in
[core_materials.json](assets/core_materials.json) are the region names. Their
values are the benchmark material numbers at the midplane. The driver changes
only the bank D interiors for the tip slice.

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
python3 figures/plots.py geometry elevations resonance convergence comparison midplane axial refinement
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
