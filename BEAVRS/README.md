# BEAVRS quarter-core slices and full-height fuel assemblies

How closely can a 70-group discrete ordinates calculation reproduce continuous-energy
pin powers using cross sections generated in **local cells and slabs**?
This example solves five BEAVRS problems on four GPUs with Cartesian CMFD acceleration.
The largest absolute eigenvalue difference is **24.92 pcm**. The midplane pin-power
RMS difference is **0.581%**, and the H8 axial profile differs by **0.350% RMS**.
The largest local discrepancies occur near the core perimeter and the fuel ends.

> **Scope of the example**
> The mesh, cross-section preparation, solver settings and OpenMC comparisons
> were chosen for this benchmark. They do not necessarily reflect a production
> reactor analysis workflow.

[Run the example](#running-opensn) · [Eigenvalues](#eigenvalues-and-convergence) ·
[Power distributions](#spatial-power-distributions) · [Build the libraries](#rebuilding-the-cross-sections)

**Explore the solutions** · [Quarter core](figures/midplane.html) ·
[H8 in 3D](figures/h8.html) · [Pin errors by assembly and height](figures/errors.html)

Download any HTML file and open it in a browser. Each viewer works offline.
The [saved results](validation) and [OpenMC comparisons](reference) also support
analysis on a laptop without either transport code installed.

![Stepped three-dimensional cutaway of the G8 fuel assembly and cross sections of its fuel, poison and guide sites](figures/g8.png)

*Figure 1. G8 contains 264 fuel pins and 16 fixed burnable poison rods. The rendering uses
the full OpenMC lattice and physical radii at an active-fuel elevation. Successive rows
are cut at different heights to expose the materials. The colors and exposed lengths
illustrate construction. Coolant, spacer grids and the rest of the axial stack are omitted.*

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
| [`assembly228`](reference/assembly228.xml) | 3D quarter of H8 | 1.6% fuel, bank D at 228 steps | 463,770 | 7,047 |
| [`assembly213`](reference/assembly213.xml) | 3D quarter of H8 | Same fuel, bank D at 213 steps | 463,770 | 7,128 |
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
23.72891 cm of active fuel. Both meshes have 5,153 base polygons and 90 axial layers.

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

[Seven 1D calculations and one small 2D lattice](generate_1d.py) use the benchmark [materials](assets/materials.xml)
and ENDF/B-VIII.0 data with temperature interpolation. Each uses 20,000 particles per
batch, 200 inactive and 2,000 active batches. The core and full-height OpenMC
calculations supply validation data only. Reusing a library at another rod
position requires no new full-geometry Monte Carlo calculation.

| Model | Geometry and boundary conditions | Data retained | Seed |
|---|---|---|---:|
| `pin16` | Cylindrical 1.6% fuel pin | Fuel, gap, clad, moderator | 63010003 |
| `pin24` | Cylindrical 2.4% fuel pin | Fuel, gap, clad, moderator | 63010011 |
| `pin31` | Cylindrical 3.1% fuel pin | Fuel, gap, clad, moderator | 63010012 |
| `poison` | Cylindrical G8 poison rod surrounded by a fuel annulus | Air, stainless steel, glass | 63010015 |
| `vessel` | Reflected slab with fuel, water and two steels | SS304, carbon steel | 63010008 |
| `axial` | Layered H8 slab with vacuum ends | SS304, Inconel and the lower nozzle region | 63020001 |
| `baffle` | Six fuel periods driving a steel and water slab | Baffle steel, gap water and reflector water | 63010008 |
| `absorber` | Reflected 2D control rod with eight neighboring 1.6% pins | Ag–In–Cd for both H8 rod positions | 63020001 |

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

The baffle model preserves the cross-sectional inventory of each 3.1% pin in a
sequence of plane layers. The assembly edge and water gap precede 2.2225 cm of
steel and 16.73324 cm of water. The inner end reflects and the outer end is
vacuum. [The core map](core_data.py) distinguishes the gap and bulk reflector
spectra even though both are borated water. The two slices use the same 18
datasets. Guide tubes and interior water use the 2.4% environment. Bank D tip
steel uses the poison-cell SS304 data.

**The H8 absorber is the only 2D cross-section calculation.** A single
control rod occupies the center of a 3 × 3 array of sites. Its Ag–In–Cd
radius is 0.38227 cm. The helium gap ends at 0.38608 cm, the stainless
steel at 0.48387 cm and the guide tube at 0.60198 cm. The eight adjacent
pins contain 1.6% fuel. Reflection on all six faces removes net leakage.
The explicit rod captures the flux depression inside the absorber when
weighting the absorption cross section.

[Both H8 cases](geometry.py) use the same Ag–In–Cd data from
`absorber_70.h5` and the same 1D data from `h8_p1.h5` for every other
material. All fuel data come from 1D cylindrical cells. Moving bank D
changes the geometry without requiring a new cross-section calculation.

### From fine groups to 70 transport groups

The three fuel cells use [600 fine energy groups](assets/grid600.txt) with
additional resolution in the resonance range. The other five models use SHEM-361.
The 70 transport bands have edges near [CASMO-70](assets/casmo70.txt), snapped
to SHEM boundaries shared by both fine grids. The library stores scattering
moments through P3. The OpenMC export rescales each sampled scattering row
to the track-length estimate of total minus absorption after accounting for
neutron multiplicity. Where the scattering tally is empty the row stays zero,
so the unrepresented scattering acts as removal. This affects one helium band
in H8, two helium bands and five air bands in G8.

For a material $m$ and coarse group $G$, [condensation](collapse.py) uses

$$
\Sigma^m_{r,G} = \frac{\sum_{g\in G} \Phi^m_g \Sigma^m_{r,g}}
                         {\sum_{g\in G} \Phi^m_g}.
$$

Each scattering moment is summed over outgoing groups before applying the
incident weights. Fission spectrum probabilities are summed over receiving
groups. Structural and absorber data use the local OpenMC track-length spectra.

Fuel, gap, cladding and water use material-integrated fluxes from a
[600-group P3 radial transport solve](refinement/pin.py) with a white outer
surface. A [superhomogenization (SPH) iteration](refinement/build.py)
matches those fine-group reaction rates on the 70-group grid. Let $T_{mG}$ be
the summed fine flux and $F_{mG}$ the current coarse flux. The update is

$$
\mu_{mG}^{\rm new} = \frac{T_{mG}}{F_{mG}}
                   \frac{\sum_n F_{nG}}{\sum_n T_{nG}} .
$$

The group normalization fixes the free scalar in the SPH factors. Each factor
multiplies the macroscopic response coefficients and incident scattering rows
of its material. The fission spectrum is unchanged. The iteration checks the
largest relative factor update below $2\times10^{-8}$, the largest relative
flux-product error below $10^{-7}$ and pin eigenvalue agreement within $10^{-8}$.
The 600-group calculation uses 24 fuel rings graded toward the pellet surface,
two gap rings, six cladding rings and 24 moderator rings. The coarse calculation
uses 12, 1, 3 and 12 rings respectively.

The SPH factors depend on scattering order. The slices load the P3 libraries
for all three enrichments. The H8 and G8 assemblies use the P1 and P2 libraries,
respectively. This procedure preserves the isolated pin response for its training
spectrum. Leakage and exchange between unlike neighboring assemblies still
change the spectrum in the application.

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
| Polar × azimuthal counts | 8 × 64 | 8 × 64 | 8 × (64, 32, 16, 24) |
| Discrete directions | 256 in x-y | 512 | 512, 256, 128, 192 |
| Groupset starts, zero based | 0, 13, 25, 36, 47, 58 | 0, 35 | 0, 18, 35, 53 |
| CMFD energy groups | 5 | 8 | 8 |

The transport discretization uses piecewise linear discontinuous (PWLD) elements,
Gauss–Legendre and Chebyshev product quadrature, polar angle aggregation and GPU
AAH sweeps. Energy groups run from fast to thermal. G8 uses a separate azimuthal count for each groupset in this order, limiting storage for angular fluxes. Each groupset takes one classical
Richardson sweep per update. The inner iteration limit printed in the log is expected
for this configuration. Power iteration drives convergence of the coupled problem.

### Cartesian CMFD overlay

Every default case uses CMFD. In the fuel, the lateral overlay follows the pin lattice.
The core extends the overlay into the reflector with roughly pin-sized cells.
The assembly overlay has 9 × 9 lateral cells, including the partial rows along the
symmetry planes. The transport mesh retains every physical interface and limits axial
layers to 6 cm. CMFD combines the 0.00004 cm interval in H8 at 228 steps and the
0.038 cm interval near the base of the G8 poison with adjacent layers.

At the first spacer grid in H8, the spectrum and the local power change
rapidly where Inconel displaces water. [The H8 mesh](geometry.py) splits
the 2.7959 cm interval from the grid bottom to the guide tube dashpot
plane into three equal layers. They share one CMFD interval and one power
tally interval. This preserves the OpenMC scoring boundaries and the
coarse mesh while resolving the spacer in the transport sweep.

OpenSn assigns transport cells to coarse cells by centroid and sums currents on
the actual fine faces. The fraction of interface area away from an overlay plane
was 34.67% in the core and about 0.40% in the assemblies. CMFD collapses to five
or eight groups for its correction. The next transport update still resolves all
70 groups.

## Eigenvalues and convergence

The signed difference is $10^5(k_{\rm OpenSn}-k_{\rm OpenMC})$ in pcm.
Positive values mean that OpenSn predicts a higher multiplication factor.
The uncertainties are one standard error of the continuous-energy OpenMC
estimate. They exclude uncertainty in the cross-section libraries and the
effects of model reduction.

| Case | OpenSn | OpenMC | OpenMC σ (pcm) | Δk (pcm) | Iterations | CMFD updates |
|---|---:|---:|---:|---:|---:|---:|
| Midplane | 1.00605113 | 1.00587970 | 4.21 | +17.14 | 79 | 78 |
| Rod tips | 1.00382520 | 1.00362480 | 8.07 | +20.04 | 79 | 78 |
| H8, 228 steps | 0.99252825 | 0.99238911 | 5.77 | +13.91 | 86 | 85 |
| H8, 213 steps | 0.99211568 | 0.99186653 | 19.71 | +24.92 | 85 | 84 |
| G8 | 0.97133827 | 0.97144649 | 11.61 | −10.82 | 81 | 80 |

![Differences in k and one standard error for each of the five states](figures/comparison.png)

*Figure 4. The shaded band marks the stricter 20 pcm study goal. All five
absolute differences fall below the 50 pcm example check. Three are below 20 pcm.*

The change from the midplane to the rod tips is −222.59 pcm in OpenSn and
−225.49 pcm in OpenMC. In H8, moving bank D from 228 to 213 steps
reduces $k$ by **41.26 pcm** in OpenSn. The [fixed OpenMC reference
pair](reference/keff.csv) gives a decrease of 52.26 ± 20.54 pcm. These
values measure changes in $k$. The uncertainty combines the two independent
OpenMC standard errors in quadrature.

A second OpenMC 0.16.0 pair used 100,000 particles per batch, 800 inactive
and 2,000 active batches, with the source distributed over the active fuel.
Seeds 73199467 (228 steps) and 13577317 (213 steps) gave $k$ values of
0.99239496 and 0.99212865. The corresponding OpenSn differences are
+13.33 and −1.30 pcm. This pair gives a decrease of 26.63 ± 8.35 pcm.
The spread between OpenMC estimates limits how precisely we can assess
the effect of rod motion.

![Relative eigenvalue change and fission source change on a logarithmic scale through the final power iteration](figures/convergence.png)

*Figure 5. Changes reported by the [class03 runs](figures/iterations.csv). The two
core histories nearly coincide. The line connects the printed samples. The final
verification sweep is included in the solver count.*

The iteration tolerances are $10^{-6}$, with a limit of 300 power iterations.
The plots show successive changes, whereas the stopping tests also account for
the estimated convergence rate. The eigenvalue can appear stationary while the
source shape still changes. A final transport update without acceleration passed
in all five cases. The largest relative flux change was $5.76 \times 10^{-8}$.
The absolute neutron imbalance divided by production was below $10^{-11}$ in every saved result.

## Spatial power distributions

The [midplane](validation/mid) and [H8 at 228 steps](validation/assembly228)
include pin tallies. The power comparisons use independent OpenMC runs pooled
by active history count. Their sampling plans differ from those for the
eigenvalues above.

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
carry no absolute thermal power normalization.

| Distribution | RMS | Maximum absolute error | Weight outside ±1% |
|---|---:|---:|---:|
| Midplane assembly means | 0.493% | 1.067% | 1.55% |
| Midplane pins | 0.581% | 1.972% | 7.23% |
| H8 pins integrated over height | 0.031% | 0.074% | 0.00% |
| H8 axial profile | 0.350% | 0.927% | 0.00% |
| H8 individual pin segments | 0.363% | 2.668% | 0.80% |

The axial profile weights intervals by height. Segment statistics use the
product of height and reflection multiplicity. These are engineering
comparisons for the specified reduced models. They do not qualify a method
for reactor operation. Full-core depletion, feedback, operating measurements
and uncertainty propagation are outside the example.

### Midplane pin map

![Midplane OpenSn and continuous-energy pin powers with their signed relative differences](figures/midplane.png)

*Figure 6. Both power maps use the same color scale. [Inspect a pin](figures/midplane.html)
to see its assembly, coordinates, power and estimated OpenMC tally uncertainty.*

The solvers agree on D4 as the highest-power **assembly**. Their highest-power
**pins** are in different assemblies. OpenSn's maximum is 1.57573 in B4 and
OpenMC's is 1.56955 in D4, a difference of +0.394% in magnitude. At the
OpenMC peak location, OpenSn differs by −0.231%. At the OpenSn peak location
the difference is +1.066%.

![Quarter-core locations and signed errors versus reference power for pins outside one percent](figures/errors.png)

*Figure 7. The map shades every pin within 1% in gray. The scatter plot shows
one point per simulated quarter-core site outside the band. The headline
count includes the reflected copies.*

Of the 50,952 fuel pins, 3,684 differ by more than 1%. All are within 2%.
The 99th percentile absolute error is 1.358%. The largest absolute difference
occurs in H7 at 0.711 times mean power. OpenSn tends to predict less
power around the center and more near parts of the reflector. Among the
hottest tenth of pins by OpenMC power, 256 of 5,096 differ by more than 1%,
with a maximum of 1.566%.

Two independent OpenMC midplane tallies differ from each other by 0.804% pin
RMS using the second run as denominator. This gives a scale for run-to-run
variation. The plotted differences include that uncertainty. No estimated
noise term is subtracted, and low-power pins remain in the statistics.

### H8 through the active fuel

![OpenSn power along H8 pins and comparison of the axial profiles](figures/axial.png)

*Figure 8. The rendering compresses height by a factor of 16. Each staircase
uses its own axial grid. The lower panel compares only intervals with shared
edges. The gold band estimates one standard error from 80 OpenMC tally blocks.*

[Move the cut plane through H8](figures/h8.html). The 66 OpenSn tallies
along the fuel and 45 active OpenMC bins have 19 common intervals. Power is summed
between common edges, divided by interval height and normalized to a single
mean over the 365.76 cm active length. Renormalizing each plane independently
would remove the axial variation under study.

![Integrated and interval-wise H8 pin errors in 19 shared axial intervals](figures/intervals.png)

*Figure 9. Each label gives the number of fuel pins outside ±1% and the signed
error of the worst pin. The first panel integrates over height. The others
descend from the fuel top. [Explore the residuals](figures/errors.html) with a
different threshold or compare the two peak locations.*

**The two solvers locate the H8 peak in the same pin and axial interval.**
At quarter pin 43, between 208.134 and 254.616 cm, the mean linear power
factor is 1.55482 in OpenSn and 1.55837 in OpenMC, a difference of −0.228%.
Every segment at or above the OpenMC mean agrees within 0.712%. All
264 height-integrated pin powers agree within 0.075%.

### Power near the ends of the fuel

**All 19 axial means agree within 1% and all 5,016 pin segments within 3%**
against the pooled reference. The largest axial difference is +0.927% at
the second spacer (98.025–103.740 cm). The most difficult individual pin
is much closer to the bottom of the fuel. Between 39.958 and 40.520 cm,
quarter pin 11 has an OpenMC power factor of 0.131. OpenSn predicts
2.668% more power there. The estimated relative OpenMC standard error
at that location is 0.667%.

![H8 segment differences and sampling uncertainty in four end intervals](figures/fuel_ends.png)

*Figure 10. Each blue point represents one of 72 sites in the modeled
quarter. The diamonds show the signed error of the mean in each interval.
The green points use an additional symmetry check. Median SE estimates
the relative OpenMC standard error across the 72 quarter sites. The
last column counts all reflected pins outside ±3% using the blue comparison.*

The three lower rows span the fuel bottom through the first spacer.
The upper row covers the final 1.870 cm below the absorber. Their combined
height- and multiplicity-weighted pin RMS difference is **0.795%**.
From 37.1621 to 39.9580 cm in the first spacer, the mean difference is
+0.526%. At the opposite end the mean difference is −0.699%.

[The end analysis](figures/ends.py) checks that exchanging x and y preserves
the H8 lattice, transverse boundary planes and pin weights. Averaging the
two equivalent OpenMC sites reduces the maximum pin-segment difference
to 1.720% and preserves each plane mean. The reported errors and pass counts
use the original quarter-assembly reflections alone, with no power cutoff.

The maximum depends on the Monte Carlo sample. Leaving out one seed at a
time gives maxima from 2.369% to 3.128%. Six of these seven comparisons
stay below 3%. Omitting seed 73199531 leaves four reflected segments over
3%. The pooled result therefore meets the target, with limited margin
relative to the sampling uncertainty.

## Computational cost

These are individual observed runs on `class03`. Each used four NVIDIA RTX PRO
6000 Blackwell Server Edition GPUs and four MPI ranks. The solver reported MPICH 4.3.2,
Python 3.13.17 and SuperLU_DIST in the validation environment. The installed OpenSn
executable reported `1.0.1+g91f25a2.dirty`. Its build record identifies GPU source
`91f25a26a` with local modifications and diffusion source `293ddd158`. The executable
SHA-256 was `8e6988ed5aed4dec02f00f16edebf74fa708205232ac13de6b306af0c412ace2`.
A clean checkout at the displayed commit alone may differ.

| Case | Elapsed (min) | Peak host memory across four ranks (GB) |
|---|---:|---:|
| Midplane | 41.4 | 192.1 |
| Rod tips | 42.3 | 191.7 |
| H8, 228 steps | 82.6 | 225.8 |
| H8, 213 steps | 85.3 | 233.4 |
| G8 | 41.7 | 245.3 |

Both four-rank H8 calculations use a 2 × 2 transverse KBA
partition with cuts at 4.5 pin pitches in both directions. Each rank owns
complete axial columns. The average ratio of ghost cells to owned cells
is 3.68%. The other cases
use ParMETIS. The partition determines which rank owns each cell. Both
H8 states retain the same angular quadrature and transport group structure.

Times cover driver setup and solution through the balance calculation.
The optional pin integrations follow the timer. The large host memory
footprint is one reason to run the cases sequentially. Check the shared
host memory limit and other jobs before launching. Free GPU memory alone
does not establish that the case will fit.

## Reproducing the results

### Checking the saved results

From the BEAVRS directory, use Python 3.11 or later with NumPy, h5py and pytest.
The reference files are local. These commands require no MPI or GPU.

```bash
python3 compare.py validation
python3 figures/power.py
python3 figures/ends.py
python3 -m pytest -q test_beavrs.py
```

[compare.py](compare.py) checks the case, group count, angular resolution,
cross-section provenance, convergence, source change, CMFD corrections and
neutron balance. It reports the signed eigenvalue difference and fails at
an absolute difference of 50 pcm or more. The tests check geometry against the
OpenMC inputs, group boundaries and material assignments, integrated power,
symmetry and agreement with the saved continuous-energy tallies. With the
OpenMC Python package installed, an additional test checks the 2D absorber
cell against the H8 radii and material assignments.

### Running OpenSn

Use a CUDA build with CMFD, ParMETIS, a parallel PETSc direct solver such as
SuperLU_DIST, NumPy and mpi4py. Use the MPI and Python environment matching
the build. Set `OPENSN` to the console executable. On class03 use the
`opensn/gcc-cuda/16.2.0` module. The following commands reproduce all
five solves with power tallies on the two matched problems.

```bash
OPENSN_NUM_THREADS=6 python3 run.py --pin-power --output results mid
OPENSN_NUM_THREADS=5 python3 run.py --pin-power --output results assembly228
OPENSN_NUM_THREADS=5 python3 run.py --output results tip assembly213 g8
python3 compare.py results
```

Each invocation runs the cases sequentially with four MPI ranks. The driver
requires a fresh output subdirectory per case. For just one case use
`python3 run.py --output first g8`. For a different number of GPUs use
`--ranks` with one rank per GPU. Inspect memory availability before changing
the decomposition. Each directory contains a log and `result.json`.

The two power runs also write `pin_power.npz`. The arrays `xy[pin, coordinate]`
and `z[edge]` are in cm. The array `power[layer, pin]` contains unnormalized
full-pin integrals in increasing elevation order. H8 sums the three refined
layers into one tally between 37.1621 and 39.9580 cm. The 2D integral is per unit
height. The scalar `quarter_total` holds the integral before symmetry correction.
For a direct console run, set `BEAVRS_CASE` and optionally `BEAVRS_PIN_POWER=1`
in a new working directory. The default case is `assembly228`.

### Rebuilding the cross sections

All seven 70-group HDF5 libraries needed by OpenSn are included in [assets](assets).
The following optional workflow starts with [materials.xml](assets/materials.xml),
the local geometries and the energy edges. It does not read the validation solutions.
Use the OpenMC executable and Python package with `OPENMC_CROSS_SECTIONS`
pointing to the ENDF/B-VIII.0 data index. The radial response kernel requires
a C++17 compiler. The command below uses GCC and OpenMP on Linux.

```bash
example=$PWD
mkdir xs-build
(
    set -e
    cd xs-build
    for model in pin16 pin24 pin31 poison axial vessel baffle absorber
    do
        python3 "$example/generate_1d.py" "$model" --threads 12
    done
    g++ -std=c++17 -O3 -shared -fPIC -fopenmp "$example/refinement/chord.cpp" -o chord.so
    OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=6 \
        python3 "$example/refinement/build.py"
)
```

The final libraries are `h8_p1.h5`, `g8_p2.h5`, `h8_p3.h5`, `g8_p3.h5`,
`outer_p3.h5`, `absorber_70.h5` and `baffle_70.h5`. Other HDF5 files in the
build directory are intermediates. To use newly generated data, replace only these seven files
in a separate copy of `assets/`. Preserve each model's summary and final
statepoint for `--export-only`. The supplied axial data were generated with
OpenMC 0.14 and the other models with 0.16. Sampling and library versions
can change the results.

### Running the OpenMC references

The supplied XML files have the geometry, settings and tallies for their
corresponding states. Use a separate directory for each run. For example,

```bash
mkdir openmc-tip
cp reference/tip.xml openmc-tip/model.xml
(cd openmc-tip && openmc -s 32)
```

The combined estimator in the final statepoint supplies the eigenvalue.
The following histories produced [keff.csv](reference/keff.csv).


| Case | OpenMC | Seed | Particles per batch | Inactive batches | Active batches |
|---|---|---:|---:|---:|---:|
| `mid` | 0.16.0 | 1 | 4,000,000 | 100 | 100 |
| `tip` | 0.16.0 | 751933 | 100,000 | 300 | 1,200 |
| `assembly228` | 0.14 with low-energy speed fix | 73199430 | 100,000 | 800 | 2,000 |
| `assembly213` | 0.16.0 | 13577293 | 30,000 | 400 | 600 |
| `g8` | 0.16.0 | 69331607 | 50,000 | 500 | 1,000 |

The power comparisons use additional OpenMC runs. The two midplane
checkpoints have 400,000 particles per batch, 500 inactive batches, and
1,000 and 1,250 active batches for seeds 3476197 and 3476201. Their unnormalized
tallies are pooled with weights 4 and 5 for a total of 900 million active histories.

The H8 power reference pools **2 billion active histories** from seven
independent seeds. Each run used 100,000 particles per batch and 800
inactive batches. The materials, geometry and tallies match.

| Seeds | OpenMC | Active batches per run | Source |
|---|---|---:|---|
| 73199429, 73199430 | 0.14 with low-energy speed fix | 2,000 | Two initial axial distributions |
| 73199467, 73199489 | 0.16 | 2,000 | Uniform in fissionable fuel |
| 73199509, 73199531, 73199557 | 0.16 | 4,000 | Uniform in fissionable fuel |

The H8 calculation averages raw scores across 80 blocks of 25 million
histories before normalizing. A 4,000-batch run contributes twice as much
as a 2,000-batch run. The array `block_seed` records the seed of each block
in order. The estimated standard errors use variation across normalized
blocks. Correlation between successive source generations can affect them.
The midplane estimate neglects correlations between reflected sites.

To regenerate the power comparisons with the same sampling plans, use
a separate shell with the OpenMC Python package and shared library. The
preparation commands create one directory per seed. Use an OpenMC installation
compatible with the source syntax in each case. The script checks run metadata
before combining extracted tallies.

```bash
python3 pool_power.py mid --prepare
python3 pool_power.py assembly228 --prepare
for seed in 3476197 3476201 73199429 73199430 73199467 73199489 73199509 73199531 73199557
do
    (cd "$seed" && openmc -s 16) || exit 1
    case "$seed" in
        347*) model=mid ;;
        *) model=assembly228 ;;
    esac
    python3 reference_power.py "$model" "$seed" || exit 1
done
python3 pool_power.py mid
python3 pool_power.py assembly228
```

[reference_power.py](reference_power.py) identifies each midplane tally by
its cell instance at the physical pin coordinate. For H8 it checks the mesh
sum against the global tally and differences successive cumulative
scores to obtain eight or sixteen equal-history blocks per seed. The pooled files are written in the
current directory. Use them in a copy of `reference/` to replot.

### Mesh and material files

The `material_map.npz` and `g8_map.npz` files hold physical interface heights
in `axial_edges_cm` and material IDs in `block_ids[layer, column]`. Columns
correspond to zero-based BlockIDs in `base.vtu` and `g8.vtu`. The core uses
`core.obj.gz` with `blocks.json`. The keys in
[core_materials.json](assets/core_materials.json) are the region names. Their
values are the benchmark material numbers at the midplane. The driver changes
only the bank D interiors for the tip slice.

### Displaying the interactive maps on a website

Each viewer is a standalone HTML page. Serve [midplane.html](figures/midplane.html), [errors.html](figures/errors.html) or [h8.html](figures/h8.html) as `text/html` on a static site, link to it directly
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

The static plots use NumPy, h5py and Matplotlib. All three HTML viewers use only local data. The analysis reads the
bundled arrays, so it can run on a laptop. To analyze a rerun, use a copy of
this directory and replace the five `validation/<case>/result.json` files and the two `pin_power.npz` files
with the corresponding outputs from the `run.py` commands.

```bash
python3 figures/power.py
python3 figures/ends.py
python3 figures/plots.py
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
