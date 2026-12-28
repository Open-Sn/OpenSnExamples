# ICF Target Chamber

**Uncollided and collided neutron flux of a 14.1 MeV point source in a NIF-like target
chamber with 52 open ports, compared with continuous-energy Monte Carlo**

## Summary

This example follows the 14.1 MeV DT neutrons of an inertial confinement fusion (ICF) shot
from the target at the centre of a target chamber, through the aluminum wall and the borated
concrete shield of the chamber, and into the air around it. The chamber is a sphere of 10 m
diameter, like the target chamber of the National Ignition Facility (NIF), crossed by 52
cylindrical ports through which the neutrons stream out without colliding. Beyond the shield,
the uncollided flux in the beams of the ports is several hundred times the uncollided flux
behind the concrete, and the total flux in the beams about ten times the total flux behind it;
the edges of these beams are a few centimetres wide.

A discrete-ordinates calculation of a point source in this geometry would be dominated by ray
effects. OpenSn therefore computes the uncollided flux of the source by ray tracing through the
material interfaces of the mesh, and solves for the collided flux alone by discrete
ordinates, with the first collisions of the uncollided flux as its source. The chamber is
symmetric about the three coordinate planes, so the model is one octant with the source at
its corner and reflecting boundaries on the three planes. The multigroup cross sections were
generated for this problem with OpenMC from ENDF/B-VIII.0 data, and the results are compared
with a continuous-energy OpenMC calculation of the whole chamber.

The main findings are:

- The uncollided flux of OpenSn agrees with semi-analytic integrals to 0.01% in the cavity, the
  wall and the shield and to 0.17% in the air, on the fine mesh that refines the edges of the
  port beams. The uncollided flux of OpenMC agrees with them to its standard error.
- On the fine mesh (1,299,969 tetrahedra) with 512 directions, run on a cluster, the total flux
  agrees with OpenMC to 1.1% in the cavity, 0.01% in the wall, 0.2% in the shield and 0.2% in
  the air, and the leakage to 0.5%. The absorption, (n,2n), (n,γ) and (n,α) rates agree to 1.6%
  in every block.
- On the medium mesh (125,189 tetrahedra) with 144 directions, on one node, the total flux and
  the reaction rates agree with OpenMC to 1.1% in the cavity, the wall and the shield, but the
  flux in the air and the leakage are 4.4% low: the cells of this mesh are too large for the
  ports and their beams.
- On the fine mesh with 512 directions, the flux agrees with OpenMC to 2.0% RMS along the axis
  of a port, 2.8% through the shield and 4.9% across the beam of a port. On the medium mesh the
  first two are 2 to 4%, but its cells smear the edges of the beam (41% RMS across it).
- Discrete ordinates alone, on the medium mesh with 144 directions but without the uncollided
  flux, misses the beams of the ports: across the beam of a port it gives a peak about 2° wide,
  4.6 times the flux of the beam and 1.4° off its axis, where the beam is 5.4° wide with a
  constant flux, and along the axis of the port beyond the shield it is 1.5 to 2.7 times too
  high.
- On one 32-core node, the medium-mesh calculation takes 20 minutes and 74 GB. The fine-mesh
  calculation with 512 directions takes 1 h 45 min and 3.9 TB on 960 ranks (10 nodes). These
  are the times of the two stages. The uncollided flux, ray traced from every cell through the
  material interfaces of the mesh, is 0.3 to 2% of the cost.

## Contents

- [Problem description](#problem-description)
- [Nuclear data](#nuclear-data)
- [Transport model](#transport-model)
- [Results](#results)
- [Comparison with continuous-energy Monte Carlo](#comparison-with-continuous-energy-monte-carlo)
- [Discussion](#discussion)
- [Conclusions](#conclusions)
- [Appendix: reproducing the results](#appendix-reproducing-the-results)

## Problem description

### Geometry

The chamber is a vacuum sphere of radius 500 cm with a 10 cm aluminum wall and a 40 cm borated
concrete shield, in air up to a radius of 800 cm, where the boundary is vacuum. These are the
diameter, the wall and the shield of the NIF target chamber: a 10 m diameter aluminum sphere
[[1]](#references) with a 10 cm aluminum wall surrounded by 40 cm of borated concrete
[[2]](#references).

The NIF chamber has 48 laser-beam ports on four cones at polar angles of 23.5°, 30°, 44.5°
and 50° from each pole [[3]](#references), 24 direct-drive ports and 120 diagnostic ports
[[2]](#references). This model keeps the 48 beam ports, on the same cones (4, 4, 8 and 8
ports per cone and hemisphere), with a radius of 25 cm, and adds 4 ports of radius 40 cm on the
equator; the other ports are not modeled. The port radii, the azimuths of the ports and the
equatorial ports are choices of this example, which is why it is called NIF-like. Every port
is a cylinder whose axis passes through the centre, open through the wall and the shield. The
arrangement is symmetric about the three coordinate planes.

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="assets/geometry-dark.png">
  <img alt="The chamber in the half-plane of azimuth 45 degrees" src="assets/geometry-light.png">
</picture>

*Figure 1. The chamber in the half-plane of azimuth 45°, which contains the axes of a 23.5°
port, a 50° port and an equatorial port.*

*Table 1. Blocks of the mesh, regions and materials.*

| Block | Region | Material, density [g/cm³] |
| --- | --- | --- |
| 1 | `r < 500 cm`, and the ports through the wall and the shield | vacuum |
| 2 | wall, `500 < r < 510 cm` outside the ports | aluminum alloy 5086, 2.66 |
| 3 | shield, `510 < r < 550 cm` outside the ports | borated Portland concrete, 2.3 |
| 4 | air, `550 < r < 800 cm` | dry air, 0.001205 |

### Materials

Compositions are from the PNNL compendium of material compositions [[4]](#references), by
weight:

- **Wall.** Aluminum alloy 5086-O (compendium material 12): 94.65% Al, 4.0% Mg, and Mn, Fe, Si,
  Cr, Zn, Ti, Cu.
- **Shield.** Portland concrete (compendium material 108, 2.3 g/cm³) with 1% of natural boron
  added; the boron content of the NIF shield is not given in the sources used here, so 1% is
  a choice of this example. Hydrogen uses the S(α,β) data of hydrogen in water.
- **Air.** Dry air near sea level (compendium material 4).

All materials are at 293.6 K. [openmc_reference.py](openmc_reference.py) gives the complete
compositions.

### Source

The source is a point at the centre of the chamber that emits 1 neutron/s isotropically at
14.1 MeV. All results are per neutron of this source, for the whole chamber.

## Nuclear data

### Energy groups

The example uses the 64 groups of the [Tokamak](../Tokamak_Fusion_Engineering/README.md) and
[ICF hohlraum](../ICF_Fusion_Engineering/README.md) examples, from 0 to 14.191 MeV. Groups are
numbered from high to low energy, and group 0, from 13.84 to 14.191 MeV, holds the source. The
flux of each material in the chamber, summed over four ranges of groups, is distributed as
follows:

| Groups | Energies | Share of the flux (wall / shield / air) |
| --- | --- | --- |
| 0 | 13.84 to 14.191 MeV, the source group | 15% / 10% / 30% |
| 1 to 35 | 116.79 keV to 13.84 MeV | 51% / 49% / 48% |
| 36 to 50 | 167.02 eV to 116.79 keV | 25% / 27% / 15% |
| 51 to 63 | below 167.02 eV | 9% / 14% / 7% |

Little of the flux is thermal: the boron absorbs the neutrons as they slow down, and less than
1% of the flux in each material is below 0.53 eV. Upscattering reaches group 50 (167 to 354 eV)
at most, in the concrete, where it is 1e-8 of the scattering of a group; in the aluminum and the
air it stops at groups 54 and 55. [chamber.py](chamber.py) therefore solves groups 0 to 49,
which receive no upscattering, and groups 50 to 63 as two groupsets.

### Group cross sections

[generate_xs.py](generate_xs.py) tallies the cross sections of each material in the chamber
itself, with the point source, the geometry and the materials of the OpenMC reference: each
material is weighted by its own spectrum in the problem. The run has 2e8 histories. The median
relative standard error of the total cross sections is 3e-4 to 3e-3, and 3 groups of the
aluminum and 7 groups of the air, thermal groups with almost no flux, are above 1%. The group-0
total cross sections agree with the continuous-energy values at 14.1 MeV to 1e-4 (aluminum) and
6e-4 (concrete).

The library, `materials_64g_p3.h5`, holds the total and absorption cross sections, the
neutron-production scattering matrices to order P3, without transport correction, and the
(n,2n), (n,γ) and (n,α) cross sections, used for the reaction rates. The
matrices are tallied with OpenMC's consistent estimator and count both neutrons of an (n,2n)
reaction, so the P0 scattering cross section is the total minus the absorption plus the (n,2n)
cross section. In the library this holds to 5e-4 of the total cross section, the (n,2n) cross
section being a separate tally; without the (n,2n) term the difference reaches 8e-3. A `void`
entry with zero cross sections is used for the cavity and the ports.

## Transport model

### Uncollided and collided flux

[chamber.py](chamber.py) runs both stages:

1. The uncollided flux of the source is ray traced from every cell to the source through the
   material hull of the mesh, the triangles between blocks, which every rank holds
   (`method="ray_trace"`, `ray_tracer="material_hull"`). The flux of each cell is corrected so
   that its absorption and its leakage balance the neutrons that enter it. The cells around the
   source are integrated exactly over direction (`exact_near_source_leakage=True`).
2. The collided flux is solved by discrete ordinates with the first collisions of the
   uncollided flux as its source, on the same mesh and with the same boundary conditions; the
   result is the total flux.

The source is at the corner of the octant, on the three reflecting planes. It is given the
strength of the whole source, 1 neutron/s, and OpenSn emits one eighth of it into the octant:
the production rate of both stages is 1/8, and a result divided by it is per neutron of the
whole source, the value of the whole chamber. This needs a version of OpenSn that accepts a
point source on reflecting planes (see the appendix).

### Discretization and solvers

| Setting | Value |
| --- | --- |
| Spatial discretization | piecewise-linear discontinuous (PWLD) on tetrahedra |
| Angular quadrature | Gauss-Legendre-Chebyshev product, 6 polar × 24 azimuthal angles, 144 directions; 16 × 32, 512 directions, in the cluster run; 8 × 32, 256 directions, in one sensitivity run |
| Groupsets | groups 0-49 and 50-63 (the groups that receive upscattering), GMRES (restart 5), tolerance 1e-8, one pass over the groupsets |
| Uncollided flux | P3 moments; every port of the octant (4 whole, 5 halved by a symmetry plane) ray traced through the material hull |
| Ranks | 32 MPI ranks, one thread each; 960 ranks on 10 nodes in the cluster run |

Source iteration is not used. The within-group scattering ratio reaches 0.93 (in the aluminum,
group 51, from 61 to 167 eV), the void cavity rules out diffusion synthetic acceleration, and
the pointwise convergence check of source iteration is dominated by near-zero flux values that
change sign from one iteration to the next. GMRES takes 79 and 49 iterations in the two
groupsets on the medium mesh, and 89 and 65 on the fine mesh with 512 directions. No neutron
goes back from the second groupset to the first, so one pass over the groupsets gives the
solution; OpenSn recognizes this case and stops after the first pass.

### Meshes

[generate_mesh.py](generate_mesh.py) meshes the octant with Gmsh. The cell size is `--size` in
the wall, the shield and the ports, grows towards the centre (but stays below 0.15 r, so the
1/r² flux changes by a similar fraction across every cell) and in the air. `--port-size` refines
the mesh along the edges of the beams of the ports. A ray from the source at an angle g to the
axis of a port of radius ρ leaves the port at the radius ρ / sin g. Rays with sin g < ρ / 550 cm
pass through the whole port, and rays with sin g > ρ / 500 cm cross the whole wall and shield. At
a distance t along the port axis beyond the shield, the edge of the beam therefore lies between
ρ t / 550 and ρ t / 500 from the axis, a band about 3 cm wide at t = 650 cm; `--port-size`
refines the mesh around its middle, ρ t / 525. The faces of the mesh are flat, so the spheres
and cylinders are faceted; the nodes on the three coordinate planes are put exactly on them.

| Mesh | Options | Tetrahedra | Use |
| --- | --- | --- | --- |
| fine | `--size 10 --port-size 3` | 1,299,969 | the cluster run, 512 directions |
| medium | `--size 15` | 125,189 | one node, 144 directions |
| coarse | `--size 20` | 61,368 | one node, 144 and 256 directions: sensitivity to the mesh and to the quadrature; the regression test |

The numbers of tetrahedra are those of the installation used here; another one can give
slightly different meshes (see [Mesh](#mesh) in the appendix).

With 144 directions the collided problem needs about 0.6 MB per tetrahedron, so on the 250 GB
machine of this example it runs on the coarse and medium meshes and not on the fine one.
[large_machine/](large_machine/README.md) holds what is needed to run the fine mesh on a
cluster; the 512-direction results below were computed with it. Its runbook starts with a run
on the coarse mesh, to check the installation and to size the cluster job.

## Results

The fine mesh with 512 directions was run on 10 nodes of a cluster with 960 ranks, the other
configurations on one 32-core node with 250 GB of memory:

| Mesh | Tetrahedra | Directions | Ranks | Stage 1 | Stage 2 | Peak memory |
| --- | --- | --- | --- | --- | --- | --- |
| fine | 1,299,969 | 512 | 960 | 115 s | 6,182 s | 3,853 GB |
| medium | 125,189 | 144 | 32 | 4 s | 1,220 s | 74 GB |
| coarse | 61,368 | 144 | 32 | 2 s | 546 s | 40 GB |
| coarse | 61,368 | 256 | 32 | 3 s | 928 s | 45 GB |

Stage 1 and stage 2 are the times that `chamber.py` prints for the uncollided and the collided
stage, from the construction of the problem to the end of the solve; reading the mesh and
writing the results are not included. The peak memory is the total that OpenSn prints at the
end of its log; the cluster run used an earlier version of OpenSn that kept more solver storage
(see [Environment](#environment)). The fine mesh with 512 directions is the most accurate
configuration. The medium mesh with 144 directions is the largest of the three that one node
holds, and the two runs on the coarse mesh show the effect of the mesh and of the quadrature.
The figures show the first two. The balances close: the uncollided stage to 1e-15 of the
production rate, the collided stage to 2e-8 or better.

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="assets/maps-dark.png">
  <img alt="Total flux in the half-plane of azimuth 45 degrees, OpenSn and OpenMC" src="assets/maps-light.png">
</picture>

*Figure 2. Total flux per source neutron in the half-plane of azimuth 45°, which contains the
axes of three ports: OpenSn (fine mesh, 512 directions, run on a cluster with
[large_machine/](large_machine/README.md)), OpenMC, and their ratio.*

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="assets/profiles-dark.png">
  <img alt="Flux along the three line-outs" src="assets/profiles-light.png">
</picture>

*Figure 3. Total flux along the axis of a 23.5° port, along a radius through the shield away from
every port, and across the beam of the 23.5° port on the sphere of radius 650 cm; OpenMC (the
average of the 8 equivalent directions), OpenSn on the fine mesh with 512 directions and on the
medium mesh with 144, and the exact uncollided flux.*

## Comparison with continuous-energy Monte Carlo

The OpenMC reference ([openmc_reference.py](openmc_reference.py)) has $10^9$ histories in 100
batches. Its relative standard errors are 1e-4 or less for the integrals over the blocks and the
leakage, and 5e-4 or less for the reaction rates.

### Uncollided flux

Uncollided flux in each block, OpenSn against the semi-analytic integral computed with the
group-0 total cross section of the library, and OpenMC against the integral computed with the
continuous-energy cross sections at 14.1 MeV (relative standard error of OpenMC in parentheses):

| Block | Fine mesh | Medium mesh | Coarse mesh | OpenMC against the semi-analytic value (continuous energy) |
| --- | --- | --- | --- | --- |
| cavity and ports | -0.005% | -0.022% | -0.042% | +0.000% (± 5.3e-07) |
| wall | +0.008% | +0.093% | +0.190% | +0.002% (± 1.8e-05) |
| shield | +0.002% | +0.191% | +0.373% | +0.007% (± 6.8e-05) |
| air | -0.171% | -3.522% | -7.358% | +0.012% (± 1.6e-04) |

The uncollided flux of OpenSn in the cavity, the wall and the shield is exact to 0.01% on the
fine mesh. The remaining 0.17% in the air, the 3.5% of the medium mesh and the 7.4% of the
coarse mesh are the faceting of the ports: a port of radius 25 cm meshed with 15 or 20 cm cells
is a polygon whose cross section is several percent smaller than the circle, so less of the
beam gets through. The port refinement of the fine mesh removes most of it. OpenMC tracks the
true surfaces and agrees with the semi-analytic values to its standard error.

### Total flux and reaction rates

Per source neutron, for the whole chamber. OpenMC value with its relative standard error, and
the relative difference of each OpenSn configuration with it:

| Quantity | OpenMC | Fine mesh, 512 directions | Medium mesh, 144 directions | Coarse mesh, 144 directions | Coarse mesh, 256 directions |
| --- | --- | --- | --- | --- | --- |
| cavity and ports, total flux | 1120 (± 3e-05) | +1.1% | +0.4% | +0.3% | +0.3% |
| cavity and ports, collided flux | 618.3 (± 6e-05) | +2.0% | +0.7% | +0.5% | +0.5% |
| wall, total flux | 44.37 (± 4e-05) | +0.0% | -1.1% | -1.2% | -1.2% |
| wall, collided flux | 38.37 (± 5e-05) | +0.0% | -1.3% | -1.4% | -1.5% |
| wall, absorption | 0.1257 (± 2e-05) | -0.1% | -0.1% | -0.0% | -0.0% |
| wall, (n,2n) | 0.006392 (± 2e-05) | -0.3% | -0.3% | -0.2% | -0.2% |
| wall, (n,γ) | 0.007505 (± 1e-04) | +1.6% | +1.1% | +0.9% | +0.9% |
| wall, (n,α) | 0.06443 (± 2e-05) | -0.2% | -0.2% | -0.1% | -0.1% |
| shield, total flux | 50.33 (± 3e-05) | +0.2% | +0.7% | +1.1% | +1.1% |
| shield, collided flux | 47.55 (± 3e-05) | +0.2% | +0.7% | +1.1% | +1.1% |
| shield, absorption | 0.7655 (± 4e-05) | +0.1% | +0.7% | +1.2% | +1.2% |
| shield, (n,2n) | 0.00448 (± 5e-05) | +0.3% | +0.6% | +0.8% | +0.8% |
| shield, (n,γ) | 0.0079 (± 6e-05) | +0.0% | +0.7% | +1.3% | +1.3% |
| shield, (n,α) | 0.68 (± 4e-05) | +0.1% | +0.7% | +1.3% | +1.2% |
| air, total flux | 35.53 (± 8e-05) | -0.2% | -4.4% | -8.0% | -7.9% |
| air, collided flux | 27.23 (± 1e-04) | -0.2% | -4.6% | -8.2% | -8.0% |
| air, absorption | 0.0002476 (± 1e-04) | -0.2% | -3.5% | -6.2% | -6.1% |
| air, (n,2n) | 5.097e-06 (± 1e-04) | +0.5% | -2.9% | -6.0% | -6.0% |
| air, (n,γ) | 6.353e-07 (± 5e-04) | -0.9% | -11.9% | -17.8% | -17.6% |
| air, (n,α) | 0.0001244 (± 1e-04) | -0.4% | -3.0% | -5.1% | -5.1% |
| leakage | 0.11932 (± 7e-05) | -0.5% | -4.4% | -7.8% | -7.7% |

From the coarse to the medium mesh, the cavity, the wall and the shield change by at most 0.6
points (the (n,γ) rate in the shield) and the flux in the air by 3.6 points, from -8.0% to
-4.4%. On the coarse mesh, 256 directions instead of 144 change the cavity, the wall and the
shield by less than 0.05 points and the air and the leakage by at most 0.2 points. On the fine
mesh with 512 directions the air is 0.2% low and the leakage 0.5% low, and the total flux in
the wall and the shield is within 0.2%. The largest remaining differences are the collided flux
in the cavity (+2.0%) and the (n,γ) rate in the wall (+1.6%).

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="assets/regions-dark.png">
  <img alt="Differences with OpenMC of the total flux in each block and of the leakage" src="assets/regions-light.png">
</picture>

*Figure 4. Total flux in each block and leakage, OpenSn against OpenMC, on the fine mesh with 512
directions and on the medium mesh with 144.*

### Line-outs

RMS of the relative difference of the total flux with OpenMC along each line-out (largest
difference in parentheses), over the OpenMC bins whose standard error is below 10%. The OpenSn
values are averaged over the 10 cm or 0.25° bins of OpenMC; the radial line-outs start at
100 cm, where a 10 cm bin no longer averages a steep 1/r² differently from the points.

| Line-out | Fine mesh, 512 directions | Medium mesh, 144 directions |
| --- | --- | --- |
| along the port axis, r = 100 to 800 cm | 2.0% (5%) | 1.9% (4%) |
| through the shield away from the ports, r = 100 to 800 cm | 2.8% (13%) | 3.7% (11%) |
| across the beam at 650 cm | 4.9% (23%) | 41.1% (201%) |
| across the beam, without the bins at the beam edges | 3.8% (11%) | 33.5% (170%) |

On the fine mesh with 512 directions the flux agrees with OpenMC to 2 to 5% RMS along the three
line-outs, across the beam as well (Figure 3); the largest differences across the beam are in
the bins on its edges, where the total flux changes by a factor of 7 over a few centimetres. On
the medium mesh the flux along the port axis and through the shield agrees with OpenMC to 2 to
4% RMS. Across the beam, the cells of this mesh in the air (up to 45 cm) smear the edges of the
beam, and the flux next to them dips, negative in places: 34% RMS even without the bins at the
edges.

On the fine mesh, the uncollided flux of OpenSn along the line-outs differs from the exact flux
computed with the same cross sections at the same points by these RMS values
([compare_openmc.py](compare_openmc.py)):

| Line-out | RMS difference with the exact uncollided flux |
| --- | --- |
| along the port axis | 0.3% |
| through the shield | 1.8% |
| across the beam | 8.5% |
| across the beam, away from its edges | 0.10% |

The largest difference through the shield is 4 cm inside the outer face of the shield, and
across the beam the differences come from the few points on its edges. On the medium mesh the
first two values are 0.9% and 3.4%; across the beam a comparison at points has no meaning on
that mesh, because its cells in the air are wider than the edge of the beam.

### Spectra

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="assets/spectra-dark.png">
  <img alt="Flux spectra in the wall, the shield and the air" src="assets/spectra-light.png">
</picture>

*Figure 5. Flux per unit lethargy in the wall, the shield and the air, OpenMC and OpenSn on the
fine mesh with 512 directions and on the medium mesh with 144.*

Over the groups that hold at least 1% of the flux of a block and whose OpenMC standard error is
below 5%, the RMS difference of the group fluxes with OpenMC is 0.6% in the shield, 2.3% in the
wall, 5.1% in the cavity and 2.7% in the air on the fine mesh with 512 directions, and 0.9%,
2.6%, 4.4% and 6.3% on the medium mesh.

## Discussion

### Sources of the remaining differences

- **The mesh.** From the coarse to the medium to the fine mesh, the flux in the air goes from
  8.0% to 4.4% to 0.2% low, and the leakage from 7.8% to 4.4% to 0.5% low. Of the 4.1 points
  between the medium and the fine mesh, 0.8 come from the uncollided flux, which passes the
  faceted ports better, and 3.3 from the collided flux, whose source is the first collisions
  along the beams in the air and which needs the smaller air cells along the beams. The fine-mesh
  run also has more directions, but the two runs on the coarse mesh show that the quadrature
  accounts for at most 0.2 points of these integrals.
- **Ray effects of the collided flux in the air.** The collided flux in the air comes largely
  from the first collisions along the port beams, a source concentrated in a few narrow beams,
  and 144 directions sample it unevenly. Over the air points of the map, the natural logarithm
  of the ratio OpenSn / OpenMC has a standard deviation of 0.23 at 144 directions, on the
  coarse and on the medium mesh, 0.19 at 256 directions on the coarse mesh, and 0.11 at 512
  directions on the fine mesh; the faint streaks of the ratio map (Figure 2) are what remains.
  Local values in the air need a larger quadrature than the integrals.
- **Capture in the air.** The (n,γ) rate in the air, radiative capture of the few slow
  neutrons that leak from the shield, is the smallest rate of the table (6e-7 per source
  neutron) and the slowest to converge with the mesh: 18% low on the coarse mesh, 12% low on
  the medium mesh, 0.9% low on the fine mesh with 512 directions.

### Discrete ordinates without the uncollided flux

The same problem solved by discrete ordinates alone, with the point source in the octant and
no uncollided flux (`stage="sn_only"`, medium mesh, 144 directions), shows what the uncollided
flux removes. The source then reaches the air only along the 144 directions of the quadrature,
none of which is the axis of a port. Against the uncollided + collided result on the same mesh
with the same quadrature ([compare_openmc.py](compare_openmc.py) `--sn-only`):

- along the axis of the 23.5° port, the flux beyond the shield is 1.5 to 2.7 times the
  uncollided + collided value (1.7 times at 700 cm);
- across the beam at 650 cm, where the flux of the beam is constant between -2.7° and +2.7°
  from the axis, it gives a peak 4.6 times that flux at -1.4°, above half of its height only
  between -2.4° and -0.4°, and a negative value at -3.5°;
- the block integrals are less sensitive: within 1.5% of the uncollided + collided values in the
  cavity, the wall and the shield, 8.8% high in the air and 9.2% high for the leakage.

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="assets/sn-only-dark.png">
  <img alt="Flux beyond the shield along a port axis and across its beam, with and without the uncollided flux" src="assets/sn-only-light.png">
</picture>

*Figure 6. Total flux beyond the shield along the axis of a 23.5° port and across its beam at
650 cm: OpenMC, OpenSn with the uncollided flux (fine mesh with 512 directions, medium mesh with
144), and discrete ordinates alone on the medium mesh with 144 directions (linear scale).*

### The conservation correction of the uncollided flux

The uncollided stage corrects the flux of every cell so that its absorption and its leakage
balance the neutrons that enter it. The collided stage needs the corrected flux, because its
source is the first collisions of the uncollided flux; `conservation_correction=False` keeps
the flux projected from the ray-traced values. On the medium mesh the correction changes the
block integrals by less than 2e-4 in the cavity, the wall and the shield and by 0.2% in the air,
and the flux through the shield away from the ports by less than 0.1%. It changes the flux
along the port axis by up to 3.9% and across the beam by up to 28%, at points next to the edge
of the beam, where one cell of this mesh holds both the beam and the flux behind the shield,
which is several hundred times smaller. Along the port axis the RMS difference with the exact
flux is 0.9% with the correction and 0.3% without it. On the fine mesh, which resolves the
edges, the corrected flux is within 0.10% RMS of the exact flux across the beam, away from its
edges.

### Computational cost

| Run | Tetrahedra | Directions | Ranks | Stage 1 | Stage 2 | Peak memory | GMRES iterations |
| --- | --- | --- | --- | --- | --- | --- | --- |
| fine mesh (cluster) | 1,299,969 | 512 | 960 | 115 s | 6,182 s | 3,853 GB | 89 + 65 |
| medium mesh | 125,189 | 144 | 32 | 4 s | 1,220 s | 74 GB | 79 + 49 |
| coarse mesh | 61,368 | 144 | 32 | 2 s | 546 s | 40 GB | 76 + 46 |
| coarse mesh | 61,368 | 256 | 32 | 3 s | 928 s | 45 GB | 75 + 47 |
| medium mesh, discrete ordinates alone | 125,189 | 144 | 32 | - | 830 s | 73 GB | 48 + 47 |

The iterations are those of the two groupsets. In the cluster run, reading the 43 GB stage-1
file and building the first-collision source takes 13 minutes of stage 2, and each GMRES
iteration about 35 s in groups 0-49. The uncollided flux, ray traced from every cell, costs 0.3
to 2% of the collided solve. The single-node runs used OpenSn `main` and the cluster run an
earlier version that kept more solver storage (see [Environment](#environment)), so the memory
per tetrahedron of the two is not comparable.

## Conclusions

The uncollided flux of a point source in a large void chamber with open ports, which a
discrete-ordinates calculation cannot represent, is computed by OpenSn to 0.01 to 0.17% of the
semi-analytic values on the fine mesh. The uncollided + collided sequence with the 64-group P3
library reproduces continuous-energy Monte Carlo to about 1% inside the chamber and its shield
on the medium mesh, in 20 minutes on one node. On the fine mesh that resolves the port beams,
with 512 directions, it reproduces it to 1.1% in the cavity and 0.5% or better in the wall, the
shield, the air and the leakage, and to 2 to 5% RMS along the line-outs, across the beams of
the ports included, in 1 h 45 min on 960 ranks.

## Appendix: reproducing the results

### Files

| File | Contents |
| --- | --- |
| [chamber.py](chamber.py) | OpenSn input: uncollided stage, collided stage, discrete ordinates alone |
| [chamber_coarse.py](chamber_coarse.py) | Low-resolution OpenSn input of the weekly regression test |
| `chamber_coarse.msh.gz` | Compressed coarse Gmsh mesh, 61,368 tetrahedra |
| [chamber_geometry.py](chamber_geometry.py) | geometry, ports, exact uncollided flux, line-outs |
| [generate_mesh.py](generate_mesh.py) | octant mesh with Gmsh, blocks 1 to 4, boundaries XMIN, YMIN, ZMIN, OUTER |
| [generate_xs.py](generate_xs.py) | OpenMC run that tallies the library in the chamber |
| [openmc_reference.py](openmc_reference.py) | OpenMC model of the whole chamber and the reference tallies |
| [uncollided_reference.py](uncollided_reference.py) | semi-analytic uncollided flux in each block and along the line-outs |
| [compare_openmc.py](compare_openmc.py) | comparison of OpenSn with OpenMC and with the exact uncollided flux |
| [make_figures.py](make_figures.py) | figures of this README, light and dark |
| [visit_figures.py](visit_figures.py) | optional three-dimensional views of the total flux with VisIt, light and dark |
| `materials_64g_p3.h5` | the 64-group P3 library |
| [provenance/materials.json](provenance/materials.json) | statistics of the library, settings, SHA-256 of inputs, outputs and nuclear data |
| [openmc_reference_results.json](openmc_reference_results.json) | the OpenMC reference: $10^9$ histories in 100 batches |
| [uncollided_reference.json](uncollided_reference.json) | output of `uncollided_reference.py` |
| [environment.yml](environment.yml) | conda environment for Gmsh, OpenMC and the post-processing |
| [large_machine/](large_machine/README.md) | job scripts and sizing to rerun at higher resolution on a cluster |

### Environment

    conda env create -f environment.yml
    conda activate chamber
    export OPENMC_CROSS_SECTIONS=/path/to/endfb-viii.0-hdf5/cross_sections.xml

OpenSn must accept a point source on reflecting planes: the `main` branch does since pull request
#1317 (commit `0c39589b3`), and `chamber.py` is written for it. The single-node runs of this
README were computed with `main` at `877d8b46d`, built with Intel oneAPI 2026.2.0. The
regression test prints the same values, to the 9 digits of its line, with that build and with
a GCC 14.4 build of `main` at `6216d842b`.

The cluster run with 512 directions was made before that merge, with the branch
`uncollided-hull-accel` of https://github.com/ragusa/opensn at commit `584810e0e` and the
per-rank limit on outstanding sweep messages of OpenSn pull request #1242 added
(`max_mpi_outstanding_sends=448`); that pull request was closed without being merged, and
`chamber.py` here does not set the option. That version kept the solver storage of every
groupset until the end of the run, which `main` frees when the groupset is solved, and it made
a second pass over the groupsets, which took no iteration. With that version the medium-mesh
and coarse-mesh runs at 144 directions gave the differences with OpenMC of the tables above, to
the digits shown, with 122 GB and 64 GB instead of 74 GB and 40 GB.

### Mesh

    gunzip -k chamber_coarse.msh.gz
    python3 generate_mesh.py --size 15 --out chamber_medium.msh
    python3 generate_mesh.py --size 10 --port-size 3 --out chamber_fine.msh

The coarse mesh is committed; it was made with `generate_mesh.py --size 20`. The medium mesh
takes 2 s to generate, the fine one 54 minutes. Gmsh runs on one thread, so the same command
gives the same mesh on the same installation. Another installation can give a slightly
different mesh, even with the same version of Gmsh: on another machine, conda-forge Gmsh 4.15.2
gave 125,363 tetrahedra for the medium mesh instead of 125,189. The medium and fine meshes are
not committed: the fine one is about 60 MB.

### Running OpenSn

Each run computes the uncollided flux, then the collided flux, on any number of ranks:

    mpiexec -n 32 opensn -i chamber.py --py mesh_file=\"chamber_medium.msh\" \
        --py prefix=\"chamber_medium\"
    mpiexec -n 32 opensn -i chamber.py --py mesh_file=\"chamber_coarse.msh\" \
        --py prefix=\"chamber_coarse\"
    mpiexec -n 32 opensn -i chamber.py --py mesh_file=\"chamber_coarse.msh\" \
        --py n_polar=8 --py n_azimuthal=32 --py prefix=\"chamber_coarse_256\"

The discrete-ordinates calculation without the uncollided flux:

    mpiexec -n 32 opensn -i chamber.py --py mesh_file=\"chamber_medium.msh\" \
        --py stage=\"sn_only\" --py prefix=\"chamber_medium\"

Other options of [chamber.py](chamber.py): `groupset_size` and `gmres_restart` (the groupsets),
`conservation_correction` (uncollided stage). The fine mesh with 512 directions is run with
the job scripts of [large_machine/](large_machine/README.md); below, its files
`<prefix>_results.json` and `<prefix>_uncollided.json` are assumed to be copied here as
`chamber_fine_results.json` and `chamber_fine_uncollided.json`.

The weekly regression test of the repository, [chamber_coarse.py](chamber_coarse.py), runs both
stages on the coarse mesh with 64 directions and prints one line of results, which
[test.py](../test.py) compares with stored values. It unpacks the mesh itself, takes about 5
minutes on 32 ranks and needs 36 GB:

    mpirun -n 32 opensn -i chamber_coarse.py

### Comparing with the references

    python3 compare_openmc.py --openmc openmc_reference_results.json \
        --opensn chamber_medium chamber_coarse chamber_coarse_256 chamber_fine \
        --sn-only chamber_medium_sn_only.json
    python3 compare_openmc.py --openmc openmc_reference_results.json \
        --opensn chamber_medium --check 0.05

The first command prints the numbers of the tables of this README. `--sn-only` compares the
discrete-ordinates calculation without the uncollided flux with the first run given. `--check`
fails if the total flux of a block, the leakage, or an uncollided block integral differs from
its reference by more than the tolerance or is not finite, or if a result is not marked as
converged; the medium-mesh run passes at 5%.

The figures, in `assets/`:

    python3 make_figures.py --openmc openmc_reference_results.json \
        --opensn chamber_fine:"fine mesh, 512 directions" \
        chamber_medium:"medium mesh, 144 directions" \
        --sn-only chamber_medium_sn_only.json

Optionally, three-dimensional views of the total flux of one run, made with VisIt 3.5 from the
`<prefix>_flux.pvtu` file that the collided stage writes: the outer sphere, where the beams of
the ports arrive, and the three symmetry planes, colored by 4πr² times the total flux:

    visit -nowin -cli -s visit_figures.py --pvtu chamber_medium_flux.pvtu --out visit_figures

### Running the OpenMC reference

    python3 openmc_reference.py --particles 10000000 --batches 100 --threads 30

It took 3.1 hours on 30 threads (90,000 histories per second) and writes
`openmc_seed20261113/results.json`, which is `openmc_reference_results.json`. With an OpenMC
built with MPI, `--processes` runs it on several processes.

### Regenerating the cross sections

    python3 generate_xs.py --particles 4000000 --batches 50 --threads 24

It took 27 minutes on 24 threads (125,000 histories per second). An interrupted run restarts
from its last statepoint in `xs_generation/`. If the settings, the model, the nuclear data or the
version of OpenMC have changed since that run, the script stops with an error; move or delete
`xs_generation/` to start a new run.

### Regenerating the semi-analytic uncollided flux

    python3 uncollided_reference.py

It takes about 2 minutes.

## References

1. R. W. Wavrik, J. R. Cox, P. J. Fleming, "National Ignition Facility Target Chamber",
   UCRL-JC-141053, Lawrence Livermore National Laboratory (2000).
2. H. Khater, L. Dauffy, S. Sitaraman, S. Brereton, "Evaluation of Prompt Dose Environment in
   the National Ignition Facility during D-D and THD Shots", LLNL-CONF-412830, Lawrence
   Livermore National Laboratory (2009).
3. Lawrence Livermore National Laboratory, NIF User Guide, section 4.1, "Laser
   configuration", https://nifuserguide.llnl.gov/41-laser-configuration.
4. Pacific Northwest National Laboratory, "Compendium of Material Composition Data for
   Radiation Transport Modeling", PNNL-15870 Rev. 2 (200-DMAMC-128170), April 2021.

## License

This example is distributed under the MIT license; see [LICENSE](../LICENSE).
