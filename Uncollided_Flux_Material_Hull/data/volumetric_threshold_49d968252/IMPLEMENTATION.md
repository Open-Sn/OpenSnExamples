# Implementation of the angular quadrature of the volumetric sources at OpenSn 49d968252

File: `modules/linear_boltzmann_solvers/uncollided_problem/uncollided_problem.cc` (5407 lines at
`49d968252`). Line numbers below are those of that commit. The functions are members of
`UncollidedProblem`.

| Question | Answer | Where |
|---|---|---|
| a. Centre and radius of the bounding sphere | Axis-aligned bounding box of the vertices of the emitting cells of all ranks, extended to the images of its eight corners across every combination of the reflecting planes. Centre = middle of that box. Radius = half of its diagonal, times (1 + 1e-9). | `BuildVolumetricSources`, lines 2445-2502 |
| b. Does it enclose the whole source and its images? | Yes: all emitting cells and all their images lie in the box, and the box lies in the sphere. For Kobayashi 3 the box is [-10, 10]^3, the centre is the origin and R = 17.3205 cm. | lines 2474-2502 |
| c. Is 1.25 configurable? | No. `constexpr double near_factor = 1.25;`. Only the numbers of directions are parameters (`volumetric_source_directions`, default [32, 64, 16, 32]). | line 2540; parameter lines 429-435, read at 681-689 |
| d. Where is the threshold applied? | At every volume quadrature point of every cell, and at every quadrature point of the vacuum boundary faces (for the outflow). Never at centroids. | `ProjectVolumetricSources`, lines 2779-2782 and 2850-2860 |
| e, f. The two quadratures | Product rules. Polar: Gauss-Legendre in the cosine mu, mapped linearly to [mu_min, 1]. Azimuth: N equal angles (j + 1/2) 2 pi / N with equal weights. Weight of a direction: w_i (1 - mu_min)/2 (2 pi / N); the weights add up to 2 pi (1 - mu_min). Full sphere: polar axis z, mu_min = -1 (4 pi). Cone: polar axis towards the centre of the sphere, mu_min = sqrt(1 - (R/rho)^2), the cone tangent to the sphere. Directions point towards the source; the direction of travel is the opposite. The angular flux carries the factor 1/(4 pi). | `VolumetricDirections`, lines 2543-2583; factor at 2714-2715 |
| g. Criterion | `near = distance <= near_factor * radius`, distance from the point to the centre. Full sphere if near, cone otherwise. | lines 2536-2541 |
| h. Are directions that miss the bounding sphere rejected before tracing? | **Yes, already.** For every direction of either rule the ray is intersected with the sphere; when the discriminant is not positive, or the far intersection is behind the point, the direction is skipped and no ray is traced. Kept rays are traced only to the far side of the sphere. | lines 2571-2581 |
| i. Rejection against the emitting regions | **None.** A ray that meets the sphere is traced through the hull over its whole chord of the sphere, whether or not it meets an emitting cell. | `TraceVolumetricRay`, lines 2587-2724 |
| j. Reflecting boundaries | The ray is a straight segment in the unfolded geometry. It is cut where it meets the reflecting planes and each piece is folded back into the mesh before the hull is searched. The sphere holds the images, so the angular support is that of the unfolded source. | lines 2610-2637 |
| k. Points close to the sphere, tangent rays | The radius is enlarged by 1e-9 so that a ray grazing the box still reaches its far side. A tangent ray (discriminant <= 0) is skipped; its chord is zero. The cosine of the cone is clamped at zero. No other special treatment; a point at rho = 1.25 R exactly uses the full sphere. | lines 2502, 2550, 2574-2578 |

Other facts that matter for cost:

- Each kept direction costs one traced path (`TraceVolumetricRay`), with up to
  `num_start_displacements` retries when the hull crossings are inconsistent.
- At a boundary face point only the directions that leave the domain are traced (line 2863).
- Inside a rank the cells are handed to the threads one at a time (dynamic, line 2760). Between
  ranks the work follows the partition: each rank projects its own cells
  (`RunOnEveryRank`, line 1459).
- The flux of the volumetric sources is not corrected for conservation.

## History of the factor

The factor, the two rules and the rejection of the rays that miss the sphere all arrive in one
commit, `c58d85190` "Add volumetric sources to the uncollided problem" (2026-12-06). Later
commits of the file (`19b1e9be9`, `fed80dd2d`, `e02cc9120`, `49d968252`) do not touch them.

- Documented justification: one code comment, "Within this multiple of the radius the cone of
  the bounding sphere is too wide to pay" (line 2539). The commit message and the theory manual
  (`doc/source/theory/material_hull_tracer.rst`, "Volumetric sources") state the rule without a
  reason. No study of the value exists in the repository or in `data/`.
- From the code: the factor is not needed for correctness. The cone is defined for every
  rho > R (at rho = R it is a half space), and the full sphere is correct everywhere.
- Hypothesis to test: near R the cone is wide (half angle 90 degrees at R, 53 degrees at
  1.25 R), so 16 x 32 directions spread over it might resolve the source less well than the
  part of the 32 x 64 sphere rule that meets the sphere.
