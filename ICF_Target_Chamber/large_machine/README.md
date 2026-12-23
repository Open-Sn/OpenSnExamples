# Running the target chamber at higher resolution

On one 32-core node with 250 GB of memory, the example runs on its coarse and medium meshes.
This directory holds what is needed to run it on the fine mesh that resolves the port beams,
with a larger quadrature, and a longer OpenMC reference, on a cluster. The results of the
parent README on the fine mesh with 512 directions were computed with it (sizes and times
below).

Everything else (the library, the semi-analytic uncollided flux, the comparison and figure
scripts) is in the parent directory and does not need to be regenerated.

[RUNBOOK.md](RUNBOOK.md) gives the whole sequence, from building OpenSn to the comparison with
OpenMC, with the notes on running OpenMC on another cluster.

## Steps

Edit the lines marked `CHANGE_ME` in `env.sh` and in the `#SBATCH` headers, then, from this
directory:

| Step | Command | What it does |
|---|---|---|
| 0 | `sbatch 00_mesh.sbatch` | fine mesh with `generate_mesh.py` (one thread, about 1 h) |
| 1 | `sbatch 01_uncollided.sbatch` | stage 1: uncollided flux, written to `<prefix>_uncollided.h5` |
| 2 | `sbatch 02_collided.sbatch` | stage 2: collided and total flux, `<prefix>_results.json` |
| 3 | `sbatch 03_openmc.sbatch` | optional: OpenMC reference with 10 times the histories |
| 4 | `./04_compare.sh` | comparison with OpenMC and figures |
| 5 | `./05_visit.sh` | optional: three-dimensional views of the total flux with VisIt |

Stage 1 must be finished before stage 2 starts (`sbatch --dependency=afterok:<job id>`). The
OpenMC reference does not depend on the OpenSn runs. Without step 3, step 4 uses the committed
reference, `../openmc_reference_results.json`.

OpenSn must accept a point source on reflecting planes: the `main` branch does since pull
request #1317 (commit `0c39589b3`). The Python tools (Gmsh, OpenMC, the comparison) come from
`../environment.yml`.

The defaults of `env.sh` are the fine mesh with 6 × 24 = 144 directions, and the node counts of
the job scripts are sized for them. The run of the parent README used `N_POLAR=16` and
`N_AZIMUTHAL=32` (512 directions) on 10 nodes with 96 ranks each.

## Choosing the mesh, the quadrature and the number of ranks

Peak memory of stage 2, as OpenSn reports it at the end of its log, with the default groupsets
of `chamber.py` (groups 0-49 and 50-63, GMRES with restart 5):

| Tetrahedra | Directions | Ranks | OpenSn | Peak memory | Per tetrahedron |
|---|---|---|---|---|---|
| 61,368 | 64 | 32 | `877d8b46d` | 36 GB | 0.59 MB |
| 61,368 | 144 | 32 | `877d8b46d` | 40 GB | 0.65 MB |
| 61,368 | 256 | 32 | `877d8b46d` | 45 GB | 0.74 MB |
| 125,189 | 144 | 32 | `877d8b46d` | 74 GB | 0.59 MB |
| 1,299,969 | 512 | 960 | `584810e0e` | 3,853 GB | 3.0 MB |

The first four rows were measured with OpenSn `main` at `877d8b46d`. The last one is the
cluster run, made with an earlier version (`584810e0e`, before pull request #1317 was merged).
That version kept the solver storage of every groupset until the end of the run; `main` frees
the storage of a groupset when its solve is finished (commit `f6ae61d4d`). On 125,189
tetrahedra with 144 directions the earlier version needed 122 GB, where `main` needs 74 GB. The
512-direction figure was not remeasured with `main`. At 144 directions, 0.6 to 0.65 MB per
tetrahedron gives 0.8 to 0.85 TB for the fine mesh; the job script asks for 16 nodes. For
another mesh or quadrature, run a pilot on the coarse mesh (`../chamber_coarse.msh.gz`, 61,368
tetrahedra) at that quadrature and scale its peak memory by the number of tetrahedra before
sizing the large job.

GMRES is used in every groupset, because source iteration converges slowly on this problem: the
within-group scattering ratio reaches 0.93, and the void cavity rules out diffusion synthetic
acceleration. The GMRES vectors are copies of the flux moments of their groupset, so the layout
of the 64 groups changes the memory. `groupset_size` and `gmres_restart` set it. Measured with
the earlier version (`584810e0e`) on 15,491 tetrahedra, 144 directions, 4 ranks:

| Groupsets (`groupset_size`, `gmres_restart`) | Peak memory | Memory per tetrahedron | Time |
|---|---|---|---|
| groups 0-49 and 50-63 (0, 5), the default of chamber.py | 14.0 GB | 0.87 MB | 805 s |
| groups 0-49 and 50-63 (0, 10) | 16.7 GB | 1.04 MB | 790 s |
| one groupset of 64 groups (restart 10) | 16.1 GB | 1.01 MB | 834 s |
| groupsets of 8 groups (8, 5) | 17.0 GB | 1.07 MB | 848 s |
| groupsets of 8 groups (8, 10) | 19.7 GB | 1.24 MB | 689 s |

In that version, smaller groupsets had smaller GMRES vectors but every groupset kept one more
copy of the source moments, which cost more here. This table was not remeasured with `main`,
which frees that storage after each groupset.

Stage 1 holds the uncollided moments of every group on every rank for a short time, about 74 kB
per tetrahedron with 64 groups and P3 moments, and rank 0 gathers the whole file before writing
it.

Meshes, with the number of tetrahedra (Gmsh 4.15.2, one thread, on the machine of the parent
README; another installation can give slightly different numbers):

| `generate_mesh.py` options | Tetrahedra | Time to generate |
|---|---|---|
| `--size 20` | 61,368 | 1 s |
| `--size 15` | 125,189 | 2 s |
| `--size 10` | 374,226 | 3 s |
| `--size 10 --port-size 5` | 619,294 | 21 min |
| `--size 10 --port-size 3` | 1,299,969 | 54 min |

Finer port meshes (`--port-size 2`) were not generated; the size field makes Gmsh slow (54
minutes for `--port-size 3`).

Measured with 512 directions (16 × 32) on the `--size 10 --port-size 3` mesh, the run of the
parent README, on 10 nodes with 96 ranks each (960 ranks):

| Stage | Wall time | Peak memory, all ranks | Largest node | Largest rank |
|---|---|---|---|---|
| 1, uncollided | 3.5 min (115 s in the stage) | 507 GB | 58 GB | 13.0 GB (rank 0, which writes the 43 GB file) |
| 2, collided | 1 h 47 min (6,182 s in the stage) | 3,853 GB | 359 GB | 4.4 GB |

Stage 2 spends 13 minutes reading the stage-1 file and building the first-collision source;
GMRES then takes 89 iterations in groups 0-49 (about 35 s each) and 65 in groups 50-63.

## What to check

- Both balances close: the log of stage 1 prints "Conservation error" at about 1e-15, and the
  log of stage 2 prints the relative balance (about 1e-8).
- The production rate of stage 2 is 0.125, one eighth of the whole source.
- `04_compare.sh` prints the uncollided flux in each block against the semi-analytic values; the
  differences are the faceting of the mesh and fall with the mesh size.
- The GMRES iterations of each groupset converge (the log prints "status = converged").
