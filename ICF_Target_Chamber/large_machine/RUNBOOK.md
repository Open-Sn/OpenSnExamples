# Runbook: the 64-group fine-mesh run of the ICF target chamber on a cluster

This runbook takes you from nothing to the 64-group P3 solution on the fine mesh (1.3 M
tetrahedra) and its comparison with OpenMC. [README.md](README.md) in this directory explains
the memory model and the choices behind the defaults; the example itself is described in
[../README.md](../README.md).

You need two repositories: OpenSn and this example.

## A. Build OpenSn

The example places the point source on the corner of three reflecting planes. The `main` branch
of OpenSn accepts that since pull request #1317 (commit `0c39589b3`).

```
git clone https://github.com/Open-Sn/opensn.git opensn-chamber
cd opensn-chamber
git merge-base --is-ancestor 0c39589b3 HEAD && echo "has pull request #1317"
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release -DOPENSN_WITH_PYTHON=ON
cmake --build build -j 32
```

- Dependencies are listed in `doc/source/install/install.rst`: a C++20 compiler, MPI,
  CMake 3.29 or later, PETSc 3.17 or later, Boost 1.86 or later, HDF5 1.14 or later, VTK 9.3
  or later, and Caliper.
- The Python of the `opensn` console must provide `numpy` and `mpi4py`, because `chamber.py`
  imports them.
- The console is `build/python/opensn`.

Run the uncollided regression tests. They must all pass.

```
test/run_tests -d test/python/modules/linear_boltzmann_solvers/transport_uncollided \
    -j 16 --exe build/python/opensn
```

## B. Get the example

```
git clone https://github.com/Open-Sn/OpenSnExamples.git
cd OpenSnExamples/ICF_Target_Chamber
conda env create -f environment.yml        # creates the environment "chamber"
```

- The `chamber` environment provides Gmsh 4.15.2, numpy, h5py, matplotlib and OpenMC 0.16.0.
- Without the optional OpenMC step (section F), any Python works if it has `gmsh==4.15.2`,
  `numpy`, `h5py` and `matplotlib`.
- The repository already holds:
  - the cross-section library (`materials_64g_p3.h5`);
  - the OpenMC reference (`openmc_reference_results.json`);
  - the semi-analytic uncollided flux (`uncollided_reference.json`).

  Do not regenerate them. Nuclear data are needed only for section F.

## C. Configure

1. In `large_machine/env.sh`, set the lines marked `CHANGE_ME`:
   - `RUN_DIR`: a scratch file system. The 64-group stage-1 file is tens of GB.
   - `OPENSN`: the path to `build/python/opensn` from section A.
   - `LAUNCH`: `srun`, or `mpiexec -n <ranks>`.
   - `CHAMBER_PYTHON`: the Python of section B.
   - `OPENMC_CROSS_SECTIONS`: only for section F.
2. In the `#SBATCH` header of every `*.sbatch` file, set `--account` and `--partition`.

The other variables of `env.sh` set the production run: the `--size 10 --port-size 3` mesh and
6 × 24 = 144 directions. The run of the README of the example used `N_POLAR=16` and
`N_AZIMUTHAL=32` (512 directions) on 10 nodes with 96 ranks each; the node counts in the job
scripts are sized for 144 directions.

## D. Acceptance test: reproduce a committed result (about 10 minutes on 32 cores)

This checks the build of section A before you spend allocation on it. From
`ICF_Target_Chamber`, on one node:

```
gunzip -k chamber_coarse.msh.gz
mpiexec -n 32 /path/to/build/python/opensn -i chamber.py \
    --py mesh_file=\"chamber_coarse.msh\" --py prefix=\"accept_coarse\"
python compare_openmc.py --openmc openmc_reference_results.json --opensn accept_coarse
```

On this mesh, the committed coarse mesh of 61,368 tetrahedra, with 144 directions, the
comparison should print these differences of the total flux with OpenMC:

| Cavity and ports | Wall | Shield | Air | Leakage |
|---|---|---|---|---|
| +0.3% | −1.2% | +1.1% | −8.0% | −7.8% |

- These are the results of the README of the example for the coarse mesh.
- The number of ranks does not change them beyond about 1e-8.
- The log of the collided stage must give a production rate of 0.125, which is one eighth of
  the source.

## E. Pilot at another quadrature (recommended)

Stage 2 has been measured at 144, 256 and 512 directions ([README.md](README.md)). To use
another quadrature, first run the mesh of section D on one node at that quadrature (`--py
n_polar=... --py n_azimuthal=...`):

- read the peak memory at the end of the OpenSn log ("Total peak host memory usage"), or
  record it with `sacct -j <job> --format=JobID,Elapsed,MaxRSS`;
- scale it by the number of tetrahedra.

## F. Production

Submit from `large_machine/`, because the scripts read the `env.sh` next to them:

```
cd large_machine
j0=$(sbatch --parsable 00_mesh.sbatch)                                 # 1 core, about 1 h
j1=$(sbatch --parsable --dependency=afterok:$j0 01_uncollided.sbatch)  # 4 nodes x 32 ranks
j2=$(sbatch --parsable --dependency=afterok:$j1 02_collided.sbatch)    # 16 nodes x 32 ranks
```

When `$j2` has finished, run `./04_compare.sh` (comparison and figures, section G), and
optionally `./05_visit.sh` (three-dimensional views with VisIt).

What to expect:

- **Mesh (step 0):** about 1 h, on one thread, because Gmsh's size field along the port beams
  is slow.
- **Stage 1 (uncollided):** short, minutes at most. It holds about 74 kB per tetrahedron.
  Rank 0 gathers the whole file before writing it, so the node of rank 0 needs tens of GB of
  headroom.
- **Stage 2 (collided):** at 144 directions it was not run at this size.
  - The memory measured on the smaller meshes, scaled to 1.3 M tetrahedra, is
    0.8 to 0.85 TB ([README.md](README.md)); the script asks for 16 nodes.
  - The wall time was not measured at this size. It should be well under the 12 h limit; this
    is an estimate.
  - Measured at 512 directions (16 × 32), with an earlier version of OpenSn: 3.85 TB and
    1 h 47 min on 10 nodes with 960 ranks (see [README.md](README.md)).

### The optional OpenMC reference (step 3): read this first

The committed reference (1e9 histories) is enough for the comparison, so step 3 is optional.
It is written for the machine where the example was developed. That machine had OpenMC 0.16.0
built **without MPI**, with OpenMP threads, from conda-forge (`nodagmc_nompi`) or from a
module. The OpenMC on your cluster may be built differently. Check these points:

1. **MPI or not.** `03_openmc.sbatch` passes `--processes $SLURM_NNODES`, and
   `openmc_reference.py` then launches `mpiexec -n <processes> openmc`. This is right only
   for an OpenMC built with MPI.
   - With a non-MPI build, every process runs the whole problem with the same seed. The
     result is several identical runs, not one larger run.
   - With a non-MPI build, use `--nodes=1` and `--processes 1`, and all the cores of the node
     as threads.
   - If your cluster launches MPI with `srun` instead of `mpiexec`, adapt the `mpi_args` line
     of `openmc_reference.py`.
2. **The `openmc` executable.** `openmc_reference.py` runs the `openmc` that it finds on
   `PATH`. Calling `$CHAMBER_PYTHON` does not put the conda environment's `openmc` there:
   activate the environment, or load your cluster's OpenMC module.
3. **The nuclear data.** Use the ENDF/B-VIII.0 HDF5 library distributed by the OpenMC
   project, the one used for the library and the committed reference. Another evaluation
   gives a reference that is not comparable.
4. **Time.** 1e9 histories took 3.1 h on 30 threads. The 1e10 of the script would take
   roughly 10 to 15 h on one node of 64 to 128 cores (an estimate), which exceeds the 12 h of
   the script on one node.
   - Either raise the time limit, or lower `--particles` or `--batches`.
   - Each batch must still be a large number of histories, because the standard errors come
     from the batch-to-batch spread.
5. **Already handled in the scripts, for information.** OpenMC 0.16.0 lost tracks in
   tracklength tallies on spherical and cylindrical meshes that cover only part of the
   angles. The tally meshes of `openmc_reference.py` therefore cover the whole sphere. Keep
   them that way if you change the tallies.

To compare with your own reference, give `04_compare.sh` its results file:
`REFERENCE=$RUN_DIR/openmc_seed20261114/results.json ./04_compare.sh`.

## G. Figures

Two scripts make the figures, written in light and dark versions to `$RUN_DIR/assets/`.

**`./04_compare.sh`** prints the comparison with OpenMC, then runs `make_figures.py`
(Matplotlib, no VisIt) on the fine run. It makes the same figures as the README of the
example, except the sn-only figure, with this run alone:

| File | Figure |
|---|---|
| `geometry-*.png` | the regions and the ports |
| `cross-sections-*.png` | the total cross sections of the library |
| `profiles-*.png` | the flux along the three line-outs (port axis, shield, across a beam), OpenSn against OpenMC |
| `regions-*.png` | the difference with OpenMC of the total flux in each block and of the leakage |
| `spectra-*.png` | the flux spectrum in each block, OpenSn against OpenMC |
| `maps-*.png` | the total flux in the half-plane of azimuth 45 degrees, OpenSn, OpenMC and their ratio |

It takes seconds and reads only the small JSON files of the run, so a login node is fine.

**`./05_visit.sh`** (optional) renders `<prefix>_flux.pvtu` with VisIt (tested with VisIt
3.5.0), through [../visit_figures.py](../visit_figures.py):

- `<prefix>_flux3d-outside-*.png`: the outer sphere, where the beams of the ports arrive;
- `<prefix>_flux3d-planes-*.png`: the three symmetry planes, through the cavity, the wall, the
  shield, the air and the ports.

The color is 4πr² times the total flux, on a log scale over three decades below its maximum.
This product is 1 for the uncollided flux in a void, so the views show the attenuation and the
port beams. The spots on the outer sphere between the ports are the ray effects of the
collided flux at 144 directions. Before running it:

- set `VISIT` in `env.sh` to the VisIt command of your machine, after any `module load`;
- run it on a compute node: the `.pvtu` of the fine 64-group run is several GB;
- for a parallel engine, set `VISIT_ARGS="-np 32"`, for example.

The fine 64-group file has not been tried with a serial engine; expect minutes.

`visit_figures.py --help`, run through `visit -nowin -cli -s`, lists the options:
`--quantity flux` plots the flux itself, and `--min`, `--max` and `--range` set the color
scale.

The figures of the README of the example show this run next to the medium-mesh run. To redraw
them, copy `<prefix>_results.json` and `<prefix>_uncollided.json` to the directory of the
example and follow its appendix.

## H. Checks

- The log of stage 1 prints "Conservation error" at about 1e-15.
- The log of stage 2 prints a relative balance of about 1e-8 and a production rate of 0.125.
- Every groupset converges: the log prints "status = converged".
- `04_compare.sh` prints the uncollided flux in each block against the semi-analytic values.
  On this mesh the differences should be at most about 0.15%; they are the faceting of the
  ports.

## I. Files to keep

- `<prefix>.uncollided.log` and `<prefix>.collided.log`
- `<prefix>_results.json`, `<prefix>_uncollided.json` and `<prefix>.comparison.txt`; the two
  JSON files are enough to redraw every figure and to print the comparison again
- the `assets/` directory written by `04_compare.sh` and `05_visit.sh`
- the output of `sacct -j <job> --format=JobID,Elapsed,MaxRSS,NNodes` for the mesh, stage-1
  and stage-2 jobs

The `*.h5` and `*.pvtu` files are large and can be regenerated.
