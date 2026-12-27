[![Example Regression Tests](https://img.shields.io/github/actions/workflow/status/Open-Sn/OpenSnExamples/regression.yaml?branch=main&label=example%20regression%20tests)](https://github.com/Open-Sn/OpenSnExamples/actions/workflows/regression.yaml)

# OpenSn Examples

This directory contains example problems that use OpenSn.  
A short description of each example is given below:

- [OpenSn_Logo_CAD](./OpenSn_Logo_CAD/README.md):  
    3D fixed-source problem with a source region in the shape of the OpenSn logo
- [Urban_Source](./Urban_Source/README.md):  
    3D 25-group uncollided-flux calculation of a Cs-137 gamma-ray point source in a city
    compared with continuous-energy OpenMC
- [HEU_MET_FAST_003](./HEU_MET_FAST_003/README.md):  
    3D criticality benchmark problem
- [Time-Dependent Kobayashi Dog-Leg](./Kobayashi_Time_Dependent/README.md):  
    3D time-dependent fixed-source benchmark with a void duct, compared with Monte Carlo
- [Six 1-g Spherical Benchmarks](./Six_1g_spherical_benchmarks/README.md):  
    Six 3D spherical benchmark problems
- [CASL VERA Problem 2 Benchmarks](./CASL_VERA_2D/README.md):
    Two-dimensional fuel-lattice k-eigenvalue benchmark problems
- [WATERBLOCK OpenSn/OpenFOAM Coupling](./OpenFOAM_Electron_Converter/README.md):
    Forty-group electron-photon CSDA transport coupled conservatively to a
    six-region OpenFOAM conjugate-heat-transfer calculation through preCICE
- [Tokamak Fusion Engineering](./Tokamak_Fusion_Engineering/README.md):
    3D 64-group fusion shielding problem compared with continuous-energy OpenMC
- [ICF Fusion Engineering](./ICF_Fusion_Engineering/README.md):
    3D 64-group uncollided-flux calculation of a DT point source in an indirect-drive
    ICF hohlraum compared with continuous-energy OpenMC
- [Uncollided Flux by Material-Hull Ray Tracing](./Uncollided_Flux_Material_Hull/README.md):
    Uncollided flux of point and volumetric sources by three methods (dog-leg duct, target
    chamber, Kobayashi problem 3) compared with analytic and benchmark values
- [Coiled Wire Electron-Photon](./Coiled_Wire_Electron_Photon/README.md):
    3D coupled photon-electron CSDA transport in an insulated copper coil, with
    energy and charge deposition and an OpenMC photon comparison

## Running the examples

Every input imports OpenSn from `pyopensn` and runs both in the OpenSn console and with the
Python module. Run an input from its own directory. With the console:

```sh
mpirun -n 8 /path/to/opensn -i opensn.py
```

With the module, put the OpenSn build directory on `PYTHONPATH` if `pyopensn` is not installed:

```sh
export PYTHONPATH=/path/to/opensn/build${PYTHONPATH:+:$PYTHONPATH}
mpirun -n 8 python3 opensn.py
```

The `-p` option that some examples use to change a setting is an option of the console.
