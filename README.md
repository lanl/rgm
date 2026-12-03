<p align="center">
  <img src="doc/logo/rgm_logo.png" alt="RGM: Random Geological Model" width="320">
</p>

# Description
**RGM: Random Geological Model generation package**

`RGM` is an open-source package for generating realistic random geological models, including medium parameter models, seismic images, geological faults, relative geological time (RGT), salt bodies, karst systems, and unconformities, using a multi-randomization method. The generated data can be used to train machine learning models, e.g., geological fault detection models, the multitask inference-refinement model [MTI-MTR](https://github.com/lanl/mtl), and the seismicity-constrained fault characterization model [SCF](https://github.com/lanl/scf).

In 2D and 3D, `RGM` generates:
- **Models**: layered acoustic (Vp, density) and elastic (Vp, Vs, density) models, with random, folded, or bump-shaped reflectors.
- **Seismic images**: acoustic images, and PP, PS, SP, and SS images of elastic models, with optional noise that mimics migrated field data.
- **Faults**: normal and reverse faults, planar or listric; quasi-parallel fault sets; faults that die out; faults with displacement decay; and in 3D, strike-slip, oblique-slip, and strike-varying faults.
- **Thrust faults**: fault-propagation folds, fault-bend folds, imbricate fans, duplexes, and pop-ups.
- **Flower-like branched fault systems**: negative, positive, and hybrid.
- **Unconformities**: random erosional surfaces, meandering channels and canyons, and dendritic drainage channels and canyons.
- **Salt bodies** and **karst cave systems**.
- **Labels**: fault index, dip, strike, rake, and displacement; RGT; facies; and salt and karst masks.

The work was supported by Los Alamos National Laboratory (LANL) Laboratory Directed Research and Development (LDRD) program. LANL is operated by Triad National Security, LLC, for the National Nuclear Security Administration (NNSA) of the U.S. Department of Energy (DOE) under Contract No. 89233218CNA000001. The research used high-performance computing resources provided by LANL's Institutional Computing program.

The code has been approved for public release under LANL approval reference O4778.

# Documentation
- [doc/README.md](doc/README.md) lists the parameters of `rgm2_curved` and `rgm3_curved`.
- [python/README.md](python/README.md) documents the Python interface.
- [example/rgm_v2](example/rgm_v2) contains the figures of the v2.0 paper together with the scripts that reproduce them ([example/rgm_v2/README.md](example/rgm_v2/README.md)).

# Requirement
`RGM` is written in modern Fortran and depends on [`FLIT`](https://github.com/lanl/flit), which in turn requires the Intel oneAPI compilers (`ifx`, or `mpiifx` when `FLIT` is built with `use_mpi = on`) and the Intel MKL. Install `FLIT` first, then set `flitdir = ...` in [src/Makefile](src/Makefile) to point at your `FLIT` installation.

The Python interface additionally requires Python >= 3.8 and `numpy`; the Python example scripts also use [`pymplot`](https://github.com/lanl/pymplot) for plotting.

# Installation

## `RGM` (Fortran)

```
cd src
make
```

The compiled static library `librgm.a` and the module files will be in `lib`. The [Makefile](example/fortran/Makefile) in the [example/fortran](example/fortran) directory shows how to use `RGM` in your own code, including the include paths and how to link the compiled library.

## `rgm` (Python)

The Python interface is a thin `ctypes` wrapper around the same Fortran code -- no algorithm is reimplemented in Python -- so it needs the shared library rather than the static one:

```
cd src
make so                     # produces lib/librgm.so
cd ..
pip install -e python/
```

`make so` requires `FLIT` compiled with `-fPIC` and `python3`, which generates the C-interoperable shim.

To check the installation,

```
python3 -c "import rgm; p = rgm.rgm2(n1=101, n2=201, nf=3, seed=1); p.generate(); print(p.vp.shape)"
```

which should print `(101, 201)`.

An editable install (`pip install -e`) finds `lib/librgm.so` automatically through the repository layout. If you install the package without `-e`, or move the shared library elsewhere, point `RGM_LIB` at it:

```
export RGM_LIB=/path/to/librgm.so
```

See [python/README.md](python/README.md) for the full description of the interface.

# Use
The [example](example) directory contains several simple examples of using `RGM`: the Fortran examples are in [example/fortran](example/fortran), the Python examples in [example/python](example/python), the figures of RGM v1.0 in [example/rgm_v1](example/rgm_v1), and the figures of the v2.0 paper, with the scripts that reproduce them, in [example/rgm_v2](example/rgm_v2). To build the Fortran examples, set `flitdir` and `rgmdir` in [example/fortran/Makefile](example/fortran/Makefile) to point at your `FLIT` and `RGM` directories, then run

```
cd example/fortran
make
```

The compiled executables will be in `example/fortran/bin`:

| Executable | Source | Generates |
| --- | --- | --- |
| `x_generate_curved_2d` | [example_rgm2_curved.f90](example/fortran/example_rgm2_curved.f90) | 2D models covering faults, thrust faults, folding, unconformities, salt, karst, and elastic parameters |
| `x_generate_curved_3d` | [example_rgm3_curved.f90](example/fortran/example_rgm3_curved.f90) | the corresponding 3D models |
| `x_generate_channel` | [example_channel.f90](example/fortran/example_channel.f90) | models with the four geomorphological unconformity types, in 2D and 3D |
| `x_generate_karst` | [example_karst.f90](example/fortran/example_karst.f90) | models with karst cave systems, including karst combined with unconformities and salt |

Running these executables will generate the medium parameter models, seismic images, and the associated labels (fault attributes, RGT, facies, salt and karst masks). Each executable writes its files into a folder named after its source, such as `output_rgm2_curved` for `example_rgm2_curved.f90`, in the working directory. All the generated files will be in little-endian single-precision raw binary format, with dimensions specified in the respective codes.

For the Python interface, [example/python/example_python.py](example/python/example_python.py) generates one model for each feature type, [example/python/example_reflector_shape.py](example/python/example_reflector_shape.py) compares the reflector shapes, [example/python/example_fault_types.py](example/python/example_fault_types.py) shows the fault types, [example/python/example_flower.py](example/python/example_flower.py) shows flower-like branched fault systems, [example/python/example_fault_system.py](example/python/example_fault_system.py) shows fault systems that combine thrusts, flower-like branched faults, and faults, [example/python/example_elastic.py](example/python/example_elastic.py) shows elastic models, and [example/python/example_noise_types.py](example/python/example_noise_types.py) compares the noise types of the image. The scripts plot with `pymplot`, and each script saves its figures in a folder named after it, such as `output_fault_types` for `example_fault_types.py`:

```
cd example/python
python3 example_python.py
python3 example_reflector_shape.py
python3 example_fault_types.py
python3 example_flower.py
python3 example_fault_system.py
python3 example_elastic.py
python3 example_noise_types.py
```

# Author
Kai Gao, <kaigao@lanl.gov>

We welcome feedback, bug reports, and improvement ideas on `RGM`.

If you use this package in your research and find it useful, please cite it as

* Kai Gao, 2024, RGM: Random Geological Model Generation package, GitHub Repository: [github.com/lanl/rgm](https://github.com/lanl/rgm)
* Kai Gao, Ting Chen, 2026, Generation of random geological models using multi-randomization for machine learning, Computers & Geosciences, doi: [10.1016/j.cageo.2026.106133](https://www.sciencedirect.com/science/article/pii/S0098300426000300)

The v2.0 features -- the fault generalizations, the meandering-channel, canyon, and drainage unconformities, and the karst systems -- are described in

* Kai Gao, 2026, RGM 2.0: Improved random geological modeling with realistic faults, meandering channels, canyons, and karst for machine learning in seismic interpretation, _under review with Computers & Geosciences_, LA-UR-26-27587.

# Examples

The following figures display some example random models generated by RGM (LA-UR-25-27984; LA-UR-26-27587; LA-UR-26-30806). 

## Faults and elastic models

These figures are made by the Python scripts in [example/python](example/python), and each is saved in the output folder of its script.

<p align="center">
  <img src="example/python/output_fault_types/fault_types_2d.png" alt="One 2D model for each type of fault" width="800">
</p>
<p align="center"><strong>Fault types in 2D</strong>: one model per row; the columns show Vp, the seismic image, the fault dip and the fault displacement over the image, and the RGT </p>

<p align="center">
  <img src="example/python/output_fault_types/fault_types_3d.png" alt="One 3D model for each type of fault" width="800">
</p>
<p align="center"><strong>Fault types in 3D</strong>: as in 2D, with strike-varying faults, strike-slip faults, and a blind thrust; an extra column shows the fault strike </p>

<p align="center">
  <img src="example/python/output_flower/flower_2d.png" alt="Models with flower-like branched fault systems" width="500">
</p>
<p align="center"><strong>Flower-like branched fault systems</strong>: Vp, and the fault dip over the seismic image </p>

<p align="center">
  <img src="example/python/output_fault_system/fault_system_2d.png" alt="Fault systems that combine thrust faults, flower-like branched faults, and faults" width="750">
</p>
<p align="center"><strong>Fault systems</strong> that combine thrust faults, flower-like branched faults, and faults: Vp, the fault index over the RGT, and the fault dip over the seismic image </p>

<p align="center">
  <img src="example/python/output_elastic/elastic_2d.png" alt="2D elastic models of a pop-up and a duplex" width="800">
</p>
<p align="center"><strong>Elastic models in 2D</strong> of a pop-up and a duplex: Vp, Vs, Vp/Vs, and the PP, PS, and SS images </p>

<p align="center">
  <img src="example/python/output_elastic/elastic_3d.png" alt="3D elastic models of a pop-up and a duplex" width="800">
</p>
<p align="center"><strong>Elastic models in 3D</strong>: a pop-up below an unconformity, and a duplex </p>

## RGM v2.0

These are selected figures of the v2.0 paper. The full set, together with the scripts that reproduce them, is in [example/rgm_v2](example/rgm_v2).

<p align="center">
  <img src="example/rgm_v2/fig_fault_3d.png" alt="Fault surfaces extracted from the fault label volumes" width="750">
</p>
<p align="center"><strong>Fault surfaces</strong>: (a) through-going strike-varying faults, colored by local strike; (b) faults with spatially varying displacement, colored by local displacement </p>

<p align="center">
  <img src="example/rgm_v2/fig_strike.png" alt="Strike-varying faults in a 3D random model" width="430">
</p>
<p align="center"><strong>Strike-varying faults</strong>: (a) Vp model; (b) local strike angle overlaid on the seismic image </p>

<p align="center">
  <img src="example/rgm_v2/fig_geomorph_topo.png" alt="Erosional topographies of the four geomorphological unconformity types" width="700">
</p>
<p align="center"><strong>Erosional topographies of the four geomorphological unconformity types</strong> </p>

<p align="center">
  <img src="example/rgm_v2/fig_meander_channel_3d.png" alt="3D model with a meander-channel unconformity" width="430">
</p>
<p align="center"><strong>Meander-channel unconformity</strong>: (a) Vp model; (b) seismic image, with a depth slice through the erosional surface and two vertical sections </p>

<p align="center">
  <img src="example/rgm_v2/fig_karst_iso_connected.png" alt="Isosurface rendering of a connected karst cave network" width="620">
</p>
<p align="center"><strong>Karst cave network</strong>, colored by depth, for a high connection probability </p>

<p align="center">
  <img src="example/rgm_v2/fig_karst_3d.png" alt="3D model with an embedded karst cave system" width="430">
</p>
<p align="center"><strong>Embedded karst cave system</strong>: (a) Vp model; (b) the corresponding seismic image </p>

## RGM v1.0

<p align="center">
  <img src="example/rgm_v1/vp_faulted.jpg" alt="Faulted Vp" width="600">
</p>
<p align="center"><strong>Faulted Vp</strong> </p>

<p align="center">
  <img src="example/rgm_v1/image_faulted.jpg" alt="Seismic images" width="600">
</p>
<p align="center"><strong>Seismic images</strong> </p>

<p align="center">
  <img src="example/rgm_v1/fault_dip_strike.jpg" alt="Fault attributes" width="600">
</p>
<p align="center"><strong>Fault attributes</strong> </p>

<p align="center">
  <img src="example/rgm_v1/vp_salt.jpg" alt="Salt models" width="600">
</p>
<p align="center"><strong>Salt models</strong> </p>

<p align="center">
  <img src="example/rgm_v1/image_unconf.jpg" alt="Seismic images of unconformity models" width="600">
</p>
<p align="center"><strong>Seismic images of unconformity models</strong> </p>

<p align="center">
  <img src="example/rgm_v1/unconf.jpg" alt="Types of unconformities" width="350">
</p>
<p align="center"><strong>Types of unconformities</strong> </p>

<p align="center">
  <img src="example/rgm_v1/batch.jpg" alt="Labeled seismic images" width="600">
</p>
<p align="center"><strong>Labeled seismic images</strong> </p>
