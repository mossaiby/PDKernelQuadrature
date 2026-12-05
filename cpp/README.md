# C++ code of the examples

C++17 code for the four examples of the paper, parallelized with OpenMP. The fracture solver also
has an optional CUDA engine for NVIDIA GPUs.

| program | example | what it does |
|---|---|---|
| `pddispersion` | 1 | dispersion errors of the standard scheme and the Q2/Q4 rules (a port of `../dispersion/dispersion.py`, same output files) |
| `pdfracture` | 2, 3, 4 | explicit dynamic fracture with BB-PD (PMB) or LPS, using the standard scheme or a quadrature rule |

## Building on Ubuntu

You need g++ ≥ 9 (or clang), CMake ≥ 3.18 and OpenMP (part of g++):

```
sudo apt install build-essential cmake
cmake -S . -B build
cmake --build build -j
```

For the GPU engine, also install the CUDA toolkit (12.x or 13.x):

```
cmake -S . -B build -DPD_CUDA=ON -DCMAKE_CUDA_ARCHITECTURES=86   # 86 = RTX 3090
cmake --build build -j
```

The CUDA build compiles the same program with an extra `--gpu` option. If nvcc rejects your g++
version as too new, add `-DCMAKE_CUDA_HOST_COMPILER=g++-13` (or another supported version).
Other options:

- `-DPD_SINGLE=ON`: single-precision fracture solver (see GPU below).
- `-DPD_NATIVE=OFF`: no `-march=native`, for a binary that runs on another CPU.

## Running

```
./run_examples.sh                  # all examples on the CPU
PD_GPU=1 ./run_examples.sh         # Examples 2-4 on the GPU
PD_EXAMPLES="3" ./run_examples.sh  # one example
```

The script writes:

- `results/Ex<n>-<model>-<scheme>.csv`: all nodes, with columns X, Y, Z [m], damage and Type
  (1 = rule, 0 = standard scheme).
- `results/Ex<n>-<model>-<scheme>.json`: run summary, including the run time.
- the mid-thickness damage to `../paper/Figures/data/damage/`, read by the figure scripts.
- the dispersion data to `../paper/Figures/data/dispersion/`.

Set the number of threads with `OMP_NUM_THREADS`. On a multi-socket machine,
`OMP_PROC_BIND=spread OMP_PLACES=cores` usually helps.

A single run:

```
build/pdfracture --example 2 --model LPS --scheme reduced --out results/Ex2-LPS-reduced
build/pdfracture --help
```

`--scheme reduced` uses Q4-R, `full` uses Q4, `--degree 2` selects Q2. The rules are read from
`../quadrature`:

- BB-PD: `csv/BB-<omega>-<Full|Reduced>-M<m>.csv`.
- LPS: the rule for the Poisson's ratio of the run, `nu-0.25/csv/...` for the default ν = 1/4.
  Use `--rule FILE` for any other file.

`--dx`, `--m`, `--steps` and `--dt` override the example, for quick tests on a coarse grid.

### Verification

`--verify` imposes the quadratic field u_x = ε(x² + y²) instead of running. It compares the
force density with the Navier operator at the nodes away from surfaces (for LPS, nodes whose
neighbours also have complete horizons). Q4 and Q4-R must reproduce it up to the linearization
error (about 2×10⁻⁷), for every m and both models; the standard scheme is off by 0.4% to 10%.

```
build/pdfracture --example 3 --model LPS --scheme reduced --m 4 --dx 0.15e-3 --verify
```

## Implementation

The grid is uniform, so every family is the same set of offsets: a *stencil* of the
`0 < a² + b² + c² ≤ m²` integer offsets. The stencil stores, for each offset:

- the bond vector and its length,
- the influence function,
- the standard weight β dx³ (paper, eq. Beta),
- the rule weight w dx³.

Offsets with a nonzero rule weight come first. Each (node, offset) pair has one byte of state:
intact, broken, or absent (outside the body). Ex2 with m = 5 needs 0.7 GB for these bytes.
Nothing else is stored per bond.

Each step does a half kick and drift (velocity Verlet), then the force:

- BB-PD: one pass tests the bonds for breaking and sums the PMB force.
- LPS: a first pass tests the bonds and computes the dilatation θ, and a second pass sums
  T[x_i]⟨ξ⟩ − T[x_j]⟨−ξ⟩.

Every pass only reads the other nodes, so there are no atomics or races in the force loops. A
node that breaks a bond then marks it broken on the other side (the mirror pass). States only go
from intact to broken, so the order of these writes does not matter. In a coarse test of
Example 3, the CPU and GPU engines (double precision) gave identical damage fields.

Modelling choices (described in the paper):

- The body is divided into cubic cells of edge dx, with a node at the centre of each cell (paper,
  Section 2.4): 400 × 160 × 20 nodes for Example 2 and 200 × 200 × 48 for Examples 3 and 4.
- Bonds that cross a pre-crack are broken at the start. The crack lines are shifted by 10⁻⁶ dx
  along their normal, so that nodes on a line fall on one side of it.
- A node uses the rule only if its whole family is inside the body and intact. It switches to
  the standard scheme for good once any of its bonds breaks, including a bond broken by the
  neighbour. A node in the rule tests all bonds of its family for breaking, and sums the force
  only over its nonzero-weight bonds. `--active-only` restricts the breaking test to those
  bonds too (faster, but a broken zero-weight bond can then go unnoticed).
- Example 2: the traction σ is a body force density σ/dx on the outermost cell layer at the top
  and bottom faces (Ha and Bobaru 2010).
- Examples 3 and 4: the velocity ±v is prescribed in y on fictitious layers of thickness δ (m node
  layers) added outside the top and bottom faces (u_y = ±v t); the x and z components are free.
  These layers are not part of the body and are left out of the output.
- LPS: the weighted volume q is a reference quantity. It is computed once, over the bonds left
  after the pre-cracks are introduced, and kept fixed when bonds break, as in Peridigm. For a
  node in the rule it is the rule sum; a node that switches takes its standard sum, also
  computed at the start.
- The critical stretch of both models follows from G₀ through eqs. Micromodulus and
  CriticalStretch, with the influence function in both integrals.
- The plates have an even number of node layers through the thickness, so the mid-thickness
  slices hold the mean damage of the two middle layers.
- Damage (eq. Damage) uses the standard weights for every node, so that it does not depend on
  the scheme.
- There is no surface correction.

## GPU

The kernels in `src/kernels.hpp` are plain functions of one node, compiled for both the CPU and
the GPU (one CUDA thread per node). `src/engine_cuda.cu` holds the GPU engine, about 150 lines.
On the GPU the bond states are stored offset-major, so that a warp reads consecutive bytes.

GeForce cards have a low double-precision rate: 1/64 of single precision. On an RTX 3090,
double-precision runs are limited by that rate (about 0.56 TFLOPS). Single precision
(`-DPD_SINGLE=ON`) is where the GPU pays off. The solver computes the bond extension without
cancellation and works with displacements, not positions, which suits single precision. Still,
compare one run of each example against double precision before relying on it.

Memory on the GPU is about one byte per bond plus about 100 bytes per node: 0.85 GB for
Example 2.
