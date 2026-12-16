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

For the GPU engine, also install the CUDA toolkit (11.5 or newer; the paper's runs used CUDA 11.5
with g++ 11.4 on Ubuntu 22.04, where `sudo apt install nvidia-cuda-toolkit` provides it):

```
cmake -S . -B build -DPD_CUDA=ON -DCMAKE_CUDA_ARCHITECTURES=86   # 86 = RTX 3090
cmake --build build -j
```

The CUDA build compiles the same program with an extra `--gpu` option. If nvcc rejects your g++
version as too new, add `-DCMAKE_CUDA_HOST_COMPILER=g++-11` (or another supported version).
Other options:

- `-DPD_SINGLE=ON`: single-precision fracture solver (see GPU below). Build it in a separate
  folder, e.g. `cmake -S . -B build-sp -DPD_CUDA=ON -DPD_SINGLE=ON`.
- `-DPD_NATIVE=OFF`: no `-march=native`, for a binary that runs on another CPU. Also needed with
  MinGW-w64 on Windows: there GCC emits aligned 256-bit AVX stores to a stack that Win64 aligns to
  16 bytes only, and the program crashes intermittently in the setup.

The pre-crack cut is computed in double precision in every build and without fused multiply-adds
(`src/problem.cpp` is compiled with `-ffp-contract=off`), so the single- and double-precision
builds, with or without `-march=native`, start with the same nodes in the rule (Example 2:
565220, Example 3: 1591884, Example 4: 1497280).

## Running

```
./run_examples.sh                  # all examples on the CPU
PD_GPU=1 ./run_examples.sh         # Examples 2-4 on the GPU
PD_EXAMPLES="3" ./run_examples.sh  # one example
PD_LPS_NU=1/4 ./run_examples.sh    # LPS only at nu = 1/4 (default: 1/4 and 1/3)
```

LPS runs at ν = 1/3 get `-nu13` in their names (`Ex<n>-LPS-nu13-<scheme>`) and use the rules in
`../quadrature/csv/`; at ν = 1/4 they use `../quadrature/nu-0.25/csv/`. The script writes:

- `results/Ex<n>-<model>-<scheme>.csv`: all nodes, with columns X, Y, Z [m], damage and Type
  (1 = rule, 0 = standard scheme).
- `results/Ex<n>-<model>-<scheme>.json`: run summary, including the run time.
- `results/Ex<n>-<model>-<scheme>-history.csv`: every 100 steps (`--history K`), the cracked
  nodes of the mid-thickness layer (damage at least 0.4, no broken bond at the start), their
  extent in x and y, and the branching point (the smallest x from which m consecutive columns
  hold two crack runs more than m cells apart). The extent gives the crack length and speed. Nodes
  within about δ of a pre-crack start with broken bonds and are not counted.
- the mid-thickness damage to `../paper/Figures/data/damage/`, read by the figure scripts.
- the dispersion data to `../paper/Figures/data/dispersion/`.

Set the number of threads with `OMP_NUM_THREADS`. On a multi-socket machine,
`OMP_PROC_BIND=spread OMP_PLACES=cores` usually helps.

A single run, as in the paper:

```
build/pdfracture --example 2 --model LPS --scheme reduced --pair-weights --out results/Ex2-LPS-reduced
build/pdfracture --help
```

`--scheme reduced` uses Q4-R, `full` uses Q4, `--degree 2` selects Q2. Use `--pair-weights`
whenever a rule is used: without it, momentum is not conserved where nodes in the rule meet
nodes in the standard scheme, and spurious damage appears at the free faces (see Modelling
choices below). It makes no difference with `--scheme standard`. `--active-only` is the faster
breaking test of the paper's run-time table. The rules are read from `../quadrature`:

- BB-PD: `csv/BB-<omega>-<Full|Reduced>-M<m>.csv`.
- LPS: the rule for the Poisson's ratio of the run, `nu-0.25/csv/...` for the default ν = 1/4.
  Use `--rule FILE` for any other file.

`--dx`, `--m`, `--steps` and `--dt` override the example, for quick tests on a coarse grid.

### Verification

`--verify` imposes the quadratic field u_x = ε(x² + y²) instead of running. It compares the
force density with the Navier operator at the nodes away from surfaces (for LPS, nodes whose
neighbours also have complete horizons). Q4 and Q4-R must reproduce it up to the linearization
error (about 2×10⁻⁷), for every m and both models; in the runs of `run_verify.sh`, the standard
scheme is off by 0.02% to 1.8%.

```
build/pdfracture --example 3 --model LPS --scheme reduced --m 4 --dx 0.15e-3 --verify
```

`--verify` also runs a patch test, the affine field u = ε⟨x + 2y, y − z, 3z − x⟩, whose exact force
density is zero; it reports |f| / (Eε/δ). Nodes are grouped into the standard scheme, the rule,
and those with a neighbour in the other scheme; the nodes near surfaces and pre-cracks give the
surface effect for scale. `--verify-mixed` puts the first quarter of the box (in x) in the standard
scheme, so that the two schemes meet inside the body. `run_verify.sh` runs it for both models,
m = 3 to 6, with and without `--pair-weights`, and writes `verify.txt`. Away from that
boundary, both fields are reproduced as above. At the boundary, the weights of node i give no
ghost force for BB-PD (they are symmetric for each node) and up to 0.11 Eε/δ for LPS, whose force
state depends on q of the neighbour; pair weights give up to 0.79 Eε/δ (BB-PD) and 0.25 Eε/δ (LPS).
The surface effect at free faces is up to 8.7 Eε/δ (BB-PD) and 19 Eε/δ (LPS).

## Implementation

The grid is uniform, so every family is the same set of offsets: a *stencil* of the
`0 < a² + b² + c² ≤ m² + m` integer offsets, that is, 0 < r < δ + Δx/2. The stencil stores, for each offset:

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
from intact to broken, so the order of these writes does not matter. In all the runs of
Examples 2-4 in `box-results/`, the CPU and GPU engines (double precision) gave the same
mid-plane damage fields.

Modelling choices (described in the paper):

- The body is divided into cubic cells of edge dx, with a node at the centre of each cell (paper,
  Section 2.4): 400 × 160 × 20 nodes for Example 2 and 200 × 200 × 48 for Examples 3 and 4.
- Bonds that cross a pre-crack are broken at the start. The test uses node coordinates relative
  to the centre of the plate, (i − (n−1)/2) dx, which change sign exactly under a mirror, so the
  initial damage keeps the symmetry of the problem. A node that lies exactly on a crack line is
  put on one side of it, as if the crack were moved by a tiny amount away from the centre (along
  x, or along y for a horizontal crack). A bond that only touches a crack tip is not cut.
- A node uses the rule only if its whole family is inside the body and intact. It switches to
  the standard scheme for good once any of its bonds breaks, including a bond broken by the
  neighbour.
- Pair weights (`--pair-weights`, paper eq. PairWeights): the force of node i is the sum over
  its bonds of T[x_i]⟨ξ⟩ W_ij − T[x_j]⟨−ξ⟩ W_ji, where W_ij is the weight node i gives to the bond
  (β dx³ in the standard scheme, w dx³ in the rule). Each bond then acts on its two nodes with
  equal and opposite forces. For BB-PD this is the PMB force with the mean weight; for LPS each
  end uses its own θ and q. With both nodes in the same scheme it is the usual sum. A node in the
  rule therefore visits its whole family; only zero-weight bonds to other nodes in the rule carry
  no force and are skipped in the force sum.
- Breaking test: a node in the rule tests all bonds of its family by default. With
  `--active-only` it tests only its nonzero-weight bonds. A zero-weight bond to a node in the
  standard scheme is still tested by that node; a zero-weight bond between two nodes in the
  rule is not tested until one of them leaves the rule, so it may break late. In Examples 2-4
  this changed the damage by more than 0.1 at under 0.1% of the mid-plane nodes.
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
double-precision runs are limited by that rate (about 0.56 TFLOPS), and single precision
(`-DPD_SINGLE=ON`) runs Examples 2-4 15 to 17 times faster. The solver computes the bond
extension without cancellation and works with displacements, not positions, which suits single
precision. Still, round-off grows once cracks branch. In single precision the damage fields
are not exactly symmetric (up to 0.1-0.9 in damage at single nodes by the end), because the
summation order differs between mirror nodes. Compared with double precision, the damage at the
mid-plane differs by more than 0.3 at about 1% of the nodes in Examples 2 and 3 with LPS, and
at up to 0.55% of the nodes in the other cases. In double precision,
the damage of Examples 2-4 is exactly symmetric. The paper's damage figures therefore use double
precision.

Memory on the GPU is about one byte per bond plus about 100 bytes per node: 1.1 GB for
Example 2.

## Run times of the paper

`run_timings.sh` runs Examples 2-4 one at a time, as for the paper's run-time table: on the GPU
in single and double precision, then on the CPU with all cores; each with the standard scheme,
Q4-R (`--pair-weights`) and Q4-R with `--active-only`, for BB-PD and for LPS at both Poisson's
ratios (`PD_LPS_NU` as in `run_examples.sh`). It needs the builds `build` (with
`-DPD_CUDA=ON`) and `build-sp` (with `-DPD_SINGLE=ON` as well), writes
`runs/<suite>/Ex<n>-<model>[-nu13]-<variant>.{json,log}`, `-slice.csv` and `-history.csv`, and
logs to `runs/progress.log` (`PD_RUNS` sets another folder than `runs`). Finished runs are
skipped, so it can be restarted. A full pass takes about 51 h on the machine below, 43 h of it
on the CPU.

The paper's runs were made on a virtual machine with two Intel Xeon E5-2678 v3 (30 cores in
all, 2.5 GHz, two NUMA nodes), 105 GiB of memory and an NVIDIA GeForce RTX 3090 (24 GB), under
Ubuntu 22.04 with g++ 11.4 and CUDA 11.5. Their summaries and mid-thickness damage are in
`box-results/`:

- `gpu-dp/`, `gpu-sp/` and `cpu/`: the runs of the run-time table (LPS at ν = 1/4) and the
  same runs for LPS at ν = 1/3 (`-nu13`), as written by `run_timings.sh` with the present rules
  (December 2026), with `progress.log`. The paper's damage figures are the `standard` and
  `reduced` slices of `gpu-dp/`.
- `diag/`, `pw/`, `snap/` and the `*.plt`/`*.png` files: diagnostic runs from the investigation
  of the spurious damage at the free faces (without and with pair weights, early snapshots, the
  symmetry of the damage). They were made with intermediate versions of the code and are not
  used in the paper.
