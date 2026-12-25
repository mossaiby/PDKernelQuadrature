# insf-1: argument sheet and outline

Source: draft `main.tex` from `archive/insf_1.zip`.
Target: Computational Mechanics (Springer, sn-jnl with sn-mathphys-num); earlier
Computers and Mathematics with Applications.
Authors: Mahsa Sotudeh (UI), Farshid Mossaiby (UI, corresponding).
Funding: INSF grant 40505787 (acknowledged for the work as a whole).

## Argument sheet

Problem. In 3D meshfree PD (the standard Silling-Askari scheme), the integral over a
spherical horizon is evaluated by a nodal sum with partial-volume factors beta. The usual
distance-based beta ignores the real cell-sphere intersection, so the integration error
depends on bond orientation. 3D families are also large (122 to 924 nodes for m = 3 to 6),
so each force evaluation is expensive.

Gap. Sotudeh et al. (2025) built positive quadrature weights for complete 2D (disk)
neighborhoods by polynomial exactness, plus reduced (sparse) rules. Not done before:
(1) 3D spheres; (2) a check that polynomial exactness is the right target for PD integrands
(their 2D dispersion results show higher degree is not always better); (3) OSB-PD;
(4) reduced rules in 3D, where the cost matters most.

Contribution.
1. Quadrature weights on the cubic grid for complete spherical horizons, m = 3 to 6,
   with positivity-constrained least-norm weights (same optimization as the 2D work).
2. A kernel-adapted basis: each Cartesian monomial divided by the power of r in the linearized
   force (r^3 for BB-PD, r^2 for LPS), with the influence function built into the exactness
   conditions (closed-form radial moments for constant and Gaussian omega). Degree 4 makes the
   rules exact for the linearized force of every quadratic displacement field, hence exact wave
   speeds. (Decided 2026-12-05, replacing the shared 1/r^2 basis of degree 0 and 2; a 1/r basis
   for LPS was tested and did not help.)
3. Reduced rules in 3D (fewer active nodes, same horizon), one subset per model, omega, degree
   and m, selected by a beam search over symmetry classes (select_reduced.py): outer shell kept,
   active nodes generate Z^3 (no zero-energy modes), score s <= 0.5, Q4-R below standard at every k.
   (Decided 2026-12-05, replacing the trial-and-error subsets of A4.)
3b. LPS Q4 weights are dispersion-optimal (min max_k |e|/|e_std|, w >= 0.1, e = 0 at roots of
   e_std), at the user's request that LPS Q4 be below standard for ALL k (2026-12-05).
   The LPS rules (Q4 weights and the reduced subsets) are derived per nu (user, 2026-12-06):
   nu = 1/3 in quadrature/ (Example 1), nu = 1/4 in quadrature/nu-0.25/ (fracture examples);
   --nu option of select_reduced.py, derive_rules.py, dispersion.py gives any other nu.
   BB and Q2 keep minimum norm.
4. Rules for both BB-PD (PMB) and OSB-PD (LPS, Silling et al. 2007), one set per model and omega.
5. Weights published as ready-to-use tables (supplementary data). [Q7: where]

Main claim and evidence.
- C1: Q4 integrates p1/r^p and p2/r^p exactly (by construction) and has the smallest error for
  the degree-6 numerator p3 and for the non-polynomial p4 in both models. C2 (Cartesian) is not uniformly better than the standard scheme.
  Evidence: Tables 1-2, m = 3.
- C2: Q4 and Q4-R are below the standard scheme at EVERY k in all 32 cases (both models, both
  omega, m = 3-6), checked pointwise on the 3141 k of dispersion.py. BB full: mean factor 5-460.
  LPS full: m = 3 factor 3-28; m >= 4 mean error 1e-2 to 1e-6 1/m (fit, not independent).
  Long-wave relative error <= 2e-7 at k = 10/m. Full Q2 mostly worse than standard; Q2-R better
  on average (selection). Two reduced sets = full family (BB gauss Q2 m3, LPS gauss Q4 m3).
  nu = 1/4: the nu = 1/3 rules exceed standard (gauss m = 3 full 16% of k, L; reduced up to 10%);
  the rules derived for nu = 1/4 are below standard at every k in all 16 LPS cases, full and
  reduced (LPS gauss m = 3 then has a 66-node Q4-R).
  The old "15 of 16" claim used means only; pointwise the old min-norm LPS Q4 was worse at m = 3
  for k*delta > ~2 and for m >= 4 near the roots of e_std.
  Evidence: dispersion/dispersion.py, summary.csv (2026-12-05).
- C3: Reduced rules keep the crack paths of the standard scheme in 3D fracture with
  about 21-26% less run time. Evidence: three fracture examples, BB and OSB, visual comparison
  of damage and wall-clock times. [No quantitative crack-path measure; Q5, Q6]
  [The runs used the earlier Q2-R weights (1/r^2, no omega); they must be rerun with Q4-R.]

Examples.
- Ex. 1, dispersion (verification against the exact integral dispersion relations):
  question = which basis/degree and which reduced set keep dispersion close to exact.
- Ex. 2, crack branching in a pre-cracked plate, m = 5 (comparison with the standard scheme,
  not validation): does reduced integration change the branching pattern? cost?
- Ex. 3, plate with three pre-cracks, m = 3: same question, multiple interacting cracks.
- Ex. 4, plate with two parallel inclined pre-cracks, m = 4: same question, crack coalescence.

Limitations to state.
- Weights only for complete neighborhoods; near boundaries and cracks the draft does not
  say what is used. [Q3]
- Only m = 3 to 6, degree <= 4.
- Fracture comparisons are against the standard scheme, not experiments; agreement is visual.

## Data facts (checked from the CSVs)

- Family sizes on the cubic grid, source node excluded: 122, 256, 514, 924 (m = 3..6). The
  draft's 123, 257, 515, 925 include the source node.
- First octant incl. axes: 28 nodes for m = 3 (matches Table 1).
- Dispersion CSVs: written by dispersion/dispersion.py; k from 0 to pi/delta (delta = 1 mm,
  k in 1/m); one file per model, influence function, node set and m, L and T columns.
- T and V curves coincide by symmetry, except reduced m = 6 (T error 0.1, V error 11 for
  degree 2): the reduced m = 6 point set is not symmetric under y <-> z. [Q4]
- (Old data; superseded) BB and OSB errors differed by a few percent only. With the recomputed
  data, the LPS standard scheme is 6-10 times more accurate than BB for L waves.

## Planned outline (one line per paragraph)

Abstract: 3D PD integration problem; gap; kernel-adapted weights; reduced rules; BB and OSB;
dispersion and three fracture tests; finding in words.

1. Introduction
   1. PD in one paragraph: nonlocal, cracks without remeshing; BB and SB.
   2. Discretization matters: survey of schemes (FEM, collocation, quadrature) with citations.
   3. Standard meshfree scheme and its two problems in 3D: cost and partial volumes.
   4. Existing remedies: Scabbia et al. (quasi-analytical volumes), Shojaei et al.
      (collocation/hybrid), Sotudeh et al. (2D quadrature + reduced rules).
   5. What is missing (the four gaps above), stated once.
   6. Contribution paragraph.
   7. Roadmap.
2. Peridynamic formulations and the standard discretization
   2.1 Equation of motion, family, bond kinematics.
   2.2 BB-PD (PMB): micromodulus (cases for 1D/2D/3D? only 3D used), critical stretch, damage.
   2.3 OSB-PD (LPS): weighted volume, dilatation, force state, critical stretch.
   2.4 Standard discretization with beta; velocity-Verlet; time step.
3. Quadratures for complete spherical horizons
   3.1 Quadrature by polynomial exactness (1D illustration, positivity).
   3.2 The 2D disk rule of Sotudeh et al. (short).
   3.3 Extension to the sphere: unknowns, equations, optimization, symmetry.
   3.4 Kernel-adapted basis (r^-3 BB, r^-2 LPS), degree 4, omega moments.
   3.5 Test: integration of p1-p4 over r^3 and r^2 (Tables 1-2).
   3.6 Use in the PD models (one rule per model and omega).
4. Reduced quadratures and dispersion analysis
   4.1 Reduced rules: idea and selection. [Q4]
   4.2 Dispersion relations, BB (L, T; V = T by symmetry).
   4.3 Dispersion relations, OSB (dilatation term for L only).
   4.4 Discrete dispersion relations with a general quadrature.
5. Numerical examples
   Opening paragraph: shared settings (material, time integration, damage, hardware).
   5.1 Example 1: dispersion analysis (figures and table for BB and LPS, constant then Gaussian influence function).
   5.2 Example 2: crack branching (schematic, damage maps, timing table).
   5.3 Example 3: three pre-cracks.
   5.4 Example 4: two parallel pre-cracks.
   One timing table for Examples 2-4.
6. Conclusions (what was built; what the tests show; limitations and next steps).
Back matter: Acknowledgments, competing interest, generative AI, data availability, CRediT.

## Open questions for the authors

Q1. Basis r^-2. The draft says the PMB kernel has a factor 1/r^2. With constant c, the
    linearized PMB force density is c (e . eta) e / xi, i.e. a 1/r factor, and the BB
    dispersion integrand is (1 - cos kx) x^2 / xi^3, also O(1/r) in size. Where does 1/r^2
    come from? (Maybe the influence of eta ~ xi cancels one power?) The justification must
    be correct in the paper.
    [Resolved 2026-12-05: the basis now uses the power of the linearized force, r^-3 for BB
    and r^-2 for LPS; Section 2 states the count.]
Q2. Origin. With the source node excluded, the integrand is never evaluated at r = 0, and
    p/r^2 is integrable in 3D. Is the cut-off eps = 1e-5 needed at all, and in which units
    (absolute in m, or relative to dx)?
Q3. Incomplete neighborhoods. Near free surfaces and cracks, which weights are used in the
    fracture examples: standard beta scheme, or the extended WLS of the 2D paper?
    Are broken bonds simply dropped from the quadrature sum (weights not recomputed)?
Q4. Reduced rules. How were the active nodes chosen (68, 116, 92, 458 for m = 3..6)? Why
    does m = 5 have fewer than m = 4? Is the m = 6 reduced set meant to be asymmetric in y-z?
Q5. Fracture parameters: critical stretch s0 (or energy release rate G0), Poisson's ratio
    for OSB, influence function omega, damping, boundary layers for the velocity BCs, pre-crack
    position (in which plane, through-thickness?). Ex. 2 uses a traction of 12 MPa: applied
    as body force in a boundary layer, how thick?
Q6. Timings: hardware, serial or parallel (OpenCL/GPU?), one run at a time on an idle
    machine? Are the "standard" runs the beta-scheme (not the total proposed quadrature)?
Q7. Weights: where will the files go (Zenodo, GitHub, journal supplement)? Remark 1 and
    two \cite{...} placeholders need it.
Q8. Dispersion error: e_omega = omega_exact - omega_num in rad/s? Its size (up to ~1e3 vs
    omega ~ 1e7) suggests either a different unit or that a relative error would read better.
    Shall I plot the relative error |e|/omega_exact?
Q9. Title. Per the house PD rule the title should name the contribution, e.g.
    "Kernel-adapted quadratures and reduced integration for three-dimensional peridynamics".

## Answers from the authors (2026-11-28)

A1. The force is not linearized, so the factor 1/(xi ||xi+eta||) ~ 1/r^2 is the right one.
A2. Exact zero was tested and changes nothing; the paper uses exact zero (no eps).
A3. Near boundaries and cracks: the standard beta scheme.
A4. Reduced rules: (i) symmetric, (ii) as few nodes as possible with positive weights,
    (iii) errors below the standard scheme. Found by trial and error, not optimal; Claude may
    suggest other patterns to test.
A5. G0 = 204 J/m^2, nu = 1/4 (numerical examples only; dispersion uses nu = 1/3),
    omega = exp(-||xi||^2/delta^2), loads only on the boundary nodes, pre-cracks through the
    thickness.
A6. Timings: CPU, OpenMP, idle machine; "standard" = beta scheme.
A7. GitHub; \todo for the URL.
A8. e_omega has the unit of omega. Plot |e|/omega_exact as well, keep both versions.
A9. New title adopted; old title kept as a comment.

## Answers from the authors, second round (2026-11-28)

B1. Dispersion values are normalized by c_0 = sqrt(E/rho) (unit 1/m). Done in text, table,
    captions, plot labels.
B2. g3 exact integral: the authors fix it themselves (TODO stays).
    Resolved (8a6e118): the integration test was recomputed with the derived weights and the
    TODO removed. The current integration test (subsec:IntegrationTest) no longer uses g1-g4.
B3. m = 6 reduced asymmetry: real; the authors work it out (TODO stays).
    Resolved: all rules are now built from the symmetry classes of the cube (family.py,
    select_reduced.py), so every reduced rule has the full cubic symmetry; the TODO is gone.
B4. Type column: 1 = proposed rule, 0 = standard (beta) scheme.
B5. Ex. 2 pre-crack 50 mm. Ex. 4 pre-cracks 5 mm at 60 deg, 2 mm apart (drawn as a 2 mm
    horizontal gap between the inner tips).
B6. Weights minimize sum w^2 (text already says so).
B7. Seleson: one chapter entry, doi 10.1007/978-3-319-22977-5_39-1.

## Still open

- Resolved from Total_Long.nb (omegaExactL1): the dispersion study fixes delta = 1 mm,
  dx = delta/m, k up to pi/delta; the family holds nodes with r <= delta only, with partial
  beta for delta - dx/2 < r <= delta. The CSVs store |omega_h - omega|/c_0 (reproduced to
  6 digits). Column 5 (exact omega/c_0) recomputed with delta = 1 mm; relative plots rebuilt.
  The standard scheme underestimates omega at every k (e_omega > 0).
- Sign of e_omega for Q0/Q2 is not in the data (absolute values only).
- eq:Beta: resolved (authors): only nodes with xi <= delta are selected; middle case now
  ends at xi <= delta.
- m = 4, L, reduced CSV stops at k = 2900; the mean in the summary table uses fewer points.
- Is the Type assignment fixed during the run?
