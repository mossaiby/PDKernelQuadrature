# insf-1: terms and symbols

Use one term per concept throughout the paper.

## Terms

| term | meaning | avoid |
|---|---|---|
| horizon | radius delta of the neighborhood; also the ball S itself | "support", "influence radius" |
| family | discrete set F_i of nodes j != i whose cells overlap the horizon | "neighbor list" in prose |
| complete horizon | horizon fully inside the body, no broken bonds | "full neighborhood" |
| standard scheme | meshfree nodal sum with the distance-based beta of Silling and Askari | "conventional method" |
| quadrature rule / rule | set of weights w_i on the family | "quadrature" alone for the method |
| reduced rule | rule with nonzero weights on a symmetric subset of the family | "sparse quadrature" |
| kernel-adapted basis | Cartesian monomials divided by r^p (p = 3 for BB-PD, p = 2 for LPS), times omega in the exactness conditions | "singular basis", "modified basis" |
| horizon ratio | m = delta / dx | "m-ratio" |
| BB-PD, PMB | bond-based PD, prototype microelastic brittle model | |
| OSB-PD, LPS | ordinary state-based PD, linear peridynamic solid | |
| L, T, V | longitudinal and the two transverse wave modes | |

## Rule names

| name | basis | degree | nodes |
|---|---|---|---|
| Q2 | kernel-adapted (monomial / r^p), one set per model and omega | 2 | whole family |
| Q4 | kernel-adapted, one set per model and omega; LPS weights dispersion-optimal | 4 | whole family |
| C2 | Cartesian, omega = 1 | 2 | whole family |
| Q2-R, Q4-R | as Q2, Q4 | 2, 4 | reduced set, one per model, omega, degree and m (quadrature/reduced-sets.json) |
| dispersion-optimal weights | LPS Q4: exact to degree 4, w >= 0.1 dx^3, minimize max_k of error ratio to the standard scheme | | |

## Symbols

| symbol | meaning | unit |
|---|---|---|
| x, x_i | reference position, of node i | m |
| xi = x' - x, xi = norm of it | bond vector, bond length | m |
| eta | relative displacement u' - u | m |
| r | distance from the source node (in the quadrature) | m |
| delta | horizon | m |
| dx | grid spacing | m |
| m | horizon ratio delta/dx | - |
| S | horizon ball (\mathscr{S}) | - |
| F_i | family of node i (\mathscr{F}_i) | - |
| V_i | cell volume dx^3 | m^3 |
| beta_ij | partial-volume factor of the standard scheme | - |
| w_j | quadrature weight (dimensionless, scaled by V) | - |
| N | family size (122, 256, 514, 924) | - |
| c | PMB micromodulus 12E/(pi delta^4) | N/m^6 |
| s, s0 | bond stretch, critical stretch | - |
| chi | bond status (1 intact, 0 broken) | - |
| phi | damage | - |
| omega (underlined) | influence function, 1 or exp(-xi^2/delta^2); used in BB-PD and LPS | - |
| q | weighted volume | m^5 |
| theta | dilatation | - |
| kappa, mu | bulk and shear moduli | Pa |
| E, nu | Young's modulus, Poisson's ratio | Pa, - |
| G0 | critical energy release rate | J/m^2 |
| rho | density | kg/m^3 |
| k | wavenumber | 1/m |
| omega | angular frequency | rad/s |
| c_0 | bar wave speed sqrt(E/rho), used to normalize omega and e_omega | m/s |
| e_omega | dispersion error omega_exact - omega_num; reported as e_omega/c_0 | rad/s (e_omega/c_0: 1/m) |
| g_1..g_4 | test integrands | - |
| ell | width of the Gaussian pulse of the wave test (not sigma: sigma is the traction of Example 2) | m |
| U, d | amplitude and unit polarization of a wave or of the pulse; d = <2,3,6>/7 in the wave test | m, - |
| k (bold), e_k, P_k | wave vector, its direction, projector e_k (x) e_k onto the longitudinal part | 1/m, -, - |
| U_k | Fourier coefficient of the displacement on the periodic grid | m |
| vartheta_J | phase per velocity-Verlet step of a mode, cos vartheta = 1 - (omega dt)^2/2 | - |
| t_f | end time of the wave test, 4 delta / c_0 | s |
| e_u | relative L2 error of the displacement in the wave test | - |

Clash to watch: omega (frequency) vs underlined omega (influence function).
