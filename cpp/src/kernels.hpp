// Per-node kernels of the explicit PD fracture solver (BB-PD / PMB and LPS).
//
// Every function here works on one node i and only reads the state of other nodes, except the
// mirror step, which marks bonds broken on both sides. The same code runs in the OpenMP loops of
// engine_omp.cpp and in the CUDA kernels of engine_cuda.cu (one thread per node).
//
// Discretization (paper, eq. DiscreteEOM): the integral over the horizon of node i is a sum over
// the family offsets s with weight W_is, which is the standard factor beta_s dx^3 for a node in
// the standard scheme and the rule weight w_s dx^3 for a node with a complete horizon. The family
// is a fixed stencil of offsets on the uniform grid, so a bond needs only one byte of state.
#pragma once

#include "common.hpp"

// Everything the kernels need, as raw pointers (host or device memory).
struct Ctx {
  long n = 0;  // number of nodes

  // Stencil of family offsets; the first `nact` entries have a nonzero rule weight.
  int ns = 0, nact = 0;
  const long* s_lin = nullptr;     // linear index offset of the neighbor
  const int* s_mirror = nullptr;   // index of the opposite offset
  const real* s_ex = nullptr;      // bond vector [m]
  const real* s_ey = nullptr;
  const real* s_ez = nullptr;
  const real* s_xi = nullptr;      // bond length [m]
  const real* s_om = nullptr;      // influence function
  const real* s_wstd = nullptr;    // beta dx^3 (standard scheme)
  const real* s_wrule = nullptr;   // w dx^3 (quadrature rule)

  // Bond state of (node i, offset s) at st[i * st_i + s * st_s].
  uint8_t* st = nullptr;
  long st_i = 0, st_s = 0;

  // Node fields.
  real *ux = nullptr, *uy = nullptr, *uz = nullptr;
  real *vx = nullptr, *vy = nullptr, *vz = nullptr;
  real *ax = nullptr, *ay = nullptr, *az = nullptr;
  real *theta = nullptr, *qinv = nullptr;  // LPS: dilatation and 1/q used in this step
  const real* qstd_inv = nullptr;          // LPS: 1/q of the standard scheme, per node
  real qrule_inv = 0;                      // LPS: 1/q of the rule (same for every complete horizon)
  uint8_t *mode = nullptr, *mode_next = nullptr, *broke = nullptr;
  const uint8_t* tag = nullptr;            // 1: top boundary layer, 2: bottom layer, 0: other

  // Model and material.
  int lps = 0;            // 0: BB-PD (PMB), 1: LPS
  real rho = 0, c = 0;    // density, BB micromodulus
  real kappa = 0, mu = 0; // LPS moduli
  real s0 = 0;            // critical stretch

  // Loading: 1 = body force +-load on the tagged layers (traction / dx), 2 = velocity +-load in y.
  int load_kind = 0;
  real load = 0;

  real dt = 0;
  int check_all = 1;  // rule nodes also test the zero-weight bonds for breaking
  // Each end's force state is weighted with its own node's weight (W_is for T[x_i], W_j,-s for
  // T[x_j]), instead of node i's weight for both. The two agree unless i and j use different
  // schemes; at that boundary only this form is energy-consistent (equal and opposite forces).
  int pair_weights = 0;
};

// Weight of the reverse bond (j, -s), with the scheme of node j.
PD_HD real weight_of(const Ctx& C, long j, int s) {
  const real* W = C.mode[j] == MODE_RULE ? C.s_wrule : C.s_wstd;
  return W[C.s_mirror[s]];
}

PD_HD uint8_t* bond_state(const Ctx& C, long i, int s) { return C.st + i * C.st_i + s * C.st_s; }

// Deformed bond of (i, s): unit vector m, extension e = |xi + eta| - |xi|, without cancellation.
PD_HD void deformed_bond(const Ctx& C, long i, int s, long j, real& mx, real& my, real& mz, real& e) {
  real hx = C.ux[j] - C.ux[i], hy = C.uy[j] - C.uy[i], hz = C.uz[j] - C.uz[i];
  real ex = C.s_ex[s], ey = C.s_ey[s], ez = C.s_ez[s], xi = C.s_xi[s];
  real d = 2 * (ex * hx + ey * hy + ez * hz) + hx * hx + hy * hy + hz * hz;  // |xi+eta|^2 - |xi|^2
  real len = pd_sqrt(xi * xi + d);
  e = d / (len + xi);
  mx = (ex + hx) / len, my = (ey + hy) / len, mz = (ez + hz) / len;
}

// Number of bonds a node evaluates: all of them in the standard scheme; in the rule only those
// with nonzero weight, or all of them for the breaking test when check_all is set.
// With pair weights, a rule node needs all bonds: a zero-weight bond still carries the force of
// a neighbor in the standard scheme.
PD_HD int force_count(const Ctx& C, uint8_t mode) {
  return mode == MODE_RULE && !C.pair_weights ? C.nact : C.ns;
}
PD_HD int check_count(const Ctx& C, uint8_t mode) {
  return mode == MODE_RULE && !C.check_all ? C.nact : C.ns;
}
// A zero-weight bond of a rule node whose neighbor is also in the rule carries no force.
PD_HD bool idle_bond(const Ctx& C, uint8_t mode, int s, long j) {
  return mode == MODE_RULE && s >= C.nact && C.mode[j] == MODE_RULE;
}

// Start of a step: first half kick and drift of velocity Verlet, prescribed velocities.
PD_HD void kick_drift(const Ctx& C, long i, real t_new) {
  C.mode[i] = C.mode_next[i];
  C.broke[i] = 0;
  real h = real(0.5) * C.dt;
  C.vx[i] += h * C.ax[i], C.vy[i] += h * C.ay[i], C.vz[i] += h * C.az[i];
  C.ux[i] += C.dt * C.vx[i], C.uy[i] += C.dt * C.vy[i], C.uz[i] += C.dt * C.vz[i];
  if (C.load_kind == 2 && C.tag[i]) {
    real v = C.tag[i] == 1 ? C.load : -C.load;
    C.vy[i] = v, C.uy[i] = v * t_new;
  }
}

// End of a step: acceleration from the force density, second half kick.
PD_HD void finish(const Ctx& C, long i, real fx, real fy, real fz) {
  if (C.load_kind == 1 && C.tag[i]) fy += C.tag[i] == 1 ? C.load : -C.load;
  real ax = fx / C.rho, ay = fy / C.rho, az = fz / C.rho, h = real(0.5) * C.dt;
  C.ax[i] = ax, C.ay[i] = ay, C.az[i] = az;
  C.vx[i] += h * ax, C.vy[i] += h * ay, C.vz[i] += h * az;
  if (C.load_kind == 2 && C.tag[i]) C.vy[i] = C.tag[i] == 1 ? C.load : -C.load;
}

// A node broke a bond of its own: it leaves the rule for the rest of the run.
PD_HD void mark_broken(const Ctx& C, long i) {
  C.broke[i] = 1;
  store_relaxed(C.mode_next + i, MODE_STANDARD);
}

// BB-PD (PMB): breaking test and force of node i, then the second half kick.
PD_HD void bb_force(const Ctx& C, long i) {
  uint8_t mode = C.mode[i];
  const real* W = mode == MODE_RULE ? C.s_wrule : C.s_wstd;
  // With pair weights, a rule node also visits its zero-weight bonds to neighbors in the standard
  // scheme; without the full breaking test, it skips those to rule neighbors.
  int cnt = C.pair_weights ? C.ns : check_count(C, mode);
  real fx = 0, fy = 0, fz = 0;
  bool broke = false;
  for (int s = 0; s < cnt; ++s) {
    uint8_t* p = bond_state(C, i, s);
    if (load_relaxed(p) != BOND_INTACT) continue;
    long j = i + C.s_lin[s];
    if (C.pair_weights && !C.check_all && idle_bond(C, mode, s, j)) continue;
    real mx, my, mz, e;
    deformed_bond(C, i, s, j, mx, my, mz, e);
    real str = e / C.s_xi[s];
    if (str > C.s0) {
      store_relaxed(p, BOND_BROKEN);
      broke = true;
      continue;
    }
    // PMB: T[x_i]<xi> = c om s m / 2 on both ends, so the pair force has the mean weight.
    real w = C.pair_weights ? real(0.5) * (W[s] + weight_of(C, j, s)) : W[s];
    real f = C.c * C.s_om[s] * str * w;
    fx += f * mx, fy += f * my, fz += f * mz;
  }
  if (broke) mark_broken(C, i);
  finish(C, i, fx, fy, fz);
}

// LPS, first pass: breaking test and dilatation of node i.
PD_HD void lps_theta(const Ctx& C, long i) {
  uint8_t mode = C.mode[i];
  const real* W = mode == MODE_RULE ? C.s_wrule : C.s_wstd;
  int cnt = check_count(C, mode);
  real sum = 0;
  bool broke = false;
  for (int s = 0; s < cnt; ++s) {
    uint8_t* p = bond_state(C, i, s);
    if (load_relaxed(p) != BOND_INTACT) continue;
    long j = i + C.s_lin[s];
    real mx, my, mz, e;
    deformed_bond(C, i, s, j, mx, my, mz, e);
    if (e / C.s_xi[s] > C.s0) {
      store_relaxed(p, BOND_BROKEN);
      broke = true;
      continue;
    }
    sum += C.s_om[s] * C.s_xi[s] * e * W[s];
  }
  real qi = mode == MODE_RULE ? C.qrule_inv : C.qstd_inv[i];
  C.qinv[i] = qi;
  C.theta[i] = 3 * qi * sum;
  if (broke) mark_broken(C, i);
}

// LPS, second pass: force of node i, T[x_i]<xi> - T[x_j]<-xi> summed with the weights of node i.
PD_HD void lps_force(const Ctx& C, long i) {
  uint8_t mode = C.mode[i];
  const real* W = mode == MODE_RULE ? C.s_wrule : C.s_wstd;
  int cnt = force_count(C, mode);
  real ti = C.theta[i], qi = C.qinv[i];
  real fx = 0, fy = 0, fz = 0;
  for (int s = 0; s < cnt; ++s) {
    if (load_relaxed(bond_state(C, i, s)) != BOND_INTACT) continue;
    long j = i + C.s_lin[s];
    if (idle_bond(C, mode, s, j)) continue;
    real mx, my, mz, e;
    deformed_bond(C, i, s, j, mx, my, mz, e);
    real om = C.s_om[s], xi = C.s_xi[s], tj = C.theta[j], qj = C.qinv[j];
    real t_i = 3 * C.kappa * om * xi * qi * ti + 15 * C.mu * om * qi * (e - ti * xi / 3);
    real t_j = 3 * C.kappa * om * xi * qj * tj + 15 * C.mu * om * qj * (e - tj * xi / 3);
    real t = C.pair_weights ? t_i * W[s] + t_j * weight_of(C, j, s) : (t_i + t_j) * W[s];
    fx += t * mx, fy += t * my, fz += t * mz;
  }
  finish(C, i, fx, fy, fz);
}

// After a breaking pass: a node that broke bonds marks them broken on the other side as well,
// and the neighbors leave the rule too (their horizon is no longer complete).
PD_HD void mirror(const Ctx& C, long i) {
  if (!C.broke[i]) return;
  for (int s = 0; s < C.ns; ++s) {
    if (load_relaxed(bond_state(C, i, s)) != BOND_BROKEN) continue;
    long j = i + C.s_lin[s];
    store_relaxed(bond_state(C, j, C.s_mirror[s]), BOND_BROKEN);
    store_relaxed(C.mode_next + j, MODE_STANDARD);
  }
}
