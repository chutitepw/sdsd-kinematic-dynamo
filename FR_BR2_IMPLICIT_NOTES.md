# FR(g_DG)–BR2, sub-iterative divergence cleaning and implicit time stepping in CHORUS SDSD

Branch `FR-BR2`. The original spectral difference (SD) + BR1 scheme is untouched and stays selectable;
everything new is switched on from an optional block at the end of `QUAD.INP`.
Input files without that block run exactly as before.

## 1. Files

| File | Content |
|---|---|
| `fr_setup.f90` | Gauss–Legendre points/weights, 1D operators (`h_r'`, `h_r(0)`, `h_r(1)`, `g_L'`, `g_R'`), solution-point metrics, static BR2 face-lifting vectors, generic face exchange `fr_exchange` |
| `fr_resid.f90`, `fr_trace.inc` | FR–BR2 residual `fr_compresid` (interior faces, processor faces, both boundaries), `fr_getGlobDivB`, `fr_fill_Qvf` |
| `fr_divclean.f90` | solver divergence `D`, its exact transpose `D^T M`, preconditioned CG cleaning `divclean` |
| `implicit.f90` | ESDIRK driver (trapezoidal rule, ESDIRK2), Newton, right-preconditioned GMRES, element colouring, block-Jacobi preconditioner |
| `bc_check.f90` | boundary-condition monitor, writes `bcCheck.out` |
| `fr_selftest.f90` | verification tests, only run when the environment variable `SDSD_SELFTEST` is set |
| modified | `setup3d.F90` (new variables), `readinput.f90` (optional block), `init_setup.f90` (points, allocation, restart interpolation), `compresid.f90` and `iterations.f90` (dispatch), `makefile`, `rundir/QUAD.INP` |

## 2. Input (`QUAD.INP`, appended block; the block starts at the line that contains `FR-BR2`)

```
-------------- FR-BR2 scheme (optional block) ----
1        ischeme   0 = SD + BR1 (original), 1 = FR g_DG + BR2
6d0      br2_eta   BR2 penalty factor eta_f
0        restart file holds SD (Chebyshev-Gauss) points (1 = yes)
-------------- sub-iterative divergence cleaning -
0        dc_freq   check div(B) every n iterations (0 = off)
1d-9     dc_trig   clean only when RMS div(B) exceeds this   [G/cm]
1d-10    dc_tol    stop when RMS div(B) is below this        [G/cm]
20       dc_maxit  cap on the CG sub-iterations
-------------- implicit time stepping ------------
0        itime     0 = explicit k_stage, 1 = trapezoidal, 2 = ESDIRK2(1)3L[2]SA
1d-6     Newton relative tolerance
1d-3     GMRES relative tolerance
30       Krylov subspace size
4        maximum GMRES cycles (restarts) per Newton step
1        preconditioner (0 = none, 1 = element block Jacobi)
0        rebuild the preconditioner every n steps (0 = frozen)
```

`dc_freq > 0` and `itime > 0` need `ischeme = 1`. `N = 4` is still the 4th-order setting.
The RMS of div(B) printed at start-up ("Initial RMS of div(B)") is the scale for `dc_trig` / `dc_tol`.

## 3. Spatial scheme (item 1 and 2)

* `N` Gauss–Legendre solution points per direction; the `N x N` points of a face are the SD boundary
  flux points (index 1 and `N+1`), so `Gfp2Lfp`, `map1`, `S1/S2/S3`, the face velocities and the face
  resistivities are reused. The interior flux points are not used by the FR residual.
* Flux divergence: `sum_r F~_r h_r'(xi_i) + (F~com_L - F~_L) g_L'(xi_i) + (F~com_R - F~_R) g_R'(xi_i)` with the
  Radau (g_DG) correction functions, `g_L = (-1)^N (P_N - P_{N-1})/2`. For `N = 3` this gives
  `g_L'(xi_i) = -5.3238, 1.5, -0.6762`. The example table in the CG note (`-4.5238, 0.5, 0.1238`) is a
  different correction function: it is `g_SD = (1 - x) P_{N-1}/2`, the one that recovers the SD scheme.
* Gradient (chain-rule form, the same form as in "Conjugate Gradient Divergence Cleaning Procedure"):
  `grad Q = (1/|J|) sum_d S_d ( d_d Q + g_L' dQ_L + g_R' dQ_R )`, `dQ = Qcom - Qown`, `Qcom = (Q- + Q+)/2`.
* BR2: the common resistive flux of face `f` uses `grad Q^D|_f + eta_f r_f|_f` on each side, where `r_f` is
  the lifting of the jump on face `f` only. `r_f|_f = c_f (x) dQ` with the static vector
  `c_f = sum_m h_m(face) g'(xi_m) S_d(m)/|J_m|` (`frcl`). The residual of an element therefore depends on
  its face neighbours only, and one halo exchange per residual (`u`, `Q`, `grad Q^D|_f`, 19 numbers per
  face point) replaces the two exchanges of the SD–BR1 path.
* Inviscid common flux: `getrusanovflux`, unchanged.

## 4. Boundary conditions (item 3)

What the code imposes (identical in the SD and FR paths; `fr_bcstate`, `BCflux`):

| | base, r = 0.69 R (INLET, perfect conductor) | top, r = R (OUTLET, radial field) |
|---|---|---|
| B ghost state | `B_n -> -B_n`, `B_t` copied: common `B_r = 0` | `B_t -> -B_t`, `B_n` copied: common `B_theta = B_phi = 0` |
| psi ghost state | `psi_ghost = psi`: zero jump, no value imposed; the psi-equation flux `c_h B_n` is zero | `psi_ghost = -psi`: `psi = 0` |
| resistive flux | `J_theta = J_phi = 0` (tangential electric field `eta J_t = 0`) | `J_r = 0`, `J_theta`, `J_phi` from the interior |

* The GLM sub-system `(B_n, psi)` has one incoming characteristic per boundary; `B_n = 0` at the base and
  `psi = 0` at the top is a correct count.
* `visMagBC_pc` zeroes four entries of the gradient tensor in the local spherical frame. Entry by entry
  these are not the derivatives named in its comment (e.g. the `(theta,r)` entry is `dB_theta/dr`, not
  `d(r B_theta)/dr`), but only the curl enters the flux and the combination gives exactly
  `J_phi = (1/r) d(r B_theta)/dr - (1/r) dB_r/dtheta = 0` and `J_theta = 0`. The perfect-conductor
  condition of Eq. (35) is implemented correctly.
* `visMagBC_pr` only changes `J_r` (set to zero, consistent with `B_t = 0` on the surface); the diagonal
  entries it zeroes never enter the curl. Eq. (36) is implemented correctly; `d(r^2 B_r)/dr = 0` is not
  imposed separately (it follows from div B = 0).
* The conditions are weak (ghost states). `bcCheck.out` monitors the interior trace. On a 4x6 test mesh
  (864 cells, N = 4) with the paper's initial condition, which is not radial at the top:

  | day | SD–BR1 top `rms(B_t)/rms(B)` | FR–BR2 top | SD base `rms(B_r)/rms(B)` | FR base |
  |---|---|---|---|---|
  | 0.03 | 0.68 | 0.52 | 3.8e-3 | 2.1e-3 |
  | 0.2 | 0.63 | 0.062 | 3.8e-3 | 2.1e-3 |
  | 1 | 0.39 | 0.014 | 3.6e-3 | 2.0e-3 |
  | 4 | 0.040 | 0.006 | 3.2e-3 | 1.6e-3 |

  BR1 has no penalty on the boundary jump, so the Dirichlet part of the top condition takes days to
  reach the interior trace; BR2 enforces it within a fraction of a day.

## 5. Sub-iterative divergence cleaning (item 4)

`divclean` follows the CG note: preconditioned CG (preconditioner `M^-1`, `M = w_i w_j w_k |J|`) on
`J(B) = 1/2 sum M d^2`, `d = D B` = trace of the BR2-corrected gradient, i.e. the divergence the Powell and
GLM terms see. Face corrections in `D`: interior/processor `(B_nb - B_own)/2`; base `-(B.n) n`; top
`(B.n) n - B`. `D^T` is the exact transpose including both boundaries (`<p,Hq> = <q,Hp>` to 13 digits).
It is only run when the global RMS of `d` exceeds `dc_trig`; psi is not changed. `divclean.out` lists the
RMS before/after for all cells, the base cells and the top cells.

## 6. Implicit time stepping (item 5)

* `itime = 1`: trapezoidal rule; `itime = 2`: ESDIRK2(1)3L[2]SA (gamma = 1 - sqrt(2)/2, L-stable).
  Both are driven by the same ESDIRK stage solver, so adding other tableaux is a few lines.
* Stage equation `Q - gamma dt R(Q) = rhs` solved by Newton + right-preconditioned restarted GMRES; the
  only spatial operation is `compresid` (the existing residual, GPU directives included).
* The kinematic residual is linear in `Q`, so `J v = v - gamma dt R(v)` is used exactly (`im_linear = 1`
  in `setup3d.F90`); the finite-difference JFNK product of Modi et al. is coded for `im_linear = 0`.
* Block Jacobi: one dense `(4 N^3)^2` block per hexahedron, probed with `colours x 4 N^3` residual
  evaluations (distance-1 colouring is enough because BR2 is compact; 4 colours on the cubed sphere),
  inverted on the host, stored in single precision, frozen. Storage: `4 (4 N^3)^2` bytes per element,
  0.26 MB for `N = 4`, i.e. about 21 GB for the 81 000-cell 15x30 mesh.
* The prescribed flow is frozen during a step, as in the explicit schemes.

## 7. Verification (gfortran 13 + OpenMPI, CPU, cubed-sphere meshes from `MakeCubedSphere`)

Manufactured solution `Q = q(x) cos(t/T)` that satisfies both boundary conditions, smooth flow and
resistivity, `N = 4`, RK4 with a time step small enough that the error is spatial
(`SDSD_SELFTEST=2`). Relative L2 error of B:

| mesh (radial x zonal) | cells | SD–BR1 | FR–BR2 |
|---|---|---|---|
| 3x4 | 288 | 1.37e-3 | 9.83e-4 |
| 4x6 | 864 | 4.09e-4 | 2.35e-4 |
| 6x9 | 2916 | 1.12e-4 | 6.34e-5 |
| 8x12 | 6912 | 4.38e-5 | 2.53e-5 |
| observed order (last two) | | 3.25 | 3.20 |

* Both schemes converge at about order 3.2; FR–BR2 has about 0.58 of the SD–BR1 error.
* The rate is below 4 because `getrusanovflux` leaves `c_h` out of the dissipation
  (`eigv = 0.5*dabs(Vn_l + Vn_r)! + c_h`), which makes the GLM part a central flux. With `+ c_h` the FR
  errors on 4x6 / 6x9 become 1.81e-4 / 3.87e-5 (order 3.8). The flux was left as it is.
* Operator consistency (`SDSD_SELFTEST=1`): gradient error 1.58e-3, 5.60e-4, 2.53e-4, 7.88e-5 on
  4x6, 6x9, 8x12, 12x18 (order 2.9, expected `N-1 = 3`); spectral decay with `N` = 3...6.
* MPI: 1 and 2 ranks agree to 11 digits (residual norms, energies).
* Divergence cleaning (`SDSD_SELFTEST=3`, 2 % non-solenoidal perturbation, 4x6): RMS div(B)
  1.59e-8 -> 2.28e-9 (20 iterations) -> 1.46e-10 (80); base cells 3.1e-8 -> 2.2e-10, top cells
  3.0e-9 -> 7.6e-11.
* Implicit (`SDSD_SELFTEST=4`, solar flow, alpha = 0.01, 4x6, against RK4 with dt = 100-200 s):

  | scheme | dt [s] | error | GMRES its / stage |
  |---|---|---|---|
  | trapezoidal | 2400 -> 1200 | 1.88e-5 -> 4.40e-6 (order 2.1) | 4 |
  | trapezoidal | 21600 | 1.77e-5 | 6 (16 without preconditioner) |
  | ESDIRK2 | 86400 -> 43200 | 1.87e-4 -> 1.27e-5 | 8.8 -> 6.4 |

* Stiffness (`SDSD_SELFTEST=5`): with the paper's `alpha = 0.01 1/s` the spectral radius of the residual
  is `alpha` itself on every mesh tested, for both schemes, so the explicit step (480 s) is set by the
  psi damping term. Without it: SD 1.8e-4 1/s, FR–BR2 4.0e-4 1/s (`eta_f = 6`), 2.3e-4 1/s (`eta_f = 1`)
  on 6x9.

## 8. Not verified / limits

* Nothing was compiled with nvfortran or run on a GPU. The OpenACC directives follow the idioms of the
  existing code (no module arrays inside `routine seq` procedures), but they are untested.
* No production (15x30) run and no solar-cycle comparison was made.
* The preconditioner is built on the host; for large meshes consider `im_precond = 0` first
  (GMRES needed 16 instead of 6 iterations in the small test) or clustering / lower precision as in
  Modi et al.
* The self tests work on host arrays and are meant for CPU builds.

## 9. Things noticed in the existing code (not changed unless stated)

* `READ_ALL_DATA_BINARY_DIFF` used `Xs_r` without setting it; `init_setup` now fills it (changed).
* `BMR_init_rand` / `BMR_rand`: `minloc(pdelta(1:peak_ind), mask=(pdelta >= z(1)))` has a mask of a
  different shape than the array (caught by `-fcheck=bounds`).
* `Deri_transfinite` differentiates the mapping with a one-sided difference (`incre = 1d-7`), so the
  metrics carry a relative error of about 1e-7.
* `compute_global_integrals` uses `ceiling(N/2)` Gauss points, i.e. 2 for `N = 4`.
