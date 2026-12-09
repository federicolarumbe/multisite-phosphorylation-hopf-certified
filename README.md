# Certified Hopf results for the multisite phosphorylation cycle

Code, certificates and saved outputs for two exact, computer-checked results about the
sequential distributive phosphorylation cycle with mass-action kinetics (kinase E,
phosphatase F, reversible binding, irreversible catalysis):

| Result | Claim | Status |
| --- | --- | --- |
| **Theorem A** (n = 2 sites) | At a positive steady state of the 12-reaction, 9-species two-site cycle, the Jacobian never has a nonzero purely imaginary eigenvalue, for any rate constants and totals. So no Hopf bifurcation occurs. | Not new. This is Theorem 5.8 of N. Vassena, "Sequential and distributive dual futile cycle: Hopf bifurcation can occur under parameter-rich kinetics but cannot occur under mass action kinetics", [arXiv:2608.27081](https://arxiv.org/abs/2608.27081) (2026). What is here is an **independent verification in exact integer arithmetic**, by a different and somewhat lighter certificate. |
| **Theorem B** (n = 3 sites) | The 12-species, 18-reaction three-site cycle has a supercritical Hopf bifurcation at an explicit rational steady state, so small orbitally asymptotically stable periodic orbits exist (within the compatibility class). A second certified Hopf point is subcritical. | Exactly certified Hopf point; the sign of the first Lyapunov coefficient is from 50- and 100-digit evaluation, not interval arithmetic (see Caveats). This agrees with the claim for n >= 3 in [mmislan/palomar-p064-multisite-phosphorylation-oscillations](https://github.com/mmislan/palomar-p064-multisite-phosphorylation-oscillations), reached independently; we have not checked that repository's argument. |

**Provenance.** The proofs, code and certificates were produced by an AI agent (Claude, by
Anthropic) working for Federico Larumbe. Nothing here has been peer reviewed or formalized in a
proof assistant. The scripts are working research code, kept close to how they were run.

Acronyms: AM-GM = arithmetic mean-geometric mean inequality. FLINT = Fast Library for Number
Theory (used through python-flint). ODE = ordinary differential equation. l1 = first Lyapunov
coefficient. Delta_k = k-th Hurwitz determinant of the characteristic polynomial.

## Setup

```
python3 -m venv .venv && . .venv/bin/activate
pip install -r requirements.txt
./run_quick_checks.sh        # 6 checks, about 4 minutes on one core
```

`run_quick_checks.sh` re-runs each fast script and compares its output with the saved copy in
the repository. Tested on Linux with Python 3.13 and the versions in `requirements.txt`.

All scripts are run **from inside `code/`** (they import `multisite.py` and `charpoly_sym.py`
from the current directory and read and write files in `..`). Times are wall-clock on one core
of a 4-core, 16 GB cloud machine.

## Theorem A: no Hopf bifurcation with two sites

**Coordinates.** Every positive steady state of every choice of rate constants is described by
6 positive extreme-flux weights lam = (l1..l6) and 9 positive inverse concentrations
h = (h1..h9) = 1/x. The steady-state fluxes are v = R lam (R: extreme rays of ker N) and the
rate constants are k_j = v_j / x^{y_j}, so the Jacobian is J = N diag(R lam) Y^T diag(h) and the
steady-state constraints are built in. The characteristic polynomial is
L^3 (L^6 + c1 L^5 + ... + c6); each c_k is a polynomial with integer coefficients in (lam, h),
bihomogeneous of bidegree (k, k), so we dehomogenise by l6 = h9 = 1 without changing any
coefficient. Write c5 = P5 - N5 and c6 = P6 - N6 for the positive and negative coefficient parts.

| Step | Statement | Size | Command | Saved output | Time |
| --- | --- | --- | --- | --- | --- |
| 1 | Delta3 and Delta4 have only positive coefficients, so both are > 0 | 196,405 and 11,753,259 terms | `python3 n2_positivity.py` | `n2_positivity_output.txt` | 30 s |
| 2 | N6 P5 - N5 P6 has only positive coefficients | 32,130 terms | (same) | (same) | |
| 3a | T0 = P5 Delta4 - P6 B1, with B1 = c3 Delta3 - c1 c5 Delta2 + c1^3 c6, has exactly 726 negative coefficients | 320,030,570 terms | `python3 t0_slices.py l5 h4` (writes `../T0_negative_terms.json`) | `t0_slices.log`, `T0_negative_terms.json` | 15 min, fits in 16 GB |
| 3a' | Same count with a different slicing; identical set of 726 terms | | `python3 t0_slices_crosscheck.py h1 l1` | `t0_slices_crosscheck.log` | 15 min |
| 3b | Each of the 726 negative terms is dominated by AM-GM pairs of positive terms (each positive term's budget split equally among its users; square roots bounded below by exact rationals), so T0 >= 0. The 726 coefficients are first recomputed by direct convolution, independently of the slicing | | `python3 t0_amgm.py` (reads `../T0_negative_terms.json`) | `t0_amgm.log` | 9 min, about 12 GB |
| 4 | Identities: Delta5 = c5 Delta4 - c6 B1, hence P6 Delta5 = (N6 P5 - N5 P6) Delta4 + c6 T0 | | `python3 n2_checker.py` | `n2_checker_output.txt` | 2.5 min |
| 5 | If p(i w) = 0 then Delta2 Delta5 = w^2 Delta3 Delta4 - c6 Delta3^2 (Vassena's Lemma 5.7) | | (same) | (same) | |
| - | The ODE rebuilt from an explicit reaction list in SymPy gives the same c1..c6 as the FLINT expansion | | (same) | (same) | |

**Argument.** Suppose i w is an eigenvalue with w > 0. Then Delta5 = 0 (Orlando's formula).
Step 5 gives c6 = w^2 Delta4 / Delta3 > 0 by step 1. Then by steps 4, 2, 1 and 3,
P6 Delta5 = (N6 P5 - N5 P6) Delta4 + c6 T0 > 0, a contradiction.

**Relation to Vassena's proof.** Same Routh-Hurwitz strategy and the same final step (his
Lemma 5.7), with two differences in the certificate:

- Delta4 > 0 holds coefficientwise in these coordinates and needs no steady-state identity
  (his Proposition 5.6 uses one, and its expansion was checked in double precision).
- Our T0 equals his T plus N5 B2+, so the inequality T0 >= 0 we need is weaker than his
  Proposition 5.4.
- Every step here is exact integer or rational arithmetic; no floating point is used.

**Trusted base.** FLINT (through python-flint) for exact multivariate integer polynomial
arithmetic, and SymPy. The two T0 runs and `t0_amgm.py` share the FLINT expansion of c1..c6
(`charpoly_sym.py`), which `n2_checker.py` cross-checks against an independent SymPy derivation.

## Theorem B: a supercritical Hopf bifurcation with three sites

The certificate `hopf3_supercritical_certificate.json` lists the reactions, a rational steady
state x (for example S0 = 87/10, S3 = 15; totals S_tot = 17093/500, E_tot = 543/100,
F_tot = 5191/1000), and rate constants affine in one parameter t (the flux of the site-3 futile
cycle), with t in [19/25, 81/100].

| Check | Command | Saved output | Time |
| --- | --- | --- | --- |
| Exact (SymPy only, ODE rebuilt from the reaction list): x is an equilibrium for every t; stoichiometric rank 9; Delta8(t) has exactly one root t* in the interval, and it is simple; at t*, c9 > 0 and Delta1..Delta7 > 0 (Sturm counts on an isolating interval of width 1e-30). By Liu's criterion (W.-M. Liu, J. Math. Anal. Appl. 182 (1994) 250-256) a single pair of eigenvalues crosses the imaginary axis with nonzero speed and all others have negative real part. t* = 0.78360307924302415546... | `python3 hopf3_checker.py ../hopf3_supercritical_certificate.json` | `hopf3_supercritical_checker_output.txt` | 20 s |
| First Lyapunov coefficient (Kuznetsov's formula, reduced coordinates, mpmath): l1 = -0.22185383570067864682643 at 50 and at 100 digits, w = 0.52392646626906545704 | `python3 hopf3_lyapunov.py ../hopf3_supercritical_certificate.json 50` (and `100`) | `hopf3_supercritical_lyapunov_50.txt`, `_100.txt` | 17 s each |
| Simulation sanity check: oscillation amplitude in S0 is 0 at t = 0.77, 4.5% at 0.79, 7.1% at 0.80 (square-root growth) | `python3 simulate_cycle.py ../hopf3_supercritical_certificate.json 0.79 <T>` | `simulation_supercritical.txt` | minutes |
| Second Hopf point, subcritical: l1 = +0.01361532896071969560, w = 12.13 | `python3 hopf3_checker.py ../hopf3_certificate.json`, `python3 hopf3_lyapunov.py ../hopf3_certificate.json 50` | `hopf3_checker_output.txt`, `hopf3_lyapunov_50.txt`, `_100.txt` | 20 s, 7 s |

How the witnesses were found: `l1_float.py 3 <seed> <trials>` scans random unstable-focus points
for Hopf crossings and computes l1 in floating point, with the quadratic part checked against
finite differences of the vector field (`l1scan_seed1.txt`, `l1scan_seed2.txt`: 69 crossings,
23 supercritical). `hopf3_make_cert_general.py ../n3_supercritical_candidate.npy out.json`
rounds the best candidate to rationals and brackets the crossing; `hopf3_make_cert.py` built the
subcritical certificate. The checkers do not depend on these scripts.

## Caveats

- **Sign of l1.** The Hopf point itself is certified exactly, but the sign of l1 for Theorem B
  comes from multiprecision floating-point evaluation (identical to 25 digits at 50 and 100
  digits, |l1| = 0.22, far from zero), not from interval arithmetic or an exact formula.
- **AM-GM step.** `t0_amgm.py` is both the search and the check for step 3b; its full
  certificate (pairs, budgets and the coefficients used) is about 16 MB and is regenerated
  rather than shipped.
- **No formal proof.** Nothing is formalized in a proof assistant; the trusted base is FLINT,
  SymPy and the Python scripts here.

## Files not included

Large intermediate files are regenerated, not shipped (they are listed in `.gitignore`):

| File | Size | Regenerate with (from `code/`) |
| --- | --- | --- |
| `T0_amgm_certificate.pkl` | 16 MB | `python3 t0_amgm.py` |
| `Delta1_n2.pkl` ... `Delta3_n2.pkl` (not dehomogenised) | up to 26 MB | `python3 hurwitz_n2.py` (exploratory; its Delta5 expansion is very large) |
| `Delta4_n2_dehom.pkl`, `Delta5_n2_dehom.pkl` | large | `python3 hurwitz_fast.py 4 5` (exploratory) |

`t0_expand.py` (whole-polynomial expansion of T0) ran out of memory (`t0_expand.log`) and was
superseded by the sliced computation in `t0_slices.py`.

## Changes from the working copies

The scripts are as they were run, except:

- `t0_slices.py` and `t0_slices_crosscheck.py` write the negative terms of T0 as JSON
  (`T0_negative_terms.json`) instead of a Python pickle, and `t0_amgm.py` reads that JSON. The
  shipped JSON was converted from the original pickles, whose two runs gave identical sets.
- `t0_amgm.py` now recomputes all 726 negative coefficients by direct convolution; the original
  run checked the first 50.
- `n2_positivity.py` is new. It gathers steps 1 and 2 (Delta3, Delta4 and N6 P5 - N5 P6
  coefficient signs), which were previously run inside `hurwitz_fast.py`, `t0_expand.py` and an
  interactive session, and checks the explicit Delta1..Delta4 formulas against the Hurwitz
  determinants.
- The Lyapunov outputs `hopf3_*lyapunov_*.txt` were saved from fresh runs (the original runs
  printed to the console only).

## License

The code is released under the MIT License (see `LICENSE`). The certificates and data files are
released under the Creative Commons Attribution 4.0 International License (CC BY 4.0,
https://creativecommons.org/licenses/by/4.0/).

## How to cite

Please cite the repository, https://github.com/federicolarumbe/multisite-phosphorylation-hopf-certified,
and, for Theorem A, Vassena's original proof (arXiv:2608.27081).
