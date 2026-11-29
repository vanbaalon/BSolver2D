# BSolver2D — Arbitrary-Precision Baxter Equation Solver

A Mathematica + C++ package for solving the **Baxter *Q*-operator functional equation** arising in 2D integrable spin chains, the separation of variables (SoV) programme for planar $\mathcal{N}=4$ SYM, and related fishnet theories.

## The Baxter Equation

For a spin chain with $J$ sites, inhomogeneities $\theta_k$ and spin labels $s_k$:

$$P^+(u)\, q(u+i) \;-\; t(u)\, q(u) \;+\; P^-(u)\, q(u-i) \;=\; 0$$

where $P^\pm(u)=\prod_k(u-\theta_k\pm i s_k)$ and $t(u)=\sum_{n=0}^J a_n u^n$ is the transfer-matrix eigenvalue.

The package computes both linearly independent solutions $q_{1,2}$ to arbitrary precision, their $u$-derivatives $\partial_u q_{1,2}$, and the $i$-periodic connection matrix $\Omega(u)$ relating the up- and down-bases.

### Untwisted branch

The zero-twist problem is handled by a dedicated asymptotic recurrence, not by
substituting $\phi=0$ into the twisted basis.  With
$s_{\rm tot}=\sum_a s_a$ it uses

$$q_1(u)\sim u^{h-s_{\rm tot}},\qquad
  q_2(u)\sim u^{1-h-s_{\rm tot}}.$$

In addition to $a_J=2$ and $a_{J-1}=-2\sum_a\theta_a$, the coefficient
$a_{J-2}$ is fixed by the global Casimir,

$$a_{J-2}=-h(h-1)+\sum_a s_a(s_a-1)
 +2\sum_{a<b}\theta_a\theta_b.$$

Accordingly, at zero twist only `{a0,...,a_(J-3)}` are genuinely free.  The
object API accepts this shorter list and expands it to the historical stored
layout `{a0,...,a_(J-2)}`; if the longer layout is supplied, its last entry is
canonicalised to the Casimir value.  The on-shell solver varies only the
genuinely free entries.

**Exact $J=2$ reference (8 Sep 2026).**  For the homogeneous fishnet chain
($s_a=1/4$, $\theta_a=0$) at zero twist nothing is free: $a_0=-3/8+h-h^2$ and
the whole problem is solvable in closed form (arXiv:2512.22996 Sec. 4 and
App. "Analytic solution for $J=2$").  The package ships the closed forms as
oracles: `J2UntwistedQSeed[u,h]`
($q_{\rm seed}=i\,\Gamma(-iu+3/4)/\Gamma(-iu+1/4)\,{}_3F_2(iu+3/4,1-h,h;3/2,1;1)$,
continued to the lower half plane), `J2UntwistedQExact[u,h]`
($\{\{q_1^\downarrow,q_2^\downarrow\},\{q_1^\uparrow,q_2^\uparrow\}\}$ in the
normalisation of `sol["QDown"]`, `sol["QUp"]`), `J2UntwistedTowerExact[n,h]`
(the same four functions on the ordinary lower tower $x_n=-i/4-in$, where
$q_{\rm seed}$ vanishes and the values reduce to a terminating ${}_3F_2(-n,h,1-h;1/2,1;1)$),
`J2UntwistedOmegaExact[u,h]`, `J2UntwistedCExact[h,hDot]`
($c=2^{4-4h-4\dot h}\,\frac{\sin\pi h}{\sin\pi\dot h}\,\frac{\Gamma(h)\Gamma(\dot h)}{\Gamma(1-h)\Gamma(1-\dot h)}$)
and `J2UntwistedXi4Exact[h,hDot]` ($=-(h-1/2)^2$ at $S=0$).
The package reproduces them: $q^{\downarrow,\uparrow}$
at five points and $\Omega$ to $10^{-30}$, `SolveOnshell` returns the closed-form
$c$ with zero residual and zero iterations (also at $S=1$), $\xi^4$ and $U$ to
$10^{-22}$, tower values and collinearity to $10^{-30}$, and the one-site
zero-twist bracket over the ordinary tower (LerchPhi path, about 5 s).  One
convention note: `sol["QUp"]` equals $-i$ times the paper's displayed
$q_i^\uparrow$ (with its prefactor $p_i^\uparrow=e^{-i\pi(\hat M_i+1/2)}p_i^\downarrow$);
the package convention is the one consistent with the paper's own $\Omega$,
which `sol["Omega"]` reproduces to all digits.

Two limitations are documented by the same test file.  `bilinearProduct` has no
C++ path at zero twist (`Method -> "Cpp"` needs a non-zero real twist) and falls
back to the `LerchPhi` method with `HurwitzZeta` tails, which is fast enough
(5–10 s per $2\times2$ block) that no backend change was made.  Independently of
the twist, at **coincident** inhomogeneities $\theta_1=\theta_2$ the upper
solution has double poles on $3i/4+i\mathbb Z_{\ge0}$ (order $J$, as the paper
states), so every bracket that needs residues of $q^\uparrow$ (the positive
branch, the shadow tower, hence `"poles" -> "up"|"sum"`) returns
`Indeterminate`; the ordinary lower tower (`"poles" -> "down"`) is fine, and the
regulated chain $\theta=\{-\epsilon,\epsilon\}$ is finite at zero twist.

### Small real twist

The two twisted solutions are separated at the seed only by $e^{2\phi\,n_{\rm shift}}$,
so the accuracy of $\Omega$ is controlled by $\phi\,n_{\rm shift}$.  The constructor
option `"SmallTwist" -> Automatic` (default) applies, for $0<|\phi|<3/10$ and
real $\phi$, the recipe that continues on-shell branches down to $\phi=1/50$:
`nshift = Ceiling[21/|phi|]` and `maxN` capped at the optimal truncation order
`Max[12, Floor[2 |phi| nshift]]`.  `True` applies it at every non-zero real
twist, a positive number replaces the constant 21, `False` keeps the supplied
parameters; `sol["SmallTwist"]` reports what was applied and `sol["maxN"]`,
`sol["nshift"]` return the effective values.  Measured at $h=9/10$, $\phi=1/50$:
$\kappa=21$ and $42$ give $\Omega$ to $3\cdot10^{-14}$ relative, while the
unadjusted `{maxN 60, nshift 40}` object is off by $10^{15}$; the on-shell
branch $a_0(\phi)$ at $\phi=0.12,0.06,0.02$ is reproduced from the stored seeds
with residuals $10^{-16}$ in 1–3 s each.  Objects built
at $\phi<3/10$ before this date used the supplied parameters; pass
`"SmallTwist" -> False` to reproduce them bit for bit.

## Features

| Function | Purpose |
|---|---|
| `BaxterSetChain` | Register chain parameters ($J$, $\theta_k$, $s_k$) |
| `BaxterSolve` | Asymptotic expansion at large $\|u\|$ |
| `BaxterSolveDown` / `Up` | Downshift / upshift recursion to finite $u$ |
| `BaxterSolveDDown` / `DUp` | Simultaneous $q$ and $\partial_u q$ recursion |
| `BaxterSolveOmega` | Connection matrix $\Omega(u)$ via Wronskians |
| `MakeQLarge` / `MakeDQLarge` | Pure-Mathematica functions from stored coefficients |
| `MakeOmegaFunction` | Fourier-fitted symbolic $\Omega(u)$ |
| `BaxterAutoTune` | Find fastest `{maxN, nshift}` for a target precision |
| `BaxterGetCoeffs` | Retrieve stored asymptotic coefficients $c_n^{(1,2)}$ |
| `sol["Baxter"]` | First-class Baxter field: $P^\pm$, $t$, coefficients, symbolic action and grid-consistent residuals |
| `sol["QPlus"]` | Q-operator eigenvalue $\mathbb{Q}_+(u,\dot u)=\Gamma^{ij}q_i^\downarrow(u)\dot q_j^\uparrow(\dot u)$ |
| `sol["Xi"]` / `sol["Xi2J"]` | Coupling $\xi^2$ / $\xi^{2J}$ from $\mathbb{Q}_+$ |
| `sol["U"]` | Shift (translation) operator eigenvalue — the cyclicity check |
| `sol["Psi"]` | Normalized wavefunction $\Psi$ for $J=1,2,3$; central/diagonal by default, with the strict companion transform available at twisted $J=1,2,3$ |
| `sol["G"]` / `sol["WaveData"]` | Reduced coordinate wavefunction and its pairing/normalization data; at twisted $J=3$, $H(1,1)=1$ canonically and singular divisors use `"CoincidentLimit"` |
| `sol["PsiShadowJ2"]` | $J=2$ wavefunction of the sitewise shadow chain $s_a\mapsto1-s_a$, with canonical or matched shadow-transform normalisation |
| `sol["ShadowNormalizationJ2"]` | Coordinate-space normalisation relating the canonical shadow solution to $\mathbf S_{\boldsymbol s}\Psi$ for the physical $s_a=1/4$ chain |
| `sol["SelfOverlapJ2"]` | Physical equal-state norm in the ordered bracket $((\Psi\vert\Psi))$: returns the coefficient of $\log(R/\epsilon)$ after a two-real-dimensional shape integral |
| `sol["SelfOverlapJ3"]` | Untwisted homogeneous $J=3$ equal-state norm after analytic reduction to one complex integral (both brackets coincide at $J=3$) |
| `solA["PairOverlap"][solB]` | Ordered bracket $((A\vert B))$ of two $J=2$ states at **different** twists; the argument is the shadowed entry and needs $h_B<1/2$.  `"ReverseFirst"->False` gives the legacy $\langle\Psi^{\rm C}_A\vert\Psi^{\rm C}_B\rangle$ |
| `sol["Dxi"]` | Numerical on-shell spectral derivative $\mathcal D_\xi$ (magnon chains only, where $\xi$ exists) |
| `J2UntwistedQSeed`, `J2UntwistedQExact`, `J2UntwistedTowerExact`, `J2UntwistedOmegaExact`, `J2UntwistedCExact`, `J2UntwistedXi4Exact` | Closed-form untwisted $J=2$ fishnet solution (arXiv:2512.22996 Sec. 4) in the package normalisation: oracles for the zero-twist branch |
| `sol["SmallTwist"]` | What the `"SmallTwist"` constructor option did (`nshift = Ceiling[21/\|phi\|]`, `maxN` cap) at a small real twist |
| `sol["calN2"]` | Two-point normalisation $\mathcal N_2$ for **arbitrary** $\theta_a$: $\mathcal D_\xi$ is computed when it can be, and otherwise left as the inert symbol `Dxi` |
| `sol["MagnonChainQ"]` | Whether the chain sits on the magnon locus $\theta_a-is_a=-i/4$, i.e. whether $\xi$, `sol["U"]` and a numerical $\mathcal D_\xi$ are defined |
| `sol["QShadowDown"]`, `sol["QShadowUp"]` | Shadow-chain Baxter functions obtained by the exact $\mu_s^{\downarrow,\uparrow}$ map |
| `sol["ShadowBaxter"]` | Baxter field with shadow endpoint polynomials and the original transfer eigenvalue |
| `sol["QPartialShadowDown"][sites]`, `sol["QPartialShadowUp"][sites]` | Exact Gamma-map Baxter functions after shadowing only `sites` |
| `sol["PartialShadow"][sites]` | Genuine mixed-chain object with the same $h$ and transfer polynomial as `sol` |
| `sol["Reference"][phiRef]` | Canonical reference/tree object on the current chain, with $q_1=e^{-\phi_{\rm ref}u}$ and its transfer polynomial derived exactly |
| `J2WaveFunctionQuantize` | Quantise the $J=2$ coordinate-space constants $\mathbf c$ (and $\bar{\mathbf c}$ at nonzero spin) |
| `J2WaveFunctionData` | Frobenius connections of both local systems and single-valuedness residuals |
| `J2WaveFunctionBasis` | Evaluate both bases $f_{1,2}$, $\hat g_{1,2}$ and their first two derivatives |
| `J2WaveFunctionG` | Evaluate the reduced physical-slice wavefunction $G(w,\bar w)$ |

## Requirements

- **Mathematica** ≥ 13 (or Wolfram Engine)
- **C++17** compiler (`clang++` or `g++`)
- [GMP](https://gmplib.org/) + [MPFR](https://www.mpfr.org/) libraries
- [Boost.Multiprecision](https://www.boost.org/doc/libs/release/libs/multiprecision/)
  headers, either system-wide or placed locally under `cpp/third_party/`
  (untracked; see below)

On macOS with Homebrew:

```bash
brew install boost mpfr gmp
```

Alternatively, only `mpfr` and `gmp` are needed if the headers are fetched into
`cpp/third_party/multiprecision/include`, which the `Makefile` searches first.
Boost.Multiprecision then runs in standalone mode (`-DBOOST_MP_STANDALONE`), whose
one requirement is Boost.Config, so both header sets must be present:

```bash
mkdir -p cpp/third_party && cd cpp/third_party
git clone --depth 1 https://github.com/boostorg/multiprecision.git
git clone --depth 1 https://github.com/boostorg/config.git
cp -R config/include/boost/* multiprecision/include/boost/
```

## Quick Start

### 1. Build the C++ backend

```bash
cd cpp
make
```

This produces the `baxter_solver`, `wavefun_solver`, `wavefun_j3_solver`,
and `wavefun_j3twist_solver` executables. The include
path `cpp/third_party/multiprecision/include` is searched before the Homebrew
Boost location, so either source of the headers works; edit `Makefile` if your
MPFR/GMP paths differ from the Homebrew defaults.

### 2. Load the package in Mathematica

```mathematica
Get["BSolver2D.wl"];
BSolver2D`BaxterSolverPath = FileNameJoin[{NotebookDirectory[], "cpp", "baxter_solver"}];
```

### 3. Set up the spin chain and solve

```mathematica
(* J=2 chain with inhomogeneities and spins *)
BaxterSetChain[2, {2/5, -3/5}, {1, 1/2}];

(* Free transfer-matrix coefficient *)
phi = 7/10; h = 13/10;
aFree = {1/10};

(* Solve via downshift recursion: 40 asymptotic terms, 50 recursion steps, 30-digit precision *)
{q1grid, q2grid} = BaxterSolveDown[40, 50, 30, phi, h, aFree, 1/7 + 3 I];

(* Value at the base point *)
q1grid[[1]]
```

### 4. Derivatives

```mathematica
{q1g, q2g, dq1g, dq2g} = BaxterSolveDDown[40, 50, 30, phi, h, aFree, 1/7 + 3 I];
```

### 5. Connection matrix

```mathematica
omegaList = BaxterSolveOmega[40, 50, 30, phi, h, aCoeffs, {I/4, I/2, 3 I/4}];
```

### 6. Complex twist (`"ComplexTwist" -> True`)

For a genuinely complex twist $\lambda=e^{\varrho+i\phi_{\rm paper}}=e^{i\Phi}$,
$\Phi=\phi_{\rm paper}-i\varrho$ (the package's `phi` **is** $\Phi$, so
$\varrho=-\mathrm{Im}\,\phi$), the two vertical recursions are no longer on an
equal footing.  With $u=x+iy$ and $H_\lambda=\phi_{\rm paper}x+\varrho y$,

$$|q_1|\sim e^{-H_\lambda},\qquad |q_2|\sim e^{+H_\lambda},$$

so only

* $q_1^\downarrow$ — minimal at the upper seed, recursed **down**, and
* $q_2^\uparrow$ — minimal at the lower seed, recursed **up**

are well conditioned; $q_2^\downarrow$ and $q_1^\uparrow$ pick up a relative
error $\sim e^{2\varrho\,\texttt{nshift}}$.  The option

```mathematica
BaxterSolveOmega[maxN, nshift, Ndig, phi, h, aFree, uPts, "ComplexTwist" -> True]
```

(`False` by default; also accepted by `MakeOmegaFunction`,
`MakeOmegaInvFunction`, `BaxterSolveOnshell` and `BaxterSolution`) switches to
the construction of the notes' section *"Can the numerical solution be extended
beyond $\varrho=0$?"*:

1. the shifted Casoratian of the two down solutions is taken from its **closed
   form** instead of from the recursed $q_2^\downarrow$,

   $$\mathcal W_{12}^\downarrow(u)=(\lambda-\lambda^{-1})e^{-i\pi h_\Omega}
     \prod_{\alpha}\frac{\Gamma(1-s_\alpha-i(u-\theta_\alpha))}
                        {\Gamma(1+s_\alpha-i(u-\theta_\alpha))},
     \qquad h_\Omega=\sum_\alpha s_\alpha,$$

   so that $\Omega_{22}=\mathcal W[q_1^\downarrow,q_2^\uparrow]/\mathcal
   W_{12}^\downarrow$ uses stable data only and stays accurate at any
   $\varrho$;
2. the working precision is raised by $2\varrho\,\texttt{nshift}/\ln 10$ digits
   and `maxN` is capped at the **optimal truncation order**
   $\simeq 2|\Phi|(\texttt{nshift}+\min|u|)$ of the divergent asymptotic series
   (never raised above the caller's `maxN`).  With both in place the entries
   that unavoidably need $q_2^\downarrow$ / $q_1^\uparrow$ —
   $\Omega_{11},\Omega_{12},\Omega_{21}$ — converge like
   $e^{-2\,\texttt{nshift}\,(|\Phi|-\varrho)}$, and $|\Phi|>\varrho$ for any
   $\phi_{\rm paper}\neq0$;
3. inside `BaxterSolveOnshell` the dotted sector is built with
   $\dot\Phi=-\bar\Phi$ (not $-\Phi$); the two coincide for a real twist, so
   `"ComplexTwist" -> False` reproduces the old behaviour bit for bit.

`BaxterSolveOmegaCT` returns the same computation with all diagnostics:

```mathematica
d = BaxterSolveOmegaCT[120, 60, 40, 7/10 - 7 I/10, 3/5, {a0}, {1/5 + 37 I/100}];
d[[1]]["Omega"]                                     (* the 2x2 matrix *)
d[[1]]["W12DownExact"] / d[[1]]["W12DownNumeric"]   (* closed form vs recursion *)
d[[1]]["DetExact"]                                  (* = BaxterDetOmega[u] *)
d[[1]]["q1Down"], d[[1]]["q2Up"]                    (* the stable pair *)
d[[1]]["q2DownRec"], d[[1]]["q1UpRec"]              (* reconstructed through Omega *)
d[[1]]["maxN"], d[[1]]["Ndig"]                      (* effective values used *)
```

Two closed forms are exposed separately (no recursion):
`BaxterCasoratianDown[phi, uPts]` at nonzero twist, or
`BaxterCasoratianDown[0, h, uPts]` for the untwisted power-law basis, and

$$\det\Omega(u)=e^{2\pi i h_\Omega}\prod_\alpha
  \frac{\sin\pi(s_\alpha+i(u-\theta_\alpha))}
       {\sin\pi(-s_\alpha+i(u-\theta_\alpha))}
  \qquad\texttt{BaxterDetOmega[uPts]},$$

independent of $\phi$, $h$ and of the transfer coefficients.  Note that
$\det\Omega$ is **invariant** under the periodic shear
$q_2^\downarrow\mapsto q_2^\downarrow+p\,q_1^\downarrow$, so it validates the
pipeline but does **not** monitor the complex-twist error of
$\Omega_{11},\Omega_{12},\Omega_{21}$; estimate that by comparing two `nshift`
values.

Measured at $\phi=7/10-i\varrho$, $h=3/5$, $J=2$, $\theta=0$, $s=1/4$,
$u=1/5+37i/100$, against a `nshift = 90` reference (relative error of the worst
entry / of $\Omega_{22}$):

| $\varrho$ | settings | standard | `"ComplexTwist" -> True` |
|---|---|---|---|
| 0     | maxN 120, nshift 60 | 1e-31.5 / 1e-31.5 | 1e-34.6 / 1e-34.8 |
| 0.05  | maxN 120, nshift 60 | 1e-31.6 / 1e-31.6 | 1e-34.7 / 1e-34.8 |
| 0.3   | maxN 120, nshift 60 | 1e-20.6 / 1e-35.9 | 1e-25.3 / 1e-37.9 |
| 0.7   | maxN  70, nshift 50 | 1e-6.3  / 1e-37.6 | 1e-11.5 / 1e-39.3 |
| 0.7   | maxN 120, nshift 60 | 1e-0.2  / 1e-37.5 | 1e-16.0 / 1e-49.6 |

#### The coordinate side at $\varrho\neq0$

The coordinate-space solver (`wavefun_solver`) needs **no** option: its ODE
already carries complex $\cos\phi$, $\sin\phi$ (an earlier version stored
their real parts in two members that nothing ever read).  The conjugation
lemma is unchanged, and that is the point — keeping the Euclidean slice
$\dot w=\bar w$ forces the *dotted* twist to be $-\bar\phi$, whose conjugate
is $+\phi$ again, so both local systems are built with the same complex
$\phi$ and both see the same twist point $w_\phi=i\tan\phi$.  This is the
coordinate-space counterpart of $\dot\Phi=-\bar\Phi$ in the gluing.

```mathematica
w = J2WaveFunctionQuantize[{a0Seed, a0DotSeed}, 7/10 - I/10, 3/5,
      "MaxTerms" -> 400, "WorkingPrecision" -> 50, "TargetPrecision" -> 35];
```

The limit is geometric rather than numerical: $i\tan\phi\to\pm1$ as
$\varrho\to\pm\infty$, so the twist point collides with a particle point and
the Frobenius atlas degenerates at large $\varrho$.

#### $\psi$ single-valuedness against the QSC at $\varrho\neq0$

$J=2$ reference chain ($\theta=0$, $s_a=1/4$, $h=3/5$, $S=0$),
$\phi=7/10-i\varrho$, both quantisations continued in $\varrho$ from the real
twist.  $\psi$ side: `MaxTerms -> 400`, `WorkingPrecision -> 50`.  QSC side:
`"ComplexTwist" -> True`, `maxN = 80`, `nshift = 40`, `Ndig = 48`.

| $\varrho$ | $\|a_0(\psi)-a_0({\rm QSC})\|$ | QSC residual | $\psi$ residual | $\|w_\phi-1\|$ |
|---|---|---|---|---|
| 0    | 5e-24 | 1e-22 | 1e-48 | 1.307 |
| 0.02 | 1e-24 | 3e-23 | 0     | 1.281 |
| 0.1  | 2e-24 | 5e-23 | 2e-37 | 1.173 |
| 0.2  | 1e-21 | 8e-21 | 0     | 1.035 |
| 0.3  | 2e-19 | 2e-18 | 0     | 0.900 |
| 0.5  | 8e-16 | 1e-14 | 7e-39 | 0.655 |

The agreement tracks the QSC residual, i.e. at fixed `nshift` the QSC side is
the bottleneck ($e^{2\varrho\,\texttt{nshift}}$ amplification); raise `nshift`
(and let the option scale `Ndig`/`maxN`) to recover the digits.  On **both**
sides $\dot a_0=\overline{a_0}$ to all digits and the gluing constant $c$
stays real for every $\varrho$ tested — with no reality imposed anywhere: the
$\psi$ solve carries four free real unknowns and the LM solve six.  Sample
branch values: $a_0=-0.112760351246308572432421917-0.010199966966054903271827876\,i$,
$c=-0.005542028113833461$ at $\varrho=1/10$.

This is also what decides the dotted twist.  Repeating the gluing at
$\varrho=1/10$ with $\dot\Phi=-\Phi$ instead of $-\bar\Phi$ still converges
(residual 2e-23), but to a *different* $a_0$ with the reality structure
destroyed: $\dot a_0-\overline{a_0}=2\cdot10^{-2}$ and ${\rm Im}\,c/|c|=0.2$.
The residual alone does not discriminate between the two prescriptions; the
reality structure — and the agreement with the coordinate side — does.

## SLA Constraints

The leading coefficients of $t(u)$ are fixed by the subleading asymptotics:

$$a_J = 2\cos\phi, \qquad a_{J-1} = 2h\sin\phi - 2\cos\phi \sum_k \theta_k$$

The package validates these constraints automatically and issues a warning if they are violated.

## Baxter operator field

Every `BaxterSolution` exposes its Baxter equation as a callable field object:

```mathematica
baxter = sol["Baxter"];
baxter["Coefficients"]       (* {a0,...,aJ}, ascending *)
baxter["PPlus"][u]
baxter["PMinus"][u]
baxter["Transfer"][u]
baxter["Apply"][q][u]       (* P+ q[u+i] - t q[u] + P- q[u-i] *)
sol["Baxter"][q][u]         (* backward-compatible shorthand *)

baxter["QDownResidual"][u]  (* both Q components, one down grid *)
baxter["QUpResidual"][u]    (* both Q components, one up grid *)
```

Use the two residual fields to check the numerical Q-functions. Calling
`QDown` (or `QUp`) independently at `u-i`, `u`, and `u+i` seeds three
different recursion grids; their numerical normalisations need not agree,
so combining those separate calls can produce a spurious order-one residual.

## $\mathbb{Q}_+$, the coupling $\xi$, and the shift operator $U$

Once a solution is on shell, the Q-operator eigenvalue is the $\Gamma$-bilinear of the
undotted and dotted Baxter solutions (arXiv:2512.22996, eq. 29):

$$\mathbb{Q}_+(u,\dot u)\;\propto\;\Gamma^{ij}\,q_i^{\downarrow}(u)\,\dot q_j^{\uparrow}(\dot u),
\qquad \Gamma=\mathrm{diag}(1,c),$$

with $c$ the gluing constant of the quantisation conditions. From it the package builds
the coupling (eq. 30) and the shift operator that implements cyclicity (eqs. 31–32):

$$\xi^{2J}=\lim_{\epsilon\to0}\epsilon^{J}\,
\frac{\mathbb{Q}_+\!\left(\tfrac{3i}{4}-i\epsilon\right)}{\mathbb{Q}_+\!\left(\tfrac{i}{4}\right)},
\qquad
U=\frac{(-1)^J}{(4\xi^2)^M}\lim_{\epsilon\to0}\frac{1}{\epsilon^M}\,
\frac{\mathbb{Q}_+\!\left(-\tfrac{3i}{4}-i\epsilon\right)}{\mathbb{Q}_+\!\left(+\tfrac{3i}{4}-i\epsilon\right)}
\quad (M<J),$$

and for $M=J$ the variant $U=(-1)^J\lim \mathbb{Q}_+(-\tfrac{i}{4}-i\epsilon)/\mathbb{Q}_+(+\tfrac{3i}{4}-i\epsilon)$.
Physical (single-trace) states satisfy $U=1$ untwisted and $U=e^{-2i\phi S/J}$ with the
twist — available as `sol["UExpected"]`. This gives a cyclicity test that is completely
independent of the gluing conditions.

```mathematica
chain = BaxterChain[2, {0, 0}, {1/4, 1/4}];
sol   = BaxterSolution[chain, 7/10, {3/5, 3/5}, {-0.1120843141712538133`35}, 80, 40, 40];

(* attach the dotted coefficients and the gluing constant c *)
sol["SetOnshell"][ sol["SolveOnshell"][{-0.1120843141712538133`35}] ];

sol["QPlus"][3 I/10]   (* Q_+(u), or sol["QPlus"][u, udot] *)
sol["Xi"]              (* xi^2 ; sol["Xi2J"] is the raw limit xi^{2J} *)
sol["U"]               (* 1 for a cyclic state *)
sol["XiData"]          (* the regularised limits + an extrapolation error estimate *)
```

When there is nothing to solve — $J=1$ has no free transfer-matrix coefficient — call
`sol["SetOnshell"][{}]` instead: $c$ is then read off as $\dot\Omega_1{}^2/\Omega_2{}^1$
and the remaining gluing residuals are returned alongside it.

**Half-plane convention.** This is the easy thing to get wrong, so explicitly:
`sol["QDown"]` is the paper's $q^{\downarrow}$ and is **upper**-half-plane analytic
(seeded at $u+i\,\texttt{nshift}$, poles at $\theta_a+is_a-im$ below);
`sol["QUp"]` is $q^{\uparrow}$ and is **lower**-half-plane analytic
(seeded at $u-i\,\texttt{nshift}$, poles at $\theta_a+i(1-s_a)+im$ above). The arrow names
the direction of continuation, not the half-plane. $\mathbb{Q}_+$ pairs the UHP-analytic
undotted solution with the LHP-analytic dotted one, which is what makes it pole-free in a
strip.

**Admissible chains.** $\xi$ and $U$ only make sense for a magnon chain: every site must
have $\theta_a-is_a=-i/4$ with $\theta_a+is_a\in\{i/4,\,3i/4\}$, i.e. the Table-1
assignments $(s_a,\theta_a)=(1/4,0)$ for a vacuum site and $(1/2,+i/4)$ for a magnon site,
with $M$ the number of magnon sites. That uniform condition is exactly what makes the pole
of $\mathbb{Q}_+$ at $3i/4$ have order $J$. Anything else — including the anti-magnon rows
$(1/2,-i/4)$ and $(3/4,0)$ — is refused with `BaxterSolution::magnonchain` rather than
returning a meaningless number.

The $\epsilon\to0$ limits are taken by Neville extrapolation off the geometric grid
$\epsilon_0/2^k$; the defaults $\epsilon_0=1/4$ and 12 nodes deliver ~20 digits and can be
changed with `sol["SetParam"]["limitStart" -> ..]` and `["limitTerms" -> ..]`.

## Bilinear products

For two solutions on exactly the same chain, `bilinearProduct` evaluates a
zeta-regularised $2\times2$ matrix of Q-bilinears. Write its third argument
as `poleSite`: it selects the pole towers belonging to
$(\theta_{\tt poleSite},s_{\tt poleSite})$. It is not the insertion power.
Two seed measures are supported,

$$
\mu^\downarrow_{\rm seed}(u)=\prod_a
\frac{\Gamma[-i(u-\theta_a)+s_a]}{\Gamma[-i(u-\theta_a)+1-s_a]},\qquad
\mu^\uparrow_{\rm seed}(u)=\prod_a
\frac{\Gamma[i(u-\theta_a)+s_a]}{\Gamma[i(u-\theta_a)+1-s_a]}.
$$

### `"Method"`: C++ towers (default) or LerchPhi

Since Sep 3 2026 the default `"Method" -> "Cpp"` evaluates every tower sum of
a pair of solutions in one call of `baxter_solver` mode 9: the towers are
generated by the Baxter recursion to `"TowerLength" -> 8000` terms at fixed
precision, solutions continued against their seeding direction and the
residues at the Q poles are re-expressed through the natural solutions with
the constant (i-periodic) $\Omega$ matrices, and the tail is closed by a
`"FitOrder" -> 14` term $1/n$ fit followed by `"SBPDepth" -> 14` steps of
summation by parts (the Abel/zeta continuation) at non-zero effective phase,
or by the Euler--Maclaurin form of the Hurwitz zeta at zero phase; exactly
harmonic monomials keep the finite part $-\psi(N+1)$ and come back as the
same `FromHarmonicTail` markers as before. All 48 blocks of a J=2 pair (both
sites, both measures, both half planes, both orderings, insertions 0..2) take
about 75 s together and agree with the original implementation to
$10^{-27}$--$10^{-31}$ on interacting and free states; the entire-function
rows of a free state come out as exact zeros. `"Method" -> "LerchPhi"` selects
the original symbolic-tail implementation (one LerchPhi per monomial). The
C++ method needs a non-zero real twist for both states and `"shifts" -> {0,0}`;
otherwise `bilinearProduct` falls back to `"LerchPhi"` and says so once.

### `poleSite` versus `"measureAt"`

These two inputs have different jobs:

- `poleSite` is the third positional argument and selects one pole tower.
- `"measureAt"` selects the site factors included in the Gamma-function
  product defining the measure.

The pole site must be present in `"measureAt"`. For $J=2$:

```mathematica
bilinearProduct[solA, solB, 1, "measureAt" -> {1}]     (* valid *)
bilinearProduct[solA, solB, 1, "measureAt" -> {1, 2}]  (* valid *)
bilinearProduct[solA, solB, 1, "measureAt" -> {2}]     (* error *)

bilinearProduct[solA, solB, 2, "measureAt" -> {2}]     (* valid *)
bilinearProduct[solA, solB, 2, "measureAt" -> {1}]     (* error *)
```

Indices may not be repeated. Ordering has no effect:
`"measureAt" -> {1,2}` and `{2,1}` are identical.

### Two chains and value sums (HHL brackets)

For a three-point (HHL) bracket the two states share only the contracted
sites. Since Oct 14 2026 `bilinearProduct` accepts solutions on **different
chains**, provided every site in `"measureAt"` has the same $(\theta,s)$ in
both chains and B is not longer than A. Each state then has pole towers only on
the sites it owns:

- `"poleChain" -> "A"` (default) or `"B"` says whose site `poleSite` is;
- in the two-chain (or value-sum) mode `poleSite` may lie **outside**
  `"measureAt"`: a spectator tower, where only the q-poles contribute;
- `"poles" -> "valuesOrdinary"` / `"valuesShadow"` return plain **value sums**
  (no residue) of $\mu\,u^r q^A q^B$ over the lower ordinary lattice
  $\theta_k-is_k-in$ ($n\ge0$) or the lower shadow lattice $\theta_k+is_k-in$
  ($n\ge1$). These are the regular chirality of a tower whose pole sits in the
  other chirality.

```mathematica
(* A on (0,1/5), B on (0,-1/7): only site 1 is contracted *)
bilinearProduct[solA, solB, 2, "measureAt" -> {1}, "measure" -> "up",
  "qs" -> "downup", "poles" -> "down"]                      (* A's spectator tower *)
bilinearProduct[dotA, dotB, 2, "measureAt" -> {1}, "measure" -> "up",
  "qs" -> "updown", "poles" -> "down", "poleChain" -> "B"]  (* B's spectator tower *)
bilinearProduct[dotA, dotB, 1, "measureAt" -> {1}, "measure" -> "up",
  "qs" -> "updown", "poles" -> "valuesOrdinary"]            (* = k(s) x residues *)
```

The extension runs only on the C++ backend (mode 9 with an optional trailer
`1 JB thetaB spinB`; without it the input and output of mode 9 are unchanged).
Single-chain results are unchanged.

```mathematica
(* Backward-compatible default: mu^down qA^down qB^up, both half-planes *)
B = bilinearProduct[solA, solB, 1];

lower = bilinearProduct[solA, solB, 1,
  "measure" -> "up", "qs" -> "downup", "poles" -> "down"];
upper = bilinearProduct[solA, solB, 1,
  "measure" -> "up", "poles" -> "up"];
total = bilinearProduct[solA, solB, 1,
  "measure" -> "up", "poles" -> "sum"];
diff = bilinearProduct[solA, solB, 1,
  "measure" -> "up", "poles" -> "difference"];

(* Insert u^2 and retain only measure factors at sites 1 and 3. *)
withInsertion = bilinearProduct[solA, solB, 1,
  "insertion" -> 2, "measureAt" -> {1, 3},
  "paulNormalization" -> True];

(* Shift the Q arguments: qA(u+i kA) qB(u+i kB). *)
shifted = bilinearProduct[solA, solB, 1,
  "shifts" -> {-1, 0}, "ErrorEstimate" -> True];
```

`"measure"` accepts `"down"` and `"up"` and selects only the measure.
Independently, `"qs" -> "downup"` selects
$q_A^\downarrow q_B^\uparrow$, while `"qs" -> "updown"` selects
$q_A^\uparrow q_B^\downarrow$.  `"poles"` accepts `"down"`, `"up"`,
`"sum"`, and `"difference"`, with
`"sum" = upper + lower` and `"difference" = upper - lower`.  Defaults are
`"measure" -> "down"`, `"qs" -> "downup"`, and `"poles" -> "sum"`.  Add
`"ErrorEstimate" -> True` to receive the value, cutoff and cutoff-variation estimate.
`"insertion" -> r` multiplies the integrand by $u^r$, where
$0\leq r\leq J$.  `"measureAt" -> sites` restricts the Gamma-factor product
to those sites. Its default is all sites, and the pole-site argument `k`
must occur in `sites`. Each index may occur at most once; ordering is
irrelevant because the chain sites are scanned in canonical order.
`"paulNormalization" -> True` multiplies the restricted measure by the
inverse of its first ($n=0$) residue at the selected site. Consequently
that measure residue is one. Its default is `False`.

`"shifts" -> {kA,kB}` replaces the two factors by
$q_A(u+i k_A)q_B(u+i k_B)$.  Its default is `{0,0}` and the currently
supported shifts are `-1`, `0`, and `1`.  Pole membership in `"up"` and
`"down"` is defined in the reference geometry $s=1/4$ with real $\theta$ and
then analytically continued to the actual chain parameters.  A shift can add a
Q-pole at a new location or make it coincide with a measure pole.  Such terms
remain visible in the returned scalar matrix entries as
`FromShiftedPole[assoc]` or `FromDoublePole[assoc]`.  The association records
`"Location"`, `"Sources"`, `"Shifts"`, `"ReferenceHalfPlane"`,
`"QIndices"`, and the numerical `"Contribution"`.  To replace the markers by
their computed contributions, use

```mathematica
numeric = result /. {
  FromShiftedPole[data_] :> data["Contribution"],
  FromDoublePole[data_]  :> data["Contribution"],
  FromHarmonicTail[data_] :> data["Contribution"]
};
```

Equal external twists can make the effective exponential phase of an
asymptotic tail term vanish. BSolver then uses

$$
\sum_{n=m}^{\infty}n^\delta\ \widehat{=}\
\begin{cases}
\zeta(-\delta,m),&\delta\neq-1,\\
-\psi(m),&\delta=-1.
\end{cases}
$$

The second line is only a finite-part convention: the regularized harmonic
sum is ambiguous by an additive constant. Consequently, every nonzero
zero-phase $1/n$ contribution is returned as `FromHarmonicTail[assoc]` rather
than silently treated as a number. The association contains
`"LowerLimit"`, `"ReferenceHalfPlane"`, `"QIndices"`, the selected
`"Contribution" = -AnomalyCoefficient PolyGamma[0,m]`, and
`"AnomalyCoefficient"`. A general prescription is

```mathematica
harmonicValue[data_, C_] :=
  data["Contribution"] + C data["AnomalyCoefficient"];
```

The choice $C=0$ reproduces BSolver's finite-part convention and the
replacement rule above. Keeping the marker exposes whether the anomaly
cancels in a final determinant or scalar-product combination.

Residue matrices are formed entry by entry with `Outer[Times,...]`.  This is
important when one Q-residue is accurately close to zero: Mathematica's
`KroneckerProduct` can otherwise propagate that entry's low *relative*
precision to every unrelated matrix entry.  The analytic tail is evaluated
term by term with `LerchPhi`, where genuine cancellation may still consume
working digits.  When less than half of `Ndig` remains, `bilinearProduct` emits
`bilinearProduct::precisionloss` and suggests a safer `Ndig`.  Recreate both
`BaxterSolution` objects at that higher precision and confirm the result with
one further higher-precision run.  Increasing `$MaxExtraPrecision` or applying
`SetPrecision` to machine-precision accessory coefficients cannot recover
digits absent from the input.  `"ErrorEstimate" -> True` remains useful for
tail truncation.  If that comparison retains less than half of `Ndig` relative
to the matrix scale, `bilinearProduct::tailaccuracy` recommends increasing
`nshift` (normally doubling it) and repeating the check.  Do not automatically
raise `maxN` at fixed `nshift`: the large-$n$ expansion is asymptotic and extra
terms can make it worse.

The unnormalized bilinear is cached using the two solution parameter hashes
and all structural options. Therefore changing only
`"paulNormalization"` reuses the residue and large-$u$ computation and
performs only a scalar multiplication. Updating either solution clears or
invalidates the relevant cached value.

See [`bilinearProductDemo.wb`](bilinearProductDemo.wb) for an executable demonstration
of the measure, Q-orientation, and pole combinations.

## Documentation

See [`BSolver2D.wb`](BSolver2D.wb) (Wolfram notebook),
[`WaveFunctionDemo.wb`](WaveFunctionDemo.wb), [`J3WaveFunctionDemo.wb`](J3WaveFunctionDemo.wb),
[`bilinearProductDemo.wb`](bilinearProductDemo.wb), or [`BSolver2D.pdf`](BSolver2D.pdf)
for worked examples and verification tests.

Conventions are summarised in [`Docs/theory/conventions.pdf`](Docs/theory/conventions.pdf).

## Coordinate-space wavefunction solver (`cpp/wavefun_solver.cpp`)

Companion backend for the $J=2$ twisted fishnet coordinate-space
wavefunction, including nonzero conformal spin.
It uses the same numeric types and stdin/stdout protocol as `baxter_solver`;
header `Ndig J maxN nshift mode` followed by
`phi h theta_1..theta_J spin_1..spin_J spinS` (J=2 only; the theta and spin
slots are now genuinely used). `spinS` is the integer conformal spin,
`hDot = h + spinS`, the same convention as `BaxterSolveOnshell`. `maxN` is the
Frobenius truncation order (350 is a good default).

The separated ODE is built for arbitrary chain data: separation fixes the
prefactor exponent to `p = -h - s1 - s2`, the four singular points `0, +-1,
i tan(phi)` do not move, and the exponents become `{0, 1-sig -+ i tau}` at the
coincidence and twist points and `{0, -h +- del}` at the particle points, with
`sig = s1+s2`, `del = s1-s2`, `tau = th1-th2`. There is no restriction on
`theta1` and `theta2`: the hatted-system conjugation makes the diagonal sectors
single-valued for arbitrary complex inhomogeneities. A logarithmic (resonant)
Frobenius case is refused rather than silently mishandled, i.e. when an exponent
gap is a non-negative integer — already at `s1 = s2 = 1/2`.

At `spinS != 0` the holomorphic and antiholomorphic sectors are two different
local systems on the same punctured sphere, with independent transfer constants
`a0` and `a0Dot`, so **every mode takes the pair `a0 a0Dot`** and
`G = f1 conj(ghat1) + r f2 conj(ghat2)` is complex. At `spinS = 0` the pair
collapses on self-conjugate chains (`a0Dot = a0`), the second system is not
rebuilt, and the behaviour is
that of the earlier spin-0 version.

Modes: `0` connection data at given `(a0, a0Dot)` (connections at w_phi,
gamma/delta at w=&plusmn;1 for both systems, the pairing ratio r, and the six
single-valuedness residuals in absolute and relative form — 37 lines),
`1` quantise the constants by Gauss--Newton on the five residuals (the four
real components of `(a0, a0Dot)` are varied with no reality relation imposed),
`2` evaluate `G` on points via
a 10-chart Frobenius atlas per system, covering the whole plane plus infinity,
`3` evaluate both bases and their derivatives at complex points, 12 lines per
point (the first six are what the spin-0 version printed), and `4` evaluate the
physical equal-state norm, constructing the canonical shadow internally and
returning the coefficient of `Log[R/Epsilon]` together with an embedded-order
comparison.

The recommended interface is through `BSolver2D.wl`. The wavefunction is a
method of the same solution object that carries the Q-functions, so the chain is
defined once:

```mathematica
Get["BSolver2D.wl"];

chain = BaxterChain[2, {0, 0}, {1/4, 1/4}];

(* the primary weight API is {h, hDot}; hDot - h must be an integer *)
sol = BaxterSolution[chain, 7/10, {1/2, 3/2}, {-11/100}, 26, 60, 40];

sol["QuantizeWave"][{-11/100, -11/100}];
sol["Psi"][3/5 + 2 I/5, -1/4 + 3 I/4]   (* or sol["Psi"][{{z1,z2}, ...}] *)
```

alongside `sol["G"][w]`, `sol["WaveBasis"][w]` and `sol["WaveData"]`.

### Shadow-chain wavefunction at $J=2$

The sitewise shadow transform replaces $s_a$ by $1-s_a$ but preserves the
inhomogeneities, twist, global weights and every coefficient of the transfer
polynomial. The package therefore reuses the already quantised `a0` and
`a0Dot` and runs the same Frobenius reconstruction with the shadow spins:

```mathematica
psiShadow = sol["PsiShadowJ2"][z1, z2];
psiShadowCompanion = sol["PsiShadowJ2", "Frame" -> "Companion"][z1, z2];
psiTilde = sol["PsiShadowJ2", "Normalization" -> "ShadowTransform"][z1, z2];
gShadow = sol["GShadowJ2"][w];
shadowChecks = sol["WaveDataShadowJ2"];
shadowNormalization = sol["ShadowNormalizationJ2"];
shadowNormalizationData = sol["ShadowNormalizationDataJ2"];
```

The canonical reconstruction fixes the coefficient of the regular origin
Frobenius block to one. This does **not** imply that the complete reduced
function is finite at the origin: for $s_1=s_2=1/4$ and equal
inhomogeneities, $G_{\rm sh}^{\rm can}(w)\sim\widetilde r/|w|$.

For the physical $s_a=1/4$ chain the package fixes the remaining constant
without using SoV. It applies the coordinate shadow operator to the first
non-analytic coincidence term of the original wavefunction and matches the
resulting pole to the canonical shadow solution. With
$\mathcal N_{1/4}=(2\pi i)^2$,
$\widehat{\mathbf S_{1/4}f}(p)=|p|\widehat f(p)/(2\pi)$, and
$\theta_{12}=\theta_1-\theta_2$, this gives

$$
\mathbf S_{1/4}^{(1)}\mathbf S_{1/4}^{(2)}\Psi
=C_{\rm sh}\Psi_{\rm sh}^{\rm can},\qquad
C_{\rm sh}=-\frac{(1-2i\theta_{12})^2}{16\pi^2}
\frac{r}{\widetilde r}.
$$

Use `"Normalization" -> "ShadowTransform"` to include $C_{\rm sh}$; the
default remains the useful canonical Frobenius normalisation. The separated
Baxter data can be inspected without re-solving:

```mathematica
qTildeDown = sol["QShadowDown"][u];
qTildeUp = sol["QShadowUp"][u];
Max[Abs[sol["ShadowBaxter"]["QDownResidual"][u]]]
```

The implementation uses
$\widetilde q^{\downarrow}=e^{i\pi\kappa/2}\mu_s^\downarrow q^\downarrow$
and
$\widetilde q^{\uparrow}=e^{-i\pi\kappa/2}\mu_s^\uparrow q^\uparrow$,
with $\kappa=2\sum_a s_a-J$, so the shadow functions retain the same
unit-leading large-$u$ convention as the original ones.

For a subset of sites, the same exact map is available as
`sol["QPartialShadowDown"][sites][u]` and
`sol["QPartialShadowUp"][sites][u]`; `sol["PartialShadow"][sites]` returns
an ordinary `BaxterSolutionObj` on that mixed-spin chain, so it can be passed
directly to `bilinearProduct`.  If `sol` has attached on-shell data, the mixed
object carries the same dotted charges and gluing constant automatically;
the partial-shadow cache key includes that on-shell data, so attaching or
changing it cannot return a stale mixed object.

The exponential reference (or tree) state is a different operation. Build it
on whichever representation is needed:

```mathematica
mixed = sol["PartialShadow"][{1, 2}];
tree = mixed["Reference"][phiRef];
treeDot = mixed["Reference"][-phiRef];
```

Here `tree["h"] == Total[mixed["chain"]["spins"]]` and its transfer
polynomial is derived from
$t_{\Omega}=e^{-i\phi_{\rm ref}}P_++e^{i\phi_{\rm ref}}P_-$.
It is not the Gamma shadow transform of a tree built on another spin chain.

### Splitting states: $\ell$ legs at general length

For an on-shell solution the splitting-state overlap

$$
\frac{\Psi^{\rm C}(\underbrace{z,\dots,z}_{\ell},0,\dots,0)}
     {\Psi^{\rm C}(0,\dots,0)},
\qquad z=e^{i\phi_{\rm probe}},\qquad 0\le\ell\le J,
$$

is available from Baxter data alone, without constructing a coordinate
wavefunction:

```mathematica
data = sol["EllSplitterData"][phiProbe, ell];
data["Chambers"]          (* C(J,ell) records: Terminal, Shadowed, Matrix, KDown, Determinant *)
data["Amplitude"]         (* the plain sum of the chamber determinants *)
data["Normalisation"]     (* the ordinary chamber with only the vacuum level kept *)
data["NormalizedRatio"]   (* the quantity above *)
```

A *chamber* is labelled by the set $K$ of sites at which the $\ell$ open
coordinate lines terminate, $|K|=\ell$; the mixed chain shadows the symmetric
difference $S_K=\{1,\dots,\ell\}\,\triangle\,K$, and the chamber is the
$\ell\times\ell$ determinant of

$$
\mathcal M^K_{bc}=-\sum_{a\in K}k^\downarrow_a\sum_{i=1}^2\Gamma_{ii}\,
\langle\dot q^\uparrow_i,\dot u^{\,b}\bar z^{\,i\dot u}\rangle_a\,
\langle q^\downarrow_i,u^{c}z^{iu}\rangle_a ,
$$

with the brackets taken on `sol["PartialShadow"][S_K]` using
`"measureAt" -> K` and its independently rebuilt `Reference`.  **All chambers
enter with coefficient $+1$**: the alternating signs of the one-leg formula
are carried by $k^\downarrow$, whose one-site ordinary/shadow ratio is exactly
$-1$.  Nothing is fitted.

Special cases:

| $\ell$ | chambers | what it is |
|---|---|---|
| $0$ | 1 | the companion origin; the ratio is $1$ |
| $1$ | $J$ | the one-leg splitter; agrees with `SplitterRatio` exactly |
| $J$ | 1 | the state--reference overlap; the exponential reference is entire, so there is no shadow tower at all |

Verified against the companion wavefunction at $J=1$ ($10^{-21}$),
$J=2$ ($10^{-31}$ for $\ell=1,2$, two states and two probes) and $J=3$
($10^{-8}$ for $\ell=1,2$, limited by the coordinate coincident-divisor
extrapolation, and $10^{-29}$ for $\ell=3$, which needs none).  The chamber list at
$0<\ell<J$ is derived modulo one stated assumption (independence of the open
lines) and tested; the negative controls reject every neighbouring
shadow set and every alternative sign pattern by order-one factors.

The older one-leg entry points `SplitterData`, `SplitterBlocks`,
`SplitterAmplitude` and `SplitterRatio` remain, and `SplitterRatio` is exactly
the $\ell=1$ case of `EllSplitterRatio`.  Note their scope: they expose the
**bare** convention, in which the blocks omit their $k^\downarrow$ weight and
the coefficients are $\{1,-1,\dots,-1\}$.  That convention does not
generalise --- at $\ell\ge2$ the sites of one chamber carry different
$k^\downarrow$, so there is no bare block, and carrying the sign pattern over
naively is wrong by tens of percent.  Use `EllSplitterData` for any $\ell$.
All results are cached with the solution parameters, the attached on-shell
data, the probe angle and $\ell$.

### Physical $J=2$ self-overlap

**Which bracket (Sep 5 2026).** The physical norm is the *ordered* left--right
bracket

$$
((f\vert g))_{\boldsymbol\theta}
:=\bigl\langle \mathcal R f^{\rm R}_{\boldsymbol\theta^{\rm R}}
\big\vert g_{\boldsymbol\theta}\bigr\rangle_{\boldsymbol s},
$$

not the bare companion bracket $\langle f\vert g\rangle$: only in the ordered
one is the transfer matrix symmetric, $t^{\mathsf T}=\mathcal R\,t^{\rm R}\mathcal R$.
For $J=2$ the site reversal $\mathcal R$ is
$\boldsymbol\theta\to\mathrm{Reverse}[\boldsymbol\theta]$,
$\boldsymbol s\to\mathrm{Reverse}[\boldsymbol s]$ together with $w\to-w$; after
substituting $w\to-w$ in the shape integral it cancels the $w\to-w$ that radial
inversion had put on the shadow, so **both factors are evaluated at the same
$w$** and the two twist punctures merge at $w_\phi=i\tan\phi$. Because
$G(-w)\neq G(w)$ this is a genuine change of the number:

| $h$, $\phi$ | mesh | legacy $\langle\Psi\vert\Psi\rangle$ | ordered $((\Psi\vert\Psi))$ | change |
|---|---|---|---|---|
| $3/5$, $7/10$ | 3/5 | $-0.2975480$ | $-0.2926018$ | $1.66\%$ |
| $9/10$, $1/20$ | 3/5 | $-593.23403$ | $-592.36668$ | $0.146\%$ |

On the production $6/10$ mesh the ordered value at the reference state is
$-0.29256966$ (embedded relative change $1.7\cdot10^{-5}$).

The gap closes linearly in $\phi$, as it must: at $\phi=0$ the twist puncture
sits at the origin, the shape equation is even in $w$ and the two brackets
agree identically.

`"ReverseFirst" -> False` restores the legacy bracket (backend mode 4) and
reproduces every $J=2$ norm published before this date bit for bit; the
default `True` uses backend mode 7. At $J=3$ the two brackets **coincide
identically** (see below), so `SelfOverlapJ3` needs no second mode.

For a quantised physical state, the solution object evaluates the remaining
shape integral and constructs the canonical shadow internally:

```mathematica
result = sol["SelfOverlapJ2",
  "SingularOrder" -> 6,
  "BulkOrder" -> 10,
  "PatchFraction" -> 1/8];

result["LogCoefficient"]
```

This is a **two-real-dimensional** numerical integral over one complex shape
coordinate $w$, not a four-dimensional integral. The common complex scale has
already been integrated analytically. With

$$
I_A=\int_{\mathbb C}d^2w\,(1-w^2)^h(1-\bar w^2)^{\dot h}
G^{\rm R}_A(w,\bar w)\widetilde G_{A,{\rm can}}(w,\bar w),
$$

where $G^{\rm R}_A$ is the shape of the state on the reversed chain (equal to
$G_A$ whenever $\theta_1=\theta_2$ and $s_1=s_2$).  With
`"ReverseFirst" -> False` the integrand is the legacy
$G_A(w,\bar w)\widetilde G_{A,{\rm can}}(-w,-\bar w)$ instead.  The primary
result is defined by

$$
((\Psi_A|\Psi_A))
=C_{\log}\log(R/\epsilon)+O(1),\qquad
C_{\log}=8\pi C_{{\rm sh},A}I_A.
$$

Thus `result["LogCoefficient"]` already includes both the coordinate-shadow
factor $4C_{{\rm sh},A}$ and the angular scale volume $2\pi$. The association
also returns `"CanonicalShapeIntegralLow"`, `"CanonicalShapeIntegralHigh"`,
`"ShapeNormFactorLow"`, `"ShapeNormFactorHigh"`, `"ShadowNormalization"`, point counts, and
`"RelativeChange"`. The low/high pair uses orders $(n_{\rm sing},n_{\rm bulk})$
and $(n_{\rm sing}+2,n_{\rm bulk}+2)$ and is a convergence diagnostic.

The method reads the single $\phi$, $(h,\dot h)$, $(a_0,\dot a_0)$, and
arbitrary $(\theta_1,\theta_2)$ from `sol`; no second state is supplied. The
absolute normalization is currently derived only for
$s_1=s_2=1/4$. Nonzero conformal spin is allowed when
$\dot h-h\in\mathbb Z$. Singular patches use diagonal Frobenius sectors with
Duffy--Gauss--Jacobi quadrature; smooth panels use Gauss--Legendre rules and
infinity is compactified.

The two-point normalisation follows from

$$
[\log\epsilon_{\rm UV}]\langle\Psi|\Psi\rangle
=\frac{2}{J}\mathcal D_\xi\mathcal N_2,
\qquad \mathcal D_\xi=\xi^2\frac{\partial\Delta}{\partial\xi^2},
$$

with the derivative taken along the on-shell branch at fixed twist and other
quantum numbers. At fixed $S=\dot h-h$, $\Delta=2h+S$, so BSolver evaluates
the derivative without choosing a root of $\xi^{2J}$:

$$
\mathcal D_\xi
=\frac{2J\,\xi^{2J}}{\partial_h\xi^{2J}}.
$$

The current transfer data are continued to $h\pm\delta h$ and
$h\pm\delta h/2$ with the twist, chain and spin fixed. Two centred differences
are Richardson-combined. After attaching the on-shell data, the complete call is

```mathematica
sol["SetOnshell"][onshellResult];
DxiData = sol["DxiData"];
N2Data = sol["calN2Data"];

DxiData["Dxi"]
N2Data["N2"]
```

`sol["Dxi"]` and `sol["calN2"]` return just the primary numbers. The data
methods also expose the full-step and half-step values, relative change,
continued transfer constants, solver residuals and iterations. Defaults are
`"DerivativeStep"->1/1000`, `"EmbeddedDerivative"->True`, and capped working
settings `"DerivativeMaxN"->40`, `"DerivativeNshift"->30`,
`"DerivativeDigits"->30` (or the object's smaller value). All are overrideable.
Use `"NormData"->result` to reuse an already evaluated shape integral.

#### Arbitrary inhomogeneities: $\mathcal D_\xi$ stays symbolic

The two factors of $\mathcal N_2$ have **different domains of validity**. The
norm is fully general in $\theta_a$ — `SelfOverlapJ2` reads $\theta_1,\theta_2$
straight off the chain and they enter both wavefunctions and $C_{\rm sh}$. The
spectral factor is not: $\xi$ is defined by eq. (30) of arXiv:2512.22996 only on
a **magnon chain**, every site with $\theta_a-is_a=-i/4$, which at $s_a=1/4$
means $\theta_a=0$. Off that locus the points $\pm 3i/4$, $\pm i/4$ are not the
poles of $\mathbb Q_+$ and there is no $\xi$ to differentiate.

`calN2` therefore does not refuse an inhomogeneous chain. The `"Dxi"` option
chooses what to divide by:

| `"Dxi"` | behaviour |
| --- | --- |
| `Automatic` (default) | numerical continuation on a magnon chain, otherwise the inert symbol `Dxi` |
| `"Symbolic"` | always the inert symbol `Dxi` |
| any expression | inserted as given, numeric or symbolic |

```mathematica
thSol = BaxterSolution[BaxterChain[2, {I/10, -I/10}, {1/4, 1/4}],
  7/10, {3/5, 3/5}, {a0}, 80, 40, 40];

thSol["MagnonChainQ"]        (* False *)
thSol["calN2"]               (* ordered bracket: 0.3275076.../Dxi *)
thSol["calN2", "ReverseFirst" -> False]   (* legacy: 0.274021543209247.../Dxi *)
thSol["calN2"] /. Dxi -> dxiFromElsewhere
thSol["calN2", dxiFromElsewhere]        (* the same, inserted directly *)
```

`Dxi` is an exported inert symbol with no value; `sol["calN2Data"]` records
`"DxiStatus"` (`"Numeric"`, `"Symbolic"` or `"Supplied"`), `"MagnonChain"`,
`"Thetas"`, and the $\theta$-general `"N2Numerator"` $=\mathcal N_2\mathcal D_\xi
=(J/2)\,A_{\rm UV}$, which never carries the ambiguity. `sol["Dxi"]` and
`sol["DxiData"]` continue to require a magnon chain and return `$Failed`
with `BaxterSolutionObj::dxinoxi` elsewhere.

`calN2` changes the sign automatically for a `SelfOverlapJ2` or
`SelfOverlapJ3` association and reads its `"J"` key to include the required
factor `J/2`:
`result["LogCoefficient"]` multiplies $\log(R/\epsilon)$, whereas the equation
uses the literal coefficient of $\log\epsilon_{\rm UV}$. For independently
computed scalar data, `calN2[Auv,Dxi]` retains the historical $J=2$
convention.  For general $J$, use
`calN2[<|"J"->J,"LogCoefficient"->-Auv|>,Dxi]` or multiply the scalar form
by $J/2$.  In both cases `Auv` is the literal UV coefficient;
`calN2[Auv,xi2,dDeltaDXi2]` is an equivalent convenience form, and
`sol["calN2",value]` and `sol["calN2Data",value]` remain available as
explicit positional overrides. Only the automatic *derivative* requires the
magnon-chain conditions of `sol["Xi"]`; `calN2` itself does not.

The old `sol["spin"]`, `sol["SetParam"]["spin" -> S]`, and explicit
`"Spin" -> S` solver options are deprecated compatibility features. New code
should always supply `{h,hDot}` to `BaxterSolution` and read or update
`sol["hDot"]` directly.

### Twist frames

The twist has two standard frames: the **central** (diagonal) one,
$\Lambda_D=\mathrm{diag}(\lambda,\lambda^{-1})$ with fixed points $0,\infty$, and the
**companion** one, $\Lambda_C=\left(\begin{smallmatrix}\lambda+\lambda^{-1}&-1\\1&0\end{smallmatrix}\right)$,
whose fixed points are the twist eigenvalues $\lambda^{\pm1}$, $\lambda=e^{i\phi}$. They
are related by

$$w=m(z)=\frac{1-\lambda z}{z-\lambda},\qquad
\Psi_{\rm companion}(z_1,\dots,z_J)=
|\lambda^2-1|^{2\sum_as_a}\prod_a|z_a-\lambda|^{-4s_a}\,
\Psi_{\rm central}(m(z_1),\dots,m(z_J)).$$

This is the strict primary Jacobian, including its coordinate-independent
numerator. The central/diagonal wavefunction fixes the coordinate normalization;
the companion wavefunction is its strict transform. `sol["Psi"]` is central, and

```mathematica
sol["Psi", "Frame" -> "Companion"][z1, z2]   (* or [{{z1,z2}, ...}] *)
```

is the other; both frames agree by construction, and any other frame string is refused.

### $J=1$

At $J=1$ the transfer eigenvalue $t(u)=2\cos\phi\,u+2h\sin\phi$ has `aFree` of length
$J-1=0$: there is no accessory parameter, nothing to quantise, and no backend call.
`sol["Psi"]` works straight away and is evaluated in closed form,

$$\Psi_{\rm companion}(z)=\frac{[\lambda^2-1]^s}{[1-z\lambda]^{s+h}[z-\lambda]^{s-h}},
\qquad \Psi_{\rm central}(w)=[w]^{-\{h,\bar h\}-s},$$

the central form coming out with coefficient exactly 1 — the twisted CFT wave function of
the reference paper — at arbitrary integer spin. `sol["CouplingSquared"]` gives the
matching $\xi^2$ and `sol["WeightFromCoupling"][xi2, hSeed]` inverts it; on the Baxter side
`sol["Xi"]` reconstructs the same number from $\mathbb{Q}_+$, agreeing to $\sim10^{-23}$.

```mathematica
sol1 = BaxterSolution[BaxterChain[1, {0}, {1/4}], 7/10, {1/10, 11/10}, {}, 40, 20, 30];
sol1["Psi"][3/5 + 2 I/5]                        (* central; a list of points also works *)
sol1["Psi", "Frame" -> "Companion"][3/5 + 2 I/5]
```

### Lower-level functions (compatibility API)

The five underlying functions are also available directly. Their `"Spin"`
option is deprecated because these functions predate the explicit `{h,hDot}`
object API; it is retained only for old notebooks and backend-level tests.

```mathematica

root = J2WaveFunctionQuantize[-1/10, 7/10, 3/5,
  "MaxTerms" -> 350, "WorkingPrecision" -> 60,
  "TargetPrecision" -> 50];

data = J2WaveFunctionData[Re[root["c"]], 7/10, 3/5];
values = J2WaveFunctionG[{1/5 + I/7, -2/5 + I/3},
  Re[root["c"]], 7/10, 3/5];

norm = J2SelfOverlap[{root["a"], root["aDot"]}, 7/10, {3/5, 3/5},
  "Thetas" -> {0, 0}, "Spins" -> {1/4, 1/4}];

(* general chain data *)
rootC = J2WaveFunctionQuantize[-1/10, 7/10, 3/5,
  "Spins" -> {3/10, 1/5}, "Thetas" -> {0, 0}];
```

See [`WaveFunctionDemo.wb`](WaveFunctionDemo.wb) for a fresh-kernel,
executable demonstration of quantisation, connection data, basis functions,
ODE residuals, wavefunction evaluation, and a numerical surface plot.

For low-level testing, the equivalent raw protocol example is:

```
# spin 0: header, phi, h, thetas, spins, spinS, c, cbar, maxIter tolExp fdExp
printf '60 2 350 0 1\n0.7 0\n0.6 0\n0 0\n0 0\n0.25 0\n0.25 0\n0\n-0.1 0\n-0.1 0\n30 50 30\n' | cpp/wavefun_solver

# spin 1: same, with spinS = 1 and an independent cbar seed
printf '50 2 350 0 1\n0.7 0\n0.6 0\n0 0\n0 0\n0.25 0\n0.25 0\n1\n-0.11 0\n0.015 0\n25 40 25\n' | cpp/wavefun_solver
```

The backend uses the same Boost.Multiprecision, MPFR, and GMP dependencies as
`baxter_solver` (`make wavefun_solver`).

## Untwisted $J=3$ wavefunction solver (`cpp/wavefun_j3_solver.cpp`)

This standalone backend solves the third-order cross-ratio equation for the
zero-twist three-site chain with arbitrary `theta1,theta2,theta3` and common
site spin `s1=s2=s3=s`.  It uses three-element Frobenius bases at `x=0` and
`x=1`, Taylor-chart continuation, and the hatted antiholomorphic system.  In
the origin basis the channel remainder is

```
H(x,Conjugate[x]) = Sum[C[[i]] f[[i]](x) Conjugate[fHat[[i]](x)], {i,3}].
```

Mode `2` multiplies this by the explicit channel-to-symmetric prefactors and
returns the symmetric remainder `G` used in the main-text ansatz.

The stdin header is identical to that of `wavefun_solver`; `J` must be `3`,
`phi` must be zero, and the three spin entries must agree.  Modes `0`--`3`
respectively return connection/pairing data, quantise `(a0,a0Dot)`, evaluate
`G`, and evaluate both three-function bases through their second derivatives.
Mode `4` evaluates the analytically reduced equal-state norm described below.
The quantisation mode presently imposes local single-valuedness; at equal
inhomogeneities the `U=1` cyclicity condition remains a separate spectral
selector.  Logarithmic Frobenius cases are diagnosed explicitly.

A raw evaluation at two cross-ratio points is:

```
printf '50 3 120 0 2\n0 0\n0.6 0\n0 0\n0 0\n0 0\n0.25 0\n0.25 0\n0.25 0\n0\n0.1 0\n0.1 0\n2\n0.3 0.2\n1.3 0.2\n' | cpp/wavefun_j3_solver
```

Build it separately with `make -C cpp wavefun_j3_solver` or as part of
`make -C cpp all`.

The preferred interface is the same solution-object API as for $J=2$:

```mathematica
chain3 = BaxterChain[3, {0, 0, 0}, {1/4, 1/4, 1/4}];

(* aFree = {a0,a1}; at zero twist a1 is fixed by h and the chain data *)
sol3 = BaxterSolution[chain3, 0, {3/5, 3/5},
  {1/10, -129/400}, 80, 30, 40];

sol3["WaveData"]
sol3["G"][3/10 + I/5]
sol3["WaveBasis"][3/10 + I/5]
sol3["Psi"][1 + I/5, 2 - I/4, 3 + I/3]
```

For the physical homogeneous scalar quarter-spin chain, the remaining norm
integral is exposed by the same object:

```mathematica
solNorm3 = BaxterSolution[chain3, 0, {11/10, 11/10}, {0}, 40, 15, 40];
norm3 = solNorm3["SelfOverlapJ3",
  "SingularOrder" -> 6, "BulkOrder" -> 10,
  "PatchFraction" -> 1/8, "MaxTerms" -> 120,
  "WorkingPrecision" -> 40];

norm3["CanonicalReducedIntegralHigh"]
norm3["CombinedShadowNormalization"]
norm3["LogCoefficient"]
norm3["RelativeChange"]
```

The backend constructs the canonical ordinary solution at `h` and the
canonical global-shadow solution at `1-h`, both with the same cubic charges.
It evaluates

```text
Ired = Integral[d^2x [x(1-x)]^(-2/3) G_h(x) G_(1-h),can(x)].
```

The finite punctures use all `3 x 3` products of diagonal Frobenius sectors
with Duffy--Gauss--Jacobi rules.  The infinite tail is not sampled at large
`x`: for a physical `U=1` state, `y=1/x` and cyclicity turn it into another
finite `x=1-y` Frobenius patch, while leaving the reduced measure invariant.
Smooth panels use cached Taylor charts and are evaluated in parallel with a
deterministic final reduction.  The returned low/high values raise both
quadrature orders by two.  For the example above,

```text
CanonicalReducedIntegralHigh = 272.397301520930559969597404885688...
CombinedShadowNormalization  = -0.003222141244604326392166530507425...
LogCoefficient               = -5.514767955669021929330917882902...
RelativeChange               = 2.03 10^-8
```

**Which bracket at $J=3$.** The ordered bracket $((\Psi|\Psi))$ and the bare
companion bracket $\langle\Psi|\Psi\rangle$ **coincide identically** on the
chain this method supports, so `SelfOverlapJ3` needs no second backend mode
and its number is the physical one either way. Site reversal for $J=3$ is
$z_1\leftrightarrow z_3$; on the cross ratio $x=z_{12}z_3/(z_{13}z_2)$ it acts
as $x\to1-x$, and the reversed chain carries the reversed *odd* cubic charge,
$(a_0,\dot a_0)\to(-a_0,-\dot a_0)$ — the same sign already recorded in
$\hat a_0=-\overline{\dot a_0}$. The two cancel:

$$
\mathcal G_{(a_0,\dot a_0)}(x,\bar x)
=\mathcal G_{(-a_0,-\dot a_0)}(1-x,\overline{1-x}),
$$

so $\mathcal R\Psi^{\rm R}$ is the original wave function again. (The
prefactor picks up $z_{12}z_{23}z_{31}\to-z_{12}z_{23}z_{31}$, a modulus for a
scalar state and therefore invariant.) Verified against `wavefun_j3_solver`
mode 2 to $\sim30$ digits at the non-parity on-shell point $h=\dot h=17/10$,
$a_0=-A$, $\dot a_0=A$, $A=0.19445673130043618\ldots$, where $a_0\neq0$ makes
the odd sign visible; the parity-even benchmark $a_0=0$ cannot detect it.
`"ReverseFirst"` is accepted for API uniformity and recorded in the result,
but cannot change the number.

`LogCoefficient` multiplies `Log[R/Epsilon]` and includes the analytic
product $C_{\rm sh}^{(3)}C_{\rm red}$, the angular factor $2\pi$, and the
stored `waveNormalization` squared.  The current absolute normalization is
deliberately restricted to `phi=0`, `theta1=theta2=theta3=0`,
`s1=s2=s3=1/4`, `hDot=h`, real `h`, and the physical cyclic `U=1` branch.
The direct integral additionally requires `Re[h] < 5/4`.  Its most singular
origin sector has two-dimensional power `1/2-2 h`; states such as the
non-parity continuation at `h=17/10` therefore require analytic continuation
by local subtraction, which is not yet implemented.  The API diagnoses this
before starting the quadrature.

On the parity-even vacuum branch, `a0=a0Dot=0`, the exactly free endpoint is
`h=3/4`, where the canonical remainder is `Gfree=1`.  Writing
`epsilon=h-3/4`, the analytic weak-coupling targets are

```text
Dxi / epsilon            ->  6
LogCoefficient / epsilon -> -2
calN2                     ->  1/2
```

Evaluated checks at `h=31/40` and `h=61/80`
linearly extrapolate to these values within about `0.5%`.  At the endpoint
itself the global shadow is a contact term, so the check must be made as an
interacting limit rather than by calling the ordinary Frobenius integral at
exactly `h=3/4`.

The overall scale is explicit and shared by every J=3 coordinate method:

```mathematica
sol3["SetParam"]["waveNormalization" -> 1];  (* canonical default *)
sol3["WaveNormalization"]                    (* 1 *)
```

Writing the channel remainder as
`H = Sum[C[[i]] f[[i]] Conjugate[fHat[[i]]], {i,3}]`, the convention is

```text
H(0,0) = C[[1]] = waveNormalization.
```

Thus the default is a unit coefficient of the regular `z1=z2` Frobenius
block.  Changing `waveNormalization` multiplies `G`, `Psi`, the `WaveData`
pairing matrix, and both generic and exact-coincidence evaluations by the
same scalar; it does not change the Baxter charges or the single-valuedness
conditions.  `WaveData` records both `"Normalization"` and
`"NormalizationConvention"`.

`sol3["QuantizeWave"][{a0Seed,a0DotSeed}]` updates only `aFree[[1]]` and
preserves the conformally fixed `aFree[[2]]`. A nonzero stored twist is routed
to the two-variable rank-6 backend described below.

At a coincidence endpoint `z1=z2=z`, `z3=w`, `Psi` avoids the
ill-conditioned product of a singular symmetric remainder and a vanishing
prefactor.  It evaluates the channel limit directly.  In bracket notation,
with `N=sol3["WaveNormalization"]`, the exact formula is

```text
Psi(z,z,w) = N [z]^(-h-s,-hDot-s) [w]^(-h+s,-hDot+s)
               [z-w]^(h-3s,hDot-3s).
```

For `s=1/4`, `h=hDot=11/10`, and the canonical `N=1`, this becomes

```mathematica
sol311 = BaxterSolution[chain3, 0, {11/10, 11/10},
  {0, -269/400}, 80, 30, 50];
sol311["Psi"][z, z, w] ==
  Abs[z]^(-27/10) Abs[w]^(-17/10) Abs[z - w]^(7/10)
```

For `z=2/5+3 I/10` and `w=6/5-I/7`, the generic path
`z1,2=z+-delta/2` approaches this exact branch with relative error
`0.882784... delta + O(delta^2)`.  The regression checks
`delta={10^-4,10^-7,10^-10}` and also verifies that changing `N` scales the
generic and exact paths identically.  For the older `w=1` benchmark the
corresponding slope is `0.99574061...`.

## Twisted $J=3$ wavefunction solver (`cpp/wavefun_j3twist_solver.cpp`)

At **nonzero twist the three-site problem is no longer an ODE.** The twist
$g=\mathrm{diag}(\lambda,\lambda^{-1})$ commutes only with the Cartan, so of
the two Ward identities that reduce the untwisted chain to one cross-ratio
only the dilatation survives. Writing

$$X(z_1,z_2,z_3)=z_3^{\,d}\,F(y_1,y_2),\qquad y_a=z_a/z_3,\qquad
  d=-h-\textstyle\sum_a s_a,$$

the eigenvalue equation $T(u)X=t(u)X$ with
$t(u)=2\cos\phi\,u^3+a_2u^2+a_1u+a_0$ leaves **two** free charges: the $u^2$
coefficient $a_2=2h\sin\phi-2\cos\phi\sum_a\theta_a$ is the Ward identity,
while the $u^1$ and $u^0$ coefficients give two commuting PDE operators in
$(y_1,y_2)$ of orders 2 and 3. Their common solution space is **holonomic of
rank 6** (verified independently by Taylor counting at a generic point).

The singular divisor has nine components, all fixed by $\lambda$ alone:

$$z_a=0,\qquad z_a=z_b,\qquad z_a=\lambda^2z_b\quad(a<b).$$

The three **cyclically adjacent** coincidences $z_1=z_2$, $z_2=z_3$ and
$z_1=\lambda^2z_3$ (the last adjacent *through* the twisted trace) each carry
three half-integer exponents — the $J=2$ pattern at $w=0$ and $w=w_\phi$ —
while the three non-adjacent ones are unipotent, and $z_a=0$ gives
$\{d,d+\tfrac12\}\bmod 1$.

### Single-valuedness

Write the physical wavefunction as

$$\Psi=z_3^{\,d}\,\overline{z_3^{\,\dot d}}\sum_{ij}C_{ij}\,f_i(y)\,
        \overline{\hat g_j(y)} ,$$

with $f$ a basis of the rank-6 system and $\hat g$ a basis of the **hatted**
system — the coefficient-conjugate of the dotted one. The conjugation
identities (proved symbolically)

$$\overline{\mathrm{Op}_{u^1}}(\theta)=\mathrm{Op}_{u^1}(-\theta),\qquad
  \overline{\mathrm{Op}_{u^0}}(\theta)=-\mathrm{Op}_{u^0}(-\theta)$$

put the hatted system in the *same* operator family at
$\hat\lambda=\overline{\dot\lambda}$, $\hat h=\overline{\dot h}$,
$\hat\theta_a=-\overline{\dot\theta_a}$, $\hat a_1=\overline{\dot a_1}$ and
$\hat a_0=-\overline{\dot a_0}$ — the extra minus being the odd parity of the
cubic charge, exactly as in `wavefun_j3_solver`. Under a loop $\gamma$ the two
bases go to $M^T f$ and $\hat M^T\hat g$, so single-valuedness reads

$$M_\gamma\,C\,\hat M_\gamma^{\dagger}=C\qquad\text{for every }\gamma .$$

By the **Zariski–Lefschetz theorem** $\pi_1$ of the complement of the divisor
is generated by lassos in a generic line $y_2=\alpha y_1+\beta$, so the whole
test collapses to a rank-6 linear ODE in one variable with eight punctures.
The backend transports the Pfaffian form of the system by Taylor charts with
step control from the series radius, builds the eight lasso monodromies in
each sector, and solves the resulting homogeneous $288\times36$ linear system
for $C$ in least squares. The residual collapses by roughly **fourteen orders
of magnitude** at an on-shell point.

Single-valuedness determines $C$ only projectively. The backend now removes
that final freedom by transporting the resulting bilinear to the regular
triple-coincidence point and imposing

$$H(1,1)=1.$$

This is the twisted analogue of the unit regular-channel coefficient used by
the untwisted $J=3$ solver; it replaces the old numerical convention “largest
entry of $C$ equals one.” `J3TwistWaveFunctionData` reports the discarded raw
projective value as `"RawProjectiveNormalization"` and a leave-one-out
extrapolation estimate as `"NormalizationError"`. Consequently its returned
`"C"`, `J3TwistWaveFunctionG`, and the solution-object methods all have one
common absolute normalization. `sol["SetParam"]["waveNormalization"->N]`
multiplies this canonical wavefunction by $N$.

`C` comes out **Hermitian with a real diagonal**, which is never imposed — it
is an output of single-valuedness alone. On a chain where the hatted data
coincide with the holomorphic ones this forces the reduced bilinear $H$ to be
real, and it is, to 30 digits at generic complex points.

### Interface

```mathematica
a = {a0, a1, a0Dot, a1Dot};
J3TwistWaveFunctionData[a, phi, h]        (* residual, C, pairing diagonal   *)
J3TwistWaveFunctionQuantize[a, phi, h]    (* the four charges from Psi alone *)
J3TwistWaveFunctionG[{{y1,y2},...}, a, phi, h]   (* central H, H(1,1)=1      *)
J3TwistMonodromy[a, phi, h]               (* the 8+8 lasso matrices          *)
```

Options: `"Thetas"`, `"Spins"`, `"Spin"`, `"MaxTerms"` (Taylor order per
chart, default 40), `"WorkingPrecision"` (default 30), `"Line" -> {alpha,
beta}` selecting the generic line (default `{1/3, 1/2}`), and
`"CoincidentLimit"` (default `None`). The answer must not depend on the line;
changing it is the cheapest independent check.

That check is a numerical diagnostic; it must not be inferred from the tiny
single-valuedness residual alone. On the reference state, at 40-digit working
precision and 50 Taylor terms, the deliberately distant line
`{0.61-0.23 I,-0.37+0.44 I}` changes a representative normalized generic value
by `1.62e-6` relative to the default line. Raising the Taylor order from 50 to
70 changes the alternate-line result by only `2.1e-23`, while its reported
$H(1,1)$ extrapolation error is `1.7e-8`; the remaining spread is therefore a
transport/monodromy consistency error of the present numerical construction.
It is not an adjustable wavefunction normalization. Use the default line for
quoted numbers and treat cross-line spread as an external error estimate.

#### Coincident configurations

`"CoincidentLimit"` lets the evaluation point lie **on** a singular divisor,
i.e. with two central/diagonal coordinates on a divisor. Companion-frame split
configurations `(z,0,0)` and `(z,z,0)` are mapped there by $m$: their reduced
central coordinates are respectively
`{m(z)/m(0),1}` and `{m(z)/m(0),m(z)/m(0)}`. They therefore lie on `y2=1` and
`y1=y2`, where the transport chart radius vanishes. With the option set, the
backend (mode 4) walks the base-to-target ray
**once**, stopping at distances `delta0 * ratio^j`, evaluates `H` at each stop
and extrapolates to zero distance. Along a ray the local exponents of an
adjacent coincidence are half-integers, so the paired single-valued combination
is a series in *integer* powers of the distance and Neville extrapolation is
exact in the limit; because the chart chain is shared, a coincident point costs
about one ordinary evaluation.

```mathematica
(* low-level central reduced function *)
J3TwistWaveFunctionG[pts, a, phi, h, "CoincidentLimit" -> Automatic]
```

`Automatic` is `{nStop, delta0, ratio} = {10, 1/20, 1/2}`; any explicit triple is
accepted. In this mode the return value is an association with `"Values"` (the
limits), `"Stops"` (the raw values), `"Distances"`, `"LastChange"`,
`"RawProjectiveNormalization"`, and `"NormalizationError"`, so the target and
normalization extrapolations can both be inspected. Leaving the option unset
uses ordinary transport for generic points, but still imposes the same
$H(1,1)=1$ normalization internally.

The solution-object API routes a $J=3$ chain with nonzero twist here
automatically:

```mathematica
chain = BaxterChain[3, {0, 0, 0}, {1/4, 1/4, 1/4}];
sol   = BaxterSolution[chain, 7/10, 3/5, {a0, a1}, 60, 30, 40];
sol["WaveData"]                 (* residual, C                              *)
sol["QuantizeWave"][{a0, a1}]   (* quantise all four charges                *)
sol["G"][{y1, y2}]              (* one central H(y1,y2); batches also work  *)
sol["G", "CoincidentLimit" -> Automatic][{1, 1}]
sol["Psi"][z1, z2, z3]          (* central/diagonal frame, the default      *)
sol["Psi", "Frame" -> "Companion"][z, 0, 0]  (* automatic limit          *)
sol["Monodromy"]                (* lasso matrices and puncture labels       *)
sol["aFreeDot"]                 (* dotted charges; parity image by default  *)
```

The companion call applies the same strict primary transformation as at
$J=1,2$,

$$\Psi_C(\boldsymbol z)=|\lambda^2-1|^{2\sum_as_a}
\prod_a|z_a-\lambda|^{-4s_a}\,
\Psi_D(m(\boldsymbol z)).$$

Therefore, for a scalar unitary twist and the canonical $H(1,1)=1$ choice,

$$\Psi_C(0,0,0)=|1-\lambda^2|^{2\sum_as_a};$$

for three quarter-spin sites this is $|1-\lambda^2|^{3/2}$. This is a derived
frame factor, not an additional numerical normalization.

The stdin header extends the shared wire format by one line carrying `alpha`
and `beta`:

```
Ndig 3 maxN 0 mode / phi / h / theta1..3 / s1..3 / spinS / alpha / beta
```

Modes `0`–`4` return normalized single-valuedness data, quantise the four
charges, evaluate generic `H`, dump the sixteen monodromy matrices, and evaluate
singular-divisor limits. Build it with
`make -C cpp wavefun_j3twist_solver` or as part of `make -C cpp all`.

The operator table `cpp/j3twist_operators.hpp` is **generated** from the
Wolfram derivation (`J3TwistWaveFunction.wb`) and should be regenerated
rather than edited.

## Repository Structure

```
BSolver2D.wl          Mathematica package (wrapper + parsing)
BSolver2D.wb          Documentation notebook with examples
BSolver2D.pdf         PDF export of the documentation notebook
J3TwistWaveFunction.wb  TWISTED J=3 derivation; GENERATES cpp/j3twist_operators.hpp
WaveFunctionDemo.wb   Verified coordinate-wavefunction tutorial (J=1, J=2, frames)
J3WaveFunctionDemo.wb Untwisted J=3 quantisation and wavefunction demo
bilinearProductDemo.wb  Q-bilinear (bilinearProduct) demo
cpp/
  baxter_solver.cpp   C++ backend (Boost.Multiprecision / MPFR)
  wavefun_solver.cpp  C++ backend: J=2 wavefunction and self-overlap
  wavefun_j3_solver.cpp  C++ backend: untwisted J=3 wavefunction
  wavefun_j3twist_solver.cpp  C++ backend: TWISTED J=3 wavefunction (rank-6, two variables)
  j3twist_operators.hpp  GENERATED operator table for the twisted J=3 system
  norm_quadrature.hpp Gauss--Jacobi/Duffy quadrature primitives
  Makefile            Build script
Docs/
  theory/conventions.tex/.pdf  Conventions summary
```

## License

MIT
