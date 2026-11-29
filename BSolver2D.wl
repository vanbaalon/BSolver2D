(* ::Package:: *)
(* BSolver2D.wl — Mathematica wrapper for the C++ Baxter equation solver  *)

BeginPackage["BSolver2D`"];

FromDoublePole::usage =
  "FromDoublePole[assoc] marks a contribution from coincident poles. The association stores its location, sources, shifts, reference half-plane, Q indices and numerical contribution.";

FromShiftedPole::usage =
  "FromShiftedPole[assoc] marks a contribution from a Q pole introduced at a new location by bilinearProduct's shifts option.";

FromHarmonicTail::usage =
  "FromHarmonicTail[assoc] marks a zero-effective-phase 1/n tail whose regularized sum has an additive-constant ambiguity. The association stores the pole site, reference half-plane, Q indices, lower limit, chosen finite-part Contribution, and AnomalyCoefficient. A different prescription changes the entry by C*AnomalyCoefficient.";

BaxterSetChain::usage =
  "BaxterSetChain[J, thetas, spins] stores the spin chain parameters \
(J sites, inhomogeneities thetas, spin labels spins) and computes \
M = 4*Total[spins] - J.  Must be called before any solver function.";

BaxterSolve::usage =
  "BaxterSolve[maxN, Ndig, phi, h, aFree, uPts] evaluates q1, q2 \
via asymptotic expansion at the given points. aFree = {a0,..,a_{J-2}} \
stores the non-leading transfer-matrix coefficients. At nonzero twist they are \
free and a_{J-1},a_J are fixed internally. At zero twist a_{J-2} is additionally \
fixed by the global Casimir, so the shorter genuinely-free list \
{a0,..,a_{J-3}} is accepted and expanded. Returns {q1vals,q2vals}.";

BaxterSolveDown::usage =
  "BaxterSolveDown[maxN, nshift, Ndig, phi, h, aFree, u] seeds \
qLarge at u+i*nshift, recurses BAX downward. Returns {q1grid, q2grid} \
where q1grid[[n+1]] = q1(u+i*n) for n=0..nshift.";

BaxterSolveUp::usage =
  "BaxterSolveUp[maxN, nshift, Ndig, phi, h, aFree, u] seeds \
qLarge at u-i*nshift, recurses BAX upward. Returns {q1grid, q2grid} \
where q1grid[[n+1]] = q1(u-i*n) for n=0..nshift.";

BaxterSolveDDown::usage =
  "BaxterSolveDDown[maxN, nshift, Ndig, phi, h, aFree, u] computes \
q and dq = d/du q grids via downshift. Returns \
{q1grid, q2grid, dq1grid, dq2grid}.";

BaxterSolveDUp::usage =
  "BaxterSolveDUp[maxN, nshift, Ndig, phi, h, aFree, u] computes \
q and dq = d/du q grids via upshift. Returns \
{q1grid, q2grid, dq1grid, dq2grid}.";

BaxterSolveOmega::usage =
  "BaxterSolveOmega[maxN, nshift, Ndig, phi, h, aFree, uPts] \
computes the 2x2 connection matrix Omega at given points via Wronskians. \
Returns omegaList where omegaList[[k]] = {{O11,O12},{O21,O22}}. \
Option \"ComplexTwist\"->True (False by default) switches to the construction \
of arXiv:2512.22996-notes section \"Can the numerical solution be extended \
beyond rho=0\": for a complex twist lambda = Exp[rho + I phiPaper] only \
q1Down and q2Up are computed by a well-conditioned recursion, so the \
Casoratian in the denominator is taken from its closed form (Gamma product) \
instead of from the recursed q2Down, making Omega_22 = W[q1Down,q2Up]/W12Down \
stable at any rho; the internal working precision is raised by \
2 rho nshift/Log[10] digits and the asymptotic series is truncated at its \
optimal order 2 Abs[phi] (nshift + Min[Abs[uPts]]) so that Omega_11, Omega_12, \
Omega_21 - which unavoidably involve the ill-conditioned q2Down and q1Up - \
converge like Exp[-2 nshift (Abs[phi] - rho)].  Use BaxterSolveOmegaCT for \
the same computation with all diagnostics returned.";

BaxterSolveOmegaCT::usage =
  "BaxterSolveOmegaCT[maxN, nshift, Ndig, phi, h, aFree, uPts] computes the \
connection matrix by the COMPLEX-TWIST construction and returns the full \
diagnostics.  Result: a list of Associations, one per point, with keys \
\"Omega\" (the 2x2 matrix), \"W12DownExact\" (the closed-form shifted \
Casoratian of the two down solutions), \"W12DownNumeric\" (the same object \
built from the recursed q's), \"DetExact\" (the closed-form det Omega, chain \
data only), \"DetNumeric\", \"q1Down\", \"q2Up\" (the two well-conditioned \
solutions), \"q2DownRaw\", \"q1UpRaw\" (the two ill-conditioned ones, straight \
from the recursion), \"q2DownRec\", \"q1UpRec\" (the same two reconstructed \
through Omega), and the effective \"maxN\"/\"Ndig\" actually used.  \
See the \"ComplexTwist\" option of BaxterSolveOmega for the method.";

BaxterCasoratianDown::usage =
  "BaxterCasoratianDown[phi, uPts] returns the exact shifted Casoratian \
W[q1Down, q2Down](u) = q1Down(u) q2Down(u+I) - q1Down(u+I) q2Down(u) of the \
current chain in closed form, \
(lambda - 1/lambda) Exp[-I Pi hOmega] Product[Gamma[1-s_a-I(u-theta_a)]/\
Gamma[1+s_a-I(u-theta_a)]] with lambda = Exp[I phi] and hOmega = Total[spins]. \
At zero twist use BaxterCasoratianDown[0,h,uPts]; in the package's uncentred \
Wronskian convention its prefactor is -I(2h-1) Exp[-I Pi hOmega]. It is fixed, \
not a free normalisation: both q's carry unit leading coefficients.";

BaxterDetOmega::usage =
  "BaxterDetOmega[uPts] returns Det[Omega](u) = W12Up/W12Down in closed form, \
Exp[2 Pi I hOmega] Product[Sin[Pi(s_a + I(u-theta_a))]/Sin[Pi(-s_a + I(u-theta_a))]]. \
It depends on the chain data only - not on phi, h or the transfer coefficients. \
Note it is invariant under the shear ambiguity of q2Down and q1Up, so it does \
NOT monitor the complex-twist error of Omega_11, Omega_12, Omega_21.";

BaxterAutoTune::usage =
  "BaxterAutoTune[Ndig, phi, h, aFree, u, precGoal, direction] \
finds the fastest {maxN, nshift} pair delivering precGoal digits. \
direction is \"down\" (default) or \"up\". Returns \
<|\"maxN\"->..., \"nshift\"->..., \"timing\"->..., \"digits\"->...|>.";

BaxterGetCoeffs::usage =
  "BaxterGetCoeffs[] returns {c1, c2} from the last solver call.";

MakeQLarge::usage =
  "MakeQLarge[phi, h] returns {q1func, q2func} using stored coefficients \
and chain parameters.  q1func[u] = Exp[-phi*u] u^delta (1 + Sum[c1_n/u^n]).";

MakeDQLarge::usage =
  "MakeDQLarge[phi, h] returns {dq1func, dq2func} for the derivative \
dq = d/du q, using stored coefficients.";

MakeOmegaFunction::usage =
  "MakeOmegaFunction[maxN, nshift, Ndig, phi, h, aFree] \
computes Omega at J+1 points, fits the Fourier form, and returns \
a Function that evaluates the 2x2 matrix at any u.";

MakeOmegaInvFunction::usage =
  "MakeOmegaInvFunction[maxN, nshift, Ndig, phi, h, aFree] \
returns a Function evaluating the 2x2 inverse connection matrix \
Omega^{-1}(u).  Evaluates Inverse[Omega] at J+1 interpolation \
points, fits the rational Fourier ansatz with poles at \
theta_a + I*s_a (zeros of det Omega), and returns the fitted function.";

MakeOmegaResidues::usage =
  "MakeOmegaResidues[maxN, nshift, Ndig, phi, h, aFree] \
computes the residue matrices of Omega and Omega^{-1} at each pole. \
Returns {omegaRes, omegaResInv} where omegaRes[[a]] is the 2x2 \
residue matrix of Omega at u = theta_a + i*(1-s_a) and \
omegaResInv[[a]] is the residue matrix of Omega^{-1} at u = theta_a + i*s_a.";

BaxterResiduesUp::usage =
  "BaxterResiduesUp[maxN, nshift, Ndig, phi, h, aFree] \
computes residues of q^up at poles theta_a + I*(1-s_a) + I*m, m=0..nshift.  Returns \
{residues, tails}. Index: residues[[a, m+1, qi]] = Res of q_qi^up at theta_a+I*(1-s_a)+I*m \
(a=site, m=0..nshift, qi=1 or 2). tails[[a]] = Function[m,...] for m>nshift. \
Note: poles of q^up coincide with poles of Omega at theta_a+I*(1-s_a); \
for s_a=1/2 only do theta_a+I*s_a = theta_a+I*(1-s_a). \
Note: poles of q^up coincide with poles of Omega at theta_a+I*(1-s_a); \
for s_a=1/2 only do theta_a+I*s_a = theta_a+I*(1-s_a).";

BaxterResiduesDown::usage =
  "BaxterResiduesDown[maxN, nshift, Ndig, phi, h, aFree] \
computes residues of q^down at LHP poles theta_a + i*s_a - i*m, m=1..nshift.  Returns \
{residues, tails}. Index: residues[[a, m, qi]] = Res of q_qi^down at theta_a+I*s_a-I*m \
(a=site 1..J, m=1..nshift, qi=1 or 2). tails[[a]] = Function[m,...] for m>nshift.";

BaxterSolverPath::usage =
  "BaxterSolverPath is the full path to the baxter_solver executable.";

WaveFunctionSolverPath::usage =
  "WaveFunctionSolverPath is the full path to the wavefun_solver executable used by the J=2 coordinate-space wavefunction functions.";

J3WaveFunctionSolverPath::usage =
  "J3WaveFunctionSolverPath is the full path to the wavefun_j3_solver executable used by the untwisted J=3 coordinate-space wavefunction methods.";

J2WaveFunctionData::usage =
  "J2WaveFunctionData[a0, phi, h, opts] computes Frobenius connection data for the J=2 coordinate-space equation (chain data set by \"Thetas\", \"Spins\"; defaults theta={0,0}, s={1/4,1/4}). The first argument is either a single transfer constant a0 (then a0Dot = a0, correct for the self-conjugate spin-0 chains) or the pair {a0, a0Dot}. Returns an Association with the connections of BOTH local systems at the twist and particle points (keys ...Connection and ...ConnectionDot), the diagonal pairing ratio r, and the six single-valuedness residuals (\"Residuals\", \"RelativeResiduals\"; \"KPlus\", \"KMinus\", \"RelativeKPlus\" are kept as aliases of the spin-0 names). Result keys \"a\", \"aDot\", \"hDot\" are primary; \"c\", \"cbar\", \"hbar\" are deprecated aliases. The low-level option \"Spin\"->S is deprecated compatibility syntax; construct a BaxterSolution with the explicit weight pair {h,hDot} instead. Other options: \"Thetas\"->{0,0}, \"Spins\"->{1/4,1/4}, \"MaxTerms\"->350, \"WorkingPrecision\"->50.";

J2WaveFunctionQuantize::usage =
  "J2WaveFunctionQuantize[a0Seed, phi, h, opts] quantises the transfer constants a0 = aFree[[1]], a0Dot = aFreeDot[[1]] from the coordinate-space single-valuedness conditions, starting at a0Seed (a number, or the pair {a0Seed, a0DotSeed}). The unknowns are always the four real components of (a0, a0Dot), found by Gauss-Newton on the five residuals with no reality assumed: whatever reality a chain has comes out of the solve. Returns <|\"a\",\"aDot\",\"hDot\",\"Residual\",\"r\",\"Iterations\",...|> (\"c\",\"cbar\",\"hbar\" kept as deprecated aliases). The low-level option \"Spin\"->S is deprecated compatibility syntax; prefer BaxterSolution[..., {h,hDot}, ...][\"QuantizeWave\"][seed]. A COMPLEX phi is supported and needs no option: the separated ODE carries complex Cos[phi], Sin[phi], and keeping the Euclidean slice forces the dotted twist to be -Conjugate[phi], whose conjugate is +phi again, so both local systems use the same phi and share the twist point I Tan[phi] (the coordinate-space counterpart of phiDot = -Conjugate[phi] in BaxterSolveOnshell). The limit is geometric: I Tan[phi] -> +-1 as Im[phi] -> -+Infinity, colliding with a particle point. Other options: \"Thetas\"->{0,0}, \"Spins\"->{1/4,1/4}, \"MaxTerms\"->350, \"WorkingPrecision\"->50, \"MaxIterations\"->30, \"TargetPrecision\"->40, \"FiniteDiffExponent\"->Automatic (default WorkingPrecision/2).";

J2WaveFunctionG::usage =
  "J2WaveFunctionG[points, a0, phi, h, opts] evaluates the reduced wavefunction G at a list of complex w points for the J=2 problem (chain data via \"Thetas\", \"Spins\"), with a0 a number or the pair {a0, a0Dot}. G = f1 Conjugate[ghat1] + r f2 Conjugate[ghat2] pairs the two local systems; it is real in the hDot=h sector only on self-conjugate chains and can be complex for generic inhomogeneities. The complex values produced by the backend are returned without projection. The low-level \"Spin\" option is deprecated compatibility syntax; prefer a BaxterSolution constructed with {h,hDot}. Other options: \"Thetas\"->{0,0}, \"Spins\"->{1/4,1/4}, \"MaxTerms\"->350, \"WorkingPrecision\"->50.";

J2WaveFunctionBasis::usage =
  "J2WaveFunctionBasis[points, a0, phi, h, opts] evaluates the origin-normalised solutions of both local systems and their first two derivatives. Returns one Association per point with keys \"w\", \"f\", \"fPrime\", \"fDoublePrime\" (holomorphic, data (h, a0)) and \"g\", \"gPrime\", \"gDoublePrime\" (the conjugated antiholomorphic system, hatted data (hDot, Conjugate[a0Dot])); the two coincide when hDot=h on self-conjugate chains. The low-level \"Spin\" option is deprecated compatibility syntax; prefer a BaxterSolution constructed with {h,hDot}. Other options: \"Thetas\"->{0,0}, \"Spins\"->{1/4,1/4}, \"MaxTerms\"->350, \"WorkingPrecision\"->50.";

J2EndpointData::usage =
  "J2EndpointData[{a0,a0Dot}, phi, h, opts] returns the EXACT endpoint (particle-point) coefficients of the J=2 bilinear G, assembled from Frobenius connection data with no quadrature and no w->1 extrapolation: \"KPlus\" = E^{(+1)}_{11}, \"KMinus\" = E^{(-1)}_{11}, and \"N3\" = 2 (-1)^S KPlus. On shell the off-diagonal pairings vanish, so KPlus = lim_{x->1^-} (1-x)^{-rhoPlus-rhoPlusDot} G(x,x); for the S=0 quarter-spin chain this is lim (1-x)^{2h} G(x,x) and N3 = 2 KPlus = lim |z1| Psi(z1,1). Accuracy is that of the connection data itself (typically ~10^-20), replacing the 1e-5-level boundary extrapolation of G. Options are those of J2WaveFunctionData. Object form: sol[\"EndpointData\"], sol[\"N3\"].";

J2PairOverlap::usage =
  "J2PairOverlap[{a0A,a0DotA}, phiA, {hA,hDotA}, {a0B,a0DotB}, phiB, {hB,hDotB}, opts] returns the four-dimensional coordinate integral for integer-spin states (a scalar h argument remains accepted as {h,h}). With \"ReverseFirst\"->True (DEFAULT since Sep 5 2026) it evaluates the ordered left/right bracket ((A|B))_theta=<R Psi^R_{A,theta^R}|Psi^R_{B,theta}> by constructing A on Reverse[thetas] (and Reverse[spins]) and applying w->-w to its two-site shape; this is the bracket in which the transfer matrix is symmetric and the object compared with SoV. Nonzero spin is supported for this ordered bracket. With \"ReverseFirst\"->False it evaluates the LEGACY scalar right/right-coordinate pairing <Psi^C_A|Psi^C_B>, kept only for reproduction. For Re[hB]>=1/2 the endpoint panels are evaluated by the meromorphic (Hadamard finite-part) continuation of their local moments. Other options: \"Thetas\"->{0,0}, \"Spins\"->{1/4,1/4}, \"SingularOrder\"->4, \"BulkOrder\"->5, \"OuterOrder\"->4, \"GradeLevels\"->2, \"TRange\"->5, \"MaxTerms\"->260, \"WorkingPrecision\"->40.";


J2SelfOverlap::usage =
  "J2SelfOverlap[{a0,a0Dot}, phi, {h,hDot}, opts] computes the physical J=2 self-overlap for the quarter-spin chain. There is one state, one companion twist and one pair of conformal weights; its canonical shadow is constructed internally. The remaining shape integral is two-dimensional over the two real components of one complex w (not four-dimensional). BRACKET (Sep 5 2026): the default \"ReverseFirst\"->True evaluates the ORDERED left/right bracket ((f|g))=<R f^R_{theta^R}|g_theta>, the one in which the transfer matrix is symmetric (t^T = R t^R R) and hence the one calN2 must use; for J=2 the site reversal is theta->Reverse[theta], s->Reverse[s] together with w->-w, which after the substitution w->-w in the shape integral cancels the inversion's own w->-w, so both factors are read at the SAME w and the two twist punctures merge at w_phi. This genuinely changes the number, since G(-w) is not G(w): at h=3/5, phi=7/10 the coefficient moves from -0.29755 to -0.29261, about 1.7%. \"ReverseFirst\"->False restores the legacy <Psi|Psi> (backend mode 4) in which every J=2 norm published before that date was computed. The primary result \"LogCoefficient\" is defined by ((Psi|Psi)) = LogCoefficient Log[R/Epsilon] + O(1). It equals 2 Pi times the shape norm 4 Csh Integral[d^2w I(w)], and therefore already includes the coordinate-shadow normalisation derived from the explicit shadow transform and the angular scale volume. The association also returns the canonical shape integral, Csh, low/high embedded-order results and their difference. Small finite patches use diagonal Frobenius sectors with Duffy--Gauss--Jacobi quadrature; smooth panels use Gauss--Legendre quadrature and infinity is compactified. The mesh is GRADED (Aug 26 2026): every singular patch is capped at a fixed fraction of the convergence radius of the local Frobenius series it evaluates -- for the twist punctures that radius is tan(phi), which the earlier fixed patch fraction ignored, breaking the norm below phi ~ 0.15 -- and regular panels are split geometrically toward the punctures, which also controls the near-boundary exponents as h -> 1. Small twists now converge (phi = 1/20 verified at h = 9/10). The backend caches transported ordinary charts (no per-node transport) and evaluates panels on several threads (cap with environment variable WAVEFUN_THREADS; results are bitwise thread-count independent). \"PatchFraction\" now acts as the grading ratio. Options: \"Thetas\"->{0,0}, \"Spins\"->{1/4,1/4}, \"SingularOrder\"->6, \"BulkOrder\"->10, \"PatchFraction\"->1/8, \"MaxTerms\"->350, \"WorkingPrecision\"->50, \"ReverseFirst\"->True.";

J3TwistWaveFunctionSolverPath::usage =
  "J3TwistWaveFunctionSolverPath is the full path to the wavefun_j3twist_solver executable used by the TWISTED J=3 coordinate-space wavefunction methods.";

J3TwistWaveFunctionData::usage =
  "J3TwistWaveFunctionData[{a0,a1,a0Dot,a1Dot}, phi, h, opts] returns the single-valuedness data of the TWISTED J=3 coordinate wavefunction at the supplied transfer charges. At nonzero twist only the dilatation Ward identity survives, so the three site coordinates reduce to TWO invariants y_a = z_a/z_3 and the eigenvalue equation becomes a holonomic system of RANK 6 in two variables with two free charges a0, a1 (and their dotted partners). Single-valuedness of Psi = sum C_ij f_i conj(gHat_j) is M.C.MHat^dagger == C for every loop; by Zariski-Lefschetz the loops of a generic line y2 = alpha y1 + beta generate, so the test reduces to eight lassos there. Returns <|\"Residual\", \"RelativeResidual\", \"C\", \"PairingMatrix\", \"PairingDiagonal\", \"a\", \"aDot\", ...|>. \"Residual\" is the least-squares residual of that linear system; it collapses by ~14 orders of magnitude at an on-shell point. Options: \"Thetas\"->{0,0,0}, \"Spins\"->{1/4,1/4,1/4}, \"Spin\"->0, \"MaxTerms\"->40 (Taylor order per transport chart), \"WorkingPrecision\"->30, \"Line\"->{1/3,1/2} (the {alpha,beta} of the generic line).";

J3TwistWaveFunctionQuantize::usage =
  "J3TwistWaveFunctionQuantize[{a0Seed,a1Seed,a0DotSeed,a1DotSeed}, phi, h, opts] quantises the four twisted J=3 transfer charges from coordinate single-valuedness alone, by Gauss-Newton on the eight real components with no reality assumed. Returns <|\"Iterations\",\"a\",\"aDot\",\"Residual\",\"hDot\",...|>, where \"a\" = {a0,a1} and \"aDot\" = {a0Dot,a1Dot}. The result is the coordinate-space counterpart of BaxterSolveOnshell's aFree/aFreeDot at J=3. Options are those of J3TwistWaveFunctionData plus \"MaxIterations\"->7, \"TargetPrecision\"->14, \"FiniteDiffExponent\"->8.";

J3TwistWaveFunctionG::usage =
  "J3TwistWaveFunctionG[points, {a0,a1,a0Dot,a1Dot}, phi, h, opts] evaluates the reduced twisted J=3 bilinear H(y1,y2) in the CENTRAL/DIAGONAL twist frame, y_a=z_a/z_3. The projective pairing matrix from single-valuedness is normalized internally by the coordinate convention H(1,1)=1; no largest-entry normalization remains in the returned wavefunction. With \"CoincidentLimit\" set (Automatic={10,1/20,1/2}, or {nStop,delta0,ratio}), points may lie on a singular divisor. The backend approaches each target along one ray and extrapolates to zero distance. In that mode the result contains \"Values\", \"Stops\", \"Distances\", \"LastChange\", and the raw triple-coincidence normalization and leave-one-out error used to impose H(1,1)=1. The full central wavefunction is Psi=z3^d Conjugate[z3]^dDot H, with d=-h-Sum[s_a]. Use sol[\"Psi\",\"Frame\"->\"Companion\"] for strict companion coordinates and automatic treatment of split points such as (z,0,0).";

J3TwistMonodromy::usage =
  "J3TwistMonodromy[{a0,a1,a0Dot,a1Dot}, phi, h, opts] returns <|\"Holomorphic\"->{M1..M8}, \"Hatted\"->{MHat1..MHat8}, \"Punctures\"->{...}|>: the eight 6x6 lasso monodromy matrices of each sector in the frame v(base)=Identity, for diagnostics (eigenvalues, products, extra loops). The punctures are, in order, y1=0, y1=1, y1=lam^2, y2=0, y2=1, y2=lam^2, y1=y2, y1=lam^2 y2, i.e. z1=0, z1=z3, z1=lam^2 z3, z2=0, z2=z3, z2=lam^2 z3, z1=z2, z1=lam^2 z2. Options are those of J3TwistWaveFunctionData.";

J3SelfOverlap::usage =
  "J3SelfOverlap[{a0,a0Dot}, {h,hDot}, opts] computes the analytically reduced J=3 equal-state overlap for the homogeneous untwisted scalar quarter-spin chain. The remaining integral is one complex x integral between the canonical ordinary remainder at h and the canonical global-shadow remainder at 1-h. The primary result \"LogCoefficient\" includes the analytic product Csh^(3) Cred and the angular scale volume 2 Pi. The association also returns r2=C22/C00, the combined shadow normalization, low/high embedded-order canonical integrals, point counts, and their difference. Singular origin and x=1 panels use sector-resolved Gauss-Jacobi quadrature, smooth panels use Gauss-Legendre quadrature, infinity is compactified, transported charts are cached, and tasks run in parallel. The direct integral converges for Re[h]<5/4; outside that strip analytic continuation by local subtraction is required and is not yet implemented. Current absolute normalization requires phi=0, theta1=theta2=theta3=0, s1=s2=s3=1/4, hDot=h, and real h. BRACKET: at J=3 the ordered left/right bracket ((Psi|Psi))=<R Psi^R_{theta^R}|Psi_theta> and the bare companion bracket <Psi|Psi> COINCIDE identically on this chain, because site reversal acts as x->1-x on the cross ratio while flipping the odd cubic charge, and G_{a0}(x)==G_{-a0}(1-x) (verified to ~30 digits at the non-parity on-shell point h=17/10, a0=-0.19445673130043618). No separate backend mode is therefore needed; \"ReverseFirst\"->True is accepted and recorded but cannot change the number. Options: \"Thetas\"->{0,0,0}, \"Spins\"->{1/4,1/4,1/4}, \"SingularOrder\"->6, \"BulkOrder\"->10, \"PatchFraction\"->1/8, \"MaxTerms\"->350, \"WorkingPrecision\"->50, \"ReverseFirst\"->True.";

J3SelfOverlap::conv =
  "The direct J=3 reduced integral requires Re[h] < 5/4. At h=`1` its most singular origin sector has two-dimensional radial power 1/2-2 h=`2`, which is non-integrable. Analytic continuation by local subtraction is not yet implemented.";

calN2::usage =
  "calN2[Auv, Dxi] returns the J=2-convention two-point normalisation N2 = Auv/Dxi, where Auv is the literal coefficient of Log[EpsilonUV] and Dxi = xi^2 dDelta/d(xi^2) is evaluated along the on-shell branch at fixed twist and other quantum numbers. The general relation is Auv=(2/J) Dxi N2. calN2[normData, Dxi] accepts the association returned by sol[\"SelfOverlapJ2\"] or sol[\"SelfOverlapJ3\"], reads its \"J\" key, includes J/2, and changes sign because normData[\"LogCoefficient\"] multiplies Log[R/Epsilon]. calN2[Auv, xi2, dDeltaDXi2] is the equivalent J=2-convention convenience form with Dxi = xi2 dDeltaDXi2. The second argument may be numeric OR symbolic; passing the inert symbol Dxi returns N2 in the form (number)/Dxi. For an on-shell J=2 or directly convergent J=3 solution, sol[\"calN2\"] evaluates the appropriate norm and supplies Dxi itself: numerically on a magnon chain, and as the inert symbol Dxi on any other chain, where xi is not defined. sol[\"Dxi\"] and sol[\"DxiData\"] expose the spectral derivative and its diagnostics on a magnon chain. sol[\"calN2\",value] and the option \"Dxi\"->value remain explicit overrides.";

Dxi::usage =
  "Dxi is the inert symbol standing for the on-shell spectral factor \
D_xi = xi^2 dDelta/d(xi^2), which enters the two-point normalisation through \
[Log EpsilonUV]<Psi|Psi> = (2/J) Dxi N2.  It has no value.  BSolver2D returns \
results containing it whenever Dxi cannot be computed from the chain itself: \
the coupling xi is defined by eq. (30) of arXiv:2512.22996 only on a magnon \
chain (theta_a - I s_a == -I/4 at every site), so for generic inhomogeneities \
sol[\"calN2\"] returns N2 as (numeric coefficient)/Dxi and the caller supplies \
the spectral factor.  Substitute with  result /. Dxi -> value,  or pass \
\"Dxi\"->value / sol[\"calN2\", value] to have it inserted directly.  \
The norm itself, sol[\"SelfOverlapJ2\"][\"LogCoefficient\"], is fully general in \
theta and carries no such ambiguity.";

BaxterSolveOnshell::usage =
  "BaxterSolveOnshell[maxN, nshift, Ndig, phi, h, aFreeIni, aFreeDotIni, cIni, opts] \
solves the on-shell gluing condition Gamma.Omega(u;phi,h,a) = Transpose[Gamma.OmegaDot(u;-phi,h+S,adot)] \
where Gamma=diag(1,c), hdot=h+S.  The low-level \"Spin\" option is deprecated \
compatibility syntax; prefer sol=BaxterSolution[...,{h,hDot},...] followed by \
sol[\"SolveOnshell\"][...].  \
Returns <|\"aFree\"->..., \"aFreeDot\"->..., \"c\"->..., \
\"Iterations\"->n, \"Residual\"->r, \"GluingResiduals\"->{...}|>. \
cIni: initial guess for c, used only by Method->\"Newton\"; Method->\"LM\" (default) \
eleminates c analytically and ignores cIni (pass any value, e.g. 1). \
Compatibility option: \"Spin\"->0 (deprecated). Other options: \"MaxIterations\"->10, \"TargetPrecision\"->20, \
\"EvalPoints\"->Automatic (auto-sized to system), \"FiniteDiffEps\"->Automatic, \
\"Method\"->\"LM\" (Levenberg-Marquardt, recommended) or \"Newton\" (plain Newton, mode 6), \
\"ComplexTwist\"->False.  With \"ComplexTwist\"->True the connection matrices are built by the \
complex-twist construction (see BaxterSolveOmega) AND the dotted sector uses phiDot = -Conjugate[phi] \
instead of -phi; the two agree only for a real twist, and only the conjugate keeps the Euclidean \
reality structure aDot = Conjugate[a] with a real c.";

BaxterChain::usage =
  "BaxterChain[J, thetas, spins] creates an immutable chain descriptor \
<|\"J\"->J, \"thetas\"->thetas, \"spins\"->spins, \"M\"->M|>. \
Pass to BaxterSolution as the first argument.";

BaxterSolution::usage =
  "BaxterSolution[chain, phi, {h,hDot}, aFree, maxN, nshift, Ndig] creates a \
lazy solution object (assign to a symbol: sol = BaxterSolution[...]). \
At zero twist the solver uses the distinct power laws q1~u^(h-sTot) and \
q2~u^(1-h-sTot), fixes a_{J-2} by the global Casimir, and accepts either the \
genuinely-free coefficient list {a0,..,a_{J-3}} or the compatible stored layout. \
The explicit pair {h,hDot} is the primary API; hDot-h must be an integer. A scalar h \
is retained as shorthand for {h,h}. Only h enters the undotted Baxter side and hDot \
is carried by the dotted sector and coordinate wavefunction. The \"spin\" key, \
SetParam[\"spin\"->S], and explicit \"Spin\" solver options are deprecated compatibility \
features; use hDot, SetParam[\"hDot\"->value], and the weight pair instead. (\"hbar\" is \
a deprecated alias for hDot everywhere.) \
Parameter keys: sol[\"phi\"], sol[\"h\"], sol[\"hDot\"], sol[\"aFree\"], sol[\"maxN\"], \
sol[\"nshift\"], sol[\"Ndig\"], sol[\"chain\"], sol[\"Params\"]. \
Option \"SmallTwist\" (Automatic by default): at a small real twist 0<|phi|<3/10 the \
stored nshift is raised to Ceiling[21/|phi|] and maxN capped at the optimal truncation \
order Max[12, Floor[2|phi| nshift]] (the recipe that continues on-shell branches down to \
phi=1/50); True applies it at every non-zero real twist, a positive number replaces \
the constant 21, False keeps the supplied maxN/nshift. sol[\"SmallTwist\"] reports what \
was applied; sol[\"maxN\"], sol[\"nshift\"] return the effective values. \
Direct solver methods (always recompute): sol[\"QAsym\"][uPts], \
sol[\"QDown\"][u], sol[\"QUp\"][u], sol[\"DQDown\"][u], sol[\"DQUp\"][u]. \
The canonically normalised Baxter functions of the shadow chain are \
sol[\"QShadowDown\"][u] and sol[\"QShadowUp\"][u]; sol[\"ShadowBaxter\"] \
is their Baxter field with site spins 1-s_a and the same transfer polynomial. \
For a subset use sol[\"QPartialShadowDown\"][sites][u], \
sol[\"QPartialShadowUp\"][sites][u], or sol[\"PartialShadow\"][sites]. \
sol[\"Reference\"][phiRef] instead builds the canonical exponential reference \
q1=Exp[-phiRef u] on the current chain, with h=Total[spins] and its own exactly \
derived transfer polynomial; it is not a shadow transform of another tree. \
Lazy cached methods (computed once, reused until params change): \
sol[\"Coeffs\"], sol[\"QLarge\"], sol[\"DQLarge\"], sol[\"Omega\"], \
sol[\"OmegaInv\"], sol[\"OmegaResidues\"], sol[\"ResiduesUp\"], sol[\"ResiduesDown\"]. \
Cache is keyed by Hash of all parameters; any change invalidates stale entries. \
Equation field: sol[\"Baxter\"] returns a callable field object with \"PPlus\", \"PMinus\", \
\"Transfer\", \"Coefficients\", \"Apply\", \"QDownResidual\" and \"QUpResidual\". \
The legacy form sol[\"Baxter\"][qarg] is retained and equals \
sol[\"Baxter\"][\"Apply\"][qarg].  Use the grid-consistent residual fields to \
check the numerical Q solutions: separately calling QDown/QUp at u and u+-i \
need not use a common recursion grid and is not a valid numerical residual test. \
Actions: sol[\"ClearCache\"], sol[\"SetParam\"][\"key\"->val], \
sol[\"Optimize\"][precGoal, u] (runs BaxterAutoTune, updates maxN/nshift, clears caches). \
Coordinate wavefunction: the common object API supports J=1, J=2, and twisted or untwisted J=3. \
sol[\"QuantizeWave\"][seed] quantises a0 and its dotted partner from a seed and stores \
them without changing the other transfer coefficients.  For J=2 use sol[\"Psi\"][z1,z2]; \
for J=3 use sol[\"Psi\"][z1,z2,z3].  Both accept a batch of coordinate tuples in one \
backend call.  The central/diagonal frame is the default; \
sol[\"Psi\",\"Frame\"->\"Companion\"][...] applies the strict primary transform. \
At twisted J=3 it automatically uses the coincident-point limit for splitter \
configurations such as (z,0,0); override its convergence settings with \
\"CoincidentLimit\"->{nStop,delta0,ratio}.  sol[\"G\"][x], sol[\"WaveBasis\"][x], and sol[\"WaveData\"] expose the \
reduced function, local bases, connection data, pairing matrix, and single-valuedness \
residuals.  The untwisted J=3 path requires equal site spins and the conformally \
fixed a1; at nonzero twist the rank-6 two-variable backend is selected automatically. \
The J=3 overall scale is explicit.  At zero twist \"waveNormalization\"->N sets \
H(0,0)=C00=N in the regular z1=z2 channel; at nonzero twist it sets the regular \
triple-coincidence value H(1,1)=N in central/diagonal coordinates.  The default is N=1, and \
sol[\"WaveNormalization\"] returns N. \
The corresponding spin-(1-s_a) eigenfunction with the same transfer eigenvalue is \
sol[\"PsiShadowJ2\"][z1,z2]; sol[\"GShadowJ2\"][w], sol[\"WaveBasisShadowJ2\"][w] \
and sol[\"WaveDataShadowJ2\"] expose its reduced function, bases and residuals. \
For the physical s_a=1/4 chain, sol[\"ShadowNormalizationJ2\"] fixes the \
coordinate shadow-transform normalisation by an independent coincidence-limit \
calculation; use \"Normalization\"->\"ShadowTransform\" on PsiShadowJ2 or \
GShadowJ2 to include this factor.  sol[\"ShadowNormalizationDataJ2\"] exposes \
the two local Frobenius coefficients and the convention used.  The strict SoV \
state factor is exposed separately by sol[\"SoVNormalizationJ2\"] and \
sol[\"SoVNormalizationDataJ2\"].  It is derived from the polynomially \
normalised SoV resolution and the exact lowest-covector evaluation identity: \
for scalar J=2 with canonical unit-leading q-functions, \
A_strict = |1-lambda^2|^(2 Sum[s_a]) / Product_a QPlus(theta_a+i s_a,theta_a+i s_a). \
For quarter spins this is |1-lambda^2|/Product_a QPlus.  For a quantised \
state, sol[\"SelfOverlapJ2\"] computes the physical equal-state norm and returns \
\"LogCoefficient\", defined by <Psi|Psi> = LogCoefficient Log[R/Epsilon] + O(1). \
The chain may have arbitrary theta1 and theta2; the method constructs the shadow \
state internally and has no second-state arguments. sol[\"Dxi\"] computes the \
on-shell spectral factor Dxi = xi^2 dDelta/d(xi^2) by branch-preserving centred \
differences of xi^(2J), and sol[\"DxiData\"] returns its continuation diagnostics; \
both need a magnon chain, since xi itself is defined only there. \
sol[\"calN2\"] combines the spectral factor with SelfOverlapJ2 and accounts for the \
opposite Log[EpsilonUV] sign convention.  It works for ARBITRARY inhomogeneities: \
on a magnon chain Dxi is computed numerically, and on any other chain it is left \
as the inert symbol Dxi, so sol[\"calN2\"] returns N2 = (number)/Dxi and the \
caller supplies the spectral factor.  Override it with sol[\"calN2\",value] or \
the option \"Dxi\"->value (\"Symbolic\" forces the inert form); \
sol[\"calN2Data\"] additionally reports \"DxiStatus\", \"MagnonChain\" and the \
theta-general \"N2Numerator\" = N2 Dxi.  sol[\"MagnonChainQ\"] tests the locus. \
Extra wavefunction parameters, all optional: sol[\"SetParam\"][\"hDot\"->val] \
(validated: hDot - h must be an integer; the old \"spin\" setter is deprecated), \
\"aDot\" (the dotted transfer constant a0Dot; by default it is aFree[[1]] for \
J=2 and -aFree[[1]] for untwisted J=3, reflecting the odd parity of the cubic \
charge; \"cbar\" is \
its deprecated alias), \"waveTerms\", \"waveDigits\", and for J=3 \
\"waveNormalization\" (the overall scale, default 1; see WaveData for its convention); the site \
spins and inhomogeneities are taken from the chain. \
Q-operator eigenvalue, coupling and cyclicity: attach the on-shell data with \
sol[\"SetOnshell\"][res] (res = the association returned by sol[\"SolveOnshell\"]) \
or sol[\"SetOnshell\"][aFreeDot] (c is then read off from Omega/OmegaDot, which is \
the right call when there is nothing to solve, e.g. J = 1); then \
sol[\"QPlus\"][u] or [u, udot] gives Q_+ = Gamma^{ij} q_i^down(u) qdot_j^up(udot) \
with Gamma = diag(1, c), sol[\"Xi\"] gives xi^2 and sol[\"Xi2J\"] the raw limit \
xi^{2J}, sol[\"U\"] the shift-operator eigenvalue and sol[\"UExpected\"] the value \
Exp[-2 I phi S/J] that cyclicity requires (= 1 untwisted).  sol[\"Onshell\"], \
sol[\"Dotted\"] and sol[\"XiData\"] expose the stored data, the dotted solution \
object, and the regularised limits with an extrapolation error estimate.  Note \
sol[\"QDown\"] is UPPER-half-plane analytic (the paper's q^down) and sol[\"QUp\"] is \
LOWER-half-plane analytic (q^up): the arrow names the direction of continuation.  \
xi and U additionally require a magnon chain (every site with theta_a - I s_a = -I/4 \
and theta_a + I s_a in {I/4, 3I/4}) and refuse anything else. \
Option \"ComplexTwist\"->False: when True the object's \"Omega\", \"OmegaInv\" and \
\"SolveOnshell\" use the complex-twist construction (see BaxterSolveOmega); \
sol[\"ComplexTwist\"] reads the flag back and sol[\"OmegaCT\"][u] returns the full \
diagnostics of BaxterSolveOmegaCT.";

BaxterSolutionObj::usage =
  "BaxterSolutionObj[id] is the opaque head of solution objects returned \
by BaxterSolution. Use via sol[\"key\"] and sol[\"Method\"][args] syntax.";

bilinearResidues::usage =
  "bilinearResidues[solA, solB, k] computes the list of residue matrices \
contributing to the bilinear pairing <q^{A,down}, q^{B,up}>_{down,k} = \
Int_{|theta_k} mu_down(u) q^{A,down}(u) q^{B,up}(u)  at site k of the chain. \
\
Returns {residuesNeg, residuesPos}. \
residuesNeg[[n+1]] is the 2x2 outer-product residue matrix at the pole \
  u = theta_k - I s_k - I n  (n = 0, 1, ..., Min[nshiftA,nshiftB]),   \
  from the mu-factor poles. \
residuesPos[[n]] is the 2x2 outer-product residue matrix at the pole \
  u = theta_k - I s_k + I n = theta_k + I(1-s_k) + I(n-1)  (n = 1, 2, ..., Min[nshiftA,nshiftB]), \
  from the q^{B,up} poles via Omega_B. \
\
Both solA and solB must belong to the same BaxterChain. \
Uses cached ResiduesUp of solB, and a single QUp call each for solA and solB \
(exploiting i-periodicity of OmegaInv to avoid repeated matrix evaluations).";

bilinearResidues::chains = "solA and solB must be built on the same BaxterChain.";
bilinearResidues::badsite = "Site index k=`1` out of range 1..`2`.";

bilinearResiduesAsymptotic::usage =
  "bilinearResiduesAsymptotic[solA, solB, k] returns {tailNeg, tailPos}, two \
pure Functions of n giving the 2x2 outer-product residue matrix for n \
beyond the numerical grid (n > Min[nshiftA, nshiftB]). \
\
tailNeg[n] gives the residue at  u = theta_k - I s_k - I n  (n >= 0). \
tailPos[n] gives the residue at  u = theta_k - I s_k + I n  (n >= 1). \
\
Each 2x2 entry is a Normal'd Series[..., {n, Infinity, nTerms}] expansion: \
a sum of terms of the form  Exp[alpha n] * n^beta * (c_0 + c_1/n + ...). \
Built analytically from sol[\"QLarge\"], OmegaInv (i-periodic, constant), \
mu-factor reflection formulas, and solB[\"ResiduesUp\"] tails. \
\
nTerms = Min[solA[\"maxN\"], solB[\"maxN\"]].";

bilinearPoles::usage =
  "bilinearPoles[solA, solB, k] returns \
{{residuesPositive, tailPositive}, {residuesNegative, tailNegative}} \
-- bilinear analogue of sol[\"ResiduesUp\"] / sol[\"ResiduesDown\"]. \
\
residuesPositive[[n]], n = 1..Min[nshiftA,nshiftB]: residue matrix at \
u = theta_k + I(1-s_k) + I(n-1) = theta_k - I s_k + I n (q^{B,up} poles). \
\
residuesNegative[[n+1]], n = 0..Min[nshiftA,nshiftB]: residue matrix at \
u = theta_k - I s_k - I n (mu-factor poles). \
\
tailPositive[n], tailNegative[n]: Function[n, matrix] for n beyond grid. \
\
See bilinearResidues and bilinearResiduesAsymptotic for details.";

bilinearProduct::usage =
  "bilinearProduct[solA, solB, poleSite] computes the zeta-regularized bilinear \
pairing as a 2x2 matrix. Defaults are \"measure\"->\"down\", \
\"qs\"->\"downup\", and \"poles\"->\"sum\", reproducing the original \
<q^{A,down},q^{B,up}> pairing. \
\
\"measure\" independently selects mu^down or mu^up. \
\"qs\"->\"downup\" uses q^{A,down} q^{B,up}; \
\"qs\"->\"updown\" uses q^{A,up} q^{B,down}. \
\"insertion\"->r inserts u^r, with integer 0<=r<=J. \
\"shifts\"->{kA,kB} replaces qA(u) qB(u) by qA(u+i kA) qB(u+i kB); \
the default is {0,0}. Pole half-planes are classified at reference values \
s=1/4 and real theta, then analytically continued. \
The third argument poleSite selects the theta-site whose pole tower is summed. \
It is NOT the insertion power and it is NOT selected by list position. \
\"measureAt\"->{a1,...} selects which site factors occur in the measure product. \
Its indices must be distinct and poleSite must be one of them. Ordering is \
irrelevant: {1,2} and {2,1} are equivalent. Automatic means Range[J]. \
For J=2, poleSite=1 allows {1} or {1,2}, while {2} is an error; \
poleSite=2 allows {2} or {1,2}, while {1} is an error. \
\"paulNormalization\"->True rescales that measure product so its n=0 \
residue at the site-k measure pole equals one; the default is False. \
\"poles\" selects \"down\", \"up\", \"sum\", or \"difference\"; \
\"difference\" means the up-pole contribution minus the down-pole contribution. \
\
Sums all residue contributions at site k: the negative/zero branch \
(poles u = theta_k - I s_k - I n, n >= 0) and the positive branch \
(poles u = theta_k - I s_k + I n, n >= 1), split as \
\
  grid sum  (n = 0..nCut-1 / n = 1..nCut  via bilinearResidues) \
+ regularized tail  (n = nCut..Inf / n = nCut+1..Inf  via bilinearResiduesAsymptotic) \
\
where nCut = Min[nshiftA, nshiftB]. \
\
Tail sums are evaluated entry-wise by expanding each 2x2 tail matrix as \
a sum of terms c * Exp[I phi n] * n^delta and summing each term via \
Sum[Exp[I n phi] n^delta, {n, m, Infinity}] (Mathematica evaluates this \
closed-form via LerchPhi / PolyLog as analytic continuation). \
\
At zero effective phase, delta != -1 uses HurwitzZeta[-delta,m].  The harmonic \
delta = -1 term has an additive-constant ambiguity.  BSolver chooses the finite \
part -PolyGamma[0,m] for numerical diagnostics but returns it wrapped as \
FromHarmonicTail[assoc].  assoc[\"Contribution\"] is that chosen finite part and \
assoc[\"AnomalyCoefficient\"] multiplies an arbitrary scheme constant C. \
Thus the general value is Contribution + C*AnomalyCoefficient. \
\
Returns a 2x2 matrix with ordinary terms numerical and exceptional pole or \
harmonic-tail contributions explicitly marked.  Both solA and solB must belong to the same \
BaxterChain.  The unnormalized result is cached using both solution parameter \
hashes and all structural options.  paulNormalization is applied only as a \
final scalar and is deliberately excluded from the cache key.\n\
\n\
Option \"Method\" -> \"Cpp\" (default) | \"LerchPhi\": \"Cpp\" computes every tower sum \
of the pair in baxter_solver mode 9 (recursion towers to \"TowerLength\" -> 8000 terms, \
\"FitOrder\" -> 14 asymptotic coefficients fitted from the sequence, \"SBPDepth\" -> 14 \
summation-by-parts steps for the Abel/zeta continuation of the tail; Euler-Maclaurin \
Hurwitz zeta at zero phase with the same FromHarmonicTail markers); it needs a non-zero \
real twist and no shifts, otherwise \"LerchPhi\" (the original symbolic tail) is used.\n\
\n\
Option \"ErrorEstimate\" -> True : returns an Association \
<| \"Value\" -> marked 2x2 matrix, \"Error\" -> max |Value - Value_at_nCut'|, \"nCut\" -> nCut |> \
where the error is estimated by re-evaluating at a reduced cutoff \
nCut' = max(nCut - nCut/10, 5).\n\
\n\
TWO CHAINS.  solA and solB may live on different chains (B not longer than A) as \
long as every site in \"measureAt\" -- the contracted sites -- has the same theta \
and spin in both.  This is the HHL situation: the spectator sites are free.  A \
state has residues only on the towers of the sites it owns.  \"poleChain\" -> \
\"A\" (default) | \"B\" says whose site the pole site k is; a pole site outside \
measureAt is allowed (a spectator tower, where only q-poles contribute).\n\
\n\
VALUE SUMS.  \"poles\" -> \"valuesOrdinary\" returns the plain sum (no residue) of \
mu u^r qA qB over the ordinary lower lattice theta_k - I s_k - I n, n >= 0; \
\"valuesShadow\" the same over the shadow lower lattice theta_k + I s_k - I n, \
n >= 1.  They are the regular chirality of a tower whose pole sits in the other \
chirality.  The q^down entering must be regular on the lattice.\n\
Both extensions use the C++ backend only (zero shifts, non-zero real twist).";

bilinearProductSplit::usage =
  "DEPRECATED.  Use bilinearProduct[solA, solB, k, \"poles\" -> \"down\" | \"up\" \
| \"sum\" | \"difference\"] instead, calling it once per half-plane. \
\
bilinearProductSplit only ever exposes the default pairing: it ignores \
\"measure\", \"qs\", \"insertion\", \"shifts\", \"measureAt\" and \
\"paulNormalization\", so it silently computes a DIFFERENT object than a \
bilinearProduct call that sets any of them (e.g. \"measureAt\"->{1}).  It is \
kept only so older notebooks keep running; it will be removed. \
\
bilinearProductSplit[solA, solB, k] computes the two half-plane contributions \
to the zeta-regularized bilinear pairing <q^{A,down}, q^{B,up}>_{down,k} separately. \
\
Returns <| \"LHP\" -> lhpMatrix, \"UHP\" -> uhpMatrix |> where \
  LHP sums the negative branch: poles u = theta_k - I s_k - I n, n >= 0 \
  UHP sums the positive branch: poles u = theta_k - I s_k + I n, n >= 1 \
\
Each is a 2x2 matrix. The total bilinear equals LHP + UHP. \
Uses the same grid sums, zeta-regularized tails, and FromHarmonicTail anomaly \
markers as bilinearProduct. \
\
Option \"ErrorEstimate\" -> True : returns \
<| \"LHP\" -> <|\"Value\"->.., \"Error\"->.., \"nCut\"->..|>, \
   \"UHP\" -> <|\"Value\"->.., \"Error\"->.., \"nCut\"->..|> |>.";

bilinearProductSplit::deprecated =
  "bilinearProductSplit is deprecated.  Use bilinearProduct with \
\"poles\" -> \"down\" (the LHP tower) and \"poles\" -> \"up\" (the UHP tower), \
or \"sum\"/\"difference\" for their combinations.  Unlike this function, \
bilinearProduct also honours \"measure\", \"qs\", \"insertion\", \"shifts\", \
\"measureAt\" and \"paulNormalization\", which are silently fixed at their \
defaults here — results therefore disagree with any bilinearProduct call that \
sets them.  This message is shown once per session; Off[bilinearProductSplit::deprecated] \
silences it.";

(* ---- per-method information strings (shown by ?sol[\"Method\"]) ---- *)

BaxterSolution::qdown =
  "sol[\"QDown\"][u]  —  downshift grid seeded from the upper half-plane.\n\
This is the UPPER-half-plane ANALYTIC solution, the paper's q^down: the arrow names\n\
the direction of continuation, not the half-plane.  Its poles are at\n\
theta_a + I s_a - I m, m >= 1, i.e. BELOW the real axis.\n\
Returns a 2 x (nshift+1) matrix:\n\
  result[[qi, n]]  =  q_qi( u + I*(n-1) ),   qi = 1 or 2,   n = 1 .. nshift+1\n\
So result[[1, 1]] = q1(u),  result[[2, 1]] = q2(u) (the base-point values).\n\
result[[All, 1]] extracts {q1(u), q2(u)}.";

BaxterSolution::qup =
  "sol[\"QUp\"][u]  —  upshift grid seeded from the lower half-plane.\n\
This is the LOWER-half-plane ANALYTIC solution, the paper's q^up.  Its poles are at\n\
theta_a + I(1-s_a) + I m, m >= 0, i.e. ABOVE the real axis.\n\
Returns a 2 x (nshift+1) matrix:\n\
  result[[qi, n]]  =  q_qi( u - I*(n-1) ),   qi = 1 or 2,   n = 1 .. nshift+1\n\
So result[[1, 1]] = q1(u),  result[[2, 1]] = q2(u) (the base-point values).\n\
result[[All, 1]] extracts {q1(u), q2(u)}.\n\
Note: q^up and q^down are the SAME q-functions but computed from opposite directions;\n\
they are related by q^up(u) = Omega(u) . q^down(u).";

BaxterSolution::dqdown =
  "sol[\"DQDown\"][u]  —  downshift grid + u-derivative.\n\
Returns {qGrid, qGrid, dqGrid, dqGrid} = {q1grid, q2grid, dq1grid, dq2grid},\n\
each a list of length nshift+1.  Index [n] gives the value at u + I*(n-1).";

BaxterSolution::residuesdown =
  "sol[\"ResiduesDown\"]  —  residues of q^down at its lower-half-plane poles.\n\
Returns {residues, tails}  (both lazily cached).\n\
\n\
residues[[a, m, qi]]\n\
  a   = site index,  a = 1..J\n\
  m   = Matsubara level,  m = 1..nshift  (first LHP pole = m=1)\n\
  qi  = q-function index,  qi = 1 or 2\n\
  value = Res_{u = theta_a + I*s_a - I*m}  q_qi^down(u)\n\
\n\
tails[[a]]  =  Function[m, ...]  giving the 2-vector residue for m > nshift via the\n\
large-u asymptotic expansion (symbolic in m, same Matsubara convention).\n\
\n\
Quick index guide:\n\
  residues[[a, 1, qi]]   — first LHP pole at theta_a + I*s_a - I      (m=1)\n\
  residues[[a, 2, qi]]   — second LHP pole at theta_a + I*s_a - 2I    (m=2)\n\
  residues[[a, m, qi]]   — pole at theta_a + I*s_a - I*m";

BaxterSolution::residuesup =
  "sol[\"ResiduesUp\"]  —  residues of q^up at its upper-half-plane poles.\n\
Returns {residues, tails}  (both lazily cached).\n\
\n\
residues[[a, m+1, qi]]\n\
  a   = site index,  a = 1..J\n\
  m   = Matsubara level,  m = 0(1-s_a) + I*m}  q_qi^up(u)\n\
\n\
Pole origin: Omega(u) has poles at theta_a+I*(1-s_a).  q^up = Omega.q^down\n\
inherits those poles. For half-integer s_a=1/2, theta_a+I*s_a = theta_a+I*(1-s_a),\n\
but for generic s_a these differ!\n\
\n\
tails[[a]]  =  Function[m, ...]  for m > nshift (same Matsubara convention).\n\
\n\
Quick index guide:\n\
  residues[[a, 1, qi]]   — in-strip pole at theta_a + I*(1-s_a)          (m=0)\n\
  residues[[a, 2, qi]]   — first UHP pole at theta_a + I*(1-s_a) + I     (m=1)\n\
  residues[[a, m+1, qi]] — pole at theta_a + I*(1-s_a)
tails[[a]]  =  Function[m, ...]  for m > nshift (same Matsubara convention).\n\
\n\
Quick index guide:\n\
  residues[[a, 1, qi]]   — in-strip pole at theta_a + I*(1-s_a)          (m=0)\n\
  residues[[a, 2, qi]]   — first UHP pole at theta_a + I*(1-s_a) + I     (m=1)\n\
  residues[[a, m+1, qi]] — pole at theta_a + I*(1-s_a) + I*m";

BaxterSolution::omegaresidues =
  "sol[\"OmegaResidues\"]  —  residue matrices of Omega and Omega^{-1}.\n\
Returns {omRes, omResInv}.\n\
\n\
omRes[[a]]     = 2x2 matrix  Res_{u = theta_a + I*(1-s_a)}  Omega(u)\n\
omResInv[[a]]  = 2x2 matrix  Res_{u = theta_a + I*s_a}      Omega^{-1}(u)\n\
  a = site index, a = 1..J";

BaxterSolution::omega =
  "sol[\"Omega\"]  —  fitted i-periodic connection matrix Function[u, ...].\n\
Returns the 2x2 matrix Omega(u) as a pure function.  Poles at theta_a + I*(1-s_a).\n\
Relation: q^up(u) = Omega(u) . q^down(u).";

BaxterSolution::omegainv =
  "sol[\"OmegaInv\"]  —  fitted i-periodic inverse connection matrix Function[u, ...].\n\
Returns Omega^{-1}(u) as a pure function.  Poles at theta_a + I*s_a (zeros of det Omega).\n\
Relation: q^down(u) = OmegaInv(u) . q^up(u).";

J2UntwistedQSeed::usage =
  "J2UntwistedQSeed[u, h] is the exact seed solution of the untwisted J=2 fishnet \
Baxter equation (s_a=1/4, theta_a=0, t = 2u^2 - 3/8 + h - h^2), \
q_seed(u) = I Gamma(-I u+3/4)/Gamma(-I u+1/4) 3F2(I u+3/4, 1-h, h; 3/2, 1; 1) \
(arXiv:2512.22996 Sec. 4 and App. ExactJ2, eq. FUHP), continued to the lower \
half plane with the paper's eq. FLHP.  It has simple zeros on the ordinary lower \
tower u = -I/4 - I n and double poles on the shadow tower u = -3I/4 - I n, n >= 0. \
Evaluate with an inexact u (N[u, digits]).";

J2UntwistedQExact::usage =
  "J2UntwistedQExact[u, h] returns {{q1Down, q2Down}, {q1Up, q2Up}}, the four \
unit-leading solutions q_i^down ~ u^{+-(h-1/2)} (UHP-analytic) and q_i^up (LHP-analytic) \
of the untwisted J=2 fishnet chain in closed form, in the normalisation of \
sol[\"QDown\"] and sol[\"QUp\"] (the paper's q_i^down verbatim; the package's \
q_i^up equals -I times the displayed paper formula, see the source comment).";

J2UntwistedTowerExact::usage =
  "J2UntwistedTowerExact[n, h] returns {{q1Down, q2Down}, {q1Up, q2Up}} at the \
ordinary lower tower point x_n = -I/4 - I n of the untwisted J=2 fishnet chain, \
where q_seed vanishes and tanh(pi(u-3I/4)) vanishes, so that \
q_i^down(x_n) = p_i^down (-Sin[Pi h]/Pi) q_seed'(x_n) with \
q_seed'(x_n) = Gamma(1/2-n) (-1)^n n! (-Cos[Pi h]/(2h-1)) 3F2(-n, h, 1-h; 1/2, 1; 1), \
a terminating hypergeometric.  Collinearity q1/q2 = p1/p2 on the tower is manifest.";

J2UntwistedOmegaExact::usage =
  "J2UntwistedOmegaExact[u, h] is the exact I-periodic connection matrix of the \
untwisted J=2 fishnet chain, q^up = Omega . q^down (arXiv:2512.22996 App. ExactJ2).";

J2UntwistedCExact::usage =
  "J2UntwistedCExact[h, hDot] is the exact gluing constant c of Gamma = diag(1,c) for the \
untwisted J=2 fishnet chain, c = 2^(4-4h-4hDot) Sin[Pi h]/Sin[Pi hDot] \
Gamma[h] Gamma[hDot]/(Gamma[1-h] Gamma[1-hDot]) (arXiv:2512.22996 Sec. 4); \
J2UntwistedXi4Exact[h, hDot] = (1+S-Delta)(-1+S+Delta)/4 with S = hDot-h, Delta = h+hDot \
is the exact coupling xi^4, equal to -(h-1/2)^2 at S = 0.";

J2UntwistedXi4Exact::usage = J2UntwistedCExact::usage;

Begin["`Private`"];

BaxterSolverPath =
  FileNameJoin[{DirectoryName[$InputFileName], "cpp", "baxter_solver"}];

WaveFunctionSolverPath =
  FileNameJoin[{DirectoryName[$InputFileName], "cpp", "wavefun_solver"}];

J3WaveFunctionSolverPath =
  FileNameJoin[{DirectoryName[$InputFileName], "cpp", "wavefun_j3_solver"}];

J3TwistWaveFunctionSolverPath =
  FileNameJoin[{DirectoryName[$InputFileName], "cpp", "wavefun_j3twist_solver"}];

(* ---------- internal state ---------- *)

$bJ = None;
$bThetas = {};
$bSpins = {};
$bM = None;
$bC1 = {};
$bC2 = {};

checkChain[] := If[$bJ === None,
  Message[BSolver2D::nochain]; Abort[]];

BaxterSetChain[J_Integer, thetas_List, spins_List] :=
Module[{M},
  If[Length[thetas] =!= J,
    Message[BaxterSetChain::blen, "thetas", Length[thetas], J]; Return[$Failed]];
  If[Length[spins] =!= J,
    Message[BaxterSetChain::blen, "spins", Length[spins], J]; Return[$Failed]];
  M = 4 Total[spins] - J;
  $bJ = J; $bThetas = thetas; $bSpins = spins; $bM = M;
  $bC1 = {}; $bC2 = {};
  <|"J" -> J, "M" -> M, "thetas" -> thetas, "spins" -> spins|>
];

(* ---------- number formatting ---------- *)

realToDecimal[x_, nd_] :=
  Module[{xn, digits, exp, sign, dstr},
    xn = N[x, nd + 5];
    If[xn == 0, Return["0.0"]];
    sign = If[xn < 0, "-", ""];
    xn = Abs[xn];
    {digits, exp} = RealDigits[xn, 10, nd];
    digits = digits /. Indeterminate -> 0;  (* machine-precision input has unknown digits — pad with 0 *)
    dstr = StringJoin[ToString /@ digits];
    If[exp >= nd,
      dstr = dstr <> StringJoin[ConstantArray["0", exp - nd]] <> ".0",
      If[exp > 0,
        dstr = StringInsert[dstr, ".", exp + 1],
        dstr = "0." <> StringJoin[ConstantArray["0", -exp]] <> dstr
      ]
    ];
    sign <> dstr
  ];

fmtComplex[z_, nd_] :=
  realToDecimal[Re[N[z, nd + 5]], nd] <> " " <>
  realToDecimal[Im[N[z, nd + 5]], nd];

(* ---------- output parsing ---------- *)

parseReal[s_String] :=
  Module[{trimmed = StringTrim[s], v, nDig},
    If[trimmed == "" || trimmed == "0" || trimmed == "0.0", Return[0]];
    nDig = StringCount[trimmed, DigitCharacter];
    If[nDig < 2, nDig = 16];
    v = Quiet[ToExpression[trimmed <> "`" <> ToString[nDig]]];
    If[NumberQ[v], v, 0]
  ];

parseComplexLine[line_String] :=
  Module[{parts = StringSplit[line]},
    If[Length[parts] >= 2,
      parseReal[parts[[1]]] + I parseReal[parts[[2]]],
      parseReal[parts[[1]]]]];

(* ---------- common C++ runner ---------- *)

runSolver[input_String] :=
  Module[{exe = BaxterSolverPath, output},
    If[!FileExistsQ[exe], Message[BaxterSolve::noexe, exe]; Return[$Failed]];
    output = RunProcess[{exe}, "StandardOutput", input];
    If[output === $Failed || !StringQ[output] || StringLength[output] == 0,
      Message[BaxterSolve::fail]; Return[$Failed]];
    Select[StringSplit[output, "\n"], StringLength[#] > 0 &]
  ];

J2WaveFunctionData::noexe = "Coordinate-space executable not found at `1`. Build it with make -C cpp wavefun_solver or set BSolver2D`WaveFunctionSolverPath.";
J2WaveFunctionData::fail = "wavefun_solver failed (exit code `1`): `2`";
J2WaveFunctionData::lines = "Expected `1` output lines from wavefun_solver but received `2`.";

runWaveFunctionSolver[input_String] := Module[{exe = WaveFunctionSolverPath, proc, lines},
  If[!FileExistsQ[exe], Message[J2WaveFunctionData::noexe, exe]; Return[$Failed]];
  proc = RunProcess[{exe}, All, input];
  If[!AssociationQ[proc] || Lookup[proc, "ExitCode", 1] =!= 0,
    Message[J2WaveFunctionData::fail, Lookup[proc, "ExitCode", Missing[]], StringTrim[Lookup[proc, "StandardError", ""]]];
    Return[$Failed]
  ];
  lines = Select[StringSplit[Lookup[proc, "StandardOutput", ""], "\n"], StringLength[StringTrim[#]] > 0 &];
  If[lines === {}, Message[J2WaveFunctionData::fail, 0, "empty standard output"]; Return[$Failed]];
  lines
];

J3WaveFunctionData::noexe = "Untwisted J=3 coordinate-space executable not found at `1`. Build it with make -C cpp wavefun_j3_solver or set BSolver2D`J3WaveFunctionSolverPath.";
J3WaveFunctionData::fail = "wavefun_j3_solver failed (exit code `1`): `2`";
J3WaveFunctionData::lines = "Expected `1` output lines from wavefun_j3_solver but received `2`.";

runJ3WaveFunctionSolver[input_String] := Module[{exe = J3WaveFunctionSolverPath, proc, lines},
  If[!FileExistsQ[exe], Message[J3WaveFunctionData::noexe, exe]; Return[$Failed]];
  proc = RunProcess[{exe}, All, input];
  If[!AssociationQ[proc] || Lookup[proc, "ExitCode", 1] =!= 0,
    Message[J3WaveFunctionData::fail, Lookup[proc, "ExitCode", Missing[]],
      StringTrim[Lookup[proc, "StandardError", ""]]];
    Return[$Failed]
  ];
  lines = Select[StringSplit[Lookup[proc, "StandardOutput", ""], "\n"],
    StringLength[StringTrim[#]] > 0 &];
  If[lines === {}, Message[J3WaveFunctionData::fail, 0, "empty standard output"];
    Return[$Failed]];
  lines
];

J2WaveFunctionData::spin = "The \"Spin\" option must be an integer; received `1`.";
J2WaveFunctionData::chain = "\"Thetas\" and \"Spins\" must each be a list of two values (J = 2).";

(* header: Ndig J maxN nshift mode / phi / h / thetas / spins / spinS *)
waveFunctionInputHeader[mode_Integer, maxTerms_Integer, nDig_Integer, phi_, h_,
                        spinS_Integer, thetas_List, spins_List] :=
  StringRiffle[
    Join[
      {StringRiffle[ToString /@ {nDig, 2, maxTerms, 0, mode}, " "], fmtComplex[phi, nDig], fmtComplex[h, nDig]},
      fmtComplex[#, nDig] & /@ thetas,
      fmtComplex[#, nDig] & /@ spins,
      {ToString[spinS]}
    ],
    "\n"
  ] <> "\n";

(* Same wire format as the J=2 backend, with the chain length made explicit. *)
j3WaveFunctionInputHeader[mode_Integer, maxTerms_Integer, nDig_Integer, phi_, h_,
                          spinS_Integer, thetas_List, spins_List] :=
  StringRiffle[
    Join[
      {StringRiffle[ToString /@ {nDig, 3, maxTerms, 0, mode}, " "],
       fmtComplex[phi, nDig], fmtComplex[h, nDig]},
      fmtComplex[#, nDig] & /@ thetas,
      fmtComplex[#, nDig] & /@ spins,
      {ToString[spinS]}
    ],
    "\n"
  ] <> "\n";

(* chain data shared by all four functions *)
waveFunctionChain[opts_List] :=
  {OptionValue[J2WaveFunctionData, opts, "Thetas"],
   OptionValue[J2WaveFunctionData, opts, "Spins"]};
waveFunctionCheckChain[thetas_, spins_] :=
  Which[
    Length[thetas] =!= 2 || Length[spins] =!= 2,
      Message[J2WaveFunctionData::chain]; False,
    True, True];

(* The TRANSFER-MATRIX constants a0 = aFree[[1]], a0Dot = aFreeDot[[1]] (NOT
   the gluing constant of Gamma) are always passed as the pair (a0, a0Dot);
   a bare a0 means a0Dot = a0.  That is the exact answer only for the
   extra-symmetric chains (theta = 0 with s_1 = s_2) at spin 0; in general it
   is just a seed.  The quantiser imposes no relation between them: all four
   real components of (a0, a0Dot) are free unknowns, and whatever reality
   holds on a given chain (a0Dot = a0 real, or a0Dot = Conjugate[a0] with a0
   complex once s_1 != s_2, or two unrelated complex numbers) comes out of
   the solve, not into it. *)
waveFunctionConstants[c_] := Which[
  ListQ[c] && Length[c] === 2, {c[[1]], c[[2]]},
  ListQ[c] && Length[c] === 1, {First[c], First[c]},
  True, {c, c}];
waveFunctionPair[c_, nDig_] := With[{cc = waveFunctionConstants[c]},
  fmtComplex[cc[[1]], nDig] <> "\n" <> fmtComplex[cc[[2]], nDig] <> "\n"];

waveFunctionCheckSpin[s_] :=
  If[IntegerQ[s], True, Message[J2WaveFunctionData::spin, s]; False];

Options[J2WaveFunctionData] = {"Spin" -> 0, "Thetas" -> {0, 0}, "Spins" -> {1/4, 1/4},
   "MaxTerms" -> 350, "WorkingPrecision" -> 50};
J2WaveFunctionData[c_, phi_: 7/10, h_: 3/5, OptionsPattern[]] := Module[
  {n = OptionValue["MaxTerms"], nd = OptionValue["WorkingPrecision"],
   sp = OptionValue["Spin"], th = OptionValue["Thetas"], sa = OptionValue["Spins"],
   cc, lines, vals, conn, resKeys, res, rel},
  If[!waveFunctionCheckSpin[sp] || !waveFunctionCheckChain[th, sa], Return[$Failed]];
  cc = waveFunctionConstants[c];
  lines = runWaveFunctionSolver[
    waveFunctionInputHeader[0, n, nd, phi, h, sp, th, sa] <> waveFunctionPair[c, nd]];
  If[lines === $Failed, Return[$Failed]];
  If[Length[lines] =!= 37, Message[J2WaveFunctionData::lines, 37, Length[lines]]; Return[$Failed]];
  vals = parseComplexLine /@ lines;
  (* 12 holomorphic connections, 12 antiholomorphic, r, 6 residuals, 6 relative *)
  conn = Partition[Partition[vals[[1 ;; 24]], 2], 2];
  resKeys = {"twist01", "twist10", "plus01", "plus10", "minus01", "minus10"};
  res = AssociationThread[resKeys, vals[[26 ;; 31]]];
  rel = AssociationThread[resKeys, Re /@ vals[[32 ;; 37]]];
  <|
    "TwistConnection" -> conn[[1]], "PlusOneConnection" -> conn[[2]],
    "MinusOneConnection" -> conn[[3]],
    "TwistConnectionDot" -> conn[[4]], "PlusOneConnectionDot" -> conn[[5]],
    "MinusOneConnectionDot" -> conn[[6]],
    "r" -> vals[[25]], "Residuals" -> res, "RelativeResiduals" -> rel,
    (* spin-0 aliases *)
    "KPlus" -> res["plus01"], "KMinus" -> res["minus01"],
    "RelativeKPlus" -> rel["plus01"],
    "a" -> cc[[1]], "aDot" -> cc[[2]], "hDot" -> h + sp,
    (* deprecated aliases, kept so older notebooks keep working *)
    "c" -> cc[[1]], "cbar" -> cc[[2]], "phi" -> phi, "h" -> h,
    "hbar" -> h + sp, "Spin" -> sp, "Thetas" -> th, "Spins" -> sa
  |>
];

Options[J2WaveFunctionQuantize] = {"Spin" -> 0, "Thetas" -> {0, 0}, "Spins" -> {1/4, 1/4},
   "MaxTerms" -> 350, "WorkingPrecision" -> 50,
   "MaxIterations" -> 30, "TargetPrecision" -> 40, "FiniteDiffExponent" -> Automatic};
J2WaveFunctionQuantize[c0_, phi_: 7/10, h_: 3/5, OptionsPattern[]] := Module[
  {n = OptionValue["MaxTerms"], nd = OptionValue["WorkingPrecision"],
   mi = OptionValue["MaxIterations"], tp = OptionValue["TargetPrecision"],
   sp = OptionValue["Spin"], fd = OptionValue["FiniteDiffExponent"],
   th = OptionValue["Thetas"], sa = OptionValue["Spins"], lines},
  If[!waveFunctionCheckSpin[sp] || !waveFunctionCheckChain[th, sa], Return[$Failed]];
  If[fd === Automatic, fd = Floor[nd/2]];
  lines = runWaveFunctionSolver[
    waveFunctionInputHeader[1, n, nd, phi, h, sp, th, sa] <> waveFunctionPair[c0, nd] <>
      StringRiffle[ToString /@ {mi, tp, fd}, " "] <> "\n"
  ];
  If[lines === $Failed, Return[$Failed]];
  If[Length[lines] =!= 5, Message[J2WaveFunctionData::lines, 5, Length[lines]]; Return[$Failed]];
  <|"Iterations" -> Round[parseReal[lines[[1]]]],
    "a" -> parseComplexLine[lines[[2]]], "aDot" -> parseComplexLine[lines[[3]]],
    "hDot" -> h + sp,
    (* deprecated aliases, kept so older notebooks keep working *)
    "c" -> parseComplexLine[lines[[2]]], "cbar" -> parseComplexLine[lines[[3]]],
    "Residual" -> Re[parseComplexLine[lines[[4]]]], "r" -> parseComplexLine[lines[[5]]],
    "phi" -> phi, "h" -> h, "hbar" -> h + sp, "Spin" -> sp,
    "Thetas" -> th, "Spins" -> sa|>
];

Options[J2WaveFunctionG] = Options[J2WaveFunctionData];
J2WaveFunctionG[points_List, c_, phi_: 7/10, h_: 3/5, OptionsPattern[]] := Module[
  {n = OptionValue["MaxTerms"], nd = OptionValue["WorkingPrecision"],
   sp = OptionValue["Spin"], th = OptionValue["Thetas"], sa = OptionValue["Spins"],
   lines, vals, input},
  If[!waveFunctionCheckSpin[sp] || !waveFunctionCheckChain[th, sa], Return[$Failed]];
  input = waveFunctionInputHeader[2, n, nd, phi, h, sp, th, sa] <> waveFunctionPair[c, nd] <>
    ToString[Length[points]] <> "\n" <> StringRiffle[fmtComplex[#, nd] & /@ points, "\n"] <> "\n";
  lines = runWaveFunctionSolver[input];
  If[lines === $Failed, Return[$Failed]];
  If[Length[lines] =!= Length[points], Message[J2WaveFunctionData::lines, Length[points], Length[lines]]; Return[$Failed]];
  vals = parseComplexLine /@ lines;
  vals
];

Options[J2WaveFunctionBasis] = Options[J2WaveFunctionData];
J2WaveFunctionBasis[points_List, c_, phi_: 7/10, h_: 3/5, OptionsPattern[]] := Module[
  {n = OptionValue["MaxTerms"], nd = OptionValue["WorkingPrecision"],
   sp = OptionValue["Spin"], th = OptionValue["Thetas"], sa = OptionValue["Spins"],
   lines, vals, input},
  If[!waveFunctionCheckSpin[sp] || !waveFunctionCheckChain[th, sa], Return[$Failed]];
  input = waveFunctionInputHeader[3, n, nd, phi, h, sp, th, sa] <> waveFunctionPair[c, nd] <>
    ToString[Length[points]] <> "\n" <> StringRiffle[fmtComplex[#, nd] & /@ points, "\n"] <> "\n";
  lines = runWaveFunctionSolver[input];
  If[lines === $Failed, Return[$Failed]];
  If[Length[lines] =!= 12 Length[points], Message[J2WaveFunctionData::lines, 12 Length[points], Length[lines]]; Return[$Failed]];
  vals = Partition[parseComplexLine /@ lines, 12];
  MapThread[<|"w" -> #1,
     "f" -> #2[[1 ;; 2]], "fPrime" -> #2[[3 ;; 4]], "fDoublePrime" -> #2[[5 ;; 6]],
     "g" -> #2[[7 ;; 8]], "gPrime" -> #2[[9 ;; 10]], "gDoublePrime" -> #2[[11 ;; 12]]|> &,
   {points, vals}]
];

(* ---------- untwisted J=3 coordinate wavefunction backend ------------- *)

bsolJ3WaveNormalization[id_] := Lookup[$bsolStore[id], "waveNormalization", 1];

bsolJ3WaveHeader[id_, mode_Integer, n_Integer, nd_Integer] := Module[{st = $bsolStore[id]},
  j3WaveFunctionInputHeader[mode, n, nd, st["phi"], st["h"],
    Lookup[st, "spin", 0], st["chain"]["thetas"], st["chain"]["spins"]]];

bsolJ3WaveData[id_] := Module[
  {st = $bsolStore[id], n, nd, cc, lines, vals, keys, res, rel, x, xDot,
   coeff, norm},
  n = Lookup[st, "waveTerms", 350];
  nd = Lookup[st, "waveDigits", Max[st["Ndig"], 40]];
  cc = {First[st["aFree"]], BaxterSolutionObj[id]["aDot"]};
  lines = runJ3WaveFunctionSolver[
    bsolJ3WaveHeader[id, 0, n, nd] <> waveFunctionPair[cc, nd]];
  If[lines === $Failed, Return[$Failed]];
  If[Length[lines] =!= 33,
    Message[J3WaveFunctionData::lines, 33, Length[lines]]; Return[$Failed]];
  vals = parseComplexLine /@ lines;
  x = Partition[vals[[1 ;; 9]], 3];
  xDot = Partition[vals[[10 ;; 18]], 3];
  norm = bsolJ3WaveNormalization[id];
  coeff = norm vals[[19 ;; 21]];
  keys = {"01", "02", "10", "12", "20", "21"};
  res = AssociationThread[keys, norm vals[[22 ;; 27]]];
  rel = AssociationThread[keys, vals[[28 ;; 33]]];
  <|"ZeroConnection" -> IdentityMatrix[3], "OneConnection" -> x,
    "ZeroConnectionDot" -> IdentityMatrix[3], "OneConnectionDot" -> xDot,
    "PairingCoefficients" -> coeff, "PairingMatrix" -> DiagonalMatrix[coeff],
    "C" -> DiagonalMatrix[coeff], "Residuals" -> res,
    "RelativeResiduals" -> rel,
    "a" -> cc[[1]], "aDot" -> cc[[2]], "h" -> st["h"],
    "hDot" -> st["h"] + Lookup[st, "spin", 0], "phi" -> st["phi"],
    "Spin" -> Lookup[st, "spin", 0], "Thetas" -> st["chain"]["thetas"],
    "Spins" -> st["chain"]["spins"], "Remainder" -> "SymmetricG",
    "Normalization" -> norm,
    "NormalizationConvention" -> "H(0,0)=C00=Normalization in the z1=z2 channel"|>
];

bsolJ3WaveG[id_, points_List] := Module[
  {st = $bsolStore[id], n, nd, cc, input, lines},
  n = Lookup[st, "waveTerms", 350];
  nd = Lookup[st, "waveDigits", Max[st["Ndig"], 40]];
  cc = {First[st["aFree"]], BaxterSolutionObj[id]["aDot"]};
  input = bsolJ3WaveHeader[id, 2, n, nd] <> waveFunctionPair[cc, nd] <>
    ToString[Length[points]] <> "\n" <>
    StringRiffle[fmtComplex[#, nd] & /@ points, "\n"] <> "\n";
  lines = runJ3WaveFunctionSolver[input];
  If[lines === $Failed, Return[$Failed]];
  If[Length[lines] =!= Length[points],
    Message[J3WaveFunctionData::lines, Length[points], Length[lines]]; Return[$Failed]];
  bsolJ3WaveNormalization[id] (parseComplexLine /@ lines)
];

bsolJ3WaveBasis[id_, points_List] := Module[
  {st = $bsolStore[id], n, nd, cc, input, lines, vals},
  n = Lookup[st, "waveTerms", 350];
  nd = Lookup[st, "waveDigits", Max[st["Ndig"], 40]];
  cc = {First[st["aFree"]], BaxterSolutionObj[id]["aDot"]};
  input = bsolJ3WaveHeader[id, 3, n, nd] <> waveFunctionPair[cc, nd] <>
    ToString[Length[points]] <> "\n" <>
    StringRiffle[fmtComplex[#, nd] & /@ points, "\n"] <> "\n";
  lines = runJ3WaveFunctionSolver[input];
  If[lines === $Failed, Return[$Failed]];
  If[Length[lines] =!= 18 Length[points],
    Message[J3WaveFunctionData::lines, 18 Length[points], Length[lines]]; Return[$Failed]];
  vals = Partition[parseComplexLine /@ lines, 18];
  MapThread[
    <|"x" -> #1, "w" -> #1,
      "f" -> #2[[1 ;; 3]], "fPrime" -> #2[[4 ;; 6]],
      "fDoublePrime" -> #2[[7 ;; 9]],
      "g" -> #2[[10 ;; 12]], "gPrime" -> #2[[13 ;; 15]],
      "gDoublePrime" -> #2[[16 ;; 18]]|> &,
    {points, vals}]
];

bsolJ3WaveQuantize[id_, seed_, opts___Rule] := Module[
  {st = $bsolStore[id], assoc = Association[opts], n, nd, mi, tp, fd,
   input, lines, coeff, norm},
  n = Lookup[assoc, "MaxTerms", Lookup[st, "waveTerms", 350]];
  nd = Lookup[assoc, "WorkingPrecision", Lookup[st, "waveDigits", Max[st["Ndig"], 40]]];
  mi = Lookup[assoc, "MaxIterations", 30];
  tp = Lookup[assoc, "TargetPrecision", 40];
  fd = Lookup[assoc, "FiniteDiffExponent", Automatic];
  If[fd === Automatic, fd = Floor[nd/2]];
  input = bsolJ3WaveHeader[id, 1, n, nd] <> waveFunctionPair[seed, nd] <>
    StringRiffle[ToString /@ {mi, tp, fd}, " "] <> "\n";
  lines = runJ3WaveFunctionSolver[input];
  If[lines === $Failed, Return[$Failed]];
  If[Length[lines] =!= 7,
    Message[J3WaveFunctionData::lines, 7, Length[lines]]; Return[$Failed]];
  norm = bsolJ3WaveNormalization[id];
  coeff = norm (parseComplexLine /@ lines[[5 ;; 7]]);
  <|"Iterations" -> Round[parseReal[lines[[1]]]],
    "a" -> parseComplexLine[lines[[2]]], "aDot" -> parseComplexLine[lines[[3]]],
    "hDot" -> st["h"] + Lookup[st, "spin", 0],
    "Residual" -> Re[parseComplexLine[lines[[4]]]],
    "PairingCoefficients" -> coeff, "PairingMatrix" -> DiagonalMatrix[coeff],
    "C" -> DiagonalMatrix[coeff], "phi" -> st["phi"], "h" -> st["h"],
    "Spin" -> Lookup[st, "spin", 0], "Thetas" -> st["chain"]["thetas"],
    "Spins" -> st["chain"]["spins"], "Normalization" -> norm,
    "NormalizationConvention" -> "H(0,0)=C00=Normalization in the z1=z2 channel"|>
];

(* ---------- twisted J=3 coordinate wavefunction backend ----------------
   wavefun_j3twist_solver.  At nonzero twist the surviving symmetry is only
   the dilatation, so X = z3^d F(y1,y2) with y_a = z_a/z_3 and
   d = -h - Sum[s_a]; the transfer-matrix eigenvalue equation splits into the
   u^1 and u^0 operators, a holonomic system of RANK 6 in two variables with
   two free charges a0, a1.  Single-valuedness of
       Psi = z3^d Conjugate[z3]^dDot Sum_ij C_ij f_i(y) Conjugate[gHat_j(y)]
   is  M_gamma . C . MHat_gamma^dagger == C  for every loop gamma, and by the
   Zariski--Lefschetz theorem the lassos of a generic line generate pi_1 of
   the complement of the nine-component singular divisor
       z_a = 0,  z_a = z_b,  z_a = lam^2 z_b   (a < b).
   ---------------------------------------------------------------------- *)

J3TwistWaveFunctionData::noexe = "Twisted J=3 coordinate-space executable not found at `1`. Build it with make -C cpp wavefun_j3twist_solver or set BSolver2D`J3TwistWaveFunctionSolverPath.";
J3TwistWaveFunctionData::fail = "wavefun_j3twist_solver failed (exit code `1`): `2`";
J3TwistWaveFunctionData::lines = "Expected `1` output lines from wavefun_j3twist_solver but received `2`.";
J3TwistWaveFunctionData::chain = "\"Thetas\" and \"Spins\" must each be a list of three values (J = 3).";
J3TwistWaveFunctionData::charges = "The twisted J=3 charges must be given as {a0, a1, a0Dot, a1Dot} (or {{a0,a1},{a0Dot,a1Dot}}); received `1`.";
J3TwistWaveFunctionData::twist = "The twisted J=3 wavefunction needs a nonzero twist; at phi = 0 use the untwisted backend (wavefun_j3_solver).";

J3TwistWaveFunctionG::coinc = "\"CoincidentLimit\" must be None, Automatic, or {nStop, delta0, ratio} with nStop a positive integer and 0 < ratio < 1; received `1`.";

runJ3TwistWaveFunctionSolver[input_String] :=
  Module[{exe = J3TwistWaveFunctionSolverPath, proc, lines},
    If[!FileExistsQ[exe],
      Message[J3TwistWaveFunctionData::noexe, exe]; Return[$Failed]];
    proc = RunProcess[{exe}, All, input];
    If[!AssociationQ[proc] || Lookup[proc, "ExitCode", 1] =!= 0,
      Message[J3TwistWaveFunctionData::fail, Lookup[proc, "ExitCode", Missing[]],
        StringTrim[Lookup[proc, "StandardError", ""]]];
      Return[$Failed]];
    lines = Select[StringSplit[Lookup[proc, "StandardOutput", ""], "\n"],
      StringLength[StringTrim[#]] > 0 &];
    If[lines === {},
      Message[J3TwistWaveFunctionData::fail, 0, "empty standard output"];
      Return[$Failed]];
    lines];

(* header: Ndig 3 maxN 0 mode / phi / h / thetas / spins / spinS / alpha / beta *)
j3TwistInputHeader[mode_Integer, maxTerms_Integer, nDig_Integer, phi_, h_,
                   spinS_Integer, thetas_List, spins_List, line_List] :=
  StringRiffle[
    Join[
      {StringRiffle[ToString /@ {nDig, 3, maxTerms, 0, mode}, " "],
       fmtComplex[phi, nDig], fmtComplex[h, nDig]},
      fmtComplex[#, nDig] & /@ thetas,
      fmtComplex[#, nDig] & /@ spins,
      {ToString[spinS]},
      {fmtComplex[line[[1]], nDig], fmtComplex[line[[2]], nDig]}
    ], "\n"] <> "\n";

(* {a0,a1,a0Dot,a1Dot} in any of the accepted shapes *)
j3TwistCharges[c_] := Which[
  MatchQ[c, {_?NumericQ, _?NumericQ, _?NumericQ, _?NumericQ}], c,
  MatchQ[c, {{_?NumericQ, _?NumericQ}, {_?NumericQ, _?NumericQ}}], Flatten[c],
  True, Message[J3TwistWaveFunctionData::charges, c]; $Failed];

j3TwistChargeLines[c_List, nd_] := StringJoin[(fmtComplex[#, nd] <> "\n") & /@ c];

Options[J3TwistWaveFunctionData] = {"Spin" -> 0, "Thetas" -> {0, 0, 0},
  "Spins" -> {1/4, 1/4, 1/4}, "MaxTerms" -> 40, "WorkingPrecision" -> 30,
  "Line" -> {1/3, 1/2}, "CoincidentLimit" -> None};

(* "CoincidentLimit": None (ordinary transport to the point), Automatic
   (= {10, 1/20, 1/2}), or {nStop, delta0, ratio}.  Needed whenever the target
   lies ON a singular divisor in central/diagonal coordinates, where
   the chart radius vanishes; the value is then obtained by one ray transport
   with nStop stops and Neville extrapolation.  See mode 4 of the backend. *)
j3TwistCoincidentSpec[opts_List] := Module[{v},
  v = OptionValue[J3TwistWaveFunctionData, opts, "CoincidentLimit"];
  Which[
    v === None || v === False, None,
    v === Automatic || v === True, {10, 1/20, 1/2},
    MatchQ[v, {_Integer?Positive, _?NumericQ, _?NumericQ}], v,
    True, Message[J3TwistWaveFunctionG::coinc, v]; $Failed]];

j3TwistCheck[thetas_, spins_, phi_] := Which[
  Length[thetas] =!= 3 || Length[spins] =!= 3,
    Message[J3TwistWaveFunctionData::chain]; False,
  bsolZeroTwistQ[phi], Message[J3TwistWaveFunctionData::twist]; False,
  True, True];

j3TwistRun[mode_Integer, cc_List, phi_, h_, tail_String, opts_List] :=
  Module[{thetas, spins, spinS, n, nd, line},
    thetas = OptionValue[J3TwistWaveFunctionData, opts, "Thetas"];
    spins  = OptionValue[J3TwistWaveFunctionData, opts, "Spins"];
    spinS  = OptionValue[J3TwistWaveFunctionData, opts, "Spin"];
    n      = OptionValue[J3TwistWaveFunctionData, opts, "MaxTerms"];
    nd     = OptionValue[J3TwistWaveFunctionData, opts, "WorkingPrecision"];
    line   = OptionValue[J3TwistWaveFunctionData, opts, "Line"];
    If[!j3TwistCheck[thetas, spins, phi], Return[$Failed]];
    runJ3TwistWaveFunctionSolver[
      j3TwistInputHeader[mode, n, nd, phi, h, spinS, thetas, spins, line] <>
      j3TwistChargeLines[cc, nd] <> tail]];

J3TwistWaveFunctionData[c_, phi_: 7/10, h_: 3/5, opts : OptionsPattern[]] :=
  Module[{cc, lines, vals, Cmat},
    cc = j3TwistCharges[c]; If[cc === $Failed, Return[$Failed]];
    lines = j3TwistRun[0, cc, phi, h, "", {opts}];
    If[lines === $Failed, Return[$Failed]];
    If[Length[lines] =!= 46,
      Message[J3TwistWaveFunctionData::lines, 46, Length[lines]]; Return[$Failed]];
    vals = parseComplexLine /@ lines;
    Cmat = Partition[vals[[3 ;; 38]], 6];
    <|"Residual" -> Re[vals[[1]]], "RelativeResidual" -> Re[vals[[2]]],
      "C" -> Cmat, "PairingMatrix" -> Cmat,
      "PairingDiagonal" -> vals[[39 ;; 44]],
      "a" -> cc[[1 ;; 2]], "aDot" -> cc[[3 ;; 4]],
      "h" -> h, "hDot" -> h + OptionValue[J3TwistWaveFunctionData, {opts}, "Spin"],
      "phi" -> phi,
      "Thetas" -> OptionValue[J3TwistWaveFunctionData, {opts}, "Thetas"],
      "Spins" -> OptionValue[J3TwistWaveFunctionData, {opts}, "Spins"],
      "Line" -> OptionValue[J3TwistWaveFunctionData, {opts}, "Line"],
      "Rank" -> 6, "Remainder" -> "H(y1,y2)",
      "Normalization" -> 1,
      "NormalizationConvention" -> "central/diagonal H(1,1)=1",
      "RawProjectiveNormalization" -> vals[[45]],
      "NormalizationError" -> Re[vals[[46]]]|>];

Options[J3TwistWaveFunctionQuantize] = Join[Options[J3TwistWaveFunctionData],
  {"MaxIterations" -> 7, "TargetPrecision" -> 14, "FiniteDiffExponent" -> 8}];

J3TwistWaveFunctionQuantize[c_, phi_: 7/10, h_: 3/5, opts : OptionsPattern[]] :=
  Module[{cc, mi, tp, fd, lines, vals},
    cc = j3TwistCharges[c]; If[cc === $Failed, Return[$Failed]];
    mi = OptionValue[J3TwistWaveFunctionQuantize, {opts}, "MaxIterations"];
    tp = OptionValue[J3TwistWaveFunctionQuantize, {opts}, "TargetPrecision"];
    fd = OptionValue[J3TwistWaveFunctionQuantize, {opts}, "FiniteDiffExponent"];
    lines = j3TwistRun[1, cc, phi, h,
      StringRiffle[ToString /@ {mi, tp, fd}, " "] <> "\n",
      FilterRules[{opts}, Options[J3TwistWaveFunctionData]]];
    If[lines === $Failed, Return[$Failed]];
    If[Length[lines] =!= 6,
      Message[J3TwistWaveFunctionData::lines, 6, Length[lines]]; Return[$Failed]];
    vals = parseComplexLine /@ lines;
    <|"Iterations" -> Round[Re[vals[[1]]]],
      "a" -> vals[[2 ;; 3]], "aDot" -> vals[[4 ;; 5]],
      "Residual" -> Re[vals[[6]]],
      "h" -> h, "hDot" -> h + OptionValue[J3TwistWaveFunctionQuantize, {opts}, "Spin"],
      "phi" -> phi|>];

Options[J3TwistWaveFunctionG] = Options[J3TwistWaveFunctionData];

J3TwistWaveFunctionG[points_List, c_, phi_: 7/10, h_: 3/5, opts : OptionsPattern[]] :=
  Module[{cc, nd, tail, lines, spec, np, want, vals},
    cc = j3TwistCharges[c]; If[cc === $Failed, Return[$Failed]];
    nd = OptionValue[J3TwistWaveFunctionData, {opts}, "WorkingPrecision"];
    spec = j3TwistCoincidentSpec[{opts}]; If[spec === $Failed, Return[$Failed]];
    np = Length[points];
    tail = ToString[np] <> "\n" <>
      StringJoin[(fmtComplex[#[[1]], nd] <> "\n" <> fmtComplex[#[[2]], nd] <> "\n") & /@ points];
    If[spec === None,
      lines = j3TwistRun[2, cc, phi, h, tail, {opts}];
      If[lines === $Failed, Return[$Failed]];
      If[Length[lines] =!= np,
        Message[J3TwistWaveFunctionData::lines, np, Length[lines]]; Return[$Failed]];
      Return[parseComplexLine /@ lines]];
    (* coincident-limit path: mode 4 *)
    tail = ToString[spec[[1]]] <> "\n" <> fmtComplex[spec[[2]], nd] <> "\n" <>
      fmtComplex[spec[[3]], nd] <> "\n" <> tail;
    lines = j3TwistRun[4, cc, phi, h, tail, {opts}];
    If[lines === $Failed, Return[$Failed]];
    want = 2 + np (1 + spec[[1]]);
    If[Length[lines] =!= want,
      Message[J3TwistWaveFunctionData::lines, want, Length[lines]]; Return[$Failed]];
    vals = Partition[parseComplexLine /@ lines[[3 ;;]], 1 + spec[[1]]];
    (* first entry is the extrapolated value; the rest are the raw stops *)
    <|"Values" -> vals[[All, 1]], "Stops" -> vals[[All, 2 ;;]],
      "Distances" -> spec[[2]] spec[[3]]^Range[0, spec[[1]] - 1],
      "LastChange" -> Abs[vals[[All, 1]] - vals[[All, -1]]],
      "RawProjectiveNormalization" -> parseComplexLine[lines[[1]]],
      "NormalizationError" -> Re[parseComplexLine[lines[[2]]]],
      "Normalization" -> 1,
      "NormalizationConvention" -> "central/diagonal H(1,1)=1"|>];

Options[J3TwistMonodromy] = Options[J3TwistWaveFunctionData];

J3TwistMonodromy[c_, phi_: 7/10, h_: 3/5, opts : OptionsPattern[]] :=
  Module[{cc, lines, vals, lam, al, be, pts},
    cc = j3TwistCharges[c]; If[cc === $Failed, Return[$Failed]];
    lines = j3TwistRun[3, cc, phi, h, "", {opts}];
    If[lines === $Failed, Return[$Failed]];
    If[Length[lines] =!= 576,
      Message[J3TwistWaveFunctionData::lines, 576, Length[lines]]; Return[$Failed]];
    vals = parseComplexLine /@ lines;
    {al, be} = OptionValue[J3TwistWaveFunctionData, {opts}, "Line"];
    lam = Exp[I phi];
    pts = {0, 1, lam^2, -be/al, (1 - be)/al, (lam^2 - be)/al, be/(1 - al),
           lam^2 be/(1 - lam^2 al)};
    <|"Holomorphic" -> Table[Partition[vals[[36 (k - 1) + 1 ;; 36 k]], 6], {k, 1, 8}],
      "Hatted" -> Table[Partition[vals[[288 + 36 (k - 1) + 1 ;; 288 + 36 k]], 6], {k, 1, 8}],
      "Punctures" -> pts,
      "PunctureLabels" -> {"z1=0", "z1=z3", "z1=lam^2 z3", "z2=0", "z2=z3",
        "z2=lam^2 z3", "z1=z2", "z1=lam^2 z2"},
      "Line" -> {al, be}|>];

(* ---------- J2SelfOverlap (wavefun_solver modes 7 and 4) --------------------
   THE BRACKET (Sep 5 2026).  The physical norm is the ORDERED left/right
   bracket ((Psi|Psi))_theta = <R Psi^R_{theta^R} | Psi_theta> of
   the SoV notes, not the bare companion bracket <Psi|Psi>: only in the
   ordered one is the transfer matrix symmetric, t^T = R t^R R.  For J = 2 the
   site reversal R is theta -> Reverse[theta], s -> Reverse[s] together with
   w -> -w, and after substituting w -> -w in the shape integral it cancels
   the w -> -w that radial inversion had put on the shadow: mode 7 evaluates
   the reversed-chain ordinary state and the shadow at the SAME w, so the two
   twist punctures merge at w_phi.  This is a genuine change of the number --
   G(-w) is not G(w) -- so every calN2 at J = 2 published before this date was
   computed in the legacy bracket.
   "ReverseFirst" -> False restores it (backend mode 4) for reproduction. *)

Clear[J2SelfOverlap];
Options[J2SelfOverlap] = {"Thetas" -> {0, 0}, "Spins" -> {1/4, 1/4},
  "SingularOrder" -> 6, "BulkOrder" -> 10,
  "PatchFraction" -> 1/8, "MaxTerms" -> 350, "WorkingPrecision" -> 50,
  "ReverseFirst" -> True};

J2SelfOverlap[c_, phi_, weights_List, OptionsPattern[]] := Module[
  {n = OptionValue["MaxTerms"], nd = OptionValue["WorkingPrecision"],
   th = OptionValue["Thetas"], sa = OptionValue["Spins"],
   ns = OptionValue["SingularOrder"], nb = OptionValue["BulkOrder"],
   patch = OptionValue["PatchFraction"],
   reverseFirst = TrueQ[OptionValue["ReverseFirst"]], h, hDot, spin,
   input, lines, shadowFactor, canonicalLow, canonicalHigh,
   shapeLow, shapeHigh, logLow, logHigh, absoluteChange, relativeChange},
  If[Length[weights] =!= 2, Return[$Failed]];
  {h, hDot} = weights; spin = Simplify[hDot - h];
  If[!waveFunctionCheckSpin[spin] || !waveFunctionCheckChain[th, sa], Return[$Failed]];
  If[!IntegerQ[ns] || !IntegerQ[nb] ||
      ns < 2 || nb < 2 || !TrueQ[0 < patch < 1/2], Return[$Failed]];
  (* mode 7 = ordered bracket ((Psi|Psi)) (default), mode 4 = legacy <Psi|Psi> *)
  input = waveFunctionInputHeader[If[reverseFirst, 7, 4], n, nd, phi, h, spin, th, sa] <>
    waveFunctionPair[c, nd] <>
    StringRiffle[{ToString[ns], ToString[nb], realToDecimal[patch, nd]}, " "] <> "\n";
  lines = runWaveFunctionSolver[input];
  If[lines === $Failed, Return[$Failed]];
  If[Length[lines] =!= 11,
    Message[J2WaveFunctionData::lines, 11, Length[lines]]; Return[$Failed]];
  shadowFactor = parseComplexLine[lines[[3]]];
  canonicalLow = parseComplexLine[lines[[4]]]; canonicalHigh = parseComplexLine[lines[[5]]];
  shapeLow = parseComplexLine[lines[[6]]]; shapeHigh = parseComplexLine[lines[[7]]];
  logLow = parseComplexLine[lines[[8]]]; logHigh = parseComplexLine[lines[[9]]];
  absoluteChange = Re[parseComplexLine[lines[[10]]]];
  relativeChange = Re[parseComplexLine[lines[[11]]]];
  <|"J" -> 2, "SingularOrder" -> ns, "BulkOrder" -> nb,
    "EmbeddedSingularOrder" -> ns + 2, "EmbeddedBulkOrder" -> nb + 2,
    "PatchFraction" -> patch,
    "LowPointCount" -> Round[parseReal[lines[[1]]]],
    "HighPointCount" -> Round[parseReal[lines[[2]]]],
    "ShadowNormalization" -> shadowFactor,
    "CanonicalShapeIntegralLow" -> canonicalLow,
    "CanonicalShapeIntegralHigh" -> canonicalHigh,
    "ShapeNormFactorLow" -> shapeLow, "ShapeNormFactorHigh" -> shapeHigh,
    "LogCoefficientLow" -> logLow, "LogCoefficientHigh" -> logHigh,
    "LogCoefficient" -> logHigh,
    "ReverseFirst" -> reverseFirst,
    "Bracket" -> If[reverseFirst, "((Psi|Psi))", "<Psi|Psi>"],
    "CoefficientOf" ->
      If[reverseFirst, "Log[R/Epsilon] in ((Psi|Psi))",
                       "Log[R/Epsilon] in <Psi|Psi>"],
    "Formula" ->
      If[reverseFirst,
        "((Psi|Psi)) = LogCoefficient Log[R/Epsilon] + O(1); ((f|g)) = <R f^R|g>",
        "<Psi|Psi> = LogCoefficient Log[R/Epsilon] + O(1) (legacy bracket)"],
    "AbsoluteChange" -> absoluteChange, "RelativeChange" -> relativeChange|>
];


(* ---------- J2PairOverlap (wavefun_solver modes 6 and 5) --------------------
   Overlap of two J = 2 states with DIFFERENT twists.  The bracket applies the
   shadow transform and the inversion to the second entry, so B is the
   "shadowed" state and must have h_B < 1/2 for absolute convergence.  The
   Hadamard finite-part continuation beyond that range is not yet implemented
   by this backend.

   THE BRACKET (Sep 5 2026).  The default is now the ORDERED left/right
   bracket ((A|B)) = <R Psi^R_{A,theta^R} | Psi^R_{B,theta}> (backend mode 6),
   which is the object compared with SoV in the SoV notes: the first
   state is built on Reverse[thetas] (and Reverse[spins]) and its shape is
   evaluated at -w_A.  "ReverseFirst" -> False selects the legacy raw
   right/right companion pairing <Psi^C_A|Psi^C_B> (backend mode 5) used in
   the first version of that subsection; on the C-A_3 pair the site reversal
   moved the answer from 1.310 + 0.098 I to 1.3357 + 0.0003 I against the SoV
   value 1.3344, i.e. it removed a 7.5% spurious phase.

   FRAME NORMALISATION (Sep 6 2026).  All public overlap values now use the
   strict primary action, including the coordinate-independent numerator of
   m'(z)=(lambda^2-1)/(z-lambda)^2.  Older builds omitted this numerator and
   therefore returned the overlap multiplied by
   |(lambda_A^2-1)(lambda_B^2-1)|^-1 for the scalar quarter-spin J=2 chain.

   The backend integrates the exact reduction of the appendix
   app:J2-two-generic-companion-overlap in the scale and shape variables
   (Y, v) of the shadowed state; both ends of the Y integration are analytic
   and are added in closed form, so the result does not depend on "TRange"
   once that is a few units.  Normalisation: G(0,0) = 1 for each state, which
   is the convention in which the weak state reproduces
   <Omega^C_{2,lambda}|Psi^C_B> = Psi^C_B(lambda, lambda).                   *)

Clear[J2PairOverlap];
Options[J2PairOverlap] = {"Thetas" -> {0, 0}, "Spins" -> {1/4, 1/4},
  "SingularOrder" -> 4, "BulkOrder" -> 5, "OuterOrder" -> 4,
  "GradeLevels" -> 2, "TRange" -> 5, "MaxTerms" -> 260,
  "WorkingPrecision" -> 40, "ReverseFirst" -> True};

J2PairOverlap::twist =
  "The two companion twists coincide (kappa = 0); that is the equal-twist branch, which is the self-overlap J2SelfOverlap.";
J2PairOverlap::spinlegacy =
  "Nonzero-spin pairs are implemented for the ordered left/right bracket only; use \"ReverseFirst\"->True.";

J2PairOverlap[cA_, phiA_, hA_, cB_, phiB_, hB_, OptionsPattern[]] := Module[
  {n = OptionValue["MaxTerms"], nd = OptionValue["WorkingPrecision"],
   th = OptionValue["Thetas"], sa = OptionValue["Spins"],
   ns = OptionValue["SingularOrder"], nb = OptionValue["BulkOrder"],
   no = OptionValue["OuterOrder"], gl = OptionValue["GradeLevels"],
   tr = OptionValue["TRange"],
   (* True (default) -> ordered bracket ((A|B)), backend mode 6;
      False -> legacy right/right companion pairing, backend mode 5. *)
   reverseFirst = TrueQ[OptionValue["ReverseFirst"]],
   input, lines, lam, mode, weightsA, weightsB, hA0, hADot, hB0, hBDot,
   spinA, spinB},
  weightsA = If[ListQ[hA] && Length[hA] == 2, hA, {hA, hA}];
  weightsB = If[ListQ[hB] && Length[hB] == 2, hB, {hB, hB}];
  {hA0, hADot} = weightsA; {hB0, hBDot} = weightsB;
  spinA = Simplify[hADot-hA0]; spinB = Simplify[hBDot-hB0];
  If[!waveFunctionCheckSpin[spinA] || !waveFunctionCheckSpin[spinB], Return[$Failed]];
  If[!waveFunctionCheckChain[th, sa], Return[$Failed]];
  If[!IntegerQ[ns] || !IntegerQ[nb] || !IntegerQ[no] || !IntegerQ[gl] ||
     ns < 2 || nb < 2 || no < 2 || gl < 0 || !TrueQ[N[tr] > 0], Return[$Failed]];
  lam = Exp[I N[phiA - phiB, nd]];
  If[TrueQ[Abs[lam - 1] < 10^-10], Message[J2PairOverlap::twist]; Return[$Failed]];
  If[(!TrueQ[spinA == 0] || !TrueQ[spinB == 0]) && !reverseFirst,
    Message[J2PairOverlap::spinlegacy]; Return[$Failed]];
  mode = If[TrueQ[spinA == 0] && TrueQ[spinB == 0], If[reverseFirst,6,5],8];
  input = waveFunctionInputHeader[mode, n, nd, phiB, hB0, spinB, th, sa] <>
    waveFunctionPair[cB, nd] <>
    fmtComplex[phiA, nd] <> "\n" <> fmtComplex[hA0, nd] <> "\n" <>
    If[mode == 8, ToString[spinA] <> "\n", ""] <>
    waveFunctionPair[cA, nd] <>
    StringRiffle[{ToString[ns], ToString[nb], ToString[no], ToString[gl],
                  realToDecimal[tr, nd]}, " "] <> "\n";
  lines = runWaveFunctionSolver[input];
  If[lines === $Failed, Return[$Failed]];
  If[Length[lines] =!= 11,
    Message[J2WaveFunctionData::lines, 11, Length[lines]]; Return[$Failed]];
  <|"J" -> 2, "Overlap" -> parseComplexLine[lines[[2]]],
    "SmallY" -> parseComplexLine[lines[[3]]],
    "LargeY" -> parseComplexLine[lines[[4]]],
    "Annulus" -> parseComplexLine[lines[[5]]],
    "C00" -> parseComplexLine[lines[[6]]],
    "CInf" -> parseComplexLine[lines[[7]]],
    "Kappa" -> parseComplexLine[lines[[8]]],
    "ShadowNormalization" -> parseComplexLine[lines[[9]]],
    "Prefactor" -> parseComplexLine[lines[[10]]],
    "ErrorEstimate" -> Re[parseComplexLine[lines[[11]]]],
    "OuterPointCount" -> Round[parseReal[lines[[1]]]],
    "SingularOrder" -> ns, "BulkOrder" -> nb, "OuterOrder" -> no,
    "GradeLevels" -> gl, "TRange" -> tr,
    "StateA" -> <|"phi" -> phiA, "h" -> hA0, "hDot" -> hADot,
                  "Spin" -> spinA, "TransferConstants" -> cA|>,
    "StateB" -> <|"phi" -> phiB, "h" -> hB0, "hDot" -> hBDot,
                  "Spin" -> spinB, "TransferConstants" -> cB,
                  "Shadowed" -> True|>,
    "Thetas" -> th, "Spins" -> sa, "ReverseFirst" -> reverseFirst,
    "Bracket" -> If[reverseFirst, "((A|B))", "<A|B>"],
   "FrameNormalization" -> "Strict",
   "Formula" -> If[reverseFirst,
      "strict ((A|B))_theta = <R Psi^R_{A,theta^R}|Psi^R_{B,theta}> with B shadowed",
      "strict <Psi^C_A|Psi^C_B> with B shadowed (legacy bracket); G(0,0)=1 centrally"]|>
];

(* ---------- J3SelfOverlap (wavefun_j3_solver mode 4) ------------------------
   THE BRACKET AT J = 3 (Sep 5 2026).  Unlike J = 2, the ordered bracket
   ((Psi|Psi)) = <R Psi^R_{theta^R}|Psi_theta> and the bare companion bracket
   <Psi|Psi> COINCIDE IDENTICALLY on the chain this function supports
   (homogeneous, untwisted, scalar, s_a = 1/4), so no second backend mode is
   needed and the returned number is the physical one either way.

   Why.  Site reversal for J = 3 is z1 <-> z3; on the cross ratio
   x = z12 z3/(z13 z2) it acts as x -> 1 - x, and the reversed chain carries
   the reversed cubic charge, (a0, a0Dot) -> (-a0, -a0Dot) -- the same odd
   sign already recorded in the hatted-data relation a0Hat = -conj(a0Dot).
   The two operations cancel:

       G_{(a0,a0Dot)}(x, xBar) == G_{(-a0,-a0Dot)}(1-x, 1-xBar)

   identically, so R Psi^R is the ORIGINAL wave function again and the
   integrand of the reduced norm is unchanged.  (The prefactor picks up
   (z12 z23 z31) -> -(z12 z23 z31), which is a modulus for a scalar state and
   therefore invariant.)  Verified against wavefun_j3_solver mode 2 to ~30
   digits at the non-parity on-shell point h = hDot = 17/10,
   a0 = -A, a0Dot = A, A = 0.19445673130043618..., where a0 =!= 0 makes the
   odd sign visible; the parity-even benchmark a0 = 0 cannot detect it.

   "ReverseFirst" is accepted for API uniformity with J2SelfOverlap and is
   recorded in the result, but by the identity above it cannot change the
   number.                                                                  *)

Clear[J3SelfOverlap];
Options[J3SelfOverlap] = {"Thetas" -> {0, 0, 0},
  "Spins" -> {1/4, 1/4, 1/4}, "SingularOrder" -> 6,
  "BulkOrder" -> 10, "PatchFraction" -> 1/8,
  "MaxTerms" -> 350, "WorkingPrecision" -> 50,
  "ReverseFirst" -> True};

J3SelfOverlap[c_, weights_List, OptionsPattern[]] := Module[
  {n = OptionValue["MaxTerms"], nd = OptionValue["WorkingPrecision"],
   th = OptionValue["Thetas"], sa = OptionValue["Spins"],
   ns = OptionValue["SingularOrder"], nb = OptionValue["BulkOrder"],
   patch = OptionValue["PatchFraction"],
   reverseFirst = TrueQ[OptionValue["ReverseFirst"]],
   h, hDot, spin, input, lines,
   r2, combined, cyclicResidual, cyclicShadowResidual,
   canonicalLow, canonicalHigh, factorLow, factorHigh,
   logLow, logHigh, absoluteChange, relativeChange},
  If[Length[weights] =!= 2 || Length[th] =!= 3 || Length[sa] =!= 3,
    Return[$Failed]];
  {h, hDot} = weights; spin = Simplify[hDot - h];
  If[NumericQ[h] && TrueQ[Re[N[h, nd]] >= 5/4],
    Message[J3SelfOverlap::conv, h, N[1/2 - 2 h, Min[nd, 20]]];
    Return[$Failed]];
  If[!waveFunctionCheckSpin[spin] || !IntegerQ[ns] || !IntegerQ[nb] ||
      ns < 2 || nb < 2 || !TrueQ[0 < patch < 1/2], Return[$Failed]];
  input = j3WaveFunctionInputHeader[4, n, nd, 0, h, spin, th, sa] <>
    waveFunctionPair[c, nd] <>
    StringRiffle[{ToString[ns], ToString[nb], realToDecimal[patch, nd]}, " "] <> "\n";
  lines = runJ3WaveFunctionSolver[input];
  If[lines === $Failed, Return[$Failed]];
  If[Length[lines] =!= 14,
    Message[J3WaveFunctionData::lines, 14, Length[lines]]; Return[$Failed]];
  r2 = parseComplexLine[lines[[3]]];
  combined = parseComplexLine[lines[[4]]];
  cyclicResidual = Re[parseComplexLine[lines[[5]]]];
  cyclicShadowResidual = Re[parseComplexLine[lines[[6]]]];
  canonicalLow = parseComplexLine[lines[[7]]];
  canonicalHigh = parseComplexLine[lines[[8]]];
  factorLow = parseComplexLine[lines[[9]]];
  factorHigh = parseComplexLine[lines[[10]]];
  logLow = parseComplexLine[lines[[11]]];
  logHigh = parseComplexLine[lines[[12]]];
  absoluteChange = Re[parseComplexLine[lines[[13]]]];
  relativeChange = Re[parseComplexLine[lines[[14]]]];
  <|"J" -> 3, "SingularOrder" -> ns, "BulkOrder" -> nb,
    "EmbeddedSingularOrder" -> ns + 2, "EmbeddedBulkOrder" -> nb + 2,
    "PatchFraction" -> patch,
    "LowPointCount" -> Round[parseReal[lines[[1]]]],
    "HighPointCount" -> Round[parseReal[lines[[2]]]],
    "ThirdSectorRatio" -> r2,
    "CombinedShadowNormalization" -> combined,
    "CyclicityResidual" -> cyclicResidual,
    "GlobalShadowCyclicityResidual" -> cyclicShadowResidual,
    "CanonicalReducedIntegralLow" -> canonicalLow,
    "CanonicalReducedIntegralHigh" -> canonicalHigh,
    "ReducedNormFactorLow" -> factorLow,
    "ReducedNormFactorHigh" -> factorHigh,
    "LogCoefficientLow" -> logLow, "LogCoefficientHigh" -> logHigh,
    "LogCoefficient" -> logHigh,
    "ReverseFirst" -> reverseFirst,
    "Bracket" -> "((Psi|Psi)) == <Psi|Psi> (identical at J=3, see source note)",
    "CoefficientOf" -> "Log[R/Epsilon] in ((Psi|Psi)) = <Psi|Psi>",
    "Formula" ->
      "((Psi|Psi)) = LogCoefficient Log[R/Epsilon] + O(1); at J=3 the ordered and companion brackets coincide because G_{a0}(x) = G_{-a0}(1-x)",
    "DirectConvergenceCondition" -> "Re[h] < 5/4",
    "DirectConvergenceMargin" -> 5/4 - Re[h],
    "AbsoluteChange" -> absoluteChange, "RelativeChange" -> relativeChange|>
];

(* Exact endpoint (particle-point) coefficients of the bilinear G, assembled
   from the SAME connection data mode 0 already returns.  On shell the
   off-diagonal pairings E_01 = E_10 = 0, so near w = 1

       G = E00 (analytic) + E11 |1-w|^(rhoPlus + rhoPlusDot) (analytic),

   and the ordered endpoint coefficient is the pure connection datum

       KPlus = lim_{x->1^-} (1-x)^(-rhoPlus-rhoPlusDot) G(x,x) = E^{(+1)}_11.

   For the S = 0 quarter-spin chain rhoPlus = rhoPlusDot = -h, so
   KPlus = lim (1-x)^(2h) G(x,x) and N3 = 2 KPlus = lim |z1| Psi(z1,1).
   At S != 0 the two local exponents differ by S and the real-slice phases
   contribute (-1)^S.  NO quadrature or w->1 extrapolation is involved: the
   accuracy is that of the Frobenius connection data itself (checked at
   h = 9/10, phi = 1/5 against the extrapolated value to its own 1e-5
   spatial residual, with the exact value obtained in ~1.5 s).               *)
Clear[J2EndpointData];
Options[J2EndpointData] = Options[J2WaveFunctionData];
J2EndpointData[c_, phi_: 7/10, h_: 3/5, opts : OptionsPattern[]] := Module[
  {d, r, e11p, e11m, spin},
  d = J2WaveFunctionData[c, phi, h, opts];
  If[d === $Failed, Return[$Failed]];
  r = d["r"]; spin = d["Spin"];
  e11p = d["PlusOneConnection"][[1, 2]] Conjugate[d["PlusOneConnectionDot"][[1, 2]]] +
         r d["PlusOneConnection"][[2, 2]] Conjugate[d["PlusOneConnectionDot"][[2, 2]]];
  e11m = d["MinusOneConnection"][[1, 2]] Conjugate[d["MinusOneConnectionDot"][[1, 2]]] +
         r d["MinusOneConnection"][[2, 2]] Conjugate[d["MinusOneConnectionDot"][[2, 2]]];
  <|"KPlus" -> e11p, "KMinus" -> e11m, "N3" -> 2 (-1)^spin e11p,
    "r" -> r, "phi" -> d["phi"], "h" -> d["h"], "hDot" -> d["hDot"],
    "Definition" ->
      "KPlus = E^(+1)_11 = lim (1-x)^(-rhoPlus-rhoPlusDot) G(x,x); " <>
      "S=0 quarter-spin chain: N3 = 2 KPlus = lim |z1| Psi(z1,1)"|>
];

(* CGL norm relation:
     [Log EpsilonUV] <Psi|Psi> = (2/J) Dxi N2,
     Dxi = xi^2 dDelta/d(xi^2).
   SelfOverlapJ2/J3 instead report the coefficient of Log[R/Epsilon], hence
   the association overload carries one minus sign and the chain factor J/2.
   Associations predating the explicit "J" key default to J=2.  Keeping the
   low-level scalar overload literal avoids hiding conventions when Auv is
   known independently. *)
Clear[calN2];
calN2[normData_Association, dXi_] /; KeyExistsQ[normData, "LogCoefficient"] :=
  -(Lookup[normData, "J", 2]/2) normData["LogCoefficient"]/dXi;
calN2[uvLogCoefficient_ /; !AssociationQ[uvLogCoefficient], dXi_] :=
  uvLogCoefficient/dXi;
calN2[uvLogCoefficient_ /; !AssociationQ[uvLogCoefficient], xiSquared_,
      dDeltaDXiSquared_] :=
  calN2[uvLogCoefficient, xiSquared dDeltaDXiSquared];

parseQLines[lines_, nQPts_, startIdx_] :=
  Module[{q1 = Table[Null, nQPts], q2 = Table[Null, nQPts], idx = startIdx},
    Do[
      q1[[k]] = parseComplexLine[lines[[idx]]]; idx++;
      q2[[k]] = parseComplexLine[lines[[idx]]]; idx++;,
      {k, 1, nQPts}];
    {q1, q2, idx}
  ];

parseDQLines[lines_, nQPts_, startIdx_] :=
  Module[{q1 = Table[Null, nQPts], q2 = Table[Null, nQPts],
          dq1 = Table[Null, nQPts], dq2 = Table[Null, nQPts], idx = startIdx},
    Do[
      q1[[k]]  = parseComplexLine[lines[[idx]]]; idx++;
      q2[[k]]  = parseComplexLine[lines[[idx]]]; idx++;
      dq1[[k]] = parseComplexLine[lines[[idx]]]; idx++;
      dq2[[k]] = parseComplexLine[lines[[idx]]]; idx++;,
      {k, 1, nQPts}];
    {q1, q2, dq1, dq2, idx}
  ];

parseCoeffLines[lines_, maxN_, startIdx_] :=
  Module[{c1 = Table[Null, maxN], c2 = Table[Null, maxN], idx = startIdx},
    Do[Module[{parts = StringSplit[lines[[idx]]]},
        c1[[n]] = parseReal[parts[[1]]] + I parseReal[parts[[2]]];
        c2[[n]] = parseReal[parts[[3]]] + I parseReal[parts[[4]]];
        idx++;],
      {n, 1, maxN}];
    {c1, c2}
  ];

baxterUntwistedQ[phi_] := TrueQ[PossibleZeroQ[phi]] || TrueQ[phi == 0];

baxterUntwistedCasimir[hVal_, thetas_List, spins_List] :=
  -hVal (hVal - 1) + Total[# (# - 1) & /@ spins] +
    2 Sum[thetas[[m]] thetas[[n]], {m, 1, Length[thetas]},
      {n, m + 1, Length[thetas]}];

BSolver2D::aflen =
  "Expected `1` transfer-coefficient entries for J=`2` at the stored twist, but received `3`.";
BSolver2D::untwistedcoef =
  "At zero twist a_{J-2} is fixed by the global Casimir. Replacing the supplied value `1` by `2`.";

(* The public vector retains the historical {a0,...,a_(J-2)} layout.  In the
   untwisted problem its final entry is derived, not free.  For convenience a
   genuinely-free vector {a0,...,a_(J-3)} is also accepted and expanded. *)
baxterCanonicalAFree[phi_, hVal_, aFree_List, J_Integer,
                     thetas_List, spins_List, warn_: True] :=
  Module[{fixed, expected, result},
    If[!baxterUntwistedQ[phi],
      If[Length[aFree] =!= J - 1,
        Message[BSolver2D::aflen, J - 1, J, Length[aFree]]; Return[$Failed]];
      Return[aFree]];
    If[J < 2,
      If[Length[aFree] =!= 0,
        Message[BSolver2D::aflen, 0, J, Length[aFree]]; Return[$Failed]];
      Return[aFree]];
    fixed = baxterUntwistedCasimir[hVal, thetas, spins];
    expected = Max[0, J - 2];
    Which[
      Length[aFree] === expected, Append[aFree, fixed],
      Length[aFree] === J - 1,
        result = ReplacePart[aFree, J - 1 -> fixed];
        If[TrueQ[warn] && !TrueQ[PossibleZeroQ[aFree[[-1]] - fixed]],
          Message[BSolver2D::untwistedcoef, aFree[[-1]], fixed]];
        result,
      True,
        Message[BSolver2D::aflen, Row[{expected, " or ", J - 1}], J,
          Length[aFree]]; $Failed]
  ];

buildCommonInput[Ndig_, maxN_, nshift_, mode_, phi_, hVal_, aFree_] :=
  Module[{aCanon, aFull, aNum},
    aCanon = baxterCanonicalAFree[phi, hVal, aFree, $bJ, $bThetas, $bSpins];
    If[aCanon === $Failed, Return[$Failed]];
    (* Append a_{J-1} and a_J.  At zero twist aCanon already includes the
       Casimir-fixed a_{J-2}. *)
    aFull = Join[
      aCanon,
      {2 hVal Sin[phi] - 2 Cos[phi] Total[$bThetas],
       2 Cos[phi]}
    ];
    aNum = N[aFull, Ndig + 5];
    StringJoin[
      ToString[Ndig], "\n",
      ToString[$bJ], "\n",
      ToString[maxN], "\n",
      ToString[nshift], "\n",
      ToString[mode], "\n",
      fmtComplex[phi, Ndig], "\n",
      fmtComplex[hVal, Ndig], "\n",
      Sequence @@ (fmtComplex[#, Ndig] <> "\n" & /@ $bThetas),
      Sequence @@ (fmtComplex[#, Ndig] <> "\n" & /@ $bSpins),
      Sequence @@ (fmtComplex[#, Ndig] <> "\n" & /@ aNum)
    ]
  ];

(* ---------- BaxterSolve (mode 0: qLarge) ---------- *)

BaxterSolve[maxN_Integer, Ndig_Integer,
            phi_, hVal_, aFree_List, uPts_List] :=
Module[{nPts = Length[uPts], input, lines, q1, q2, c1, c2, idx},
  checkChain[];
  input = buildCommonInput[Ndig, maxN, 0, 0, phi, hVal, aFree] <>
          ToString[nPts] <> "\n" <>
          StringJoin[fmtComplex[#, Ndig] <> "\n" & /@ uPts];
  lines = runSolver[input];
  If[lines === $Failed, Return[$Failed]];
  {q1, q2, idx} = parseQLines[lines, nPts, 1];
  {c1, c2} = parseCoeffLines[lines, maxN, idx];
  $bC1 = c1; $bC2 = c2;
  {q1, q2}
];

(* ---------- BaxterSolveDown (mode 1: downshift) ---------- *)

BaxterSolveDown[maxN_Integer, nshift_Integer, Ndig_Integer,
                phi_, hVal_, aFree_List, u_] :=
Module[{input, lines, nQPts, q1, q2, c1, c2, idx},
  checkChain[];
  If[nshift <= 0,
    Return[BaxterSolve[maxN, Ndig, phi, hVal, aFree, {u}]]
  ];
  nQPts = nshift + 1;
  input = buildCommonInput[Ndig, maxN, nshift, 1, phi, hVal, aFree] <>
          fmtComplex[u, Ndig] <> "\n";
  lines = runSolver[input];
  If[lines === $Failed, Return[$Failed]];
  If[Length[lines] < 2 nQPts + maxN,
    Message[BaxterSolve::badout, Length[lines], 2 nQPts + maxN]; Return[$Failed]];
  {q1, q2, idx} = parseQLines[lines, nQPts, 1];
  {c1, c2} = parseCoeffLines[lines, maxN, idx];
  $bC1 = c1; $bC2 = c2;
  {q1, q2}
];

(* ---------- BaxterSolveUp (mode 2: upshift) ---------- *)

BaxterSolveUp[maxN_Integer, nshift_Integer, Ndig_Integer,
              phi_, hVal_, aFree_List, u_] :=
Module[{input, lines, nQPts, q1, q2, c1, c2, idx},
  checkChain[];
  If[nshift <= 0,
    Return[BaxterSolve[maxN, Ndig, phi, hVal, aFree, {u}]]
  ];
  nQPts = nshift + 1;
  input = buildCommonInput[Ndig, maxN, nshift, 2, phi, hVal, aFree] <>
          fmtComplex[u, Ndig] <> "\n";
  lines = runSolver[input];
  If[lines === $Failed, Return[$Failed]];
  If[Length[lines] < 2 nQPts + maxN,
    Message[BaxterSolve::badout, Length[lines], 2 nQPts + maxN]; Return[$Failed]];
  {q1, q2, idx} = parseQLines[lines, nQPts, 1];
  {c1, c2} = parseCoeffLines[lines, maxN, idx];
  $bC1 = c1; $bC2 = c2;
  {q1, q2}
];

(* ---------- BaxterSolveDDown (mode 4: downshift with derivatives) ---------- *)

BaxterSolveDDown[maxN_Integer, nshift_Integer, Ndig_Integer,
                 phi_, hVal_, aFree_List, u_] :=
Module[{input, lines, nQPts, q1, q2, dq1, dq2, c1, c2, idx},
  checkChain[];
  If[nshift <= 0, Message[BaxterSolve::badnshift]; Return[$Failed]];
  nQPts = nshift + 1;
  input = buildCommonInput[Ndig, maxN, nshift, 4, phi, hVal, aFree] <>
          fmtComplex[u, Ndig] <> "\n";
  lines = runSolver[input];
  If[lines === $Failed, Return[$Failed]];
  If[Length[lines] < 4 nQPts + maxN,
    Message[BaxterSolve::badout, Length[lines], 4 nQPts + maxN]; Return[$Failed]];
  {q1, q2, dq1, dq2, idx} = parseDQLines[lines, nQPts, 1];
  {c1, c2} = parseCoeffLines[lines, maxN, idx];
  $bC1 = c1; $bC2 = c2;
  {q1, q2, dq1, dq2}
];

(* ---------- BaxterSolveDUp (mode 5: upshift with derivatives) ---------- *)

BaxterSolveDUp[maxN_Integer, nshift_Integer, Ndig_Integer,
               phi_, hVal_, aFree_List, u_] :=
Module[{input, lines, nQPts, q1, q2, dq1, dq2, c1, c2, idx},
  checkChain[];
  If[nshift <= 0, Message[BaxterSolve::badnshift]; Return[$Failed]];
  nQPts = nshift + 1;
  input = buildCommonInput[Ndig, maxN, nshift, 5, phi, hVal, aFree] <>
          fmtComplex[u, Ndig] <> "\n";
  lines = runSolver[input];
  If[lines === $Failed, Return[$Failed]];
  If[Length[lines] < 4 nQPts + maxN,
    Message[BaxterSolve::badout, Length[lines], 4 nQPts + maxN]; Return[$Failed]];
  {q1, q2, dq1, dq2, idx} = parseDQLines[lines, nQPts, 1];
  {c1, c2} = parseCoeffLines[lines, maxN, idx];
  $bC1 = c1; $bC2 = c2;
  {q1, q2, dq1, dq2}
];

(* ---------- complex twist: effective (Ndig, maxN) ----------
   The two recursions are well conditioned only for q1Down (minimal at the
   upper seed) and q2Up (minimal at the lower seed).  Whatever uses q2Down or
   q1Up - i.e. Omega_11, Omega_12, Omega_21 - carries a relative error
       (seed error) * Exp[2 rho nshift],       rho = Abs[Im[phi]],
   so the two knobs must be scaled with nshift:
     - the working precision by 2 rho nshift/Log[10] digits (roundoff part);
     - maxN by the OPTIMAL TRUNCATION order of the divergent asymptotic
       series, ~ 2 Abs[phi] Abs[uSeed].  Going past it makes things worse,
       hence the cap; maxN is never raised above what the caller asked for.
   With both in place the error decays like Exp[-2 nshift (Abs[phi] - rho)],
   which is positive for any phi != 0 (Abs[phi] = Sqrt[phiPaper^2 + rho^2]). *)
bsolCTParams[Ndig_, maxN_, nshift_, phi_, uScale_: 0] :=
  Module[{rho, aphi, ndigE, maxNE},
    rho  = Abs[Im[N[phi]]];
    aphi = Abs[N[phi]];
    ndigE = Ndig + Ceiling[2 rho nshift/Log[10.]] + 10;
    maxNE = If[aphi > 0,
      Min[maxN, Max[8, Round[2 aphi (nshift + uScale)]]],
      maxN];
    {ndigE, maxNE}
  ];

bsolUScale[uPts_List] := If[uPts === {}, 0, Min[Abs[N[uPts]]]];

(* ---------- BaxterSolveOmegaCT (mode 8: complex-twist Omega) ---------- *)

bsolCTKeys = {"O11", "O12", "O21", "O22", "W12DownExact", "W12DownNumeric",
              "DetExact", "DetNumeric", "q1Down", "q2Up", "q2DownRaw",
              "q1UpRaw", "q2DownRec", "q1UpRec"};

BaxterSolveOmegaCT[maxN_Integer, nshift_Integer, Ndig_Integer,
                   phi_, hVal_, aFree_List, uPts_List] :=
Module[{nPts = Length[uPts], input, lines, ndigE, maxNE, vals, idx, c1, c2},
  checkChain[];
  {ndigE, maxNE} = bsolCTParams[Ndig, maxN, nshift, phi, bsolUScale[uPts]];
  input = buildCommonInput[ndigE, maxNE, nshift, 8, phi, hVal, aFree] <>
          ToString[nPts] <> "\n" <>
          StringJoin[fmtComplex[#, ndigE] <> "\n" & /@ uPts];
  lines = runSolver[input];
  If[lines === $Failed, Return[$Failed]];
  If[Length[lines] < 14 nPts + maxNE,
    Message[BaxterSolve::badout, Length[lines], 14 nPts + maxNE]; Return[$Failed]];
  vals = Table[
    AssociationThread[bsolCTKeys ->
      Table[parseComplexLine[lines[[14 (k - 1) + j]]], {j, 1, 14}]],
    {k, 1, nPts}];
  {c1, c2} = parseCoeffLines[lines, maxNE, 14 nPts + 1];
  $bC1 = c1; $bC2 = c2;
  Table[
    Module[{v = vals[[k]]},
      <|"u" -> uPts[[k]],
        "Omega" -> {{v["O11"], v["O12"]}, {v["O21"], v["O22"]}},
        "W12DownExact" -> v["W12DownExact"], "W12DownNumeric" -> v["W12DownNumeric"],
        "DetExact" -> v["DetExact"], "DetNumeric" -> v["DetNumeric"],
        "q1Down" -> v["q1Down"], "q2Up" -> v["q2Up"],
        "q2DownRaw" -> v["q2DownRaw"], "q1UpRaw" -> v["q1UpRaw"],
        "q2DownRec" -> v["q2DownRec"], "q1UpRec" -> v["q1UpRec"],
        "maxN" -> maxNE, "Ndig" -> ndigE|>],
    {k, 1, nPts}]
];

(* ---------- closed-form Casoratian and det Omega ---------- *)

BaxterCasoratianDown::needh =
  "The zero-twist Casoratian depends on h. Use BaxterCasoratianDown[0,h,uPts].";

BaxterCasoratianDown[phi_, hVal_, uPts_List] :=
  Module[{hOm, lam, pref},
    checkChain[];
    hOm = Total[$bSpins];
    lam = Exp[I phi];
    pref = If[baxterUntwistedQ[phi], -I (2 hVal - 1), lam - 1/lam];
    Table[
      pref Exp[-I Pi hOm] Product[
        Gamma[1 - $bSpins[[a]] - I (u - $bThetas[[a]])]/
        Gamma[1 + $bSpins[[a]] - I (u - $bThetas[[a]])], {a, 1, $bJ}],
      {u, uPts}]
  ];
BaxterCasoratianDown[phi_, hVal_, u_ /; !ListQ[u]] :=
  First[BaxterCasoratianDown[phi, hVal, {u}]];
BaxterCasoratianDown[phi_, uPts_List] /; baxterUntwistedQ[phi] :=
  (Message[BaxterCasoratianDown::needh]; $Failed);
BaxterCasoratianDown[phi_, uPts_List] := BaxterCasoratianDown[phi, 0, uPts];
BaxterCasoratianDown[phi_, u_ /; !ListQ[u]] := First[BaxterCasoratianDown[phi, {u}]];

(* ------------------------------------------------------------------
   Exact untwisted J=2 fishnet solution (arXiv:2512.22996 Sec. 4, App. ExactJ2).
   Conventions checked numerically against the package on 8 Sep 2026
   (scratch script explore_untw.wl): sol["QDown"] equals the paper's
   q_i^down with its prefactor p_i^down to all digits; sol["QUp"] equals
   (-I) times the paper's displayed q_i^up with p_i^up = e^{-I Pi (M_i+1/2)}
   p_i^down.  Since sol["Omega"] equals the paper's Omega to all digits, the
   package convention is the one consistent with that Omega; the helpers
   below therefore carry the factor -I.
   ------------------------------------------------------------------ *)
j2UntwF[u_, h_] :=
  If[TrueQ[Im[u] >= -1/4],
    HypergeometricPFQ[{I u + 3/4, 1 - h, h}, {3/2, 1}, 1],
    -Cos[h Pi]/(2 h - 1) HypergeometricPFQ[{1 - h, h, 1/4 - I u}, {1/2, 1}, 1] -
      2/Sqrt[Pi] Sin[h Pi] Gamma[3/4 - I u]/Gamma[1/4 - I u] *
        HypergeometricPFQ[{1/2 + h, 3/2 - h, 3/4 - I u}, {3/2, 3/2}, 1]];

J2UntwistedQSeed[u_, h_] :=
  I Gamma[-I u + 3/4]/Gamma[-I u + 1/4] j2UntwF[u, h];

j2UntwM[h_] := {h - 1/2, 1/2 - h};
j2UntwPDown[i_, h_] := With[{m = j2UntwM[h][[i]]},
  Pi (2 h - 1) 4^(1/2 - m) Exp[I Pi m/2]/(Sin[2 Pi h] Gamma[1/2 - m])];
j2UntwPUp[i_, h_] := With[{m = j2UntwM[h][[i]]},
  (-I) j2UntwPDown[i, h] Exp[-I Pi (m + 1/2)]];   (* package convention *)
j2UntwSign = {-1, 1};

J2UntwistedQExact[u_, h_] :=
  Module[{qs = J2UntwistedQSeed[u, h], qsm = J2UntwistedQSeed[-u, h],
          thm = Tanh[Pi (u - 3 I/4)], cthm = Coth[Pi (u - 3 I/4)],
          thp = Tanh[Pi (u + 3 I/4)], cthp = Coth[Pi (u + 3 I/4)]},
    {Table[j2UntwPDown[i, h] ((j2UntwSign[[i]] I Cos[h Pi] - Sin[h Pi] cthm) qs + thm qsm), {i, 2}],
     Table[j2UntwPUp[i, h] (thp qs + (-j2UntwSign[[i]] I Cos[h Pi] - Sin[h Pi] cthp) qsm), {i, 2}]}];

J2UntwistedTowerExact[n_Integer?NonNegative, h_] :=
  Module[{dseed, qsm},
    (* q_seed'(x_n): the zero comes from 1/Gamma(-I u + 1/4) at -n, the
       3F2 is taken in its LHP form where its third parameter is -n *)
    dseed = Gamma[1/2 - n] (-1)^n n! (-Cos[Pi h]/(2 h - 1)) *
      HypergeometricPFQ[{-n, h, 1 - h}, {1/2, 1}, 1];
    qsm = J2UntwistedQSeed[I/4 + I n, h];
    {Table[j2UntwPDown[i, h] (-Sin[h Pi]/Pi) dseed, {i, 2}],
     Table[j2UntwPUp[i, h] (dseed/Pi - j2UntwSign[[i]] I Cos[Pi h] qsm), {i, 2}]}];

J2UntwistedOmegaExact[u_, h_] :=
  1/(Exp[2 Pi u] + I)^2 {
    {Exp[4 Pi u] + Exp[-2 I Pi h], I Exp[2 Pi u] 2^(3 - 4 h) Sin[Pi h] Gamma[h]/Gamma[1 - h]},
    {I Exp[2 Pi u] 2^(4 h - 1) Sin[Pi h] Gamma[1 - h]/Gamma[h], Exp[4 Pi u] + Exp[2 I Pi h]}};

J2UntwistedCExact[h_, hDot_: Automatic] :=
  With[{hd = If[hDot === Automatic, h, hDot]},
    2^(4 - 4 h - 4 hd) Sin[Pi h]/Sin[Pi hd] Gamma[h] Gamma[hd]/(Gamma[1 - h] Gamma[1 - hd])];

J2UntwistedXi4Exact[h_, hDot_: Automatic] :=
  With[{hd = If[hDot === Automatic, h, hDot]},
    With[{S = hd - h, Delta = h + hd}, (1 + S - Delta) (-1 + S + Delta)/4]];

BaxterDetOmega[uPts_List] :=
  Module[{hOm},
    checkChain[];
    hOm = Total[$bSpins];
    Table[
      Exp[2 Pi I hOm] Product[
        Sin[Pi ($bSpins[[a]] + I (u - $bThetas[[a]]))]/
        Sin[Pi (-$bSpins[[a]] + I (u - $bThetas[[a]]))], {a, 1, $bJ}],
      {u, uPts}]
  ];
BaxterDetOmega[u_ /; !ListQ[u]] := First[BaxterDetOmega[{u}]];

(* ---------- BaxterSolveOmega (mode 3: Wronskian Omega) ---------- *)

Options[BaxterSolveOmega] = {"ComplexTwist" -> False};

BaxterSolveOmega[maxN_Integer, nshift_Integer, Ndig_Integer,
                 phi_, hVal_, aFree_List, uPts_List, OptionsPattern[]] :=
Module[{nPts = Length[uPts], input, lines, omega, c1, c2, idx},
  checkChain[];
  If[TrueQ[OptionValue["ComplexTwist"]],
    Return[Lookup[
      BaxterSolveOmegaCT[maxN, nshift, Ndig, phi, hVal, aFree, uPts],
      "Omega"]]];
  input = buildCommonInput[Ndig, maxN, nshift, 3, phi, hVal, aFree] <>
          ToString[nPts] <> "\n" <>
          StringJoin[fmtComplex[#, Ndig] <> "\n" & /@ uPts];
  lines = runSolver[input];
  If[lines === $Failed, Return[$Failed]];
  omega = Table[Null, nPts];
  idx = 1;
  Do[
    omega[[k]] = {
      {parseComplexLine[lines[[idx]]], parseComplexLine[lines[[idx + 1]]]},
      {parseComplexLine[lines[[idx + 2]]], parseComplexLine[lines[[idx + 3]]]}
    };
    idx += 4;,
    {k, 1, nPts}
  ];
  {c1, c2} = parseCoeffLines[lines, maxN, idx];
  $bC1 = c1; $bC2 = c2;
  omega
];

(* ---------- BaxterGetCoeffs ---------- *)

BaxterGetCoeffs[] := {$bC1, $bC2};

(* ---------- MakeQLarge ---------- *)

MakeQLarge[phi_, hVal_] :=
Module[{maxN, Mval, del, del2},
  checkChain[];
  If[$bC1 === {}, Message[BSolver2D::nocoeffs]; Return[$Failed]];
  maxN = Length[$bC1];
  Mval = $bM;
  del  = hVal - ($bJ + Mval)/4;
  del2 = If[baxterUntwistedQ[phi], 1, 0] - hVal - ($bJ + Mval)/4;
  {
    Function[{u}, Evaluate[
      Exp[-phi u] u^del (1 + Sum[$bC1[[nn]] u^(-nn), {nn, 1, maxN}])
    ]],
    Function[{u}, Evaluate[
      Exp[phi u] u^del2 (1 + Sum[$bC2[[nn]] u^(-nn), {nn, 1, maxN}])
    ]]
  }
];

(* ---------- MakeDQLarge ---------- *)

MakeDQLarge[phi_, hVal_] :=
Module[{maxN, Mval, del1, del2, d1, d2},
  checkChain[];
  If[$bC1 === {}, Message[BSolver2D::nocoeffs]; Return[$Failed]];
  maxN = Length[$bC1];
  Mval = $bM;
  del1 = hVal - ($bJ + Mval)/4;
  del2 = If[baxterUntwistedQ[phi], 1, 0] - hVal - ($bJ + Mval)/4;
  (* Derivative coefficients: d_n = sigma*phi*c_n + (delta - n + 1)*c_{n-1}, c_0=1 *)
  d1 = Table[
    -phi $bC1[[n]] + (del1 - n + 1) If[n == 1, 1, $bC1[[n - 1]]],
    {n, 1, maxN}];
  d2 = Table[
    phi $bC2[[n]] + (del2 - n + 1) If[n == 1, 1, $bC2[[n - 1]]],
    {n, 1, maxN}];
  {
    Function[{u}, Evaluate[
      Exp[-phi u] u^del1 (-phi + Sum[d1[[nn]] u^(-nn), {nn, 1, maxN}])
    ]],
    Function[{u}, Evaluate[
      Exp[phi u] u^del2 (phi + Sum[d2[[nn]] u^(-nn), {nn, 1, maxN}])
    ]]
  }
];

(* ---------- Omega: Fourier fit, function, inverse, residues ---------- *)

(* Private helper: Fourier-fit the 2x2 connection matrix.
   Returns {bCoeff, wPole} where bCoeff[[i,j]] is a length-(J+1)
   list of Fourier coefficients, wPole[[a]] = Exp[2 Pi (theta_a - I s_a)].
   Poles of Omega come from P^-(u) = prod(u - theta_a - i*s_a). *)
(* Internal: choose nPts purely-imaginary probe points (exact rationals I*p/q)
   that are maximally far from poles of Omega (Im u = -Re[s_k] mod 1) and
   Omega^{-1} (Im u = +Re[s_k] mod 1) on the imaginary axis.
   Accepts exact symbolic theta/spin values so all arithmetic is rational:
   the returned points are exact rationals I*(p/q), never floating-point. *)
bsolOmegaProbePoints[nPts_Integer, thExact_List, spExact_List] :=
  Module[{J = Length[thExact], axSites, poleIm, du, poleFrac,
          allFracs, gaps, bestIdx, offset},
    du = 1/nPts;  (* exact rational *)
    (* Only sites with Re[theta]=0 can put poles on the imaginary axis *)
    axSites = Select[Range[J], PossibleZeroQ[Re[thExact[[#]]]] &];
    poleIm = If[axSites === {}, {},
      Flatten @ Table[
        {Mod[ Re[spExact[[k]]], 1],   (* Omega^{-1} pole: Im u = +s_k *)
         Mod[-Re[spExact[[k]]], 1]},  (* Omega pole:      Im u = -s_k mod 1 *)
        {k, axSites}]];
    If[poleIm === {},
      Return[Table[I*(k + 1/2)*du, {k, 0, nPts - 1}]]];
    (* Reduce all poles into one cell [0, du); find the largest gap *)
    poleFrac = Sort[DeleteDuplicates[Mod[poleIm, du],
                                     PossibleZeroQ[#1 - #2] &]];
    allFracs = Sort[Join[poleFrac, {0, du}]];
    gaps     = Differences[allFracs];
    bestIdx  = First[Ordering[gaps, -1]];
    offset   = allFracs[[bestIdx]] + gaps[[bestIdx]]/2;  (* midpoint of best gap *)
    Table[I*(offset + k*du), {k, 0, nPts - 1}]
  ];

Options[omegaFourierFit] = {"ComplexTwist" -> False};
omegaFourierFit[maxN_Integer, nshift_Integer, Ndig_Integer,
                phi_, hVal_, aFree_List, OptionsPattern[]] :=
Module[{J = $bJ, nPts, uPts, omList, w, wPole, denomW, mat, rhs,
        bCoeff, thN, spN},
  nPts = J + 1;
  uPts = bsolOmegaProbePoints[nPts, $bThetas, $bSpins];
  omList = BaxterSolveOmega[maxN, nshift, Ndig, phi, hVal, aFree, uPts,
                            "ComplexTwist" -> OptionValue["ComplexTwist"]];
  If[omList === $Failed, Return[$Failed]];
  thN = N[$bThetas, Ndig];
  spN = N[$bSpins, Ndig];
  w = Table[N[Exp[2 Pi uPts[[k]]], Ndig], {k, 1, nPts}];
  wPole = Table[N[Exp[2 Pi (thN[[a]] - I spN[[a]])], Ndig], {a, 1, J}];
  denomW = Table[Product[w[[k]] - wPole[[a]], {a, 1, J}], {k, 1, nPts}];
  mat = Table[w[[k]]^n, {k, 1, nPts}, {n, 0, J}];
  bCoeff = Table[Null, {2}, {2}];
  Do[
    rhs = Table[omList[[k, i, j]] denomW[[k]], {k, 1, nPts}];
    bCoeff[[i, j]] = LinearSolve[mat, rhs],
    {i, 1, 2}, {j, 1, 2}
  ];
  {bCoeff, wPole}
];

(* Private helper: fit Omega^{-1} in the same rational Fourier basis.
   Poles of Omega^{-1} are at theta_a + I*s_a (zeros of det Omega),
   i.e. wPoleInv[[a]] = Exp[2 Pi (theta_a + I*s_a)]. *)
Options[omegaInvFourierFit] = {"ComplexTwist" -> False};
omegaInvFourierFit[maxN_Integer, nshift_Integer, Ndig_Integer,
                   phi_, hVal_, aFree_List, OptionsPattern[]] :=
Module[{J = $bJ, nPts, uPts, omF, omInvList, thN, spN, w,
        wPoleInv, denomW, mat, rhs, bCoeff},
  nPts = J + 1;
  uPts = bsolOmegaProbePoints[nPts, $bThetas, $bSpins];
  omF = MakeOmegaFunction[maxN, nshift, Ndig, phi, hVal, aFree,
                          "ComplexTwist" -> OptionValue["ComplexTwist"]];
  If[omF === $Failed, Return[$Failed]];
  omInvList = Table[Inverse[omF[N[uPts[[k]], Ndig]]], {k, 1, nPts}];
  thN = N[$bThetas, Ndig];
  spN = N[$bSpins, Ndig];
  w = Table[N[Exp[2 Pi uPts[[k]]], Ndig], {k, 1, nPts}];
  wPoleInv = Table[N[Exp[2 Pi (thN[[a]] + I spN[[a]])], Ndig], {a, 1, J}];
  denomW = Table[Product[w[[k]] - wPoleInv[[a]], {a, 1, J}], {k, 1, nPts}];
  mat = Table[w[[k]]^n, {k, 1, nPts}, {n, 0, J}];
  bCoeff = Table[Null, {2}, {2}];
  Do[
    rhs = Table[omInvList[[k, i, j]] denomW[[k]], {k, 1, nPts}];
    bCoeff[[i, j]] = LinearSolve[mat, rhs],
    {i, 1, 2}, {j, 1, 2}
  ];
  {bCoeff, wPoleInv}
];

Options[MakeOmegaFunction] = {"ComplexTwist" -> False};
MakeOmegaFunction[maxN_Integer, nshift_Integer, Ndig_Integer,
                  phi_, hVal_, aFree_List, OptionsPattern[]] :=
Module[{J = $bJ, bCoeff, wPole, fit},
  checkChain[];
  fit = omegaFourierFit[maxN, nshift, Ndig, phi, hVal, aFree,
                        "ComplexTwist" -> OptionValue["ComplexTwist"]];
  If[fit === $Failed, Return[$Failed]];
  {bCoeff, wPole} = fit;
  With[{b11 = bCoeff[[1,1]], b12 = bCoeff[[1,2]],
        b21 = bCoeff[[2,1]], b22 = bCoeff[[2,2]],
        wp = wPole, JJ = J},
    Function[{u}, Evaluate[
      Module[{ww = Exp[2 Pi u], dd},
        dd = Product[ww - wp[[a]], {a, 1, JJ}];
        {{Sum[b11[[nn + 1]] ww^nn, {nn, 0, JJ}]/dd, Sum[b12[[nn + 1]] ww^nn, {nn, 0, JJ}]/dd},
         {Sum[b21[[nn + 1]] ww^nn, {nn, 0, JJ}]/dd, Sum[b22[[nn + 1]] ww^nn, {nn, 0, JJ}]/dd}}
      ]
    ]]
  ]
];

Options[MakeOmegaInvFunction] = {"ComplexTwist" -> False};
MakeOmegaInvFunction[maxN_Integer, nshift_Integer, Ndig_Integer,
                     phi_, hVal_, aFree_List, OptionsPattern[]] :=
Module[{J = $bJ, bCoeff, wPoleInv, fit},
  checkChain[];
  fit = omegaInvFourierFit[maxN, nshift, Ndig, phi, hVal, aFree,
                           "ComplexTwist" -> OptionValue["ComplexTwist"]];
  If[fit === $Failed, Return[$Failed]];
  {bCoeff, wPoleInv} = fit;
  With[{b11 = bCoeff[[1,1]], b12 = bCoeff[[1,2]],
        b21 = bCoeff[[2,1]], b22 = bCoeff[[2,2]],
        wp = wPoleInv, JJ = J},
    Function[{u}, Evaluate[
      Module[{ww = Exp[2 Pi u], dd},
        dd = Product[ww - wp[[a]], {a, 1, JJ}];
        {{Sum[b11[[nn+1]] ww^nn, {nn,0,JJ}]/dd, Sum[b12[[nn+1]] ww^nn, {nn,0,JJ}]/dd},
         {Sum[b21[[nn+1]] ww^nn, {nn,0,JJ}]/dd, Sum[b22[[nn+1]] ww^nn, {nn,0,JJ}]/dd}}
      ]
    ]]
  ]
];

MakeOmegaResidues[maxN_Integer, nshift_Integer, Ndig_Integer,
                  phi_, hVal_, aFree_List] :=
Module[{J = $bJ, bCoeff, wPole, fit, omRes, omResInv},
  checkChain[];
  fit = omegaFourierFit[maxN, nshift, Ndig, phi, hVal, aFree];
  If[fit === $Failed, Return[$Failed]];
  {bCoeff, wPole} = fit;
  omRes = Table[
    Module[{wa = wPole[[a]], numIJ, denomProd},
      denomProd = Product[wa - wPole[[c]], {c, DeleteCases[Range[J], a]}];
      Table[
        numIJ = Sum[bCoeff[[i, j]][[n + 1]] wa^n, {n, 0, J}];
        numIJ / (2 Pi wa denomProd),
        {i, 1, 2}, {j, 1, 2}
      ]
    ],
    {a, 1, J}
  ];
  (* Residues of Omega^{-1} at its poles theta_a + I*s_a (zeros of det Omega).
     Uses the same rational-fit formula with wPoleInv = Exp[2Pi(theta_a+I*s_a)]. *)
  Module[{bCoeffInv, wPoleInv, fitInv, denomProdInv},
    fitInv = omegaInvFourierFit[maxN, nshift, Ndig, phi, hVal, aFree];
    {bCoeffInv, wPoleInv} = fitInv;
    omResInv = Table[
      Module[{wa = wPoleInv[[a]], numIJ, denomProdI},
        denomProdI = Product[wa - wPoleInv[[c]], {c, DeleteCases[Range[J], a]}];
        Table[
          numIJ = Sum[bCoeffInv[[i, j]][[n + 1]] wa^n, {n, 0, J}];
          numIJ / (2 Pi wa denomProdI),
          {i, 1, 2}, {j, 1, 2}
        ]
      ],
      {a, 1, J}
    ]
  ];
  {omRes, omResInv}
];

(* Internal helper: expand qLarge[uBase + signM*I*m] in 1/m for large m, factoring
   out the exponential and power-of-m so the remainder is a plain polynomial in 1/m.
   sigma = -1 for q1 (e^{-phi*u}), sigma = +1 for q2 (e^{+phi*u}).
   Returns {prefactor, delta, coeffList} where coeffList has Length[cList]+1 entries and:
     qLarge[uBase + signM*I*m]
       ≈ prefactor * Exp[signM*sigma*I*phi*m] * m^delta
         * (coeffList[[1]] + coeffList[[2]]/m + ... + coeffList[[n+1]]/m^n)   *)
bsolExpandQLargeTail[cList_List, sigma_, phi_, delta_, uBase_, signM_] :=
  Module[{n = Length[cList], x, f, ser, pre},
    pre = Exp[sigma * phi * uBase] * (signM * I)^delta;
    (* With x=1/m, u = uBase+signM*I*m = signM*I*m*(1 + uBase*x/(signM*I)),
       so 1/u^k = (-signM*I*x)^k / (1 + uBase*x/(signM*I))^k
       [using 1/(signM*I) = -signM*I for signM=±1]
       f(x) = qLarge[uBase + signM*I/x] / (pre * (1/x)^delta), expanded around x=0 *)
    f = (1 + uBase * x / (signM * I))^delta *
        (1 + Sum[cList[[k]] * (-signM * I * x)^k /
                 (1 + uBase * x / (signM * I))^k, {k, 1, n}]);
    ser = CoefficientList[Normal[Series[f, {x, 0, n}]], x];
    {pre, delta, ser}
  ];

BaxterResiduesUp[maxN_Integer, nshift_Integer, Ndig_Integer,
                 phi_, hVal_, aFree_List] :=
Module[{J = $bJ, omRes, omResInv, residues, tails},
  checkChain[];
  {omRes, omResInv} = MakeOmegaResidues[maxN, nshift, Ndig, phi, hVal, aFree];
  If[omRes === $Failed, Return[$Failed]];
  residues = Table[
    Module[{uBase = $bThetas[[a]] + I (1 - $bSpins[[a]]), qdn},
      (* Poles of q^up are at theta_a + I*(1-s_a) + I*m  (poles of Omega). *)
      (* For s_a=1/2: theta_a+I*(1-s_a) = theta_a+I*s_a, but NOT in general! *)
      qdn = BaxterSolveDown[maxN, nshift, Ndig, phi, hVal, aFree, uBase];
      If[qdn === $Failed, Return[$Failed]];
      Table[omRes[[a]] . {qdn[[1, n + 1]], qdn[[2, n + 1]]}, {n, 0, nshift}]
    ],
    {a, 1, J}
  ];
  (* Tails: asymptotic form e^{...m} * m^delta * poly(1/m)
     Up: u = uBase + I*m,  uBase = theta_a + I*(1-s_a)
     q1 ~ pre1*Exp[-I*phi*m]*m^del1*(..), q2 ~ pre2*Exp[I*phi*m]*m^del2*(..)
     omRes[[a]] matrix mixes q1 and q2 for each output component qi *)
  Module[{del1 = hVal - ($bJ + $bM)/4,
          del2 = If[baxterUntwistedQ[phi], 1, 0] - hVal - ($bJ + $bM)/4,
          nTerms = Length[$bC1]},
    tails = Table[
      Module[{uBase = $bThetas[[a]] + I (1 - $bSpins[[a]]), m,
              pre1, dum1, d1, pre2, dum2, d2, body},
        {pre1, dum1, d1} = bsolExpandQLargeTail[$bC1, -1, phi, del1, uBase, +1];
        {pre2, dum2, d2} = bsolExpandQLargeTail[$bC2, +1, phi, del2, uBase, +1];
        body = Table[
          omRes[[a, qi, 1]] * pre1 * Exp[-I * phi * m] * m^del1 * (d1 . (m^-Range[0, nTerms]))
        + omRes[[a, qi, 2]] * pre2 * Exp[I * phi * m] * m^del2 * (d2 . (m^-Range[0, nTerms])),
        {qi, 1, 2}];
        Function @@ {m, body}
      ],
      {a, 1, J}
    ]
  ];
  {residues, tails}
];

BaxterResiduesDown[maxN_Integer, nshift_Integer, Ndig_Integer,
                   phi_, hVal_, aFree_List] :=
Module[{J = $bJ, omRes, omResInv, residues, tails, qL1, qL2},
  checkChain[];
  {omRes, omResInv} = MakeOmegaResidues[maxN, nshift, Ndig, phi, hVal, aFree];
  If[omRes === $Failed, Return[$Failed]];
  residues = Table[
    Module[{uBase = $bThetas[[a]] + I $bSpins[[a]], qup},
      qup = BaxterSolveUp[maxN, nshift, Ndig, phi, hVal, aFree, uBase];
      If[qup === $Failed, Return[$Failed]];
      Table[omResInv[[a]] . {qup[[1, n + 1]], qup[[2, n + 1]]}, {n, 1, nshift}]
    ],
    {a, 1, J}
  ];
  (* Tails: asymptotic form e^{...m} * m^delta * poly(1/m)
     Down: u = uBase - I*m  =>  q1 ~ pre1*Exp[I*phi*m]*m^del1*(..), q2 ~ pre2*Exp[-I*phi*m]*m^del2*(..)
     omResInv[[a]] matrix mixes q1 and q2 for each output component qi *)
  Module[{del1 = hVal - ($bJ + $bM)/4,
          del2 = If[baxterUntwistedQ[phi], 1, 0] - hVal - ($bJ + $bM)/4,
          nTerms = Length[$bC1]},
    tails = Table[
      Module[{uBase = $bThetas[[a]] + I $bSpins[[a]], m,
              pre1, dum1, d1, pre2, dum2, d2, body},
        {pre1, dum1, d1} = bsolExpandQLargeTail[$bC1, -1, phi, del1, uBase, -1];
        {pre2, dum2, d2} = bsolExpandQLargeTail[$bC2, +1, phi, del2, uBase, -1];
        body = Table[
          omResInv[[a, qi, 1]] * pre1 * Exp[I * phi * m] * m^del1 * (d1 . (m^-Range[0, nTerms]))
        + omResInv[[a, qi, 2]] * pre2 * Exp[-I * phi * m] * m^del2 * (d2 . (m^-Range[0, nTerms])),
        {qi, 1, 2}];
        Function @@ {m, body}
      ],
      {a, 1, J}
    ]
  ];
  {residues, tails}
];

(* ---------- BaxterAutoTune ---------- *)

BaxterAutoTune[Ndig_Integer,
               phi_, hVal_, aFree_List,
               u_, precGoal_Integer, direction_String:"down"] :=
Module[{refMaxN, refNshift, refRes, qRef1, qRef2, maxNList, results = {},
        bestTime = Infinity, best = $Failed, solver},
  checkChain[];
  solver = If[direction === "up", BaxterSolveUp, BaxterSolveDown];

  refMaxN   = Max[120, 2 precGoal];
  refNshift = Max[100, 2 precGoal];
  refRes = solver[refMaxN, refNshift, Ndig, phi, hVal, aFree, u];
  If[refRes === $Failed, Message[BaxterAutoTune::ref]; Return[$Failed]];
  qRef1 = refRes[[1, 1]];
  qRef2 = refRes[[2, 1]];

  maxNList = Select[{5, 10, 15, 20, 30, 40, 60, 80, 100}, # <= refMaxN &];

  Do[
    Module[{lo = 1, hi = refNshift, mid, res, timing, digits, found = False},
      While[lo <= hi,
        mid = Floor[(lo + hi) / 2];
        {timing, res} = AbsoluteTiming[
          solver[maxN, mid, Ndig, phi, hVal, aFree, u]];
        If[res === $Failed, lo = mid + 1; Continue[]];
        Module[{q1 = res[[1, 1]], q2 = res[[2, 1]], err1, err2, err},
          err1 = If[qRef1 == 0, Abs[q1], Abs[(q1 - qRef1)/qRef1]];
          err2 = If[qRef2 == 0, Abs[q2], Abs[(q2 - qRef2)/qRef2]];
          err  = Max[err1, err2];
          digits = If[err > 0, Floor[-Log10[err]], Ndig];
          If[digits >= precGoal,
            hi = mid - 1; found = True,
            lo = mid + 1
          ];
        ];
      ];
      If[found,
        Module[{optShift = lo, t, r, d, e1, e2, e},
          {t, r} = AbsoluteTiming[
            solver[maxN, optShift, Ndig, phi, hVal, aFree, u]];
          If[r =!= $Failed,
            e1 = If[qRef1 == 0, Abs[r[[1,1]]], Abs[(r[[1,1]] - qRef1)/qRef1]];
            e2 = If[qRef2 == 0, Abs[r[[2,1]]], Abs[(r[[2,1]] - qRef2)/qRef2]];
            e  = Max[e1, e2];
            d  = If[e > 0, Floor[-Log10[e]], Ndig];
            If[d >= precGoal,
              AppendTo[results,
                <|"maxN" -> maxN, "nshift" -> optShift, "timing" -> t, "digits" -> d|>];
              If[t < bestTime, bestTime = t;
                best = <|"maxN" -> maxN, "nshift" -> optShift, "timing" -> t, "digits" -> d|>];
            ];
          ];
        ];
      ];
    ],
    {maxN, maxNList}
  ];

  If[best === $Failed,
    Message[BaxterAutoTune::none, precGoal]; $Failed,
    best
  ]
];

(* ========================================================================
   BaxterSolveOnshell (mode 6: Newton / mode 7: Levenberg-Marquardt)

   Method → "Newton" (default): square Newton with FD Jacobian (mode 6).
   Method → "LM": Levenberg-Marquardt with analytic c elimination (mode 7).
     - c is solved analytically as argmin ||F(c)||² for each (aFree, aFreeDot).
     - Jacobian uses only real FD; imaginary column free by Cauchy-Riemann.
     - Uses ALL 4*nEqPts equations (overdetermined, normal equations).
     - Good default: ≥ J eval points (more than Newton minimum).
   ======================================================================== *)

Options[BaxterSolveOnshell] = {
  "Spin" -> 0,
  "MaxIterations" -> 10,
  "TargetPrecision" -> 20,
  "EvalPoints" -> Automatic,
  "FiniteDiffEps" -> Automatic,
  "Method" -> "LM",
  "ComplexTwist" -> False
};

BaxterSolveOnshell[maxN_Integer, nshift_Integer, Ndig_Integer,
                   phi_, hVal_, aFreeIni_List, aFreeDotIni_List, cIni_,
                   opts : OptionsPattern[]] :=
Module[{spinS, maxIter, targetPrec, fdEps, uPts, nFree, nEqPts,
        input, lines, idx, nIter, residNorm, aFreeOut, aFreeDotOut, cOut,
        gluingRes, nVars, nActive, method, modeNum, baseMode, nResOut, ct,
        ndigE, maxNE, afIni, afdIni},
  checkChain[];
  ct = TrueQ[OptionValue["ComplexTwist"]];
  spinS      = OptionValue["Spin"];
  maxIter    = OptionValue["MaxIterations"];
  targetPrec = OptionValue["TargetPrecision"];
  fdEps      = OptionValue["FiniteDiffEps"];
  uPts       = OptionValue["EvalPoints"];
  method     = OptionValue["Method"];
  nFree = $bJ - 1;
  afIni = baxterCanonicalAFree[phi, hVal, aFreeIni, $bJ, $bThetas, $bSpins];
  afdIni = baxterCanonicalAFree[phi, hVal + spinS, aFreeDotIni,
    $bJ, $bThetas, $bSpins];
  If[MemberQ[{afIni, afdIni}, $Failed], Return[$Failed]];
  nActive = If[baxterUntwistedQ[phi], Max[0, $bJ - 2], nFree];

  If[fdEps === Automatic, fdEps = 10^(-Floor[Ndig/2])];

  (* Default evaluation points: the pole-avoiding grid, NOT a naive I k/(n+1).
     Omega has poles at theta_a + I(1-s_a) and Omega^-1 at theta_a + I s_a; for a
     chain with Re[theta_a] = 0 those sit ON the imaginary axis, and the naive grid
     lands straight on them (s_a = 1/4, nReq = 3 gives I/4 and 3I/4, both poles).
     bsolOmegaProbePoints picks the largest gap instead, and reduces to the naive
     grid when no pole is on the axis. *)
  Which[
    method === "LM",
      (* LM: c is eliminated analytically, use more eval points by default *)
      modeNum = 7;
      If[uPts === Automatic,
        With[{nReq = Max[1, Ceiling[(2 nActive + 1)/4]] + $bJ},
          uPts = bsolOmegaProbePoints[nReq, $bThetas, $bSpins]]],
    True,
      (* Newton: need square Jacobian — Ceiling[(2*nFree+1)/4] eval points *)
      modeNum = 6;
      If[uPts === Automatic,
        With[{nReq = Max[1, Ceiling[(2 nActive + 1)/4]]},
          uPts = bsolOmegaProbePoints[nReq, $bThetas, $bSpins]]]
  ];
  nEqPts = Length[uPts];

  (* Complex twist: mode + 100 selects the complex-twist Omega inside the
     Newton/LM loop, and the working precision / truncation order are scaled
     with nshift exactly as in BaxterSolveOmegaCT. *)
  {ndigE, maxNE} = If[ct,
    bsolCTParams[Ndig, maxN, nshift, phi, bsolUScale[uPts]],
    {Ndig, maxN}];
  If[ct, modeNum += 100];

  (* Build input for mode modeNum (protocol identical for 6 and 7) *)
  input = StringJoin[
    ToString[ndigE], "\n",
    ToString[$bJ], "\n",
    ToString[maxNE], "\n",
    ToString[nshift], "\n",
    ToString[modeNum], "\n",
    fmtComplex[phi, ndigE], "\n",
    fmtComplex[hVal, ndigE], "\n",
    Sequence @@ (fmtComplex[#, ndigE] <> "\n" & /@ $bThetas),
    Sequence @@ (fmtComplex[#, ndigE] <> "\n" & /@ $bSpins),
    (* mode 6/7 extra inputs *)
    ToString[spinS], "\n",
    Sequence @@ (fmtComplex[#, ndigE] <> "\n" & /@ N[afIni, ndigE + 5]),
    Sequence @@ (fmtComplex[#, ndigE] <> "\n" & /@ N[afdIni, ndigE + 5]),
    fmtComplex[cIni, ndigE], "\n",
    ToString[nEqPts], "\n",
    Sequence @@ (fmtComplex[#, ndigE] <> "\n" & /@ N[uPts, ndigE + 5]),
    ToString[maxIter], "\n",
    realToDecimal[N[10^(-targetPrec), ndigE + 5], ndigE], "\n",
    realToDecimal[N[fdEps, ndigE + 5], ndigE], "\n"
  ];

  lines = runSolver[input];
  If[lines === $Failed, Return[$Failed]];

  (* Parse output *)
  (* Mode 6 outputs Min[nVars, 4*nEqPts] residuals; mode 7 outputs all 4*nEqPts *)
  nVars   = 2 nActive + 1;
  baseMode = Mod[modeNum, 100];
  nResOut = If[baseMode === 7, 4 nEqPts, Min[nVars, 4 nEqPts]];
  idx = 1;
  nIter       = ToExpression[lines[[idx]]]; idx++;
  residNorm   = parseComplexLine[lines[[idx]]]; idx++;
  residNorm   = Re[residNorm];
  aFreeOut    = Table[parseComplexLine[lines[[idx++]]], {nFree}];
  aFreeDotOut = Table[parseComplexLine[lines[[idx++]]], {nFree}];
  cOut        = parseComplexLine[lines[[idx++]]];
  gluingRes   = Table[parseComplexLine[lines[[idx++]]], {nResOut}];

  <|"aFree" -> aFreeOut, "aFreeDot" -> aFreeDotOut, "c" -> cOut,
    "Iterations" -> nIter, "Residual" -> residNorm,
    "GluingResiduals" -> gluingRes|>
];

(* ========================================================================
   BaxterChain + BaxterSolution: object-oriented API with lazy caching
   ======================================================================== *)

BaxterChain[J_Integer, thetas_List, spins_List] :=
  Module[{M},
    If[Length[thetas] =!= J,
      Message[BaxterSetChain::blen, "thetas", Length[thetas], J]; Return[$Failed]];
    If[Length[spins] =!= J,
      Message[BaxterSetChain::blen, "spins", Length[spins], J]; Return[$Failed]];
    M = 4 Total[spins] - J;
    <|"J" -> J, "thetas" -> thetas, "spins" -> spins, "M" -> M|>
  ];

(* Global store: $bsolStore[id] holds the mutable state for each solution object *)
$bsolStore = <||>;

bsolComputeHash[chain_Association, phi_, h_, aFree_List,
                maxN_Integer, nshift_Integer, Ndig_Integer] :=
  Hash[{chain, phi, h, aFree, maxN, nshift, Ndig}];

(* Set the global chain state ($bJ, $bThetas, ...) from a stored solution *)
bsolSetChain[id_] :=
  Module[{c = $bsolStore[id]["chain"]},
    BaxterSetChain[c["J"], c["thetas"], c["spins"]]
  ];

(* True if key is in the store and was computed under the current paramHash *)
bsolCacheValid[id_, key_String] :=
  Module[{cached = Lookup[$bsolStore[id], key, None]},
    cached =!= None && cached[[1]] === $bsolStore[id]["paramHash"]
  ];

(* Drop all lazy-cached entries from the store *)
bsolClearCache[id_] :=
  ($bsolStore[id] = KeyDrop[$bsolStore[id],
    {"coeffsCache", "qLargeCache", "dqLargeCache", "omegaCache",
     "omegaInvCache", "omegaResCache", "residuesUpCache",
     "residuesDownCache", "dottedCache", "xiCache", "dxiCache",
     "shadowWaveNormCache", "partialShadowCache", "splitterDataCache",
     "ellSplitterCache"}];
   $bsolBilinearProductCache = <||>;
   $bsolBilinearCppCache = <||>);

(* Ensure $bC1, $bC2 (and $bJ, $bM) are populated for this solution.
   Uses cached coefficients when valid; otherwise runs BaxterSolve once
   at a large imaginary point and caches the result. *)
bsolRestoreCoeffs[id_] :=
  Module[{s = $bsolStore[id], ph},
    ph = s["paramHash"];
    bsolSetChain[id];
    If[bsolCacheValid[id, "coeffsCache"],
      {$bC1, $bC2} = $bsolStore[id]["coeffsCache"][[2]],
      BaxterSolve[s["maxN"], s["Ndig"], s["phi"], s["h"], s["aFree"],
                  {I (s["maxN"] + 50)}];
      $bsolStore[id] = Association[$bsolStore[id],
        "coeffsCache" -> {ph, {$bC1, $bC2}}]
    ]
  ];

BaxterSolution::hbarint =
  "hDot - h = `1` is not an integer.  The conformal spin S = hDot - h must be an \
integer: it is what makes the coordinate wavefunction single-valued at the particle \
points, and what the twisted asymptotics of the dotted sector assume.";

BaxterSolutionObj::deprspin =
  "The spin-based API `1` is deprecated. Use the explicit {h,hDot} constructor, \
sol[\"hDot\"], or sol[\"SetParam\"][\"hDot\"->value] instead.";

(* Finite-precision equal weights subtract to 0``p rather than the exact integer
   0.  Spectral continuation necessarily uses such weights, so canonicalise a
   numerically integral spin while still rejecting genuinely non-integral data. *)
bsolCanonicalSpin[x_] := Module[{xn, nearest, tol, p},
  If[IntegerQ[x], Return[x]];
  If[!NumericQ[x], Return[$Failed]];
  xn = N[x]; nearest = Round[Re[xn]];
  p = Precision[xn];
  tol = If[p === MachinePrecision, 10^-10,
    10^(-Max[10, Floor[If[p === Infinity, 20, p]/2]])];
  If[Abs[xn - nearest] <= tol, nearest, $Failed]];

Options[BaxterSolution] = {"ComplexTwist" -> False, "SmallTwist" -> Automatic};

(* Small real twist: the two twisted solutions are separated at the seed only
   by the factor e^{2 phi nshift}, so the accuracy of the whole Omega
   construction is controlled by phi*nshift, not by nshift alone.  The
   recipe that continues on-shell branches down to phi = 1/50 (CLAUDE.md,
   J2N2UntwistingFit.wb) is nshift = Ceiling[21/|phi|] with a short
   asymptotic series.  "SmallTwist" -> Automatic applies it for
   0 < |phi| < 3/10 (real phi only); True applies it at every non-zero real
   twist; a positive number kappa replaces the constant 21; False leaves the
   supplied maxN/nshift untouched.  The series length is capped at the
   optimal truncation order ~ 2|phi| nshift (never below 12; the same rule
   as bsolCTParams), because extra terms of the asymptotic series make
   things worse.  Measured (8 Sep 2026, h=9/10, phi=1/50, u=1/5+37i/100):
   kappa 21 and 42 give Omega to 3e-14 relative, while the unadjusted
   (maxN 60, nshift 40) object is off by 1e15. *)
bsolSmallTwistParams[phi_, maxN_Integer, nshift_Integer, opt_] :=
  Module[{ph, kappa, ns, mn, active},
    If[opt === False || baxterUntwistedQ[phi], Return[{maxN, nshift, False}]];
    ph = N[phi, 30];
    If[!NumericQ[ph] || !TrueQ[Chop[Im[ph], 10^-25] == 0],
      Return[{maxN, nshift, False}]];
    ph = Abs[Re[ph]];
    kappa = Which[
      opt === Automatic || opt === True, 21,
      NumericQ[opt] && Positive[opt], opt,
      True, Return[{maxN, nshift, False}]];
    active = opt === True || NumericQ[opt] || ph < 3/10;
    If[!active, Return[{maxN, nshift, False}]];
    ns = Max[nshift, Ceiling[kappa/ph]];
    mn = Min[maxN, Max[12, Floor[2 ph ns]]];
    {mn, ns, ns =!= nshift || mn =!= maxN}
  ];

BaxterSolution[chain_Association, phi_, hArg_, aFree_List,
               maxN0_Integer, nshift0_Integer, Ndig_Integer,
  OptionsPattern[]] :=
  Module[{id = Unique["bsol$"], h, hb, spinS, aCanon, maxN, nshift, stApplied,
          ct = TrueQ[OptionValue["ComplexTwist"]]},
    {maxN, nshift, stApplied} =
      bsolSmallTwistParams[phi, maxN0, nshift0, OptionValue["SmallTwist"]];
    If[!And @@ (KeyExistsQ[chain, #] & /@ {"J", "thetas", "spins", "M"}),
      Message[BaxterSolution::badchain]; Return[$Failed]];
    (* {h,hDot} is the primary API. A scalar h remains shorthand for {h,h};
       the internally stored difference is an implementation detail. *)
    {h, hb} = If[ListQ[hArg] && Length[hArg] === 2, hArg, {hArg, hArg}];
    spinS = Simplify[hb - h];
    With[{canon = bsolCanonicalSpin[spinS]},
      If[canon === $Failed,
        Message[BaxterSolution::hbarint, spinS]; Return[$Failed],
        spinS = canon]];
    aCanon = baxterCanonicalAFree[phi, h, aFree, chain["J"],
      chain["thetas"], chain["spins"]];
    If[aCanon === $Failed, Return[$Failed]];
    $bsolStore[id] = <|
      "chain"     -> chain,
      "phi"       -> phi,
      "h"         -> h,
      "spin"      -> spinS,
      "aFree"     -> aCanon,
      "maxN"      -> maxN,
      "nshift"    -> nshift,
      "Ndig"      -> Ndig,
      "complexTwist" -> ct,
      "smallTwist" -> <|"Applied" -> stApplied, "Option" -> OptionValue["SmallTwist"],
                        "Supplied" -> {maxN0, nshift0}, "Effective" -> {maxN, nshift}|>,
      "paramHash" -> Hash[{bsolComputeHash[chain, phi, h, aCanon, maxN, nshift, Ndig], ct}]
    |>;
    BaxterSolutionObj[id]
  ];

(* ------ Parameter accessors ------ *)
BaxterSolutionObj[id_]["chain"]   := $bsolStore[id]["chain"]
BaxterSolutionObj[id_]["phi"]     := $bsolStore[id]["phi"]
BaxterSolutionObj[id_]["h"]       := $bsolStore[id]["h"]
BaxterSolutionObj[id_]["hDot"]    := $bsolStore[id]["h"] + Lookup[$bsolStore[id], "spin", 0]
BaxterSolutionObj[id_]["hbar"]    := BaxterSolutionObj[id]["hDot"]   (* deprecated alias *)
BaxterSolutionObj[id_]["aFree"]   := $bsolStore[id]["aFree"]
BaxterSolutionObj[id_]["maxN"]    := $bsolStore[id]["maxN"]
BaxterSolutionObj[id_]["nshift"]  := $bsolStore[id]["nshift"]
BaxterSolutionObj[id_]["Ndig"]    := $bsolStore[id]["Ndig"]
BaxterSolutionObj[id_]["ComplexTwist"] := TrueQ[Lookup[$bsolStore[id], "complexTwist", False]]
BaxterSolutionObj[id_]["SmallTwist"] :=
  Lookup[$bsolStore[id], "smallTwist",
    <|"Applied" -> False, "Option" -> False,
      "Supplied" -> {$bsolStore[id]["maxN"], $bsolStore[id]["nshift"]},
      "Effective" -> {$bsolStore[id]["maxN"], $bsolStore[id]["nshift"]}|>]
BaxterSolutionObj[id_]["WaveNormalization"] :=
  If[$bsolStore[id]["chain"]["J"] === 3,
    Lookup[$bsolStore[id], "waveNormalization", 1],
    Message[BaxterSolutionObj::wavenormj, $bsolStore[id]["chain"]["J"]]; $Failed]
BaxterSolutionObj[id_]["Params"]  :=
  KeyDrop[$bsolStore[id],
    {"coeffsCache", "qLargeCache", "dqLargeCache", "omegaCache",
     "omegaInvCache", "omegaResCache", "residuesUpCache",
     "residuesDownCache", "dottedCache", "xiCache", "dxiCache",
     "partialShadowCache"}]

(* ------ Direct solver methods: always call through to C++, no caching ------ *)
BaxterSolutionObj[id_]["QAsym"][uPts_List] :=
  Module[{s = $bsolStore[id]},
    bsolSetChain[id];
    BaxterSolve[s["maxN"], s["Ndig"], s["phi"], s["h"], s["aFree"], uPts]
  ]

BaxterSolutionObj[id_]["QDown"][u_] :=
  Module[{s = $bsolStore[id]},
    bsolSetChain[id];
    BaxterSolveDown[s["maxN"], s["nshift"], s["Ndig"],
                    s["phi"], s["h"], s["aFree"], u]
  ]

BaxterSolutionObj[id_]["QUp"][u_] :=
  Module[{s = $bsolStore[id]},
    bsolSetChain[id];
    BaxterSolveUp[s["maxN"], s["nshift"], s["Ndig"],
                  s["phi"], s["h"], s["aFree"], u]
  ]

(* Partial shadow transforms.  A subset of sites is changed as
     s_a -> 1-s_a  (a in sites),
   while theta, h and the transfer polynomial remain exactly fixed.  The
   Gamma products implement Eq. (partial-shadow-q-map) of the notes and the
   phases preserve the unit-leading large-u normalisation.  The global shadow
   methods below are the special case sites=Range[J]. *)
BaxterSolutionObj::badshadowset =
  "Partial-shadow sites `1` must be a duplicate-free list of integers from 1 through J=`2`.";

bsolPartialShadowSites[id_, sites_] :=
  Module[{J = $bsolStore[id]["chain"]["J"]},
    If[!ListQ[sites] || !DuplicateFreeQ[sites] ||
       !AllTrue[sites, IntegerQ[#] && 1 <= # <= J &],
      Message[BaxterSolutionObj::badshadowset, sites, J]; Return[$Failed]];
    Sort[sites]];

bsolPartialShadowSpins[id_, sites_] :=
  Module[{ss = $bsolStore[id]["chain"]["spins"]},
    ReplacePart[ss, Thread[sites -> (1 - ss[[sites]])]]];

bsolPartialShadowKappa[id_, sites_] :=
  Total[2 $bsolStore[id]["chain"]["spins"][[sites]] - 1];

bsolPartialShadowMu[id_, sites_, "down", u_] :=
  Module[{c = $bsolStore[id]["chain"]},
    Product[
      Gamma[c["spins"][[a]] - I (u - c["thetas"][[a]])]/
       Gamma[1 - c["spins"][[a]] - I (u - c["thetas"][[a]])],
      {a, sites}]];

bsolPartialShadowMu[id_, sites_, "up", u_] :=
  Module[{c = $bsolStore[id]["chain"]},
    Product[
      Gamma[c["spins"][[a]] + I (u - c["thetas"][[a]])]/
       Gamma[1 - c["spins"][[a]] + I (u - c["thetas"][[a]])],
      {a, sites}]];

bsolQPartialShadowGrid[id_, sitesArg_, "down", u_] :=
  Module[{sites = bsolPartialShadowSites[id, sitesArg], q, n, factors},
    If[sites === $Failed, Return[$Failed]];
    q = BaxterSolutionObj[id]["QDown"][u];
    If[q === $Failed, Return[$Failed]];
    n = $bsolStore[id]["nshift"];
    factors = Exp[I Pi bsolPartialShadowKappa[id, sites]/2]
      Table[bsolPartialShadowMu[id, sites, "down", u + I k], {k, 0, n}];
    q ConstantArray[factors, 2]];

bsolQPartialShadowGrid[id_, sitesArg_, "up", u_] :=
  Module[{sites = bsolPartialShadowSites[id, sitesArg], q, n, factors},
    If[sites === $Failed, Return[$Failed]];
    q = BaxterSolutionObj[id]["QUp"][u];
    If[q === $Failed, Return[$Failed]];
    n = $bsolStore[id]["nshift"];
    factors = Exp[-I Pi bsolPartialShadowKappa[id, sites]/2]
      Table[bsolPartialShadowMu[id, sites, "up", u - I k], {k, 0, n}];
    q ConstantArray[factors, 2]];

BaxterSolutionObj[id_]["QPartialShadowDown"][sites_List][u_] :=
  bsolQPartialShadowGrid[id, sites, "down", u]

BaxterSolutionObj[id_]["QPartialShadowUp"][sites_List][u_] :=
  bsolQPartialShadowGrid[id, sites, "up", u]

bsolShadowSpins[id_] := 1 - $bsolStore[id]["chain"]["spins"];

bsolShadowKappa[id_] :=
  2 Total[$bsolStore[id]["chain"]["spins"]] -
    $bsolStore[id]["chain"]["J"];

bsolShadowMu[id_, "down", u_] :=
  Module[{c = $bsolStore[id]["chain"]},
    Product[
      Gamma[c["spins"][[a]] - I (u - c["thetas"][[a]])]/
       Gamma[1 - c["spins"][[a]] - I (u - c["thetas"][[a]])],
      {a, 1, c["J"]}]];

bsolShadowMu[id_, "up", u_] :=
  Module[{c = $bsolStore[id]["chain"]},
    Product[
      Gamma[c["spins"][[a]] + I (u - c["thetas"][[a]])]/
       Gamma[1 - c["spins"][[a]] + I (u - c["thetas"][[a]])],
      {a, 1, c["J"]}]];

bsolQShadowGrid[id_, "down", u_] :=
  bsolQPartialShadowGrid[id, Range[$bsolStore[id]["chain"]["J"]], "down", u];

bsolQShadowGrid[id_, "up", u_] :=
  bsolQPartialShadowGrid[id, Range[$bsolStore[id]["chain"]["J"]], "up", u];

BaxterSolutionObj[id_]["QShadowDown"][u_] :=
  bsolQShadowGrid[id, "down", u]

BaxterSolutionObj[id_]["QShadowUp"][u_] :=
  bsolQShadowGrid[id, "up", u]

(* Return a genuine solution object on the partially shadowed chain.  This is
   useful because bilinearProduct insists that its two arguments have the same
   chain.  No quantisation is performed: the original transfer coefficients
   are copied.  At zero twist the final Casimir coefficient is re-derived by
   the constructor; it is unchanged because s(s-1) is shadow invariant. *)
bsolPartialShadowObject[id_, sitesArg_] :=
  Module[{sites = bsolPartialShadowSites[id, sitesArg], s, cache, key, spins,
          chain, aInput, obj, J, sourceOS},
    If[sites === $Failed, Return[$Failed]];
    If[sites === {}, Return[BaxterSolutionObj[id]]];
    s = $bsolStore[id]; J = s["chain"]["J"];
    sourceOS = Lookup[s, "onshell", None];
    key = {s["paramHash"], sites,
      If[sourceOS === None, None, Hash[sourceOS]]};
    cache = Lookup[s, "partialShadowCache", <||>];
    If[KeyExistsQ[cache, sites] && cache[sites][[1]] === key,
      Return[cache[sites][[2]]]];
    spins = bsolPartialShadowSpins[id, sites];
    chain = BaxterChain[J, s["chain"]["thetas"], spins];
    aInput = If[baxterUntwistedQ[s["phi"]],
      Take[s["aFree"], Max[0, J - 2]], s["aFree"]];
    obj = BaxterSolution[chain, s["phi"],
      {s["h"], s["h"] + Lookup[s, "spin", 0]}, aInput,
      s["maxN"], s["nshift"], s["Ndig"],
      "ComplexTwist" -> TrueQ[Lookup[s, "complexTwist", False]]];
    If[obj === $Failed, Return[$Failed]];
    (* A representation change must preserve the complete physical state, not
       only its undotted transfer polynomial.  If the source already carries
       dotted charges and a gluing constant, attach the same strict data to
       the mixed-chain object.  SetOnshell recomputes cFromOmega on the new
       representation while retaining the source c used in Q_+. *)
    If[sourceOS =!= None && sourceOS[[1]] === bsolOnshellKey[id],
      obj["SetOnshell"][sourceOS[[2]]]];
    cache = Association[cache, sites -> {key, obj}];
    $bsolStore[id] = Association[$bsolStore[id], "partialShadowCache" -> cache];
    obj];

BaxterSolutionObj[id_]["PartialShadow"][sites_List] :=
  bsolPartialShadowObject[id, sites]

(* Canonical exponential reference/tree state on the current chain.  It is
   determined by q1(u)=Exp[-phiRef u], hence
     tRef = Exp[-I phiRef] PPlus + Exp[I phiRef] PMinus,
   and hRef=Total[spins].  Rebuilding this state after changing a site
   representation is essential: it is not obtained by Gamma-shadowing the
   reference state of the old representation. *)
bsolReferenceAFree[chain_Association, phiRef_] :=
  Module[{u, coeffs, J = chain["J"], tRef},
    tRef = Expand[
      Exp[-I phiRef] Product[
        u - chain["thetas"][[a]] + I chain["spins"][[a]], {a, 1, J}] +
      Exp[I phiRef] Product[
        u - chain["thetas"][[a]] - I chain["spins"][[a]], {a, 1, J}]];
    coeffs = CoefficientList[tRef, u];
    Take[coeffs, Max[0, J - 1]]];

bsolReferenceObject[id_, phiRef_] :=
  Module[{s = $bsolStore[id], chain, hRef, aRef},
    chain = s["chain"];
    hRef = Total[chain["spins"]];
    aRef = bsolReferenceAFree[chain, phiRef];
    If[baxterUntwistedQ[phiRef],
      aRef = Take[aRef, Max[0, chain["J"] - 2]]];
    BaxterSolution[chain, phiRef, {hRef, hRef}, aRef,
      s["maxN"], s["nshift"], s["Ndig"],
      "ComplexTwist" -> TrueQ[Lookup[s, "complexTwist", False]]]];

BaxterSolutionObj[id_]["Reference"][phiRef_] :=
  bsolReferenceObject[id, phiRef]

(* Strict one-leg splitter reduction at arbitrary chain length.

   Channel 1 is evaluated on the original chain at site 1.  Channel k>1 is
   evaluated at site k on the exact partial-shadow chain {1,k}; its exponential
   tree is rebuilt on that mixed representation.  The normalized terminal
   Barnes residue gives signs {1,-1,...,-1}.  No coordinate-wavefunction value
   or fitted normalization enters here. *)
bsolSplitterData[id_, phiRef_] := Module[
  {st = $bsolStore[id], os, cache, key, J, base, channel, tree, treeDot,
   undotted, dotted, values, signs, amplitude, x0, bottom, channels, result},
  os = bsolOnshell[id];
  If[os === $Failed, Return[$Failed]];
  key = {st["paramHash"], Hash[os], phiRef};
  cache = Lookup[st, "splitterDataCache", <||>];
  If[KeyExistsQ[cache, key], Return[cache[key]]];
  J = st["chain"]["J"];
  base = BaxterSolutionObj[id];
  values = Table[
    channel = If[k === 1, base, base["PartialShadow"][{1, k}]];
    If[channel === $Failed, Return[$Failed]];
    tree = channel["Reference"][phiRef];
    treeDot = channel["Reference"][-phiRef];
    undotted = bilinearProduct[channel, tree, k,
      "poles" -> "down", "measure" -> "down", "measureAt" -> {k},
      "qs" -> "downup"];
    dotted = bilinearProduct[channel["Dotted"], treeDot, k,
      "poles" -> "down", "measure" -> "down", "measureAt" -> {k},
      "qs" -> "updown"];
    If[MemberQ[{undotted, dotted}, $Failed], Return[$Failed]];
    undotted[[1, 1]] dotted[[1, 1]] +
      os["c"] undotted[[2, 1]] dotted[[2, 1]],
    {k, 1, J}];
  signs = Join[{1}, ConstantArray[-1, J - 1]];
  amplitude = signs . values;
  x0 = st["chain"]["thetas"][[1]] - I st["chain"]["spins"][[1]];
  bottom = -base["QPlus"][x0, x0]/Gamma[1 - 2 st["chain"]["spins"][[1]]]^2;
  channels = Table[
    <|"Channel" -> k, "ShadowedSites" -> If[k === 1, {}, {1, k}],
      "ActiveSite" -> k, "Coefficient" -> signs[[k]],
      "Value" -> values[[k]]|>, {k, 1, J}];
  result = <|"J" -> J, "ProbePhi" -> phiRef, "ProbeZ" -> Exp[I phiRef],
    "Channels" -> channels, "Values" -> values, "Coefficients" -> signs,
    "Amplitude" -> amplitude, "BottomResidue" -> bottom,
    "NormalizedRatio" -> amplitude/bottom,
    "Convention" -> "B1-Sum[k=2..J,Bk]; local one-site measures; strict partial shadows and rebuilt trees"|>;
  cache[key] = result;
  $bsolStore[id] = Association[$bsolStore[id], "splitterDataCache" -> cache];
  result
]

BaxterSolutionObj[id_]["SplitterData"][phiRef_] := bsolSplitterData[id, phiRef]
BaxterSolutionObj[id_]["SplitterBlocks"][phiRef_] := bsolSplitterData[id, phiRef]["Values"]
BaxterSolutionObj[id_]["SplitterAmplitude"][phiRef_] := bsolSplitterData[id, phiRef]["Amplitude"]
BaxterSolutionObj[id_]["SplitterRatio"][phiRef_] := bsolSplitterData[id, phiRef]["NormalizedRatio"]

(* ------------------------------------------------------------------
   General (J, ell) splitting state.

   Probe:   Psi(z,...,z,0,...,0) with ell legs on sites 1..ell, z=Exp[I phiZ].
   Chambers are labelled by the terminal set K (|K|=ell); the mixed chain
   shadows S_K = {1..ell} xor K.  Each chamber is an ell x ell determinant of

     M^K_{bc} = -Sum_{a in K} k^down_a Sum_i Gamma_ii
                <qdot_i^up, udot^b zbar^{I udot}>_a <q_i^down, u^c z^{I u}>_a ,

   the brackets carrying the measure restricted to the sites of K on the
   chain A^{S_K}, with the exponential reference rebuilt there.  All chambers
   enter with coefficient +1; the alternating signs of the one-leg formula are
   carried by k^down.  The normalisation is the same determinant with only the
   vacuum level kept, in closed form.

   ell=1 reproduces SplitterRatio; ell=J is the state-reference overlap;
   ell=0 is 1.  See sec:short-long-general-Jell of the SoV notes. ------ *)

bsolEllChambers[J_Integer, l_Integer] :=
  {#, Sort[Complement[Union[Range[l], #], Intersection[Range[l], #]]]} & /@
    Subsets[Range[J], {l}]

bsolEllSpins[id_, S_List] := MapIndexed[
  If[MemberQ[S, First[#2]], 1 - #1, #1] &, $bsolStore[id]["chain"]["spins"]]

(* residue at theta_a - I(sigma_a+n) of the lower measure restricted to K *)
bsolEllRes[th_List, sg_List, a_Integer, n_Integer, K_List] :=
  Module[{x = th[[a]] - I (sg[[a]] + n)},
   I (-1)^n/(n! Gamma[1 - 2 sg[[a]] - n]) Product[
     If[b === a, 1,
      Gamma[sg[[b]] - I (x - th[[b]])]/Gamma[1 - sg[[b]] - I (x - th[[b]])]],
     {b, K}]]

(* measure-conversion coefficient with the spectator product taken over K *)
bsolEllKDown[th_List, sg_List, a_Integer, K_List] :=
  -I Gamma[2 sg[[a]]] Gamma[1 - 2 sg[[a]]] Product[
    If[b === a, 1,
     Sin[Pi (sg[[b]] - sg[[a]] - I (th[[a]] - th[[b]]))]/
      Sin[Pi (sg[[b]] + sg[[a]] + I (th[[a]] - th[[b]]))]], {b, K}]

bsolEllChamberMatrix[id_, K_List, S_List, phiZ_] := Module[
  {l = Length[K], th = $bsolStore[id]["chain"]["thetas"], sg, cs, gam,
   tree, treeDot, up, dn},
  sg = bsolEllSpins[id, S];
  cs = If[S === {}, BaxterSolutionObj[id], BaxterSolutionObj[id]["PartialShadow"][S]];
  If[cs === $Failed, Return[$Failed]];
  gam = DiagonalMatrix[{1, bsolOnshell[id]["c"]}];
  tree = cs["Reference"][phiZ]; treeDot = cs["Reference"][-phiZ];
  If[MemberQ[{tree, treeDot}, $Failed], Return[$Failed]];
  up = Association[Table[a -> Table[
      bilinearProduct[cs, tree, a, "poles" -> "down", "measure" -> "down",
       "measureAt" -> Sort[K], "insertion" -> c, "qs" -> "downup"],
      {c, 0, l - 1}], {a, K}]];
  dn = Association[Table[a -> Table[
      bilinearProduct[cs["Dotted"], treeDot, a, "poles" -> "down",
       "measure" -> "down", "measureAt" -> Sort[K], "insertion" -> b,
       "qs" -> "updown"], {b, 0, l - 1}], {a, K}]];
  If[!FreeQ[{up, dn}, $Failed], Return[$Failed]];
  Table[-Sum[bsolEllKDown[th, sg, a, K] Sum[
      gam[[i, i]] dn[a][[b + 1]][[i, 1]] up[a][[c + 1]][[i, 1]], {i, 2}], {a, K}],
   {b, 0, l - 1}, {c, 0, l - 1}]]

(* the ordinary chamber with only the vacuum level kept, in closed form:
   Delta Deltadot Product[-k r rdot QPlus] over the ell leg sites *)
bsolEllNormalisation[id_, l_Integer] := Module[
  {K = Range[l], th = $bsolStore[id]["chain"]["thetas"],
   sg = $bsolStore[id]["chain"]["spins"], x, sol = BaxterSolutionObj[id]},
  If[l === 0, Return[1]];
  x = Table[th[[a]] - I sg[[a]], {a, K}];
  Product[x[[j]] - x[[i]], {i, l - 1}, {j, i + 1, l}]^2 Product[
    -bsolEllKDown[th, sg, a, K] bsolEllRes[th, sg, a, 0, K]^2 *
     sol["QPlus"][x[[a]], x[[a]]], {a, K}]]

BaxterSolutionObj::ellrange =
  "The number of legs `1` must satisfy 0 <= ell <= J = `2`.";

bsolEllSplitterData[id_, phiZ_, l_Integer] := Module[
  {st, os, cache, key, J, chambers, mats, dets, th, norm, result},
  st = $bsolStore[id];
  J = st["chain"]["J"];
  If[l < 0 || l > J, Message[BaxterSolutionObj::ellrange, l, J]; Return[$Failed]];
  os = bsolOnshell[id];
  If[os === $Failed, Return[$Failed]];
  key = {st["paramHash"], Hash[os], phiZ, l};
  cache = Lookup[st, "ellSplitterCache", <||>];
  If[KeyExistsQ[cache, key], Return[cache[key]]];
  chambers = bsolEllChambers[J, l];
  mats = Table[
    With[{m = bsolEllChamberMatrix[id, c[[1]], c[[2]], phiZ]},
     If[m === $Failed, Return[$Failed], m]], {c, chambers}];
  dets = If[l === 0, {1}, Det /@ mats];
  th = $bsolStore[id]["chain"]["thetas"];
  norm = bsolEllNormalisation[id, l];
  result = <|"J" -> J, "Ell" -> l, "ProbePhi" -> phiZ, "ProbeZ" -> Exp[I phiZ],
    "Chambers" -> Table[<|"Terminal" -> chambers[[k, 1]],
       "Shadowed" -> chambers[[k, 2]], "Coefficient" -> 1,
       "Matrix" -> mats[[k]],
       "KDown" -> Table[bsolEllKDown[th, bsolEllSpins[id, chambers[[k, 2]]], a,
          chambers[[k, 1]]], {a, chambers[[k, 1]]}],
       "Determinant" -> dets[[k]]|>, {k, Length[chambers]}],
    "Determinants" -> dets, "Amplitude" -> Total[dets],
    "Normalisation" -> norm, "NormalizedRatio" -> Total[dets]/norm,
    "Convention" ->
     "Sum over |K|=ell of Det M^K with S_K = {1..ell} xor K, all coefficients +1; \
k^down weights included; normalised by the vacuum level of the ordinary chamber"|>;
  cache[key] = result;
  $bsolStore[id] = Association[$bsolStore[id], "ellSplitterCache" -> cache];
  result]

BaxterSolutionObj[id_]["EllSplitterData"][phiZ_, l_Integer] :=
  bsolEllSplitterData[id, phiZ, l]
BaxterSolutionObj[id_]["EllSplitterChambers"][phiZ_, l_Integer] :=
  bsolEllSplitterData[id, phiZ, l]["Chambers"]
BaxterSolutionObj[id_]["EllSplitterRatio"][phiZ_, l_Integer] :=
  bsolEllSplitterData[id, phiZ, l]["NormalizedRatio"]
BaxterSolutionObj[id_]["SplitterData"][phiRef_, l_Integer] :=
  bsolEllSplitterData[id, phiRef, l]
BaxterSolutionObj[id_]["SplitterRatio"][phiRef_, l_Integer] :=
  bsolEllSplitterData[id, phiRef, l]["NormalizedRatio"]

BaxterSolutionObj[id_]["DQDown"][u_] :=
  Module[{s = $bsolStore[id]},
    bsolSetChain[id];
    BaxterSolveDDown[s["maxN"], s["nshift"], s["Ndig"],
                     s["phi"], s["h"], s["aFree"], u]
  ]

BaxterSolutionObj[id_]["DQUp"][u_] :=
  Module[{s = $bsolStore[id]},
    bsolSetChain[id];
    BaxterSolveDUp[s["maxN"], s["nshift"], s["Ndig"],
                   s["phi"], s["h"], s["aFree"], u]
  ]

(* ------ Lazy cached methods ------ *)

BaxterSolutionObj[id_]["Coeffs"] :=
  (bsolRestoreCoeffs[id]; $bsolStore[id]["coeffsCache"][[2]])

BaxterSolutionObj[id_]["QLarge"] :=
  Module[{ph = $bsolStore[id]["paramHash"], result},
    If[bsolCacheValid[id, "qLargeCache"],
      $bsolStore[id]["qLargeCache"][[2]],
      bsolRestoreCoeffs[id];
      result = MakeQLarge[$bsolStore[id]["phi"], $bsolStore[id]["h"]];
      $bsolStore[id] = Association[$bsolStore[id],
        "qLargeCache" -> {ph, result}];
      result
    ]
  ]

BaxterSolutionObj[id_]["DQLarge"] :=
  Module[{ph = $bsolStore[id]["paramHash"], result},
    If[bsolCacheValid[id, "dqLargeCache"],
      $bsolStore[id]["dqLargeCache"][[2]],
      bsolRestoreCoeffs[id];
      result = MakeDQLarge[$bsolStore[id]["phi"], $bsolStore[id]["h"]];
      $bsolStore[id] = Association[$bsolStore[id],
        "dqLargeCache" -> {ph, result}];
      result
    ]
  ]

BaxterSolutionObj[id_]["Omega"] :=
  Module[{s = $bsolStore[id], ph, result},
    ph = s["paramHash"];
    If[bsolCacheValid[id, "omegaCache"],
      $bsolStore[id]["omegaCache"][[2]],
      bsolSetChain[id];
      result = MakeOmegaFunction[s["maxN"], s["nshift"], s["Ndig"],
                                  s["phi"], s["h"], s["aFree"],
                                  "ComplexTwist" -> BaxterSolutionObj[id]["ComplexTwist"]];
      $bsolStore[id] = Association[$bsolStore[id],
        "omegaCache" -> {ph, result}];
      result
    ]
  ]

BaxterSolutionObj[id_]["OmegaInv"] :=
  Module[{s = $bsolStore[id], ph, result},
    ph = s["paramHash"];
    If[bsolCacheValid[id, "omegaInvCache"],
      $bsolStore[id]["omegaInvCache"][[2]],
      bsolSetChain[id];
      result = MakeOmegaInvFunction[s["maxN"], s["nshift"], s["Ndig"],
                                     s["phi"], s["h"], s["aFree"],
                                     "ComplexTwist" -> BaxterSolutionObj[id]["ComplexTwist"]];
      $bsolStore[id] = Association[$bsolStore[id],
        "omegaInvCache" -> {ph, result}];
      result
    ]
  ]

BaxterSolutionObj[id_]["OmegaCT"][uPts_List] :=
  Module[{s = $bsolStore[id]},
    bsolSetChain[id];
    BaxterSolveOmegaCT[s["maxN"], s["nshift"], s["Ndig"],
                       s["phi"], s["h"], s["aFree"], uPts]
  ]
BaxterSolutionObj[id_]["OmegaCT"][u_ /; !ListQ[u]] :=
  First[BaxterSolutionObj[id]["OmegaCT"][{u}]]

BaxterSolutionObj[id_]["OmegaResidues"] :=
  Module[{s = $bsolStore[id], ph, result},
    ph = s["paramHash"];
    If[bsolCacheValid[id, "omegaResCache"],
      $bsolStore[id]["omegaResCache"][[2]],
      bsolSetChain[id];
      result = MakeOmegaResidues[s["maxN"], s["nshift"], s["Ndig"],
                                  s["phi"], s["h"], s["aFree"]];
      $bsolStore[id] = Association[$bsolStore[id],
        "omegaResCache" -> {ph, result}];
      result
    ]
  ]

BaxterSolutionObj[id_]["ResiduesUp"] :=
  Module[{s = $bsolStore[id], ph, result},
    ph = s["paramHash"];
    If[bsolCacheValid[id, "residuesUpCache"],
      $bsolStore[id]["residuesUpCache"][[2]],
      bsolSetChain[id];
      result = BaxterResiduesUp[s["maxN"], s["nshift"], s["Ndig"],
                                 s["phi"], s["h"], s["aFree"]];
      $bsolStore[id] = Association[$bsolStore[id],
        "residuesUpCache" -> {ph, result}];
      result
    ]
  ]

BaxterSolutionObj[id_]["ResiduesDown"] :=
  Module[{s = $bsolStore[id], ph, result},
    ph = s["paramHash"];
    If[bsolCacheValid[id, "residuesDownCache"],
      $bsolStore[id]["residuesDownCache"][[2]],
      bsolSetChain[id];
      result = BaxterResiduesDown[s["maxN"], s["nshift"], s["Ndig"],
                                    s["phi"], s["h"], s["aFree"]];
      $bsolStore[id] = Association[$bsolStore[id],
        "residuesDownCache" -> {ph, result}];
      result
    ]
  ]

(* ------ Help / index-convention reference ------ *)

$bsolMethodHelp = <|
  "QDown" ->
    "sol[\"QDown\"][u]  \[LongDash]  downshift grid (seeded from the upper half-plane).\n" <>
    "Returns a 2\[Times](nshift+1) matrix:\n" <>
    "  result[[qi, n]]  =  q_qi( u + I*(n-1) ),   qi=1 or 2,  n=1..nshift+1\n" <>
    "  \[DoubleLongRightArrow] result[[All,1]] = {q1(u), q2(u)}\n" <>
    "  \[DoubleLongRightArrow] result[[1,1]]   = q1(u),  result[[2,1]] = q2(u)",
  "QUp" ->
    "sol[\"QUp\"][u]  \[LongDash]  upshift grid (seeded from the lower half-plane).\n" <>
    "Returns a 2\[Times](nshift+1) matrix:\n" <>
    "  result[[qi, n]]  =  q_qi( u - I*(n-1) ),   qi=1 or 2,  n=1..nshift+1\n" <>
    "  \[DoubleLongRightArrow] result[[All,1]] = {q1(u), q2(u)}\n" <>
    "Note: q^up = Omega(u) . q^down  (same q-functions, different recursion direction).",
  "QShadowDown" ->
    "sol[\"QShadowDown\"][u]  \[LongDash]  canonically normalised q^down grid for the shadow chain.\n" <>
    "Uses the exact map qTilde^down = Exp[I Pi kappa/2] mu_s^down q^down,\n" <>
    "with kappa = 2 Total[s]-J.  It has site spins 1-s_a, the original thetas,\n" <>
    "twist and transfer polynomial, and the same 2 x (nshift+1) layout as QDown.",
  "QShadowUp" ->
    "sol[\"QShadowUp\"][u]  \[LongDash]  canonically normalised q^up grid for the shadow chain.\n" <>
    "Uses qTilde^up = Exp[-I Pi kappa/2] mu_s^up q^up and has the same\n" <>
    "2 x (nshift+1) layout as QUp.",
  "QPartialShadowDown" ->
    "sol[\"QPartialShadowDown\"][sites][u]  \[LongDash]  exact unit-leading q^down grid after shadowing only the listed sites.\n" <>
    "The map is a Gamma multiplier of sol[\"QDown\"] and performs no new spectral solve.",
  "QPartialShadowUp" ->
    "sol[\"QPartialShadowUp\"][sites][u]  \[LongDash]  exact unit-leading q^up grid after shadowing only the listed sites.\n" <>
    "The map is a Gamma multiplier of sol[\"QUp\"] and performs no new spectral solve.",
  "PartialShadow" ->
    "sol[\"PartialShadow\"][sites]  \[LongDash]  a BaxterSolution object on the chain with s_a -> 1-s_a at exactly those sites.\n" <>
    "It keeps theta, twist, {h,hDot} and the complete transfer polynomial fixed.\n" <>
    "Attached on-shell dotted charges and c are propagated and included in the cache key.\n" <>
    "Use the returned object in bilinearProduct together with another object transformed by the same site subset.",
  "Reference" ->
    "sol[\"Reference\"][phiRef]  \[LongDash]  the canonical exponential reference/tree solution on sol's current chain.\n" <>
    "It sets hRef=Total[spins], q1(u)=Exp[-phiRef u], and derives tRef(u)=Exp[-I phiRef] PPlus(u)+Exp[I phiRef] PMinus(u).\n" <>
    "After PartialShadow, call Reference on the returned mixed-chain object; do not Gamma-transform a reference from the old chain.",
  "SplitterData" ->
    "sol[\"SplitterData\"][phiRef]  \[LongDash]  strict one-leg splitter reduction at arbitrary J.\n" <>
    "SCOPE: this is the ell=1 case in the BARE convention -- the blocks omit their k^down weight and the\n" <>
    "coefficients are {1,-1,...,-1}.  That convention does NOT generalise: at ell>=2 the sites of one chamber\n" <>
    "carry different k^down, so there is no bare block, and carrying the sign pattern over naively is wrong by\n" <>
    "tens of percent.  For any ell use sol[\"EllSplitterData\"][phiRef, ell], whose ell=1 NormalizedRatio\n" <>
    "agrees with SplitterRatio exactly.\n" <>
    "Returns Channels, Values, Coefficients={1,-1,...,-1}, Amplitude, BottomResidue and NormalizedRatio.\n" <>
    "Channel 1 uses the original chain at site 1; channel k>1 uses PartialShadow[{1,k}] at site k.\n" <>
    "Every exponential tree is rebuilt on its channel chain.  The formula is residue-derived and uses no coordinate fit.\n" <>
    "The solution must carry attached on-shell dotted charges and gluing c.",
  "SplitterBlocks" ->
    "sol[\"SplitterBlocks\"][phiRef] returns the J canonical qq block values from SplitterData.",
  "SplitterAmplitude" ->
    "sol[\"SplitterAmplitude\"][phiRef] returns B1-Sum[k=2..J,Bk].",
  "SplitterRatio" ->
    "sol[\"SplitterRatio\"][phiRef] divides SplitterAmplitude by the exact channel-1 bottom residue.\n" <>
    "It is directly comparable with PsiCompanion(z,0,...,0)/PsiCompanion(0,...,0), z=Exp[I phiRef].\n" <>
    "sol[\"SplitterRatio\"][phiRef, ell] is the general ell-leg ratio; see EllSplitterData.",
  "EllSplitterData" ->
    "sol[\"EllSplitterData\"][phiRef, ell]  \[LongDash]  the general (J, ell) splitting state,\n" <>
    "i.e. PsiCompanion(z,...,z,0,...,0)/PsiCompanion(0,...,0) with ell legs on sites 1..ell, z=Exp[I phiRef].\n" <>
    "Chambers are labelled by the terminal set K with |K|=ell; the mixed chain shadows S_K = {1..ell} xor K,\n" <>
    "and each chamber is the ell x ell determinant of\n" <>
    "  M^K_{bc} = -Sum_{a in K} k^down_a Sum_i Gamma_ii <qdot_i^up, udot^b zbar^{I udot}>_a <q_i^down, u^c z^{I u}>_a,\n" <>
    "the brackets using measureAt->K on PartialShadow[S_K] with its independently rebuilt Reference.\n" <>
    "ALL chambers enter with coefficient +1: the alternating signs of the one-leg formula are carried by k^down,\n" <>
    "whose one-site ordinary/shadow ratio is exactly -1.  The normalisation is the same determinant with only the\n" <>
    "vacuum level kept, evaluated in closed form by Cauchy-Binet.\n" <>
    "Special cases: ell=0 gives 1; ell=1 agrees with SplitterRatio; ell=J is the state-reference overlap,\n" <>
    "which has no shadow tower at all because the exponential reference is entire.\n" <>
    "Returns J, Ell, ProbePhi, ProbeZ, Chambers, Determinants, Amplitude, Normalisation, NormalizedRatio.\n" <>
    "The chamber list at 0<ell<J is derived modulo the line-independence assumption of\n" <>
    "app:short-long-general-ell-proof; it is verified against the coordinate solver at J=1,2,3.",
  "EllSplitterChambers" ->
    "sol[\"EllSplitterChambers\"][phiRef, ell] returns the C(J,ell) chamber records from EllSplitterData.",
  "EllSplitterRatio" ->
    "sol[\"EllSplitterRatio\"][phiRef, ell] is the normalised ratio from EllSplitterData.",
  "DQDown" ->
    "sol[\"DQDown\"][u]  \[LongDash]  downshift grid + u-derivative simultaneously.\n" <>
    "Returns {q1grid, q2grid, dq1grid, dq2grid},  each a list of length nshift+1.\n" <>
    "  qkgrid[[n]]  = q_k( u + I*(n-1) ),   dqkgrid[[n]] = \[PartialD]_u q_k at u+I*(n-1)",
  "DQUp" ->
    "sol[\"DQUp\"][u]  \[LongDash]  upshift grid + u-derivative simultaneously.\n" <>
    "Returns {q1grid, q2grid, dq1grid, dq2grid},  each a list of length nshift+1.\n" <>
    "  qkgrid[[n]]  = q_k( u - I*(n-1) ),   dqkgrid[[n]] = \[PartialD]_u q_k at u-I*(n-1)",
  "ResiduesDown" ->
    "sol[\"ResiduesDown\"]  \[LongDash]  residues of q^down at LHP poles.\n" <>
    "Returns {residues, tails}.\n" <>
    "\n" <>
    "  residues[[a, m, qi]]\n" <>
    "    a  = site index  (1..J, same order as chain thetas/spins)\n" <>
    "    m  = Matsubara level  (1..nshift)  \[LongDash]  index 1 = first LHP pole\n" <>
    "    qi = q-function index  (1 or 2)\n" <>
    "    value = Res_{u = theta_a + I*s_a - I*m}  q_qi^down(u)\n" <>
    "\n" <>
    "  Pole locations:\n" <>
    "    residues[[a, 1, qi]]  \[LongDash]  theta_a + I*s_a - I     (first LHP pole, m=1)\n" <>
    "    residues[[a, m, qi]]  \[LongDash]  theta_a + I*s_a - I*m\n" <>
    "\n" <>
    "  tails[[a]] = Function[m,...] for m > nshift  (symbolic large-m tail)\n" <>
    "    tails[[a]][m][[qi]] matches residues[[a, m, qi]] at m = nshift\n" <>
    "\n" <>
    "  Epsilon test:\n" <>
    "    ep = 1/10^7;\n" <>
    "    ep * sol[\"QDown\"][theta_a + I*s_a - I*m + ep][[qi, 1]] - residues[[a, m, qi]]  (* ~ep^2 *)",
  "ResiduesUp" ->
    "sol[\"ResiduesUp\"]  \[LongDash]  residues of q^up at UHP poles (+ in-strip pole).\n" <>
    "Returns {residues, tails}.\n" <>
    "\n" <>
    "  residues[[a, m+1, qi]]\n" <>
    "    a  = site index  (1..J, same order as chain thetas/spins)\n" <>
    "    m  = 0, 1, ..., nshift   (index 1 = in-strip pole m=0, index 2 = first UHP pole)\n" <>
    "    qi = q-function index  (1 or 2)\n" <>
    "    value = Res_{u = theta_a + I*(1-s_a) + I*m}  q_qi^up(u)\n" <>
    "\n" <>
    "  Pole origin: Omega has poles at theta_a + I*(1-s_a);  q^up = Omega . q^down.\n" <>
    "  WARNING: theta_a+I*(1-s_a) != theta_a+I*s_a for generic s_a (e.g. s_a=1/3)!\n" <>
    "           Only for half-integer s_a=1/2 do they coincide.\n" <>
    "\n" <>
    "  Pole locations (s_a=1/3 example: 1-s_a=2/3):\n" <>
    "    residues[[a, 1, qi]]  \[LongDash]  theta_a + I*(1-s_a)       (in-strip, m=0)\n" <>
    "    residues[[a, 2, qi]]  \[LongDash]  theta_a + I*(1-s_a) + I   (first UHP pole, m=1)\n" <>
    "    residues[[a, m+1, qi]]  \[LongDash]  theta_a + I*(1-s_a) + I*m\n" <>
    "\n" <>
    "  tails[[a]] = Function[m,...] for m > nshift  (symbolic large-m tail)\n" <>
    "    tails[[a]][m][[qi]] matches residues[[a, m+1, qi]] at m = nshift\n" <>
    "\n" <>
    "  Epsilon test:\n" <>
    "    ep = 1/10^7;\n" <>
    "    ep * sol[\"QUp\"][theta_a + I*(1-s_a) + I*m + ep][[qi, 1]] - residues[[a, m+1, qi]]  (* ~ep^2 *)\n" <>
    "\n" <>
    "  NOTE: indexing differs from ResiduesDown:\n" <>
    "    ResiduesDown: residues[[a, m, qi]],   m=1..nshift   (no in-strip pole)\n" <>
    "    ResiduesUp:   residues[[a, m+1, qi]], m=0..nshift   (index 1 = in-strip pole)",
  "OmegaResidues" ->
    "sol[\"OmegaResidues\"]  \[LongDash]  residue matrices of Omega and Omega^-1.\n" <>
    "Returns {omRes, omResInv}.\n" <>
    "  omRes[[a]]     = 2\[Times]2 matrix  Res_{u = theta_a + I*(1-s_a)}  Omega(u)\n" <>
    "  omResInv[[a]]  = 2\[Times]2 matrix  Res_{u = theta_a + I*s_a}      Omega^-1(u)\n" <>
    "  a = site index  (1..J)",
  "Omega" ->
    "sol[\"Omega\"]  \[LongDash]  fitted i-periodic 2\[Times]2 connection matrix  Function[u,...].\n" <>
    "Poles at theta_a + I*(1-s_a).  Relation: q^up(u) = Omega(u) . q^down(u).\n" <>
    "Built by the complex-twist construction when the solution carries\n" <>
    "\"ComplexTwist\" -> True.",
  "OmegaCT" ->
    "sol[\"OmegaCT\"][u]  (or a list of points)  \[LongDash]  complex-twist connection data.\n" <>
    "Returns an Association per point:\n" <>
    "  \"Omega\"                      2x2 matrix, (2,2) entry from the stable pair only\n" <>
    "  \"W12DownExact\"              closed-form Casoratian W[q1Down,q2Down](u)\n" <>
    "  \"W12DownNumeric\"            the same object from the recursed q's\n" <>
    "  \"DetExact\", \"DetNumeric\"    closed-form det Omega vs O11 O22 - O12 O21\n" <>
    "  \"q1Down\", \"q2Up\"            the two well-conditioned solutions\n" <>
    "  \"q2DownRaw\", \"q1UpRaw\"      the two ill-conditioned ones, from the recursion\n" <>
    "  \"q2DownRec\", \"q1UpRec\"      the same two reconstructed through Omega\n" <>
    "  \"maxN\", \"Ndig\"              the effective values the backend was run with\n" <>
    "Available whatever the object's \"ComplexTwist\" flag is.",
  "SmallTwist" ->
    "sol[\"SmallTwist\"]  \[LongDash]  <|Applied, Option, Supplied->{maxN,nshift}, Effective->{maxN,nshift}|>:\n" <>
    "  the small-real-twist parameter rule (nshift = Ceiling[21/|phi|], maxN capped at the\n" <>
    "  optimal truncation order) applied by the constructor option \"SmallTwist\" -> Automatic|True|kappa|False.",
  "ComplexTwist" ->
    "sol[\"ComplexTwist\"]  \[LongDash]  True if this solution builds Omega (and SolveOnshell)\n" <>
    "by the complex-twist construction.  Set at construction:\n" <>
    "  BaxterSolution[chain, phi, h, aFree, maxN, nshift, Ndig, \"ComplexTwist\" -> True]",
  "OmegaInv" ->
    "sol[\"OmegaInv\"]  \[LongDash]  fitted i-periodic 2\[Times]2 inverse connection matrix  Function[u,...].\n" <>
    "Poles at theta_a + I*s_a (zeros of det Omega).  Relation: q^down(u) = OmegaInv(u) . q^up(u).",
  "Baxter" ->
    "sol[\"Baxter\"]  \[LongDash]  the Baxter operator as a first-class solution field.\n" <>
    "Keys: \"PPlus\", \"PMinus\", \"Transfer\", \"Coefficients\", \"Apply\",\n" <>
    "      \"QDownResidual\", \"QUpResidual\".\n" <>
    "The coefficient functions have all current chain/solution parameters inserted.\n" <>
    "  sol[\"Baxter\"][\"Apply\"][qarg][u]\n" <>
    "    = P+(u) qarg[u+i] - t(u) qarg[u] + P-(u) qarg[u-i].\n" <>
    "The legacy shorthand sol[\"Baxter\"][qarg][u] is equivalent.\n" <>
    "For numerical solutions use sol[\"Baxter\"][\"QDownResidual\"][u] or\n" <>
    "sol[\"Baxter\"][\"QUpResidual\"][u].  They take all three values from one\n" <>
    "recursion grid; three independent QDown/QUp calls need not have a common\n" <>
    "normalisation and can produce a spurious O(1) residual.",
  "ShadowBaxter" ->
    "sol[\"ShadowBaxter\"]  \[LongDash]  Baxter field of the sitewise shadow chain.\n" <>
    "It replaces s_a by 1-s_a in PPlus and PMinus and keeps Transfer unchanged.\n" <>
    "QDownResidual and QUpResidual test QShadowDown and QShadowUp on a common grid.",
  "Psi" ->
    "sol[\"Psi\"][z1,...,zJ]  \[LongDash]  normalized coordinate wavefunction for J=1,2,3.\n" <>
    "A batch {{z1,...,zJ},...} is evaluated in one backend call. The default\n" <>
    "is the central/diagonal frame; sol[\"Psi\",\"Frame\"->\"Companion\"]\n" <>
    "applies the strict primary Mobius transform at J=1,2 and twisted J=3.\n" <>
    "For twisted J=3, splitter points such as (z,0,0) and (z,z,0) are\n" <>
    "evaluated by a coincident-divisor limit; optionally pass\n" <>
    "\"CoincidentLimit\"->{nStop,delta0,ratio}. Its canonical normalization is\n" <>
    "central H(1,1)=1, multiplied by sol[\"WaveNormalization\"].",
  "G" ->
    "sol[\"G\"][x]  \[LongDash]  reduced normalized coordinate wavefunction.\n" <>
    "For twisted J=3 one point is {y1,y2}, a batch is {{y1,y2},...}, and\n" <>
    "y_a=z_a/z3 are central/diagonal coordinates. Use\n" <>
    "sol[\"G\",\"CoincidentLimit\"->Automatic][{y1,y2}] on a singular divisor.\n" <>
    "The J=3 twist transport order and precision are controlled by the stored\n" <>
    "waveTwistTerms and waveTwistDigits parameters.",
  "WaveData" ->
    "sol[\"WaveData\"]  \[LongDash]  coordinate pairing and normalization data.\n" <>
    "For twisted J=3 this contains the normalized 6x6 pairing matrix, the\n" <>
    "single-valuedness residual, central H(1,1)=Normalization, and the raw\n" <>
    "projective H(1,1) plus its extrapolation error estimate.",
  "WaveNormalization" ->
    "sol[\"WaveNormalization\"]  \[LongDash]  overall coordinate-wavefunction scale.\n" <>
    "For untwisted J=3 the convention is H(0,0)=C00=N in the regular z1=z2\n" <>
    "channel.  For twisted J=3 it is H(1,1)=N at the regular triple coincidence\n" <>
    "in central/diagonal coordinates. N is set by\n" <>
    "sol[\"SetParam\"][\"waveNormalization\"->N] and defaults to 1.\n" <>
    "G, Psi, WaveData pairing coefficients, and exact\n" <>
    "coincidence values all carry this same factor.  For z1=z2=z, z3=w,\n" <>
    "Psi=N [z]^(-h-s,-hDot-s) [w]^(-h+s,-hDot+s)\n" <>
    "      [z-w]^(h-3s,hDot-3s).",
  "PsiShadowJ2" ->
    "sol[\"PsiShadowJ2\"][z1,z2]  \[LongDash]  J=2 coordinate eigenfunction of the shadow chain.\n" <>
    "The same a0, a0Dot, h, hDot, thetas and twist are used, while s_a -> 1-s_a.\n" <>
    "The central frame is the default; add \"Frame\"->\"Companion\" for the other frame.\n" <>
    "The canonical version has unit coefficient of the regular origin Frobenius block;\n" <>
    "the complete GShadowJ2 can therefore diverge at coincidence.  For s_a=1/4, add\n" <>
    "\"Normalization\"->\"ShadowTransform\" to multiply by the independently matched\n" <>
    "coordinate-shadow factor sol[\"ShadowNormalizationJ2\"].",
  "ShadowNormalizationJ2" ->
    "sol[\"ShadowNormalizationJ2\"]  \[LongDash]  coefficient Csh in\n" <>
    "  S_{1/4}^{(1)} S_{1/4}^{(2)} Psi = Csh PsiShadowJ2Canonical.\n" <>
    "It is fixed without SoV by matching the first non-analytic coincidence term.\n" <>
    "The convention is N_(1/4)=(2 Pi I)^2, equivalently\n" <>
    "Fourier[S_(1/4) f](p)=|p| Fourier[f](p)/(2 Pi).",
  "SoVNormalizationJ2" ->
    "sol[\"SoVNormalizationJ2\"]  \[LongDash]  strict J=2 SoV state factor.\n" <>
    "For canonical unit-leading q-functions it equals\n" <>
    "  |1-lambda^2|^(2 Sum[s_a]) / Product_a QPlus(theta_a+i s_a,theta_a+i s_a).\n" <>
    "It contains the full primary-frame Jacobian numerator.  Its coefficient is derived\n" <>
    "from the polynomial-probe SoV resolution and the exact lowest-covector identity;\n" <>
    "it uses no coordinate-overlap calibration.\n" <>
    "sol[\"SoVNormalizationDataJ2\"] returns the factor, special points, Q values and convention.",
  "SelfOverlapJ2" ->
    "sol[\"SelfOverlapJ2\"]  \[LongDash]  physical J=2 equal-state norm for s1=s2=1/4.\n" <>
    "The state data {h,hDot}, phi, {theta1,theta2}, a0 and a0Dot are read from sol;\n" <>
    "theta1 and theta2 are arbitrary, and the canonical shadow is built internally.\n" <>
    "BRACKET (Sep 5 2026): the default is the ORDERED left/right bracket\n" <>
    "  ((f|g)) = <R f^R_(theta^R) | g_theta>,\n" <>
    "the one in which the transfer matrix is symmetric (t^T = R t^R R).  For\n" <>
    "J=2 the site reversal R is theta -> Reverse[theta], s -> Reverse[s] and\n" <>
    "w -> -w; after w -> -w in the shape integral it cancels the inversion's\n" <>
    "own w -> -w, so both factors are read at the SAME w and the two twist\n" <>
    "punctures merge at w_phi.  This CHANGES the number (G(-w) != G(w)):\n" <>
    "at the reference state h=3/5, phi=7/10 the coefficient moves from\n" <>
    "-0.29755 (legacy) to -0.29261 (ordered), about 1.7%.\n" <>
    "\"ReverseFirst\"->False reproduces the legacy <Psi|Psi> (backend mode 4).\n" <>
    "The primary key \"LogCoefficient\" is defined by\n" <>
    "  ((Psi|Psi)) = LogCoefficient Log[R/Epsilon] + O(1).\n" <>
    "It equals 8 Pi Csh times the canonical two-dimensional shape integral and\n" <>
    "therefore includes both the coordinate-shadow factor and angular scale volume.\n" <>
    "The mesh is graded: singular patches are capped inside the convergence\n" <>
    "disc of their local series (radius tan(phi) at the twist punctures) and\n" <>
    "regular panels split geometrically toward the punctures, so small twists\n" <>
    "(phi = 1/20 verified at h = 9/10) and h near 1 converge.  The backend\n" <>
    "caches transported charts and runs on several threads (WAVEFUN_THREADS).\n" <>
    "Options: \"SingularOrder\"->6, \"BulkOrder\"->10, \"PatchFraction\"->1/8,\n" <>
    "         \"MaxTerms\"->350, \"WorkingPrecision\"->50, \"ReverseFirst\"->True.",
  "SelfOverlapJ3" ->
    "sol[\"SelfOverlapJ3\"]  \[LongDash]  reduced physical J=3 equal-state norm.\n" <>
    "After the analytic sitewise and global-shadow transforms, only one complex\n" <>
    "integral remains.  The backend constructs the canonical ordinary solution\n" <>
    "at h and canonical global-shadow solution at 1-h, with the same cubic charges.\n" <>
    "The primary key \"LogCoefficient\" is defined by\n" <>
    "  ((Psi|Psi)) = LogCoefficient Log[R/Epsilon] + O(1).\n" <>
    "BRACKET: at J=3 the ordered bracket ((Psi|Psi)) and the bare companion\n" <>
    "bracket <Psi|Psi> COINCIDE identically on this chain, because reversal\n" <>
    "acts as x -> 1-x on the cross ratio while flipping the odd cubic charge,\n" <>
    "and G_(a0)(x) == G_(-a0)(1-x).  So no bracket choice is needed here;\n" <>
    "\"ReverseFirst\" is accepted for API uniformity and recorded in the result.\n" <>
    "It includes Csh^(3) Cred, the 2 Pi scale angle, and the stored J=3\n" <>
    "WaveNormalization squared.  The result also returns C22/C00, the combined\n" <>
    "analytic shadow factor, the canonical reduced integral, low/high embedded\n" <>
    "orders, point counts, and convergence diagnostics.  Finite punctures use\n" <>
    "sector-resolved Duffy--Gauss--Jacobi panels; transported charts are cached\n" <>
    "and tasks run in parallel (WAVEFUN_THREADS).  Current absolute normalization\n" <>
    "requires phi=0, theta_a=0, s_a=1/4, hDot=h, and real h.  The direct\n" <>
    "integral requires Re[h]<5/4; larger weights need local subtraction.\n" <>
    "Options: \"SingularOrder\"->6, \"BulkOrder\"->10, \"PatchFraction\"->1/8,\n" <>
    "         \"MaxTerms\"->350, \"WorkingPrecision\"->50.",
  "EndpointData" ->
    "sol[\"EndpointData\"]  \[LongDash]  EXACT endpoint coefficients of G from the\n" <>
    "on-shell connection data (no quadrature, no w->1 extrapolation):\n" <>
    "  KPlus = E^(+1)_11 = lim (1-x)^(2h) G(x,x)   (S=0 quarter-spin chain),\n" <>
    "  N3 = 2 KPlus = lim |z1| Psi(z1,1),  plus KMinus and r.\n" <>
    "sol[\"N3\"] and sol[\"KPlusEndpoint\"] return the scalars directly.\n" <>
    "Accuracy is that of the connection data (~10^-20), replacing the 1e-5\n" <>
    "boundary extrapolation of J2WaveFunctionG.",
  "N3" ->
    "sol[\"N3\"]  \[LongDash]  2 KPlus = lim |z1| Psi(z1,1), exact from connection\n" <>
    "data; see \"EndpointData\".",
  "Dxi" ->
    "sol[\"Dxi\", opts]  \[LongDash]  computes Dxi=xi^2 dDelta/d(xi^2) numerically\n" <>
    "along the attached on-shell branch.  At fixed S=hDot-h,\n" <>
    "  Dxi = 2 J xi^(2J)/d_h xi^(2J).\n" <>
    "The derivative uses centred continuation at dh and dh/2 and Richardson\n" <>
    "extrapolation. sol[\"DxiData\",opts] returns the step comparison, Xi values,\n" <>
    "solver residuals, iterations and continued transfer constants.\n" <>
    "Requires a MAGNON chain (theta_a - I s_a == -I/4 at every site): xi is\n" <>
    "defined by eq. (30) of arXiv:2512.22996 only there.  Off that locus this\n" <>
    "returns $Failed; sol[\"calN2\"] still works and keeps Dxi symbolic.",
  "DxiData" ->
    "sol[\"DxiData\", opts]  \[LongDash]  full spectral-derivative diagnostics.\n" <>
    "Primary keys: Dxi, Xi2J, XiSquared, DerivativeXi2JDeltah, DxiFullStep,\n" <>
    "DxiHalfStep, AbsoluteChange, RelativeChange, Settings,\n" <>
    "FullStepContinuation and HalfStepContinuation.\n" <>
    "Magnon chains only \[LongDash] see sol[\"?\", \"Dxi\"].",
  "MagnonChainQ" ->
    "sol[\"MagnonChainQ\"]  \[LongDash]  True when every site satisfies\n" <>
    "theta_a - I s_a == -I/4 and theta_a + I s_a in {I/4, 3I/4}, i.e. when the\n" <>
    "coupling xi, sol[\"U\"] and the numerical Dxi are defined.  calN2 uses it\n" <>
    "to decide whether to compute Dxi or leave it as the inert symbol Dxi.",
  "calN2" ->
    "sol[\"calN2\", opts]  \[LongDash]  numerical J=2 or J=3 two-point normalisation.\n" <>
    "BRACKET (Sep 5 2026): the norm half is the ORDERED left/right bracket\n" <>
    "  ((f|g)) = <R f^R_(theta^R) | g_theta>,\n" <>
    "not the bare companion bracket.  At J=2 this changes the number (see\n" <>
    "sol[\"?\", \"SelfOverlapJ2\"]); at J=3 the two brackets coincide\n" <>
    "identically.  Pass \"ReverseFirst\"->False to reproduce a legacy J=2\n" <>
    "value; it is forwarded to SelfOverlapJ2/SelfOverlapJ3.\n" <>
    "Uses [Log EpsilonUV]((Psi|Psi)) = (2/J) Dxi N2 with\n" <>
    "  Dxi = xi^2 dDelta/d(xi^2) = 2 J xi^(2J)/d_h xi^(2J),\n" <>
    "where h is varied at fixed S=hDot-h, twist and chain.  The same on-shell\n" <>
    "transfer solution is continued to h+-dh and h+-dh/2; centred derivatives\n" <>
    "are Richardson-combined.  The method dispatches to SelfOverlapJ2 or\n" <>
    "SelfOverlapJ3 according to the chain length, includes the factor J/2,\n" <>
    "and changes sign because LogCoefficient multiplies Log[R/Epsilon].\n" <>
    "ARBITRARY inhomogeneities are allowed.  The norm half is theta-general;\n" <>
    "the spectral factor is not, because xi exists only on a magnon chain.\n" <>
    "  \"Dxi\"->Automatic   numeric on a magnon chain, else the inert symbol\n" <>
    "  \"Dxi\"->\"Symbolic\"  always the inert symbol Dxi\n" <>
    "  \"Dxi\"->value       any expression, numeric or symbolic, inserted as is\n" <>
    "So at generic theta sol[\"calN2\"] returns (number)/Dxi; substitute later\n" <>
    "with  /. Dxi -> value.  sol[\"calN2Data\"] reports \"DxiStatus\"\n" <>
    "(Numeric | Symbolic | Supplied), \"MagnonChain\", and the theta-general\n" <>
    "\"N2Numerator\" = N2 Dxi = (J/2) UVLogCoefficient.\n" <>
    "Derivative options (magnon chain only): \"DerivativeStep\"->1/1000,\n" <>
    "  \"EmbeddedDerivative\"->True,\n" <>
    "  \"DerivativeMaxN\"/\"DerivativeNshift\"/\"DerivativeDigits\"->Automatic,\n" <>
    "  \"DerivativeTargetPrecision\"->Automatic-like default,\n" <>
    "  \"DerivativeMaxIterations\"->12, \"DerivativeMethod\"->\"LM\".\n" <>
    "Use sol[\"DxiData\"] for convergence and continuation diagnostics, and\n" <>
    "sol[\"calN2Data\"] for both derivative and norm data.  \"NormData\"->result\n" <>
    "reuses an existing SelfOverlapJ2/SelfOverlapJ3 result.\n" <>
    "sol[\"calN2\",value] and sol[\"calN2Data\",value] remain positional\n" <>
    "overrides; low-level forms are calN2[Auv,Dxi],\n" <>
    "calN2[normData,Dxi] and calN2[Auv,xi2,dDeltaDXi2].",
  "PairOverlap" ->
    "solA[\"PairOverlap\"][solB]  \[LongDash]  four-dimensional coordinate overlap of\n" <>
    "two J=2 states on the SAME chain at DIFFERENT twists.  The order matters:\n" <>
    "the receiver is the first (un-shadowed) entry, the argument the shadowed\n" <>
    "one, which needs Re[h_B] < 1/2.\n" <>
    "BRACKET (Sep 5 2026): the default is the ORDERED bracket\n" <>
    "  ((A|B)) = <R Psi^R_(A,theta^R) | Psi^R_(B,theta)>   (backend mode 6),\n" <>
    "built by putting A on Reverse[thetas]/Reverse[spins] and evaluating its\n" <>
    "shape at -w_A.  \"ReverseFirst\"->False gives the legacy right/right\n" <>
    "companion pairing <Psi^C_A|Psi^C_B> (backend mode 5); on the C-A_3 pair\n" <>
    "the reversal moved 1.310+0.098 I to 1.3357+0.0003 I against the SoV value\n" <>
    "1.3344, i.e. removed a 7.5% spurious phase.\n" <>
    "solA[\"LRPairOverlap\"][solB] is the explicit ordered-bracket spelling and\n" <>
    "solA[\"CompanionPairOverlap\"][solB] the explicit legacy one.\n" <>
    "Options: \"SingularOrder\"->4, \"BulkOrder\"->5, \"OuterOrder\"->4,\n" <>
    "  \"GradeLevels\"->2, \"TRange\"->5, \"MaxTerms\", \"WorkingPrecision\",\n" <>
    "  \"ReverseFirst\"->True.",
  "LRPairOverlap" ->
    "solA[\"LRPairOverlap\"][solB]  \[LongDash]  the ordered bracket ((A|B)); this is\n" <>
    "what solA[\"PairOverlap\"][solB] now does by default.  See sol[\"?\", \"PairOverlap\"].",
  "CompanionPairOverlap" ->
    "solA[\"CompanionPairOverlap\"][solB]  \[LongDash]  the LEGACY right/right companion\n" <>
    "pairing <Psi^C_A|Psi^C_B>, kept for reproducing published numbers.\n" <>
    "See sol[\"?\", \"PairOverlap\"].",
  "QAsym" ->
    "sol[\"QAsym\"][uPts]  \[LongDash]  asymptotic expansion evaluated at a list of points.\n" <>
    "  uPts = list of complex u values.\n" <>
    "Returns a list of {q1asym, q2asym} pairs (one per point).\n" <>
    "Uses the stored asymptotic coefficients (sol[\"Coeffs\"]) directly, no recursion.",
  "Coeffs" ->
    "sol[\"Coeffs\"]  \[LongDash]  asymptotic expansion coefficients (lazy).\n" <>
    "Returns {c1List, c2List} where c1List[[n]] = c_n^(1),  c2List[[n]] = c_n^(2).\n" <>
    "  q_k(u) ~ e^{+/-phi u} u^{delta_k} (1 + c1/u + c2/u^2 + ...)\n" <>
    "  List length = maxN.  Computed once, cached.",
  "QLarge" ->
    "sol[\"QLarge\"]  \[LongDash]  symbolic large-u q-functions (lazy).\n" <>
    "Returns {qL1, qL2} where each qLk is a pure Function[u, ...].\n" <>
    "  Encodes the asymptotic series truncated at maxN terms.\n" <>
    "  Use for Baxter-residual checks at large |u|.",
  "DQLarge" ->
    "sol[\"DQLarge\"]  \[LongDash]  symbolic large-u partial_u q-functions (lazy).\n" <>
    "Returns {dqL1, dqL2}, the u-derivatives of sol[\"QLarge\"].",
  "Params" ->
    "sol[\"Params\"]  \[LongDash]  display all stored parameters as an Association.\n" <>
    "Returns the full parameter record: chain, phi, h, aFree, maxN, nshift, Ndig, paramHash.",
  "ClearCache" ->
    "sol[\"ClearCache\"]  \[LongDash]  manually invalidate all cached lazy data.\n" <>
    "Forces recomputation of Coeffs, QLarge, Omega, Residues, etc. on next access.\n" <>
    "Called automatically by SetParam and Optimize.",
  "SetParam" ->
    "sol[\"SetParam\"][\"key\" -> val]  \[LongDash]  update a stored parameter and clear cache.\n" <>
    "Keys: \"phi\", \"h\", \"hDot\", \"aFree\", \"maxN\", \"nshift\", \"Ndig\".\n" <>
    "The old \"spin\" key is deprecated; set \"hDot\" directly.\n" <>
    "Example:  sol[\"SetParam\"][\"phi\" -> 3/10]",
  "Optimize" ->
    "sol[\"Optimize\"][precGoal, u]  \[LongDash]  auto-tune maxN and nshift.\n" <>
    "  precGoal = target decimal digits of accuracy.\n" <>
    "  u        = representative evaluation point (e.g. 50 I).\n" <>
    "Updates maxN/nshift in place and clears cache.  Returns tuning report.",
  "SolveOnshell" ->
    "sol[\"SolveOnshell\"][aFreeDotIni, opts]  \[LongDash]  LM solver for the on-shell gluing condition.\n" <>
    "Solves  Gamma.Omega(phi, h, a) = Transpose[Gamma.OmegaDot(-phi, hDot, adot)]\n" <>
    "where Gamma = diag(1, c) and hDot is stored by the {h,hDot} constructor.\n" <>
    "  aFreeDotIni  = initial guess for dot-sector free parameters (list, length J-1)\n" <>
    "               use sol[\"aFree\"] as a neutral starting point\n" <>
    "Returns <|\"aFree\", \"aFreeDot\", \"c\", \"Iterations\", \"Residual\", \"GluingResiduals\"|>\n" <>
    "Options:\n" <>
    "  \"Spin\"            -> 0          deprecated compatibility override; use {h,hDot}\n" <>
    "  \"MaxIterations\"   -> 10         Newton/LM iteration cap\n" <>
    "  \"TargetPrecision\" -> 20         stop when |F| < 10^(-p)\n" <>
    "  \"EvalPoints\"      -> Automatic  u-values for gluing residuals (auto-sized)\n" <>
    "  \"FiniteDiffEps\"   -> Automatic  FD step (~10^(-Ndig/2))\n" <>
    "  \"Method\"          -> \"LM\"      \"LM\": Levenberg-Marquardt, c eliminated analytically (recommended)\n" <>
    "                                  \"Newton\": square Newton with FD Jacobian\n" <>
    "See Section 5 of BSolver2D.wb for a worked example."
|>;

BaxterSolutionObj[id_][key_String /; key === "?"] :=
  (Print["All methods:\n" <>
         "  q-grids (direct):  QDown, QUp, QShadowDown, QShadowUp,\n" <>
         "                     QPartialShadowDown, QPartialShadowUp, DQDown, DQUp, QAsym\n" <>
         "  lazy (cached):     Coeffs, QLarge, DQLarge, Omega, OmegaInv,\n" <>
         "                     OmegaResidues, ResiduesUp, ResiduesDown\n" <>
         "  Baxter operators:  Baxter, ShadowBaxter\n" <>
         "  one-leg splitter:   SplitterData, SplitterBlocks, SplitterAmplitude, SplitterRatio\n" <>
         "  ell-leg splitter:   EllSplitterData, EllSplitterChambers, EllSplitterRatio\n" <>
         "  coordinate J=2/3:  Psi, G, WaveBasis, WaveData, QuantizeWave\n" <>
         "  coordinate J=3:    WaveNormalization, SelfOverlapJ3\n" <>
         "  coordinate J=2:    PsiShadowJ2,\n" <>
         "                     GShadowJ2, WaveBasisShadowJ2, WaveDataShadowJ2,\n" <>
         "                     ShadowNormalizationJ2, ShadowNormalizationDataJ2,\n" <>
         "                     SelfOverlapJ2, PairOverlap, LRPairOverlap,\n" <>
         "                     CompanionPairOverlap,\n" <>
         "                     EndpointData, N3, KPlusEndpoint,\n" <>
         "                     Dxi, DxiData, calN2, calN2Data, MagnonChainQ\n" <>
         "  parameters:        Params, chain, phi, h, aFree, maxN, nshift, Ndig\n" <>
         "  actions:           PartialShadow, Reference, Optimize, SetParam, ClearCache, SolveOnshell"];
   Print["Use:  sol[\"?\", \"MethodName\"]  for detailed documentation.\n" <>
         "Documented: " <> StringRiffle[Keys[$bsolMethodHelp], ", "]]);

BaxterSolutionObj[id_]["?", key_String] :=
  If[KeyExistsQ[$bsolMethodHelp, key],
    Print[$bsolMethodHelp[key]],
    Print["No help entry for \"" <> key <> "\". Known: " <>
          StringRiffle[Keys[$bsolMethodHelp], ", "]]];

(* ------ Baxter equation field (symbolic + grid-consistent numerics) ------ *)

bsolBaxterPieces[id_] :=
  Module[{s = $bsolStore[id], thN, spN, aCanon, aFull, J},
    J     = s["chain"]["J"];
    thN   = s["chain"]["thetas"];
    spN   = s["chain"]["spins"];
    aCanon = baxterCanonicalAFree[s["phi"], s["h"], s["aFree"],
      J, thN, spN, False];
    If[aCanon === $Failed, Return[$Failed]];
    aFull = Join[aCanon,
                 {2 s["h"] Sin[s["phi"]] - 2 Cos[s["phi"]] Total[thN],
                  2 Cos[s["phi"]]}];
    <|"J" -> J,
      "Coefficients" -> aFull,
      "PPlus" -> Function[u,
        Product[u - thN[[k]] + I spN[[k]], {k, 1, J}]],
      "PMinus" -> Function[u,
        Product[u - thN[[k]] - I spN[[k]], {k, 1, J}]],
      "Transfer" -> Function[u,
        Sum[aFull[[n + 1]] u^n, {n, 0, J}]]|>
  ];

bsolBaxterApply[id_, qarg_] :=
  Module[{b = bsolBaxterPieces[id]},
    Function[u,
      b["PPlus"][u] qarg[u + I] - b["Transfer"][u] qarg[u] +
      b["PMinus"][u] qarg[u - I]]
  ];

(* QDown[u-i] has columns {q(u-i),q(u),q(u+i),...}; QUp[u+i] has
   {q(u+i),q(u),q(u-i),...}.  Keeping the three values on one recursion
   grid is essential: independently seeded calls can differ by numerical
   normalisation even when each grid satisfies the recurrence accurately. *)
bsolBaxterGridResidual[id_, direction_String, u_] :=
  Module[{b = bsolBaxterPieces[id], grid},
    grid = Switch[direction,
      "down", BaxterSolutionObj[id]["QDown"][u - I],
      "up",   BaxterSolutionObj[id]["QUp"][u + I]];
    If[grid === $Failed, Return[$Failed]];
    Switch[direction,
      "down", b["PPlus"][u] grid[[All, 3]] -
              b["Transfer"][u] grid[[All, 2]] +
              b["PMinus"][u] grid[[All, 1]],
      "up",   b["PPlus"][u] grid[[All, 1]] -
              b["Transfer"][u] grid[[All, 2]] +
              b["PMinus"][u] grid[[All, 3]]]
  ];

bsolBaxterFieldAssociation[id_] :=
  Module[{b = bsolBaxterPieces[id]},
    Association[b,
      "Apply" -> Function[qarg, bsolBaxterApply[id, qarg]],
      "QDownResidual" -> Function[u, bsolBaxterGridResidual[id, "down", u]],
      "QUpResidual" -> Function[u, bsolBaxterGridResidual[id, "up", u]]]
  ];

(* A dedicated head lets the first-class field support both named access and
   the old callable form.  Returning a raw Association would make
   sol["Baxter"][qarg] evaluate as Association[qarg] before the legacy
   downvalue can fire. *)
BaxterOperatorField[id_]["Keys"] := Keys[bsolBaxterFieldAssociation[id]];
BaxterOperatorField[id_]["Association"] := bsolBaxterFieldAssociation[id];
BaxterOperatorField[id_][key_String] := Lookup[bsolBaxterFieldAssociation[id], key];
BaxterOperatorField[id_][qarg_] := bsolBaxterApply[id, qarg];

(* First-class field; BaxterOperatorField supplies the legacy [qarg] call. *)
BaxterSolutionObj[id_]["Baxter"] := BaxterOperatorField[id]

(* The shadow field has s_a -> 1-s_a but exactly the same transfer
   polynomial.  Its numerical residuals use QShadowDown/QShadowUp, hence test
   both the endpoint substitution and the exact Gamma-function q-map. *)
bsolShadowBaxterPieces[id_] :=
  Module[{b = bsolBaxterPieces[id], thN, spN, J},
    thN = $bsolStore[id]["chain"]["thetas"];
    spN = bsolShadowSpins[id];
    J = Length[spN];
    Association[b,
      "Spins" -> spN,
      "PPlus" -> Function[u,
        Product[u - thN[[k]] + I spN[[k]], {k, 1, J}]],
      "PMinus" -> Function[u,
        Product[u - thN[[k]] - I spN[[k]], {k, 1, J}]]]
  ];

bsolShadowBaxterApply[id_, qarg_] :=
  Module[{b = bsolShadowBaxterPieces[id]},
    Function[u,
      b["PPlus"][u] qarg[u + I] - b["Transfer"][u] qarg[u] +
      b["PMinus"][u] qarg[u - I]]
  ];

bsolShadowBaxterGridResidual[id_, direction_String, u_] :=
  Module[{b = bsolShadowBaxterPieces[id], grid},
    grid = Switch[direction,
      "down", BaxterSolutionObj[id]["QShadowDown"][u - I],
      "up",   BaxterSolutionObj[id]["QShadowUp"][u + I]];
    If[grid === $Failed, Return[$Failed]];
    Switch[direction,
      "down", b["PPlus"][u] grid[[All, 3]] -
              b["Transfer"][u] grid[[All, 2]] +
              b["PMinus"][u] grid[[All, 1]],
      "up",   b["PPlus"][u] grid[[All, 1]] -
              b["Transfer"][u] grid[[All, 2]] +
              b["PMinus"][u] grid[[All, 3]]]
  ];

bsolShadowBaxterFieldAssociation[id_] :=
  Module[{b = bsolShadowBaxterPieces[id]},
    Association[b,
      "Apply" -> Function[qarg, bsolShadowBaxterApply[id, qarg]],
      "QDownResidual" ->
        Function[u, bsolShadowBaxterGridResidual[id, "down", u]],
      "QUpResidual" ->
        Function[u, bsolShadowBaxterGridResidual[id, "up", u]]]
  ];

ShadowBaxterOperatorField[id_]["Keys"] :=
  Keys[bsolShadowBaxterFieldAssociation[id]];
ShadowBaxterOperatorField[id_]["Association"] :=
  bsolShadowBaxterFieldAssociation[id];
ShadowBaxterOperatorField[id_][key_String] :=
  Lookup[bsolShadowBaxterFieldAssociation[id], key];
ShadowBaxterOperatorField[id_][qarg_] := bsolShadowBaxterApply[id, qarg];

BaxterSolutionObj[id_]["ShadowBaxter"] := ShadowBaxterOperatorField[id]

(* ======================================================================
   Coordinate-space wavefunction as a method of the solution object.

   The chain (thetas, spins), the twist and the weight already live in the
   object; the wavefunction needs two spectral data, both with defaults:
     "aDot"  the dotted transfer constant adot_0 (Automatic -> aFree[[1]] for
             J=2 and -aFree[[1]] for untwisted J=3; stored under the
             deprecated key "cbar")
     "hDot"  the dotted conformal weight (default h)
   hDot is set either at construction, by passing the weight as the pair
   {h, hDot}, or afterwards with sol["SetParam"]["hDot" -> v].  The old
   "spin" setter remains only as a deprecated compatibility shim;
   a0Dot is set by sol["SetParam"]["aDot" -> v] or filled in by sol["QuantizeWave"].
   For J=3 the independent overall scale is stored as "waveNormalization".
   At zero twist its canonical default means H(0,0)=C00=1 in the regular
   z1=z2 channel.  At nonzero twist it means H(1,1)=1 at the regular triple
   coincidence in the central/diagonal frame.  J = 2 uses wavefun_solver;
   J = 3 uses wavefun_j3_solver at zero twist and the rank-6 two-variable
   backend at nonzero twist.
   ====================================================================== *)

BaxterSolutionObj::wavej = "The coordinate wavefunction is implemented for J = 2 only; this chain has J = `1`.";
BaxterSolutionObj::coordwavej =
  "The coordinate wavefunction object API is implemented for J = 1, J = 2, and J = 3; this chain has J = `1`.";
BaxterSolutionObj::wavej3twist =
  "The J = 3 coordinate wavefunction is currently implemented only at zero twist. The stored twist phi = `1` is not supported.";
BaxterSolutionObj::wavej3spins =
  "The J = 3 coordinate wavefunction requires equal site spins s1=s2=s3; received `1`.";
BaxterSolutionObj::wavej3a1 =
  "The untwisted J = 3 coordinate equation fixes a1 to `1`, but the solution object stores aFree[[2]] = `2`. Update the spectral data before evaluating the wavefunction.";
BaxterSolutionObj::wavej3collision =
  "The z1=z2 endpoint is not in the regular three-point channel for these weights: the two non-identity origin exponents do not both decay.";
BaxterSolutionObj::wavej3zero =
  "The twisted J=3 central chart y_a=z_a/z_3 cannot evaluate a point with z3=0. Use Frame->\"Companion\" for splitter configurations such as (z,0,0), or choose a finite central chart.";
BaxterSolutionObj::wavenorm =
  "The coordinate-wavefunction normalization must be a nonzero numeric scalar; received `1`.";
BaxterSolutionObj::wavenormj =
  "WaveNormalization and the waveNormalization setter are currently defined for J=3; this chain has J=`1`.";
BaxterSolutionObj::shadownorm =
  "The independently matched shadow-wavefunction normalisation is currently " <>
  "implemented for the physical J=2 chain s1=s2=1/4; the canonical shadow " <>
  "wavefunction remains available for general site spins.";
BaxterSolutionObj::shadownormopt =
  "Unknown shadow-wavefunction normalisation `1`. Use \"Canonical\" or \"ShadowTransform\".";
BaxterSolutionObj::sovnormj2 =
  "The strict special-point SoV state factor is currently implemented only for J=2; this chain has J=`1`.";

(* aDot = the dotted transfer constant adot_0 = aFreeDot[[1]].  "cbar" is the
   deprecated spelling: it was never the package's name for it, and the bar
   wrongly suggests complex conjugation, which only holds on self-conjugate
   chains (S = 0 and Re[theta_a] = 0). *)
BaxterSolutionObj[id_]["aDot"] :=
  Module[{v = Lookup[$bsolStore[id], "cbar", Automatic], os},
    If[v =!= Automatic, Return[v]];
    (* Once Baxter gluing data are attached, the coordinate wavefunction must
       use that same dotted accessory charge.  Previously it silently fell
       back to the undotted a0, which parity-symmetric tests could not expose. *)
    os = Lookup[$bsolStore[id], "onshell", None];
    If[MatchQ[os, {_, _Association}] && os[[1]] === bsolOnshellKey[id] &&
       KeyExistsQ[os[[2]], "aFreeDot"] && os[[2]]["aFreeDot"] =!= {},
      First[os[[2]]["aFreeDot"]],
      If[$bsolStore[id]["chain"]["J"] === 3 &&
         TrueQ[baxterUntwistedQ[$bsolStore[id]["phi"]]],
        -First[$bsolStore[id]["aFree"]],
        First[$bsolStore[id]["aFree"]]]]];
BaxterSolutionObj[id_]["cbar"] := BaxterSolutionObj[id]["aDot"];   (* deprecated alias *)
BaxterSolutionObj[id_]["a"]    := First[$bsolStore[id]["aFree"]];
BaxterSolutionObj[id_]["spin"] :=
  (Message[BaxterSolutionObj::deprspin, "sol[\"spin\"]"];
   Lookup[$bsolStore[id], "spin", 0]);

(* option list handed to the J2WaveFunction* functions *)
bsolWaveOpts[id_] :=
  Module[{s = $bsolStore[id]},
    {"Spin" -> Lookup[s, "spin", 0],
     "Thetas" -> s["chain"]["thetas"], "Spins" -> s["chain"]["spins"],
     "MaxTerms" -> Lookup[s, "waveTerms", 350],
     "WorkingPrecision" -> Lookup[s, "waveDigits", Max[s["Ndig"], 40]]}];

bsolShadowWaveOpts[id_] :=
  Module[{s = $bsolStore[id]},
    {"Spin" -> Lookup[s, "spin", 0],
     "Thetas" -> s["chain"]["thetas"], "Spins" -> bsolShadowSpins[id],
     "MaxTerms" -> Lookup[s, "waveTerms", 350],
     "WorkingPrecision" -> Lookup[s, "waveDigits", Max[s["Ndig"], 40]]}];

bsolWaveConst[id_] := {First[$bsolStore[id]["aFree"]], BaxterSolutionObj[id]["aDot"]};

bsolWaveCheck[id_] :=
  If[$bsolStore[id]["chain"]["J"] =!= 2,
    Message[BaxterSolutionObj::wavej, $bsolStore[id]["chain"]["J"]]; False, True];

bsolNumericallyZeroQ[x_] := TrueQ[PossibleZeroQ[x]] ||
  (NumericQ[x] && TrueQ[Abs[N[x]] <= 10^-12]);
bsolZeroTwistQ[phi_] := TrueQ[PossibleZeroQ[phi]] || TrueQ[phi == 0];

bsolJ3ExpectedA1[id_] := Module[{st = $bsolStore[id], h, ss, th, e2},
  h = st["h"]; ss = First[st["chain"]["spins"]]; th = st["chain"]["thetas"];
  e2 = th[[1]] th[[2]] + th[[1]] th[[3]] + th[[2]] th[[3]];
  h (1 - h) + 3 ss (ss - 1) + 2 e2];

bsolJ3WaveCheck[id_] := Module[{st = $bsolStore[id], spins},
  spins = st["chain"]["spins"];
  Which[
    st["chain"]["J"] =!= 3,
      Message[BaxterSolutionObj::coordwavej, st["chain"]["J"]]; False,
    !bsolZeroTwistQ[st["phi"]],
      Message[BaxterSolutionObj::wavej3twist, st["phi"]]; False,
    Length[spins] =!= 3 || !(And @@ (bsolZeroTwistQ[# - First[spins]] & /@ spins)),
      Message[BaxterSolutionObj::wavej3spins, spins]; False,
    Length[st["aFree"]] < 2 ||
        !bsolNumericallyZeroQ[st["aFree"][[2]] - bsolJ3ExpectedA1[id]],
      Message[BaxterSolutionObj::wavej3a1, bsolJ3ExpectedA1[id],
        If[Length[st["aFree"]] >= 2, st["aFree"][[2]], Missing["NotStored"]]]; False,
    True, True]];

(* Twisted J=3: two free charges a0,a1 and their dotted partners, no
   conformally fixed a1 and no zero-twist requirement.  Equal site spins are
   NOT required here -- the derivation keeps s_a and theta_a general. *)
BaxterSolutionObj::wavej3tbasis =
  "The twisted J = 3 sector exposes no per-point local basis: the rank-6 system lives on two variables and its frame is fixed at the transport base point. Use sol[\"Monodromy\"] for the lasso matrices and sol[\"G\"] for the bilinear.";
BaxterSolutionObj::wavej3taFree =
  "The twisted J = 3 coordinate wavefunction needs both free charges; the solution object stores aFree = `1`.";

bsolJ3TwistWaveCheck[id_] := Module[{st = $bsolStore[id]},
  Which[
    st["chain"]["J"] =!= 3,
      Message[BaxterSolutionObj::coordwavej, st["chain"]["J"]]; False,
    Length[st["aFree"]] < 2,
      Message[BaxterSolutionObj::wavej3taFree, st["aFree"]]; False,
    True, True]];

bsolCoordinateWaveKind[id_] := Switch[$bsolStore[id]["chain"]["J"],
  2, If[bsolWaveCheck[id], 2, $Failed],
  3, If[bsolZeroTwistQ[$bsolStore[id]["phi"]],
       If[bsolJ3WaveCheck[id], 3, $Failed],
       If[bsolJ3TwistWaveCheck[id], 4, $Failed]],
  _, Message[BaxterSolutionObj::coordwavej, $bsolStore[id]["chain"]["J"]]; $Failed];

(* option list handed to the J3Twist* functions *)
bsolJ3TwistOpts[id_] :=
  Module[{st = $bsolStore[id]},
    {"Spin" -> Lookup[st, "spin", 0],
     "Thetas" -> st["chain"]["thetas"], "Spins" -> st["chain"]["spins"],
     "MaxTerms" -> Lookup[st, "waveTwistTerms", 40],
     "WorkingPrecision" -> Lookup[st, "waveTwistDigits", Min[st["Ndig"], 30]],
     "Line" -> Lookup[st, "waveLine", {1/3, 1/2}]}];

bsolScaleJ3TwistResult[res_Association, scale_] :=
  Association[res, "Values" -> scale res["Values"],
    "Stops" -> scale res["Stops"], "Normalization" -> scale,
    "NormalizationConvention" -> "central/diagonal H(1,1)=Normalization"];
bsolScaleJ3TwistResult[res_, scale_] := scale res;

(* dotted charges {a0Dot, a1Dot}: an explicit wave-side setting wins, then the
   attached Baxter gluing data, and finally the parity image of the undotted
   pair -- at J=3 site reversal flips the odd cubic charge a0 and fixes a1. *)
bsolJ3TwistDotted[id_] := Module[{st = $bsolStore[id], v, os},
  v = Lookup[st, "aFreeDotWave", Automatic];
  If[ListQ[v] && Length[v] === 2, Return[v]];
  os = Lookup[st, "onshell", None];
  If[MatchQ[os, {_, _Association}] && os[[1]] === bsolOnshellKey[id] &&
     KeyExistsQ[os[[2]], "aFreeDot"] && Length[os[[2]]["aFreeDot"]] >= 2,
    Return[os[[2]]["aFreeDot"][[1 ;; 2]]]];
  {-st["aFree"][[1]], st["aFree"][[2]]}];

bsolJ3TwistCharges[id_] :=
  Join[$bsolStore[id]["aFree"][[1 ;; 2]], bsolJ3TwistDotted[id]];

BaxterSolutionObj[id_]["aFreeDot"] := bsolJ3TwistDotted[id];
BaxterSolutionObj[id_]["SetParam"]["aFreeDot" -> val_List] :=
  ($bsolStore[id] = Association[$bsolStore[id], "aFreeDotWave" -> val];
   BaxterSolutionObj[id]["ClearCache"]; val);
BaxterSolutionObj[id_]["Monodromy"] :=
  If[bsolCoordinateWaveKind[id] === 4,
    J3TwistMonodromy[bsolJ3TwistCharges[id], $bsolStore[id]["phi"],
      $bsolStore[id]["h"], Sequence @@ bsolJ3TwistOpts[id]],
    Message[BaxterSolutionObj::coordwavej, $bsolStore[id]["chain"]["J"]]; $Failed];

(* reduced wavefunction G; accepts one point or a list.  Twisted J=3 also
   accepts "CoincidentLimit" through the method selector. *)
BaxterSolutionObj[id_]["G"] :=
  BaxterSolutionObj[id]["G", "CoincidentLimit" -> None];
BaxterSolutionObj[id_]["G", opts___Rule] :=
  Function[wArg,
    Module[{kind = bsolCoordinateWaveKind[id], lst, res, st = $bsolStore[id],
            extra, single},
      If[kind === $Failed, $Failed,
        single = If[kind === 4,
          MatchQ[wArg, {_, _}] && !MatchQ[wArg, {{_, _} ..}],
          !ListQ[wArg]];
        lst = If[single, {wArg}, wArg];
        res = Which[
          kind === 2,
            J2WaveFunctionG[lst, bsolWaveConst[id], st["phi"], st["h"],
              Sequence @@ bsolWaveOpts[id]],
          kind === 4,
            extra = FilterRules[{opts}, {"CoincidentLimit" -> None}];
            J3TwistWaveFunctionG[lst, bsolJ3TwistCharges[id], st["phi"], st["h"],
              Sequence @@ extra, Sequence @@ bsolJ3TwistOpts[id]],
          True, bsolJ3WaveG[id, lst]];
        If[res === $Failed, $Failed,
          If[kind === 4,
            res = bsolScaleJ3TwistResult[res, bsolJ3WaveNormalization[id]]];
          If[single,
            If[AssociationQ[res], First[res["Values"]], First[res]], res]]]]];

(* the full wavefunction on the Euclidean slice zbar = Conjugate[z]:
     Psi = Z^p Zbar^pbar G(w),  p = -h - s1 - s2,
         = Abs[Z]^(-(h+hDot)-2(s1+s2)) Exp[I S Arg[Z]] G(w)
   the second form being manifestly single-valued.  Call as
     sol["Psi"][z1, z2]                  (one point)
     sol["Psi"][{{z1,z2}, {z1,z2}, ...}] (a batch: ONE backend call)          *)
bsolPsiList[id_, pairs_List] :=
  Module[{s = $bsolStore[id], zc, ww, gg, sigma, hb},
    If[!bsolWaveCheck[id], Return[$Failed]];
    sigma = Total[s["chain"]["spins"]];
    hb = s["h"] + Lookup[s, "spin", 0];
    zc = (#[[1]] + #[[2]])/2 & /@ pairs;
    ww = (#[[1]] - #[[2]])/(#[[1]] + #[[2]]) & /@ pairs;
    gg = J2WaveFunctionG[ww, bsolWaveConst[id], s["phi"], s["h"],
           Sequence @@ bsolWaveOpts[id]];
    If[gg === $Failed, Return[$Failed]];
    MapThread[
      Abs[#1]^(-(s["h"] + hb) - 2 sigma) Exp[I Lookup[s, "spin", 0] Arg[#1]] #2 &,
      {zc, gg}]];

(* central by default; sol["Psi", "Frame" -> "Companion"][...] for the other *)
BaxterSolutionObj[id_]["Psi"] := bsolPsiDispatch[id, "Central", <||>];
BaxterSolutionObj[id_]["Psi", opts___Rule] := Module[{a = Association[opts]},
  bsolPsiDispatch[id, Lookup[a, "Frame", "Central"], a]];

bsolPsiObject[id_][pairs_List] /; MatchQ[pairs, {{_, _} ..}] := bsolPsiList[id, pairs];
bsolPsiObject[id_][z1_, z2_] := With[{r = bsolPsiList[id, {{z1, z2}}]},
  If[r === $Failed, $Failed, First[r]]];

(* Untwisted J=3 full wavefunction in the cyclically symmetric prefactor:
     Psi = [z12 z23 z31]^({h/3-s,hDot/3-s})
           [z1 z2 z3]^({-2h/3,-2hDot/3}) G(x,Conjugate[x]).

   At z1=z2=z, x=0.  Evaluating G and the symmetric prefactor separately is
   ill-conditioned because each carries a compensating power of x.  In the
   channel basis has H(0,0)=C00=N, where N is the explicit stored
   waveNormalization (default 1).  The exact three-point limit is
     Psi(z,z,w)=N [z]^(-h-s,-hDot-s) [w]^(-h+s,-hDot+s)
                    [z-w]^(h-3s,hDot-3s).
   This endpoint formula applies when the other two diagonal origin blocks
   have positive radial exponents and therefore decay.                       *)
bsolJ3RegularCoincidenceQ[id_] := Module[
  {st = $bsolStore[id], h, hDot, ss, th, rho2, rho3},
  h = st["h"]; hDot = h + Lookup[st, "spin", 0];
  ss = First[st["chain"]["spins"]]; th = st["chain"]["thetas"];
  rho2 = (h - ss) + Conjugate[hDot - ss];
  rho3 = (1 - 2 ss - I (th[[1]] - th[[2]])) +
    Conjugate[1 - 2 ss + I Conjugate[th[[1]] - th[[2]]]];
  TrueQ[Re[N[rho2]] > 0] && TrueQ[Re[N[rho3]] > 0]];

bsolPsiCoincident3[id_, z_, w_] := Module[{st = $bsolStore[id], h, hDot, ss},
  If[!bsolJ3RegularCoincidenceQ[id],
    Message[BaxterSolutionObj::wavej3collision]; Return[$Failed]];
  h = st["h"]; hDot = h + Lookup[st, "spin", 0];
  ss = First[st["chain"]["spins"]];
  bsolJ3WaveNormalization[id] *
    bsolBracket[z, -h - ss, -hDot - ss] *
    bsolBracket[w, -h + ss, -hDot + ss] *
    bsolBracket[z - w, h - 3 ss, hDot - 3 ss]];

bsolPsiList3[id_, triples_List] := Module[
  {st = $bsolStore[id], h, hDot, ss, same, generic, xx, gg, pref, out},
  If[!bsolJ3WaveCheck[id], Return[$Failed]];
  h = st["h"]; hDot = h + Lookup[st, "spin", 0];
  ss = First[st["chain"]["spins"]];
  same = bsolZeroTwistQ[#[[1]] - #[[2]]] & /@ triples;
  generic = Flatten[Position[same, False]];
  out = ConstantArray[Null, Length[triples]];
  Do[out[[k]] = bsolPsiCoincident3[id, triples[[k, 1]], triples[[k, 3]]],
    {k, Flatten[Position[same, True]]}];
  If[MemberQ[out, $Failed], Return[$Failed]];
  If[generic =!= {},
    xx = (((#[[1]] - #[[2]]) #[[3]])/((#[[1]] - #[[3]]) #[[2]]) &) /@
      triples[[generic]];
    gg = bsolJ3WaveG[id, xx];
    If[gg === $Failed, Return[$Failed]];
    pref = (bsolBracket[(#[[1]] - #[[2]]) (#[[2]] - #[[3]]) (#[[3]] - #[[1]]),
               h/3 - ss, hDot/3 - ss] /
            bsolBracket[#[[1]] #[[2]] #[[3]], 2 h/3, 2 hDot/3]) & /@
      triples[[generic]];
    out[[generic]] = pref gg];
  out];

(* Twisted J=3 CENTRAL/DIAGONAL wave function.  Only the dilatation survives, so
     Psi = z3^d Conjugate[z3]^dDot H(z1/z3, z2/z3),
     d = -h - Sum[s_a],  dDot = -hDot - Sum[s_a],
   and Psi picks up Exp[2 Pi I (hDot - h)] = 1 under a common rotation of the
   three coordinates -- the integer-spin condition, satisfied automatically. *)
bsolJ3TwistSingularPointQ[id_, {y1_, y2_}] := Module[
  {lam2 = Exp[2 I $bsolStore[id]["phi"]]},
  AnyTrue[{y1, y2, y1 - 1, y2 - 1, y1 - y2,
           y1 - lam2, y2 - lam2, y1 - lam2 y2},
    bsolNumericallyZeroQ]];

bsolPsiList3Twist[id_, triples_List, limitSpec_:Automatic] := Module[
  {st = $bsolStore[id], h, hDot, sig, yy, hh, singular, generic, res},
  If[!bsolJ3TwistWaveCheck[id], Return[$Failed]];
  h = st["h"]; hDot = h + Lookup[st, "spin", 0];
  sig = Total[st["chain"]["spins"]];
  If[AnyTrue[triples, bsolNumericallyZeroQ[#[[3]]] &],
    Message[BaxterSolutionObj::wavej3zero]; Return[$Failed]];
  yy = {#[[1]]/#[[3]], #[[2]]/#[[3]]} & /@ triples;
  singular = Flatten[Position[bsolJ3TwistSingularPointQ[id, #] & /@ yy, True]];
  generic = Complement[Range[Length[yy]], singular];
  hh = ConstantArray[Null, Length[yy]];
  If[generic =!= {},
    res = J3TwistWaveFunctionG[yy[[generic]], bsolJ3TwistCharges[id],
      st["phi"], st["h"], Sequence @@ bsolJ3TwistOpts[id]];
    If[res === $Failed, Return[$Failed]];
    hh[[generic]] = res];
  If[singular =!= {},
    res = J3TwistWaveFunctionG[yy[[singular]], bsolJ3TwistCharges[id],
      st["phi"], st["h"], "CoincidentLimit" -> limitSpec,
      Sequence @@ bsolJ3TwistOpts[id]];
    If[res === $Failed, Return[$Failed]];
    hh[[singular]] = res["Values"]];
  hh = bsolJ3WaveNormalization[id] hh;
  MapThread[bsolBracket[#1[[3]], -h - sig, -hDot - sig] #2 &, {triples, hh}]];

bsolPsiObject3Twist[id_, limitSpec_][triples_List] /; MatchQ[triples, {{_, _, _} ..}] :=
  bsolPsiList3Twist[id, triples, limitSpec];
bsolPsiObject3Twist[id_, limitSpec_][z1_, z2_, z3_] :=
  With[{r = bsolPsiList3Twist[id, {{z1, z2, z3}}, limitSpec]},
    If[r === $Failed, $Failed, First[r]]];

bsolPsiObject3[id_][triples_List] /; MatchQ[triples, {{_, _, _} ..}] :=
  bsolPsiList3[id, triples];
bsolPsiObject3[id_][z1_, z2_, z3_] := With[{r = bsolPsiList3[id, {{z1, z2, z3}}]},
  If[r === $Failed, $Failed, First[r]]];

(* both origin-normalised bases and their derivatives *)
BaxterSolutionObj[id_]["WaveBasis"] :=
  Function[wArg,
    Module[{kind = bsolCoordinateWaveKind[id], lst, res, st = $bsolStore[id]},
      If[kind === $Failed, $Failed,
        lst = If[ListQ[wArg], wArg, {wArg}];
        res = Which[
          kind === 2,
            J2WaveFunctionBasis[lst, bsolWaveConst[id], st["phi"], st["h"],
              Sequence @@ bsolWaveOpts[id]],
          kind === 4,
            (Message[BaxterSolutionObj::wavej3tbasis]; $Failed),
          True, bsolJ3WaveBasis[id, lst]];
        If[res === $Failed, $Failed, If[ListQ[wArg], res, First[res]]]]]];

(* connection matrices, pairing ratio r, and the six single-valuedness residuals *)
BaxterSolutionObj[id_]["WaveData"] :=
  Switch[bsolCoordinateWaveKind[id],
    2, With[{s = $bsolStore[id]},
      J2WaveFunctionData[bsolWaveConst[id], s["phi"], s["h"],
        Sequence @@ bsolWaveOpts[id]]],
    3, bsolJ3WaveData[id],
    4, Module[{s = $bsolStore[id], n, dat},
      n = bsolJ3WaveNormalization[id];
      dat = J3TwistWaveFunctionData[bsolJ3TwistCharges[id], s["phi"], s["h"],
        Sequence @@ bsolJ3TwistOpts[id]];
      If[dat === $Failed, $Failed,
        Association[dat, "C" -> n dat["C"],
          "PairingMatrix" -> n dat["PairingMatrix"],
          "PairingDiagonal" -> n dat["PairingDiagonal"],
          "Residual" -> Abs[n] dat["Residual"], "Normalization" -> n,
          "NormalizationConvention" ->
            "central/diagonal H(1,1)=Normalization"]]],
    _, $Failed];

(* ---- J = 2 shadow-chain wavefunction -----------------------------------
   The transfer constants and global weights are unchanged; only the local
   representation labels become 1-s_a.  The backend applies the same
   Frobenius/single-valuedness construction.  Its canonical normalisation is
   a unit coefficient of the REGULAR origin block.  The full single-valued
   function need not be finite at the origin: for the physical s_a=1/4 chain
   it behaves as rTilde/|w| (or its inhomogeneous complex-power continuation).

   The physical coordinate shadow transform is normalised independently of
   SoV.  In the paper convention
       N_(1/4)=(2 Pi I)^2,
       Fourier[S_(1/4) f](p)=|p| Fourier[f](p)/(2 Pi),
   compare the first non-analytic coincidence terms.  If
       G = 1 + r [w]^rho + ...,
       GShadowCanonical = rTilde [w]^(rho-1) + ...,
       rho = 1/2 - I (theta1-theta2),
   then S^(1) S^(2) Psi = Csh PsiShadowCanonical with
       Csh = -(2 rho)^2 r/(16 Pi^2 rTilde).
   This is a direct coordinate-space fractional-Laplacian calculation.      *)
bsolGShadowJ2Canonical[id_][wArg_] :=
  If[!bsolWaveCheck[id], $Failed,
    With[{lst = If[ListQ[wArg], wArg, {wArg}], s = $bsolStore[id]},
      With[{res = J2WaveFunctionG[lst, bsolWaveConst[id], s["phi"], s["h"],
                    Sequence @@ bsolShadowWaveOpts[id]]},
        If[res === $Failed, $Failed, If[ListQ[wArg], res, First[res]]]]]];

bsolQuarterSpinQ[x_] :=
  Quiet[TrueQ[PossibleZeroQ[x - 1/4]]] ||
    (NumericQ[x] && Quiet[Abs[N[x] - 1/4] < 10^-12]);

bsolShadowWaveNormKey[id_] :=
  With[{s = $bsolStore[id]},
    Hash[{s["chain"], s["phi"], s["h"], bsolWaveConst[id],
      Lookup[s, "spin", 0], Lookup[s, "waveTerms", 350],
      Lookup[s, "waveDigits", Max[s["Ndig"], 40]]}]];

bsolShadowNormalizationDataJ2[id_] :=
  Module[{s = $bsolStore[id], key, cached, data, dataShadow, r, rTilde,
          theta12, alpha, factor},
    If[!bsolWaveCheck[id], Return[$Failed]];
    If[!And @@ (bsolQuarterSpinQ /@ s["chain"]["spins"]),
      Message[BaxterSolutionObj::shadownorm]; Return[$Failed]];
    key = bsolShadowWaveNormKey[id];
    cached = Lookup[s, "shadowWaveNormCache", None];
    If[cached =!= None && cached[[1]] === key, Return[cached[[2]]]];
    data = J2WaveFunctionData[bsolWaveConst[id], s["phi"], s["h"],
      Sequence @@ bsolWaveOpts[id]];
    dataShadow = J2WaveFunctionData[bsolWaveConst[id], s["phi"], s["h"],
      Sequence @@ bsolShadowWaveOpts[id]];
    If[data === $Failed || dataShadow === $Failed, Return[$Failed]];
    r = data["r"]; rTilde = dataShadow["r"];
    theta12 = Subtract @@ s["chain"]["thetas"];
    alpha = 1 - 2 I theta12;
    factor = -alpha^2 r/(16 Pi^2 rTilde);
    data = <|
      "Factor" -> factor, "r" -> r, "rTilde" -> rTilde,
      "Theta12" -> theta12, "CoincidencePower" -> alpha,
      "KernelNormalization" -> -4 Pi^2,
      "FourierMultiplierPerSite" -> 1/(2 Pi),
      "Convention" ->
        "N_(1/4)=(2 Pi I)^2; Fourier[S_(1/4) f](p)=|p| Fourier[f](p)/(2 Pi)",
      "Relation" ->
        "S_(1/4)^(1) S_(1/4)^(2) Psi = Factor PsiShadowJ2Canonical"|>;
    $bsolStore[id] = Association[$bsolStore[id],
      "shadowWaveNormCache" -> {key, data}];
    data];

BaxterSolutionObj[id_]["ShadowNormalizationDataJ2"] :=
  bsolShadowNormalizationDataJ2[id];
BaxterSolutionObj[id_]["ShadowNormalizationJ2"] :=
  With[{d = bsolShadowNormalizationDataJ2[id]},
    If[d === $Failed, $Failed, d["Factor"]]];

(* Strict state factor multiplying the determinant built from canonical,
   unit-leading q-functions.  The SoV resolution is fixed by exact coordinate
   polynomial probes; its lowest ordinary covector is the constant 1 and hence
   evaluates the strict companion wavefunction at the origin.  This derives
   A = frame/Product QPlus, including the coordinate-independent numerator of
   the primary Mobius Jacobian, without an overlap calibration. *)
bsolSoVNormalizationDataJ2[id_] :=
  Module[{st = $bsolStore[id], ch, th, sp, lam, pts, qvals, qprod, frame},
    ch = st["chain"];
    If[ch["J"] =!= 2,
      Message[BaxterSolutionObj::sovnormj2, ch["J"]]; Return[$Failed]];
    If[bsolOnshell[id] === $Failed, Return[$Failed]];
    th = ch["thetas"]; sp = ch["spins"]; lam = Exp[I st["phi"]];
    pts = MapThread[#1 + I #2 &, {th, sp}];
    qvals = bsolQPlus[id, #, #] & /@ pts;
    If[MemberQ[qvals, $Failed], Return[$Failed]];
    qprod = Times @@ qvals;
    frame = Abs[1 - lam^2]^(2 Total[sp]);
    <|"Normalization" -> frame/qprod,
      "FrameFactor" -> frame,
      "SpecialPoints" -> pts,
      "QPlusValues" -> qvals,
      "QPlusProduct" -> qprod,
      "Convention" ->
        "derived from polynomial SoV resolution and exact lowest covector; strict primary transform; canonical unit-leading q"|>
  ];

BaxterSolutionObj[id_]["SoVNormalizationDataJ2"] :=
  bsolSoVNormalizationDataJ2[id];
BaxterSolutionObj[id_]["SoVNormalizationJ2"] :=
  With[{d = bsolSoVNormalizationDataJ2[id]},
    If[d === $Failed, $Failed, d["Normalization"]]];

(* Physical equal-state norm.  The chain object supplies arbitrary theta1,theta2,
   the unique twist, the weight pair and the already quantised transfer data.
   The returned LogCoefficient includes both 4 Csh and the 2 Pi angular scale
   volume, so ((Psi|Psi)) = LogCoefficient Log[R/Epsilon] + O(1).
   The bracket is the ORDERED one by default; "ReverseFirst" -> False returns
   the legacy <Psi|Psi>.  See the block comment above J2SelfOverlap. *)
bsolSelfOverlapJ2[id_, opts_Association] := Module[
  {s = $bsolStore[id], result, n, nd, ns, nb, patch, reverseFirst},
  If[!bsolWaveCheck[id], Return[$Failed]];
  If[!And @@ (bsolQuarterSpinQ /@ s["chain"]["spins"]),
    Message[BaxterSolutionObj::shadownorm]; Return[$Failed]];
  n = Lookup[opts, "MaxTerms", Lookup[s, "waveTerms", 350]];
  nd = Lookup[opts, "WorkingPrecision", Lookup[s, "waveDigits", Max[s["Ndig"], 40]]];
  ns = Lookup[opts, "SingularOrder", 6];
  nb = Lookup[opts, "BulkOrder", 10];
  patch = Lookup[opts, "PatchFraction", 1/8];
  reverseFirst = TrueQ[Lookup[opts, "ReverseFirst", True]];
  result = J2SelfOverlap[bsolWaveConst[id], s["phi"],
    {s["h"], BaxterSolutionObj[id]["hDot"]},
    "Thetas" -> s["chain"]["thetas"], "Spins" -> s["chain"]["spins"],
    "SingularOrder" -> ns, "BulkOrder" -> nb, "PatchFraction" -> patch,
    "MaxTerms" -> n, "WorkingPrecision" -> nd,
    "ReverseFirst" -> reverseFirst];
  If[result === $Failed, Return[$Failed]];
  Join[<|"phi" -> s["phi"], "h" -> s["h"],
    "hDot" -> BaxterSolutionObj[id]["hDot"],
    "Thetas" -> s["chain"]["thetas"],
    "TransferConstants" -> bsolWaveConst[id]|>, result]
];

BaxterSolutionObj[id_]["SelfOverlapJ2"] := bsolSelfOverlapJ2[id, <||>];
BaxterSolutionObj[id_]["SelfOverlapJ2", opts___Rule] :=
  bsolSelfOverlapJ2[id, Association[opts]];

(* ---------- sol["PairOverlap"][other] --------------------------------------
   The companion-frame overlap of two solution objects on the SAME chain.  The
   receiver is the un-shadowed entry, the argument the shadowed one -- the
   order matters, as it does in <A|B>: the companion bracket transforms and
   inverts the second entry.  For two states that both have h < 1/2 either
   order is admissible and the two must agree; that is the standard internal
   check of the coordinate side.                                             *)

BaxterSolutionObj::pairchain =
  "The two solutions must live on the same chain: thetas `1` vs `2`, spins `3` vs `4`.";
BaxterSolutionObj::pairobj =
  "sol[\"PairOverlap\"] expects another BaxterSolutionObj; received `1`.";

bsolPairOverlap[idA_, other_, opts_Association] := Module[
  {idB, sA, sB, n, nd, ns, nb, no, gl, tr, reverseFirst, result},
  If[!MatchQ[other, BaxterSolutionObj[_]],
    Message[BaxterSolutionObj::pairobj, other]; Return[$Failed]];
  idB = First[other];
  If[!bsolWaveCheck[idA] || !bsolWaveCheck[idB], Return[$Failed]];
  sA = $bsolStore[idA]; sB = $bsolStore[idB];
  If[sA["chain"]["thetas"] =!= sB["chain"]["thetas"] ||
     sA["chain"]["spins"] =!= sB["chain"]["spins"],
    Message[BaxterSolutionObj::pairchain, sA["chain"]["thetas"],
      sB["chain"]["thetas"], sA["chain"]["spins"], sB["chain"]["spins"]];
    Return[$Failed]];
  If[!And @@ (bsolQuarterSpinQ /@ sA["chain"]["spins"]),
    Message[BaxterSolutionObj::shadownorm]; Return[$Failed]];
  n  = Lookup[opts, "MaxTerms", Lookup[sA, "waveTerms", 260]];
  nd = Lookup[opts, "WorkingPrecision", Lookup[sA, "waveDigits", Max[sA["Ndig"], 40]]];
  ns = Lookup[opts, "SingularOrder", 4];
  nb = Lookup[opts, "BulkOrder", 5];
  no = Lookup[opts, "OuterOrder", 4];
  gl = Lookup[opts, "GradeLevels", 2];
  tr = Lookup[opts, "TRange", 5];
  reverseFirst = TrueQ[Lookup[opts, "ReverseFirst", True]];
  result = J2PairOverlap[bsolWaveConst[idA], sA["phi"],
    {sA["h"],sA["h"]+Lookup[sA,"spin",0]},
    bsolWaveConst[idB], sB["phi"],
    {sB["h"],sB["h"]+Lookup[sB,"spin",0]},
    "Thetas" -> sA["chain"]["thetas"], "Spins" -> sA["chain"]["spins"],
    "SingularOrder" -> ns, "BulkOrder" -> nb, "OuterOrder" -> no,
    "GradeLevels" -> gl, "TRange" -> tr,
    "MaxTerms" -> n, "WorkingPrecision" -> nd,
    "ReverseFirst" -> reverseFirst];
  If[result === $Failed, Return[$Failed]];
  result];

BaxterSolutionObj[id_]["PairOverlap"] :=
  Function[other, bsolPairOverlap[id, other, <||>]];
BaxterSolutionObj[id_]["PairOverlap", opts___Rule] :=
  Function[other, bsolPairOverlap[id, other, Association[opts]]];

(* Ordered left/right bracket ((A|B)); A is represented by its right
   wavefunction on the reversed chain and then acted on by site reversal R.
   This is what "PairOverlap" itself does by default; the two spellings exist
   so that a call can say which bracket it means without relying on the
   default. *)
BaxterSolutionObj[id_]["LRPairOverlap"] :=
  Function[other, bsolPairOverlap[id, other, <|"ReverseFirst" -> True|>]];
BaxterSolutionObj[id_]["LRPairOverlap", opts___Rule] :=
  Function[other, bsolPairOverlap[id, other,
    Join[Association[opts], <|"ReverseFirst" -> True|>]]];

(* LEGACY raw right/right companion pairing <Psi^C_A|Psi^C_B> (backend mode 5),
   kept only for reproducing numbers published before the site reversal was
   found.  It is NOT the bracket in which the transfer matrix is symmetric. *)
BaxterSolutionObj[id_]["CompanionPairOverlap"] :=
  Function[other, bsolPairOverlap[id, other, <|"ReverseFirst" -> False|>]];
BaxterSolutionObj[id_]["CompanionPairOverlap", opts___Rule] :=
  Function[other, bsolPairOverlap[id, other,
    Join[Association[opts], <|"ReverseFirst" -> False|>]]];


(* Analytically reduced J=3 equal-state norm.  The C++ backend always uses
   the canonical C00=1 ordinary and global-shadow solutions.  A stored
   waveNormalization N therefore multiplies the bilinear overlap by N^2. *)
bsolSelfOverlapJ3[id_, opts_Association] := Module[
  {s = $bsolStore[id], result, n, nd, ns, nb, patch, norm, scale},
  If[!bsolJ3WaveCheck[id], Return[$Failed]];
  n = Lookup[opts, "MaxTerms", Lookup[s, "waveTerms", 350]];
  nd = Lookup[opts, "WorkingPrecision", Lookup[s, "waveDigits", Max[s["Ndig"], 40]]];
  ns = Lookup[opts, "SingularOrder", 6];
  nb = Lookup[opts, "BulkOrder", 10];
  patch = Lookup[opts, "PatchFraction", 1/8];
  (* At J = 3 the ordered and companion brackets coincide identically; the
     option is threaded through only so that the two lengths have the same
     API.  See the block comment above J3SelfOverlap. *)
  result = J3SelfOverlap[bsolWaveConst[id],
    {s["h"], BaxterSolutionObj[id]["hDot"]},
    "Thetas" -> s["chain"]["thetas"], "Spins" -> s["chain"]["spins"],
    "SingularOrder" -> ns, "BulkOrder" -> nb, "PatchFraction" -> patch,
    "MaxTerms" -> n, "WorkingPrecision" -> nd,
    "ReverseFirst" -> TrueQ[Lookup[opts, "ReverseFirst", True]]];
  If[result === $Failed, Return[$Failed]];
  norm = bsolJ3WaveNormalization[id]; scale = norm^2;
  result = Association[result,
    "ReducedNormFactorLow" -> scale result["ReducedNormFactorLow"],
    "ReducedNormFactorHigh" -> scale result["ReducedNormFactorHigh"],
    "LogCoefficientLow" -> scale result["LogCoefficientLow"],
    "LogCoefficientHigh" -> scale result["LogCoefficientHigh"],
    "LogCoefficient" -> scale result["LogCoefficient"],
    "AbsoluteChange" -> Abs[scale] result["AbsoluteChange"],
    "WaveNormalization" -> norm, "WaveNormalizationScale" -> scale];
  Join[<|"phi" -> s["phi"], "h" -> s["h"],
    "hDot" -> BaxterSolutionObj[id]["hDot"],
    "Thetas" -> s["chain"]["thetas"],
    "TransferConstants" -> bsolWaveConst[id]|>, result]
];

BaxterSolutionObj[id_]["SelfOverlapJ3"] := bsolSelfOverlapJ3[id, <||>];
BaxterSolutionObj[id_]["SelfOverlapJ3", opts___Rule] :=
  bsolSelfOverlapJ3[id, Association[opts]];

(* Exact endpoint coefficients from the on-shell connection data. *)
bsolEndpointData[id_] := Module[{s = $bsolStore[id]},
  If[!bsolWaveCheck[id], Return[$Failed]];
  J2EndpointData[bsolWaveConst[id], s["phi"], s["h"],
    Sequence @@ bsolWaveOpts[id]]];

BaxterSolutionObj[id_]["EndpointData"] := bsolEndpointData[id];
BaxterSolutionObj[id_]["N3"] :=
  With[{d = bsolEndpointData[id]}, If[d === $Failed, $Failed, d["N3"]]];
BaxterSolutionObj[id_]["KPlusEndpoint"] :=
  With[{d = bsolEndpointData[id]}, If[d === $Failed, $Failed, d["KPlus"]]];

(* ---- on-shell spectral derivative and N2 ---------------------------------

   At fixed conformal spin S = hDot-h, Delta = h+hDot = 2 h+S.  Differentiating
   the unambiguous quantity X = xi^(2J) rather than a chosen J-th root gives

       Dxi = xi^2 dDelta/d(xi^2) = 2 J X/(dX/dh).

   Thus Dxi is independent of the root used for xi^2.  Each displaced point is
   solved from the current transfer data, which continues the same local branch.
   Two centred differences (dh and dh/2) are Richardson-combined by default. *)
BaxterSolutionObj::dxistep =
  "The spectral-derivative step must be a positive numeric value; received `1`.";
BaxterSolutionObj::dxisettings =
  "DerivativeMaxN, DerivativeNshift and DerivativeDigits must be positive integers; received `1`.";
BaxterSolutionObj::dxizero =
  "The numerical derivative d(xi^(2J))/dh vanished, so Dxi is singular.";
BaxterSolutionObj::dxires =
  "On-shell continuation at h=`1` stopped with residual `2`, above the requested 10^(-`3`).";
BaxterSolutionObj::dxinoxi =
  "Dxi = xi^2 dDelta/d(xi^2) cannot be computed on this chain: the coupling xi \
(eq. 30 of arXiv:2512.22996) is defined only on a magnon chain, and the \
inhomogeneities `1` with site spins `2` are not one.  The norm itself is \
unaffected -- use sol[\"SelfOverlapJ2\"] for it, and sol[\"calN2\"], which then \
returns N2 with the inert symbol Dxi in place of the spectral factor, or pass \
an externally known value as \"Dxi\"->value.";

bsolDxiData[id_, opts_Association] := Module[
  {s = $bsolStore[id], os, cacheKey, cached, J, spinS, h0, dh,
   dMax, dShift, dDigits, embedded, maxIter, targetPrec, evalPts, fdEps,
   method, solveRules, aSeed, aDotSeed, base, x0, xi2, continue,
   p1, m1, p2, m2, raw1, raw2, raw, d1, d2, dFinal,
   absChange, relChange, result, tiny},

  (* the chain check comes first: it is the fundamental obstruction and does
     not depend on any attached data, so an inhomogeneous chain reports the
     single relevant message rather than also complaining about on-shell data *)
  If[!bsolMagnonChainQ[id],
    Message[BaxterSolutionObj::dxinoxi,
      ToString[$bsolStore[id]["chain"]["thetas"], InputForm],
      ToString[$bsolStore[id]["chain"]["spins"], InputForm]];
    Return[$Failed]];
  os = bsolOnshell[id];
  If[os === $Failed, Return[$Failed]];

  cacheKey = Hash[{bsolOnshellKey[id], Normal[KeyTake[opts,
    {"DerivativeStep", "DerivativeMaxN", "DerivativeNshift",
     "DerivativeDigits", "EmbeddedDerivative", "DerivativeMaxIterations",
     "DerivativeTargetPrecision", "DerivativeEvalPoints",
     "DerivativeFiniteDiffEps", "DerivativeMethod"}]]}];
  cached = Lookup[s, "dxiCache", None];
  If[cached =!= None && cached[[1]] === cacheKey, Return[cached[[2]]]];

  J = s["chain"]["J"];
  spinS = Lookup[s, "spin", 0];
  h0 = s["h"];
  dh = Lookup[opts, "DerivativeStep", 1/1000];
  If[!NumericQ[dh] || !TrueQ[Re[N[dh]] > 0] || !TrueQ[Im[N[dh]] == 0],
    Message[BaxterSolutionObj::dxistep, dh]; Return[$Failed]];

  dMax = Replace[Lookup[opts, "DerivativeMaxN", Automatic],
    Automatic :> Min[s["maxN"], 40]];
  dShift = Replace[Lookup[opts, "DerivativeNshift", Automatic],
    Automatic :> Min[s["nshift"], 30]];
  dDigits = Replace[Lookup[opts, "DerivativeDigits", Automatic],
    Automatic :> Min[s["Ndig"], 30]];
  If[!TrueQ[And @@ (Function[x, IntegerQ[x] && x > 0] /@
       {dMax, dShift, dDigits})],
    Message[BaxterSolutionObj::dxisettings, {dMax, dShift, dDigits}];
    Return[$Failed]];
  dh = N[dh, dDigits];
  embedded = TrueQ[Lookup[opts, "EmbeddedDerivative", True]];
  maxIter = Lookup[opts, "DerivativeMaxIterations", 12];
  targetPrec = Replace[Lookup[opts, "DerivativeTargetPrecision", Automatic],
    Automatic :> Max[8, Floor[dDigits/2] - 1]];
  evalPts = Lookup[opts, "DerivativeEvalPoints", Automatic];
  fdEps = Lookup[opts, "DerivativeFiniteDiffEps", Automatic];
  method = Lookup[opts, "DerivativeMethod", "LM"];
  solveRules = {"MaxIterations" -> maxIter,
    "TargetPrecision" -> targetPrec, "EvalPoints" -> evalPts,
    "FiniteDiffEps" -> fdEps, "Method" -> method,
    "ComplexTwist" -> BaxterSolutionObj[id]["ComplexTwist"]};
  aSeed = s["aFree"];
  aDotSeed = os["aFreeDot"];

  base = BaxterSolution[s["chain"], s["phi"], {h0, h0 + spinS}, aSeed,
    dMax, dShift, dDigits,
    "ComplexTwist" -> BaxterSolutionObj[id]["ComplexTwist"]];
  base["SetOnshell"][<|"aFreeDot" -> aDotSeed, "c" -> os["c"]|>];
  x0 = base["Xi2J"];
  xi2 = base["Xi"];
  If[x0 === $Failed || xi2 === $Failed, Return[$Failed]];

  continue[delta_] := Module[{obj, soln, x},
    obj = BaxterSolution[s["chain"], s["phi"],
      {h0 + delta, h0 + delta + spinS}, aSeed,
      dMax, dShift, dDigits,
      "ComplexTwist" -> BaxterSolutionObj[id]["ComplexTwist"]];
    soln = obj["SolveOnshell"][aDotSeed, Sequence @@ solveRules];
    If[soln === $Failed || !AssociationQ[soln], Return[$Failed]];
    If[!NumericQ[soln["Residual"]] ||
       !TrueQ[soln["Residual"] <= 10^(-targetPrec)],
      Message[BaxterSolutionObj::dxires, h0 + delta,
        Lookup[soln, "Residual", Missing["NotAvailable"]], targetPrec];
      Return[$Failed]];
    obj["SetOnshell"][soln];
    x = obj["Xi2J"];
    If[x === $Failed, Return[$Failed]];
    <|"h" -> h0 + delta, "Xi2J" -> x,
      "aFree" -> soln["aFree"], "aFreeDot" -> soln["aFreeDot"],
      "c" -> soln["c"], "Residual" -> soln["Residual"],
      "Iterations" -> soln["Iterations"]|>];

  p1 = continue[dh]; m1 = continue[-dh];
  If[p1 === $Failed || m1 === $Failed, Return[$Failed]];
  raw1 = (p1["Xi2J"] - m1["Xi2J"])/(2 dh);
  If[TrueQ[PossibleZeroQ[raw1]], Message[BaxterSolutionObj::dxizero]; Return[$Failed]];
  d1 = 2 J x0/raw1;

  If[embedded,
    p2 = continue[dh/2]; m2 = continue[-dh/2];
    If[p2 === $Failed || m2 === $Failed, Return[$Failed]];
    raw2 = (p2["Xi2J"] - m2["Xi2J"])/dh;
    raw = (4 raw2 - raw1)/3;
    If[TrueQ[PossibleZeroQ[raw]], Message[BaxterSolutionObj::dxizero]; Return[$Failed]];
    d2 = 2 J x0/raw2;
    dFinal = 2 J x0/raw;
    absChange = Abs[dFinal - d2];
    tiny = 10^(-Max[6, Floor[dDigits/2]]);
    relChange = absChange/Max[Abs[dFinal], tiny],
    p2 = m2 = Missing["NotComputed"];
    raw2 = Missing["NotComputed"];
    raw = raw1; d2 = Missing["NotComputed"];
    dFinal = d1; absChange = relChange = Missing["NotComputed"]];

  result = <|
    "Dxi" -> dFinal,
    "Xi2J" -> x0, "XiSquared" -> xi2, "J" -> J,
    "DerivativeXi2JDeltah" -> raw,
    "dDeltaDXiSquared" -> dFinal/xi2,
    "dXiSquaredDDelta" -> xi2/dFinal,
    "DerivativeStep" -> dh, "EmbeddedDerivative" -> embedded,
    "DxiFullStep" -> d1, "DxiHalfStep" -> d2,
    "AbsoluteChange" -> absChange, "RelativeChange" -> relChange,
    "Formula" -> "Dxi = 2 J xi^(2J) / d_h xi^(2J), at fixed S and twist",
    "Settings" -> <|"MaxN" -> dMax, "Nshift" -> dShift,
      "Digits" -> dDigits, "TargetPrecision" -> targetPrec,
      "MaxIterations" -> maxIter, "Method" -> method|>,
    "FullStepContinuation" -> <|"Plus" -> p1, "Minus" -> m1|>,
    "HalfStepContinuation" -> <|"Plus" -> p2, "Minus" -> m2|>|>;
  $bsolStore[id] = Association[$bsolStore[id], "dxiCache" -> {cacheKey, result}];
  result];

BaxterSolutionObj[id_]["DxiData"] := bsolDxiData[id, <||>];
BaxterSolutionObj[id_]["DxiData", opts___Rule] :=
  bsolDxiData[id, Association[opts]];
BaxterSolutionObj[id_]["Dxi"] :=
  With[{d = bsolDxiData[id, <||>]}, If[d === $Failed, $Failed, d["Dxi"]]];
BaxterSolutionObj[id_]["Dxi", opts___Rule] :=
  With[{d = bsolDxiData[id, Association[opts]]},
    If[d === $Failed, $Failed, d["Dxi"]]];

bsolDefaultSelfOverlap[id_, opts_Association] :=
  Switch[$bsolStore[id]["chain"]["J"],
    2, bsolSelfOverlapJ2[id, opts],
    3, bsolSelfOverlapJ3[id, opts],
    _, $Failed];

(* The two factors of N2 = (J/2) UVLogCoefficient/Dxi have DIFFERENT domains of
   validity.  The norm is fully general in the inhomogeneities: SelfOverlapJ2
   reads theta_1, theta_2 straight off the chain.  The spectral factor is not:
   xi exists only on a magnon chain (bsolMagnonChainQ).  Rather than refuse the
   whole computation off that locus, "Dxi" chooses what to divide by:
     Automatic   numeric continuation on a magnon chain, else the inert symbol
     "Symbolic"  always the inert symbol Dxi
     value       any expression, numeric or symbolic, inserted as given
   so N2 comes back as (numeric coefficient)/Dxi for generic theta and the
   caller substitutes a spectral factor obtained elsewhere.  "N2Numerator" is
   the theta-general half, N2 Dxi, which never carries the ambiguity.        *)
bsolCalN2Data[id_, opts_Association] := Module[
  {dxiOpt, dx, dxiVal, status, norm, n2, J},
  dxiOpt = Lookup[opts, "Dxi", Automatic];
  Which[
    dxiOpt === Automatic,
      If[bsolMagnonChainQ[id],
        dx = bsolDxiData[id, opts];
        If[dx === $Failed, Return[$Failed]];
        dxiVal = dx["Dxi"]; status = "Numeric",
        dx = Missing["NotApplicable"];
        dxiVal = Dxi; status = "Symbolic"],
    dxiOpt === "Symbolic" || dxiOpt === Dxi,
      dx = Missing["NotComputed"]; dxiVal = Dxi; status = "Symbolic",
    True,
      dx = Missing["NotComputed"]; dxiVal = dxiOpt; status = "Supplied"];

  norm = Lookup[opts, "NormData", Automatic];
  If[norm === Automatic, norm = bsolDefaultSelfOverlap[id, opts]];
  If[norm === $Failed || !AssociationQ[norm] ||
     !KeyExistsQ[norm, "LogCoefficient"], Return[$Failed]];
  If[!KeyExistsQ[norm, "J"],
    norm = Append[norm, "J" -> $bsolStore[id]["chain"]["J"]]];
  J = Lookup[norm, "J", $bsolStore[id]["chain"]["J"]];
  n2 = calN2[norm, dxiVal];
  <|"N2" -> n2, "Dxi" -> dxiVal, "DxiStatus" -> status,
    "J" -> J, "ChainLengthFactor" -> J/2,
    "UVLogCoefficient" -> -norm["LogCoefficient"],
    "N2Numerator" -> -(J/2) norm["LogCoefficient"],
    "Thetas" -> $bsolStore[id]["chain"]["thetas"],
    "MagnonChain" -> bsolMagnonChainQ[id],
    (* Which bracket the norm half was computed in.  Since Sep 5 2026 the
       default is the ordered ((Psi|Psi)); "ReverseFirst"->False is forwarded
       to SelfOverlapJ2/SelfOverlapJ3 and reproduces the legacy <Psi|Psi>. *)
    "Bracket" -> Lookup[norm, "Bracket", Missing["NotProvided"]],
    "ReverseFirst" -> Lookup[norm, "ReverseFirst", Missing["NotProvided"]],
    "CoefficientOf" ->
      "Log[EpsilonUV] in " <> ToString[Lookup[norm, "Bracket", "((Psi|Psi))"]],
    "Formula" -> "N2 = (J/2) UVLogCoefficient / Dxi = N2Numerator / Dxi",
    "DxiData" -> dx, "NormData" -> norm|>];

BaxterSolutionObj[id_]["calN2"] :=
  With[{d = bsolCalN2Data[id, <||>]}, If[d === $Failed, $Failed, d["N2"]]];
(* The explicit first-Rule form also makes repeated Get[...] development loads
   override the pre-automatic historical calN2[dXi_,opts___Rule] subvalue. *)
BaxterSolutionObj[id_]["calN2", opt_Rule, opts___Rule] :=
  With[{d = bsolCalN2Data[id, Association[opt, opts]]},
    If[d === $Failed, $Failed, d["N2"]]];
BaxterSolutionObj[id_]["calN2", opts___Rule] :=
  With[{d = bsolCalN2Data[id, Association[opts]]},
    If[d === $Failed, $Failed, d["N2"]]];
BaxterSolutionObj[id_]["calN2Data"] := bsolCalN2Data[id, <||>];
BaxterSolutionObj[id_]["calN2Data", opts___Rule] :=
  bsolCalN2Data[id, Association[opts]];

(* Explicit override when Dxi was obtained elsewhere, or is to be left inert:
   the value may be numeric or symbolic (sol["calN2", Dxi] is the documented
   spelling), so the pattern excludes only the option-list form.             *)
BaxterSolutionObj[id_]["calN2", dXi_ /; !MatchQ[dXi, _Rule], opts___Rule] :=
  Module[{norm = Lookup[Association[opts], "NormData", Automatic]},
    If[norm === Automatic, norm = bsolDefaultSelfOverlap[id, Association[opts]]];
    If[AssociationQ[norm] && !KeyExistsQ[norm, "J"],
      norm = Append[norm, "J" -> $bsolStore[id]["chain"]["J"]]];
    If[norm === $Failed, $Failed, calN2[norm, dXi]]];

BaxterSolutionObj[id_]["calN2Data", dXi_ /; !MatchQ[dXi, _Rule], opts___Rule] :=
  bsolCalN2Data[id, Association[{opts}, "Dxi" -> dXi]];

bsolShadowNormFactor[id_, norm_] :=
  Switch[norm,
    "Canonical", 1,
    "ShadowTransform", BaxterSolutionObj[id]["ShadowNormalizationJ2"],
    _, Message[BaxterSolutionObj::shadownormopt, norm]; $Failed];

bsolGShadowJ2Output[id_, norm_][wArg_] :=
  Module[{factor = bsolShadowNormFactor[id, norm], value},
    If[factor === $Failed, Return[$Failed]];
    value = bsolGShadowJ2Canonical[id][wArg];
    If[value === $Failed, $Failed, factor value]];

BaxterSolutionObj[id_]["GShadowJ2"] :=
  bsolGShadowJ2Output[id, "Canonical"];
BaxterSolutionObj[id_]["GShadowJ2", opts___Rule] :=
  bsolGShadowJ2Output[id,
    Lookup[Association[opts], "Normalization", "Canonical"]];

bsolPsiShadowJ2List[id_, pairs_List] :=
  Module[{s = $bsolStore[id], zc, ww, gg, sigmaShadow, hb},
    If[!bsolWaveCheck[id], Return[$Failed]];
    sigmaShadow = Total[bsolShadowSpins[id]];
    hb = s["h"] + Lookup[s, "spin", 0];
    zc = (#[[1]] + #[[2]])/2 & /@ pairs;
    ww = (#[[1]] - #[[2]])/(#[[1]] + #[[2]]) & /@ pairs;
    gg = J2WaveFunctionG[ww, bsolWaveConst[id], s["phi"], s["h"],
           Sequence @@ bsolShadowWaveOpts[id]];
    If[gg === $Failed, Return[$Failed]];
    MapThread[
      Abs[#1]^(-(s["h"] + hb) - 2 sigmaShadow)
        Exp[I Lookup[s, "spin", 0] Arg[#1]] #2 &,
      {zc, gg}]];

bsolPsiShadowJ2Central[id_][pairs_List] /;
    MatchQ[pairs, {{_, _} ..}] := bsolPsiShadowJ2List[id, pairs];
bsolPsiShadowJ2Central[id_][z1_, z2_] :=
  With[{r = bsolPsiShadowJ2List[id, {{z1, z2}}]},
    If[r === $Failed, $Failed, First[r]]];

bsolPsiShadowJ2CompList[id_, pairs_List] :=
  Module[{lam = bsolLambda[id], sp = bsolShadowSpins[id], wpairs, gg},
    wpairs = Map[bsolToCentral[lam], pairs, {2}];
    gg = bsolPsiShadowJ2List[id, wpairs];
    If[gg === $Failed, $Failed, (bsolFrameWeight[lam, sp] /@ pairs) gg]];

bsolPsiShadowJ2Companion[id_][pairs_List] /;
    MatchQ[pairs, {{_, _} ..}] := bsolPsiShadowJ2CompList[id, pairs];
bsolPsiShadowJ2Companion[id_][z1_, z2_] :=
  With[{r = bsolPsiShadowJ2CompList[id, {{z1, z2}}]},
    If[r === $Failed, $Failed, First[r]]];

bsolPsiShadowJ2RawDispatch[id_, frame_] :=
  Which[
    ! MemberQ[{"Central", "Companion"}, frame],
      Message[BaxterSolutionObj::frame, frame]; $Failed,
    ! bsolWaveCheck[id], $Failed,
    frame === "Central", bsolPsiShadowJ2Central[id],
    True, bsolPsiShadowJ2Companion[id]];

bsolPsiShadowJ2Output[id_, frame_, norm_][pairs_List] /;
    MatchQ[pairs, {{_, _} ..}] :=
  Module[{factor = bsolShadowNormFactor[id, norm], raw},
    If[factor === $Failed, Return[$Failed]];
    raw = bsolPsiShadowJ2RawDispatch[id, frame];
    If[raw === $Failed, Return[$Failed]];
    raw = raw[pairs];
    If[raw === $Failed, $Failed, factor raw]];

bsolPsiShadowJ2Output[id_, frame_, norm_][z1_, z2_] :=
  With[{r = bsolPsiShadowJ2Output[id, frame, norm][{{z1, z2}}]},
    If[r === $Failed, $Failed, First[r]]];

bsolPsiShadowJ2Dispatch[id_, frame_, norm_] :=
  If[! MemberQ[{"Central", "Companion"}, frame],
    Message[BaxterSolutionObj::frame, frame]; $Failed,
    bsolPsiShadowJ2Output[id, frame, norm]];

BaxterSolutionObj[id_]["PsiShadowJ2"] :=
  bsolPsiShadowJ2Dispatch[id, "Central", "Canonical"];
BaxterSolutionObj[id_]["PsiShadowJ2", opts___Rule] :=
  With[{assoc = Association[opts]},
    bsolPsiShadowJ2Dispatch[id,
      Lookup[assoc, "Frame", "Central"],
      Lookup[assoc, "Normalization", "Canonical"]]];

BaxterSolutionObj[id_]["WaveBasisShadowJ2"] :=
  Function[wArg,
    If[!bsolWaveCheck[id], $Failed,
      With[{lst = If[ListQ[wArg], wArg, {wArg}], s = $bsolStore[id]},
        With[{res = J2WaveFunctionBasis[lst, bsolWaveConst[id], s["phi"], s["h"],
                      Sequence @@ bsolShadowWaveOpts[id]]},
          If[res === $Failed, $Failed, If[ListQ[wArg], res, First[res]]]]]]];

BaxterSolutionObj[id_]["WaveDataShadowJ2"] :=
  If[!bsolWaveCheck[id], $Failed,
    With[{s = $bsolStore[id]},
      J2WaveFunctionData[bsolWaveConst[id], s["phi"], s["h"],
        Sequence @@ bsolShadowWaveOpts[id]]]];

(* quantise from a seed and STORE the result, so that sol["Psi"] is ready to use *)
(* ======================================================================
   Twist frames, and the J = 1 wavefunction.

   The twist has two standard frames, differing by where its fixed points sit:

     central / diagonal   Lambda_D = diag(lam, 1/lam)          fixed 0, Infinity
     companion            Lambda_C = {{lam+1/lam, -1},{1, 0}}  fixed lam, 1/lam

   so the companion frame puts the twist fixed points AT the twist eigenvalues.
   The two are related by the Mobius map (see the J=1 notes); the
   residual freedom in it is a dilatation of the central frame, fixed here by
   taking

     companion z  -->  central   m(z)    = (1 - lam z)/(z - lam),
     central   w  -->  companion mInv(w) = (lam w + 1)/(w + lam),

   which are inverse to each other.  The per-site weight is the STRICT primary
   Jacobian

     Psi_companion(z) = Prod_a Abs[lam^2-1]^{2 s_a}
                               Abs[z_a-lam]^{-4 s_a} Psi_central(m(z)).

   The coordinate-independent numerator is part of the absolute state
   normalisation and must never be absorbed.  Builds before Sep 6 2026 omitted
   it; that omission generated the spurious sin(phi) factors in comparisons of
   twist- and coordinate-regulated norms.

   The CENTRAL wavefunction is the normalization reference at J=1, J=2, and
   twisted J=3;
   the companion wavefunction is its strict conformal transform.  Thus the two
   calls describe exactly the same normalized state at corresponding points.

   Selection:  sol["Psi"][...]                        central (the default),
               sol["Psi", "Frame" -> "Companion"][...] companion.
   ====================================================================== *)

BaxterSolutionObj::frame =
  "\"Frame\" must be \"Central\" or \"Companion\"; received `1`.";
BaxterSolutionObj::psiJ =
  "sol[\"Psi\"] is implemented for J = 1, J = 2, and J = 3; this chain has J = `1`.";
BaxterSolutionObj::wavej3frame =
  "The untwisted J = 3 wavefunction is defined in its conformal coordinate frame; Frame -> `1` is not implemented.";

bsolLambda[id_] := Exp[I $bsolStore[id]["phi"]];

(* the frame map, an involution *)
bsolToCentral[lam_][z_]   := (1 - lam z)/(z - lam);
bsolToCompanion[lam_][w_] := (lam w + 1)/(w + lam);

(* [x]^{{alpha, alphaDot}} = x^alpha xbar^alphaDot on the Euclidean slice
   xbar = Conjugate[x], written single-valuedly.  The sign of the phase is the
   one already used for Psi at J = 2, where p - pdot = hDot - h = S gives
   Exp[I S Arg[Z]]. *)
bsolBracket[x_, alpha_, alphaDot_] :=
  Abs[x]^(alpha + alphaDot) Exp[I (alpha - alphaDot) Arg[x]];

(* Strict scalar primary Jacobian:
     Prod_a |m'(z_a)|^(2 s_a)
       = Prod_a Abs[lam^2-1]^(2 s_a) Abs[z_a-lam]^(-4 s_a).
   It is real and positive on the Euclidean slice. *)
bsolFrameWeight[lam_, spins_List][pt_List] :=
  Abs[lam^2 - 1]^(2 Total[spins]) *
    Times @@ MapThread[Abs[#1 - lam]^(-4 #2) &, {pt, spins}];

(* ---- J = 2: central primary, companion induced ---- *)
bsolPsiCompList2[id_, pairs_List] :=
  Module[{lam = bsolLambda[id], sp = $bsolStore[id]["chain"]["spins"], wpairs, gg},
    wpairs = Map[bsolToCentral[lam], pairs, {2}];
    gg = bsolPsiList[id, wpairs];
    If[gg === $Failed, $Failed, (bsolFrameWeight[lam, sp] /@ pairs) gg]];

bsolPsiComp2[id_][pairs_List] /; MatchQ[pairs, {{_, _} ..}] :=
  bsolPsiCompList2[id, pairs];
bsolPsiComp2[id_][z1_, z2_] :=
  With[{r = bsolPsiCompList2[id, {{z1, z2}}]},
    If[r === $Failed, $Failed, First[r]]];

(* ---- twisted J = 3: central solution plus strict companion transform ---- *)
bsolPsiCompList3Twist[id_, triples_List, limitSpec_:Automatic] := Module[
  {lam = bsolLambda[id], sp = $bsolStore[id]["chain"]["spins"], wtriples, psi},
  wtriples = Map[bsolToCentral[lam], triples, {2}];
  psi = bsolPsiList3Twist[id, wtriples, limitSpec];
  If[psi === $Failed, $Failed,
    (bsolFrameWeight[lam, sp] /@ triples) psi]];

bsolPsiComp3Twist[id_, limitSpec_][triples_List] /;
    MatchQ[triples, {{_, _, _} ..}] :=
  bsolPsiCompList3Twist[id, triples, limitSpec];
bsolPsiComp3Twist[id_, limitSpec_][z1_, z2_, z3_] :=
  With[{r = bsolPsiCompList3Twist[id, {{z1, z2, z3}}, limitSpec]},
    If[r === $Failed, $Failed, First[r]]];

(* ---- J = 1: central normalization reference, companion strict transform ---- *)
bsolPsiCompVal1[id_, z_] :=
  Module[{st = $bsolStore[id], sa, h, hb, lam},
    sa = st["chain"]["spins"][[1]];  h = st["h"];
    hb = h + Lookup[st, "spin", 0];  lam = Exp[I st["phi"]];
    Abs[lam^2 - 1]^(2 sa) *
      bsolBracket[1 - z lam, -sa - h, -sa - hb] *
      bsolBracket[z - lam,   -sa + h, -sa + hb]];

bsolPsiCenVal1[id_, w_] :=
  Module[{st = $bsolStore[id], sa, h, hb},
    sa = st["chain"]["spins"][[1]]; h = st["h"];
    hb = h + Lookup[st, "spin", 0];
    bsolBracket[w, -h - sa, -hb - sa]];

bsolPsi1[id_, "Companion"][z_?NumericQ] := bsolPsiCompVal1[id, z];
bsolPsi1[id_, "Central"][w_?NumericQ]   := bsolPsiCenVal1[id, w];
bsolPsi1[id_, f_][pts_List]             := bsolPsi1[id, f] /@ pts;

bsolFailedWaveFunction[] := Function[Null, $Failed, HoldAll];

(* ---- dispatch ---- *)
bsolPsiDispatch[id_, frame_, assoc_:<||>] :=
  Module[{J = $bsolStore[id]["chain"]["J"], limitSpec},
    limitSpec = Lookup[assoc, "CoincidentLimit", Automatic];
    Which[
      ! MemberQ[{"Central", "Companion"}, frame],
        Message[BaxterSolutionObj::frame, frame]; $Failed,
      J === 1, bsolPsi1[id, frame],
      J === 2, If[frame === "Central", bsolPsiObject[id], bsolPsiComp2[id]],
      J === 3 && !bsolZeroTwistQ[$bsolStore[id]["phi"]],
        If[!bsolJ3TwistWaveCheck[id], bsolFailedWaveFunction[],
          If[frame === "Central", bsolPsiObject3Twist[id, limitSpec],
            bsolPsiComp3Twist[id, limitSpec]]],
      J === 3,
        If[!bsolJ3WaveCheck[id], bsolFailedWaveFunction[],
          If[frame === "Central", bsolPsiObject3[id],
            Message[BaxterSolutionObj::wavej3frame, frame]; bsolFailedWaveFunction[]]],
      True, Message[BaxterSolutionObj::psiJ, J]; $Failed]];

(* ---- the J = 1 spectral condition ----------------------------------------
   B = 1 with B the graph-building eigenvalue.  At M = 0 (s = 1/4) the chain
   rule gives the Gamma ratio of the graph-building eigenvalue, verified
   against direct 2d integration; at M = 1 (s = 1/2) the
   hypergeometric form of eq. (JM1eigenvalue) is used.  Explicit in the
   direction h -> xi^2; the reverse needs a root find.                       *)
BaxterSolutionObj::spinchain1 =
  "The J = 1 spectral condition is implemented for J = 1 only; this chain has J = `1`.";

bsolCouplingSq[id_] :=
  Module[{s = $bsolStore[id]["chain"]["spins"][[1]], h = $bsolStore[id]["h"],
          hb, ph = $bsolStore[id]["phi"], S, f1, f2, brack},
    S = Lookup[$bsolStore[id], "spin", 0];
    hb = h + S;
    Which[
      s === 1/4,
        2 Sin[ph] Gamma[3/4 + h] Gamma[3/4 - h] /
          ((-1)^S Gamma[1/4 + hb] Gamma[1/4 - hb]),
      s === 1/2,
        f1[hv_, phv_] := Hypergeometric2F1[1/2 + hv, 1/2, 1 + hv, Exp[-2 I phv]];
        f2[hv_, phv_] := Exp[2 I hv phv] Hypergeometric2F1[1/2, 1/2 - hv, 1 - hv, Exp[-2 I phv]];
        brack = Gamma[1/2 + hb] Gamma[-hb]/(Gamma[1 + h] Gamma[1/2 - h]) f1[h, ph] f1[hb, -ph] +
                Gamma[1/2 - hb] Gamma[hb]/(Gamma[1 - h] Gamma[1/2 + h]) f2[h, ph] f2[hb, -ph];
        1/((-1)^S brack),
      True, $Failed]];

BaxterSolutionObj[id_]["CouplingSquared"] :=
  If[$bsolStore[id]["chain"]["J"] =!= 1,
    Message[BaxterSolutionObj::spinchain1, $bsolStore[id]["chain"]["J"]]; $Failed,
    bsolCouplingSq[id]];

(* solve B = 1 for h at fixed xi^2, returning a NEW weight (the object is not
   mutated: the caller decides whether to SetParam it) *)
BaxterSolutionObj[id_]["WeightFromCoupling"][xiSq_, hSeed_, opts___Rule] :=
  Module[{s = $bsolStore[id]["chain"]["spins"][[1]], ph = $bsolStore[id]["phi"],
          S = Lookup[$bsolStore[id], "spin", 0], wp, hv},
    If[$bsolStore[id]["chain"]["J"] =!= 1,
      Message[BaxterSolutionObj::spinchain1, $bsolStore[id]["chain"]["J"]]; Return[$Failed]];
    wp = OptionValue[{opts}, {"WorkingPrecision" -> $bsolStore[id]["Ndig"]}, "WorkingPrecision"];
    hv /. FindRoot[
      (2 Sin[ph] Gamma[3/4 + hv] Gamma[3/4 - hv] /
        ((-1)^S Gamma[1/4 + hv + S] Gamma[1/4 - hv - S])) == xiSq,
      {hv, hSeed}, WorkingPrecision -> wp]];

BaxterSolutionObj[id_]["QuantizeWave"][seed_, opts___Rule] :=
  Module[{s = $bsolStore[id], res, kind, newAFree},
    kind = bsolCoordinateWaveKind[id];
    If[kind === $Failed, Return[$Failed]];
    If[kind === 4,
      Module[{sd = seed},
        sd = Which[
          MatchQ[sd, {_?NumericQ, _?NumericQ, _?NumericQ, _?NumericQ}], sd,
          MatchQ[sd, {{_?NumericQ, _?NumericQ}, {_?NumericQ, _?NumericQ}}], Flatten[sd],
          MatchQ[sd, {_?NumericQ, _?NumericQ}], Join[sd, {-sd[[1]], sd[[2]]}],
          True, Message[J3TwistWaveFunctionData::charges, sd]; $Failed];
        If[sd === $Failed, Return[$Failed]];
        res = J3TwistWaveFunctionQuantize[sd, s["phi"], s["h"],
          Sequence @@ FilterRules[{opts}, Except[{"Spin", "Thetas", "Spins", "Line"}]],
          Sequence @@ bsolJ3TwistOpts[id]];
        If[res === $Failed, Return[$Failed]];
        newAFree = s["aFree"];
        newAFree[[1]] = res["a"][[1]]; newAFree[[2]] = res["a"][[2]];
        BaxterSolutionObj[id]["SetParam"]["aFree" -> newAFree];
        $bsolStore[id] = Association[$bsolStore[id], "aFreeDotWave" -> res["aDot"]];
        Return[res]]];
    res = If[kind === 2,
      J2WaveFunctionQuantize[seed, s["phi"], s["h"],
        Sequence @@ FilterRules[{opts}, Except[{"Spin", "Thetas", "Spins"}]],
        Sequence @@ bsolWaveOpts[id]],
      bsolJ3WaveQuantize[id, seed, opts]];
    If[res === $Failed, Return[$Failed]];
    newAFree = ReplacePart[s["aFree"], 1 -> res["a"]];
    BaxterSolutionObj[id]["SetParam"]["aFree" -> newAFree];
    $bsolStore[id] = Association[$bsolStore[id], "cbar" -> res["aDot"]];
    res];

(* ------ Cache and parameter management ------ *)

BaxterSolutionObj[id_]["ClearCache"] :=
  (bsolClearCache[id]; "Cache cleared.")

(* hDot is primary. The old spin setter remains as a warning compatibility shim. *)
BaxterSolutionObj[id_]["SetParam"]["aDot" -> val_] :=
  BaxterSolutionObj[id]["SetParam"]["cbar" -> val]
BaxterSolutionObj[id_]["SetParam"]["hDot" -> val_] :=
  Module[{spinS = Simplify[val - $bsolStore[id]["h"]], canon},
    canon = bsolCanonicalSpin[spinS];
    If[canon === $Failed, Message[BaxterSolution::hbarint, spinS]; Return[$Failed]];
    spinS = canon;
    $bsolStore[id] = Association[$bsolStore[id], "spin" -> spinS];
    BaxterSolutionObj[id]]
BaxterSolutionObj[id_]["SetParam"]["hbar" -> val_] :=
  BaxterSolutionObj[id]["SetParam"]["hDot" -> val]

BaxterSolutionObj[id_]["SetParam"]["waveNormalization" -> val_] :=
  If[$bsolStore[id]["chain"]["J"] =!= 3,
    Message[BaxterSolutionObj::wavenormj, $bsolStore[id]["chain"]["J"]]; $Failed,
   If[!NumericQ[val] || TrueQ[PossibleZeroQ[val]],
    Message[BaxterSolutionObj::wavenorm, val]; $Failed,
    $bsolStore[id] = Association[$bsolStore[id], "waveNormalization" -> val];
    BaxterSolutionObj[id]]]

BaxterSolutionObj[id_]["SetParam"]["spin" -> val_] :=
  (Message[BaxterSolutionObj::deprspin, "sol[\"SetParam\"][\"spin\"->S]"];
   If[!IntegerQ[val],
     Message[BaxterSolution::hbarint, val]; $Failed,
     ($bsolStore[id] = Association[$bsolStore[id], "spin" -> val];
      BaxterSolutionObj[id])])

BaxterSolutionObj[id_]["SetParam"][key_String -> val_] :=
  Module[{old = $bsolStore[id], aCanon, newHash},
    $bsolStore[id] = Association[$bsolStore[id], key -> val];
    aCanon = baxterCanonicalAFree[$bsolStore[id]["phi"], $bsolStore[id]["h"],
      $bsolStore[id]["aFree"], $bsolStore[id]["chain"]["J"],
      $bsolStore[id]["chain"]["thetas"], $bsolStore[id]["chain"]["spins"]];
    If[aCanon === $Failed, $bsolStore[id] = old; Return[$Failed]];
    $bsolStore[id] = Association[$bsolStore[id], "aFree" -> aCanon];
    (* Keep exactly the constructor's hash convention.  Coordinate-only
       settings such as waveTerms and waveDigits then leave attached Baxter
       gluing data valid, whereas changing a genuine Baxter parameter still
       changes the inner hash and invalidates them. *)
    newHash = Hash[{bsolComputeHash[
      $bsolStore[id]["chain"], $bsolStore[id]["phi"], $bsolStore[id]["h"],
      $bsolStore[id]["aFree"],  $bsolStore[id]["maxN"],
      $bsolStore[id]["nshift"], $bsolStore[id]["Ndig"]],
      TrueQ[Lookup[$bsolStore[id], "complexTwist", False]]}];
    $bsolStore[id] = Association[$bsolStore[id], "paramHash" -> newHash];
    bsolClearCache[id];
    BaxterSolutionObj[id]
  ]

(* ------ Optimize: auto-tune maxN/nshift, update hash, clear caches ------ *)

BaxterSolutionObj[id_]["Optimize"][precGoal_Integer, u_] :=
  Module[{s = $bsolStore[id], result, newHash},
    bsolSetChain[id];
    result = BaxterAutoTune[s["Ndig"], s["phi"], s["h"], s["aFree"], u, precGoal];
    If[result === $Failed, Return[$Failed]];
    newHash = Hash[{bsolComputeHash[
      s["chain"], s["phi"], s["h"], s["aFree"],
      result["maxN"], result["nshift"], s["Ndig"]],
      TrueQ[Lookup[s, "complexTwist", False]]}];
    $bsolStore[id] = Association[$bsolStore[id],
      "maxN"      -> result["maxN"],
      "nshift"    -> result["nshift"],
      "paramHash" -> newHash];
    bsolClearCache[id];
    result
  ]

(* ------ SolveOnshell: LM solver for gluing condition ------ *)
(* OO wrapper: cIni is not needed for LM (c is eliminated analytically);
   Newton is still accessible via Method->"Newton" with cIni->1 or any value *)

BaxterSolutionObj[id_]["SolveOnshell"][aFreeDotIni_List, opts___Rule] :=
  Module[{s = $bsolStore[id], rules = {opts}, explicitSpin},
    bsolSetChain[id];
    (* The {h,hDot} constructor is the primary API.  Use its stored spin as
       the solver default, while retaining an explicit "Spin" option for
       backward compatibility with older notebooks. *)
    explicitSpin = !FreeQ[rules, HoldPattern["Spin" -> _]];
    If[explicitSpin,
      Message[BaxterSolutionObj::deprspin, "the explicit \"Spin\" SolveOnshell option"],
      rules = Prepend[rules, "Spin" -> Lookup[s, "spin", 0]]];
    If[FreeQ[rules, HoldPattern["ComplexTwist" -> _]],
      rules = Prepend[rules, "ComplexTwist" -> BaxterSolutionObj[id]["ComplexTwist"]]];
    BaxterSolveOnshell[s["maxN"], s["nshift"], s["Ndig"],
                       s["phi"], s["h"], s["aFree"],
                       aFreeDotIni, 1, Sequence @@ rules]
  ]

(* Backward-compatible overload: accept cIni as positional arg (e.g. old Newton calls) *)
BaxterSolutionObj[id_]["SolveOnshell"][aFreeDotIni_List, cIni_?NumericQ, opts___Rule] :=
  Module[{s = $bsolStore[id], rules = {opts}, explicitSpin},
    bsolSetChain[id];
    explicitSpin = !FreeQ[rules, HoldPattern["Spin" -> _]];
    If[explicitSpin,
      Message[BaxterSolutionObj::deprspin, "the explicit \"Spin\" SolveOnshell option"],
      rules = Prepend[rules, "Spin" -> Lookup[s, "spin", 0]]];
    If[FreeQ[rules, HoldPattern["ComplexTwist" -> _]],
      rules = Prepend[rules, "ComplexTwist" -> BaxterSolutionObj[id]["ComplexTwist"]]];
    BaxterSolveOnshell[s["maxN"], s["nshift"], s["Ndig"],
                       s["phi"], s["h"], s["aFree"],
                       aFreeDotIni, cIni, Sequence @@ rules]
  ]

(* ======================================================================
   Q_+, the coupling xi, and the shift operator U
   (arXiv:2512.22996, eqs. 29-32 and section "Twisting")

   Q_+ is the eigenvalue of the Q-operator, built as the Gamma-bilinear of
   the undotted and dotted Baxter solutions,

     Q_+(u, udot) = Gamma^{ij} q_i^down(u) qdot_j^up(udot),
     Gamma = diag(1, c),

   with c the gluing constant of the quantisation conditions (eq. 28).

   HALF-PLANE CONVENTION.  This is the one place where it is easy to go
   wrong, so to be explicit:

     sol["QDown"]  =  q^down  =  the paper's q^\downarrow  =  UHP-ANALYTIC
                      (seeded at u + i*nshift, recursed down; its poles sit
                       at theta_a + I s_a - I m, m >= 1, i.e. BELOW)
     sol["QUp"]    =  q^up    =  the paper's q^\uparrow    =  LHP-ANALYTIC
                      (seeded at u - i*nshift, recursed up; its poles sit
                       at theta_a + I(1-s_a) + I m, m >= 0, i.e. ABOVE)

   The arrow points the way the solution is continued, not the half-plane it
   is analytic in.  Q_+ therefore pairs the UHP-analytic undotted solution
   with the LHP-analytic dotted one, which is what makes it free of poles in
   a strip (paper, below eq. 27).

   The dotted solution is the SAME chain with twist -phi, weight hDot = h+S
   and its own transfer-matrix coefficients aFreeDot; it is built and cached
   automatically from the attached on-shell data, see sol["SetOnshell"].
   ====================================================================== *)

BaxterSolution::noonshell =
  "No on-shell data attached to this solution.  sol[\"QPlus\"], sol[\"Xi\"] and \
sol[\"U\"] need the dotted transfer-matrix coefficients aFreeDot and the gluing \
constant c.  Attach them with  sol[\"SetOnshell\"][res], where res is the \
association returned by sol[\"SolveOnshell\"][...], or with \
sol[\"SetOnshell\"][aFreeDot], which reads c off from Omega and OmegaDot \
(the right call when there is nothing to solve, e.g. J = 1).";

BaxterSolution::magnonchain =
  "The xi and U formulas (eqs. 30-32 of arXiv:2512.22996) hold only for a magnon \
spin chain: every site must have theta_a - I*s_a == -I/4, and theta_a + I*s_a \
must be either I/4 (vacuum site, (s_a,theta_a) = (1/4, 0)) or 3I/4 (magnon site, \
(s_a,theta_a) = (1/2, I/4)) -- these are the Table-1 assignments, and M is the \
number of magnon sites.  Site(s) `1` violate this, with (s_a, theta_a) = `2`.  \
For other inhomogeneities the points +-3i/4 and +-i/4 are not the poles of Q_+ \
and the formulas are meaningless.";

BaxterSolution::badonshell =
  "sol[\"SetOnshell\"] expects an association with an \"aFreeDot\" key (such as \
the output of sol[\"SolveOnshell\"]) or a bare list of dotted coefficients; \
received `1`.";

(* on-shell data is invalidated by anything the Baxter side depends on, plus
   the internally stored difference hDot-h *)
bsolOnshellKey[id_] :=
  Hash[{$bsolStore[id]["paramHash"], Lookup[$bsolStore[id], "spin", 0]}];

bsolOnshell[id_] :=
  Module[{d = Lookup[$bsolStore[id], "onshell", None]},
    If[d === None || d[[1]] =!= bsolOnshellKey[id],
      Message[BaxterSolution::noonshell]; $Failed,
      d[[2]]]];

BaxterSolutionObj[id_]["Onshell"] := bsolOnshell[id];

(* ---- the dotted solution: same chain, twist -phi, weight hDot ---- *)
bsolDottedFrom[id_, aFreeDot_List] :=
  Module[{s = $bsolStore[id]},
    BaxterSolution[s["chain"], -s["phi"], s["h"] + Lookup[s, "spin", 0],
                   aFreeDot, s["maxN"], s["nshift"], s["Ndig"]]];

bsolDotted[id_] :=
  Module[{key = bsolOnshellKey[id], cached, os, obj},
    cached = Lookup[$bsolStore[id], "dottedCache", None];
    If[cached =!= None && cached[[1]] === key, Return[cached[[2]]]];
    os = bsolOnshell[id];
    If[os === $Failed, Return[$Failed]];
    obj = bsolDottedFrom[id, os["aFreeDot"]];
    $bsolStore[id] = Association[$bsolStore[id], "dottedCache" -> {key, obj}];
    obj];

BaxterSolutionObj[id_]["Dotted"] := bsolDotted[id];

(* ---- attaching on-shell data ---- *)

(* c and the gluing residuals read off from Omega, OmegaDot at one probe point.
   Omega is i-periodic, so a single point carries all the information; we use
   the standard probe point, maximally far from the poles. *)
bsolGluingAt[id_, aFreeDot_List] :=
  Module[{s = $bsolStore[id], dot, u, om, omd},
    bsolSetChain[id];
    u = First[bsolOmegaProbePoints[1, $bThetas, $bSpins]];
    om  = BaxterSolutionObj[id]["Omega"][u];
    dot = bsolDottedFrom[id, aFreeDot];
    omd = dot["Omega"][u];
    <|"c" -> omd[[1, 2]]/om[[2, 1]],
      "GluingResiduals" -> {om[[1, 1]] - omd[[1, 1]],
                            om[[2, 2]] - omd[[2, 2]],
                            omd[[1, 2]]/om[[2, 1]] - om[[1, 2]]/omd[[2, 1]]},
      "ProbePoint" -> u|>];

BaxterSolutionObj[id_]["SetOnshell"][data_Association] :=
  Module[{d = data, glue, out},
    If[!KeyExistsQ[d, "aFreeDot"],
      Message[BaxterSolution::badonshell, Short[data]]; Return[$Failed]];
    (* a SolveOnshell result also carries the converged aFree: adopt it, so
       that the undotted q's really are the on-shell ones *)
    If[KeyExistsQ[d, "aFree"] && d["aFree"] =!= $bsolStore[id]["aFree"],
      BaxterSolutionObj[id]["SetParam"]["aFree" -> d["aFree"]]];
    glue = bsolGluingAt[id, d["aFreeDot"]];
    out  = <|"aFreeDot" -> d["aFreeDot"],
             "c" -> Lookup[d, "c", glue["c"]],
             "cFromOmega" -> glue["c"],
             "GluingResiduals" -> glue["GluingResiduals"]|>;
    $bsolStore[id] = Association[$bsolStore[id], "onshell" -> {bsolOnshellKey[id], out}];
    out];

BaxterSolutionObj[id_]["SetOnshell"][aFreeDot_List] :=
  BaxterSolutionObj[id]["SetOnshell"][<|"aFreeDot" -> aFreeDot|>];

(* ---- Q_+ itself ---- *)
bsolQPlus[id_, u_, udot_] :=
  Module[{os = bsolOnshell[id], dot, a, b},
    If[os === $Failed, Return[$Failed]];
    dot = bsolDotted[id];
    If[dot === $Failed, Return[$Failed]];
    a = BaxterSolutionObj[id]["QDown"][u][[All, 1]];   (* q^down_i(u),   UHPA *)
    b = dot["QUp"][udot][[All, 1]];                    (* qdot^up_j(ud), LHPA *)
    a[[1]] b[[1]] + os["c"] a[[2]] b[[2]]];

BaxterSolutionObj[id_]["QPlus"][u_]         := bsolQPlus[id, u, u];
BaxterSolutionObj[id_]["QPlus"][u_, udot_]  := bsolQPlus[id, u, udot];

(* ---- Neville extrapolation of f(eps) to eps = 0 ----------------------
   The three quantities we need are all finite limits of eps^k Q_+(. - i eps),
   analytic in eps at 0, so a polynomial extrapolation off the geometric grid
   eps0/2^k converges fast.  Defaults are tunable per solution object with
   sol["SetParam"]["limitStart" -> ..] and ["limitTerms" -> ..].            *)
bsolNevilleAtZero[xs_List, ys_List] :=
  Module[{T = ys, n = Length[ys]},
    Do[T = Table[(xs[[i]] T[[i + 1]] - xs[[i + j]] T[[i]])/(xs[[i]] - xs[[i + j]]),
                 {i, 1, Length[T] - 1}], {j, 1, n - 1}];
    First[T]];

bsolEpsLimit[id_, f_] :=
  Module[{e0 = Lookup[$bsolStore[id], "limitStart", 1/4],
          n  = Lookup[$bsolStore[id], "limitTerms", 12], xs, ys, full, short},
    xs = Table[e0/2^k, {k, 0, n - 1}];
    ys = f /@ xs;
    If[MemberQ[ys, $Failed], Return[$Failed]];
    full  = bsolNevilleAtZero[xs, ys];
    short = bsolNevilleAtZero[Most[xs], Most[ys]];
    {full, Abs[full - short]}];

(* ---- chain validation: xi and U need a magnon chain ----
   bsolMagnonM[id] warns and returns $Failed off the magnon locus;
   bsolMagnonM[id, False] is the silent test used by callers that have a
   meaningful fallback (calN2 keeps Dxi symbolic there).                     *)
bsolMagnonM[id_] := bsolMagnonM[id, True];
bsolMagnonM[id_, warn : (True | False)] :=
  Module[{ch = $bsolStore[id]["chain"], J, th, sp, tol, isVac, isMag, bad, M},
    J = ch["J"]; th = ch["thetas"]; sp = ch["spins"];
    tol = 10^(-Max[6, Floor[$bsolStore[id]["Ndig"]/2]]);
    isVac[a_] := Abs[N[th[[a]] - I sp[[a]] + I/4]] <= tol &&
                 Abs[N[th[[a]] + I sp[[a]] - I/4]] <= tol;
    isMag[a_] := Abs[N[th[[a]] - I sp[[a]] + I/4]] <= tol &&
                 Abs[N[th[[a]] + I sp[[a]] - 3 I/4]] <= tol;
    bad = Select[Range[J], ! (isVac[#] || isMag[#]) &];
    If[bad =!= {},
      If[warn,
        Message[BaxterSolution::magnonchain, bad,
                ToString[Table[{sp[[a]], th[[a]]}, {a, bad}], InputForm]]];
      Return[$Failed]];
    M = Count[Range[J], a_ /; isMag[a]];
    M];

bsolMagnonChainQ[id_] := bsolMagnonM[id, False] =!= $Failed;
BaxterSolutionObj[id_]["MagnonChainQ"] := bsolMagnonChainQ[id];

(* ---- the two regularised values of Q_+ that xi and U are built from ---- *)
bsolXiData[id_] :=
  Module[{key = bsolOnshellKey[id], cached, J, M, den, q0, xi2J, res},
    cached = Lookup[$bsolStore[id], "xiCache", None];
    If[cached =!= None && cached[[1]] === key, Return[cached[[2]]]];
    If[bsolOnshell[id] === $Failed, Return[$Failed]];
    M = bsolMagnonM[id];
    If[M === $Failed, Return[$Failed]];
    J = $bsolStore[id]["chain"]["J"];
    (* Q_+ has a pole of order J at u = 3i/4 (every site contributes, since
       theta_a + I(1-s_a) = 3i/4 whenever theta_a - I s_a = -i/4) *)
    den = bsolEpsLimit[id, Function[e, e^J bsolQPlus[id, 3 I/4 - I e, 3 I/4 - I e]]];
    q0  = bsolQPlus[id, I/4, I/4];
    If[den === $Failed || q0 === $Failed, Return[$Failed]];
    xi2J = den[[1]]/q0;
    (* xi^{2J} is what the limit gives and is unambiguous; xi^2 is one of its J
       roots, so for J > 1 record all the branches next to the principal one *)
    res = <|"J" -> J, "M" -> M, "xi2J" -> xi2J, "xi2" -> xi2J^(1/J),
            "xi2Branches" -> Table[xi2J^(1/J) Exp[2 Pi I k/J], {k, 0, J - 1}],
            "QPlusDen" -> den[[1]], "QPlusDenError" -> den[[2]],
            "QPlusAtQuarter" -> q0|>;
    $bsolStore[id] = Association[$bsolStore[id], "xiCache" -> {key, res}];
    res];

BaxterSolutionObj[id_]["XiData"] := bsolXiData[id];

BaxterSolutionObj[id_]["Xi"] :=
  Module[{d = bsolXiData[id]}, If[d === $Failed, $Failed, d["xi2"]]];

BaxterSolutionObj[id_]["Xi2J"] :=
  Module[{d = bsolXiData[id]}, If[d === $Failed, $Failed, d["xi2J"]]];

(* ---- the shift operator ------------------------------------------------
   M < J   (eq. 31):  U = (-1)^J/(4 xi^2)^M  lim  eps^-M Q_+(-3i/4-i eps)
                                                     / Q_+(+3i/4-i eps)
   M = J   (eq. 32):  U = (-1)^J             lim  Q_+(-i/4-i eps)
                                                     / Q_+(+3i/4-i eps)
   Both are evaluated as a ratio of two separately regularised limits: the
   denominator carries a pole of order J at +3i/4, the numerator one of order
   J-M at -3i/4 (M < J) or of order J at -i/4 (M = J).
   Cyclicity of the single-trace operator requires U = 1 untwisted, and
   U = Exp[-2 I phi S/J] with the twist (paper, section "Twisting").        *)
BaxterSolutionObj[id_]["U"] :=
  Module[{d = bsolXiData[id], J, M, num},
    If[d === $Failed, Return[$Failed]];
    J = d["J"]; M = d["M"];
    If[M < J,
      num = bsolEpsLimit[id,
        Function[e, e^(J - M) bsolQPlus[id, -3 I/4 - I e, -3 I/4 - I e]]];
      If[num === $Failed, Return[$Failed]];
      (-1)^J/(4 d["xi2"])^M * num[[1]]/d["QPlusDen"],
      num = bsolEpsLimit[id,
        Function[e, e^J bsolQPlus[id, -I/4 - I e, -I/4 - I e]]];
      If[num === $Failed, Return[$Failed]];
      (-1)^J num[[1]]/d["QPlusDen"]]];

BaxterSolutionObj[id_]["UExpected"] :=
  Exp[-2 I $bsolStore[id]["phi"] Lookup[$bsolStore[id], "spin", 0] /
      $bsolStore[id]["chain"]["J"]];

(* ======================================================================
   bilinearResidues — residue lists for the bilinear pairing
   ====================================================================== *)

(* Constant which makes the n=0 residue of the selected measure product at
   the site-k measure pole equal to one.  The pole is theta_k-I s_k for
   mu^down and theta_k+I s_k for mu^up. *)
bsolPaulMeasureNormalization[chain_Association, k_Integer,
                             measure_String, measureSites_List,
                             wp_Integer] :=
  Module[{thetas, spins, thk, sk, u0, rK, other},
    thetas = chain["thetas"]; spins = chain["spins"];
    thk = thetas[[k]]; sk = spins[[k]];
    If[measure === "down",
      u0 = thk - I sk;
      rK = 1/(I Gamma[1 - 2 sk] (-1));
      other = Times @@ Table[
        If[j === k || !MemberQ[measureSites, j], 1,
          Gamma[-I (u0 - thetas[[j]]) + spins[[j]]]/
          Gamma[-I (u0 - thetas[[j]]) + 1 - spins[[j]]]],
        {j, 1, chain["J"]}],
      u0 = thk + I sk;
      rK = -1/(I Gamma[1 - 2 sk] (-1));
      other = Times @@ Table[
        If[j === k || !MemberQ[measureSites, j], 1,
          Gamma[I (u0 - thetas[[j]]) + spins[[j]]]/
          Gamma[I (u0 - thetas[[j]]) + 1 - spins[[j]]]],
        {j, 1, chain["J"]}]
    ];
    N[1/(rK other), wp]
  ];

(* Internal helper: residue of the k-th mu-factor at u = theta_k - I s_k - I n.
   mu_k(u) = Gamma[-I(u-theta_k)+s_k] / Gamma[-I(u-theta_k)+(1-s_k)]
   Pole series at u = theta_k - I s_k - I n  (n = 0,1,2,...)
   Residue = 1 / (I * Gamma(-2 s_k - n + 1) * Gamma(n+1) * (-1)^(n+1))  *)

bilinearResidues[solA_BaxterSolutionObj, solB_BaxterSolutionObj, k_Integer,
                  insertion_Integer:0, measureAt_:Automatic,
                  paulNormalization_:False, shifts_:{0, 0}] :=
  Module[{
    chainA, chainB, J, thetas, spins, thk, sk,
    nshiftA, nshiftB, nNeg, nPos,
    gridAup, omInvAk, gridAdownNeg,
    gridBup, gridAdownPos, resUpB, tailsUpB,
    measureSites, normFactor, rMuK, muOther, muFull,
    residuesNeg, residuesPos, kA, kB, nPosCoord},

    (* ── Validate: same chain ──────────────────────────────────────────── *)
    chainA = solA["chain"];  chainB = solB["chain"];
    If[chainA =!= chainB,
      Message[bilinearResidues::chains]; Return[$Failed]];

    J      = chainA["J"];
    thetas = chainA["thetas"];
    spins  = chainA["spins"];
    measureSites = If[measureAt === Automatic, Range[J], measureAt];
    normFactor = If[TrueQ[paulNormalization],
      bsolPaulMeasureNormalization[chainA, k, "down", measureSites,
        Min[solA["Ndig"], solB["Ndig"]]], 1];
    {kA, kB} = shifts;

    If[k < 1 || k > J,
      Message[bilinearResidues::badsite, k, J]; Return[$Failed]];

    thk = thetas[[k]];
    sk  = spins[[k]];

    nshiftA = solA["nshift"];
    nshiftB = solB["nshift"];
    nNeg    = Min[nshiftA, nshiftB] + 1;  (* n = 0, 1, ..., nNeg-1 *)
    nPos    = Min[nshiftA, nshiftB];      (* n = 1, 2, ..., nPos   *)

    (* ── Residue of the k-th mu factor at u = thk - I sk - I n ───────── *)
    (* 1 / (I Gamma(-2 sk - n + 1) Gamma(n+1) (-1)^(n+1)) *)
    rMuK[n_] := If[MemberQ[measureSites, k],
      1 / (I Gamma[-2 sk - n + 1] Gamma[n + 1] (-1)^(n + 1)), 0];

    (* ── Product of mu_j for j != k, evaluated at u = thk - I sk - I n ─ *)
    (* Regular at these points (poles are at theta_j - I s_j - I m, shifted) *)
    muOther[n_] :=
      Times @@ Table[
        If[j === k || !MemberQ[measureSites, j], 1,
          Gamma[-I (thk - I sk - I n - thetas[[j]]) + spins[[j]]] /
          Gamma[-I (thk - I sk - I n - thetas[[j]]) + (1 - spins[[j]])]],
        {j, 1, J}];

    (* ── Full mu, evaluated at u = thk - I sk + I n (regular there) ──── *)
    muFull[n_] :=
      Times @@ Table[
        If[MemberQ[measureSites, j],
          Gamma[-I (thk - I sk + I n - thetas[[j]]) + spins[[j]]] /
          Gamma[-I (thk - I sk + I n - thetas[[j]]) + (1 - spins[[j]])], 1],
        {j, 1, J}];

    (* ── Negative/zero-n residues ──────────────────────────────────────── *)
    (* QUp[u][[qi, m]] = q^up_qi(u - I(m-1))
       => QUp[thk - I sk][[All, n+1]] = q^up(thk - I sk - I n)  for n = 0,1,...
       Omega^{-1} is i-periodic: OmegaInv[thk - I sk - I n] = OmegaInv[thk - I sk] *)
    gridAup      = solA["QUp"][thk - I sk + I kA]; (* shifted qA argument *)
    omInvAk      = solA["OmegaInv"][thk - I sk];  (* 2x2, one call covers all n *)
    gridAdownNeg = omInvAk . gridAup;              (* 2 x (nshiftA+1);
                                                      col n+1 = q^A_down(thk-isk-In) *)
    gridBup      = solB["QUp"][thk - I sk + I kB]; (* shifted qB argument *)

    residuesNeg = Table[
      If[kB > 0 && n < kB,
        ConstantArray[0, {2, 2}],
        normFactor * (thk - I sk - I n)^insertion * rMuK[n] * muOther[n] *
          Outer[Times, gridAdownNeg[[All, n + 1]], gridBup[[All, n + 1]]]],
      {n, 0, nNeg - 1}];

    (* ── Positive-n residues ────────────────────────────────────────────── *)
    (* QDown[u][[qi, m]] = q^down_qi(u + I(m-1))
       => QDown[thk - I sk + I][[All, n]] = q^A_down(thk - I sk + I n)
       resUpB[[k, n, qi]] = Res_{u = thk + I(1-sk) + I(n-1)} q^B_up
                          = Res_{u = thk - I sk + I n}        q^B_up  ✓  *)
    gridAdownPos      = solA["QDown"][thk - I sk + I + I kA];
    {resUpB, tailsUpB} = solB["ResiduesUp"];            (* lazily cached *)

    nPosCoord = Min[nshiftA, nshiftB - kB];
    residuesPos = Table[
      If[n + kB < 1,
        ConstantArray[0, {2, 2}],
        normFactor * (thk - I sk + I n)^insertion * muFull[n] *
          Outer[Times,
            gridAdownPos[[All, n]],
            resUpB[[k, n + kB, All]]]],
      {n, 1, Max[nPosCoord, 0]}];

    {residuesNeg, residuesPos}
  ]

(* ======================================================================
   bilinearResiduesAsymptotic  —  large-n tail functions of bilinearResidues
   ====================================================================== *)

(* Returns {tailNeg, tailPos}: two Functions of n giving the 2x2 residue
   matrix for n > Min[nshiftA,nshiftB].  Each entry is a sum of terms of
   the form  Exp[alpha*n] * n^beta * (c0 + c1/n + c2/n^2 + ...),
   constructed by applying Series[..., {n, Infinity, nTerms}] to the
   analytic expression of the residue.                                  *)

bilinearResiduesAsymptotic[solA_BaxterSolutionObj, solB_BaxterSolutionObj,
                            k_Integer, insertion_Integer:0,
                            measureAt_:Automatic,
                            paulNormalization_:False, shifts_:{0, 0}] :=
  Module[{
    chainA, chainB, J, thetas, spins, thk, sk,
    nVar, nTerms,
    qLA1, qLA2, qLB1, qLB2, omInvAk,
    measureSites, normFactor, rMuKasym, rMuKPrefactor, muOther, muOtherPrefactors, muFull,
    uNeg, uPos,
    qAupVec, qAdownVec, qBupVec,
    qAdownPosVec, tailBvec,
    residuesUpB, tailsUpB,
    resNegExpr, resPosExpr,
    tailNegFunc, tailPosFunc,
    serN, kA, kB},

    (* ── Validate same chain ─────────────────────────────────────────── *)
    chainA = solA["chain"];  chainB = solB["chain"];
    If[chainA =!= chainB,
      Message[bilinearResidues::chains]; Return[$Failed]];

    J      = chainA["J"];
    thetas = chainA["thetas"];
    spins  = chainA["spins"];
    measureSites = If[measureAt === Automatic, Range[J], measureAt];
    normFactor = If[TrueQ[paulNormalization],
      bsolPaulMeasureNormalization[chainA, k, "down", measureSites,
        Min[solA["Ndig"], solB["Ndig"]]], 1];
    {kA, kB} = shifts;

    If[k < 1 || k > J,
      Message[bilinearResidues::badsite, k, J]; Return[$Failed]];

    thk = thetas[[k]];
    sk  = spins[[k]];

    (* Number of 1/n terms in the asymptotic series: use the shorter maxN. *)
    nTerms = Min[solA["maxN"], solB["maxN"]];

    (* QLarge (pure Functions of u) = asymptotic basis, valid for both
       q^up (going downward) and q^down (going upward).                  *)
    {qLA1, qLA2} = solA["QLarge"];
    {qLB1, qLB2} = solB["QLarge"];

    (* Omega^{-1} at the site-k pole is a constant 2x2 matrix
       (i-periodicity: OmegaInv[thk-isk-In] = OmegaInv[thk-isk] for integer n). *)
    omInvAk = solA["OmegaInv"][thk - I sk];

    {residuesUpB, tailsUpB} = solB["ResiduesUp"];

    (* ── Exact residue of mu_k via reflection formula (clean Series):
       rMuK(n) = (I sin(2 pi s_k)/pi) * Gamma(2 s_k + n)/Gamma(n+1)
       matches the original 1/(I Gamma(-2sk-n+1) Gamma(n+1) (-1)^(n+1))
       for integer n.                                                    *)
    (* Convert the n-independent reflection factors once.  Doing
       TrigToExp inside serN (or inside muOther) repeatedly is markedly
       slower and expands the Q-part unnecessarily. *)
    rMuKPrefactor = If[MemberQ[measureSites, k],
      N[TrigToExp[I Sin[2 Pi sk]/Pi],
        Min[solA["Ndig"], solB["Ndig"]]], 0];
    rMuKasym[nn_] := rMuKPrefactor Gamma[2 sk + nn]/Gamma[nn + 1];

    muOtherPrefactors = Table[
      If[j === k || !MemberQ[measureSites, j], 1,
        With[{aa = -I (thk - thetas[[j]]) + spins[[j]] - sk,
              bb = -I (thk - thetas[[j]]) + 1 - spins[[j]] - sk},
          N[TrigToExp[Sin[Pi bb]/Sin[Pi aa]],
            Min[solA["Ndig"], solB["Ndig"]]]]],
      {j, 1, J}];

    muOther[nn_] :=
      Times @@ Table[
        If[j === k || !MemberQ[measureSites, j], 1,
          With[{aa = -I (thk - thetas[[j]]) + spins[[j]] - sk,
                bb = -I (thk - thetas[[j]]) + 1 - spins[[j]] - sk},
            muOtherPrefactors[[j]] *
              Gamma[nn + 1 - bb]/Gamma[nn + 1 - aa]]],
        {j, 1, J}];

    muFull[nn_] :=
      Times @@ Table[
        If[MemberQ[measureSites, j],
          Gamma[-I (thk - I sk + I nn - thetas[[j]]) + spins[[j]]] /
          Gamma[-I (thk - I sk + I nn - thetas[[j]]) + (1 - spins[[j]])], 1],
        {j, 1, J}];

    (* Helper: entry-wise Series of a 2x2 matrix in nVar at Infinity.
       PowerExpand splits (I*nVar)^delta -> I^delta * nVar^delta so that
       the caller never needs PowerExpand to match Exp[...]*nVar^b patterns. *)
    serN[expr_] := Map[
      PowerExpand[Normal[Series[PowerExpand[#], {nVar, Infinity, nTerms}]]] &,
      expr, {2}];

    (* ── Negative branch: u = thk - I sk - I nVar, nVar -> +Infinity ── *)
    uNeg = thk - I sk - I nVar;
    qAupVec   = {qLA1[uNeg + I kA], qLA2[uNeg + I kA]};
    qAdownVec = omInvAk . qAupVec;           (* 2-vector in nVar *)
    qBupVec   = {qLB1[uNeg + I kB], qLB2[uNeg + I kB]};
    resNegExpr = If[MemberQ[measureSites, k],
      normFactor * uNeg^insertion * rMuKasym[nVar] * muOther[nVar] *
        Outer[Times, qAdownVec, qBupVec],
      ConstantArray[0, {2, 2}]];
    tailNegFunc = Function @@ {nVar, serN[resNegExpr]};

    (* ── Positive branch: u = thk - I sk + I nVar, nVar -> +Infinity ──
       Matsubara index for solB["ResiduesUp"] is m = nVar - 1.           *)
    uPos = thk - I sk + I nVar;
    qAdownPosVec = {qLA1[uPos + I kA], qLA2[uPos + I kA]};
    tailBvec     = tailsUpB[[k]][nVar + kB - 1];
    resPosExpr = normFactor * uPos^insertion * muFull[nVar] *
                   Outer[Times, qAdownPosVec, tailBvec];
    tailPosFunc = Function @@ {nVar, serN[resPosExpr]};

    {tailNegFunc, tailPosFunc}
  ]

(* ======================================================================
   bilinearPoles  —  unified (residues + tail) in one call, one per branch
   ====================================================================== *)

(* Returns {{residuesPositive, tailPositive}, {residuesNegative, tailNegative}}
   in analogy with ResiduesUp / ResiduesDown.  The positive branch runs
   n = 1, 2, ..., Min[nshiftA, nshiftB]; tails take over for n > Min.
   The negative branch runs n = 0, 1, ..., Min[nshiftA, nshiftB]; tails
   take over for n > Min.                                                *)

bilinearPoles[solA_BaxterSolutionObj, solB_BaxterSolutionObj, k_Integer] :=
  Module[{resNeg, resPos, tailNeg, tailPos},
    {resNeg, resPos}   = bilinearResidues[solA, solB, k];
    {tailNeg, tailPos} = bilinearResiduesAsymptotic[solA, solB, k];
    {{resPos, tailPos}, {resNeg, tailNeg}}
  ]

(* ======================================================================
   bilinearProduct  —  zeta-regularized bilinear pairing at site k
   ====================================================================== *)

(* Sums all residue contributions: grid part (via bilinearResidues) plus
   analytic tail (via bilinearResiduesAsymptotic), the latter evaluated by
   the standard zeta-regularization
     Sum_{n=m}^Inf Exp[I n phi] n^delta  =  LerchPhi[Exp[I phi], -delta, m] * ...
   as computed by Mathematica's Sum function.

   Strategy (mirrors notebook bilinears.wb Cells 27-28):
     For each 2x2 entry of tailNeg[nArg] / tailPos[nArg]:
       1. Expand[PowerExpand[...]] to flatten Exp and power-of-nArg factors.
       2. Wrap in SUM and distribute linearity over + and numeric factors.
       3. Match SUM[Exp[a nArg] nArg^b] -> pSumF[a/I, b, m] where
          pSumF[phi, delta, m] = Sum[Exp[I s phi] s^delta, {s, m, Infinity}].
          For exact rational phi (stored as BaxterSolution phi parameter),
          Mathematica evaluates this to a LerchPhi closed form.             *)

Options[bilinearProduct] = {
  "ErrorEstimate" -> False,
  "measure" -> "down",
  "qs" -> "downup",
  "insertion" -> 0,
  "shifts" -> {0, 0},
  "measureAt" -> Automatic,
  "paulNormalization" -> False,
  "poles" -> "sum",
  "poleChain" -> "A",
  "Method" -> "Cpp",
  "TowerLength" -> 8000,
  "FitOrder" -> 14,
  "SBPDepth" -> 14
};

(* ----------------------------------------------------------------------
   Method -> "Cpp" (default): all tower sums of a pair of states are computed
   by baxter_solver mode 9 in one call -- towers by the Baxter recursion to
   n <= TowerLength at fixed precision, residues and wrong-direction
   solutions re-expressed through the natural ones with the constant
   i-periodic Omega matrices, and the tail beyond TowerLength closed by a
   FitOrder-term 1/n fit followed by SBPDepth-fold summation by parts (the
   Abel/zeta continuation) at non-zero effective phase, or by the
   Euler-Maclaurin form of the Hurwitz zeta at zero phase.  Exactly harmonic
   monomials keep their finite part -PolyGamma[0, TowerLength+1] and are
   returned as FromHarmonicTail markers with the same fields as the
   LerchPhi method.  Method -> "LerchPhi" is the original implementation
   (symbolic Series of the tail plus one LerchPhi/HurwitzZeta per monomial).
   The C++ method needs a non-zero real twist for both states and no
   "shifts"; otherwise the LerchPhi method is used automatically.
   ---------------------------------------------------------------------- *)
$bsolBilinearCppCache = <||>;
$bsolCppFallbackWarned = False;
bilinearProduct::cppfallback =
  "bilinearProduct: Method -> \"Cpp\" needs a non-zero real twist for both states and \"shifts\" -> {0,0}; \
using Method -> \"LerchPhi\" for this call (this message is shown once per session).";
bilinearProduct::cppfail =
  "bilinearProduct: the C++ tower method failed (`1`); using Method -> \"LerchPhi\" for this call.";
bilinearProduct::badmethod =
  "Unknown Method `1`. Expected \"Cpp\" or \"LerchPhi\".";

bsolCppTwistOK[sol_BaxterSolutionObj] :=
  With[{ph = sol["phi"]}, ph =!= 0 && TrueQ[Chop[Im[N[ph, 30]], 10^-25] == 0]];

(* all 2 x 2 x 2 x 2 x (J+1) x J blocks of one pair, cached on the two parameter hashes *)
bsolBilinearTowersCpp[solA_BaxterSolutionObj, solB_BaxterSolutionObj,
                      measureSites_List, nTower_Integer, nFit_Integer, kSBP_Integer,
                      ext_:False] :=
  Module[{idA = solA[[1]], idB = solB[[1]], ch, chB, J, JB, nd, key, input, lines, assoc, b = 0,
          mask, nBlocks, ns, sites, pols},
    ch = solA["chain"]; J = ch["J"]; chB = solB["chain"]; JB = chB["J"];
    nd = Min[solA["Ndig"], solB["Ndig"]];
    ns = Min[solA["nshift"], solB["nshift"]];
    mask = Total[2^(measureSites - 1)];
    key = {$bsolStore[idA]["paramHash"], $bsolStore[idB]["paramHash"], mask, nTower, nFit, kSBP,
           TrueQ[ext]};
    If[KeyExistsQ[$bsolBilinearCppCache, key], Return[$bsolBilinearCppCache[key]]];
    input = StringJoin[Riffle[Join[
      {StringRiffle[ToString /@ {nd, J, Min[solA["maxN"], solB["maxN"]], ns, 9}, " "],
       fmtComplex[solA["phi"], nd], fmtComplex[solA["h"], nd]},
      fmtComplex[#, nd] & /@ ch["thetas"],
      fmtComplex[#, nd] & /@ ch["spins"],
      fmtComplex[#, nd] & /@ solA["Baxter"]["Coefficients"],
      {fmtComplex[solB["phi"], nd], fmtComplex[solB["h"], nd]},
      fmtComplex[#, nd] & /@ PadRight[solB["Baxter"]["Coefficients"], J + 1],
      {StringRiffle[ToString /@ {nTower, nFit, kSBP, mask}, " "]},
      (* two-chain / value-sum extension of mode 9: B on its own chain *)
      If[TrueQ[ext],
        Join[{"1 " <> ToString[JB]}, fmtComplex[#, nd] & /@ chB["thetas"],
             fmtComplex[#, nd] & /@ chB["spins"]], {}]], "\n"]] <> "\n";
    lines = runSolver[input];
    If[lines === $Failed, Return[$Failed]];
    nBlocks = ToExpression[lines[[1]]];
    If[!IntegerQ[nBlocks] || Length[lines] < 1 + 8 nBlocks,
      Message[bilinearProduct::cppfail, "truncated output"]; Return[$Failed]];
    assoc = Association[];
    sites = If[TrueQ[ext], Join[Range[J], {"B", #} & /@ Range[JB]], Range[J]];
    pols = If[TrueQ[ext], {"down", "up", "valuesOrdinary", "valuesShadow"}, {"down", "up"}];
    Do[
      assoc[{kk, meas, pol, qs, r}] = <|
        "Value"   -> Partition[parseComplexLine /@ lines[[2 + 8 b ;; 5 + 8 b]], 2],
        "Anomaly" -> Partition[parseComplexLine /@ lines[[6 + 8 b ;; 9 + 8 b]], 2]|>;
      b++,
      {kk, sites}, {meas, {"down", "up"}}, {pol, pols}, {qs, {"downup", "updown"}}, {r, 0, J}];
    AssociateTo[$bsolBilinearCppCache, key -> assoc];
    assoc
  ];

bilinearProduct::nonrat =
  "bilinearProduct: phi = `1` is not exact rational; \
Sum regularization may fall back to machine-precision numerics.";

bilinearProduct::badmeasure =
  "Unknown measure `1`. Expected \"down\" or \"up\".";

bilinearProduct::badqs =
  "Unknown Q orientation `1`. Expected \"downup\" or \"updown\".";

bilinearProduct::badinsertion =
  "Unknown insertion `1`. Expected an integer from 0 through J=`2`.";

bilinearProduct::badshifts =
  "Unknown shifts `1`. Expected {kA,kB} with kA and kB in {-1,0,1}.";

bilinearProduct::badmeasureat =
  "Unknown measureAt `1`. Expected a list of distinct site indices from 1 through J=`2`.";

bilinearProduct::badpolechain =
  "Unknown poleChain `1`. Expected \"A\" or \"B\".";

bilinearProduct::chainlength =
  "With two different chains, B may not be longer than A (J_A = `1`, J_B = `2`); swap the roles.";

bilinearProduct::sharedsites =
  "With two different chains every site in measureAt must also be a site of B's chain (same theta and spin); not shared: `1`.";

bilinearProduct::extcpp =
  "Two-chain brackets and value sums need Method -> \"Cpp\", zero shifts and a non-zero real twist.";

bilinearProduct::sitenotinmeasure =
  "Pole site k=`1` must be included in measureAt=`2`.";

bilinearProduct::badpaulnorm =
  "Unknown paulNormalization `1`. Expected True or False.";

bilinearProduct::badpoles =
  "Unknown poles selection `1`. Expected \"down\", \"up\", \"sum\", or \"difference\".";

bilinearProduct::tailterm =
  "Could not reduce asymptotic tail term `1` to c Exp[a n] n^delta.";

bilinearProduct::precisionloss =
  "The regularized bilinear retained only about `1` decimal digits from a `2`-digit " <>
  "calculation.  This usually means that large Lerch-tail contributions cancel. " <>
  "Recreate both BaxterSolution objects with a larger Ndig (at least `3` is suggested) " <>
  "and verify the result by repeating the calculation at still higher precision. " <>
  "Changing only $MaxExtraPrecision or padding machine-precision input numbers does not " <>
  "restore missing input accuracy.";

bilinearProduct::tailaccuracy =
  "Changing the pole/tail cutoff leaves only about `1` digits relative to the " <>
  "matrix scale (cutoffs `2` and `3`).  Recreate both BaxterSolution objects with " <>
  "a larger nshift (about `4` is suggested) and repeat the check.  Raising maxN " <>
  "at fixed nshift can worsen an asymptotic tail, while artificial extra precision " <>
  "in the final LerchPhi evaluation does not replace more pole-grid data.";

(* Upward-seed counterpart of bilinearResidues.  The positive branch starts
   at n=0 and contains the poles of mu^up at theta_k+i s_k+i n.  The
   negative branch starts at n=1 and contains the poles of q^B_down at
   theta_k+i s_k-i n. *)
bsolBilinearResiduesUpMeasure[solA_BaxterSolutionObj,
                              solB_BaxterSolutionObj, k_Integer,
                              insertion_Integer:0, measureAt_:Automatic,
                              paulNormalization_:False, shifts_:{0, 0}] :=
  Module[{chain, J, thetas, spins, thk, sk, nMax,
          gridAdown, omAk, gridAupPos, gridBdown,
          gridAupNeg, resDownB, tailsDownB,
          measureSites, normFactor, rMuK, muOther, muFull, residuesNeg, residuesPos,
          kA, kB, nNegCoord},
    chain = solA["chain"];
    J = chain["J"]; thetas = chain["thetas"]; spins = chain["spins"];
    measureSites = If[measureAt === Automatic, Range[J], measureAt];
    normFactor = If[TrueQ[paulNormalization],
      bsolPaulMeasureNormalization[chain, k, "up", measureSites,
        Min[solA["Ndig"], solB["Ndig"]]], 1];
    {kA, kB} = shifts;
    thk = thetas[[k]]; sk = spins[[k]];
    nMax = Min[solA["nshift"], solB["nshift"]];

    rMuK[n_] := If[MemberQ[measureSites, k],
      -1/(I Gamma[-2 sk - n + 1] Gamma[n + 1] (-1)^(n + 1)), 0];
    muOther[n_] := Times @@ Table[
      If[j === k || !MemberQ[measureSites, j], 1,
        Gamma[I (thk + I sk + I n - thetas[[j]]) + spins[[j]]] /
        Gamma[I (thk + I sk + I n - thetas[[j]]) + (1 - spins[[j]])]],
      {j, 1, J}];
    muFull[n_] := Times @@ Table[
      If[MemberQ[measureSites, j],
        Gamma[I (thk + I sk - I n - thetas[[j]]) + spins[[j]]] /
        Gamma[I (thk + I sk - I n - thetas[[j]]) + (1 - spins[[j]])], 1],
      {j, 1, J}];

    gridAdown  = solA["QDown"][thk + I sk + I kA];
    omAk       = solA["Omega"][thk + I sk];
    gridAupPos = omAk . gridAdown;
    gridBdown  = solB["QDown"][thk + I sk + I kB];
    residuesPos = Table[
      If[kB < 0 && n < -kB,
        ConstantArray[0, {2, 2}],
        normFactor (thk + I sk + I n)^insertion rMuK[n] muOther[n] Outer[Times,
          gridAupPos[[All, n + 1]], gridBdown[[All, n + 1]]]],
      {n, 0, nMax}];

    gridAupNeg = solA["QUp"][thk + I sk - I + I kA];
    {resDownB, tailsDownB} = solB["ResiduesDown"];
    nNegCoord = Min[solA["nshift"], solB["nshift"] + kB];
    residuesNeg = Table[
      If[n - kB < 1,
        ConstantArray[0, {2, 2}],
        normFactor (thk + I sk - I n)^insertion muFull[n] Outer[Times,
          gridAupNeg[[All, n]], resDownB[[k, n - kB, All]]]],
      {n, 1, Max[nNegCoord, 0]}];
    {residuesNeg, residuesPos}
  ];

bsolBilinearTailsUpMeasure[solA_BaxterSolutionObj,
                           solB_BaxterSolutionObj, k_Integer,
                           insertion_Integer:0, measureAt_:Automatic,
                           paulNormalization_:False, shifts_:{0, 0}] :=
  Module[{chain, J, thetas, spins, thk, sk, nVar, nTerms,
          qLA1, qLA2, qLB1, qLB2, omAk, resDownB, tailsDownB,
          measureSites, normFactor, rMuKasym, rMuKPrefactor, muOther, muOtherPrefactors, muFull, uNeg, uPos,
          resNegExpr, resPosExpr, serN, kA, kB},
    chain = solA["chain"];
    J = chain["J"]; thetas = chain["thetas"]; spins = chain["spins"];
    measureSites = If[measureAt === Automatic, Range[J], measureAt];
    normFactor = If[TrueQ[paulNormalization],
      bsolPaulMeasureNormalization[chain, k, "up", measureSites,
        Min[solA["Ndig"], solB["Ndig"]]], 1];
    {kA, kB} = shifts;
    thk = thetas[[k]]; sk = spins[[k]];
    nTerms = Min[solA["maxN"], solB["maxN"]];
    {qLA1, qLA2} = solA["QLarge"];
    {qLB1, qLB2} = solB["QLarge"];
    omAk = solA["Omega"][thk + I sk];
    {resDownB, tailsDownB} = solB["ResiduesDown"];

    rMuKPrefactor = If[MemberQ[measureSites, k],
      N[TrigToExp[-I Sin[2 Pi sk]/Pi],
        Min[solA["Ndig"], solB["Ndig"]]], 0];
    rMuKasym[nn_] := rMuKPrefactor Gamma[2 sk + nn]/Gamma[nn + 1];
    muOtherPrefactors = Table[
      If[j === k || !MemberQ[measureSites, j], 1,
        With[{aa = I (thk - thetas[[j]]) + spins[[j]] - sk,
              bb = I (thk - thetas[[j]]) + 1 - spins[[j]] - sk},
          N[TrigToExp[Sin[Pi bb]/Sin[Pi aa]],
            Min[solA["Ndig"], solB["Ndig"]]]]],
      {j, 1, J}];
    muOther[nn_] := Times @@ Table[
      If[j === k || !MemberQ[measureSites, j], 1,
        With[{aa = I (thk - thetas[[j]]) + spins[[j]] - sk,
              bb = I (thk - thetas[[j]]) + 1 - spins[[j]] - sk},
          muOtherPrefactors[[j]] *
            Gamma[nn + 1 - bb]/Gamma[nn + 1 - aa]]],
      {j, 1, J}];
    muFull[nn_] := Times @@ Table[
      If[MemberQ[measureSites, j],
        Gamma[I (thk + I sk - I nn - thetas[[j]]) + spins[[j]]] /
        Gamma[I (thk + I sk - I nn - thetas[[j]]) + (1 - spins[[j]])], 1],
      {j, 1, J}];
    serN[expr_] := Map[
      PowerExpand[Normal[Series[PowerExpand[#], {nVar, Infinity, nTerms}]]] &,
      expr, {2}];

    uPos = thk + I sk + I nVar;
    resPosExpr = If[MemberQ[measureSites, k],
      normFactor uPos^insertion rMuKasym[nVar] muOther[nVar] Outer[Times,
        omAk . {qLA1[uPos + I kA], qLA2[uPos + I kA]},
        {qLB1[uPos + I kB], qLB2[uPos + I kB]}],
      ConstantArray[0, {2, 2}]];

    uNeg = thk + I sk - I nVar;
    resNegExpr = normFactor uNeg^insertion muFull[nVar] Outer[Times,
      {qLA1[uNeg + I kA], qLA2[uNeg + I kA]},
      tailsDownB[[k]][nVar - kB]];

    {Function @@ {nVar, serN[resNegExpr]},
     Function @@ {nVar, serN[resPosExpr]}}
  ];

$bsolBilinearProductCache = <||>;

(* Exceptional poles created by one-unit Q shifts.  Half-plane labels use the
   reference geometry s=1/4, theta real and are then analytically continued. *)
bsolShiftExotics[solA_BaxterSolutionObj, solB_BaxterSolutionObj, k_Integer,
                  measureChoice_, insertion_, measureSites_, shifts_] :=
 Module[{chain=solA["chain"],th,sp,wp,kA,kB,mu,qA,qB,integrand,eps,residue,
         specs={},make,rawResidue},
  th=chain["thetas"][[k]]; sp=chain["spins"][[k]];
  wp=Min[solA["Ndig"],solB["Ndig"]]; {kA,kB}=shifts;
  mu[u_]:=Times@@Table[If[MemberQ[measureSites,j],
    If[measureChoice==="down",
      Gamma[-I(u-chain["thetas"][[j]])+chain["spins"][[j]]]/
       Gamma[-I(u-chain["thetas"][[j]])+1-chain["spins"][[j]]],
      Gamma[I(u-chain["thetas"][[j]])+chain["spins"][[j]]]/
       Gamma[I(u-chain["thetas"][[j]])+1-chain["spins"][[j]]]],1],
    {j,chain["J"]}];
  qA[u_]:=If[measureChoice==="down",solA["QDown"][u+I kA][[All,1]],
                                      solA["QUp"][u+I kA][[All,1]]];
  qB[u_]:=If[measureChoice==="down",solB["QUp"][u+I kB][[All,1]],
                                      solB["QDown"][u+I kB][[All,1]]];
  integrand[u_]:=u^insertion mu[u] Outer[Times,qA[u],qB[u]];
  eps=SetPrecision[10^-Max[6,Floor[wp/4]],wp];
  rawResidue[u0_,ord_,ee_]:=If[ord===1,
    (ee integrand[u0+ee]-ee integrand[u0-ee])/2,
    ((ee^2 integrand[u0+ee])-((-ee)^2 integrand[u0-ee]))/(2 ee)];
  (* Central Laurent extraction has O(eps^2) error.  One Richardson step
     removes it while keeping the exceptional-pole path inexpensive. *)
  residue[u0_,ord_]:=N[(4 rawResidue[u0,ord,eps/2]-rawResidue[u0,ord,eps])/3,wp];
  make[type_,u0_,sources_,half_]:=AppendTo[specs,
    <|"Type"->type,"Location"->u0,"Sources"->sources,"Shifts"->shifts,
      "ReferenceHalfPlane"->half,"Contribution"->residue[u0,If[type==="Double",2,1]]|>];
  If[measureChoice==="down",
    If[kA===-1,make["Shifted",th+I sp,{"qA"},"up"]];
    If[kB===1, make["Double", th-I sp,{"measure","qB"},"down"]],
    If[kA===1, make["Shifted",th-I sp,{"qA"},"down"]];
    If[kB===-1,make["Double", th+I sp,{"measure","qB"},"up"]]];
  specs
 ];

(* Series[(b + a n)^p, {n, Infinity, k}] leaves the power unexpanded when the
   exponent p is complex (it expands only real p), so the zero-twist tails of a
   state with complex h (e.g. the fishnet branch h = 1/2 + i y) reach the
   monomial reduction as ((theta - i s) - i n)^p and fail.  Expand such powers
   by hand on the principal branch, (b + a n)^p = a^p n^p (1 + b/(a n))^p,
   which is the identity Series uses for real p (checked numerically for
   a = -i).  The same happens for INEXACT real exponents (a weight found by
   a Newton search), so those are expanded too; exact real exponents never
   match, so the exact-h path is unchanged. *)
bsolExpandComplexPowers[expr_, n_, order_Integer] :=
  expr /. Power[b_ + a_. n, p_] /; (Head[p] === Complex || InexactNumberQ[p]) :>
    a^p n^p Sum[Binomial[p, kk] (b/(a n))^kk, {kk, 0, order}];

bilinearProduct[solA:BaxterSolutionObj[idA_],
                solB:BaxterSolutionObj[idB_], k_Integer,
                opts:OptionsPattern[]] :=
  Module[{
    chainA, chainB, J,
    resNeg, resPos, tailNeg, tailPos,
    nCutMax, nCut, n, SUM, partialSum, tailMonomialData,
    tailNegEx, tailPosEx,
    reduceSUM, reduceSUMUnambiguous, harmonicCoefficient, harmonicTagMatrix,
    evalAt, evalAtUnambiguous, val, valAlt, err, nBack,
    workingPrec, measureChoice, qsChoice, insertionPower, shifts, measureSites,
    paulNormalization, normFactor, cacheKey, cached, result, scaleResult, scaleMarked,
    polesChoice, swappedQ,
    downVal, upVal, downAlt, upAlt, combine,
    valueAccuracies, valueScale, retainedPrec, suggestedPrec, tailDigits,
    exotics, downRaw, upRaw, downTags, upTags, downEx, upEx,
    downHarmonicTags, upHarmonicTags, downUnambiguous, upUnambiguous,
    downTailM, upTailM,
    tagMatrix, valDecorated, twoChains, poleChain, valuesQ, extQ, siteKey, sharedQ},

    (* ── Chains.  Two different chains are allowed: only the sites in the measure
         product (the contracted sites) must coincide, and B may not be longer
         than A.  The pole site k refers to the chain named by "poleChain".  ── *)
    chainA = solA["chain"];  chainB = solB["chain"];
    J = chainA["J"];
    twoChains = chainA =!= chainB;
    poleChain = OptionValue["poleChain"];
    If[!MemberQ[{"A", "B"}, poleChain],
      Message[bilinearProduct::badpolechain, poleChain]; Return[$Failed]];
    If[!twoChains, poleChain = "A"];
    If[twoChains && chainB["J"] > J,
      Message[bilinearProduct::chainlength, J, chainB["J"]]; Return[$Failed]];
    If[k < 1 || k > If[poleChain === "B", chainB["J"], J],
      Message[bilinearResidues::badsite, k, If[poleChain === "B", chainB["J"], J]];
      Return[$Failed]];
    measureChoice = OptionValue["measure"];
    qsChoice = OptionValue["qs"];
    insertionPower = OptionValue["insertion"];
    shifts = OptionValue["shifts"];
    measureSites = Replace[OptionValue["measureAt"], Automatic -> Range[J]];
    paulNormalization = OptionValue["paulNormalization"];
    polesChoice = OptionValue["poles"];
    If[!MemberQ[{"down", "up"}, measureChoice],
      Message[bilinearProduct::badmeasure, measureChoice]; Return[$Failed]];
    If[!MemberQ[{"downup", "updown"}, qsChoice],
      Message[bilinearProduct::badqs, qsChoice]; Return[$Failed]];
    If[!IntegerQ[insertionPower] || insertionPower < 0 || insertionPower > J,
      Message[bilinearProduct::badinsertion, insertionPower, J]; Return[$Failed]];
    If[!MatchQ[shifts, {_Integer, _Integer}],
      Message[bilinearProduct::badshifts, shifts]; Return[$Failed]];
    If[Max[Abs[shifts]] > 1,
      Message[bilinearProduct::badshifts, shifts]; Return[$Failed]];
    If[!ListQ[measureSites] || !DuplicateFreeQ[measureSites] ||
       !AllTrue[measureSites, IntegerQ[#] && 1 <= # <= J &],
      Message[bilinearProduct::badmeasureat, measureSites, J]; Return[$Failed]];
    (* Canonicalize only after uniqueness/range validation.  All measure
       products are then built by scanning j=1,...,J and testing membership,
       so the user's list ordering has no mathematical or cache effect. *)
    measureSites = Sort[measureSites];
    valuesQ = MemberQ[{"valuesOrdinary", "valuesShadow"}, polesChoice];
    extQ = twoChains || valuesQ;
    sharedQ[a_] := AnyTrue[Range[chainB["J"]],
      chainB["thetas"][[#]] === chainA["thetas"][[a]] &&
      chainB["spins"][[#]] === chainA["spins"][[a]] &];
    If[twoChains && !AllTrue[measureSites, sharedQ],
      Message[bilinearProduct::sharedsites, Select[measureSites, !sharedQ[#] &]];
      Return[$Failed]];
    (* a spectator tower (pole site outside the measure) is allowed in the extension *)
    If[!extQ && !MemberQ[measureSites, k],
      Message[bilinearProduct::sitenotinmeasure, k, measureSites]; Return[$Failed]];
    siteKey = If[poleChain === "B", {"B", k}, k];
    If[!BooleanQ[paulNormalization],
      Message[bilinearProduct::badpaulnorm, paulNormalization]; Return[$Failed]];
    If[!MemberQ[{"down", "up", "sum", "difference", "valuesOrdinary", "valuesShadow"}, polesChoice],
      Message[bilinearProduct::badpoles, polesChoice]; Return[$Failed]];
    If[Head[solA["phi"]] === Real || Head[solB["phi"]] === Real,
      Message[bilinearProduct::nonrat, {solA["phi"], solB["phi"]}]];

    workingPrec = Min[solA["Ndig"], solB["Ndig"]];

    normFactor = If[TrueQ[paulNormalization],
      bsolPaulMeasureNormalization[chainA, k, measureChoice, measureSites,
        workingPrec], 1];
    scaleMarked[expr_] := (normFactor expr) /. {
      c_. FromDoublePole[d_Association] :>
        FromDoublePole[Association[d,"Contribution"->c d["Contribution"]]],
      c_. FromShiftedPole[d_Association] :>
        FromShiftedPole[Association[d,"Contribution"->c d["Contribution"]]],
      c_. FromHarmonicTail[d_Association] :>
        FromHarmonicTail[Association[d,
          "Contribution"->c d["Contribution"],
          "AnomalyCoefficient"->c d["AnomalyCoefficient"]]]};
    scaleResult[x_] := If[AssociationQ[x],
      Association[x,
        "Value" -> scaleMarked[x["Value"]],
        "Error" -> Abs[normFactor] x["Error"]],
      scaleMarked[x]];
    If[!MemberQ[{"Cpp", "LerchPhi"}, OptionValue["Method"]],
      Message[bilinearProduct::badmethod, OptionValue["Method"]]; Return[$Failed]];
    cacheKey = {
      idA, $bsolStore[idA]["paramHash"],
      idB, $bsolStore[idB]["paramHash"],
      k, measureChoice, qsChoice, insertionPower, shifts, Sort[measureSites],
      polesChoice, poleChain, twoChains, TrueQ[OptionValue["ErrorEstimate"]],
      OptionValue["Method"], OptionValue["TowerLength"], OptionValue["FitOrder"], OptionValue["SBPDepth"]
    };
    If[KeyExistsQ[$bsolBilinearProductCache, cacheKey],
      Return[scaleResult[$bsolBilinearProductCache[cacheKey]]]];

    (* ── Method -> "Cpp": tower sums from baxter_solver mode 9 ──────────── *)
    If[OptionValue["Method"] === "Cpp",
      Module[{cppOK, towers, towersAlt, decorate, buildMatrix, combineC, valC, valAlt,
              errC, resultC, nT, nAlt, wp = Min[solA["Ndig"], solB["Ndig"]]},
        cppOK = shifts === {0, 0} && bsolCppTwistOK[solA] && bsolCppTwistOK[solB];
        If[extQ && !cppOK,
          Message[bilinearProduct::extcpp]; Return[$Failed]];
        If[!cppOK,
          If[!TrueQ[$bsolCppFallbackWarned],
            $bsolCppFallbackWarned = True; Message[bilinearProduct::cppfallback]],
          nT = OptionValue["TowerLength"];
          towers = bsolBilinearTowersCpp[solA, solB, measureSites, nT,
            OptionValue["FitOrder"], OptionValue["SBPDepth"], extQ];
          If[towers =!= $Failed,
            combineC[d_, u_] := Switch[polesChoice,
              "down", d, "up", u, "sum", d + u, "difference", u - d,
              "valuesOrdinary" | "valuesShadow", d];
            (* an entry is a plain number, or number + FromHarmonicTail when the
               zero-phase harmonic monomial has a non-zero coefficient *)
            decorate[v_, a_, i_, j_, half_, nTow_] :=
              If[Abs[a] <= 10^(-wp/2) Max[1, Abs[v]], v,
                With[{fp = -a PolyGamma[0, nTow + 1]},
                  (v - fp) + FromHarmonicTail[<|
                    "PoleSite" -> k, "ReferenceHalfPlane" -> half, "QIndices" -> {i, j},
                    "LowerLimit" -> nTow + 1, "EffectivePhase" -> 0, "Power" -> -1,
                    "Measure" -> measureChoice, "Qs" -> qsChoice,
                    "Insertion" -> insertionPower, "Shifts" -> shifts,
                    "MeasureAt" -> measureSites,
                    "FinitePartPrescription" -> "-PolyGamma[0,m]",
                    "Contribution" -> fp, "AnomalyCoefficient" -> a,
                    "Method" -> "Cpp"|>]]];
            buildMatrix[tw_, half_, nTow_] :=
              With[{blk = tw[{siteKey, measureChoice, half, qsChoice, insertionPower}]},
                Table[decorate[blk["Value"][[i, j]], blk["Anomaly"][[i, j]], i, j, half, nTow],
                  {i, 2}, {j, 2}]];
            valC = If[valuesQ, buildMatrix[towers, polesChoice, nT],
              combineC[buildMatrix[towers, "down", nT], buildMatrix[towers, "up", nT]]];
            If[TrueQ[OptionValue["ErrorEstimate"]],
              nAlt = Max[Round[nT/2], 4 Min[solA["nshift"], solB["nshift"]]];
              towersAlt = bsolBilinearTowersCpp[solA, solB, measureSites, nAlt,
                OptionValue["FitOrder"], OptionValue["SBPDepth"], extQ];
              valAlt = Which[towersAlt === $Failed, valC,
                valuesQ, towersAlt[{siteKey, measureChoice, polesChoice, qsChoice, insertionPower}]["Value"],
                True, combineC[towersAlt[{siteKey, measureChoice, "down", qsChoice, insertionPower}]["Value"],
                         towersAlt[{siteKey, measureChoice, "up", qsChoice, insertionPower}]["Value"]]];
              errC = Max[Abs[Flatten[
                (valC /. FromHarmonicTail[d_Association] :> d["Contribution"]) -
                (valAlt /. FromHarmonicTail[d_Association] :> d["Contribution"])]]];
              resultC = <|"Value" -> valC, "Error" -> errC, "nCut" -> nT, "nCutAlt" -> nAlt|>,
              resultC = valC];
            AssociateTo[$bsolBilinearProductCache, cacheKey -> resultC];
            Return[scaleResult[resultC]]]]]];
    (* the symbolic LerchPhi path below assumes one chain and residue towers *)
    If[extQ, Message[bilinearProduct::extcpp]; Return[$Failed]];

    (* ── Get unnormalized poles and tails ───────────────────────────── *)
    swappedQ = qsChoice =!= If[measureChoice === "down", "downup", "updown"];
    If[measureChoice === "down",
      {resNeg, resPos} = If[swappedQ,
        bilinearResidues[solB, solA, k, insertionPower, measureSites, False, Reverse[shifts]],
        bilinearResidues[solA, solB, k, insertionPower, measureSites, False, shifts]];
      {tailNeg, tailPos} = If[swappedQ,
        bilinearResiduesAsymptotic[solB, solA, k, insertionPower, measureSites, False, Reverse[shifts]],
        bilinearResiduesAsymptotic[solA, solB, k, insertionPower, measureSites, False, shifts]];
      nCutMax = Min[Length[resNeg] - 1, Length[resPos]],
      {resNeg, resPos} = If[swappedQ,
        bsolBilinearResiduesUpMeasure[solB, solA, k, insertionPower, measureSites, False, Reverse[shifts]],
        bsolBilinearResiduesUpMeasure[solA, solB, k, insertionPower, measureSites, False, shifts]];
      {tailNeg, tailPos} = If[swappedQ,
        bsolBilinearTailsUpMeasure[solB, solA, k, insertionPower, measureSites, False, Reverse[shifts]],
        bsolBilinearTailsUpMeasure[solA, solB, k, insertionPower, measureSites, False, shifts]];
      nCutMax = Min[Length[resNeg], Length[resPos] - 1]
    ];
    If[resNeg === $Failed || tailNeg === $Failed, Return[$Failed]];
    If[swappedQ,
      resNeg = Transpose /@ resNeg;
      resPos = Transpose /@ resPos];

    (* ── Zeta-regularized partial sum: Sum_{n=m}^Inf Exp[I n phi] n^delta
         Defined with = (immediate): Sum closes to LerchPhi once; subsequent
         calls are pure substitution.  With := each call re-evaluates Sum
         and triggers N::meprec at large n.
         n is the Module-local dummy — same symbol used both in tail[n]
         and in the SUM[Exp[a_ n] n^b_] pattern below. *)
    (* Use the Lerch representation itself, rather than asking Sum to decide
       convergence.  This is the analytic (zeta) continuation intended by
       the pairing.  In particular, equal twists can give phi == 0; Sum then
       returns ComplexInfinity for power-divergent moments, whereas
       LerchPhi[1,-delta,m] == HurwitzZeta[-delta,m] is their regularized
       value.  The explicit form also avoids convergence-condition branches. *)
    partialSum[phi_, delta_, m_] := Module[{z, raw},
      z = Exp[I phi];
      (* At zero phase use HurwitzZeta explicitly.  LerchPhi[1,s,m] may
         remain singular outside its defining convergence half-plane even
         though the intended zeta continuation is finite.  Only delta=-1
         is the genuine harmonic pole; there we retain its constant part.
         This distinction is essential once u^r insertions raise delta. *)
      If[TrueQ[PossibleZeroQ[z - 1]],
        Return[If[TrueQ[PossibleZeroQ[delta + 1]],
          -PolyGamma[0, m], HurwitzZeta[-delta, m]]]];
      raw = Exp[I m phi] LerchPhi[z, -delta, m];
      If[FreeQ[raw, Indeterminate | ComplexInfinity | DirectedInfinity[_]],
        raw,
        (* A singular nonzero-phase value is unexpected for the power-law
           tails accepted by reduceSUM; preserve the old finite-part
           fallback only for the harmonic exponent. *)
        If[TrueQ[PossibleZeroQ[delta + 1]], -PolyGamma[0, m], raw]
      ]
    ];

    (* ── Expanded tails (done once, reused across cutoffs) ───────────── *)
    tailNegEx = Expand[PowerExpand[bsolExpandComplexPowers[tailNeg[n], n, Min[solA["maxN"], solB["maxN"]]]]];
    tailPosEx = Expand[PowerExpand[bsolExpandComplexPowers[tailPos[n], n, Min[solA["maxN"], solB["maxN"]]]]];
    If[swappedQ,
      tailNegEx = Transpose[tailNegEx];
      tailPosEx = Transpose[tailPosEx]];

    (* Decompose one expanded asymptotic monomial as
         coefficient * Exp[phase n] * n^delta.
       The same decomposition drives both the finite-part sum and the
       independent coefficient of the ambiguous zero-phase 1/n term. *)
    tailMonomialData[term_] := Module[
      {factors, phase = 0, delta = 0, rest = {}, arg, slope, rem, coeff},
      If[TrueQ[term === 0], Return[{0, 0, 0}]];
      factors = List @@ PowerExpand[term];
      If[Head[PowerExpand[term]] =!= Times, factors = {PowerExpand[term]}];
      Do[
        Which[
          f === n, delta += 1,
          MatchQ[f, Power[n, _]], delta += f[[2]],
          MatchQ[f, Power[E, _]],
            arg = f[[2]]; slope = Coefficient[arg, n];
            rem = Simplify[arg - slope n];
            If[FreeQ[rem, n], phase += slope; AppendTo[rest, Exp[rem]],
              AppendTo[rest, f]],
          True, AppendTo[rest, f]],
        {f, factors}];
      coeff = Times @@ rest;
      If[!FreeQ[coeff, n],
        Message[bilinearProduct::tailterm, Short[term]]; Return[$Failed]];
      {coeff, phase, delta}
    ];

    (* ── SUM reduction: mirrors the bilinears.wb prototype but uses
         SUM/@(expr) after forcing Plus head, so single-Times summands are
         handled correctly (plain SUM/@(c Exp[..] n^b) would distribute SUM
         over each factor, which is wrong). *)
    reduceSUM[expr_, m_] := Module[{summands, lerchTerm},
      If[TrueQ[expr === 0], Return[0]];
      summands = If[Head[expr] === Plus, List @@ expr, {expr}];
      lerchTerm[term_] := Module[{data = tailMonomialData[term]},
        If[data === $Failed, Return[$Failed]];
        data[[1]] partialSum[data[[2]]/I, data[[3]], m]
      ];
      Total[lerchTerm /@ summands]
    ];

    (* The marked result must not be constructed by subtracting the harmonic
       finite part from the fully summed tail.  At large cutoffs those two
       quantities can be individually huge and nearly equal, causing an
       artificial loss of precision.  Sum the unambiguous monomials directly
       and leave every zero-phase 1/n monomial to FromHarmonicTail instead. *)
    reduceSUMUnambiguous[expr_, m_] := Module[{summands, lerchTerm},
      If[TrueQ[expr === 0], Return[0]];
      summands = If[Head[expr] === Plus, List @@ expr, {expr}];
      lerchTerm[term_] := Module[{data = tailMonomialData[term]},
        If[data === $Failed, Return[$Failed]];
        If[TrueQ[PossibleZeroQ[Exp[data[[2]]] - 1]] &&
           TrueQ[PossibleZeroQ[data[[3]] + 1]],
          0,
          data[[1]] partialSum[data[[2]]/I, data[[3]], m]]
      ];
      Total[lerchTerm /@ summands]
    ];

    harmonicCoefficient[expr_] := Module[{summands, data},
      If[TrueQ[expr === 0], Return[0]];
      summands = If[Head[expr] === Plus, List @@ expr, {expr}];
      data = tailMonomialData /@ summands;
      If[MemberQ[data, $Failed], Return[$Failed]];
      Total[Map[
        If[TrueQ[PossibleZeroQ[Exp[#[[2]]] - 1]] &&
           TrueQ[PossibleZeroQ[#[[3]] + 1]], #[[1]], 0] &,
        data]]
    ];

    harmonicTagMatrix[tail_, m_, half_] := Module[{coef},
      Table[
        coef = harmonicCoefficient[tail[[i, j]]];
        If[coef === $Failed, Return[$Failed]];
        If[TrueQ[PossibleZeroQ[coef]], 0,
          FromHarmonicTail[<|
            "PoleSite" -> k,
            "ReferenceHalfPlane" -> half,
            "QIndices" -> {i, j},
            "LowerLimit" -> m,
            "EffectivePhase" -> 0,
            "Power" -> -1,
            "Measure" -> measureChoice,
            "Qs" -> qsChoice,
            "Insertion" -> insertionPower,
            "Shifts" -> shifts,
            "MeasureAt" -> measureSites,
            "FinitePartPrescription" -> "-PolyGamma[0,m]",
            "Contribution" -> N[-coef PolyGamma[0, m], workingPrec],
            "AnomalyCoefficient" -> coef|>]],
        {i, 2}, {j, 2}]
    ];

    (* ── Evaluate the regularized bilinear sum at a given cutoff ─────── *)
    evalAt[nc_Integer] := Module[{rsN, rsP, tsN, tsP},
      rsN = Total[resNeg[[1 ;; nc]]];
      rsP = Total[resPos[[1 ;; nc]]];
      If[measureChoice === "down",
        tsN = Table[reduceSUM[tailNegEx[[i, j]], nc], {i, 2}, {j, 2}];
        tsP = Table[reduceSUM[tailPosEx[[i, j]], nc + 1], {i, 2}, {j, 2}],
        tsN = Table[reduceSUM[tailNegEx[[i, j]], nc + 1], {i, 2}, {j, 2}];
        tsP = Table[reduceSUM[tailPosEx[[i, j]], nc], {i, 2}, {j, 2}]
      ];
      {N[rsN + tsN, workingPrec], N[rsP + tsP, workingPrec]}
    ];

    evalAtUnambiguous[nc_Integer] := Module[{rsN, rsP, tsN, tsP},
      rsN = Total[resNeg[[1 ;; nc]]];
      rsP = Total[resPos[[1 ;; nc]]];
      If[measureChoice === "down",
        tsN = Table[reduceSUMUnambiguous[tailNegEx[[i, j]], nc], {i, 2}, {j, 2}];
        tsP = Table[reduceSUMUnambiguous[tailPosEx[[i, j]], nc + 1], {i, 2}, {j, 2}],
        tsN = Table[reduceSUMUnambiguous[tailNegEx[[i, j]], nc + 1], {i, 2}, {j, 2}];
        tsP = Table[reduceSUMUnambiguous[tailPosEx[[i, j]], nc], {i, 2}, {j, 2}]
      ];
      {N[rsN + tsN, workingPrec], N[rsP + tsP, workingPrec]}
    ];

    combine[d_, u_] := Switch[polesChoice,
      "down", d, "up", u, "sum", d + u, "difference", u - d];

    nCut = nCutMax;
    {downVal, upVal} = evalAt[nCut];
    downRaw = downVal; upRaw = upVal;

    (* Replace each chosen harmonic finite part by an explicit marker.  The
       numerical value used for diagnostics remains -coef PolyGamma[0,m],
       while the marker records that the general prescription is
         Contribution + C * AnomalyCoefficient. *)
    {downTailM, upTailM} = If[measureChoice === "down",
      {nCut, nCut + 1}, {nCut + 1, nCut}];
    downHarmonicTags = harmonicTagMatrix[tailNegEx, downTailM, "down"];
    upHarmonicTags = harmonicTagMatrix[tailPosEx, upTailM, "up"];
    If[downHarmonicTags === $Failed || upHarmonicTags === $Failed,
      Return[$Failed]];
    {downUnambiguous, upUnambiguous} = evalAtUnambiguous[nCut];

    exotics = If[swappedQ,
      Map[Function[e, Association[e,
        "Sources" -> (e["Sources"] /. {"qA" -> "qB", "qB" -> "qA"}),
        "Contribution" -> Transpose[e["Contribution"]]]],
        bsolShiftExotics[solB, solA, k, measureChoice, insertionPower,
          measureSites, Reverse[shifts]]],
      bsolShiftExotics[solA, solB, k, measureChoice, insertionPower,
        measureSites, shifts]];
    tagMatrix[e_] := MapIndexed[
      With[{head=If[e["Type"]==="Double",FromDoublePole,FromShiftedPole]},
        head[<|"Location"->e["Location"],"Sources"->e["Sources"],
          "Shifts"->shifts,"ReferenceHalfPlane"->e["ReferenceHalfPlane"],
          "QIndices"->#2,"Contribution"->#1|>]]&,
      e["Contribution"],{2}];
    downTags = Total[Prepend[tagMatrix /@
      Select[exotics,#1["ReferenceHalfPlane"]==="down"&],ConstantArray[0,{2,2}]]];
    upTags = Total[Prepend[tagMatrix /@
      Select[exotics,#1["ReferenceHalfPlane"]==="up"&],ConstantArray[0,{2,2}]]];
    downEx = Total[Prepend[Lookup[
      Select[exotics,#1["ReferenceHalfPlane"]==="down"&],"Contribution",{}],
      ConstantArray[0,{2,2}]]];
    upEx = Total[Prepend[Lookup[
      Select[exotics,#1["ReferenceHalfPlane"]==="up"&],"Contribution",{}],
      ConstantArray[0,{2,2}]]];
    downVal += downEx; upVal += upEx;
    val = combine[downVal, upVal];
    valDecorated = combine[
      downUnambiguous + downHarmonicTags + downTags,
      upUnambiguous + upHarmonicTags + upTags];

    (* A termwise Lerch representation of the asymptotic tail can be badly
       conditioned even though the final regularized pairing is O(1).  Wolfram
       precision tracking catches this directly.  Warn only for critical loss
       (less than half of the requested working precision) to avoid noise from
       the ordinary guard-digit consumption of the residue calculation. *)
    valueScale = Max[Abs[Cases[Flatten[val], _?NumericQ]], 10^-workingPrec];
    valueAccuracies = DeleteCases[Accuracy /@ Cases[Flatten[val], _?NumericQ], Infinity];
    (* Measure digits relative to the scale of the whole matrix.  A component
       that is accurately compatible with zero may have low relative Precision
       but high absolute Accuracy and must not contaminate this diagnostic. *)
    retainedPrec = If[valueAccuracies === {}, Infinity,
      Min[valueAccuracies] + Log[10, valueScale]];
    If[NumericQ[retainedPrec] && retainedPrec < workingPrec/2,
      suggestedPrec = Ceiling[workingPrec + (workingPrec - retainedPrec) + 5];
      Message[bilinearProduct::precisionloss,
        NumberForm[retainedPrec, {Infinity, 1}], workingPrec, suggestedPrec]];

    If[TrueQ[OptionValue["ErrorEstimate"]],
      (* Step back by ~10% of nCut, at least 10, to get a second estimate *)
      nBack  = Max[nCut - Max[Round[nCut/10], 10], 5];
      {downAlt, upAlt} = evalAt[nBack];
      downAlt += downEx; upAlt += upEx;
      valAlt = combine[downAlt, upAlt];
      err    = Max[Abs[val - valAlt]];
      tailDigits = If[TrueQ[err == 0], Infinity,
        -Log[10, err/valueScale]];
      If[NumericQ[tailDigits] && tailDigits < workingPrec/2,
        Message[bilinearProduct::tailaccuracy,
          NumberForm[tailDigits, {Infinity, 1}], nCut, nBack, 2 nCut]];
      result = <| "Value" -> valDecorated, "Error" -> err,
                   "nCut" -> nCut, "nCutAlt" -> nBack |>,
      result = valDecorated
    ];
    AssociateTo[$bsolBilinearProductCache, cacheKey -> result];
    scaleResult[result]
  ]

(* ======================================================================
   bilinearProductSplit — LHP and UHP contributions separately
   ====================================================================== *)

Options[bilinearProductSplit] = {"ErrorEstimate" -> False};

(* Deprecated: superseded by bilinearProduct[..., "poles" -> "down"|"up"].
   Warn once per session, then behave exactly as before. *)
$bsolBilinearSplitWarned = False;

bilinearProductSplit[solA_BaxterSolutionObj, solB_BaxterSolutionObj, k_Integer,
                     opts:OptionsPattern[]] :=
  Module[{
    chainA, chainB, J,
    resNeg, resPos, tailNeg, tailPos,
    nCutMax, nCut, n, partialSum, tailMonomialData,
    tailNegEx, tailPosEx,
    reduceSUM, reduceSUMUnambiguous, harmonicCoefficient, harmonicTagMatrix,
    evalLHP, evalUHP, evalLHPUnambiguous, evalUHPUnambiguous,
    lhpVal, uhpVal, lhpDecorated, uhpDecorated,
    lhpTags, uhpTags,
    lhpAlt, uhpAlt, lhpErr, uhpErr, nBack,
    workingPrec},

    If[!TrueQ[$bsolBilinearSplitWarned],
      $bsolBilinearSplitWarned = True;
      Message[bilinearProductSplit::deprecated]];

    chainA = solA["chain"];  chainB = solB["chain"];
    If[chainA =!= chainB,
      Message[bilinearResidues::chains]; Return[$Failed]];
    J = chainA["J"];
    If[k < 1 || k > J,
      Message[bilinearResidues::badsite, k, J]; Return[$Failed]];
    If[Head[solA["phi"]] === Real || Head[solB["phi"]] === Real,
      Message[bilinearProduct::nonrat, {solA["phi"], solB["phi"]}]];

    workingPrec = Min[solA["Ndig"], solB["Ndig"]];

    {resNeg, resPos}   = bilinearResidues[solA, solB, k];
    If[resNeg === $Failed, Return[$Failed]];
    {tailNeg, tailPos} = bilinearResiduesAsymptotic[solA, solB, k];
    If[tailNeg === $Failed, Return[$Failed]];

    nCutMax = Min[Length[resNeg] - 1, Length[resPos]];

    partialSum[phi_, delta_, m_] := Module[{z, raw},
      z = Exp[I phi];
      If[TrueQ[PossibleZeroQ[z - 1]],
        Return[If[TrueQ[PossibleZeroQ[delta + 1]],
          -PolyGamma[0, m], HurwitzZeta[-delta, m]]]];
      raw = Exp[I m phi] LerchPhi[z, -delta, m];
      If[FreeQ[raw, Indeterminate | ComplexInfinity | DirectedInfinity[_]],
        raw,
        If[TrueQ[PossibleZeroQ[delta + 1]], -PolyGamma[0, m], raw]
      ]
    ];

    tailNegEx = Expand[PowerExpand[bsolExpandComplexPowers[tailNeg[n], n, Min[solA["maxN"], solB["maxN"]]]]];
    tailPosEx = Expand[PowerExpand[bsolExpandComplexPowers[tailPos[n], n, Min[solA["maxN"], solB["maxN"]]]]];

    tailMonomialData[term_] := Module[
      {factors, phase = 0, delta = 0, rest = {}, arg, slope, rem, coeff},
      If[TrueQ[term === 0], Return[{0, 0, 0}]];
      factors = List @@ PowerExpand[term];
      If[Head[PowerExpand[term]] =!= Times, factors = {PowerExpand[term]}];
      Do[
        Which[
          f === n, delta += 1,
          MatchQ[f, Power[n, _]], delta += f[[2]],
          MatchQ[f, Power[E, _]],
            arg = f[[2]]; slope = Coefficient[arg, n];
            rem = Simplify[arg - slope n];
            If[FreeQ[rem, n], phase += slope; AppendTo[rest, Exp[rem]],
              AppendTo[rest, f]],
          True, AppendTo[rest, f]],
        {f, factors}];
      coeff = Times @@ rest;
      If[!FreeQ[coeff, n],
        Message[bilinearProduct::tailterm, Short[term]]; Return[$Failed]];
      {coeff, phase, delta}
    ];

    reduceSUM[expr_, m_] := Module[{summands, lerchTerm},
      If[TrueQ[expr === 0], Return[0]];
      summands = If[Head[expr] === Plus, List @@ expr, {expr}];
      lerchTerm[term_] := Module[{data = tailMonomialData[term]},
        If[data === $Failed, Return[$Failed]];
        data[[1]] partialSum[data[[2]]/I, data[[3]], m]
      ];
      Total[lerchTerm /@ summands]
    ];

    reduceSUMUnambiguous[expr_, m_] := Module[{summands, lerchTerm},
      If[TrueQ[expr === 0], Return[0]];
      summands = If[Head[expr] === Plus, List @@ expr, {expr}];
      lerchTerm[term_] := Module[{data = tailMonomialData[term]},
        If[data === $Failed, Return[$Failed]];
        If[TrueQ[PossibleZeroQ[Exp[data[[2]]] - 1]] &&
           TrueQ[PossibleZeroQ[data[[3]] + 1]],
          0,
          data[[1]] partialSum[data[[2]]/I, data[[3]], m]]
      ];
      Total[lerchTerm /@ summands]
    ];

    harmonicCoefficient[expr_] := Module[{summands, data},
      If[TrueQ[expr === 0], Return[0]];
      summands = If[Head[expr] === Plus, List @@ expr, {expr}];
      data = tailMonomialData /@ summands;
      If[MemberQ[data, $Failed], Return[$Failed]];
      Total[Map[
        If[TrueQ[PossibleZeroQ[Exp[#[[2]]] - 1]] &&
           TrueQ[PossibleZeroQ[#[[3]] + 1]], #[[1]], 0] &,
        data]]
    ];

    harmonicTagMatrix[tail_, m_, half_] := Module[{coef},
      Table[
        coef = harmonicCoefficient[tail[[i, j]]];
        If[coef === $Failed, Return[$Failed]];
        If[TrueQ[PossibleZeroQ[coef]], 0,
          FromHarmonicTail[<|
            "PoleSite" -> k, "ReferenceHalfPlane" -> half,
            "QIndices" -> {i, j}, "LowerLimit" -> m,
            "EffectivePhase" -> 0, "Power" -> -1,
            "Measure" -> "down", "Qs" -> "downup",
            "Insertion" -> 0, "Shifts" -> {0, 0},
            "MeasureAt" -> Range[J],
            "FinitePartPrescription" -> "-PolyGamma[0,m]",
            "Contribution" -> N[-coef PolyGamma[0, m], workingPrec],
            "AnomalyCoefficient" -> coef|>]],
        {i, 2}, {j, 2}]
    ];

    evalLHP[nc_Integer] := Module[{rsN, tsN},
      rsN = Total[resNeg[[1 ;; nc]]];
      tsN = Table[reduceSUM[tailNegEx[[i, j]], nc], {i, 2}, {j, 2}];
      N[rsN + tsN, workingPrec]
    ];

    evalUHP[nc_Integer] := Module[{rsP, tsP},
      rsP = Total[resPos[[1 ;; nc]]];
      tsP = Table[reduceSUM[tailPosEx[[i, j]], nc + 1], {i, 2}, {j, 2}];
      N[rsP + tsP, workingPrec]
    ];

    evalLHPUnambiguous[nc_Integer] := Module[{rsN, tsN},
      rsN = Total[resNeg[[1 ;; nc]]];
      tsN = Table[reduceSUMUnambiguous[tailNegEx[[i, j]], nc], {i, 2}, {j, 2}];
      N[rsN + tsN, workingPrec]
    ];

    evalUHPUnambiguous[nc_Integer] := Module[{rsP, tsP},
      rsP = Total[resPos[[1 ;; nc]]];
      tsP = Table[reduceSUMUnambiguous[tailPosEx[[i, j]], nc + 1], {i, 2}, {j, 2}];
      N[rsP + tsP, workingPrec]
    ];

    nCut   = nCutMax;
    lhpVal = evalLHP[nCut];
    uhpVal = evalUHP[nCut];
    lhpTags = harmonicTagMatrix[tailNegEx, nCut, "down"];
    uhpTags = harmonicTagMatrix[tailPosEx, nCut + 1, "up"];
    If[lhpTags === $Failed || uhpTags === $Failed, Return[$Failed]];
    lhpDecorated = evalLHPUnambiguous[nCut] + lhpTags;
    uhpDecorated = evalUHPUnambiguous[nCut] + uhpTags;

    If[TrueQ[OptionValue["ErrorEstimate"]],
      nBack  = Max[nCut - Max[Round[nCut/10], 10], 5];
      lhpAlt = evalLHP[nBack];
      uhpAlt = evalUHP[nBack];
      lhpErr = Max[Abs[lhpVal - lhpAlt]];
      uhpErr = Max[Abs[uhpVal - uhpAlt]];
      <|
        "LHP" -> <|"Value" -> lhpDecorated, "Error" -> lhpErr, "nCut" -> nCut|>,
        "UHP" -> <|"Value" -> uhpDecorated, "Error" -> uhpErr, "nCut" -> nCut|>
      |>,
      <|"LHP" -> lhpDecorated, "UHP" -> uhpDecorated|>
    ]
  ]

(* ---------- messages ---------- *)

BSolver2D::nochain   = "Call BaxterSetChain[J, thetas, spins] first.";
BSolver2D::nocoeffs  = "No stored coefficients. Run a solver call first.";
BaxterSetChain::blen = "Length of `1` is `2`, expected `3`.";
BaxterSolve::noexe   = "Executable not found at `1`. Set BSolver2D`BaxterSolverPath.";
BaxterSolve::fail    = "C++ solver produced no output or RunProcess failed.";
BaxterSolve::badout  = "Expected at least `2` output lines, got `1`.";
BaxterSolve::badnshift = "nshift must be > 0 for derivative modes.";
BaxterAutoTune::ref  = "Reference computation failed.";
BaxterAutoTune::none = "No (maxN, nshift) combination achieved `1` digits.";
BaxterSolution::badchain = "chain must be created with BaxterChain[J, thetas, spins].";

End[];
EndPackage[];
