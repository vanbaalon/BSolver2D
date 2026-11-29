/*  wavefun_solver.cpp  –  J=2 twisted fishnet coordinate-space wavefunction
 *
 *  Companion to baxter_solver.cpp: same numeric types (boost::multiprecision::mpfr),
 *  same stdin/stdout protocol conventions, driven from BSolver2D.wl.
 *
 *  NOTATION (project CLAUDE.md): the free transfer-matrix constants are
 *  a0 = aFree[[1]] and its DOTTED partner a0Dot = aFreeDot[[1]] (the second
 *  chirality carries a dot, never a bar; a bar means honest complex
 *  conjugation only).  Earlier versions of this file spelled them c / cbar;
 *  plain c is reserved for the QSC gluing constant of Gamma = diag(1, cGamma),
 *  which lives in baxter_solver.cpp.
 *
 *  Mathematical background (ansatz5.wb / ansatzS.wb / ansatzTheta.wb, and
 *  ansatz5_notes.tex):  after the conformal ansatz
 *  Psi = Z^p Zdot^pdot F(w,wdot) the two transfer-matrix eigenvalue equations
 *  separate exactly into the ODE
 *
 *      B2(w) f'' + B1(w) f' + B0(w;a0) f = 0
 *
 *  and the same equation in wdot with its OWN data (hDot, a0Dot, -phi).
 *  Separation in u is a single condition; it fixes the linear coefficient of
 *  t(u) and hence the prefactor exponent
 *
 *      p = -h - s1 - s2                          (= -h - 1/2 at s_a = 1/4)
 *
 *  and, with sig = s1+s2, del = s1-s2, td = th1-th2, ts = th1+th2, gives
 *
 *      B2 = 2cos w^4 - 2i sin w^3 - 2cos w^2 + 2i sin w
 *      B1 = 4(1+h+sig)cos w^3 - [4 del cos + 2i(2+2h+sig+i td) sin] w^2
 *           + [-4 sig cos + 4i del sin] w + 2i(sig + i td) sin
 *      B0 = 2(h+sig)(1+h+sig)cos w^2
 *           + 2(h+sig)[-2 del cos + (td - i(1+h)) sin] w
 *           - 2[ a0 + 2(s1 s2 - th1 th2)cos + (del(td - i sig) + h(ts - i del))sin ]
 *
 *  all verified symbolically for free s1, s2, th1, th2, h != hDot, a0 != a0Dot,
 *  and reducing to the B_k of the notes at s_a = 1/4, theta_a = 0.
 *
 *  CONJUGATION LEMMA (real hDot and site spins; phi may be COMPLEX).  On the
 *  Euclidean slice wdot = conj(w) the complex conjugate of the antiholomorphic
 *  equation is the SAME standard equation with the hatted data
 *
 *      hDot,  s_a,  thetaHat_a = -conj(theta_a),  a0Hat = conj(a0Dot),  +phi.
 *
 *  The sign on theta is not optional: no other identification works.  One code
 *  path therefore serves both local systems -- f_i solves the equation with
 *  (h, s_a, theta_a, a0), ghat_j the one with the hatted data, and the
 *  antiholomorphic solutions are the conjugates conj(ghat_j(w)).
 *
 *  COMPLEX TWIST (rho != 0).  Nothing above assumes a real phi.  Writing
 *  lambda = e^{i phi}, a complex phi = phi_r - i rho means the twist
 *  z -> e^{2 i phi} z rotates AND dilates.  Keeping the Euclidean slice then
 *  forces the DOTTED twist to be -conj(phi), not -phi -- exactly the
 *  phiDot = -conj(Phi) of baxter_solver's complex-twist gluing.  Conjugating
 *  once more, the HATTED twist is again +phi, so the line above is unchanged
 *  and both systems are built with the same complex phi; equivalently the two
 *  twist points agree, conj(wphi(-conj(phi))) = wphi(phi) = i tan(phi).
 *  cos(phi) and sin(phi) are therefore kept complex throughout (an earlier
 *  version stored their real parts in unused members and advertised "real phi
 *  (the physical case)"; nothing ever read them).
 *  The geometric limit is not rho -> infinity but the collision of the twist
 *  point with a particle point: i tan(phi) -> +-1 as rho -> +-infinity, so
 *  the Frobenius atlas degenerates for large rho at fixed phi_r.
 *
 *  Spin.  hDot = h + S with S = spinS an integer, the same convention as
 *  baxter_solver modes 6/7.  S = 0 reproduces the earlier behaviour exactly.
 *
 *  Regular singular points -- B2 depends on none of h, a0, s_a, theta_a, so
 *  BOTH systems are Fuchsian on the same punctured sphere for every chain,
 *  which is why the atlas geometry below never changes -- and exponents:
 *      w = 0      : {0, 1 - sig - i td}          (coincidence z1 = z2)
 *      w = wphi   : {0, 1 - sig + i td}          (twist, z1 = e^{2 i phi} z2)
 *      w = +-1    : {0, -h +- del}               (z2 = 0 / z1 = 0)
 *      w = infinity (in 1/w) : {h+sig, h+sig+1}
 *  and the same with hDot, thetaHat for the second system.  The atlas checks
 *  the resonant recurrence obstruction at infinity numerically rather than
 *  assuming removability of this chart boundary.
 *
 *  One restriction is enforced in main() rather than silently mishandled:
 *  a logarithmic (resonant) Frobenius case, i.e. any of the exponents above
 *  being a non-negative integer -- e.g. s1 = s2 = 1/2 makes the two exponents
 *  at w = 0 coincide.  This solver builds no log solution.
 *  (No condition on Re(theta_1 - theta_2): the bilinear pairs the exponent
 *  rho of the holomorphic system with the CONJUGATE of the hatted exponent,
 *  and rho - conj(rhoHat) = 0 identically -- the sectors always pair
 *  single-valuedly at the coincidence and twist points.  An earlier warning
 *  here compared rho with rhoHat instead and was retired after real-theta
 *  chains were verified against the QSC.)
 *
 *  SMALL TWIST.  All chart matchings and plane evaluations go through chained
 *  ordinary-point Taylor charts (transportPair below, step <= 0.4 x distance
 *  to the nearest singular point) whenever a target lies beyond a safe
 *  fraction of the source chart's convergence radius.  In particular the
 *  origin disk, of radius min(tan phi, 1), no longer has to reach the +-1/2
 *  matching points directly, so small twists (tan phi << 1) are handled.
 *
 *  Physical wavefunction (single-valued bilinear of the two systems):
 *      G(w) = f1(w) conj(ghat1(w)) + r f2(w) conj(ghat2(w)),
 *  which reduces to |f1|^2 + r |f2|^2, and is real, only when S = 0.
 *
 *  Single-valuedness.  Expanding both systems in the local basis at s (exponent
 *  index k = 0 for the exponent-0 solution, k = 1 for the other one) the
 *  admissible pairings are diagonal and the two forbidden products must cancel:
 *      E^{(s)}_{kl} = X^{(s)}_{1k} conj(Xh^{(s)}_{1l})
 *                   + r X^{(s)}_{2k} conj(Xh^{(s)}_{2l}),
 *      E^{(s)}_{01} = E^{(s)}_{10} = 0,   s = wphi, +1, -1.
 *  E^{(wphi)}_{01} = 0 defines r; the remaining five residuals quantise
 *  (a0, a0Dot).  At S = 0 the two residuals of each point are complex
 *  conjugates of one another (Hermiticity of C = diag(1,r)); on the
 *  self-conjugate reference chain the root agrees with the independent
 *  Baxter/QSC value of a0 to more than 24 decimal places.
 *
 *  PERFORMANCE (Sep 4 2026).  Mode 4 was ~10x slower than it needed to be.
 *  What changed, in order of effect:
 *    1. frobeniusReg / taylorBasisAt summed the full convolution at every
 *       order although B2, B1, B0 have degree 4, 3, 2: the coefficient of
 *       every skipped term is an exact zero.  Starting the inner sum at
 *       n = m - degree turns both recurrences from O(N^2) into O(N x degree).
 *       This is exact -- the coefficients are bit for bit the old ones -- and
 *       it is what made the chained-chart transport (a Taylor basis per step)
 *       affordable.
 *    2. The value-only quadrature sum now predicts its truncation length from
 *       a precomputed table of coefficient magnitudes (doubles) and then runs
 *       a Horner loop -- four mpfr multiplications per term instead of the
 *       eight of "term = a_k pw; pw *= s", with no per-term magnitude test.
 *    3. That loop runs on thread-local mpfr registers with fmma/fmms (fused,
 *       single-rounding a*b +- c*d), so the innermost loop allocates nothing.
 *    4. i tan(phi) is cached in the ODE instead of being four exponentials at
 *       every call (it is called per quadrature node).
 *    5./6. One complex logarithm now serves the two series of a chart, the
 *       two systems evaluated at the same point, and the two powers of the
 *       (1 - w^2)^h (1 - conj(w)^2)^hDot prefactor, which are conjugate
 *       branches of one logarithm away from the cut.
 *    7. Node Cartesian positions are computed once (in parallel) rather than
 *       in every pass over the mesh.
 *    8. Chart selection compares SQUARED ratios, so the per-node chart search
 *       carries no square root.
 *    9. Tasks are handed to the pool largest first, and the low- and
 *       high-order embedded runs share ONE pool; the reduction stays in task
 *       order, so results remain independent of the schedule.
 *   10. The worker count is the machine's core count (it was capped at 8).
 *  Two further levers are opt-in, because they trade accuracy for time:
 *  WAVEFUN_GUARD_DIGITS (working precision, see main()) and
 *  WAVEFUN_SERIES_DIGITS (series truncation, see WaveRuntime::init).
 *  Measured, production mesh 6/10 at the reference state h = 3/5, phi = 7/10:
 *  85.4 s -> 8.8 s wall (498 s -> 115 s cpu); phi = 1/20, h = 9/10, mesh 3/5:
 *  36.5 s -> 4.8 s.  Modes 0-3 are bit-for-bit unchanged; mode 4 agrees with
 *  the previous code to 34-37 digits (fused rounding and the predicted
 *  truncation length), and all six .wlt suites pass (71/71).
 *
 *  Protocol (stdin header, same shape as baxter_solver):  Ndig J maxN nshift mode
 *    then:  phi  h   (complex "Re Im" each)
 *           theta_1..theta_J   spin_1..spin_J   (complex; any site spins and
 *           inhomogeneities, subject to the resonance restriction above)
 *           spinS   (INTEGER on its own line; hDot = h + spinS)
 *    maxN   = Frobenius truncation order (e.g. 350; error ~ 2^-maxN at matching)
 *    nshift = unused (pass 0)
 *
 *  Every mode takes the transfer constants as the PHYSICAL pair (a0, a0Dot),
 *  a0Dot being the constant term of the dotted transfer matrix and directly
 *  comparable with aFreeDot of BaxterSolveOnshell.  The program forms
 *  a0Hat = conj(a0Dot) itself.
 *
 *  mode 0 – connection data at given (a0, a0Dot).
 *    extra input:  a0  a0Dot  (complex each)
 *    output (37 complex lines):
 *      12 : holomorphic connections, in the order
 *           twist (alpha1 beta1 alpha2 beta2), +1 (gamma delta ...), -1 (...)
 *      12 : the same for the antiholomorphic (conjugated) system
 *       1 : r
 *       6 : E_twist_01 E_twist_10 E_plus_01 E_plus_10 E_minus_01 E_minus_10
 *       6 : the same six residuals in relative form (written as "value 0")
 *    E_twist_01 vanishes by construction (it defines r); at S = 0 the pair
 *    (E_plus_01, E_minus_01) is the (K1, Km1) of earlier versions.
 *  mode 1 – quantise (a0, a0Dot) by Gauss-Newton on the five relative residuals.
 *    extra input:  a0Seed  a0DotSeed  maxIter  tolExponent  fdExponent
 *                  (stop when the residual norm < 10^-tolExponent; finite
 *                   difference step 10^-fdExponent, or Ndig/2 if fdExponent<=0)
 *    unknowns: ALWAYS the four reals (Re a0, Im a0, Re a0Dot, Im a0Dot) --
 *              no reality or self-conjugacy is imposed; whatever reality a
 *              chain has (a0 = a0Dot real on the self-conjugate reference
 *              chain, a0Dot = conj(a0) once s1 != s2, or two unrelated complex
 *              numbers for generic theta) is an OUTPUT of the solve.
 *    output:  "nIter" line, then a0Star, a0DotStar, residualNorm, r.
 *  mode 2 – evaluate G on the physical plane (atlas at given (a0, a0Dot)).
 *    extra input:  a0  a0Dot  nPts  then nPts lines "x y" (real decimal pairs)
 *    output:  nPts complex lines "Re G  Im G"  (Im G vanishes for the
 *             self-conjugate S = 0 chains, but not for generic theta).
 *  mode 3 – evaluate both bases and their derivatives at complex points.
 *    extra input:  a0  a0Dot  nPts  then nPts complex w
 *    output:  12 complex lines per point:
 *             f1 f2 f1' f2' f1'' f2''  ghat1 ghat2 ghat1' ghat2' ghat1'' ghat2''
 *             (the first six are what earlier versions printed).
 *
 *  mode 4 - physical in-process J=2 self-overlap in the LEGACY companion
 *    bracket <Psi|Psi> (see the norm-quadrature block below).  Kept only for
 *    reproducing published numbers; the physical norm is mode 7.
 *  mode 7 - the same self-overlap in the ORDERED bracket ((Psi|Psi)) of
 *    SoVMainNikolay.tex Eq. (right-wavefunction-left-right-bracket), i.e.
 *    <R Psi^R_{theta^R} | Psi_theta>.  Identical input and output to mode 4.
 *    This is the bracket in which the transfer matrix is symmetric
 *    (t^T = R t^R R), so it -- not mode 4 -- is what calN2 needs.  For J = 2
 *    the site reversal is theta -> Reverse[theta], s -> Reverse[s] on the
 *    FIRST entry together with w -> -w; after the substitution w -> -w in
 *    the shape integral the reversal cancels the w -> -w that radial
 *    inversion put on the shadow, so mode 7 evaluates the reversed-chain
 *    ordinary state and the (un-reversed) shadow at the SAME point w.  The
 *    two twist punctures therefore coincide at w_phi instead of sitting at
 *    +-w_phi, and that patch carries the 2x2 product of both sector sets.
 *  mode 5 - strict companion-frame overlap of TWO right-coordinate states
 *    with different twists.
 *    The header describes the chain and the SHADOWED state B (its phi and h);
 *    extra input:  a0B a0DotB / phiA hA / a0A a0DotA /
 *                  singularOrder bulkOrder outerOrder gradeLevels tRange
 *    output (11 lines):  outer node count, then the overlap, the two analytic
 *    Y-ends, the numerical annulus, c00, cInf, kappa, Csh_B and the overall
 *    prefactor, followed by the embedded quadrature error estimate.  Scalar
 *    states (spinS = 0) and s_a = 1/4 only; the shadowed state requires
 *    h_B < 1/2 because finite-part continuation is not yet implemented.
 *  mode 6 - the corresponding ordered left/right bracket ((A|B)).  It uses
 *    the same integral, but the first state is built on the reversed chain
 *    and evaluated after site reversal: theta_A -> Reverse[theta] and
 *    G_A(wA) -> G_A(-wA).  Output and restrictions are identical to mode 5.
 *    See the block comment above PairOverlap for the reduction and checks.
 *
 *  Complex numbers: "Re Im" decimal strings (identical to baxter_solver).
 */

#include <iostream>
#include <string>
#include <vector>
#include <array>
#include <cstdlib>
#include <utility>
#include <map>
#include <thread>
#include <atomic>
#include <cmath>

#include <boost/multiprecision/mpfr.hpp>
#include "norm_quadrature.hpp"

namespace mp = boost::multiprecision;

using Real = mp::mpfr_float;

/* The working precision set in main(); worker threads must re-apply it since
 * the Boost.Multiprecision default precision is thread-local.                */
static unsigned long g_defaultPrecision = 0;

/* ---------------- complex arithmetic (identical to baxter_solver.cpp) -------- */

struct Cmplx {
    Real re, im;
    Cmplx() : re(0), im(0) {}
    Cmplx(Real r, Real i) : re(std::move(r)), im(std::move(i)) {}
    Cmplx(double r) : re(r), im(0) {}
};

Cmplx operator+(const Cmplx& a, const Cmplx& b) { return {a.re+b.re, a.im+b.im}; }
Cmplx operator-(const Cmplx& a, const Cmplx& b) { return {a.re-b.re, a.im-b.im}; }
Cmplx operator*(const Cmplx& a, const Cmplx& b) {
    return {a.re*b.re - a.im*b.im, a.re*b.im + a.im*b.re};
}
Cmplx operator/(const Cmplx& a, const Cmplx& b) {
    Real d = b.re*b.re + b.im*b.im;
    return {(a.re*b.re + a.im*b.im)/d, (a.im*b.re - a.re*b.im)/d};
}
Cmplx operator-(const Cmplx& a) { return {-a.re, -a.im}; }
Cmplx& operator+=(Cmplx& a, const Cmplx& b) { a.re += b.re; a.im += b.im; return a; }
Cmplx& operator-=(Cmplx& a, const Cmplx& b) { a.re -= b.re; a.im -= b.im; return a; }

Real cabs(const Cmplx& z) { return mp::sqrt(z.re*z.re + z.im*z.im); }
Cmplx conj(const Cmplx& z) { return {z.re, -z.im}; }

Cmplx cexp(const Cmplx& z) {
    Real ex = mp::exp(z.re);
    return {ex * mp::cos(z.im), ex * mp::sin(z.im)};
}
Cmplx clog(const Cmplx& z) {
    Real r = mp::sqrt(z.re*z.re + z.im*z.im);
    Real th = mp::atan2(z.im, z.re);
    return {mp::log(r), th};
}
Cmplx cpow(const Cmplx& base, const Cmplx& expn) {
    if (base.re == 0 && base.im == 0) return {Real(0), Real(0)};
    if (expn.re == 0 && expn.im == 0) return {Real(1), Real(0)};
    return cexp(expn * clog(base));
}

Cmplx readCmplx(std::istream& in) {
    std::string sr, si;
    in >> sr >> si;
    return {Real(sr), Real(si)};
}
void writeCmplx(std::ostream& out, const Cmplx& z, int digits) {
    out << z.re.str(digits, std::ios_base::fixed) << " "
        << z.im.str(digits, std::ios_base::fixed) << "\n";
}

/* ---------------- polynomials ------------------------------------------------ */

/* A truncated power series.  Besides the coefficients it carries an
 * OPTIONAL table of their base-2 logarithmic magnitudes, filled once by
 * prepareSeries() for the series that the quadrature evaluates millions of
 * times.  With the table the value-only sum below can decide its truncation
 * length in cheap double arithmetic and then run a Horner loop, instead of
 * testing the size of every term in mpfr.  Copies carry the table; it is
 * only ever built on series that are complete and never modified again, and
 * every use re-checks table.size() == coefficient count.                    */
struct Poly : std::vector<Cmplx> {
    using std::vector<Cmplx>::vector;
    std::vector<double> log2mag;
};

static double log2AbsReal(const Real& x) {
    if (x.is_zero()) return -1e300;
    long e = 0;
    const double m = mpfr_get_d_2exp(&e, x.backend().data(), MPFR_RNDN);
    if (m == 0) return -1e300;
    return std::log2(std::fabs(m)) + (double)e;
}
static double log2AbsCmplx(const Cmplx& z) {
    const double a = log2AbsReal(z.re), b = log2AbsReal(z.im);
    return a > b ? a : b;
}
/* Fill the magnitude table of a finished series (serial phase only). */
void prepareSeries(Poly& a) {
    if (a.log2mag.size() == a.size()) return;
    a.log2mag.resize(a.size());
    for (std::size_t k = 0; k < a.size(); ++k) a.log2mag[k] = log2AbsCmplx(a[k]);
}

// coefficient access with implicit zero padding
static inline Cmplx pc(const Poly& p, int k) {
    if (k < 0 || k >= (int)p.size()) return Cmplx(Real(0), Real(0));
    return p[k];
}

// Taylor shift: coefficients of p(w0 + t) in t (in place synthetic division)
Poly shiftPoly(const Poly& p, const Cmplx& w0) {
    Poly a = p;
    int n = (int)a.size();
    for (int i = n - 2; i >= 0; --i)
        for (int j = i; j < n - 1; ++j)
            a[j] += w0 * a[j + 1];
    return a;
}

Poly reversePoly(const Poly& p) { return Poly(p.rbegin(), p.rend()); }

/* ---------------- the separated ODE ------------------------------------------ */

struct WaveODE {
    Cmplx h, phi, a0;
    Cmplx s1, s2, th1, th2;     // site spins and inhomogeneities
    Poly  B2, B1, B0;           // degree 4, 3, 2

    /* Coefficients for general chain data, derived and verified symbolically in
     * ansatzTheta.wb; with sig = s1+s2, del = s1-s2, td = th1-th2, ts = th1+th2:
     *   B2 = 2cos w^4 - 2i sin w^3 - 2cos w^2 + 2i sin w
     *   B1 = 4(1+h+sig)cos w^3 - [4 del cos + 2i(2+2h+sig+i td) sin] w^2
     *        + [-4 sig cos + 4i del sin] w + 2i(sig + i td) sin
     *   B0 = 2(h+sig)(1+h+sig)cos w^2
     *        + 2(h+sig)[-2 del cos + (td - i(1+h)) sin] w
     *        - 2[ a0 + 2(s1 s2 - th1 th2)cos + (del(td - i sig) + h(ts - i del))sin ]
     * At s_a = 1/4, theta_a = 0 these are the B_k of ansatz5_notes.tex.       */
    void build(const Cmplx& hIn, const Cmplx& s1In, const Cmplx& s2In,
               const Cmplx& th1In, const Cmplx& th2In,
               const Cmplx& phiIn, const Cmplx& a0In) {
        h = hIn; s1 = s1In; s2 = s2In; th1 = th1In; th2 = th2In;
        phi = phiIn; a0 = a0In;
        // cos(phi), sin(phi) for complex phi via exponentials
        Cmplx iu(Real(0), Real(1));
        Cmplx ep = cexp(iu * phi), em = cexp(-iu * phi);
        Cmplx cp = (ep + em) / Cmplx(2.0);          // cos(phi)
        Cmplx sp = (ep - em) / (Cmplx(2.0) * iu);   // sin(phi)
        Cmplx two(2.0), four(4.0), one(1.0);
        Cmplx sig = s1 + s2, del = s1 - s2, td = th1 - th2, ts = th1 + th2;

        B2 = { Cmplx(Real(0),Real(0)),
               two * iu * sp,
               -two * cp,
               -two * iu * sp,
               two * cp };
        B1 = { two * iu * (sig + iu*td) * sp,
               -four * sig * cp + four * iu * del * sp,
               -four * del * cp - two * iu * (two + two*h + sig + iu*td) * sp,
               four * (one + h + sig) * cp };
        wphiCached = iu * sp / cp;
        B0 = { -two * (a0 + two*(s1*s2 - th1*th2)*cp
                         + (del*(td - iu*sig) + h*(ts - iu*del))*sp),
               two * (h + sig) * (-two*del*cp + (td - iu*(one + h))*sp),
               two * (h + sig) * (one + h + sig) * cp };
    }

    /* i tan(phi).  Cached: this is called per quadrature node (twist patches,
     * distToSingular, the norm mesh) and used to be four exponentials each
     * time.                                                                 */
    Cmplx wphiCached;
    const Cmplx& wphi() const { return wphiCached; }

    /* Second indicial exponent at each singular point (the first is always 0,
     * except at infinity where the pair is {h+sig, h+sig+1}).                 */
    Cmplx rhoOrigin() const {                       // w = 0, coincidence
        Cmplx iu(Real(0), Real(1));
        return Cmplx(1.0) - s1 - s2 - iu*(th1 - th2);
    }
    Cmplx rhoTwist() const {                        // w = wphi
        Cmplx iu(Real(0), Real(1));
        return Cmplx(1.0) - s1 - s2 + iu*(th1 - th2);
    }
    Cmplx rhoPlus()  const { return -h + s1 - s2; }  // w = +1, z2 -> 0
    Cmplx rhoMinus() const { return -h - s1 + s2; }  // w = -1, z1 -> 0
    Cmplx rhoInf()   const { return h + s1 + s2; }   // w = infinity
};

/* ---------------- Frobenius / Taylor series ----------------------------------- */

/* General regular-singular recurrence for  z^2 P g'' + z Q g' + R g = 0
 * with P(0) != 0.  Solution  g = sum a_n z^{n+rho},  a_0 = 1.
 * resonantIndex >= 1: at that order the indicial factor vanishes (integer
 * exponent gap); the numerator obstruction must vanish (checked), a_m := 0.   */
Poly frobeniusReg(const Poly& P, const Poly& Q, const Poly& R,
                  const Cmplx& rho, int nmax, int resonantIndex,
                  const Real& obstructionTol, bool* obstructionOK) {
    Poly a(nmax + 1, Cmplx(Real(0), Real(0)));
    a[0] = Cmplx(Real(1), Real(0));
    if (obstructionOK) *obstructionOK = true;
    /* P, Q, R come from the (degree <= 4) coefficients of the ODE, so the
     * convolution coefficient below vanishes identically for m - n > degree:
     * summing from n = m - degree makes the recurrence O(N x degree) instead
     * of O(N^2).  The skipped terms are exact zeros (pc() pads with zero),
     * so the coefficients produced are bit for bit the previous ones.       */
    int degree = (int)P.size() - 1;
    if ((int)Q.size() - 1 > degree) degree = (int)Q.size() - 1;
    if ((int)R.size() - 1 > degree) degree = (int)R.size() - 1;
    if (degree < 0) degree = 0;
    for (int m = 1; m <= nmax; ++m) {
        Cmplx num(Real(0), Real(0));
        int nlo = m - degree; if (nlo < 0) nlo = 0;
        for (int n = nlo; n < m; ++n) {
            Cmplx nr = Cmplx(Real(n), Real(0)) + rho;
            Cmplx coef = nr * (nr - Cmplx(1.0)) * pc(P, m - n)
                       + nr * pc(Q, m - n) + pc(R, m - n);
            num += a[n] * coef;
        }
        num = -num;
        if (m == resonantIndex) {
            if (obstructionOK && cabs(num) > obstructionTol) *obstructionOK = false;
            a[m] = Cmplx(Real(0), Real(0));
        } else {
            Cmplx mr = Cmplx(Real(m), Real(0)) + rho;
            Cmplx ind = mr * (mr - Cmplx(1.0)) * pc(P, 0) + mr * pc(Q, 0) + pc(R, 0);
            a[m] = num / ind;
        }
    }
    return a;
}

/* Frobenius solution about a finite regular singular center w0 where B2 has a
 * simple zero.  Multiply the ODE by t = w - w0:  t^2 P f'' + t Q f' + R f = 0
 * with P = (B2 shifted)/t, Q = B1 shifted, R = t * (B0 shifted).             */
Poly frobeniusAt(const WaveODE& ode, const Cmplx& w0, const Cmplx& rho, int nmax) {
    Poly s2 = shiftPoly(ode.B2, w0);
    Poly s1 = shiftPoly(ode.B1, w0);
    Poly s0 = shiftPoly(ode.B0, w0);
    Poly P(s2.begin() + 1, s2.end());     // drop the (numerically zero) constant
    Poly R; R.reserve(s0.size() + 1);
    R.push_back(Cmplx(Real(0), Real(0)));
    for (auto& v : s0) R.push_back(v);
    return frobeniusReg(P, s1, R, rho, nmax, -1, Real(0), nullptr);
}

/* Ordinary-point Taylor basis (two solutions with (a0,a1) = (1,0) and (0,1)). */
std::array<Poly,2> taylorBasisAt(const WaveODE& ode, const Cmplx& w0, int nmax) {
    Poly T2 = shiftPoly(ode.B2, w0);
    Poly T1 = shiftPoly(ode.B1, w0);
    Poly T0 = shiftPoly(ode.B0, w0);
    std::array<Poly,2> out;
    for (int which = 0; which < 2; ++which) {
        Poly a(nmax + 1, Cmplx(Real(0), Real(0)));
        a[which] = Cmplx(Real(1), Real(0));
        /* Same bounded-degree truncation as in frobeniusReg: T2, T1, T0 have
         * degree 4, 3, 2, so only the last few n contribute.                */
        for (int m = 0; m + 2 <= nmax; ++m) {
            Cmplx num(Real(0), Real(0));
            int nlo = m + 2 - (int)T2.size() + 1;
            {
                int b1 = m + 1 - (int)T1.size() + 1;
                int b0 = m - (int)T0.size() + 1;
                if (b1 < nlo) nlo = b1;
                if (b0 < nlo) nlo = b0;
            }
            if (nlo < 0) nlo = 0;
            for (int n = nlo; n <= m + 1; ++n) {
                Real nn(n);
                Cmplx coef = Cmplx(nn*(nn-1),Real(0)) * pc(T2, m - n + 2)
                           + Cmplx(nn,Real(0)) * pc(T1, m - n + 1)
                           + (n <= m ? pc(T0, m - n) : Cmplx(Real(0),Real(0)));
                num += a[n] * coef;
            }
            Cmplx den = Cmplx(Real((m+2))*Real((m+1)), Real(0)) * pc(T2, 0);
            a[m + 2] = -num / den;
        }
        out[which] = a;
    }
    return out;
}

/* Evaluate f = s^rho * sum a_n s^n and its first two derivatives.             */
struct SeriesVal { Cmplx f, fp, fpp; };

SeriesVal seriesEval(const Poly& a, const Cmplx& rho, const Cmplx& s) {
    int n = (int)a.size();
    Cmplx S0(Real(0),Real(0)), S1(Real(0),Real(0)), S2(Real(0),Real(0));
    for (int k = n - 1; k >= 0; --k) {
        Cmplx kr = Cmplx(Real(k), Real(0)) + rho;
        S0 = S0 * s + a[k];
        S1 = S1 * s + a[k] * kr;
        S2 = S2 * s + a[k] * kr * (kr - Cmplx(1.0));
    }
    Cmplx srho = cpow(s, rho);
    SeriesVal v;
    v.f   = srho * S0;
    v.fp  = srho / s * S1;
    v.fpp = srho / (s*s) * S2;
    return v;
}

/* Reusable mpfr registers for the Horner kernel.  Every Cmplx operation
 * allocates and frees two mpfr numbers; in the innermost quadrature loop that
 * malloc traffic (and the thread-local default-precision lookup behind each
 * temporary) cost as much as the arithmetic.  One thread-local set of
 * registers removes both.                                                    */
struct HornerScratch {
    mpfr_t ar, ai, t1, t2;
    mpfr_prec_t prec = 0;
    void ensure(mpfr_prec_t p) {
        if (prec == 0) {
            mpfr_init2(ar,p); mpfr_init2(ai,p); mpfr_init2(t1,p); mpfr_init2(t2,p);
        } else if (prec != p) {
            mpfr_set_prec(ar,p); mpfr_set_prec(ai,p);
            mpfr_set_prec(t1,p); mpfr_set_prec(t2,p);
        }
        prec = p;
    }
    ~HornerScratch() {
        if (prec) { mpfr_clear(ar); mpfr_clear(ai); mpfr_clear(t1); mpfr_clear(t2); }
    }
};

/* sum_{k=0}^{K} a_k s^k by Horner, in place.  Each step is two fused
 * multiply-add/sub calls (a*b +- c*d with a single rounding) and two adds:
 * four mpfr multiplications per term against the eight of the forward
 * "term = a_k pw; pw *= s" recursion, with no temporaries at all.            */
static Cmplx hornerSum(const Poly& a, int K, const Cmplx& s) {
    static thread_local HornerScratch sc;
    mpfr_prec_t prec = mpfr_get_prec(s.re.backend().data());
    const mpfr_prec_t pc0 = mpfr_get_prec(a[0].re.backend().data());
    if (pc0 > prec) prec = pc0;
    sc.ensure(prec);
    mpfr_srcptr sr = s.re.backend().data(), si = s.im.backend().data();
    mpfr_set_zero(sc.ar, 1); mpfr_set_zero(sc.ai, 1);
    for (int k = K; k >= 0; --k) {
        mpfr_fmms(sc.t1, sc.ar, sr, sc.ai, si, MPFR_RNDN);   // Re(acc*s)
        mpfr_fmma(sc.t2, sc.ar, si, sc.ai, sr, MPFR_RNDN);   // Im(acc*s)
        mpfr_add(sc.ar, sc.t1, a[k].re.backend().data(), MPFR_RNDN);
        mpfr_add(sc.ai, sc.t2, a[k].im.backend().data(), MPFR_RNDN);
    }
    Cmplx out;
    mpfr_set(out.re.backend().data(), sc.ar, MPFR_RNDN);
    mpfr_set(out.im.backend().data(), sc.ai, MPFR_RNDN);
    return out;
}

/* Value-only series sum for quadrature nodes, WITHOUT the s^rho factor.
 * With a magnitude table the truncation length is predicted in double
 * arithmetic -- the largest term sets the scale and the tail is cut where the
 * coefficients have fallen cutoff below it, plus eight guard terms -- and the
 * sum is then a plain Horner loop.  Without a table (or at s = 0) the old
 * forward summation with the term-size test is used unchanged.               */
Cmplx seriesSumF(const Poly& a, const Cmplx& s, const Real& cutoff) {
    const int n = (int)a.size();
    if (n == 0) return Cmplx(Real(0),Real(0));
    if ((int)a.log2mag.size() == n && cutoff > 0) {
        const double l2s = log2AbsCmplx(s);
        if (l2s > -1e299 && l2s < 1e299) {
            const double l2cut = log2AbsReal(cutoff);
            double peak = -1e300;
            for (int k = 0; k < n; ++k) {
                const double v = a.log2mag[k] + k * l2s;
                if (v > peak) peak = v;
            }
            const double thresh = peak + l2cut;
            int K = n - 1;
            while (K > 0 && a.log2mag[K] + K * l2s < thresh) --K;
            K += 8; if (K > n - 1) K = n - 1;
            return hornerSum(a, K, s);
        }
    }
    Cmplx sum(Real(0),Real(0)), pw(Real(1),Real(0));
    int quiet = 0;
    for (int k = 0; k < n; ++k) {
        Cmplx term = a[k] * pw;
        sum += term;
        if (cutoff > 0) {
            if (cabs(term) < cutoff * (cabs(sum) + cutoff)) {
                if (++quiet >= 3) break;
            } else quiet = 0;
        }
        pw = pw * s;
    }
    return sum;
}

/* s^rho from a PRECOMPUTED log(s): the two series of one chart, and the two
 * systems evaluated at the same point, share one complex logarithm.          */
Cmplx cpowFromLog(const Cmplx& logs, const Cmplx& rho) {
    if (rho.re == 0 && rho.im == 0) return Cmplx(Real(1),Real(0));
    return cexp(rho * logs);
}

Cmplx seriesEvalF(const Poly& a, const Cmplx& rho, const Cmplx& s,
                  const Real& cutoff) {
    return cpow(s, rho) * seriesSumF(a, s, cutoff);
}

/* Same, with the two power factors built from one shared logarithm.          */
Cmplx seriesEvalFLog(const Poly& a, const Cmplx& rho, const Cmplx& s,
                     const Cmplx& logs, const Real& cutoff) {
    if (s.re == 0 && s.im == 0) return cpow(s, rho) * seriesSumF(a, s, cutoff);
    return cpowFromLog(logs, rho) * seriesSumF(a, s, cutoff);
}

/* ---------------- chained-chart transport ------------------------------------- */

/* Distance from w to the nearest finite singular point {0, +1, -1, wphi}.     */
Real distToSingular(const WaveODE& ode, const Cmplx& w) {
    Real d = cabs(w);
    Real t;
    t = cabs(w - Cmplx(1.0));   if (t < d) d = t;
    t = cabs(w + Cmplx(1.0));   if (t < d) d = t;
    t = cabs(w - ode.wphi());   if (t < d) d = t;
    return d;
}

/* Continue the pair (f1, f2), given by values and first derivatives at wa, to
 * wb along the straight segment, through chained ordinary-point Taylor charts
 * with step <= 0.4 x distance-to-singularity.  Each step re-expands
 *     f(w) = f(cur) T0(w) + f'(cur) T1(w)
 * in the Taylor basis at cur (T0, T1 normalised by (value, derivative) =
 * (1,0), (0,1)), so per-step accuracy is ~0.4^N.  The path must not pass
 * through a singular point; callers route around them (transportVia).        */
std::array<SeriesVal,2> transportPair(const WaveODE& ode,
                                      std::array<SeriesVal,2> st,
                                      const Cmplx& wa, const Cmplx& wb, int N) {
    Cmplx cur = wa;
    Real target = cabs(wb - wa) * mp::pow(Real(10), -30);
    if (target == 0) return st;
    for (int guard = 0; guard < 400 && cabs(wb - cur) > target; ++guard) {
        Real d = distToSingular(ode, cur);
        Real rem = cabs(wb - cur);
        Real step = d * Real("0.4"); if (rem < step) step = rem;
        Cmplx dir = (wb - cur) / Cmplx(rem, Real(0));
        Cmplx nxt = cur + Cmplx(step, Real(0)) * dir;
        auto basis = taylorBasisAt(ode, cur, N);
        for (int i = 0; i < 2; ++i) {
            Poly comb(basis[0].size());
            for (size_t k = 0; k < comb.size(); ++k)
                comb[k] = st[i].f * basis[0][k] + st[i].fp * basis[1][k];
            st[i] = seriesEval(comb, Cmplx(Real(0), Real(0)), nxt - cur);
        }
        cur = nxt;
    }
    return st;
}

/* Straight transport with a single perpendicular detour when the segment
 * passes within 0.12 of a singular point (the detour side is away from it).   */
std::array<SeriesVal,2> transportVia(const WaveODE& ode,
                                     std::array<SeriesVal,2> st,
                                     const Cmplx& wa, const Cmplx& wb, int N) {
    Cmplx seg = wb - wa;
    Real len = cabs(seg);
    if (len == 0) return st;
    Cmplx dir = seg / Cmplx(len, Real(0));
    Cmplx sings[4] = { Cmplx(0.0), Cmplx(1.0), Cmplx(-1.0), ode.wphi() };
    for (int k = 0; k < 4; ++k) {
        Cmplx rel = sings[k] - wa;
        Real t = (rel.re*dir.re + rel.im*dir.im);          // Re[rel conj(dir)]
        if (t < len * Real("0.05") || t > len * Real("0.95")) continue;
        Cmplx foot = wa + Cmplx(t, Real(0)) * dir;
        if (cabs(sings[k] - foot) < Real("0.12")) {
            Cmplx perp(-dir.im, dir.re);                   // i * dir
            Real side = (sings[k] - foot).re*perp.re + (sings[k] - foot).im*perp.im;
            Cmplx off = (side > 0 ? -Cmplx(Real("0.16"),Real(0)) : Cmplx(Real("0.16"),Real(0))) * perp;
            st = transportPair(ode, st, wa, foot + off, N);
            return transportPair(ode, st, foot + off, wb, N);
        }
    }
    return transportPair(ode, st, wa, wb, N);
}

/* ---------------- 2x2 linear solve -------------------------------------------- */

std::array<Cmplx,2> solve2x2(const Cmplx& m11, const Cmplx& m12,
                             const Cmplx& m21, const Cmplx& m22,
                             const Cmplx& b1,  const Cmplx& b2) {
    Cmplx det = m11*m22 - m12*m21;
    return { (b1*m22 - m12*b2)/det, (m11*b2 - b1*m21)/det };
}

/* ---------------- one local system --------------------------------------------- */

/* Frobenius bases at 0, wphi, +-1 of ONE system, with the connection matrices
 * conn[i][k] expressing the origin solutions f_i (i = 0,1 for the exponents
 * 0, 1/2) in the local basis at that point (k = 0 the exponent-0 solution,
 * k = 1 the other one).                                                       */
struct SysBases {
    WaveODE ode;
    Poly f1o, f2o, h0, hR, u0p, ump, v0m, vmm;
    Cmplx twist[2][2], plus[2][2], minus[2][2];
    /* The origin IS the reference basis, so its connection matrix is the
       identity; carrying it explicitly lets the norm integrator treat w = 0
       with the same localSector machinery as the other singular points.   */
    Cmplx originConn[2][2];
    Cmplx rhoOrig, rhoTw, rhoPl, rhoMi;   // second exponents, see WaveODE

    /* Origin solutions (f1, f2) with values and first derivatives at wm.  The
     * origin disk has radius R0 = min(tan phi, 1); when wm lies beyond the
     * safe fraction 0.45 R0 of it (small twist), the pair is first evaluated
     * on the ray at 0.45 R0 and then continued outward by chained ordinary
     * Taylor charts, which keeps the branch of the exponent-rhoOrig solution
     * continuous along the ray.                                              */
    std::array<SeriesVal,2> originVals(const Cmplx& wm, int N) const {
        Cmplx zero(Real(0),Real(0));
        Real R0 = cabs(ode.wphi()); if (R0 > Real(1)) R0 = Real(1);
        Real rm = cabs(wm);
        if (rm <= R0 * Real("0.45")) {
            return { seriesEval(f1o, zero, wm), seriesEval(f2o, rhoOrig, wm) };
        }
        Cmplx ws = wm * Cmplx(R0 * Real("0.45") / rm, Real(0));
        std::array<SeriesVal,2> st = { seriesEval(f1o, zero, ws),
                                       seriesEval(f2o, rhoOrig, ws) };
        return transportPair(ode, st, ws, wm, N);
    }

    /* match f1,f2 against the local pair {SA,rhoA},{SB,rhoB} centred at w0,
       using values and first derivatives at the matching point wm            */
    void matchAt(const Poly& SA, const Cmplx& rhoA, const Poly& SB, const Cmplx& rhoB,
                 const Cmplx& w0, const Cmplx& wm, int N, Cmplx out[2][2]) const {
        SeriesVal A = seriesEval(SA, rhoA, wm - w0);
        SeriesVal B = seriesEval(SB, rhoB, wm - w0);
        auto F = originVals(wm, N);
        for (int i = 0; i < 2; ++i) {
            auto s = solve2x2(A.f, B.f, A.fp, B.fp, F[i].f, F[i].fp);
            out[i][0] = s[0]; out[i][1] = s[1];
        }
    }

    void build(const Cmplx& hIn, const Cmplx& s1In, const Cmplx& s2In,
               const Cmplx& th1In, const Cmplx& th2In,
               const Cmplx& phiIn, const Cmplx& a0In, int N) {
        ode.build(hIn, s1In, s2In, th1In, th2In, phiIn, a0In);
        Cmplx wp = ode.wphi();
        Cmplx zero(Real(0),Real(0)), half(0.5), mhalf(-0.5);
        rhoOrig = ode.rhoOrigin();
        originConn[0][0] = Cmplx(Real(1),Real(0)); originConn[0][1] = Cmplx(Real(0),Real(0));
        originConn[1][0] = Cmplx(Real(0),Real(0)); originConn[1][1] = Cmplx(Real(1),Real(0));
        rhoTw   = ode.rhoTwist();
        rhoPl   = ode.rhoPlus();
        rhoMi   = ode.rhoMinus();

        f1o = frobeniusAt(ode, Cmplx(0.0),  zero,    N);
        f2o = frobeniusAt(ode, Cmplx(0.0),  rhoOrig, N);
        h0  = frobeniusAt(ode, wp,          zero,    N);
        hR  = frobeniusAt(ode, wp,          rhoTw,   N);
        u0p = frobeniusAt(ode, Cmplx(1.0),  zero,    N);
        ump = frobeniusAt(ode, Cmplx(1.0),  rhoPl,   N);
        v0m = frobeniusAt(ode, Cmplx(-1.0), zero,    N);
        vmm = frobeniusAt(ode, Cmplx(-1.0), rhoMi,   N);

        // matching points: wphi/2, +1/2, -1/2 (ratio 1/2 for the singular
        // series at their own centres; the origin side is transported there
        // when the origin disk is too small to reach them directly)
        matchAt(h0,  zero, hR,  rhoTw, wp,          wp * half, N, twist);
        matchAt(u0p, zero, ump, rhoPl, Cmplx(1.0),  half,      N, plus);
        matchAt(v0m, zero, vmm, rhoMi, Cmplx(-1.0), mhalf,     N, minus);
    }

    /* p = 0 twist, 1 -> +1, 2 -> -1, 3 -> the origin. */
    const Cmplx (*local(int p) const)[2] {
        return p == 0 ? twist : (p == 1 ? plus : (p == 2 ? minus : originConn));
    }
};

/* A Frobenius pair degenerates into a logarithmic case when the exponent
 * difference is a non-negative integer.  The solver builds no logarithmic
 * second solution, so such chain data is rejected rather than silently
 * mishandled.  (The chart at infinity is the one exception: its gap is 1 by
 * construction and the obstruction is checked numerically there.)           */
bool resonantExponent(const Cmplx& rho, const Real& tol) {
    if (mp::abs(rho.im) > tol) return false;
    Real r = rho.re;
    Real n = mp::round(r);
    return mp::abs(r - n) < tol && n >= Real(0);
}

/* ---------------- atlas -------------------------------------------------------- */

struct Chart {
    bool isInf = false;
    Cmplx center;          // ignored for isInf
    Real  radius;          // convergence radius (in z=1/w for isInf)
    Cmplx rho[2];
    Poly  coef[2];
    Cmplx conn[2][2];      // f_i = conn[i][0]*S_A + conn[i][1]*S_B
};

/* f1,f2 (+derivatives) from one chart */
std::array<SeriesVal,2> fFromChart(const Chart& ch, const Cmplx& w, const Real& tiny) {
    std::array<SeriesVal,2> out;
    if (ch.isInf) {
        Cmplx zz = Cmplx(1.0) / w;
        SeriesVal A = seriesEval(ch.coef[0], ch.rho[0], zz);
        SeriesVal B = seriesEval(ch.coef[1], ch.rho[1], zz);
        for (int i = 0; i < 2; ++i) {
            Cmplx g   = ch.conn[i][0]*A.f   + ch.conn[i][1]*B.f;
            Cmplx gp  = ch.conn[i][0]*A.fp  + ch.conn[i][1]*B.fp;
            Cmplx gpp = ch.conn[i][0]*A.fpp + ch.conn[i][1]*B.fpp;
            out[i].f   = g;
            out[i].fp  = -zz*zz*gp;
            out[i].fpp = zz*zz*zz*zz*gpp + Cmplx(2.0)*zz*zz*zz*gp;
        }
    } else {
        Cmplx s = w - ch.center;
        if (s.re == 0 && s.im == 0) s = Cmplx(tiny, Real(0));
        SeriesVal A = seriesEval(ch.coef[0], ch.rho[0], s);
        SeriesVal B = seriesEval(ch.coef[1], ch.rho[1], s);
        for (int i = 0; i < 2; ++i) {
            out[i].f   = ch.conn[i][0]*A.f   + ch.conn[i][1]*B.f;
            out[i].fp  = ch.conn[i][0]*A.fp  + ch.conn[i][1]*B.fp;
            out[i].fpp = ch.conn[i][0]*A.fpp + ch.conn[i][1]*B.fpp;
        }
    }
    return out;
}

/* Argument of the local series of a chart at w (1/w at infinity).            */
Cmplx chartArg(const Chart& ch, const Cmplx& w, const Real& tiny) {
    if (ch.isInf) return Cmplx(1.0) / w;
    Cmplx s = w - ch.center;
    if (s.re == 0 && s.im == 0) s = Cmplx(tiny, Real(0));
    return s;
}
bool chartNeedsLog(const Chart& ch) {
    return !((ch.rho[0].re == 0 && ch.rho[0].im == 0) &&
             (ch.rho[1].re == 0 && ch.rho[1].im == 0));
}

/* Value-only counterpart of fFromChart for the norm quadrature.  The series
 * argument and, when the exponents are not both zero, its complex logarithm
 * are supplied by the caller: the two systems are evaluated in charts of
 * IDENTICAL geometry (same centres, same radii -- the atlas geometry does not
 * depend on h or a0), so one argument and one logarithm serve four series.   */
std::array<Cmplx,2> fFromChartFArg(const Chart& ch, const Cmplx& arg,
                                   const Cmplx* logArg, const Real& cutoff) {
    std::array<Cmplx,2> out;
    Cmplx A = logArg ? seriesEvalFLog(ch.coef[0], ch.rho[0], arg, *logArg, cutoff)
                     : seriesEvalF(ch.coef[0], ch.rho[0], arg, cutoff);
    Cmplx B = logArg ? seriesEvalFLog(ch.coef[1], ch.rho[1], arg, *logArg, cutoff)
                     : seriesEvalF(ch.coef[1], ch.rho[1], arg, cutoff);
    for (int i = 0; i < 2; ++i) out[i] = ch.conn[i][0]*A + ch.conn[i][1]*B;
    return out;
}

std::array<Cmplx,2> fFromChartF(const Chart& ch, const Cmplx& w,
                                const Real& tiny, const Real& cutoff) {
    const Cmplx arg = chartArg(ch, w, tiny);
    if (!chartNeedsLog(ch)) return fFromChartFArg(ch, arg, nullptr, cutoff);
    const Cmplx logArg = clog(arg);
    return fFromChartFArg(ch, arg, &logArg, cutoff);
}

Real chartRatio(const Chart& ch, const Cmplx& w) {
    if (ch.isInf) {
        Real aw = cabs(w);
        if (aw < Real("1e-6")) return Real("1e6");
        return Real(1) / (aw * ch.radius);   // |z| / R_z with R_z = ch.radius... see note
    }
    return cabs(w - ch.center) / ch.radius;
}

/* The SQUARE of chartRatio.  Chart selection and the coverage tests only
 * compare ratios, and the square is monotone in the ratio, so they can avoid
 * the mpfr square root -- one per chart per node in the search below.       */
Real chartRatioSq(const Chart& ch, const Cmplx& w) {
    if (ch.isInf) {
        Real aw2 = w.re*w.re + w.im*w.im;
        if (aw2 < Real("1e-12")) return Real("1e12");
        return Real(1) / (aw2 * ch.radius * ch.radius);
    }
    Cmplx d = w - ch.center;
    return (d.re*d.re + d.im*d.im) / (ch.radius * ch.radius);
}

/* Build the full 10-chart atlas of ONE system.  The geometry (chart centres and
 * matching points) does not depend on (h, c), so calling this for the two
 * systems continues both along the same paths -- which is what makes the
 * sector products of G below the correct, single-valued ones.                 */
std::vector<Chart> buildAtlas(const SysBases& S, int N, const Real& tiny,
                              bool* infObstructionOK) {
    const WaveODE& ode = S.ode;
    Cmplx wp = ode.wphi();
    Real  R0 = cabs(wp);
    Cmplx zero(Real(0),Real(0));
    std::vector<Chart> atlas;

    auto idconn = [](Chart& ch){ ch.conn[0][0]=Cmplx(1.0); ch.conn[0][1]=Cmplx(0.0);
                                 ch.conn[1][0]=Cmplx(0.0); ch.conn[1][1]=Cmplx(1.0); };
    auto setconn = [](Chart& ch, const Cmplx m[2][2]) {
        for (int i = 0; i < 2; ++i) { ch.conn[i][0]=m[i][0]; ch.conn[i][1]=m[i][1]; } };

    // D0 (radius min(tan phi, 1): the nearest singular points are wphi and +-1)
    {
        Chart ch; ch.center = Cmplx(0.0);
        ch.radius = (R0 < Real(1)) ? R0 : Real(1);
        ch.rho[0]=zero; ch.rho[1]=S.rhoOrig; ch.coef[0]=S.f1o; ch.coef[1]=S.f2o;
        idconn(ch); atlas.push_back(ch);
    }
    // DP (wphi)
    {
        Chart ch; ch.center = wp; ch.radius = R0;
        ch.rho[0]=zero; ch.rho[1]=S.rhoTw; ch.coef[0]=S.h0; ch.coef[1]=S.hR;
        setconn(ch, S.twist); atlas.push_back(ch);
    }
    // D1, Dm1
    {
        Chart ch; ch.center = Cmplx(1.0); ch.radius = Real(1);
        ch.rho[0]=zero; ch.rho[1]=S.rhoPl; ch.coef[0]=S.u0p; ch.coef[1]=S.ump;
        setconn(ch, S.plus); atlas.push_back(ch);
    }
    {
        Chart ch; ch.center = Cmplx(-1.0); ch.radius = Real(1);
        ch.rho[0]=zero; ch.rho[1]=S.rhoMi; ch.coef[0]=S.v0m; ch.coef[1]=S.vmm;
        setconn(ch, S.minus); atlas.push_back(ch);
    }

    // helper: values of (f1, f2) taken from an existing finite chart at ptM,
    // transported through chained ordinary charts when ptM lies beyond the
    // safe fraction of that chart's convergence radius (small twist)
    auto chartValsSafe = [&](const Chart& from, const Cmplx& ptM) {
        if (chartRatio(from, ptM) <= Real("0.6"))
            return fFromChart(from, ptM, tiny);
        Cmplx ws;
        if (from.isInf) {
            ws = ptM * Cmplx(chartRatio(from, ptM) / Real("0.45"), Real(0));   // radially outward
        } else {
            Cmplx dir = ptM - from.center;
            dir = dir / Cmplx(cabs(dir), Real(0));
            ws = from.center + Cmplx(from.radius * Real("0.45"), Real(0)) * dir;
        }
        auto st = fFromChart(from, ws, tiny);
        return transportVia(ode, st, ws, ptM, N);
    };

    // helper: match an ordinary chart against an existing chart at ptM
    auto addOrdinary = [&](const Cmplx& center, const Cmplx& ptM, const Chart& from) {
        auto basis = taylorBasisAt(ode, center, N);
        Chart ch; ch.center = center;
        Real rr = cabs(center);                       // distance to 0
        Real d;
        d = cabs(center - Cmplx(1.0));  if (d < rr) rr = d;
        d = cabs(center + Cmplx(1.0));  if (d < rr) rr = d;
        d = cabs(center - wp);          if (d < rr) rr = d;
        ch.radius = rr;
        ch.rho[0]=zero; ch.rho[1]=zero;
        ch.coef[0]=basis[0]; ch.coef[1]=basis[1];
        auto tgt = chartValsSafe(from, ptM);
        Cmplx s = ptM - center;
        SeriesVal A = seriesEval(basis[0], zero, s);
        SeriesVal B = seriesEval(basis[1], zero, s);
        for (int i = 0; i < 2; ++i) {
            auto so = solve2x2(A.f, B.f, A.fp, B.fp, tgt[i].f, tgt[i].fp);
            ch.conn[i][0]=so[0]; ch.conn[i][1]=so[1];
        }
        atlas.push_back(ch);
    };

    // five gap-filling ordinary charts (same geometry as ansatz3.wb / ansatzS.wb)
    addOrdinary(Cmplx(Real(0),   Real("-0.9")), Cmplx(Real(0),    Real("-0.45")), atlas[0]); // Dlow  from D0
    addOrdinary(Cmplx(Real("0.9"),Real("-0.9")), Cmplx(Real("0.75"),Real("-0.45")), atlas[2]); // DlowR from D1
    addOrdinary(Cmplx(Real("-0.9"),Real("-0.9")), Cmplx(Real("-0.75"),Real("-0.45")), atlas[3]); // DlowL from Dm1
    addOrdinary(Cmplx(Real("0.9"),Real("1.1")), Cmplx(Real("0.8"), Real("0.55")), atlas[2]);  // DupR  from D1
    addOrdinary(Cmplx(Real("-0.9"),Real("1.1")), Cmplx(Real("-0.8"),Real("0.55")), atlas[3]); // DupL  from Dm1

    // Dinf: z = 1/w, exponents {h+s1+s2, h+s1+s2+1}, resonance at order 1.
    {
        Poly P = reversePoly(ode.B2);                      // z^4 B2(1/z)
        Poly R1r = reversePoly(ode.B1);                    // z^3 B1(1/z)
        Poly Q(P.size(), Cmplx(Real(0),Real(0)));
        for (size_t k = 0; k < Q.size(); ++k) Q[k] = Cmplx(2.0)*pc(P,(int)k) - pc(R1r,(int)k);
        Poly R = reversePoly(ode.B0);                      // z^2 B0(1/z)
        Cmplx rhoA = ode.rhoInf();                         // resonant (gap 1)
        Cmplx rhoB = ode.rhoInf() + Cmplx(1.0);
        bool okA = true;
        Poly ZA = frobeniusReg(P, Q, R, rhoA, N, 1, mp::pow(Real(10), -5) , &okA);
        Poly ZB = frobeniusReg(P, Q, R, rhoB, N, -1, Real(0), nullptr);
        if (infObstructionOK) *infObstructionOK = okA;
        // convergence radius in z = 1/w: the nearest singular points are +-1 (|z| = 1)
        // and the twist points +-i tan(phi) (|z| = 1/tan phi); for tan phi > 1 the
        // latter win (bug fixed Sep 4 2026: radius 1 was used for every twist)
        Chart ch; ch.isInf = true; ch.radius = (R0 > Real(1)) ? Real(1) / R0 : Real(1);
        ch.rho[0]=rhoA; ch.rho[1]=rhoB; ch.coef[0]=ZA; ch.coef[1]=ZB;
        // match against DP at w = 1.5 i  (g = f, g' = -w^2 f'); the DP values
        // are transported there when tan phi is small
        Cmplx ptM(Real(0), Real("1.5") * ((R0 > Real(1)) ? R0 : Real(1)));
        auto tgt = chartValsSafe(atlas[1], ptM);
        Cmplx zz = Cmplx(1.0)/ptM;
        SeriesVal A = seriesEval(ZA, rhoA, zz);
        SeriesVal B = seriesEval(ZB, rhoB, zz);
        for (int i = 0; i < 2; ++i) {
            Cmplx gp = -(ptM*ptM) * tgt[i].fp;
            auto so = solve2x2(A.f, B.f, A.fp, B.fp, tgt[i].f, gp);
            ch.conn[i][0]=so[0]; ch.conn[i][1]=so[1];
        }
        atlas.push_back(ch);
    }
    /* Magnitude tables for the value-only quadrature sums (serial phase). */
    for (Chart& c : atlas) { prepareSeries(c.coef[0]); prepareSeries(c.coef[1]); }
    return atlas;
}

/* index of the chart with the smallest convergence ratio; both systems are
 * evaluated in the SAME chart so that their local branches agree             */
int bestChartIndex(const std::vector<Chart>& atlas, const Cmplx& w) {
    int best = 0;
    Real bestR = chartRatioSq(atlas[0], w);
    for (int k = 1; k < (int)atlas.size(); ++k) {
        Real rk = chartRatioSq(atlas[k], w);
        if (rk < bestR) { bestR = rk; best = k; }
    }
    return best;
}

std::array<SeriesVal,2> fAtlas(const std::vector<Chart>& atlas, const Cmplx& w, const Real& tiny) {
    return fFromChart(atlas[bestChartIndex(atlas, w)], w, tiny);
}

/* Evaluate BOTH systems at w in the SAME chart (same local branches).  When
 * even the best chart only reaches w at ratio > 0.8 (possible at small twist,
 * where the fixed chart geometry leaves gaps), both systems are transported
 * from a safe point of that chart along the same path.                        */
void evalBothSystems(const WaveODE& odeH, const WaveODE& odeA,
                     const std::vector<Chart>& atlasH, const std::vector<Chart>& atlasA,
                     const Cmplx& w, const Real& tiny, int N,
                     std::array<SeriesVal,2>& fv, std::array<SeriesVal,2>& gv) {
    int idx = bestChartIndex(atlasH, w);
    const Chart& chH = atlasH[idx];
    if (chartRatio(chH, w) <= Real("0.8")) {
        fv = fFromChart(chH, w, tiny);
        gv = fFromChart(atlasA[idx], w, tiny);
        return;
    }
    Cmplx ws;
    if (chH.isInf) {
        ws = w * Cmplx(chartRatio(chH, w) / Real("0.45"), Real(0));            // radially outward
    } else {
        Cmplx dir = w - chH.center; dir = dir / Cmplx(cabs(dir), Real(0));
        ws = chH.center + Cmplx(chH.radius * Real("0.45"), Real(0)) * dir;
    }
    fv = transportVia(odeH, fFromChart(chH, ws, tiny),         ws, w, N);
    gv = transportVia(odeA, fFromChart(atlasA[idx], ws, tiny), ws, w, N);
}

/* ---------------- single-valuedness data --------------------------------------- */

/* E[p][q]: p = 0 twist, 1 = +1, 2 = -1;  q = 0 is (k,l) = (0,1), q = 1 is (1,0). */
struct ConnData {
    Cmplx r;
    Cmplx E[3][2];
    Real  relE[3][2];
};

struct WaveSolver {
    SysBases hol, anti;
    bool sameSystems = false;
    int  N = 0;
    Real tiny;       // exact-center nudge

    /* Conjugation lemma (verified symbolically in ansatzTheta.wb for general
     * chain data): conjugating the dotted equation on wdot = conj(w) returns
     * the standard equation with hDot, the same site spins,
     * a0Hat = conj(a0Dot) AND thetaHat_a = -conj(theta_a).  The sign on theta
     * is not optional -- no other identification works.                      */
    void init(const Cmplx& h, const Cmplx& hDot,
              const Cmplx& s1, const Cmplx& s2,
              const Cmplx& th1, const Cmplx& th2, const Cmplx& phi,
              const Cmplx& a0, const Cmplx& a0Dot, int nmax, int Ndig) {
        N = nmax;
        tiny = mp::pow(Real(10), -(Ndig > 10 ? Ndig - 5 : 5));
        Cmplx a0Hat = conj(a0Dot);
        Cmplx th1Hat = -conj(th1), th2Hat = -conj(th2);
        hol.build(h, s1, s2, th1, th2, phi, a0, N);
        sameSystems = (cabs(h - hDot) == 0) && (cabs(a0 - a0Hat) == 0)
                   && (cabs(th1 - th1Hat) == 0) && (cabs(th2 - th2Hat) == 0);
        if (sameSystems) anti = hol;                 // one system suffices
        else             anti.build(hDot, s1, s2, th1Hat, th2Hat, phi, a0Hat, N);
    }

    ConnData connections() const {
        ConnData cd;
        const Cmplx (*Xt)[2] = hol.local(0);
        const Cmplx (*Yt)[2] = anti.local(0);
        cd.r = -(Xt[0][0] * conj(Yt[0][1])) / (Xt[1][0] * conj(Yt[1][1]));
        for (int p = 0; p < 3; ++p) {
            const Cmplx (*X)[2] = hol.local(p);
            const Cmplx (*Y)[2] = anti.local(p);
            for (int q = 0; q < 2; ++q) {
                int k = (q == 0) ? 0 : 1;
                int l = (q == 0) ? 1 : 0;
                Cmplx t1 = X[0][k] * conj(Y[0][l]);
                Cmplx t2 = cd.r * (X[1][k] * conj(Y[1][l]));
                cd.E[p][q] = t1 + t2;
                Real nrm = cabs(t1) + cabs(t2);
                cd.relE[p][q] = (nrm == 0) ? Real(0) : cabs(cd.E[p][q]) / nrm;
            }
        }
        return cd;
    }

    /* the five relative residuals left once r has absorbed E_twist_01, as a real
       vector of length 10 (all real parts, then all imaginary parts)          */
    std::vector<Real> residualVector() const {
        ConnData cd = connections();
        std::vector<Real> re, im;
        auto push = [&](int p, int q) {
            const Cmplx (*X)[2] = hol.local(p);
            const Cmplx (*Y)[2] = anti.local(p);
            int k = (q == 0) ? 0 : 1, l = (q == 0) ? 1 : 0;
            Real nrm = cabs(X[0][k] * conj(Y[0][l]))
                     + cabs(cd.r * (X[1][k] * conj(Y[1][l])));
            if (nrm == 0) nrm = Real(1);
            re.push_back(cd.E[p][q].re / nrm);
            im.push_back(cd.E[p][q].im / nrm);
        };
        push(0,1); push(1,0); push(1,1); push(2,0); push(2,1);
        std::vector<Real> out;
        out.insert(out.end(), re.begin(), re.end());
        out.insert(out.end(), im.begin(), im.end());
        return out;
    }
};

static Real vecNorm(const std::vector<Real>& v) {
    Real s(0);
    for (const auto& x : v) s += x * x;
    return mp::sqrt(s);
}

/* dense n x n solve with partial pivoting (n <= 4 here) */
static bool solveSmall(std::vector<std::vector<Real>> A, std::vector<Real> b,
                       std::vector<Real>& x) {
    int n = (int)b.size();
    x.assign(n, Real(0));
    for (int k = 0; k < n; ++k) {
        int piv = k;
        for (int i = k + 1; i < n; ++i)
            if (mp::abs(A[i][k]) > mp::abs(A[piv][k])) piv = i;
        if (A[piv][k] == 0) return false;
        std::swap(A[k], A[piv]); std::swap(b[k], b[piv]);
        for (int i = k + 1; i < n; ++i) {
            Real f = A[i][k] / A[k][k];
            for (int j = k; j < n; ++j) A[i][j] -= f * A[k][j];
            b[i] -= f * b[k];
        }
    }
    for (int i = n - 1; i >= 0; --i) {
        Real s = b[i];
        for (int j = i + 1; j < n; ++j) s -= A[i][j] * x[j];
        x[i] = s / A[i][i];
    }
    return true;
}

/* ---------------- norm quadrature -------------------------------------------- */

struct WaveRuntime {
    /* Series-tail cutoff exponent, when the caller wants one tighter than the
       default of ten digits past the requested output precision (mode 5). */
    long seriesDigitsOverride = 0;
    WaveSolver solver;
    ConnData connection;
    std::vector<Chart> atlasH, atlasA;
    Real seriesCutoff;          // early-termination threshold for value-only sums

    void init(const Cmplx& h, const Cmplx& hDot,
              const Cmplx& s1, const Cmplx& s2,
              const Cmplx& th1, const Cmplx& th2, const Cmplx& phi,
              const Cmplx& a0, const Cmplx& a0Dot, int maxN, int digits) {
        solver.init(h, hDot, s1, s2, th1, th2, phi, a0, a0Dot, maxN, digits);
        connection = solver.connections();
        /* Relative size below which a series tail is dropped.  The default
           (10 digits past the requested output precision) is far stricter
           than the quadrature error; WAVEFUN_SERIES_DIGITS=d relaxes it to
           10^-d and cuts the term count of every node evaluation roughly in
           proportion to d.                                                 */
        long cutoffDigits = digits + 10;
        if (seriesDigitsOverride > 0) cutoffDigits = seriesDigitsOverride;
        if (const char* env = std::getenv("WAVEFUN_SERIES_DIGITS")) {
            long requested = std::atol(env);
            if (requested >= 8 && requested <= 4000) cutoffDigits = requested;
        }
        seriesCutoff = mp::pow(Real(10), -cutoffDigits);
        bool infinityOK = true, infinityDotOK = true;
        atlasH = buildAtlas(solver.hol, maxN, solver.tiny, &infinityOK);
        atlasA = solver.sameSystems ? atlasH
                                    : buildAtlas(solver.anti, maxN, solver.tiny, &infinityDotOK);
        /* The Duffy patches evaluate the local Frobenius series directly. */
        SysBases* sys[2] = { &solver.hol, &solver.anti };
        for (int k = 0; k < (solver.sameSystems ? 1 : 2); ++k) {
            prepareSeries(sys[k]->h0);  prepareSeries(sys[k]->hR);
            prepareSeries(sys[k]->u0p); prepareSeries(sys[k]->ump);
            prepareSeries(sys[k]->v0m); prepareSeries(sys[k]->vmm);
        }
        if (!infinityOK || !infinityDotOK)
            std::cerr << "wavefun_solver: WARNING nonzero log obstruction at infinity\n";
    }

    void bases(const Cmplx& w, std::array<SeriesVal,2>& f,
               std::array<SeriesVal,2>& g) const {
        evalBothSystems(solver.hol.ode, solver.anti.ode, atlasH, atlasA,
                        w, solver.tiny, solver.N, f, g);
    }

    /* ---- dynamically grown ordinary-chart cover (norm quadrature) ----------
       Quadrature nodes cluster in boxes; instead of re-running the chained
       transport for every node beyond the fixed atlas (the dominant cost at
       small twist), a fresh ordinary chart pair is built ONCE per uncovered
       region and every nearby node is then a plain series evaluation.  Both
       systems are matched along the SAME path, so they keep identical local
       branches; on shell the bilinear G is single-valued, hence independent
       of the path used to reach the chart.                                    */
    static Real coverRatio() { return Real("0.6"); }
    static Real coverRatioSq() { return Real("0.36"); }

    /* Acceptance ratio for the VALUE-ONLY quadrature path.  A point beyond it
       falls back to chained-chart transport, which costs one Taylor basis per
       step; in the pair overlap 3.6% of the nodes were taking that path and
       it dominated the run.  Raising the ratio trades a longer local series
       for far fewer fallbacks: the truncation error at ratio q with maxN
       terms is q^maxN, i.e. 1e-15 at q = 0.8 and maxN = 160, which is far
       below any quadrature error, while at the matching stage (where
       derivatives and connection coefficients are built) the conservative
       0.6 is kept.  Mode 4 leaves this at the default, so its results are
       unchanged.                                                            */
    Real valueCoverRatioSq = Real("0.36");

    int findChart(const Cmplx& w, int hint) const {
        if (hint >= 0 && hint < (int)atlasH.size()) {
            const Chart& ch = atlasH[hint];
            if (chartRatioSq(ch, w) <= valueCoverRatioSq) return hint;
        }
        int idx = bestChartIndex(atlasH, w);
        const Chart& ch = atlasH[idx];
        if (chartRatioSq(ch, w) <= valueCoverRatioSq) return idx;
        return -1;
    }

    void ensureCover(const Cmplx& w, int& hint) {
        int idx = findChart(w, hint);
        if (idx >= 0) { hint = idx; return; }
        if (atlasH.size() > 5000) { hint = -1; return; }   // fallback guard
        idx = bestChartIndex(atlasH, w);
        const Chart& fromH = atlasH[idx];
        const Chart& fromA = atlasA[idx];
        std::array<SeriesVal,2> stH, stA;
        if (chartRatio(fromH, w) <= Real("0.6")) {
            stH = fFromChart(fromH, w, solver.tiny);
            stA = fFromChart(fromA, w, solver.tiny);
        } else {
            Cmplx ws;
            if (fromH.isInf) {
                ws = w * Cmplx(chartRatio(fromH, w) / Real("0.45"), Real(0));   // radially outward
            } else {
                Cmplx dir = w - fromH.center;
                dir = dir / Cmplx(cabs(dir), Real(0));
                ws = fromH.center + Cmplx(fromH.radius * Real("0.45"), Real(0)) * dir;
            }
            stH = transportVia(solver.hol.ode,  fFromChart(fromH, ws, solver.tiny), ws, w, solver.N);
            stA = transportVia(solver.anti.ode, fFromChart(fromA, ws, solver.tiny), ws, w, solver.N);
        }
        const Cmplx zero(Real(0),Real(0));
        Chart chH; chH.center = w;
        chH.radius = distToSingular(solver.hol.ode, w);
        chH.rho[0] = zero; chH.rho[1] = zero;
        auto basH = taylorBasisAt(solver.hol.ode, w, solver.N);
        chH.coef[0] = basH[0]; chH.coef[1] = basH[1];
        for (int i = 0; i < 2; ++i) { chH.conn[i][0] = stH[i].f; chH.conn[i][1] = stH[i].fp; }
        Chart chA; chA.center = w;
        chA.radius = distToSingular(solver.anti.ode, w);
        chA.rho[0] = zero; chA.rho[1] = zero;
        auto basA = taylorBasisAt(solver.anti.ode, w, solver.N);
        chA.coef[0] = basA[0]; chA.coef[1] = basA[1];
        for (int i = 0; i < 2; ++i) { chA.conn[i][0] = stA[i].f; chA.conn[i][1] = stA[i].fp; }
        prepareSeries(chH.coef[0]); prepareSeries(chH.coef[1]);
        prepareSeries(chA.coef[0]); prepareSeries(chA.coef[1]);
        atlasH.push_back(std::move(chH)); atlasA.push_back(std::move(chA));
        hint = (int)atlasH.size() - 1;
    }

    /* Counters for the chart-cover hit rate (diagnostic only).             */
    static std::atomic<long>& coverHits()   { static std::atomic<long> n{0}; return n; }
    static std::atomic<long>& coverMisses() { static std::atomic<long> n{0}; return n; }

    /* Value-only evaluation of both bases from the (warmed) chart cover.      */
    void basesValues(const Cmplx& w, std::array<Cmplx,2>& f,
                     std::array<Cmplx,2>& g, int& hint) const {
        int idx = findChart(w, hint);
        static const bool report = std::getenv("WAVEFUN_MESH_REPORT") != nullptr;
        if (report) { if (idx >= 0) coverHits()++; else coverMisses()++; }
        if (idx >= 0) {
            hint = idx;
            const Chart& chH = atlasH[idx];
            const Chart& chA = atlasA[idx];
            const Cmplx arg = chartArg(chH, w, solver.tiny);
            if (!chartNeedsLog(chH) && !chartNeedsLog(chA)) {
                f = fFromChartFArg(chH, arg, nullptr, seriesCutoff);
                g = fFromChartFArg(chA, arg, nullptr, seriesCutoff);
            } else {
                const Cmplx logArg = clog(arg);
                f = fFromChartFArg(chH, arg, &logArg, seriesCutoff);
                g = fFromChartFArg(chA, arg, &logArg, seriesCutoff);
            }
            return;
        }
        std::array<SeriesVal,2> fv, gv;      // cold fallback: full transport
        evalBothSystems(solver.hol.ode, solver.anti.ode, atlasH, atlasA,
                        w, solver.tiny, solver.N, fv, gv);
        f = {fv[0].f, fv[1].f}; g = {gv[0].f, gv[1].f};
    }

    Cmplx globalValueF(const std::array<Cmplx,2>& f,
                       const std::array<Cmplx,2>& g) const {
        return f[0] * conj(g[0]) + connection.r * (f[1] * conj(g[1]));
    }

    Cmplx globalValue(const std::array<SeriesVal,2>& f,
                      const std::array<SeriesVal,2>& g) const {
        return f[0].f * conj(g[0].f) + connection.r * (f[1].f * conj(g[1].f));
    }

    static SeriesVal localBasisValue(const SysBases& system, int point,
                                     int sector, const Cmplx& w) {
        const Cmplx zero(Real(0),Real(0));
        if (point == 0) {
            const Cmplx center = system.ode.wphi();
            return sector == 0 ? seriesEval(system.h0,zero,w-center)
                               : seriesEval(system.hR,system.rhoTw,w-center);
        }
        if (point == 1) {
            const Cmplx center(Real(1),Real(0));
            return sector == 0 ? seriesEval(system.u0p,zero,w-center)
                               : seriesEval(system.ump,system.rhoPl,w-center);
        }
        const Cmplx center(Real(-1),Real(0));
        return sector == 0 ? seriesEval(system.v0m,zero,w-center)
                           : seriesEval(system.vmm,system.rhoMi,w-center);
    }

    /* Which stored Frobenius series a (point, sector) selects, together with
       its exponent and centre.  point = 0, 1, 2 is twist, +1, -1.           */
    struct LocalRef { const Poly* series; Cmplx rho; Cmplx center; };
    static LocalRef localRef(const SysBases& system, int point, int sector) {
        const Cmplx zero(Real(0),Real(0));
        if (point == 3) {                       // the origin, w = 0
            return sector == 0 ? LocalRef{&system.f1o, zero, zero}
                               : LocalRef{&system.f2o, system.rhoOrig, zero};
        }
        if (point == 0) {
            const Cmplx center = system.ode.wphi();
            return sector == 0 ? LocalRef{&system.h0, zero, center}
                               : LocalRef{&system.hR, system.rhoTw, center};
        }
        if (point == 1) {
            const Cmplx center(Real(1),Real(0));
            return sector == 0 ? LocalRef{&system.u0p, zero, center}
                               : LocalRef{&system.ump, system.rhoPl, center};
        }
        const Cmplx center(Real(-1),Real(0));
        return sector == 0 ? LocalRef{&system.v0m, zero, center}
                           : LocalRef{&system.vmm, system.rhoMi, center};
    }

    static Cmplx localBasisValueF(const SysBases& system, int point,
                                  int sector, const Cmplx& w,
                                  const Real& cutoff) {
        const LocalRef ref = localRef(system, point, sector);
        return seriesEvalF(*ref.series, ref.rho, w - ref.center, cutoff);
    }

    /* point=0,1,2 selects twist,+1,-1.  In a singular patch evaluate the
       stored Frobenius polynomial directly: fractional power times series
       sum, with no global atlas transport or 2x2 reconstruction.  Valid ONLY
       within the convergence disc of the local series; the norm mesh below
       guarantees that by capping every singular patch at a fraction of the
       local convergence radius.                                             */
    Cmplx localSector(const Cmplx& w, int point, int sector) const {
        const Cmplx (*X)[2] = solver.hol.local(point);
        const Cmplx (*Y)[2] = solver.anti.local(point);
        /* Both systems have the same singular points, so the two series share
           one argument and one logarithm.                                    */
        const LocalRef refF = localRef(solver.hol,  point, sector);
        const LocalRef refG = localRef(solver.anti, point, sector);
        const Cmplx arg = w - refF.center;
        Cmplx localF, localG;
        const bool needLog = !(refF.rho.re == 0 && refF.rho.im == 0 &&
                               refG.rho.re == 0 && refG.rho.im == 0);
        if (needLog) {
            const Cmplx logArg = clog(arg);
            localF = seriesEvalFLog(*refF.series, refF.rho, arg, logArg, seriesCutoff);
            localG = seriesEvalFLog(*refG.series, refG.rho, arg, logArg, seriesCutoff);
        } else {
            localF = seriesEvalF(*refF.series, refF.rho, arg, seriesCutoff);
            localG = seriesEvalF(*refG.series, refG.rho, arg, seriesCutoff);
        }
        const Cmplx coefficient = X[0][sector] * conj(Y[0][sector]) +
            connection.r * (X[1][sector] * conj(Y[1][sector]));
        return coefficient * localF * conj(localG);
    }
};

enum class NormTaskKind { Full, OrdinarySector, ShadowSector, BothSectors };

struct NormTask {
    std::vector<normquad::PolarNode<Real>> nodes;
    /* Non-empty only for a Duffy patch with a complex radial power; it then
       replaces node.weight one for one.  See SectorSpec::power.           */
    std::vector<Cmplx> complexWeights;
    /* Cartesian positions of the nodes, filled once (in parallel) after the
       mesh is built: r cos(theta) and r sin(theta) are two mpfr
       transcendentals each and were previously recomputed in every pass over
       the nodes -- the cover warm-up and each of the two embedded runs.      */
    std::vector<Cmplx> points;
    NormTaskKind kind = NormTaskKind::Full;
    int connectionA = -1, connectionShadow = -1;
    int sectorA = -1, sectorShadow = -1;
};

struct PolarRectangle { Real r0, r1, t0, t1; };
/* BothTwist exists only in the ordered bracket (mode 7): there the ordinary
   and shadow states are evaluated at the same argument, so their twist
   punctures sit on top of each other at w_phi and one patch has to resolve
   the 2 x 2 product of the two Frobenius sector pairs.                     */
enum class SingularKind { PlusOne, MinusOne, OrdinaryTwist, ShadowTwist, BothTwist };
struct NormSingularity {
    SingularKind kind;
    std::array<Real,2> parameter;
};
struct SectorSpec {
    NormTaskKind kind;
    int connectionA, connectionShadow, sectorA, sectorShadow;
    /* Radial power of the sector, COMPLEX in general (Sep 5 2026).  The
       diagonal pairing localF*conj(localG) behaves as
       (w-w0)^rhoF conj((w-w0)^rhoG) = r^(rhoF + conj(rhoG)) e^{i theta (rhoF -
       conj(rhoG))}; single-valuedness kills the angular exponent, but the
       RADIAL one keeps an imaginary part whenever rhoF != conj(rhoG).  At the
       origin and the twist point rho = 1 - s1 - s2 -+ i(theta1-theta2), and
       the hatted system carries thetaHat = -conj(theta), so for a chain with
       REAL inhomogeneities the radial power is 1 - 2 i theta12: the integrand
       is r^1 cos(2 theta12 log r), a logarithmic oscillation.  Keeping only
       Re(power) -- as this code did until now -- leaves that oscillation to
       be resolved by the polynomial part of the Gauss-Jacobi rule, which is
       why raising the order stopped paying off on real-theta chains while it
       worked fine on imaginary-theta ones (where the power is real).       */
    Cmplx power;
};

/* Interpolatory quadrature weights for the Duffy variable with a COMPLEX
   radial power.  The target is
       Int_0^1 u^(P+1) g(u) du,     g analytic,
   and the nodes are the Gauss-Jacobi nodes of the real part, which already
   cluster correctly at the corner.  The weights are the exact Lagrange
   moments
       what_i = Int_0^1 u^(P+1) L_i(u) du = sum_k c_ik / (P + 2 + k),
   so the rule is exact for u^(P+1) times any polynomial of degree < n.  For
   real P these are the Gauss-Jacobi weights themselves (the Gauss weights
   ARE the interpolatory weights at the Gauss nodes), so nothing changes on
   the chains that were already fine -- and the caller only takes this path
   when Im(P) != 0, which keeps those runs bit-for-bit identical.          */
struct MomentRule {
    std::vector<Real>  nodes;
    std::vector<Cmplx> weights;   // already include u^{-P}
};

static MomentRule momentRuleComplex(int order, const Cmplx& P) {
    /* For Re(P)>-2 use the natural Gauss--Jacobi nodes.  Outside the
       absolutely convergent strip those nodes do not exist, but the
       interpolatory moment formula below is itself the meromorphic
       continuation in P.  Legendre nodes then provide a stable, neutral
       interpolation grid for the Hadamard finite part. */
    const auto gauss = P.re > Real(-2)
        ? normquad::gaussJacobi01<Real>(order, P.re + Real(1), Real(0))
        : normquad::gaussLegendre01<Real>(order);
    const std::size_t n = gauss.nodes.size();
    MomentRule out;
    out.nodes = gauss.nodes;
    out.weights.resize(n);
    /* moments m_k = Int_0^1 u^(P+1+k) du = 1/(P+2+k) */
    std::vector<Cmplx> m(n);
    for (std::size_t k = 0; k < n; ++k)
        {
            const Cmplx denominator = P + Cmplx(Real(2) + Real((double)k), Real(0));
            if (cabs(denominator) < mp::pow(Real(10),-30))
                throw std::runtime_error(
                    "wavefun_solver: local analytic continuation has a pole");
            m[k] = Cmplx(Real(1),Real(0)) / denominator;
        }
    /* Lagrange basis coefficients, built by synthetic division of the full
       node polynomial; monomial basis is fine here because n is small and the
       working precision is tens of digits.                                 */
    std::vector<Real> full(n + 1, Real(0));      // prod_j (u - u_j)
    full[0] = Real(1);
    std::size_t deg = 0;
    for (std::size_t j = 0; j < n; ++j) {
        for (std::size_t k = deg + 1; k-- > 0; ) {
            full[k + 1] += full[k];
            full[k] *= -gauss.nodes[j];
        }
        ++deg;
    }
    std::vector<Real> quot(n, Real(0));
    for (std::size_t i = 0; i < n; ++i) {
        /* quot = full / (u - u_i) by synthetic division (descending) */
        Real carry(0);
        for (std::size_t k = n; k-- > 0; ) {
            carry = full[k + 1] + carry * gauss.nodes[i];
            quot[k] = carry;
        }
        Real denom(1);
        for (std::size_t j = 0; j < n; ++j)
            if (j != i) denom *= (gauss.nodes[i] - gauss.nodes[j]);
        Cmplx w(Real(0), Real(0));
        for (std::size_t k = 0; k < n; ++k)
            w = w + Cmplx(quot[k] / denom, Real(0)) * m[k];
        /* the caller hands the rule F(u) = u^P g(u), not g, so strip u^P */
        out.weights[i] = w * cpow(Cmplx(gauss.nodes[i], Real(0)), -P);
    }
    return out;
}

static std::array<std::array<Real,2>,4> rectangleCorners(const PolarRectangle& box) {
    return {{{box.r0,box.t0}, {box.r1,box.t0},
             {box.r1,box.t1}, {box.r0,box.t1}}};
}

static std::vector<int> cornerHits(const PolarRectangle& box,
                                   const std::vector<NormSingularity>& singularities,
                                   const Real& tolerance) {
    const auto corners = rectangleCorners(box);
    std::vector<int> hits;
    for (int k = 0; k < (int)singularities.size(); ++k) {
        bool hit = false;
        for (const auto& corner : corners) {
            const Real dr = corner[0] - singularities[k].parameter[0];
            const Real dt = corner[1] - singularities[k].parameter[1];
            if (mp::sqrt(dr*dr + dt*dt) < tolerance) { hit = true; break; }
        }
        if (hit) hits.push_back(k);
    }
    return hits;
}

static NormTask regularPolarTask(const PolarRectangle& box,
                                 const normquad::Rule1D<Real>& unitRule) {
    const auto radial = normquad::mapRule(unitRule, box.r0, box.r1);
    const auto angular = normquad::mapRule(unitRule, box.t0, box.t1);
    NormTask task;
    task.nodes.reserve(radial.nodes.size() * angular.nodes.size());
    for (std::size_t i = 0; i < radial.nodes.size(); ++i)
        for (std::size_t j = 0; j < angular.nodes.size(); ++j)
            task.nodes.push_back({radial.nodes[i], angular.nodes[j],
                radial.weights[i] * angular.weights[j] * radial.nodes[i], Real(0)});
    return task;
}

static std::vector<PolarRectangle> splitRectangle(const PolarRectangle& box) {
    const Real rm = (box.r0 + box.r1) / Real(2);
    const Real tm = (box.t0 + box.t1) / Real(2);
    return {{box.r0,rm,box.t0,tm}, {rm,box.r1,box.t0,tm},
            {rm,box.r1,tm,box.t1}, {box.r0,rm,tm,box.t1}};
}

static std::vector<PolarRectangle> isolateCorner(const PolarRectangle& box,
                                                 const NormSingularity& singularity,
                                                 const Real& fraction) {
    Real rc, tc;
    if (mp::abs(singularity.parameter[0] - box.r0) <
        mp::abs(singularity.parameter[0] - box.r1))
        rc = box.r0 + fraction * (box.r1 - box.r0);
    else rc = box.r1 - fraction * (box.r1 - box.r0);
    if (mp::abs(singularity.parameter[1] - box.t0) <
        mp::abs(singularity.parameter[1] - box.t1))
        tc = box.t0 + fraction * (box.t1 - box.t0);
    else tc = box.t1 - fraction * (box.t1 - box.t0);
    std::vector<Real> rs{box.r0,rc,box.r1}, ts{box.t0,tc,box.t1};
    std::sort(rs.begin(),rs.end()); std::sort(ts.begin(),ts.end());
    return {{rs[0],rs[1],ts[0],ts[1]}, {rs[1],rs[2],ts[0],ts[1]},
            {rs[1],rs[2],ts[1],ts[2]}, {rs[0],rs[1],ts[1],ts[2]}};
}

static Real polarAngle(const Cmplx& w) {
    Real angle = mp::atan2(w.im,w.re);
    const Real twoPi = Real(2) * mp::acos(Real(-1));
    if (angle < 0) angle += twoPi;
    return angle;
}

static void uniqueSort(std::vector<Real>& values, const Real& tolerance) {
    std::sort(values.begin(), values.end());
    std::vector<Real> unique;
    for (const Real& value : values)
        if (unique.empty() || mp::abs(value - unique.back()) > tolerance)
            unique.push_back(value);
    values.swap(unique);
}

struct NormRunResult { Cmplx canonical; std::size_t pointCount = 0; };

/* Worker count: the machine's cores (the old fixed cap of 8 left more than
   half of a modern box idle), overridable with WAVEFUN_THREADS.             */
static unsigned normThreadCount() {
    unsigned threads = std::thread::hardware_concurrency();
    if (threads == 0) threads = 1;
    if (const char* env = std::getenv("WAVEFUN_THREADS")) {
        long requested = std::atol(env);
        if (requested >= 1 && requested <= 256) threads = (unsigned)requested;
    }
    return threads;
}

/* Dynamic parallel for.  Boost's default precision is thread-local, so every
   worker re-applies it; the body must not touch shared mutable state.       */
template <class Body>
static void parallelFor(std::size_t count, Body&& body) {
    unsigned threads = normThreadCount();
    if (count < 2 || threads <= 1) {
        for (std::size_t i = 0; i < count; ++i) body(i);
        return;
    }
    if ((std::size_t)threads > count) threads = (unsigned)count;
    std::atomic<std::size_t> next{0};
    auto worker = [&]() {
        if (g_defaultPrecision > 0)
            mp::mpfr_float::default_precision(g_defaultPrecision);
        for (;;) {
            const std::size_t i = next.fetch_add(1);
            if (i >= count) break;
            body(i);
        }
    };
    std::vector<std::thread> pool;
    pool.reserve(threads);
    for (unsigned t = 0; t < threads; ++t) pool.emplace_back(worker);
    for (auto& th : pool) th.join();
}

class NormIntegrator {
    WaveRuntime& ordinary_;
    WaveRuntime& shadow_;
    /* false: legacy companion bracket <Psi|Psi> (mode 4).  The radial
       inversion inside the bracket sends w -> -w, so the shadow is evaluated
       at -w while the ordinary state is evaluated at +w.
       true:  ordered bracket ((Psi|Psi)) (mode 7).  The first entry is the
       state of the REVERSED chain -- the caller passes that runtime as
       `ordinary` -- evaluated after w -> -w.  Substituting w -> -w in the
       shape integral leaves (1-w^2)^h invariant and moves the evaluation of
       BOTH factors to +w, which is what this flag switches on.             */
    bool reverseFirst_;
    Cmplx hB_, hDotB_;
    int singularOrder_, bulkOrder_;
    Real patchFraction_, tolerance_;
    normquad::Rule1D<Real> singularLegendre_, bulkLegendre_;
    std::vector<NormSingularity> singularities_;
    std::vector<Cmplx> singularCart_;   // Cartesian positions of the punctures
    std::vector<Real> localRadius_;     // convergence radius of the local series
    std::vector<NormTask> tasks_;
    std::map<std::string, normquad::Rule1D<Real>> jacobiCache_;
    std::map<std::string, MomentRule> momentCache_;

    /* Mesh grading constants.  A singular patch is admitted only when its
       metric diameter is below GAMMA x the convergence radius of the local
       Frobenius series it evaluates (the old fixed patch fraction left the
       patch outside the disc for tan(phi) < patchFraction x box size, which
       is what broke the norm below phi ~ 0.15).  A regular panel is split
       while its diameter exceeds KAPPA x its distance to the nearest
       puncture, giving the geometrically graded mesh that the near-boundary
       exponents (e.g. 3 x (-2h) -> -2 as h -> 1) need for fast convergence. */
    static Real gradeGamma() { return Real("0.35"); }
    static Real gradeKappa() { return Real("1.2"); }
    static const int maxDepth_ = 64;

    static Cmplx cart(const Real& r, const Real& t) {
        return Cmplx(r * mp::cos(t), r * mp::sin(t));
    }
    static Real boxDiameter(const PolarRectangle& box) {
        Real d1 = cabs(cart(box.r1,box.t1) - cart(box.r0,box.t0));
        Real d2 = cabs(cart(box.r1,box.t0) - cart(box.r0,box.t1));
        Real d3 = Real(2) * box.r1 * mp::sin((box.t1 - box.t0) / Real(2));
        Real d = d1; if (d2 > d) d = d2; if (d3 > d) d = d3;
        return d;
    }
    Real boxDistToSingular(const PolarRectangle& box, std::size_t k) const {
        Real rs = singularities_[k].parameter[0];
        Real ts = singularities_[k].parameter[1];
        Real rc = rs < box.r0 ? box.r0 : (rs > box.r1 ? box.r1 : rs);
        Real tc = ts < box.t0 ? box.t0 : (ts > box.t1 ? box.t1 : ts);
        return cabs(cart(rc,tc) - singularCart_[k]);
    }

    const normquad::Rule1D<Real>& jacobiRule(int order, const Real& power) {
        std::string key = std::to_string(order) + "|" + power.str(25, std::ios_base::scientific);
        auto it = jacobiCache_.find(key);
        if (it != jacobiCache_.end()) return it->second;
        auto rule = normquad::gaussJacobi01(order, power + Real(1), Real(0));
        return jacobiCache_.emplace(key, std::move(rule)).first->second;
    }

    /* Same caching for the complex-power rule; keyed by order and both parts
       of the power, of which there are only a handful per run.            */
    const MomentRule& momentRule(int order, const Cmplx& power) {
        const std::string key = std::to_string(order) + "|" +
            power.re.str(25, std::ios_base::scientific) + "|" +
            power.im.str(25, std::ios_base::scientific);
        auto it = momentCache_.find(key);
        if (it != momentCache_.end()) return it->second;
        return momentCache_.emplace(key, momentRuleComplex(order, power)).first->second;
    }

    /* The point at which the shadow factor is evaluated.  See reverseFirst_. */
    Cmplx shadowArg(const Cmplx& w) const { return reverseFirst_ ? w : -w; }

    std::vector<SectorSpec> sectorSpecs(const NormSingularity& singularity) const {
        /* Radial power of a diagonal sector: rho_hol + conj(rho_anti).  Only
           its real part was used before; the imaginary part is the
           logarithmic oscillation described at SectorSpec::power and is what
           limited the accuracy on chains with real inhomogeneities.       */
        auto radial = [](const Cmplx& rhoHol, const Cmplx& rhoAnti) {
            return rhoHol + conj(rhoAnti);
        };
        const Cmplx explicitPower = hB_ + conj(hDotB_);
        const Cmplx aPlus  = radial(ordinary_.solver.hol.rhoPl, ordinary_.solver.anti.rhoPl);
        const Cmplx aMinus = radial(ordinary_.solver.hol.rhoMi, ordinary_.solver.anti.rhoMi);
        const Cmplx aTwist = radial(ordinary_.solver.hol.rhoTw, ordinary_.solver.anti.rhoTw);
        const Cmplx sPlus  = radial(shadow_.solver.hol.rhoPl,  shadow_.solver.anti.rhoPl);
        const Cmplx sMinus = radial(shadow_.solver.hol.rhoMi,  shadow_.solver.anti.rhoMi);
        const Cmplx sTwist = radial(shadow_.solver.hol.rhoTw,  shadow_.solver.anti.rhoTw);
        const Cmplx zeroP(Real(0), Real(0));
        std::vector<SectorSpec> specs;
        if (singularity.kind == SingularKind::PlusOne ||
            singularity.kind == SingularKind::MinusOne) {
            const bool plus = singularity.kind == SingularKind::PlusOne;
            const Cmplx powerA = plus ? aPlus : aMinus;
            /* Legacy bracket: the shadow sits at -w, so w = +1 sees its -1
               data and vice versa.  Ordered bracket: same argument, same
               point.  (For the physical s_a = 1/4 chain the two exponents
               coincide anyway, so this only matters off that locus.)        */
            const Cmplx powerS = reverseFirst_ ? (plus ? sPlus : sMinus)
                                               : (plus ? sMinus : sPlus);
            const int connA = plus ? 1 : 2;
            const int connS = reverseFirst_ ? connA : (plus ? 2 : 1);
            for (int ka = 0; ka < 2; ++ka)
                for (int ks = 0; ks < 2; ++ks)
                    specs.push_back({NormTaskKind::BothSectors,connA,connS,ka,ks,
                        explicitPower + (ka ? powerA : zeroP) +
                                        (ks ? powerS : zeroP)});
        } else if (singularity.kind == SingularKind::BothTwist) {
            /* Ordered bracket only: one patch, both systems local.  The
               prefactor (1-w^2)^h is regular here, so explicitPower is not
               added -- exactly as in the two single-twist branches below. */
            for (int ka = 0; ka < 2; ++ka)
                for (int ks = 0; ks < 2; ++ks)
                    specs.push_back({NormTaskKind::BothSectors,0,0,ka,ks,
                        (ka ? aTwist : zeroP) + (ks ? sTwist : zeroP)});
        } else if (singularity.kind == SingularKind::OrdinaryTwist) {
            for (int ka = 0; ka < 2; ++ka)
                specs.push_back({NormTaskKind::OrdinarySector,0,-1,ka,-1,
                                 ka ? aTwist : zeroP});
        } else {
            for (int ks = 0; ks < 2; ++ks)
                specs.push_back({NormTaskKind::ShadowSector,-1,0,-1,ks,
                                 ks ? sTwist : zeroP});
        }
        return specs;
    }

    /* ---- the origin (Sep 5 2026) -----------------------------------------
       w = 0 is a regular singular point of BOTH systems, but it is an EDGE
       r = 0 of the innermost polar band, not a corner, so the Duffy machinery
       does not apply: the right rule is a radial Gauss-Jacobi in r with the
       sector weight, times Gauss-Legendre in the angle.  With the polar
       measure the radial integrand is r^(P+1), and for a chain with real
       inhomogeneities the (ordinary regular) x (shadow singular) combination
       has P = -1 + 2 i theta12, i.e. r^(2 i theta12): a pure logarithmic
       oscillation with NO decay, which plain Gauss-Legendre panels cannot
       resolve.  When every origin power is real -- theta12 = 0, or imaginary
       theta12, where P is an integer -- the radial integrand is a smooth
       power and no patch is needed; the mesh is then left exactly as it was,
       so those chains keep their previous numbers bit for bit.            */
    std::vector<SectorSpec> originSpecs() const {
        auto radialPow = [](const Cmplx& rhoHol, const Cmplx& rhoAnti) {
            return rhoHol + conj(rhoAnti);
        };
        const Cmplx zeroP(Real(0), Real(0));
        const Cmplx aOrig = radialPow(ordinary_.solver.hol.rhoOrig, ordinary_.solver.anti.rhoOrig);
        const Cmplx sOrig = radialPow(shadow_.solver.hol.rhoOrig,  shadow_.solver.anti.rhoOrig);
        std::vector<SectorSpec> specs;
        for (int ka = 0; ka < 2; ++ka)
            for (int ks = 0; ks < 2; ++ks)
                specs.push_back({NormTaskKind::BothSectors,3,3,ka,ks,
                                 (ka ? aOrig : zeroP) + (ks ? sOrig : zeroP)});
        return specs;
    }

    /* The origin band needs an adapted rule whenever the radial integrand
       r^(P+1) fails to be analytic, i.e. unless P is an integer >= -1.  Three
       cases occur:
         theta1 == theta2 : P in {-1,0,1}  -- analytic, no patch (this is the
                            homogeneous reference chain, whose published mode-4
                            numbers therefore stay bit for bit);
         imaginary theta12: P real but FRACTIONAL, e.g. r^0.4 at theta = +-i/10
                            -- algebraic branch point, patch needed;
         real theta12     : P complex, r^(2 i theta12) -- logarithmic
                            oscillation, patch needed.
       Testing only Im(P) != 0 (as a first version of this code did) missed the
       middle case and left the imaginary-theta chains under-resolved.       */
    bool originNeedsPatch() const {
        for (const auto& spec : originSpecs()) {
            if (spec.power.im != 0) return true;
            const Real n = mp::round(spec.power.re);
            if (mp::abs(spec.power.re - n) > tolerance_) return true;
            if (n < Real(-1)) return true;
        }
        return false;
    }

    /* Radial band [0, r1] x [t0, t1].  Substituting r = r1 u,
         Int r F dr dtheta = r1^2 Int_0^1 u^(P+1) [F/(r1 u)^P] du dtheta,
       so the Jacobi/moment weights for u^(P+1) apply directly and the r1^P
       cancels; u^{-P} is folded into the node weight exactly as in the Duffy
       patches.                                                             */
    void addOriginBand(const PolarRectangle& box) {
        const Real r1 = box.r1;
        const auto theta = normquad::mapRule(bulkLegendre_, box.t0, box.t1);
        for (const auto& spec : originSpecs()) {
            std::vector<Real>  un;
            std::vector<Cmplx> uw;
            if (spec.power.im == 0 && spec.power.re > Real(-2)) {
                const auto& jr = jacobiRule(singularOrder_, spec.power.re);
                un = jr.nodes;
                uw.resize(un.size());
                for (std::size_t i = 0; i < un.size(); ++i)
                    uw[i] = Cmplx(jr.weights[i] * mp::pow(un[i], -spec.power.re), Real(0));
            } else {
                /* Meromorphic/Hadamard continuation for a complex power or
                   for a real power outside the absolutely convergent strip. */
                const MomentRule& mr = momentRule(singularOrder_, spec.power);
                un = mr.nodes; uw = mr.weights;
            }
            NormTask task;
            task.nodes.reserve(un.size() * theta.nodes.size());
            task.complexWeights.reserve(un.size() * theta.nodes.size());
            for (std::size_t i = 0; i < un.size(); ++i)
                for (std::size_t j = 0; j < theta.nodes.size(); ++j) {
                    task.nodes.push_back({r1 * un[i], theta.nodes[j], Real(0), un[i]});
                    task.complexWeights.push_back(
                        Cmplx(r1 * r1 * theta.weights[j], Real(0)) * uw[i]);
                }
            task.kind = spec.kind; task.connectionA = spec.connectionA;
            task.connectionShadow = spec.connectionShadow;
            task.sectorA = spec.sectorA; task.sectorShadow = spec.sectorShadow;
            tasks_.push_back(std::move(task));
        }
    }

    void addDuffyTriangle(const std::array<Real,2>& s,
                          const std::array<Real,2>& a,
                          const std::array<Real,2>& b,
                          const SectorSpec& spec) {
        NormTask task;
        if (spec.power.im == 0 && spec.power.re > Real(-2)) {
            /* Real power: the historical path, untouched, so every chain that
               was already converging reproduces its previous numbers exactly. */
            const auto& jacobi = jacobiRule(singularOrder_, spec.power.re);
            task.nodes = normquad::duffyTriangle(s,a,b,spec.power.re,jacobi,
                                                 singularLegendre_);
        } else {
            /* Complex power or Hadamard continuation: same Duffy geometry,
               with interpolatory weights fitted to u^(P+1). */
            /* n nodes suffice.  An interpolatory rule reaches only degree
               n-1 where Gauss-Jacobi reaches 2n-1, so doubling the count was
               tried; it moved the reference state by 1e-16, i.e. not at all,
               because once the weight carries the true complex power the
               remaining factor is analytic and n nodes already resolve it. */
            const MomentRule& rule = momentRule(singularOrder_, spec.power);
            task.nodes = normquad::duffyTriangle(s,a,b,Real(0),
                             normquad::Rule1D<Real>{rule.nodes,
                                 std::vector<Real>(rule.nodes.size(), Real(1))},
                             singularLegendre_);
            task.complexWeights.resize(task.nodes.size());
            const std::size_t nv = singularLegendre_.nodes.size();
            for (std::size_t k = 0; k < task.nodes.size(); ++k) {
                const std::size_t i = k / nv;   // duffyTriangle: u outer, v inner
                task.complexWeights[k] =
                    Cmplx(task.nodes[k].weight, Real(0)) * rule.weights[i];
            }
        }
        task.kind = spec.kind; task.connectionA = spec.connectionA;
        task.connectionShadow = spec.connectionShadow;
        task.sectorA = spec.sectorA; task.sectorShadow = spec.sectorShadow;
        tasks_.push_back(std::move(task));
    }

    void addDuffyRectangle(const PolarRectangle& box,
                           const NormSingularity& singularity) {
        const auto corners = rectangleCorners(box);
        int index = 0; Real best = Real(-1);
        for (int k = 0; k < 4; ++k) {
            const Real dr = corners[k][0] - singularity.parameter[0];
            const Real dt = corners[k][1] - singularity.parameter[1];
            const Real distance = dr*dr + dt*dt;
            if (best < 0 || distance < best) { best = distance; index = k; }
        }
        const auto& s = singularity.parameter;
        const auto& next = corners[(index+1)%4];
        const auto& opposite = corners[(index+2)%4];
        const auto& previous = corners[(index+3)%4];
        for (const auto& spec : sectorSpecs(singularity)) {
            addDuffyTriangle(s,next,opposite,spec);
            addDuffyTriangle(s,opposite,previous,spec);
        }
    }

    void addRectangle(const PolarRectangle& box, int depth = 0) {
        const auto hits = cornerHits(box,singularities_,tolerance_);
        if (hits.size() > 1) {
            if (depth >= maxDepth_)
                throw std::runtime_error("wavefun_solver: norm mesh recursion overflow (confluent punctures)");
            for (const auto& child : splitRectangle(box)) addRectangle(child, depth+1);
            return;
        }
        const Real diameter = boxDiameter(box);
        if (hits.size() == 1) {
            const NormSingularity& singularity = singularities_[hits[0]];
            /* The Duffy patch evaluates the local Frobenius series of the
               puncture; it must stay well inside their convergence disc.    */
            if (diameter <= gradeGamma() * localRadius_[hits[0]] || depth >= maxDepth_) {
                addDuffyRectangle(box, singularity);
                return;
            }
            for (const auto& child : isolateCorner(box,singularity,patchFraction_))
                addRectangle(child, depth+1);
            return;
        }
        /* Regular panel: geometric grading toward the nearby punctures.      */
        if (depth < maxDepth_) {
            Real dmin(-1);
            for (std::size_t k = 0; k < singularities_.size(); ++k) {
                Real d = boxDistToSingular(box, k);
                if (dmin < 0 || d < dmin) dmin = d;
            }
            if (dmin >= 0 && diameter > gradeKappa() * dmin) {
                for (const auto& child : splitRectangle(box)) addRectangle(child, depth+1);
                return;
            }
        }
        tasks_.push_back(regularPolarTask(box,bulkLegendre_));
    }

    Cmplx taskValue(const NormTask& task) const {
        Cmplx sum(Real(0),Real(0));
        const Cmplx one(Real(1),Real(0));
        int hintA = -1, hintS = -1;          // per-task chart locality
        for (std::size_t nodeIndex = 0; nodeIndex < task.nodes.size(); ++nodeIndex) {
            const auto& node = task.nodes[nodeIndex];
            const Cmplx& w = task.points[nodeIndex];
            const Cmplx ws = shadowArg(w);   // -w legacy, +w ordered bracket
            std::array<Cmplx,2> fa,ga,fs,gs;
            Cmplx valueA, valueS;
            switch (task.kind) {
            case NormTaskKind::Full:
                ordinary_.basesValues(w,fa,ga,hintA);
                shadow_.basesValues(ws,fs,gs,hintS);
                valueA = ordinary_.globalValueF(fa,ga);
                valueS = shadow_.globalValueF(fs,gs); break;
            case NormTaskKind::OrdinarySector:
                shadow_.basesValues(ws,fs,gs,hintS);
                valueA = ordinary_.localSector(w,task.connectionA,task.sectorA);
                valueS = shadow_.globalValueF(fs,gs); break;
            case NormTaskKind::ShadowSector:
                ordinary_.basesValues(w,fa,ga,hintA);
                valueA = ordinary_.globalValueF(fa,ga);
                valueS = shadow_.localSector(ws,task.connectionShadow,task.sectorShadow); break;
            case NormTaskKind::BothSectors:
                valueA = ordinary_.localSector(w,task.connectionA,task.sectorA);
                valueS = shadow_.localSector(ws,task.connectionShadow,task.sectorShadow); break;
            }
            /* (1 - conj(w)^2) = conj(1 - w^2), so one logarithm gives both
               powers -- except exactly on the branch cut (w real, |w| > 1),
               where conj(log z) is the wrong branch and the direct form is
               used.                                                          */
            const Cmplx zPre = one - w*w;
            Cmplx factor;
            if (zPre.im == 0 && zPre.re < 0) {
                factor = cpow(zPre,hB_) * cpow(one - conj(w)*conj(w),hDotB_);
            } else {
                const Cmplx logPre = clog(zPre);
                factor = cpowFromLog(logPre,hB_) * cpowFromLog(conj(logPre),hDotB_);
            }
            const Cmplx w0 = task.complexWeights.empty()
                ? Cmplx(node.weight,Real(0)) : task.complexWeights[nodeIndex];
            sum += w0 * factor * valueA * valueS;
        }
        return sum;
    }

    /* Serially extend the two chart covers so that every node of every task
       that needs a global basis value is inside some chart at a safe ratio.
       After this pass the atlases are read-only and the task evaluation can
       run on several threads.                                                */
    void warmCover() {
        int hintA = -1, hintS = -1;
        for (const auto& task : tasks_)
            for (const Cmplx& w : task.points) {
                switch (task.kind) {
                case NormTaskKind::Full:
                    ordinary_.ensureCover(w,hintA);
                    shadow_.ensureCover(shadowArg(w),hintS); break;
                case NormTaskKind::OrdinarySector:
                    shadow_.ensureCover(shadowArg(w),hintS); break;
                case NormTaskKind::ShadowSector:
                    ordinary_.ensureCover(w,hintA); break;
                case NormTaskKind::BothSectors: break;
                }
            }
    }

public:
    NormIntegrator(WaveRuntime& ordinary, WaveRuntime& shadow,
                   const Cmplx& hB, const Cmplx& hDotB,
                   int singularOrder, int bulkOrder,
                   const Real& patchFraction, int digits,
                   bool reverseFirst = false)
        : ordinary_(ordinary), shadow_(shadow), reverseFirst_(reverseFirst),
          hB_(hB), hDotB_(hDotB),
          singularOrder_(singularOrder), bulkOrder_(bulkOrder),
          patchFraction_(patchFraction),
          tolerance_(mp::pow(Real(10),-(digits > 20 ? digits/2 : 10))),
          singularLegendre_(normquad::gaussLegendre01<Real>(singularOrder)),
          bulkLegendre_(normquad::gaussLegendre01<Real>(bulkOrder)) {
        const Real pi = mp::acos(Real(-1)), twoPi = Real(2)*pi;
        const Cmplx wA = ordinary.solver.hol.ode.wphi();
        const Cmplx wS = shadow.solver.hol.ode.wphi();
        /* Both ODEs are singular at {0, +-1, w_phi}.  In the legacy bracket
           the shadow is read at -w, so its twist puncture appears at -w_phi
           and the two are distinct; in the ordered bracket both are read at
           +w and the twist punctures MERGE into one BothTwist patch.       */
        const Cmplx wSeen = shadowArg(wS);
        singularities_ = {
            {SingularKind::PlusOne,{Real(1),Real(0)}},
            {SingularKind::PlusOne,{Real(1),twoPi}},
            {SingularKind::MinusOne,{Real(1),pi}}};
        if (reverseFirst_)
            singularities_.push_back({SingularKind::BothTwist,{cabs(wA),polarAngle(wA)}});
        else {
            singularities_.push_back({SingularKind::OrdinaryTwist,{cabs(wA),polarAngle(wA)}});
            singularities_.push_back({SingularKind::ShadowTwist,{cabs(wSeen),polarAngle(wSeen)}});
        }
        if (cabs(wA) < tolerance_ || cabs(wS) < tolerance_)
            throw std::runtime_error(
                "wavefun_solver: twist puncture collides with the polar origin; use a confluent limit");
        for (std::size_t i=0;i<singularities_.size();++i)
            for (std::size_t j=i+1;j<singularities_.size();++j) {
                const Real dr=singularities_[i].parameter[0]-singularities_[j].parameter[0];
                const Real dt=singularities_[i].parameter[1]-singularities_[j].parameter[1];
                if (mp::sqrt(dr*dr+dt*dt) < tolerance_)
                    throw std::runtime_error(
                        "wavefun_solver: coincident finite norm punctures require a confluent patch");
            }
        /* Cartesian positions and the convergence radius of the local series
           at each puncture: the distance to the nearest OTHER singular point
           of the same ODE, the polar origin included (it is a singular point
           of both systems).  For the twist punctures this is tan(phi) at
           small twist -- the quantity the old fixed patch fraction ignored. */
        singularCart_.clear(); localRadius_.clear();
        for (std::size_t k = 0; k < singularities_.size(); ++k) {
            const Cmplx pk = cart(singularities_[k].parameter[0],
                                  singularities_[k].parameter[1]);
            singularCart_.push_back(pk);
            Real rad = cabs(pk);                       // distance to the origin
            for (std::size_t j = 0; j < singularities_.size(); ++j) {
                if (j == k) continue;
                const Cmplx pj = cart(singularities_[j].parameter[0],
                                      singularities_[j].parameter[1]);
                const Real d = cabs(pk - pj);
                if (d > tolerance_ && d < rad) rad = d;
            }
            localRadius_.push_back(rad);
        }
    }

    /* ---- phases -------------------------------------------------------
       buildTasks() lays the mesh, prepareNodes() turns the polar nodes into
       Cartesian points (parallel), warmCover() grows the shared chart covers
       (serial, mutates the runtimes), and evaluate() sums the tasks.  They
       are separate so that the two embedded runs of mode 4 can share ONE
       thread pool instead of running two pools back to back.               */
    void buildTasks() {
        tasks_.clear();
        const Real pi = mp::acos(Real(-1)), twoPi = Real(2)*pi;
        const Cmplx wA = ordinary_.solver.hol.ode.wphi();
        const Cmplx wS = shadow_.solver.hol.ode.wphi();
        Real outer = Real(2);
        if (Real(2)*cabs(wA) > outer) outer = Real(2)*cabs(wA);
        if (Real(2)*cabs(wS) > outer) outer = Real(2)*cabs(wS);
        /* Radius of the origin patch: a fixed fraction of the origin series'
           convergence radius min(|w_phi|, 1), matching the singular-patch
           rule elsewhere.  Only inserted when the origin actually needs one. */
        const bool patchOrigin = originNeedsPatch();
        Real originRadius = cabs(wA); if (originRadius > Real(1)) originRadius = Real(1);
        originRadius *= gradeGamma();
        std::vector<Real> radial{Real(0),Real(1),outer,cabs(wA),cabs(wS)};
        if (patchOrigin) radial.push_back(originRadius);
        /* polarAngle(-wA) is redundant in the legacy bracket (the shadow
           puncture already sits there) but keeps the base mesh balanced in
           the ordered one, where the two twist punctures have merged: without
           it one base sector spans a half-turn and the geometric grading has
           to recover the resolution by splitting.                          */
        std::vector<Real> angular{Real(0),twoPi,pi,polarAngle(wA),
                                  polarAngle(-wA),polarAngle(shadowArg(wS))};
        uniqueSort(radial,tolerance_); uniqueSort(angular,tolerance_);
        for (std::size_t i=0;i+1<radial.size();++i)
            for (std::size_t j=0;j+1<angular.size();++j) {
                const PolarRectangle box{radial[i],radial[i+1],angular[j],angular[j+1]};
                if (patchOrigin && radial[i] == Real(0)) addOriginBand(box);
                else addRectangle(box);
            }

        const auto compact = bulkLegendre_;
        for (std::size_t j=0;j+1<angular.size();++j) {
            const auto theta = normquad::mapRule(bulkLegendre_,angular[j],angular[j+1]);
            NormTask task;
            for (std::size_t i=0;i<compact.nodes.size();++i) {
                const Real t=compact.nodes[i], r=outer+t/(Real(1)-t);
                for (std::size_t k=0;k<theta.nodes.size();++k)
                    task.nodes.push_back({r,theta.nodes[k],
                        compact.weights[i]*theta.weights[k]*r/
                        ((Real(1)-t)*(Real(1)-t)),Real(0)});
            }
            tasks_.push_back(std::move(task));
        }
    }

    void prepareNodes() {
        parallelFor(tasks_.size(), [&](std::size_t i) {
            NormTask& task = tasks_[i];
            task.points.resize(task.nodes.size());
            for (std::size_t k = 0; k < task.nodes.size(); ++k)
                task.points[k] = Cmplx(task.nodes[k].radius * mp::cos(task.nodes[k].angle),
                                       task.nodes[k].radius * mp::sin(task.nodes[k].angle));
        });
    }

    /* Task order for the pool: the largest first, so the long Duffy patches
       do not turn up at the end and leave every other worker idle.  The
       reduction below stays in task order, so the result does not depend on
       the schedule.                                                        */
    std::vector<std::size_t> costOrder() const {
        std::vector<std::size_t> order(tasks_.size());
        for (std::size_t i = 0; i < order.size(); ++i) order[i] = i;
        std::stable_sort(order.begin(), order.end(), [&](std::size_t a, std::size_t b) {
            return tasks_[a].nodes.size() > tasks_[b].nodes.size();
        });
        return order;
    }

    std::size_t taskCount() const { return tasks_.size(); }
    Cmplx evaluateTask(std::size_t i) const { return taskValue(tasks_[i]); }

    NormRunResult reduce(const std::vector<Cmplx>& partial) const {
        NormRunResult result;
        for (const auto& task : tasks_) result.pointCount += task.nodes.size();
        for (std::size_t i = 0; i < tasks_.size(); ++i) result.canonical += partial[i];
        return result;
    }

    NormRunResult run() {
        buildTasks();
        prepareNodes();
        warmCover();
        std::vector<Cmplx> partial(tasks_.size());
        const auto order = costOrder();
        parallelFor(order.size(), [&](std::size_t k) {
            partial[order[k]] = taskValue(tasks_[order[k]]);
        });
        return reduce(partial);
    }

    /* The low- and high-order runs of mode 4 evaluated one after the other,
       each with its own pool; their tasks are independent once both covers
       are warm, so they are now summed in a single pool.                   */
    static void runPair(NormIntegrator& low, NormIntegrator& high,
                        NormRunResult& lowResult, NormRunResult& highResult) {
        low.buildTasks();  high.buildTasks();
        low.prepareNodes(); high.prepareNodes();
        low.warmCover();   high.warmCover();
        std::vector<Cmplx> lowPartial(low.taskCount()), highPartial(high.taskCount());
        struct Item { NormIntegrator* owner; std::size_t index; std::size_t cost; };
        std::vector<Item> items;
        items.reserve(low.taskCount() + high.taskCount());
        for (std::size_t i = 0; i < low.taskCount();  ++i)
            items.push_back({&low,  i, low.tasks_[i].nodes.size()});
        for (std::size_t i = 0; i < high.taskCount(); ++i)
            items.push_back({&high, i, high.tasks_[i].nodes.size()});
        std::stable_sort(items.begin(), items.end(),
                         [](const Item& a, const Item& b){ return a.cost > b.cost; });
        parallelFor(items.size(), [&](std::size_t k) {
            const Item& item = items[k];
            const Cmplx value = item.owner->evaluateTask(item.index);
            if (item.owner == &low) lowPartial[item.index] = value;
            else                    highPartial[item.index] = value;
        });
        lowResult  = low.reduce(lowPartial);
        highResult = high.reduce(highPartial);
    }
};

/* ======================================================================
   Mode 5:  companion-frame overlap of TWO J = 2 states
   ----------------------------------------------------------------------
   Rebuild of the pair integrator that produced Table tab:J2-numerics-results
   of SoVMainNikolay.tex (the uncommitted "cpp5 / v7" scratch build).  The
   starting point is the exact coordinate reduction of Appendix
   app:J2-two-generic-companion-overlap; carrying it through to the scale and
   shape variables (Y, v) of the SHADOWED state B, every per-particle
   Jacobian cancels against the relative Moebius kernel and one is left with

     <Psi^C_A | Psi^C_B>
        = 4 F_AB |1-k^2| Csh_B Int d2Y d2v
              |Y|^{-2hB-1} |N|^{-2hA-1} |D|^{2hA} G_A(wA) Gtilde_B(v),

     N  = (1+k^2) Y - k [1 + Y^2 (1-v^2)],
     D  = Y^2 (1-v^2) - 2 k Y + k^2      ( = (y1-k)(y2-k) ),
     wA = (k^2-1) Y v / N,               y_{1,2} = Y (1 +- v),
     k  = (lamA - lamB)/(1 - lamA lamB),
     Csh_B = -(1 - 2 i theta12)^2 r_B / (16 pi^2 rTilde_B),

   for S = 0, real twists and s_a = 1/4.  This is the STRICT frame
   normalization.  Builds before Sep 6 2026 included the extra factor
   F_AB=|(lamA^2-1)(lamB^2-1)|^-1; that factor came solely from omitting the
   coordinate-independent numerator in each primary Jacobian and must not be
   present in an absolute overlap.  (Z_A = N/D and the wA formula were
   checked symbolically in tmp_wbs/J2PairOverlap.wb, as was the k -> 0 limit,
   which reproduces eq:J2-companion-norm-factorisation exactly.)

   The two ends of the Y integration are analytic, which is what removes the
   old integrator's sensitivity to its log-radial cutoff:

     Y -> 0     : N -> -k, D -> k^2, wA -> 0, so the integrand tends to
                  c00 |Y|^{-2hB-1},  c00 = |k|^{2hA-1} Int d2v Gtilde_B,
                  and Int_{|Y|<1} of that is 2 pi c00 / (1-2hB)   (needs hB < 1/2);
     Y -> inf   : integrand -> cinf |Y|^{-2hB-3},
                  cinf = |k|^{-2hA-1} Int d2v |1-v^2|^{-1} Gtilde_B,
                  and Int_{|Y|>1} of that is 2 pi cinf / (1+2hB).

   Both asymptotes are subtracted pointwise inside the numerical annulus, with
   |Y| = 1 an outer mesh breakpoint (the missing breakpoint there was the bug
   that made the old integrator non-monotonic in its mesh), and added back in
   closed form.

   Inner punctures at fixed Y, with the local powers used by the Duffy rules:
     v = 0                     Gtilde_B ~ |v|^{-1}, wA ~ v: polar-origin edge
     v = +-1                   Gtilde_B ~ |v -+ 1|^{-2hB}
     v = i tan(phiB)           Gtilde_B ~ |v - wphiB|^{-1}
     roots of wA = +-1         G_A ~ |wA -+ 1|^{-2hA}   (moving with Y)
     roots of wA = i tan(phiA) G_A ~ |.|^{+1}           (breakpoints only)
   At Y = 1/k the two wA = +-1 roots collide at v = 0 and the inner integrand
   develops the |v|^{-2hA-1} spike the old notes diagnosed; the outer mesh
   carries a breakpoint and geometric grading there.
   ====================================================================== */

struct PairPunct {
    Cmplx position;          // in the v plane
    int   owner;             // 0 = shadowed state B (variable v), 1 = state A (variable wA)
    int   point;             // local point index of that system: 0 twist, 1 = +1, 2 = -1
    Real  power[2];          // the two sector powers of the 2D integrand
    bool  strong;            // false = breakpoint only (no Duffy patch)
    Real  radius;            // convergence radius of the local series, in v
    Real  radiusW;           // the same radius in the owner's own variable
};

struct PairTaskNode { Cmplx v; Real weight; };

/* One quadrature task of the inner (v) integral: a set of nodes plus, when the
   nodes came from a Duffy patch, which system and sector the integrand is
   restricted to.                                                            */
struct PairTask {
    std::vector<PairTaskNode> nodes;
    /* Used by meromorphic/Hadamard continuation when a local radial power is
       outside the absolutely convergent strip. */
    std::vector<Cmplx> complexWeights;
    int owner = -1;          // -1 = full integrand, else the sector owner
    int point = -1, sector = -1;
};

class PairOverlap {
public:
    WaveRuntime &A_, &shB_;
    Cmplx kappa_, hA_, hDotA_, hB_, hDotB_;
    bool  reverseFirst_;
    Real  tiny_;
    int   singularOrder_, bulkOrder_, outerOrder_, gradeLevels_;
    /* Grading depth of the inner mesh.  Deep enough to resolve two
       punctures that approach each other at large |Y|, shallow enough
       that the cells around an isolated corner do not multiply.     */
    static int innerGradeDepth() {
        if (const char* e = std::getenv("WAVEFUN_INNER_GRADE_DEPTH")) {
            const long v = std::atol(e);
            if (v >= 0 && v <= 8) return int(v);
        }
        return 5;
    }
    static Real innerGradeKappa() { return Real("2.2"); }
    Real  tRange_;
    /* ---- inner-mesh shape.  These control cost far more than the Gauss
       orders do: the cell count, not the order, sets the node count.       */
    /* A-punctures beyond this are not meshed.  They sit at |v| ~ 1/|kappa Y|,
       so the closer the two twists the further out they run and the more of
       them this cutoff discards -- which is why the residual disagreement
       with the SoV value scales like 1/|kappa|.  Override to test.         */
    Real  farRadius_ = []{ if (const char* e = std::getenv("WAVEFUN_FAR_RADIUS")) {
                               long v = std::atol(e);
                               if (v >= 4 && v <= 4000) return Real(v); }
                           return Real(12); }();
    Real  adaptiveTolerance_ = mp::pow(Real(10),-5);   // outer refinement target
    static Real cornerFraction() { return Real("0.35"); }   // isolateCorner step
    normquad::Rule1D<Real> singRule_, bulkRule_, outerRule_;
    Real  tolerance_;

    PairOverlap(WaveRuntime& A, WaveRuntime& shB, const Cmplx& kappa,
                const Cmplx& hA, const Cmplx& hDotA,
                const Cmplx& hB, const Cmplx& hDotB, const Real& tiny,
                int singularOrder, int bulkOrder, int outerOrder,
                int gradeLevels, const Real& tRange, int digits,
                bool reverseFirst = false)
        : A_(A), shB_(shB), kappa_(kappa), hA_(hA), hDotA_(hDotA),
          hB_(hB), hDotB_(hDotB), tiny_(tiny),
          reverseFirst_(reverseFirst),
          singularOrder_(singularOrder), bulkOrder_(bulkOrder),
          outerOrder_(outerOrder), gradeLevels_(gradeLevels), tRange_(tRange),
          singRule_(normquad::gaussLegendre01<Real>(singularOrder)),
          bulkRule_(normquad::gaussLegendre01<Real>(bulkOrder)),
          outerRule_(normquad::gaussLegendre01<Real>(outerOrder)),
          tolerance_(mp::pow(Real(10),-(digits > 20 ? digits/2 : 10))) {}

    /* Gauss-Jacobi rules are keyed by (order, power) only -- the puncture
       POSITIONS move with Y but their exponents do not -- so one thread-local
       cache serves every outer node.                                        */
    static const normquad::Rule1D<Real>& jacobiRule(int order, const Real& power) {
        static thread_local std::map<std::string, normquad::Rule1D<Real>> cache;
        const std::string key = std::to_string(order) + "|" +
                                power.str(25, std::ios_base::scientific);
        auto it = cache.find(key);
        if (it != cache.end()) return it->second;
        auto rule = normquad::gaussJacobi01(order, power + Real(1), Real(0));
        return cache.emplace(key, std::move(rule)).first->second;
    }

    /* ---- the geometry at a given Y ------------------------------------- */
    Cmplx Nof(const Cmplx& Y, const Cmplx& v) const {
        const Cmplx one(Real(1),Real(0));
        return (one + kappa_*kappa_)*Y - kappa_*(one + Y*Y*(one - v*v));
    }
    Cmplx Dof(const Cmplx& Y, const Cmplx& v) const {
        const Cmplx one(Real(1),Real(0));
        return Y*Y*(one - v*v) - Cmplx(2.0)*kappa_*Y + kappa_*kappa_;
    }
    Cmplx wAof(const Cmplx& Y, const Cmplx& v) const {
        const Cmplx one(Real(1),Real(0));
        return (kappa_*kappa_ - one)*Y*v / Nof(Y,v);
    }

    /* [z]^(a,adot)=z^a conj(z)^adot, on the same principal-argument
       convention as the public coordinate wavefunction. */
    static Cmplx bracketPower(const Cmplx& z, const Cmplx& a, const Cmplx& adot) {
        const Real r = cabs(z);
        if (r == 0) return Cmplx(Real(0),Real(0));
        const Real arg = polarAngle(z);
        const Cmplx logz(mp::log(r),arg), logzb(mp::log(r),-arg);
        return cexp(a*logz + adot*logzb);
    }

    /* Roots in v of wA(Y,v) = c:  c k Y^2 v^2 - (k^2-1) Y v + c N(Y,0) = 0.   */
    std::vector<Cmplx> wARoots(const Cmplx& Y, const Cmplx& c) const {
        const Cmplx one(Real(1),Real(0));
        const Cmplx a = c*kappa_*Y*Y;
        const Cmplx b = -(kappa_*kappa_ - one)*Y;
        const Cmplx e = c*Nof(Y, Cmplx(Real(0),Real(0)));
        std::vector<Cmplx> roots;
        if (cabs(a) < tolerance_ * (cabs(b) + cabs(e) + Real(1))) {
            if (cabs(b) > Real(0)) roots.push_back(-e/b);
            return roots;
        }
        const Cmplx disc = b*b - Cmplx(4.0)*a*e;
        const Cmplx sq = cpow(disc, Cmplx(Real(1)/Real(2), Real(0)));
        roots.push_back((-b + sq)/(Cmplx(2.0)*a));
        roots.push_back((-b - sq)/(Cmplx(2.0)*a));
        return roots;
    }

    /* Punctures of the inner integrand at a given Y.  A(shadowed) sectors are
       resolved with shB_.localSector, A(un-shadowed) ones with A_.localSector. */
    /* Distance from a singular point of one system to the nearest other one:
       the convergence radius of the local Frobenius series there.            */
    static Real localRadius(const Cmplx& here, const Cmplx& wphi) {
        const Cmplx pts[4] = {Cmplx(Real(0),Real(0)), Cmplx(Real(1),Real(0)),
                              Cmplx(Real(-1),Real(0)), wphi};
        Real best(-1);
        for (int k = 0; k < 4; ++k) {
            const Real d = cabs(here - pts[k]);
            if (d > Real("1e-30") && (best < 0 || d < best)) best = d;
        }
        return best < 0 ? Real(1) : best;
    }

    /* dwA/dv, which carries A's convergence radius into the v plane.         */
    Cmplx dwAdv(const Cmplx& Y, const Cmplx& v) const {
        const Cmplx one(Real(1),Real(0));
        const Cmplx N = Nof(Y,v);
        return (kappa_*kappa_ - one)*Y*(N - Cmplx(2.0)*kappa_*Y*Y*v*v)/(N*N);
    }

    /* Punctures of the inner integrand at a given Y.  Sectors of the shadowed
       state are resolved with shB_.localSector (local variable v), those of
       state A with A_.localSector (local variable wA).                       */
    std::vector<PairPunct> innerPunctures(const Cmplx& Y, bool withA) const {
        const Real zero(0);
        std::vector<PairPunct> out;
        const Cmplx wphiB = shB_.solver.hol.ode.wphi();
        const Cmplx plus(Real(1),Real(0)), minus(Real(-1),Real(0));
        const Real pB = shB_.solver.hol.rhoPl.re + shB_.solver.anti.rhoPl.re;   // = -2 hB
        const Real mB = shB_.solver.hol.rhoMi.re + shB_.solver.anti.rhoMi.re;
        const Real tB = shB_.solver.hol.rhoTw.re + shB_.solver.anti.rhoTw.re;   // = -1
        /* v = 0 is the coincidence point of BOTH states: Gtilde_B ~ |v|^{-1}
           there, which the polar area element renders integrable, so it needs
           no Duffy patch -- but it MUST take part in the radius capping and
           the grading below, because at Y = 1/kappa the two wA = +-1 roots
           collapse onto it and the inner integrand develops its |v|^{-2hA-1}
           spike.  Leaving it out of the list is what leaves that spike
           unresolved.                                                       */
        /* WHY THE SUMS BELOW ARE ALWAYS REAL, and why v = 0 needs no patch
           even at Re(theta_1 - theta_2) != 0 -- measured Sep 4 2026, after a
           WRONG conjecture that a log-oscillation e^{i beta ln|v|} was
           spoiling the quadrature here.  The individual exponents are genuinely
           complex: at theta = {0, 1/5} the shadow state prints
           hol.rhoOrig = -1/2 + i/5 and anti.rhoOrig = -1/2 - i/5.  But `anti`
           is built from the HATTED data theta_hat_a = -conj(theta_a), so the
           anti exponent is the exact CONJUGATE of the holomorphic one and the
           sum is real for every theta, real or complex.  With w = r e^{i t},
             w^rho conj(w)^{conj rho} = r^{2 Re rho} e^{-2 Im(rho) t},
           i.e. the whole non-analyticity is a SMOOTH ANGULAR factor, not a
           radial one; the polar mesh handles it, and grading the radius toward
           0 changes the answer by exactly 0 (checked, bit-identical, at 0/4/8
           levels of geometric refinement).  The cross sectors, which WOULD
           carry r^{-1/2} e^{-+ (i/5) ln r}, are absent because the selection
           rule forces C diagonal at 0 and at w_phi.  Do not re-derive this the
           hard way.                                                          */
        const Cmplx origin(Real(0),Real(0));
        const Real oB = shB_.solver.hol.rhoOrig.re + shB_.solver.anti.rhoOrig.re;
        out.push_back({origin, 0, -1, {zero, oB}, false, localRadius(origin, wphiB),
                       localRadius(origin, wphiB)});
        out.push_back({plus,  0, 1, {zero, pB}, true, localRadius(plus,  wphiB),
                       localRadius(plus,  wphiB)});
        out.push_back({minus, 0, 2, {zero, mB}, true, localRadius(minus, wphiB),
                       localRadius(minus, wphiB)});
        out.push_back({wphiB, 0, 0, {zero, tB}, true, localRadius(wphiB, wphiB),
                       localRadius(wphiB, wphiB)});
        if (!withA) return out;
        const Cmplx wphiA = A_.solver.hol.ode.wphi();
        const Real pA = A_.solver.hol.rhoPl.re + A_.solver.anti.rhoPl.re;       // = -2 hA
        const Real mA = A_.solver.hol.rhoMi.re + A_.solver.anti.rhoMi.re;
        const Real tA = A_.solver.hol.rhoTw.re + A_.solver.anti.rhoTw.re;       // mild
        struct Target { Cmplx w; int point; Real power; bool strong; };
        const Target targets[3] = {{plus, 1, pA, true}, {minus, 2, mA, true},
                                   {wphiA, 0, tA, false}};
        /* At small |Y| the two wA = +-1 roots run off to |v| ~ 1/|kappa Y|.
           The integrand there is already suppressed by |v|^{-2hB-5}, so
           punctures beyond farRadius_ are dropped rather than meshed -- the
           same choice the earlier integrator made at |v| = 10.              */
        for (const Target& t : targets) {
            const Real radiusW = localRadius(t.w, wphiA);
            /* In mode 6 the evaluated argument is -wA.  Hence a singularity
               at t.w in A_'s own coordinate occurs at physical wA=-t.w. */
            const Cmplx physicalTarget = reverseFirst_ ? -t.w : t.w;
            for (const Cmplx& root : wARoots(Y, physicalTarget)) {
                if (cabs(root) > farRadius_) continue;
                const Real slope = cabs(dwAdv(Y, root));
                const Real radiusV = slope > Real("1e-40") ? Real(radiusW/slope) : Real(1);
                out.push_back({root, 1, t.point, {zero, t.power}, t.strong,
                               radiusV, radiusW});
            }
        }
        /* A Gauss-Jacobi patch strips ONE local power, so it must not reach
           a puncture of the other system either: at large |Y| the wA = +-1
           roots run into the shadow punctures at v = -+1 and the two powers
           multiply.  Capping each radius by half the distance to the nearest
           other puncture keeps every patch inside a region where only its own
           factor is singular; the gap between two close punctures is then
           covered by the graded regular panels below.                      */
        for (std::size_t i = 0; i < out.size(); ++i)
            for (std::size_t j = 0; j < out.size(); ++j) {
                if (i == j) continue;
                const Real d = cabs(out[i].position - out[j].position);
                if (d > Real("1e-30") && Real(d/Real(2)) < out[i].radius)
                    out[i].radius = d/Real(2);
            }
        return out;
    }

    /* ---- the integrand ------------------------------------------------- */
    /* |N|^{-2hA-1} G_A(wA), written through |wA|^{2hA+1} G_A(wA) (bounded at
       infinity) when wA is large, so that the cancellation at N = 0 is exact. */
    Cmplx statePartA(const Cmplx& Y, const Cmplx& v, const Cmplx& N,
                     const PairTask& task, int& hint) const {
        const Cmplx one(Real(1),Real(0));
        const Cmplx wA = (kappa_*kappa_ - one)*Y*v/N;
        const Cmplx evalA = reverseFirst_ ? -wA : wA;
        const Cmplx half(Real(1)/Real(2),Real(0));
        const Cmplx a = -hA_ - half, adot = -hDotA_ - half;
        Cmplx G;
        if (task.owner == 1) G = A_.localSector(evalA, task.point, task.sector);
        else {
            std::array<Cmplx,2> f,g; int h = hint;
            A_.basesValues(evalA, f, g, h); hint = h;
            G = A_.globalValueF(f,g);
        }
        const Real absw = cabs(wA);
        if (absw > Real(2)) {
            const Cmplx numerator = (kappa_*kappa_ - one)*Y*v;
            return bracketPower(numerator,a,adot) *
                   bracketPower(wA,-a,-adot) * G;
        }
        return bracketPower(N,a,adot) * G;
    }

    Cmplx integrand(const Cmplx& Y, const Cmplx& v, const PairTask& task,
                    int& hintA, int& hintB) const {
        const Cmplx one(Real(1),Real(0));
        const Cmplx N = Nof(Y,v), D = Dof(Y,v);
        Cmplx GB;
        if (task.owner == 0) GB = shB_.localSector(v, task.point, task.sector);
        else {
            std::array<Cmplx,2> f,g; int h = hintB;
            shB_.basesValues(v, f, g, h); hintB = h;
            GB = shB_.globalValueF(f,g);
        }
        const Cmplx PA = statePartA(Y, v, N, task, hintA);
        const Cmplx half(Real(1)/Real(2),Real(0));
        const Cmplx pref = bracketPower(Y,-hB_-half,-hDotB_-half) *
                           bracketPower(D,hA_,hDotA_);
        return pref * PA * GB;
    }

    /* Shadow-only integrands for the two analytic ends:
         kind 0 :  Gtilde_B(v)                (gives c00)
         kind 1 :  |1-v^2|^{-1} Gtilde_B(v)   (gives cinf)                    */
    Cmplx shadowOnly(const Cmplx& v, int kind, const PairTask& task, int& hintB) const {
        const Cmplx one(Real(1),Real(0));
        Cmplx GB;
        if (task.owner == 0) GB = shB_.localSector(v, task.point, task.sector);
        else {
            std::array<Cmplx,2> f,g; int h = hintB;
            shB_.basesValues(v, f, g, h); hintB = h;
            GB = shB_.globalValueF(f,g);
        }
        if (kind == 0) return GB;
        return Cmplx(Real(1)/cabs(one - v*v), Real(0)) * GB;
    }

    /* ---- inner (v plane) mesh ------------------------------------------ */
    void innerDuffy(const PolarRectangle& box, const PairPunct& p,
                    std::vector<PairTask>& tasks, const Real& extraPower) const {
        const auto corners = rectangleCorners(box);
        const std::array<Real,2> s{cabs(p.position), polarAngle(p.position)};
        int index = 0; Real best(-1);
        for (int k = 0; k < 4; ++k) {
            const Real dr = corners[k][0]-s[0], dt = corners[k][1]-s[1];
            const Real d = dr*dr + dt*dt;
            if (best < 0 || d < best) { best = d; index = k; }
        }
        const auto& next = corners[(index+1)%4];
        const auto& opposite = corners[(index+2)%4];
        const auto& previous = corners[(index+3)%4];
        for (int sector = 0; sector < 2; ++sector) {
            const Real power = p.power[sector] + extraPower;
            PairTask task; task.owner = p.owner; task.point = p.point; task.sector = sector;
            if (power > Real(-2)) {
                const auto& jac = jacobiRule(singularOrder_, power);
                for (int half = 0; half < 2; ++half) {
                    const auto& a = half ? opposite : next;
                    const auto& b = half ? previous : opposite;
                    for (const auto& nd : normquad::duffyTriangle(s,a,b,power,jac,singRule_))
                        task.nodes.push_back({Cmplx(nd.radius*mp::cos(nd.angle),
                                                    nd.radius*mp::sin(nd.angle)), nd.weight});
                }
            } else {
                const MomentRule rule = momentRuleComplex(singularOrder_,
                    Cmplx(power,Real(0)));
                const normquad::Rule1D<Real> unitRule{rule.nodes,
                    std::vector<Real>(rule.nodes.size(),Real(1))};
                for (int half = 0; half < 2; ++half) {
                    const auto& a = half ? opposite : next;
                    const auto& b = half ? previous : opposite;
                    const auto nodes = normquad::duffyTriangle(s,a,b,Real(0),unitRule,singRule_);
                    const std::size_t nv = singRule_.nodes.size();
                    for (std::size_t k=0;k<nodes.size();++k) {
                        const auto& nd=nodes[k];
                        task.nodes.push_back({Cmplx(nd.radius*mp::cos(nd.angle),
                                                   nd.radius*mp::sin(nd.angle)),nd.weight});
                        task.complexWeights.push_back(Cmplx(nd.weight,Real(0))*rule.weights[k/nv]);
                    }
                }
            }
            tasks.push_back(std::move(task));
        }
    }

    void innerRegular(const PolarRectangle& box, std::vector<PairTask>& tasks) const {
        const auto radial = normquad::mapRule(bulkRule_, box.r0, box.r1);
        const auto angular = normquad::mapRule(bulkRule_, box.t0, box.t1);
        PairTask task;
        task.nodes.reserve(radial.nodes.size()*angular.nodes.size());
        for (std::size_t i = 0; i < radial.nodes.size(); ++i)
            for (std::size_t j = 0; j < angular.nodes.size(); ++j)
                task.nodes.push_back({Cmplx(radial.nodes[i]*mp::cos(angular.nodes[j]),
                                            radial.nodes[i]*mp::sin(angular.nodes[j])),
                                      radial.weights[i]*angular.weights[j]*radial.nodes[i]});
        tasks.push_back(std::move(task));
    }

    void innerAdd(const Cmplx& Y, const PolarRectangle& box,
                  const std::vector<PairPunct>& punct,
                  std::vector<PairTask>& tasks, const Real& extraPower, int depth) const {
        const auto corners = rectangleCorners(box);
        std::vector<int> hits;
        for (int k = 0; k < (int)punct.size(); ++k) {
            if (!punct[k].strong) continue;
            const std::array<Real,2> s{cabs(punct[k].position), polarAngle(punct[k].position)};
            for (const auto& c : corners) {
                const Real dr = c[0]-s[0], dt = c[1]-s[1];
                if (mp::sqrt(dr*dr+dt*dt) < tolerance_) { hits.push_back(k); break; }
            }
        }
        const int maxDepth = gradeLevels_ + 6;
        if (hits.size() > 1 && depth < maxDepth) {
            for (const auto& child : splitRectangle(box))
                innerAdd(Y, child, punct, tasks, extraPower, depth+1);
            return;
        }
        if (hits.size() == 1) {
            const PairPunct& p = punct[hits[0]];
            /* The patch evaluates the local Frobenius series of that puncture,
               so it must stay well inside the convergence disc: a patch
               spanning a whole polar cell sums the series far outside its
               disc and returns astronomically wrong numbers.               */
            Real diam = cabs(Cmplx(box.r1*mp::cos(box.t1),box.r1*mp::sin(box.t1)) -
                             Cmplx(box.r0*mp::cos(box.t0),box.r0*mp::sin(box.t0)));
            const Real d2 = cabs(Cmplx(box.r1*mp::cos(box.t0),box.r1*mp::sin(box.t0)) -
                                 Cmplx(box.r0*mp::cos(box.t1),box.r0*mp::sin(box.t1)));
            if (d2 > diam) diam = d2;
            const Real arc = Real(2)*box.r1*mp::sin((box.t1-box.t0)/Real(2));
            if (arc > diam) diam = arc;
            /* For a puncture of state A the local variable is wA(v), and the
               map is far from linear over a large cell, so the disc test is
               made on the actual images of the cell corners.                */
            bool inside = diam <= Real("0.35")*p.radius;
            if (inside && p.owner == 1) {
                const Cmplx wStar = wAof(Y, p.position);
                for (const auto& c : corners) {
                    const Cmplx vv(c[0]*mp::cos(c[1]), c[0]*mp::sin(c[1]));
                    if (cabs(wAof(Y, vv) - wStar) > Real("0.35")*p.radiusW) {
                        inside = false; break;
                    }
                }
            }
            if (inside || depth >= maxDepth) {
                innerDuffy(box, p, tasks, extraPower); return;
            }
            const std::array<Real,2> sp{cabs(p.position), polarAngle(p.position)};
            NormSingularity ns{SingularKind::PlusOne, sp};
            for (const auto& child : isolateCorner(box, ns, cornerFraction()))
                innerAdd(Y, child, punct, tasks, extraPower, depth+1);
            return;
        }
        if (depth < innerGradeDepth()) {
            /* geometric grading toward the nearest puncture, continued until
               the panel is small compared with its distance to one -- the
               user's "GradeLevels" now controls the OUTER mesh only, since
               under-resolving the inner one is what left the interacting
               pairs with a few per cent systematic.                        */
            Real diam = cabs(Cmplx(box.r1*mp::cos(box.t1),box.r1*mp::sin(box.t1)) -
                             Cmplx(box.r0*mp::cos(box.t0),box.r0*mp::sin(box.t0)));
            const Real arc = Real(2)*box.r1*mp::sin((box.t1-box.t0)/Real(2));
            if (arc > diam) diam = arc;
            /* Distance to the nearest puncture that is NOT already on this
               cell.  A puncture sitting on the boundary has distance zero and
               would drive the refinement forever -- in polar coordinates the
               origin lies on EVERY innermost cell, which is what made the
               first version of this grading generate 30k nodes per outer
               node.  Such a puncture is either carried by a Duffy patch of
               the neighbouring cells or (at v = 0) rendered harmless by the
               polar area element, so it is skipped here.                    */
            Real dmin(-1);
            const Real onBox = mp::pow(Real(10),-20);
            for (const auto& p : punct) {
                const Real rs = cabs(p.position), ts = polarAngle(p.position);
                const Real rc = rs < box.r0 ? box.r0 : (rs > box.r1 ? box.r1 : rs);
                const Real tc = ts < box.t0 ? box.t0 : (ts > box.t1 ? box.t1 : ts);
                const Real d = cabs(Cmplx(rc*mp::cos(tc), rc*mp::sin(tc)) - p.position);
                if (d <= onBox) continue;
                if (dmin < 0 || d < dmin) dmin = d;
            }
            if (dmin >= 0 && diam > innerGradeKappa()*dmin) {
                for (const auto& child : splitRectangle(box))
                    innerAdd(Y, child, punct, tasks, extraPower, depth+1);
                return;
            }
        }
        innerRegular(box, tasks);
    }

    /* ---- Y-independent base mesh with a cached shadow factor -----------
       Gtilde_B(v) does not depend on Y, but the inner mesh was rebuilt at
       every outer node, so it was re-evaluated hundreds of times at fresh
       points.  The disc |v| <= baseRadius() is therefore meshed ONCE, using
       the shadow punctures alone, and Gtilde_B is tabulated on it; at a given
       Y only the cells that a moving A-puncture comes near are re-meshed and
       recomputed.  Everything else reuses the table, which removes close to
       half of all basis evaluations.                                        */
    static Real baseRadius() { return Real(2); }

    struct BaseCell {
        PolarRectangle box;
        std::vector<PairTask> tasks;            // the sector tasks of this box
        std::vector<std::vector<Cmplx>> shadow; // Gtilde_B at each of their nodes
        Real diameter;
    };
    mutable std::vector<BaseCell> baseCells_;

    void buildBase() const {
        baseCells_.clear();
        const std::vector<PairPunct> punct = innerPunctures(Cmplx(Real(1),Real(0)), false);
        const Real pi = mp::acos(Real(-1)), twoPi = Real(2)*pi;
        std::vector<Real> radial{Real(0), Real(1), baseRadius()};
        std::vector<Real> angular{Real(0), twoPi, pi};
        for (const auto& p : punct) {
            radial.push_back(cabs(p.position));
            angular.push_back(polarAngle(p.position));
        }
        uniqueSort(radial, tolerance_); uniqueSort(angular, tolerance_);
        for (std::size_t i = 0; i+1 < radial.size(); ++i)
            for (std::size_t j = 0; j+1 < angular.size(); ++j) {
                if (radial[i+1] > baseRadius()) continue;
                BaseCell bc;
                bc.box = PolarRectangle{radial[i],radial[i+1],angular[j],angular[j+1]};
                innerAdd(Cmplx(Real(1),Real(0)), bc.box, punct, bc.tasks, Real(0), 0);
                bc.diameter = cabs(Cmplx(bc.box.r1*mp::cos(bc.box.t1),
                                         bc.box.r1*mp::sin(bc.box.t1)) -
                                   Cmplx(bc.box.r0*mp::cos(bc.box.t0),
                                         bc.box.r0*mp::sin(bc.box.t0)));
                baseCells_.push_back(std::move(bc));
            }
        /* tabulate the shadow factor once (in parallel) */
        parallelFor(baseCells_.size(), [&](std::size_t i) {
            BaseCell& bc = baseCells_[i];
            bc.shadow.resize(bc.tasks.size());
            for (std::size_t q = 0; q < bc.tasks.size(); ++q) {
                const PairTask& task = bc.tasks[q];
                bc.shadow[q].resize(task.nodes.size());
                int hintB = -1;
                for (std::size_t k = 0; k < task.nodes.size(); ++k) {
                    const Cmplx& v = task.nodes[k].v;
                    if (task.owner == 0)
                        bc.shadow[q][k] = shB_.localSector(v, task.point, task.sector);
                    else {
                        std::array<Cmplx,2> f,g;
                        shB_.basesValues(v, f, g, hintB);
                        bc.shadow[q][k] = shB_.globalValueF(f,g);
                    }
                }
            }
        });
    }

    /* mesh over the whole v plane: a polar mesh out to rOuter, then the
       compactified tail r = rOuter + t/(1-t).                                */
    std::vector<PairTask> innerTasks(const Cmplx& Y,
                                     const std::vector<PairPunct>& punct,
                                     const Real& extraPower,
                                     const Real& rStart = Real(0)) const {
        const Real pi = mp::acos(Real(-1)), twoPi = Real(2)*pi;
        std::vector<Real> radial{rStart}, angular{Real(0), twoPi, pi};
        if (rStart < Real(1)) radial.push_back(Real(1));
        Real rOuter(2);
        for (const auto& p : punct) {
            const Real r = cabs(p.position);
            if (r > rStart) radial.push_back(r);
            angular.push_back(polarAngle(p.position));
            if (Real("1.6")*r > rOuter && r <= farRadius_) rOuter = Real("1.6")*r;
        }
        radial.push_back(rOuter);
        uniqueSort(radial, tolerance_); uniqueSort(angular, tolerance_);
        std::vector<PairTask> tasks;
        for (std::size_t i = 0; i+1 < radial.size(); ++i)
            for (std::size_t j = 0; j+1 < angular.size(); ++j)
                innerAdd(Y, {radial[i],radial[i+1],angular[j],angular[j+1]},
                         punct, tasks, extraPower, 0);
        for (std::size_t j = 0; j+1 < angular.size(); ++j) {
            const auto theta = normquad::mapRule(bulkRule_, angular[j], angular[j+1]);
            PairTask task;
            for (std::size_t i = 0; i < bulkRule_.nodes.size(); ++i) {
                const Real t = bulkRule_.nodes[i], r = rOuter + t/(Real(1)-t);
                for (std::size_t k = 0; k < theta.nodes.size(); ++k)
                    task.nodes.push_back({Cmplx(r*mp::cos(theta.nodes[k]),
                                                r*mp::sin(theta.nodes[k])),
                        bulkRule_.weights[i]*theta.weights[k]*r/((Real(1)-t)*(Real(1)-t))});
            }
            tasks.push_back(std::move(task));
        }
        return tasks;
    }

    /* punctures of the shadow-only integrands: kind 1 carries the extra
       |1-v^2|^{-1}, which lowers both powers at v = +-1 by one.              */
    std::vector<PairPunct> shadowPunctures(int kind) const {
        std::vector<PairPunct> punct = innerPunctures(Cmplx(Real(1),Real(0)), false);
        if (kind == 1)
            for (auto& p : punct)
                if (p.point == 1 || p.point == 2) {
                    p.power[0] -= Real(1); p.power[1] -= Real(1);
                }
        return punct;
    }

    Cmplx shadowIntegral(int kind) const {
        auto tasks = innerTasks(Cmplx(Real(1),Real(0)), shadowPunctures(kind), Real(0));
        std::vector<Cmplx> partial(tasks.size());
        parallelFor(tasks.size(), [&](std::size_t i) {
            Cmplx sum(Real(0),Real(0)); int hintB = -1;
            for (std::size_t k = 0; k < tasks[i].nodes.size(); ++k) {
                    const auto& nd = tasks[i].nodes[k];
                    const Cmplx weight=tasks[i].complexWeights.empty()
                        ? Cmplx(nd.weight,Real(0)) : tasks[i].complexWeights[k];
                    sum += weight * shadowOnly(nd.v, kind, tasks[i], hintB);
            }
            partial[i] = sum;
        });
        Cmplx total(Real(0),Real(0));
        for (const auto& p : partial) total += p;
        return total;
    }

    /* Distance from a point to a polar box (0 when inside). */
    static Real boxDistance(const PolarRectangle& box, const Cmplx& p) {
        const Real rs = cabs(p), ts = polarAngle(p);
        const Real rc = rs < box.r0 ? box.r0 : (rs > box.r1 ? box.r1 : rs);
        const Real tc = ts < box.t0 ? box.t0 : (ts > box.t1 ? box.t1 : ts);
        return cabs(Cmplx(rc*mp::cos(tc), rc*mp::sin(tc)) - p);
    }

    /* One quadrature task, with the shadow factor either taken from the base
       table or evaluated on the spot.                                       */
    Cmplx taskSum(const Cmplx& Y, const PairTask& task,
                  const std::vector<Cmplx>* cachedShadow) const {
        Cmplx sum(Real(0),Real(0));
        int hintA = -1, hintB = -1;
        const Cmplx one(Real(1),Real(0));
        for (std::size_t k = 0; k < task.nodes.size(); ++k) {
            const Cmplx& v = task.nodes[k].v;
            const Cmplx N = Nof(Y,v), D = Dof(Y,v);
            Cmplx GB;
            if (cachedShadow) GB = (*cachedShadow)[k];
            else if (task.owner == 0) GB = shB_.localSector(v, task.point, task.sector);
            else {
                std::array<Cmplx,2> f,g; int h = hintB;
                shB_.basesValues(v, f, g, h); hintB = h;
                GB = shB_.globalValueF(f,g);
            }
            const Cmplx PA = statePartA(Y, v, N, task, hintA);
            const Cmplx half(Real(1)/Real(2),Real(0));
            const Cmplx pref = bracketPower(Y,-hB_-half,-hDotB_-half) *
                               bracketPower(D,hA_,hDotA_);
            const Cmplx weight = task.complexWeights.empty()
                ? Cmplx(task.nodes[k].weight,Real(0)) : task.complexWeights[k];
            sum += weight * pref * PA * GB;
        }
        return sum;
    }

    /* Inner integral.  The disc |v| <= baseRadius() is covered by the cached
       base mesh, except for the cells a moving A-puncture comes within one
       diameter of, which are re-meshed with the full puncture list; the rest
       of the plane is meshed for this Y.  The reduction runs over a fixed
       cell order, so the value does not depend on the threading.           */
    Cmplx innerValue(const Cmplx& Y, bool parallelInner = false) const {
        const std::vector<PairPunct> punct = innerPunctures(Y, true);
        std::vector<Cmplx> movers;
        for (const auto& p : punct) if (p.owner == 1) movers.push_back(p.position);

        std::vector<Cmplx> partial(baseCells_.size() + 1, Cmplx(Real(0),Real(0)));
        auto baseBody = [&](std::size_t i) {
            const BaseCell& bc = baseCells_[i];
            bool clean = true;
            for (const Cmplx& m : movers)
                if (boxDistance(bc.box, m) < bc.diameter) { clean = false; break; }
            Cmplx s(Real(0),Real(0));
            if (clean) {
                for (std::size_t q = 0; q < bc.tasks.size(); ++q)
                    s += taskSum(Y, bc.tasks[q], &bc.shadow[q]);
            } else {
                std::vector<PairTask> fresh;
                innerAdd(Y, bc.box, punct, fresh, Real(0), 0);
                for (const auto& t : fresh) s += taskSum(Y, t, nullptr);
            }
            partial[i] = s;
        };
        auto outerBody = [&]() {
            Cmplx s(Real(0),Real(0));
            for (const auto& t : innerTasks(Y, punct, Real(0), baseRadius()))
                s += taskSum(Y, t, nullptr);
            partial.back() = s;
        };
        if (parallelInner && baseCells_.size() > 1) {
            parallelFor(baseCells_.size(), baseBody);
            outerBody();
        } else {
            for (std::size_t i = 0; i < baseCells_.size(); ++i) baseBody(i);
            outerBody();
        }
        Cmplx sum(Real(0),Real(0));
        for (const auto& v : partial) sum += v;
        return sum;
    }
};

struct PairRunResult {
    Cmplx overlap, smallY, largeY, annulus, c00, cInf;
    Real errorEstimate = Real(0);
    std::size_t outerNodes = 0;
};

/* One complete evaluation of the pair overlap.
   ------------------------------------------------------------------------
   The scale integral is written in t = log|Y| and the angle.  Both ends carry
   an ANALYTIC leading term (c00 below |Y| = 1, cInf above), which is
   subtracted pointwise and added back in closed form; |Y| = 1 is a mesh
   breakpoint, since integrating across the jump in the subtraction is what
   made the earlier integrator non-monotonic in its mesh.

   What is left is integrated over the WHOLE t axis, not a truncated window:
   the outer cells |t| > tRange are compactified with t = +-(tRange + s/(1-s)).
   The subtracted integrand decays there like e^{(2-2hB)t} and e^{-(2hB+3)t},
   so those cells converge and no truncation error survives -- "tRange" now
   only says where the compactification starts, and the old sensitivity to it
   is gone.

   The (t, angle) mesh is ADAPTIVE.  Each cell is compared with the sum of its
   four children; a cell whose difference exceeds the tolerance is replaced by
   them, level by level (each level evaluated in parallel), until the budget
   or the depth cap is reached.  The accumulated differences are reported as
   the quadrature error estimate, so a single run carries its own error bar
   instead of needing a second one at higher order.                        */
static PairRunResult pairRun(const PairOverlap& P, const Cmplx& prefactor) {
    const Real pi = mp::acos(Real(-1)), twoPi = Real(2)*pi;
    const Cmplx half(Real(1)/Real(2),Real(0));
    const Cmplx deltaB=P.hB_+P.hDotB_, spinB=P.hDotB_-P.hB_;
    const Cmplx iu(Real(0),Real(1));
    const Cmplx angular = cabs(spinB) < P.tolerance_
        ? Cmplx(twoPi,Real(0))
        : (cexp(iu*spinB*Cmplx(twoPi,Real(0)))-Cmplx(Real(1),Real(0)))/(iu*spinB);
    PairRunResult out;
    out.c00  = PairOverlap::bracketPower(-P.kappa_,-P.hA_-half,-P.hDotA_-half) *
               PairOverlap::bracketPower(P.kappa_*P.kappa_,P.hA_,P.hDotA_) *
               P.shadowIntegral(0);
    out.cInf = PairOverlap::bracketPower(-P.kappa_,-P.hA_-half,-P.hDotA_-half) *
               P.shadowIntegral(1);
    out.smallY = angular/(Cmplx(Real(1),Real(0))-deltaB) * out.c00;
    out.largeY = angular/(Cmplx(Real(1),Real(0))+deltaB) * out.cInf;
    P.buildBase();          /* serial prepass: base mesh + shadow table */

    /* ---- outer cells.  kind 0 = plain t interval, -1 / +1 = the
       compactified tails below -tRange and above +tRange.                  */
    struct Cell { Real t0,t1,a0,a1; int kind; int depth; };
    const Cmplx Yc = Cmplx(Real(1),Real(0))/P.kappa_;
    const Real tc = mp::log(cabs(Yc)), thc = polarAngle(Yc);
    std::vector<Real> ts{-P.tRange_, Real(0), P.tRange_};
    if (tc > -P.tRange_ && tc < P.tRange_) ts.push_back(tc);
    const Real thOpp = thc < pi ? Real(thc + pi) : Real(thc - pi);
    std::vector<Real> th{Real(0), twoPi, thc, thOpp};
    uniqueSort(ts, P.tolerance_); uniqueSort(th, P.tolerance_);

    std::vector<Cell> cells;
    for (std::size_t i = 0; i+1 < ts.size(); ++i)
        for (std::size_t j = 0; j+1 < th.size(); ++j)
            cells.push_back({ts[i],ts[i+1],th[j],th[j+1],0,0});
    for (std::size_t j = 0; j+1 < th.size(); ++j) {
        cells.push_back({Real(0),Real(1),th[j],th[j+1],-1,0});
        cells.push_back({Real(0),Real(1),th[j],th[j+1],+1,0});
    }

    /* value of one cell at the given Gauss order, and the nodes it used */
    std::atomic<std::size_t> nodeTally{0};
    auto cellValue = [&](const Cell& c, bool parallelInner) {
        const auto ra = normquad::mapRule(P.outerRule_, c.a0, c.a1);
        std::vector<Real> tt, wt;
        if (c.kind == 0) {
            const auto rt = normquad::mapRule(P.outerRule_, c.t0, c.t1);
            tt = rt.nodes; wt = rt.weights;
        } else {
            /* t = sign (tRange + s/(1-s)) on the compactified tail cell,
               with s running over the sub-interval [c.t0, c.t1] of (0,1).  */
            const auto rs = normquad::mapRule(P.outerRule_, c.t0, c.t1);
            for (std::size_t i = 0; i < rs.nodes.size(); ++i) {
                const Real sv = rs.nodes[i];
                const Real u = P.tRange_ + sv/(Real(1)-sv);
                tt.push_back(c.kind > 0 ? u : Real(-u));
                wt.push_back(rs.weights[i]/((Real(1)-sv)*(Real(1)-sv)));
            }
        }
        Cmplx sum(Real(0),Real(0));
        std::vector<Cmplx> partial(tt.size()*ra.nodes.size());
        const bool par = parallelInner && partial.size() < 8;
        auto body = [&](std::size_t k) {
            const std::size_t i = k / ra.nodes.size(), j = k % ra.nodes.size();
            const Real t = tt[i], a = ra.nodes[j], rad = mp::exp(t);
            const Cmplx Y(rad*mp::cos(a), rad*mp::sin(a));
            const Cmplx F = P.innerValue(Y, par);
            const Cmplx phase=cexp(iu*spinB*Cmplx(a,Real(0)));
            const Cmplx asym = t < 0
                ? Cmplx(mp::exp(-(deltaB.re+Real(1))*t),Real(0))*phase*out.c00
                : Cmplx(mp::exp(-(deltaB.re+Real(3))*t),Real(0))*phase*out.cInf;
            partial[k] = Cmplx(wt[i]*ra.weights[j]*rad*rad,Real(0)) * (F - asym);
            nodeTally.fetch_add(1);
        };
        if (par) { for (std::size_t k = 0; k < partial.size(); ++k) body(k); }
        else parallelFor(partial.size(), body);
        for (const auto& v : partial) sum += v;
        return sum;
    };

    /* ---- adaptive refinement, level by level -------------------------- */
    std::vector<Cmplx> values(cells.size());
    for (std::size_t i = 0; i < cells.size(); ++i)
        values[i] = cellValue(cells[i], true);
    Cmplx total(Real(0),Real(0));
    for (const auto& v : values) total += v;

    Real errorEstimate(0);
    std::vector<Cell> active = cells;
    std::vector<Cmplx> activeValue = values;
    std::vector<Cmplx> settled;
    const Real tol = P.adaptiveTolerance_;
    for (int level = 0; level < P.gradeLevels_; ++level) {
        if (active.empty()) break;
        std::vector<Cell> kids;
        for (const auto& c : active) {
            const Real tm = (c.t0+c.t1)/Real(2), am = (c.a0+c.a1)/Real(2);
            kids.push_back({c.t0,tm,c.a0,am,c.kind,c.depth+1});
            kids.push_back({tm,c.t1,c.a0,am,c.kind,c.depth+1});
            kids.push_back({tm,c.t1,am,c.a1,c.kind,c.depth+1});
            kids.push_back({c.t0,tm,am,c.a1,c.kind,c.depth+1});
        }
        std::vector<Cmplx> kidValue(kids.size());
        parallelFor(kids.size(), [&](std::size_t i) {
            kidValue[i] = cellValue(kids[i], false);
        });
        std::vector<Cell> nextActive;
        std::vector<Cmplx> nextValue;
        const Real scale = cabs(total) > Real(0) ? cabs(total) : Real(1);
        for (std::size_t c = 0; c < active.size(); ++c) {
            Cmplx fine(Real(0),Real(0));
            for (int k = 0; k < 4; ++k) fine += kidValue[4*c+k];
            const Real diff = cabs(fine - activeValue[c]);
            if (diff <= tol*scale) { settled.push_back(fine); errorEstimate += diff; }
            else {
                for (int k = 0; k < 4; ++k) {
                    nextActive.push_back(kids[4*c+k]);
                    nextValue.push_back(kidValue[4*c+k]);
                }
            }
        }
        active.swap(nextActive); activeValue.swap(nextValue);
        /* running total for the next level's tolerance scale */
        total = Cmplx(Real(0),Real(0));
        for (const auto& v : settled) total += v;
        for (const auto& v : activeValue) total += v;
    }
    for (const auto& v : activeValue) errorEstimate += cabs(v) * tol;   /* unresolved */
    Cmplx annulus(Real(0),Real(0));
    for (const auto& v : settled) annulus += v;
    for (const auto& v : activeValue) annulus += v;

    out.outerNodes = nodeTally.load();
    out.annulus = annulus;
    out.overlap = prefactor * (out.smallY + out.largeY + annulus);
    out.errorEstimate = cabs(prefactor) * errorEstimate;
    out.smallY = prefactor * out.smallY;
    out.largeY = prefactor * out.largeY;
    out.annulus = prefactor * annulus;
    return out;
}

/* ---------------- main --------------------------------------------------------- */

int main() {
    std::ios_base::sync_with_stdio(false);

    int Ndig, J, maxN, nshift, mode;
    std::cin >> Ndig >> J >> maxN >> nshift >> mode;

    /* Working precision.  Boost's default_precision() for mpfr_float counts
       DECIMAL DIGITS, but the historical line here passed a BIT count
       (Ndig*log2(10) + 64), so every run has in fact carried 3.32x the
       intended precision (653 bits at Ndig = 40).  The default is kept
       BIT-FOR-BIT at that historical value: dropping to ~100 digits is
       ~1.3x faster and reproduces the reference chain to all 40 printed
       digits, but a small-twist off-shell probe (phi = 1/5, h = 9/10) loses
       14 digits there, so the reduction is opt-in.  WAVEFUN_GUARD_DIGITS=g
       sets the working precision to Ndig + g DECIMAL digits (g >= 100 was
       stable on every case tested).                                        */
    unsigned long digits = (unsigned long)(Ndig * 3.3219280948874) + 64;
    /* Mode 5 is a four-dimensional quadrature whose own error is around a
       per cent, so the historical precision is pure waste there: Ndig + 80
       decimal digits reproduces the pair overlap to every printed digit and
       is twice as fast.  Modes 0-4 keep the historical value.              */
    if (mode == 5 || mode == 6)
        digits = (unsigned long)(Ndig > 0 ? Ndig : 1) + 80;
    if (const char* env = std::getenv("WAVEFUN_GUARD_DIGITS")) {
        long requested = std::atol(env);
        if (requested >= 10 && requested <= 4000)
            digits = (unsigned long)(Ndig > 0 ? Ndig : 1) + (unsigned long)requested;
    }
    mp::mpfr_float::default_precision(digits);
    g_defaultPrecision = digits;

    Cmplx phi = readCmplx(std::cin);
    Cmplx hVal = readCmplx(std::cin);

    std::vector<Cmplx> theta(J), spin(J);
    for (int j = 0; j < J; ++j) theta[j] = readCmplx(std::cin);
    for (int j = 0; j < J; ++j) spin[j]  = readCmplx(std::cin);

    int spinS;
    std::cin >> spinS;

    if (J != 2) { std::cerr << "wavefun_solver: only J=2 implemented\n"; return 1; }

    Cmplx hDotVal = hVal + Cmplx(Real(spinS), Real(0));

    /* Reject chain data the construction cannot handle, rather than returning
     * silently wrong numbers.  (Only the logarithmic/resonant case is fatal.
     * There is deliberately NO condition on Re(theta_1 - theta_2): the
     * bilinear pairs each exponent rho with conj(rhoHat) of the hatted
     * system, and rho - conj(rhoHat) = 0 identically at the coincidence and
     * twist points, so the sectors pair single-valuedly for ANY theta_a --
     * verified against the QSC on real-theta chains.)                         */
    {
        Real tolRes = mp::pow(Real(10), -(Ndig > 20 ? Ndig / 2 : 10));
        WaveODE probe;
        probe.build(hVal, spin[0], spin[1], theta[0], theta[1], phi, Cmplx(0.0));
        const char* names[4] = {"w=0 (coincidence)", "w=wphi (twist)",
                                "w=+1 (particle 2)", "w=-1 (particle 1)"};
        Cmplx rhos[4] = {probe.rhoOrigin(), probe.rhoTwist(),
                         probe.rhoPlus(), probe.rhoMinus()};
        for (int k = 0; k < 4; ++k)
            if (resonantExponent(rhos[k], tolRes)) {
                std::cerr << "wavefun_solver: logarithmic (resonant) Frobenius case at "
                          << names[k] << ": the exponent gap is a non-negative integer. "
                          << "The second solution would contain log(w-w0), which this "
                          << "solver does not construct.\n";
                return 1;
            }
    }

    WaveSolver S;

    switch (mode) {
    case 0: {   // connection data at given (a0, a0Dot)
        Cmplx a0    = readCmplx(std::cin);
        Cmplx a0Dot = readCmplx(std::cin);
        S.init(hVal, hDotVal, spin[0], spin[1], theta[0], theta[1], phi, a0, a0Dot, maxN, Ndig);
        ConnData cd = S.connections();
        const SysBases* sys[2] = { &S.hol, &S.anti };
        for (int t = 0; t < 2; ++t)
            for (int p = 0; p < 3; ++p) {
                const Cmplx (*X)[2] = sys[t]->local(p);
                for (int i = 0; i < 2; ++i) {
                    writeCmplx(std::cout, X[i][0], Ndig);
                    writeCmplx(std::cout, X[i][1], Ndig);
                }
            }
        writeCmplx(std::cout, cd.r, Ndig);
        for (int p = 0; p < 3; ++p)
            for (int q = 0; q < 2; ++q) writeCmplx(std::cout, cd.E[p][q], Ndig);
        for (int p = 0; p < 3; ++p)
            for (int q = 0; q < 2; ++q)
                writeCmplx(std::cout, Cmplx(cd.relE[p][q], Real(0)), Ndig);
        break;
    }
    case 1: {   // quantise (a0, a0Dot): Gauss-Newton on the five relative residuals
        Cmplx a0Seed    = readCmplx(std::cin);
        Cmplx a0DotSeed = readCmplx(std::cin);
        int maxIter; long tolExp, fdExp;
        std::cin >> maxIter >> tolExp >> fdExp;
        Real tol = mp::pow(Real(10), -tolExp);
        Real eps = mp::pow(Real(10), -(fdExp > 0 ? fdExp : (long)(Ndig / 2)));

        /* NOTE ON NAMES: a0, a0Dot, a0Hat are the TRANSFER-MATRIX constants
         * (aFree[[1]], aFreeDot[[1]] of the WL package; spelled c, cbar, chat
         * in older versions), NOT the gluing constant of Gamma = diag(1, c),
         * which lives in baxter_solver.cpp under the name cGamma.
         *
         * The unknowns are the four real components of (a0, a0Dot), with NO
         * reality or self-conjugacy ansatz imposed.  Real components are used
         * only because the pairing G = f_i conj(ghat_i) that these residuals
         * come from is sesquilinear, hence real- but not complex-analytic in
         * (a0, a0Dot); the analytic gluing condition of eq. (2.26), solved in
         * baxter_solver.cpp, carries no conjugation and needs no such split.
         *
         * Earlier versions collapsed this to a single real unknown a0 = a0Dot
         * at S = 0.  That holds only for the extra-symmetric chains it was
         * written for (theta = 0 with s_1 = s_2), and fails in two ways:
         *   - Re(theta_a) != 0            ->  a0, a0Dot real but DIFFERENT
         *   - theta != 0 with s_1 != s_2  ->  a0 COMPLEX, a0Dot = conj(a0)
         * Both lie off the one-parameter line it searched.  Those patterns are
         * OUTPUTS of the solve on particular chains, never inputs to it.      */
        const int nVar = 4;
        std::vector<Real> x(nVar);
        x[0] = a0Seed.re; x[1] = a0Seed.im; x[2] = a0DotSeed.re; x[3] = a0DotSeed.im;

        auto unpack = [&](const std::vector<Real>& v, Cmplx& a0u, Cmplx& a0du) {
            a0u  = Cmplx(v[0], v[1]);
            a0du = Cmplx(v[2], v[3]);
        };
        auto residAt = [&](const std::vector<Real>& v) {
            Cmplx a0u, a0du; unpack(v, a0u, a0du);
            S.init(hVal, hDotVal, spin[0], spin[1], theta[0], theta[1], phi, a0u, a0du, maxN, Ndig);
            return S.residualVector();
        };

        std::vector<Real> F = residAt(x);
        Real fn = vecNorm(F);
        int it = 0;
        for (; it < maxIter && fn > tol; ++it) {
            int m = (int)F.size();
            std::vector<std::vector<Real>> Jm(m, std::vector<Real>(nVar, Real(0)));
            for (int k = 0; k < nVar; ++k) {
                std::vector<Real> xp = x; xp[k] += eps;
                std::vector<Real> Fp = residAt(xp);
                for (int i = 0; i < m; ++i) Jm[i][k] = (Fp[i] - F[i]) / eps;
            }
            // normal equations (J^T J) dx = -J^T F
            std::vector<std::vector<Real>> A(nVar, std::vector<Real>(nVar, Real(0)));
            std::vector<Real> b(nVar, Real(0));
            for (int a = 0; a < nVar; ++a) {
                for (int bb = 0; bb < nVar; ++bb) {
                    Real s(0);
                    for (int i = 0; i < m; ++i) s += Jm[i][a] * Jm[i][bb];
                    A[a][bb] = s;
                }
                Real s(0);
                for (int i = 0; i < m; ++i) s += Jm[i][a] * F[i];
                b[a] = -s;
            }
            std::vector<Real> dx;
            if (!solveSmall(A, b, dx)) break;

            // step-halving safeguard against overshooting
            Real lam(1);
            std::vector<Real> xn(nVar), Fn;
            Real fnNew(0);
            for (int tries = 0; ; ++tries) {
                for (int k = 0; k < nVar; ++k) xn[k] = x[k] + lam * dx[k];
                Fn = residAt(xn);
                fnNew = vecNorm(Fn);
                if (fnNew < fn || tries >= 6) break;
                lam = lam / Real(2);
            }
            x = xn; F = Fn; fn = fnNew;
        }

        Cmplx a0Star, a0DotStar; unpack(x, a0Star, a0DotStar);
        S.init(hVal, hDotVal, spin[0], spin[1], theta[0], theta[1], phi, a0Star, a0DotStar, maxN, Ndig);
        ConnData cd = S.connections();
        std::cout << it << "\n";
        writeCmplx(std::cout, a0Star, Ndig);
        writeCmplx(std::cout, a0DotStar, Ndig);
        writeCmplx(std::cout, Cmplx(vecNorm(S.residualVector()), Real(0)), Ndig);
        writeCmplx(std::cout, cd.r, Ndig);
        break;
    }
    case 2: {   // G(x,y) on points
        Cmplx a0    = readCmplx(std::cin);
        Cmplx a0Dot = readCmplx(std::cin);
        int nPts; std::cin >> nPts;
        std::vector<Cmplx> pts(nPts);
        for (int k = 0; k < nPts; ++k) pts[k] = readCmplx(std::cin);  // "x y"
        S.init(hVal, hDotVal, spin[0], spin[1], theta[0], theta[1], phi, a0, a0Dot, maxN, Ndig);
        ConnData cd = S.connections();
        bool infOK = true, infOKdot = true;
        auto atlasH = buildAtlas(S.hol, maxN, S.tiny, &infOK);
        auto atlasA = S.sameSystems ? atlasH : buildAtlas(S.anti, maxN, S.tiny, &infOKdot);
        if (!infOK || !infOKdot)
            std::cerr << "wavefun_solver: WARNING nonzero log obstruction at infinity\n";
        for (int k = 0; k < nPts; ++k) {
            Cmplx w(pts[k].re, pts[k].im);
            std::array<SeriesVal,2> fv, gv;
            evalBothSystems(S.hol.ode, S.anti.ode, atlasH, atlasA, w, S.tiny, maxN, fv, gv);
            Cmplx G = fv[0].f * conj(gv[0].f) + cd.r * (fv[1].f * conj(gv[1].f));
            writeCmplx(std::cout, G, Ndig);
        }
        break;
    }
    case 3: {   // both bases and their derivatives at complex points
        Cmplx a0    = readCmplx(std::cin);
        Cmplx a0Dot = readCmplx(std::cin);
        int nPts; std::cin >> nPts;
        std::vector<Cmplx> pts(nPts);
        for (int k = 0; k < nPts; ++k) pts[k] = readCmplx(std::cin);
        S.init(hVal, hDotVal, spin[0], spin[1], theta[0], theta[1], phi, a0, a0Dot, maxN, Ndig);
        bool infOK = true, infOKdot = true;
        auto atlasH = buildAtlas(S.hol, maxN, S.tiny, &infOK);
        auto atlasA = S.sameSystems ? atlasH : buildAtlas(S.anti, maxN, S.tiny, &infOKdot);
        for (int k = 0; k < nPts; ++k) {
            std::array<SeriesVal,2> fv, gv;
            evalBothSystems(S.hol.ode, S.anti.ode, atlasH, atlasA, pts[k], S.tiny, maxN, fv, gv);
            writeCmplx(std::cout, fv[0].f,   Ndig);
            writeCmplx(std::cout, fv[1].f,   Ndig);
            writeCmplx(std::cout, fv[0].fp,  Ndig);
            writeCmplx(std::cout, fv[1].fp,  Ndig);
            writeCmplx(std::cout, fv[0].fpp, Ndig);
            writeCmplx(std::cout, fv[1].fpp, Ndig);
            writeCmplx(std::cout, gv[0].f,   Ndig);
            writeCmplx(std::cout, gv[1].f,   Ndig);
            writeCmplx(std::cout, gv[0].fp,  Ndig);
            writeCmplx(std::cout, gv[1].fp,  Ndig);
            writeCmplx(std::cout, gv[0].fpp, Ndig);
            writeCmplx(std::cout, gv[1].fpp, Ndig);
        }
        break;
    }
    case 4:
    case 7: {   /* physical in-process J=2 self-overlap.
           mode 4 = legacy companion bracket <Psi|Psi>;
           mode 7 = ordered bracket ((Psi|Psi)) = <R Psi^R_{theta^R}|Psi_theta>,
           the one in which the transfer matrix is symmetric and therefore the
           one calN2 is built from.  See the header and the reverseFirst_
           comment in NormIntegrator.

           The header data describe the unique state: one physical quarter-spin
           chain, one twist phi, weights (h,hDot), and below one pair
           (a0,a0Dot).  The backend constructs its canonical shadow internally.
           Additional input is

             a0 a0Dot
             singularOrder bulkOrder patchFraction

           Two runs, (ns,nb) and (ns+2,nb+2), share the same four atlases. */
        const bool reverseFirst = (mode == 7);
        Cmplx a0 = readCmplx(std::cin), a0Dot = readCmplx(std::cin);
        int singularOrder, bulkOrder;
        std::string patchText;
        std::cin >> singularOrder >> bulkOrder >> patchText;
        const Real patchFraction(patchText);
        if (singularOrder < 2 || bulkOrder < 2 ||
            patchFraction <= 0 || patchFraction >= Real("0.5")) {
            std::cerr << "wavefun_solver: invalid norm quadrature parameters\n";
            return 1;
        }

        const Cmplx one(Real(1),Real(0));
        const Cmplx quarter(Real(1)/Real(4),Real(0));
        const Real dataTolerance = mp::pow(Real(10),-(Ndig > 20 ? Ndig/2 : 10));
        if (cabs(spin[0]-quarter) > dataTolerance ||
            cabs(spin[1]-quarter) > dataTolerance) {
            std::cerr << "wavefun_solver: J2 self-overlap is normalised only for s1=s2=1/4\n";
            return 1;
        }
        const Cmplx shadowSpin1 = one - spin[0];
        const Cmplx shadowSpin2 = one - spin[1];
        /* `ordinary` is the state on the chain AS GIVEN.  Only its connection
           coefficient r enters the shadow normalisation below, which belongs
           to the second (shadowed) entry and is never reversed.             */
        WaveRuntime ordinary, shadow;
        ordinary.init(hVal,hDotVal,spin[0],spin[1],theta[0],theta[1],phi,
                      a0,a0Dot,maxN,Ndig);
        shadow.init(hVal,hDotVal,shadowSpin1,shadowSpin2,theta[0],theta[1],phi,
                    a0,a0Dot,maxN,Ndig);
        /* First entry of the ordered bracket: the same state on the reversed
           chain, theta -> Reverse[theta] and s -> Reverse[s].  For J = 2 the
           Baxter data are symmetric functions of the sites, so (a0,a0Dot) are
           unchanged; only the coordinate ODE, which depends on theta_1-theta_2
           and s_1-s_2, differs.  On a site-symmetric chain the two runtimes
           coincide and we reuse the one already built.                      */
        const bool siteSymmetric =
            cabs(theta[0]-theta[1]) <= dataTolerance &&
            cabs(spin[0]-spin[1])   <= dataTolerance;
        WaveRuntime reversedStorage;
        if (reverseFirst && !siteSymmetric)
            reversedStorage.init(hVal,hDotVal,spin[1],spin[0],theta[1],theta[0],phi,
                                 a0,a0Dot,maxN,Ndig);
        WaveRuntime& firstEntry =
            (reverseFirst && !siteSymmetric) ? reversedStorage : ordinary;

        NormRunResult low, high;
        try {
            NormIntegrator lowIntegrator(firstEntry,shadow,hVal,hDotVal,
                                         singularOrder,bulkOrder,patchFraction,Ndig,
                                         reverseFirst);
            NormIntegrator highIntegrator(firstEntry,shadow,hVal,hDotVal,
                                          singularOrder+2,bulkOrder+2,patchFraction,Ndig,
                                          reverseFirst);
            NormIntegrator::runPair(lowIntegrator,highIntegrator,low,high);
        } catch (const std::exception& error) {
            std::cerr << error.what() << "\n";
            return 1;
        }
        const Real pi = mp::acos(Real(-1));
        const Cmplx imaginaryUnit(Real(0),Real(1));
        const Cmplx alpha = one - Cmplx(Real(2),Real(0))*imaginaryUnit*(theta[0]-theta[1]);
        const Cmplx shadowFactor = -(alpha*alpha)*ordinary.connection.r /
            (Cmplx(Real(16)*pi*pi,Real(0))*shadow.connection.r);
        const Cmplx shapeLow = Cmplx(Real(4),Real(0))*shadowFactor*low.canonical;
        const Cmplx shapeHigh = Cmplx(Real(4),Real(0))*shadowFactor*high.canonical;
        const Cmplx logLow = Cmplx(Real(2)*pi,Real(0))*shapeLow;
        const Cmplx logHigh = Cmplx(Real(2)*pi,Real(0))*shapeHigh;
        const Real absoluteChange = cabs(logHigh-logLow);
        const Real relativeChange = cabs(logHigh)==0 ? absoluteChange
            : absoluteChange/cabs(logHigh);
        std::cout << low.pointCount << "\n" << high.pointCount << "\n";
        writeCmplx(std::cout,shadowFactor,Ndig);
        writeCmplx(std::cout,low.canonical,Ndig);
        writeCmplx(std::cout,high.canonical,Ndig);
        writeCmplx(std::cout,shapeLow,Ndig);
        writeCmplx(std::cout,shapeHigh,Ndig);
        writeCmplx(std::cout,logLow,Ndig);
        writeCmplx(std::cout,logHigh,Ndig);
        writeCmplx(std::cout,Cmplx(absoluteChange,Real(0)),Ndig);
        writeCmplx(std::cout,Cmplx(relativeChange,Real(0)),Ndig);
        break;
    }
    case 5:
    case 6:
    case 8: {   /* companion-frame overlap of two states; see the block above.
                   The header describes the chain and the SHADOWED state B
                   (its phi and h); state A follows below.  Extra input:

                     a0B a0DotB
                     phiA hA [spinSA in mode 8]
                     a0A a0DotA
                     singularOrder bulkOrder outerOrder gradeLevels tRange   */
        Cmplx a0B = readCmplx(std::cin), a0DotB = readCmplx(std::cin);
        Cmplx phiA = readCmplx(std::cin), hAval = readCmplx(std::cin);
        int spinSA = 0;
        if (mode == 8) std::cin >> spinSA;
        const Cmplx hDotAval = hAval + Cmplx(Real(spinSA),Real(0));
        Cmplx a0A = readCmplx(std::cin), a0DotA = readCmplx(std::cin);
        int singularOrder, bulkOrder, outerOrder, gradeLevels;
        std::string tRangeText;
        std::cin >> singularOrder >> bulkOrder >> outerOrder >> gradeLevels >> tRangeText;
        const Real tRange(tRangeText);
        if (singularOrder < 2 || bulkOrder < 2 || outerOrder < 2 ||
            gradeLevels < 0 || tRange <= Real(0)) {
            std::cerr << "wavefun_solver: invalid pair-overlap mesh parameters\n";
            return 1;
        }
        const bool reverseFirst = (mode == 6 || mode == 8);
        if (mode != 8 && spinS != 0) {
            std::cerr << "wavefun_solver: pair overlap is implemented for scalar states (spin 0)\n";
            return 1;
        }
        const Cmplx one(Real(1),Real(0));
        const Cmplx quarter(Real(1)/Real(4),Real(0));
        const Real dataTolerance = mp::pow(Real(10),-(Ndig > 20 ? Ndig/2 : 10));
        if (cabs(spin[0]-quarter) > dataTolerance || cabs(spin[1]-quarter) > dataTolerance) {
            std::cerr << "wavefun_solver: the pair overlap is normalised only for s1=s2=1/4\n";
            return 1;
        }
        WaveRuntime stateA, ordB, shadowB;
        stateA.valueCoverRatioSq = Real("0.64");   // ratio 0.8, see WaveRuntime
        shadowB.valueCoverRatioSq = Real("0.64");
        /* 25 digits of series tail is ~20 orders below the quadrature error. */
        stateA.seriesDigitsOverride = 25;
        shadowB.seriesDigitsOverride = 25;
        ordB.seriesDigitsOverride = 25;
        if (reverseFirst)
            stateA.init(hAval, hDotAval, spin[1], spin[0], theta[1], theta[0], phiA,
                        a0A, a0DotA, maxN, Ndig);
        else
            stateA.init(hAval, hDotAval, spin[0], spin[1], theta[0], theta[1], phiA,
                        a0A, a0DotA, maxN, Ndig);
        ordB.init(hVal, hDotVal, spin[0], spin[1], theta[0], theta[1], phi,
                  a0B, a0DotB, maxN, Ndig);
        shadowB.init(hVal, hDotVal, one - spin[0], one - spin[1], theta[0], theta[1], phi,
                     a0B, a0DotB, maxN, Ndig);

        const Cmplx iu(Real(0),Real(1));
        const Cmplx lamA = cexp(iu*phiA), lamB = cexp(iu*phi);
        const Cmplx kappa = (lamA - lamB) / (one - lamA*lamB);
        if (cabs(kappa) < dataTolerance) {
            std::cerr << "wavefun_solver: equal companion twists; the kappa = 0 branch is "
                         "the self-overlap of mode 4\n";
            return 1;
        }
        const Real pi = mp::acos(Real(-1));
        const Cmplx alpha = one - Cmplx(Real(2),Real(0))*iu*(theta[0]-theta[1]);
        const Cmplx cShadowB = -(alpha*alpha)*ordB.connection.r /
                               (Cmplx(Real(16)*pi*pi,Real(0))*shadowB.connection.r);
        const Cmplx prefactor = Cmplx(Real(4),Real(0)) *
                                Cmplx(cabs(one - kappa*kappa),Real(0)) * cShadowB;

        PairOverlap P(stateA, shadowB, kappa, hAval, hDotAval, hVal, hDotVal,
                      stateA.solver.tiny,
                      singularOrder, bulkOrder, outerOrder, gradeLevels, tRange, Ndig,
                      reverseFirst);
        PairRunResult res;
        try { res = pairRun(P, prefactor); }
        catch (const std::exception& error) { std::cerr << error.what() << "\n"; return 1; }

        if (std::getenv("WAVEFUN_MESH_REPORT"))
            std::cerr << "chart cover: " << WaveRuntime::coverHits() << " hits, "
                      << WaveRuntime::coverMisses() << " misses (transport fallback)\n";
        std::cout << res.outerNodes << "\n";
        writeCmplx(std::cout, res.overlap, Ndig);
        writeCmplx(std::cout, res.smallY,  Ndig);
        writeCmplx(std::cout, res.largeY,  Ndig);
        writeCmplx(std::cout, res.annulus, Ndig);
        writeCmplx(std::cout, res.c00,     Ndig);
        writeCmplx(std::cout, res.cInf,    Ndig);
        writeCmplx(std::cout, kappa,       Ndig);
        writeCmplx(std::cout, cShadowB,    Ndig);
        writeCmplx(std::cout, prefactor,   Ndig);
        writeCmplx(std::cout, Cmplx(res.errorEstimate,Real(0)), Ndig);
        break;
    }
    default:
        std::cerr << "wavefun_solver: unknown mode " << mode << "\n";
        return 1;
    }
    return 0;
}
