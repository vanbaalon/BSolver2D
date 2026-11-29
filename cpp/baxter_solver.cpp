/*  baxter_solver.cpp  –  arbitrary-precision Baxter equation solver
 *
 *  Protocol (stdin header):  Ndig J maxN nshift mode
 *
 *  mode 0 – qLarge: evaluate asymptotic expansion at nPts points.
 *    extra input:  nPts  u_1..u_nPts
 *    output:  for each u_k: q1_k, q2_k lines.
 *
 *  mode 1 – downshift: seed qLarge at u+i*nshift, recurse BAX down.
 *    extra input:  u0
 *    output:  for n=0..nshift: q1(u0+in), q2(u0+in) lines.
 *
 *  mode 2 – upshift: seed qLarge at u-i*nshift, recurse BAX up.
 *    extra input:  u0
 *    output:  for n=0..nshift: q1(u0-in), q2(u0-in) lines.
 *
 *  mode 3 – omega: compute 2×2 connection matrix Ω via Wronskians.
 *    extra input:  nPts  u_1..u_nPts
 *    output:  for each u_k: Ω_11, Ω_12, Ω_21, Ω_22 lines.
 *
 *  mode 4 – dqDown: q and dq = ∂_u q grids via downshift.
 *    extra input:  u0
 *    output:  for n=0..nshift: q1, q2, dq1, dq2 lines.
 *
 *  mode 5 – dqUp: q and dq = ∂_u q grids via upshift.
 *    extra input:  u0
 *    output:  for n=0..nshift: q1, q2, dq1, dq2 lines.
 *
 *  mode 6 – gluing: Newton's method for on-shell parameters.
 *    extra input:  S (spin, integer)
 *                  aFree[0..J-2] (undotted stored layout)
 *                  aFreeDot[0..J-2] (dotted stored layout)
 *                  At phi=0, entry J-2 is Casimir-fixed and not varied.
 *                  c (initial cGamma)
 *                  nEqPts  u_1..u_nEqPts (evaluation points)
 *                  maxIter targetPrec fdEps
 *    output:  nIter residualNorm
 *             a[0..J-2]  adot[0..J-2]  c  (optimized)
 *             4*nEqPts residual components
 *    Relations: phidot = -phi, hdot = h + S.
 *
 *  mode 8 – omegaCT: complex-twist connection matrix + Casoratian diagnostics.
 *    extra input:  nPts  u_1..u_nPts
 *    output:  for each u_k, 14 complex lines:
 *      O11 O12 O21 O22            (assembled with the exact Casoratian)
 *      W12DownExact W12DownNum    (Gamma-product vs recursed Casoratian)
 *      DetExact DetNum            (trigonometric det-Omega vs O11*O22-O12*O21)
 *      q1Down q2Up                (the two numerically stable solutions)
 *      q2DownRaw q1UpRaw          (the two unstable ones, straight from the recursion)
 *      q2DownRec q1UpRec          (reconstructed via Omega, paper Eq. (43) and its mirror)
 *
 *  mode 100+m – run mode m with the complex-twist Omega (modes 3, 6, 7 only):
 *    Omega is assembled from q1Down/q2Up and the closed-form Casoratian instead
 *    of the plain four-Wronskian formula.
 *
 *  mode 7 – gluing: Levenberg-Marquardt with analytic c elimination.
 *    Same input protocol as mode 6.  c initial guess is ignored (c solved analytically).
 *    Jacobian computed via real FD only (Cauchy-Riemann: ∂F/∂Im z = i·∂F/∂Re z).
 *    output:  nIter residualNorm
 *             a[0..J-2]  adot[0..J-2]  c_opt  (optimized)
 *             4*nEqPts residual components (all equations, not truncated)
 *
 *  Modes 0-5: after q/Ω/dq output, maxN coefficient lines follow.
 *  Complex numbers: "Re Im" decimal strings.
 *  Coefficient lines: Re(c1) Im(c1) Re(c2) Im(c2)
 */

#include <iostream>
#include <string>
#include <vector>
#include <utility>
#include <algorithm>
#include <cstdlib>
#include <tuple>

#include <boost/multiprecision/mpfr.hpp>

namespace mp = boost::multiprecision;

using Real = mp::mpfr_float;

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
// A recurrence denominator serves both Q-functions (and their derivatives).
Cmplx reciprocal(const Cmplx& z) {
    const Real invNorm = Real(1) / (z.re*z.re + z.im*z.im);
    return {z.re * invNorm, -z.im * invNorm};
}

Cmplx operator-(const Cmplx& a) { return {-a.re, -a.im}; }
Cmplx& operator+=(Cmplx& a, const Cmplx& b) { a.re += b.re; a.im += b.im; return a; }

Real cabs(const Cmplx& z) { return mp::sqrt(z.re*z.re + z.im*z.im); }

Cmplx cexp(const Cmplx& z) {
    Real ex = mp::exp(z.re);
    return {ex * mp::cos(z.im), ex * mp::sin(z.im)};
}

Cmplx clog(const Cmplx& z) {
    Real r = mp::sqrt(z.re*z.re + z.im*z.im);
    Real th = mp::atan2(z.im, z.re);
    return {mp::log(r), th};
}

Cmplx cpow(const Cmplx& base, const Cmplx& exp) {
    if (base.re == 0 && base.im == 0) return {Real(0), Real(0)};
    return cexp(exp * clog(base));
}

Cmplx csin(const Cmplx& z) {
    Cmplx iz(-z.im, z.re);
    Cmplx e1 = cexp(iz), e2 = cexp(-iz);
    Cmplx d = e1 - e2;                     // = 2 i sin z
    return {d.im / 2, -d.re / 2};
}

// ═══════════════════════════════════════════════════════════════════════════
// Complex log-Gamma (Spouge).  Only ever used inside exp() of a DIFFERENCE of
// two log-Gammas, so the branch of the logarithm is irrelevant: an error of
// 2*pi*i*k cancels on exponentiation.
// ═══════════════════════════════════════════════════════════════════════════
struct SpougeGamma {
    int A = 0;
    std::vector<Real> c;   // c[0] = sqrt(2 pi), c[k] = (-1)^{k-1}/(k-1)! (A-k)^{k-1/2} e^{A-k}
    Real PI;

    void init(int Ndig) {
        PI = 4 * mp::atan(Real(1));
        // relative truncation error ~ (2 pi)^{-A}; A = 1.3*Ndig + 12 is ample
        A = (int)(1.30 * Ndig) + 12;
        c.assign(A, Real(0));
        c[0] = mp::sqrt(2 * PI);
        Real fact(1);                       // (k-1)!
        for (int k = 1; k < A; ++k) {
            if (k > 1) fact *= Real(k - 1);
            Real ak = Real(A - k);
            Real val = mp::exp((Real(k) - Real(0.5)) * mp::log(ak) + ak) / fact;
            c[k] = ((k % 2) == 1) ? val : -val;
        }
    }

    Cmplx logGamma(const Cmplx& z) const {
        if (z.re < Real(0.5)) {             // reflection, keeps the argument in Re > 1/2
            Cmplx one(Real(1), Real(0));
            return Cmplx(mp::log(PI), Real(0)) - clog(csin(Cmplx(PI, Real(0)) * z))
                   - logGamma(one - z);
        }
        Cmplx zz = z - Cmplx(Real(1), Real(0));
        Cmplx sum(c[0], Real(0));
        for (int k = 1; k < A; ++k)
            sum += Cmplx(c[k], Real(0)) / (zz + Cmplx(Real(k), Real(0)));
        Cmplx za = zz + Cmplx(Real(A), Real(0));
        return (zz + Cmplx(Real(0.5), Real(0))) * clog(za) - za + clog(sum);
    }
};

static SpougeGamma g_gamma;   // initialised once from Ndig in main()
static bool g_useCT = false;  // complex-twist Omega requested (mode >= 100)

std::vector<Cmplx> elemSym(const std::vector<Cmplx>& z, int maxDeg) {
    int n = (int)z.size();
    int deg = std::min(n, maxDeg);
    std::vector<Cmplx> e(deg + 1);
    e[0] = Cmplx(Real(1), Real(0));
    for (int j = 0; j < n; ++j) {
        for (int p = std::min(j + 1, deg); p >= 1; --p) {
            e[p] = e[p] + z[j] * e[p - 1];
        }
    }
    return e;
}

Cmplx binomC(const Cmplx& d, int k) {
    if (k < 0) return {Real(0), Real(0)};
    Cmplx res(Real(1), Real(0));
    for (int j = 0; j < k; ++j) {
        Cmplx num = d - Cmplx(Real(j), Real(0));
        Cmplx den(Real(j + 1), Real(0));
        res = res * num / den;
    }
    return res;
}

Cmplx ipow(int k) {
    switch (k % 4) {
        case 0: return {Real(1), Real(0)};
        case 1: return {Real(0), Real(1)};
        case 2: return {Real(-1), Real(0)};
        case 3: return {Real(0), Real(-1)};
    }
    return {Real(1), Real(0)};
}

Cmplx mipow(int k) {
    switch (k % 4) {
        case 0: return {Real(1), Real(0)};
        case 1: return {Real(0), Real(-1)};
        case 2: return {Real(-1), Real(0)};
        case 3: return {Real(0), Real(1)};
    }
    return {Real(1), Real(0)};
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

// ═══════════════════════════════════════════════════════════════════════════
// BaxterSolver: reusable solver core for a fixed chain + varying (phi,h,aFree)
// ═══════════════════════════════════════════════════════════════════════════

struct OmegaVal { Cmplx O11, O12, O21, O22; };
struct QPair    { Cmplx q1u, q2u, q1ui, q2ui; };
struct QSeed    { Cmplx q1, q2, dq1, dq2; };

// Complex-twist diagnostics for one evaluation point (mode 8).
struct OmegaCTVal {
    OmegaVal om;
    Cmplx WExact, WNum, detExact, detNum;
    Cmplx q1Down, q2Up, q2DownRaw, q1UpRaw, q2DownRec, q1UpRec;
};

struct BaxterSolver {
    // --- chain data (immutable once set) ---
    int J, maxN, nshift, Ndig;
    std::vector<Cmplx> theta, spin;
    Cmplx iUnit;

    // --- derived from chain ---
    std::vector<Cmplx> zPlus, zMinus, ePlus, eMinus;
    Cmplx Mval;

    // --- per-(phi,h,aFree) state ---
    Cmplx phi, hVal, delta, delta2;
    Cmplx eMinusPhi, ePlusPhi, eMinusPhi2, ePlusPhi2, negPhi;
    std::vector<Cmplx> aCoeff, c1, c2, d1, d2;

    bool useCT = false;   // assemble Omega by the complex-twist construction
    bool untwisted = false;

    void initChain(int J_, int maxN_, int nshift_, int Ndig_,
                   const std::vector<Cmplx>& theta_,
                   const std::vector<Cmplx>& spin_) {
        J = J_; maxN = maxN_; nshift = nshift_; Ndig = Ndig_;
        useCT = g_useCT;
        theta = theta_; spin = spin_;
        iUnit = Cmplx(Real(0), Real(1));
        zPlus.resize(J); zMinus.resize(J);
        for (int j = 0; j < J; ++j) {
            zPlus[j]  = -theta[j] + iUnit * spin[j];
            zMinus[j] = -theta[j] - iUnit * spin[j];
        }
        ePlus  = elemSym(zPlus,  J);
        eMinus = elemSym(zMinus, J);
        Mval = Cmplx(Real(0), Real(0));
        for (int j = 0; j < J; ++j) Mval = Mval + spin[j];
        Mval = Cmplx(Real(4), Real(0)) * Mval - Cmplx(Real(J), Real(0));
    }

    static bool isZero(const Cmplx& z) { return z.re == Real(0) && z.im == Real(0); }

    // In the untwisted problem the global Casimir fixes a_{J-2}, in addition
    // to a_{J-1} and a_J.  This is Eq. (48) of arXiv:2512.22996.
    static Cmplx untwistedCasimirCoeff(const Cmplx& hv,
                                       const std::vector<Cmplx>& th,
                                       const std::vector<Cmplx>& sp) {
        Cmplx one(Real(1), Real(0));
        Cmplx result = -(hv * (hv - one));
        for (const auto& s : sp) result = result + s * (s - one);
        for (size_t m = 0; m < th.size(); ++m)
            for (size_t n = m + 1; n < th.size(); ++n)
                result = result + Cmplx(Real(2), Real(0)) * th[m] * th[n];
        return result;
    }

    // Build full aCoeff[0..J].  At nonzero twist aFree[0..J-2] are
    // independent.  At zero twist only aFree[0..J-3] are independent and the
    // final supplied entry (if present) is deliberately replaced by the
    // Casimir value above.
    static std::vector<Cmplx> buildACoeff(const std::vector<Cmplx>& aFree,
                                           const Cmplx& hv, const Cmplx& ph,
                                           const std::vector<Cmplx>& th,
                                           const std::vector<Cmplx>& sp, int JJ) {
        Cmplx sinPhi = (cexp(Cmplx(Real(0), Real(1)) * ph) -
                         cexp(-Cmplx(Real(0), Real(1)) * ph)) /
                        Cmplx(Real(0), Real(2));
        Cmplx cosPhi = (cexp(Cmplx(Real(0), Real(1)) * ph) +
                         cexp(-Cmplx(Real(0), Real(1)) * ph)) /
                        Cmplx(Real(2), Real(0));
        Cmplx sumTh(Real(0), Real(0));
        for (auto& t : th) sumTh = sumTh + t;
        std::vector<Cmplx> aC(JJ + 1);
        bool zeroTwist = isZero(ph);
        int nIndependent = zeroTwist ? std::max(0, JJ - 2) : std::max(0, JJ - 1);
        for (int n = 0; n < nIndependent; ++n) aC[n] = aFree[n];
        if (zeroTwist && JJ >= 2)
            aC[JJ - 2] = untwistedCasimirCoeff(hv, th, sp);
        aC[JJ - 1] = Cmplx(Real(2), Real(0)) * hv * sinPhi -
                      Cmplx(Real(2), Real(0)) * cosPhi * sumTh;
        aC[JJ]     = Cmplx(Real(2), Real(0)) * cosPhi;
        return aC;
    }

    void setup(const Cmplx& phi_, const Cmplx& hVal_, const std::vector<Cmplx>& aFree,
               const std::vector<Cmplx>* exactCoefficients = nullptr) {
        phi = phi_; hVal = hVal_;
        untwisted = isZero(phi);
        aCoeff = exactCoefficients ? *exactCoefficients
                                  : buildACoeff(aFree, hVal, phi, theta, spin, J);
        if (untwisted && J >= 2)
            aCoeff[J - 2] = untwistedCasimirCoeff(hVal, theta, spin);

        delta  = hVal - (Cmplx(Real(J), Real(0)) + Mval) / Cmplx(Real(4), Real(0));
        // At nonzero twist the two exponential sectors have powers h-s_tot
        // and -h-s_tot.  When the exponentials collide at phi=0, the second
        // Frobenius root is instead 1-h-s_tot (paper Eq. (92)).
        delta2 = (untwisted ? Cmplx(Real(1), Real(0)) : Cmplx(Real(0), Real(0)))
                   - hVal - (Cmplx(Real(J), Real(0)) + Mval) / Cmplx(Real(4), Real(0));

        eMinusPhi = cexp(-iUnit * phi);
        ePlusPhi  = cexp(iUnit * phi);
        eMinusPhi2 = ePlusPhi;
        ePlusPhi2  = eMinusPhi;
        negPhi = Cmplx(Real(0), Real(0)) - phi;

        c1 = solveCoeffs(delta,  eMinusPhi, ePlusPhi);
        c2 = solveCoeffs(delta2, eMinusPhi2, ePlusPhi2);

        // derivative coefficients
        d1.resize(maxN); d2.resize(maxN);
        for (int n = 0; n < maxN; ++n) {
            Cmplx c1prev = (n == 0) ? Cmplx(Real(1), Real(0)) : c1[n-1];
            Cmplx c2prev = (n == 0) ? Cmplx(Real(1), Real(0)) : c2[n-1];
            d1[n] = negPhi * c1[n] + (delta  - Cmplx(Real(n), Real(0))) * c1prev;
            d2[n] = phi    * c2[n] + (delta2 - Cmplx(Real(n), Real(0))) * c2prev;
        }
    }

    // ─── asymptotic coefficient recursion ───
    Cmplx computeMElem(int m, int n, const Cmplx& del,
                       const Cmplx& emPhi, const Cmplx& epPhi) const {
        int k = m - n;
        if (k < 0) return {Real(0), Real(0)};
        Cmplx dn = del - Cmplx(Real(n), Real(0));
        Cmplx sum1(Real(0), Real(0)), sum2(Real(0), Real(0));
        int pMax = std::min(k, J);
        for (int p = 0; p <= pMax; ++p) {
            Cmplx bc = binomC(dn, k - p);
            sum1 = sum1 + bc * ipow(k - p)  * ePlus[p];
            sum2 = sum2 + bc * mipow(k - p) * eMinus[p];
        }
        Cmplx result = emPhi * sum1 + epPhi * sum2;
        if (k >= 0 && k <= J) result = result - aCoeff[J - k];
        return result;
    }

    std::vector<Cmplx> solveCoeffs(const Cmplx& del,
                                    const Cmplx& emPhi, const Cmplx& epPhi) const {
        std::vector<Cmplx> c(maxN);
        // At zero twist the first two equations vanish and the recurrence
        // starts at m+2; keep that indicial structure unchanged.
        const int offset = untwisted ? 2 : 1;
        const int maxK = maxN + offset;
        std::vector<Real> invInteger(maxK + 1);
        for (int k = 1; k <= maxK; ++k) invInteger[k] = Real(1) / Real(k);

        // Binomial(del-n,k) is built once along each triangular row, instead
        // of restarting its product in every matrix element (O(N^3)).
        std::vector<std::vector<Cmplx>> binomial(maxN + 1);
        for (int n = 0; n <= maxN; ++n) {
            auto& row = binomial[n];
            row.resize(maxK - n + 1);
            row[0] = Cmplx(Real(1), Real(0));
            const Cmplx dn = del - Cmplx(Real(n), Real(0));
            for (int k = 1; k <= maxK - n; ++k) {
                Cmplx product = row[k-1] * (dn - Cmplx(Real(k-1), Real(0)));
                row[k] = Cmplx(product.re * invInteger[k], product.im * invInteger[k]);
            }
        }
        // Shift moments depend on k-p only modulo four. Factor them out of
        // the binomial rows; chain coefficients and twist are shared.
        std::vector<std::vector<Cmplx>> moment(J + 1, std::vector<Cmplx>(4));
        for (int p = 0; p <= J; ++p)
            for (int r = 0; r < 4; ++r)
                moment[p][r] = emPhi * ipow(r) * ePlus[p]
                             + epPhi * mipow(r) * eMinus[p];
        auto element = [&](int m, int n) {
            const int k = m - n;
            Cmplx result(Real(0), Real(0));
            for (int p = 0; p <= std::min(k, J); ++p)
                result += binomial[n][k-p] * moment[p][(k-p) % 4];
            if (k <= J) result = result - aCoeff[J-k];
            return result;
        };
        for (int m = 1; m <= maxN; ++m) {
            Cmplx rhs = -element(m + offset, 0);
            for (int n = 1; n < m; ++n)
                rhs = rhs - element(m + offset, n) * c[n-1];
            c[m-1] = rhs / element(m + offset, m);
        }
        return c;
    }

    // ─── evaluators ───
    Cmplx evalQLarge(const Cmplx& uu, const std::vector<Cmplx>& c,
                     const Cmplx& phiExp, const Cmplx& del) const {
        Cmplx inv_u = Cmplx(Real(1), Real(0)) / uu;
        Cmplx poly(Real(0), Real(0));
        for (int n = maxN - 1; n >= 0; --n)
            poly = (poly + c[n]) * inv_u;
        poly = poly + Cmplx(Real(1), Real(0));
        return cexp(phiExp * uu) * cpow(uu, del) * poly;
    }

    Cmplx evalDQLarge(const Cmplx& uu, const std::vector<Cmplx>& d,
                      const Cmplx& sigPhi, const Cmplx& phiExp,
                      const Cmplx& del) const {
        Cmplx inv_u = Cmplx(Real(1), Real(0)) / uu;
        Cmplx poly(Real(0), Real(0));
        for (int n = maxN - 1; n >= 0; --n)
            poly = (poly + d[n]) * inv_u;
        poly = poly + sigPhi;
        return cexp(phiExp * uu) * cpow(uu, del) * poly;
    }

    QSeed evalSeed(const Cmplx& u, bool derivative = false) const {
        // Preserve the scalar evaluators' singular-input behavior.
        if (isZero(u)) {
            QSeed seed;
            seed.q1 = evalQLarge(u, c1, negPhi, delta);
            seed.q2 = evalQLarge(u, c2, phi, delta2);
            if (derivative) {
                seed.dq1 = evalDQLarge(u, d1, negPhi, negPhi, delta);
                seed.dq2 = evalDQLarge(u, d2, phi, phi, delta2);
            }
            return seed;
        }
        const Cmplx invU = reciprocal(u), logU = clog(u);
        auto polynomial = [&](const std::vector<Cmplx>& coeff, const Cmplx& leading) {
            Cmplx value(Real(0), Real(0));
            for (int n = maxN-1; n >= 0; --n) value = (value + coeff[n]) * invU;
            return value + leading;
        };
        const Cmplx pref1 = cexp(negPhi*u + delta*logU);
        const Cmplx pref2 = cexp(phi*u + delta2*logU);
        QSeed seed;
        seed.q1 = pref1 * polynomial(c1, Cmplx(Real(1), Real(0)));
        seed.q2 = pref2 * polynomial(c2, Cmplx(Real(1), Real(0)));
        if (derivative) {
            seed.dq1 = pref1 * polynomial(d1, negPhi);
            seed.dq2 = pref2 * polynomial(d2, phi);
        }
        return seed;
    }

    Cmplx evalT(const Cmplx& v) const {
        Cmplx tv = aCoeff[J];
        for (int k = J - 1; k >= 0; --k) tv = tv * v + aCoeff[k];
        return tv;
    }

    std::pair<Cmplx, Cmplx> evalPpPm(const Cmplx& v) const {
        Cmplx Pp(Real(1), Real(0)), Pm(Real(1), Real(0));
        for (int j = 0; j < J; ++j) {
            Pp = Pp * (v - theta[j] + iUnit * spin[j]);
            Pm = Pm * (v - theta[j] - iUnit * spin[j]);
        }
        return {Pp, Pm};
    }

    Cmplx evalDT(const Cmplx& v) const {
        if (J == 0) return Cmplx(Real(0), Real(0));
        Cmplx dtv = Cmplx(Real(J), Real(0)) * aCoeff[J];
        for (int k = J - 1; k >= 1; --k)
            dtv = dtv * v + Cmplx(Real(k), Real(0)) * aCoeff[k];
        return dtv;
    }

    std::tuple<Cmplx, Cmplx, Cmplx, Cmplx> evalPpPmJet(const Cmplx& v) const {
        // Differentiate the products during the same pass: O(J), including
        // at a zero factor, instead of two O(J^2) omitted-factor sums.
        Cmplx pp(Real(1), Real(0)), pm(Real(1), Real(0));
        Cmplx dp(Real(0), Real(0)), dm(Real(0), Real(0));
        for (int j = 0; j < J; ++j) {
            const Cmplx vp = v - theta[j] + iUnit*spin[j];
            const Cmplx vm = v - theta[j] - iUnit*spin[j];
            dp = dp*vp + pp; dm = dm*vm + pm;
            pp = pp*vp; pm = pm*vm;
        }
        return {pp, pm, dp, dm};
    }

    Cmplx evalDPp(const Cmplx& v) const {
        Cmplx result(Real(0), Real(0));
        for (int k = 0; k < J; ++k) {
            Cmplx prod(Real(1), Real(0));
            for (int j = 0; j < J; ++j)
                if (j != k) prod = prod * (v - theta[j] + iUnit * spin[j]);
            result = result + prod;
        }
        return result;
    }

    Cmplx evalDPm(const Cmplx& v) const {
        Cmplx result(Real(0), Real(0));
        for (int k = 0; k < J; ++k) {
            Cmplx prod(Real(1), Real(0));
            for (int j = 0; j < J; ++j)
                if (j != k) prod = prod * (v - theta[j] - iUnit * spin[j]);
            result = result + prod;
        }
        return result;
    }

    // ─── q-pair helpers (for Omega computation) ───
    QPair downPair(const Cmplx& u0, int ns) const {
        Cmplx uHi = u0 + iUnit * Cmplx(Real(ns + 1), Real(0));
        Cmplx uLo = u0 + iUnit * Cmplx(Real(ns),     Real(0));
        const QSeed seedP = evalSeed(uHi), seedC = evalSeed(uLo);
        Cmplx q1p = seedP.q1, q1c = seedC.q1;
        Cmplx q2p = seedP.q2, q2c = seedC.q2;
        for (int n = ns - 1; n >= 0; --n) {
            Cmplx v = u0 + iUnit * Cmplx(Real(n + 1), Real(0));
            Cmplx tv = evalT(v);
            auto [Pp, Pm] = evalPpPm(v);
            const Cmplx invDen = reciprocal(Pm);
            Cmplx q1n = (tv * q1c - Pp * q1p) * invDen;
            Cmplx q2n = (tv * q2c - Pp * q2p) * invDen;
            q1p = q1c; q1c = q1n;
            q2p = q2c; q2c = q2n;
        }
        return {q1c, q2c, q1p, q2p};
    }

    QPair upPair(const Cmplx& u0, int ns) const {
        Cmplx seedLo  = u0 - iUnit * Cmplx(Real(ns + 1), Real(0));
        Cmplx seedHi  = u0 - iUnit * Cmplx(Real(ns),     Real(0));
        const QSeed seedP = evalSeed(seedLo), seedC = evalSeed(seedHi);
        Cmplx q1p = seedP.q1, q1c = seedC.q1;
        Cmplx q2p = seedP.q2, q2c = seedC.q2;
        for (int k = 0; k <= ns; ++k) {
            Cmplx v = u0 - iUnit * Cmplx(Real(ns - k), Real(0));
            Cmplx tv = evalT(v);
            auto [Pp, Pm] = evalPpPm(v);
            const Cmplx invDen = reciprocal(Pp);
            Cmplx q1n = (tv * q1c - Pm * q1p) * invDen;
            Cmplx q2n = (tv * q2c - Pm * q2p) * invDen;
            q1p = q1c; q1c = q1n;
            q2p = q2c; q2c = q2n;
        }
        return {q1p, q2p, q1c, q2c};
    }

    // ═══════════════════════════════════════════════════════════════════════
    // Exact shifted Casoratian of the two DOWN solutions (paper Eq. (41)):
    //   W12down(u) = (lambda - 1/lambda) e^{-i pi hOmega}
    //                prod_a Gamma(1 - s_a - i(u - th_a)) / Gamma(1 + s_a - i(u - th_a))
    // with lambda = e^{i phi} and hOmega = sum_a s_a.  Fixed, not a free
    // normalisation: the two q's carry unit leading coefficients.
    // ═══════════════════════════════════════════════════════════════════════
    Cmplx hOmega() const {
        Cmplx h(Real(0), Real(0));
        for (int j = 0; j < J; ++j) h = h + spin[j];
        return h;
    }

    Cmplx casoratianDownExact(const Cmplx& u) const {
        Cmplx one(Real(1), Real(0));
        Cmplx pref;
        if (untwisted) {
            // Our uncentred convention is
            // W(u)=q1(u)q2(u+i)-q1(u+i)q2(u), the negative of Eq. (95).
            pref = -iUnit * (Cmplx(Real(2), Real(0)) * hVal - one)
                   * cexp(-iUnit * Cmplx(g_gamma.PI, Real(0)) * hOmega());
        } else {
            Cmplx lam = cexp(iUnit * phi);
            pref = (lam - one / lam)
                   * cexp(-iUnit * Cmplx(g_gamma.PI, Real(0)) * hOmega());
        }
        Cmplx acc(Real(0), Real(0));
        for (int j = 0; j < J; ++j) {
            Cmplx z = -iUnit * (u - theta[j]);          // z = -i (u - theta_a)
            acc = acc + g_gamma.logGamma(one - spin[j] + z)
                      - g_gamma.logGamma(one + spin[j] + z);
        }
        return pref * cexp(acc);
    }

    // det Omega = W12up / W12down, in closed form:
    //   e^{2 pi i hOmega} prod_a sin(pi(s_a + i(u-th_a))) / sin(pi(-s_a + i(u-th_a)))
    // Chain data only: independent of phi, h and of the transfer coefficients.
    Cmplx detOmegaExact(const Cmplx& u) const {
        Cmplx PIc(g_gamma.PI, Real(0));
        Cmplx res = cexp(Cmplx(Real(0), Real(2)) * PIc * hOmega());
        for (int j = 0; j < J; ++j) {
            Cmplx z = iUnit * (u - theta[j]);
            res = res * csin(PIc * (spin[j] + z)) / csin(PIc * (-spin[j] + z));
        }
        return res;
    }

    // ─── Omega at a single point via Wronskians ───
    OmegaVal computeOmegaStd(const Cmplx& u) const {
        QPair dn = downPair(u, nshift);
        QPair up = upPair(u, nshift);
        Cmplx Wdd = dn.q1u*dn.q2ui - dn.q1ui*dn.q2u;
        const Cmplx invW = reciprocal(Wdd);
        return {
            (up.q1u*dn.q2ui - up.q1ui*dn.q2u) * invW,           // O11
            -((up.q1u*dn.q1ui - up.q1ui*dn.q1u) * invW),        // O12
            (up.q2u*dn.q2ui - up.q2ui*dn.q2u) * invW,           // O21
            -((up.q2u*dn.q1ui - up.q2ui*dn.q1u) * invW)         // O22
        };
    }

    // ═══════════════════════════════════════════════════════════════════════
    // Complex-twist construction (paper §"Can the numerical solution be
    // extended beyond rho = 0?").  For lambda = e^{rho + i phi_paper} with
    // rho != 0 only q1Down (minimal at the upper seed) and q2Up (minimal at
    // the lower seed) are computed by a well-conditioned recursion; q2Down and
    // q1Up are contaminated at relative order e^{2 rho nshift}.  Here the
    // Casoratian in the denominator is taken from the closed form instead of
    // from the recursed q2Down, so that
    //     O22 = W[q1Down, q2Up] / W12down
    // uses stable data only.  The other three entries still need the unstable
    // pair; their error is monitored by detNum vs detExact.
    // ═══════════════════════════════════════════════════════════════════════
    OmegaCTVal computeOmegaCTFull(const Cmplx& u) const {
        QPair dn = downPair(u, nshift);
        QPair up = upPair(u, nshift);
        OmegaCTVal r;
        r.WNum   = dn.q1u*dn.q2ui - dn.q1ui*dn.q2u;
        r.WExact = casoratianDownExact(u);
        const Cmplx invW = reciprocal(r.WExact);
        r.om = {
            (up.q1u*dn.q2ui - up.q1ui*dn.q2u) * invW,             // O11
            -((up.q1u*dn.q1ui - up.q1ui*dn.q1u) * invW),          // O12
            (up.q2u*dn.q2ui - up.q2ui*dn.q2u) * invW,             // O21
            -((up.q2u*dn.q1ui - up.q2ui*dn.q1u) * invW)           // O22  (stable)
        };
        r.detExact = detOmegaExact(u);
        r.detNum   = r.om.O11*r.om.O22 - r.om.O12*r.om.O21;
        r.q1Down    = dn.q1u;
        r.q2Up      = up.q2u;
        r.q2DownRaw = dn.q2u;
        r.q1UpRaw   = up.q1u;
        // Eq. (43): q2Down = (q2Up - O21 q1Down) / O22
        r.q2DownRec = (up.q2u - r.om.O21 * dn.q1u) / r.om.O22;
        // mirror, from qDown = Omega^{-1} qUp with det taken from the closed form:
        //   q1Up = (det * q1Down + O12 q2Up) / O22
        r.q1UpRec   = (r.detExact * dn.q1u + r.om.O12 * up.q2u) / r.om.O22;
        return r;
    }

    OmegaVal computeOmega(const Cmplx& u) const {
        return useCT ? computeOmegaCTFull(u).om : computeOmegaStd(u);
    }

    // ─── Omega at multiple points ───
    std::vector<OmegaVal> computeOmegaAt(const std::vector<Cmplx>& uPts) const {
        std::vector<OmegaVal> result(uPts.size());
        for (size_t k = 0; k < uPts.size(); ++k)
            result[k] = computeOmega(uPts[k]);
        return result;
    }
};

// ═══════════════════════════════════════════════════════════════════════════
// Simple dense complex linear algebra for Newton solver
// ═══════════════════════════════════════════════════════════════════════════

// Solve A·x = b via LU with partial pivoting.  A is nxn, b is length n.
// Returns x.  A and b are destroyed.
std::vector<Cmplx> solveLU(std::vector<std::vector<Cmplx>>& A,
                            std::vector<Cmplx>& b) {
    int n = (int)b.size();
    std::vector<int> piv(n);
    for (int i = 0; i < n; ++i) piv[i] = i;

    for (int k = 0; k < n; ++k) {
        // partial pivot
        Real best = cabs(A[k][k]);
        int bestRow = k;
        for (int i = k+1; i < n; ++i) {
            Real v = cabs(A[i][k]);
            if (v > best) { best = v; bestRow = i; }
        }
        if (bestRow != k) {
            std::swap(A[k], A[bestRow]);
            std::swap(b[k], b[bestRow]);
            std::swap(piv[k], piv[bestRow]);
        }
        // eliminate
        for (int i = k+1; i < n; ++i) {
            Cmplx factor = A[i][k] / A[k][k];
            for (int j = k+1; j < n; ++j)
                A[i][j] = A[i][j] - factor * A[k][j];
            b[i] = b[i] - factor * b[k];
        }
    }
    // back-substitute
    std::vector<Cmplx> x(n);
    for (int i = n-1; i >= 0; --i) {
        Cmplx s = b[i];
        for (int j = i+1; j < n; ++j)
            s = s - A[i][j] * x[j];
        x[i] = s / A[i][i];
    }
    return x;
}

// ═══════════════════════════════════════════════════════════════════════════

int main() {
    std::ios_base::sync_with_stdio(false);

    int Ndig, J, maxN, nshift, mode;
    std::cin >> Ndig >> J >> maxN >> nshift >> mode;

    // mode >= 100 selects the complex-twist Omega for the underlying mode.
    if (mode >= 100) { g_useCT = true; mode -= 100; }
    bool ctMode = g_useCT || (mode == 8);
    g_useCT = ctMode;

    // The Spouge log-Gamma sum loses ~15 digits to internal cancellation;
    // give the complex-twist modes extra guard bits.
    unsigned long bits = (unsigned long)(Ndig * 3.3219280948874) + (ctMode ? 192 : 64);
    if (mode == 9) bits += 128;             // mode 9: tower recursions to n ~ 10^4 and a 14-term tail fit
    mp::mpfr_float::default_precision(bits);
    if (ctMode) g_gamma.init(Ndig + 25);

    Cmplx phi = readCmplx(std::cin);
    Cmplx hVal = readCmplx(std::cin);

    std::vector<Cmplx> theta(J), spin(J);
    for (int j = 0; j < J; ++j) theta[j] = readCmplx(std::cin);
    for (int j = 0; j < J; ++j) spin[j]  = readCmplx(std::cin);

    // For modes 0-5, read aCoeff directly from input (J+1 values).
    // For mode 6, aCoeff is built from aFree inside the Newton loop.
    if (mode <= 5 || mode == 8) {
        std::vector<Cmplx> aCoeff(J + 1);
        for (int n = 0; n <= J; ++n) aCoeff[n] = readCmplx(std::cin);

        BaxterSolver S;
        S.initChain(J, maxN, nshift, Ndig, theta, spin);
        // Reconstruct aFree from the full aCoeff (first J-1 entries)
        std::vector<Cmplx> aFree(aCoeff.begin(), aCoeff.begin() + (J - 1));
        // Use the final input transfer coefficients from the outset; the
        // zero-twist Casimir is still enforced by setup().
        S.setup(phi, hVal, aFree, &aCoeff);

        switch (mode) {
        case 0: { // qLarge
            int nPts; std::cin >> nPts;
            std::vector<Cmplx> uPts(nPts);
            for (int k = 0; k < nPts; ++k) uPts[k] = readCmplx(std::cin);
            for (int k = 0; k < nPts; ++k) {
                const QSeed seed = S.evalSeed(uPts[k]);
                writeCmplx(std::cout, seed.q1, Ndig);
                writeCmplx(std::cout, seed.q2, Ndig);
            }
            break;
        }
        case 1: { // downshift grid
            Cmplx u0 = readCmplx(std::cin);
            Cmplx uHi = u0 + S.iUnit * Cmplx(Real(nshift + 1), Real(0));
            Cmplx uLo = u0 + S.iUnit * Cmplx(Real(nshift),     Real(0));
            const QSeed seedP = S.evalSeed(uHi, false);
            const QSeed seedC = S.evalSeed(uLo, false);
            Cmplx q1p = seedP.q1, q1c = seedC.q1;
            Cmplx q2p = seedP.q2, q2c = seedC.q2;
            std::vector<Cmplx> q1g(nshift+1), q2g(nshift+1);
            q1g[nshift] = q1c; q2g[nshift] = q2c;
            for (int n = nshift-1; n >= 0; --n) {
                Cmplx v = u0 + S.iUnit * Cmplx(Real(n+1), Real(0));
                Cmplx tv = S.evalT(v);
                auto [Pp, Pm] = S.evalPpPm(v);
                const Cmplx invDen = reciprocal(Pm);
                Cmplx q1n = (tv*q1c - Pp*q1p) * invDen;
                Cmplx q2n = (tv*q2c - Pp*q2p) * invDen;
                q1g[n] = q1n; q2g[n] = q2n;
                q1p=q1c; q1c=q1n; q2p=q2c; q2c=q2n;
            }
            for (int n = 0; n <= nshift; ++n) {
                writeCmplx(std::cout, q1g[n], Ndig);
                writeCmplx(std::cout, q2g[n], Ndig);
            }
            break;
        }
        case 2: { // upshift grid
            Cmplx u0 = readCmplx(std::cin);
            Cmplx seedLo = u0 - S.iUnit * Cmplx(Real(nshift+1), Real(0));
            Cmplx seedAt = u0 - S.iUnit * Cmplx(Real(nshift),   Real(0));
            const QSeed seedP = S.evalSeed(seedLo), seedC = S.evalSeed(seedAt);
            Cmplx q1p = seedP.q1, q1c = seedC.q1;
            Cmplx q2p = seedP.q2, q2c = seedC.q2;
            std::vector<Cmplx> q1g(nshift+1), q2g(nshift+1);
            q1g[nshift] = q1c; q2g[nshift] = q2c;
            for (int n = nshift-1; n >= 0; --n) {
                Cmplx v = u0 - S.iUnit * Cmplx(Real(n+1), Real(0));
                Cmplx tv = S.evalT(v);
                auto [Pp, Pm] = S.evalPpPm(v);
                const Cmplx invDen = reciprocal(Pp);
                Cmplx q1n = (tv*q1c - Pm*q1p) * invDen;
                Cmplx q2n = (tv*q2c - Pm*q2p) * invDen;
                q1g[n] = q1n; q2g[n] = q2n;
                q1p=q1c; q1c=q1n; q2p=q2c; q2c=q2n;
            }
            for (int n = 0; n <= nshift; ++n) {
                writeCmplx(std::cout, q1g[n], Ndig);
                writeCmplx(std::cout, q2g[n], Ndig);
            }
            break;
        }
        case 3: { // omega via Wronskians
            int nPts; std::cin >> nPts;
            std::vector<Cmplx> uPts(nPts);
            for (int k = 0; k < nPts; ++k) uPts[k] = readCmplx(std::cin);
            auto omegas = S.computeOmegaAt(uPts);
            for (int k = 0; k < nPts; ++k) {
                writeCmplx(std::cout, omegas[k].O11, Ndig);
                writeCmplx(std::cout, omegas[k].O12, Ndig);
                writeCmplx(std::cout, omegas[k].O21, Ndig);
                writeCmplx(std::cout, omegas[k].O22, Ndig);
            }
            break;
        }
        case 4: { // dqDown
            Cmplx u0 = readCmplx(std::cin);
            Cmplx uHi = u0 + S.iUnit * Cmplx(Real(nshift + 1), Real(0));
            Cmplx uLo = u0 + S.iUnit * Cmplx(Real(nshift),     Real(0));
            const QSeed seedP = S.evalSeed(uHi, true);
            const QSeed seedC = S.evalSeed(uLo, true);
            Cmplx q1p = seedP.q1, q1c = seedC.q1;
            Cmplx q2p = seedP.q2, q2c = seedC.q2;
            Cmplx dq1p = seedP.dq1, dq1c = seedC.dq1;
            Cmplx dq2p = seedP.dq2, dq2c = seedC.dq2;
            std::vector<Cmplx> q1g(nshift+1), q2g(nshift+1);
            std::vector<Cmplx> dq1g(nshift+1), dq2g(nshift+1);
            q1g[nshift] = q1c; q2g[nshift] = q2c;
            dq1g[nshift] = dq1c; dq2g[nshift] = dq2c;
            for (int n = nshift-1; n >= 0; --n) {
                Cmplx v = u0 + S.iUnit * Cmplx(Real(n+1), Real(0));
                Cmplx tv = S.evalT(v);
                auto [Pp, Pm, dPp, dPm] = S.evalPpPmJet(v);
                const Cmplx invDen = reciprocal(Pm);
                Cmplx q1n = (tv*q1c - Pp*q1p) * invDen;
                Cmplx q2n = (tv*q2c - Pp*q2p) * invDen;
                Cmplx dtv = S.evalDT(v);
                Cmplx R1 = dtv*q1c - dPp*q1p - dPm*q1n;
                Cmplx R2 = dtv*q2c - dPp*q2p - dPm*q2n;
                Cmplx dq1n = (tv*dq1c - Pp*dq1p + R1) * invDen;
                Cmplx dq2n = (tv*dq2c - Pp*dq2p + R2) * invDen;
                q1g[n]=q1n; q2g[n]=q2n; dq1g[n]=dq1n; dq2g[n]=dq2n;
                q1p=q1c; q1c=q1n; q2p=q2c; q2c=q2n;
                dq1p=dq1c; dq1c=dq1n; dq2p=dq2c; dq2c=dq2n;
            }
            for (int n = 0; n <= nshift; ++n) {
                writeCmplx(std::cout, q1g[n], Ndig);
                writeCmplx(std::cout, q2g[n], Ndig);
                writeCmplx(std::cout, dq1g[n], Ndig);
                writeCmplx(std::cout, dq2g[n], Ndig);
            }
            break;
        }
        case 5: { // dqUp
            Cmplx u0 = readCmplx(std::cin);
            Cmplx seedLo = u0 - S.iUnit * Cmplx(Real(nshift+1), Real(0));
            Cmplx seedAt = u0 - S.iUnit * Cmplx(Real(nshift),   Real(0));
            const QSeed seedP = S.evalSeed(seedLo, true);
            const QSeed seedC = S.evalSeed(seedAt, true);
            Cmplx q1p = seedP.q1, q1c = seedC.q1;
            Cmplx q2p = seedP.q2, q2c = seedC.q2;
            Cmplx dq1p = seedP.dq1, dq1c = seedC.dq1;
            Cmplx dq2p = seedP.dq2, dq2c = seedC.dq2;
            std::vector<Cmplx> q1g(nshift+1), q2g(nshift+1);
            std::vector<Cmplx> dq1g(nshift+1), dq2g(nshift+1);
            q1g[nshift] = q1c; q2g[nshift] = q2c;
            dq1g[nshift] = dq1c; dq2g[nshift] = dq2c;
            for (int n = nshift-1; n >= 0; --n) {
                Cmplx v = u0 - S.iUnit * Cmplx(Real(n+1), Real(0));
                Cmplx tv = S.evalT(v);
                auto [Pp, Pm, dPpv, dPmv] = S.evalPpPmJet(v);
                const Cmplx invDen = reciprocal(Pp);
                Cmplx q1n = (tv*q1c - Pm*q1p) * invDen;
                Cmplx q2n = (tv*q2c - Pm*q2p) * invDen;
                Cmplx dtv = S.evalDT(v);
                Cmplx R1 = dtv*q1c - dPpv*q1n - dPmv*q1p;
                Cmplx R2 = dtv*q2c - dPpv*q2n - dPmv*q2p;
                Cmplx dq1n = (tv*dq1c - Pm*dq1p + R1) * invDen;
                Cmplx dq2n = (tv*dq2c - Pm*dq2p + R2) * invDen;
                q1g[n]=q1n; q2g[n]=q2n; dq1g[n]=dq1n; dq2g[n]=dq2n;
                q1p=q1c; q1c=q1n; q2p=q2c; q2c=q2n;
                dq1p=dq1c; dq1c=dq1n; dq2p=dq2c; dq2c=dq2n;
            }
            for (int n = 0; n <= nshift; ++n) {
                writeCmplx(std::cout, q1g[n], Ndig);
                writeCmplx(std::cout, q2g[n], Ndig);
                writeCmplx(std::cout, dq1g[n], Ndig);
                writeCmplx(std::cout, dq2g[n], Ndig);
            }
            break;
        }
        case 8: { // complex-twist Omega + Casoratian diagnostics
            int nPts; std::cin >> nPts;
            std::vector<Cmplx> uPts(nPts);
            for (int k = 0; k < nPts; ++k) uPts[k] = readCmplx(std::cin);
            for (int k = 0; k < nPts; ++k) {
                OmegaCTVal r = S.computeOmegaCTFull(uPts[k]);
                writeCmplx(std::cout, r.om.O11, Ndig);
                writeCmplx(std::cout, r.om.O12, Ndig);
                writeCmplx(std::cout, r.om.O21, Ndig);
                writeCmplx(std::cout, r.om.O22, Ndig);
                writeCmplx(std::cout, r.WExact, Ndig);
                writeCmplx(std::cout, r.WNum, Ndig);
                writeCmplx(std::cout, r.detExact, Ndig);
                writeCmplx(std::cout, r.detNum, Ndig);
                writeCmplx(std::cout, r.q1Down, Ndig);
                writeCmplx(std::cout, r.q2Up, Ndig);
                writeCmplx(std::cout, r.q2DownRaw, Ndig);
                writeCmplx(std::cout, r.q1UpRaw, Ndig);
                writeCmplx(std::cout, r.q2DownRec, Ndig);
                writeCmplx(std::cout, r.q1UpRec, Ndig);
            }
            break;
        }
        } // switch

        // output expansion coefficients
        for (int n = 0; n < maxN; ++n) {
            std::cout << S.c1[n].re.str(Ndig, std::ios_base::fixed) << " "
                      << S.c1[n].im.str(Ndig, std::ios_base::fixed) << " "
                      << S.c2[n].re.str(Ndig, std::ios_base::fixed) << " "
                      << S.c2[n].im.str(Ndig, std::ios_base::fixed) << "\n";
        }
    }
    else if (mode == 9) {
        /* ================================================================
           Bilinear tower sums  <q^A, u^r q^B>  for two states on one chain
           ================================================================
           Input after the chain line:
             aCoeffA[0..J]            (state A: phi, h from the header)
             phiB hB
             aCoeffB[0..J]
             nTower nFit kSBP mask    (tower length, fit order, summation-by-parts depth,
                                       bit mask of the sites kept in the measure product;
                                       -1 = all sites; the pole site must be included)
           For every site k = 1..J, measure m in {down, up}, half plane p in {down, up},
           ordering qs in {downup, updown} and insertion r = 0..J the program prints
             value[1][1] value[1][2] value[2][1] value[2][2]      (4 complex lines)
             anomaly[1][1] ... anomaly[2][2]                      (4 complex lines)
           in this nesting order (r innermost).  value = sum over the pole tower of
           mu * u^r * qA_i * qB_j with plain residues (the convention of the WL
           bilinearProduct with paulNormalization -> False); the tail beyond nTower
           is closed by k-fold summation by parts (zeta/Abel continuation) at
           non-zero effective phase and by Euler--Maclaurin (Hurwitz zeta) at zero
           phase, where the exactly harmonic monomials contribute their finite part
           -PolyGamma(nTower+1) and report their coefficient as the anomaly
           (total = value + C * anomaly for the scheme constant C).

           Towers (site k, sk = s_k, thk = theta_k; D0 = thk - i sk, U0 = thk + i sk):
             measure down, poles down : u_n = D0 - i n, n >= 0   (poles of mu_k^down)
             measure down, poles up   : u_n = D0 + i n, n >= 1   (poles of q^up)
             measure up,   poles up   : u_n = U0 + i n, n >= 0   (poles of mu_k^up)
             measure up,   poles down : u_n = U0 - i n, n >= 1   (poles of q^down)
           Residues of q^down / q^up at their poles are obtained from the constant
           residue matrices of Omega^{-1} / Omega (i-periodic), determined from two
           lattice points, so every sum is a single-phase value sum.             */
        g_gamma.init(Ndig + 25);
        std::vector<Cmplx> aCoeffA(J + 1), aCoeffB(J + 1);
        for (int n = 0; n <= J; ++n) aCoeffA[n] = readCmplx(std::cin);
        Cmplx phiB = readCmplx(std::cin), hB = readCmplx(std::cin);
        for (int n = 0; n <= J; ++n) aCoeffB[n] = readCmplx(std::cin);
        int nTower, nFit, kSBP, measureMask;
        std::cin >> nTower >> nFit >> kSBP >> measureMask;   // bit j set: site j+1 in the measure product
        if (measureMask < 0) measureMask = (1 << J) - 1;
        if (nTower < 4 * nshift) nTower = 4 * nshift;
        if (nFit < 4) nFit = 4;
        if (kSBP < 2) kSBP = 2;
        /* Optional extension, appended after the line above:
             1 JB thetaB[0..JB-1] spinB[0..JB-1]
           State B then lives on its own chain of length JB <= J (aCoeffB is sent
           padded to J+1 entries, zeros above degree JB).  Only the sites in the
           measure product have to be shared.  The output covers the J sites of A
           followed by the JB sites of B; a state has residues only on the towers of
           sites it owns.  Two further families of VALUE sums are printed per site
           (no residue): on the ordinary lower lattice D_n = D0 - i n (n >= 0) and on
           the shadow lower lattice Dt_n = U0 - i n (n >= 1).  Without the extension
           the input and the output are exactly as before.                        */
        int extFlag = 0, JB = J;
        std::vector<Cmplx> thetaB = theta, spinB = spin;
        if (std::cin >> extFlag && extFlag == 1) {
            std::cin >> JB;
            thetaB.assign(JB, Cmplx()); spinB.assign(JB, Cmplx());
            for (int j = 0; j < JB; ++j) thetaB[j] = readCmplx(std::cin);
            for (int j = 0; j < JB; ++j) spinB[j] = readCmplx(std::cin);
        } else extFlag = 0;
        const bool ext = (extFlag == 1);

        auto makeSolver = [&](int JJ, const std::vector<Cmplx>& th, const std::vector<Cmplx>& sp,
                              const Cmplx& ph, const Cmplx& hv, const std::vector<Cmplx>& aC) {
            BaxterSolver S;
            S.initChain(JJ, maxN, nshift, Ndig, th, sp);
            std::vector<Cmplx> aFree(aC.begin(), aC.begin() + (JJ - 1));
            std::vector<Cmplx> aFull(aC.begin(), aC.begin() + (JJ + 1));
            S.setup(ph, hv, aFree, &aFull);
            return S;
        };
        BaxterSolver SA = makeSolver(J, theta, spin, phi, hVal, aCoeffA);
        BaxterSolver SB = makeSolver(JB, thetaB, spinB, phiB, hB, aCoeffB);
        const Cmplx iu(Real(0), Real(1));
        const Cmplx one(Real(1), Real(0)), zero(Real(0), Real(0));
        const Real pi = 4 * mp::atan(Real(1));
        const int N = nTower;

        /* ---- value sequences of the two asymptotic solutions on a lattice ----
           seeded = 0: q^down (analytic above), seeded = 1: q^up (analytic below);
           dir = -1 / +1: lattice u0 + dir i n, n = 0..N.  Returns q[a][n].         */
        auto towerValues = [&](const BaxterSolver& S, int seeded, const Cmplx& u0, int dir) {
            std::vector<std::vector<Cmplx>> q(2, std::vector<Cmplx>(N + 1));
            const int ns = S.nshift;
            if (seeded == 0 && dir == +1) {
                /* grid from the asymptotic seed above, then the series itself */
                Cmplx uHi = u0 + iu * Cmplx(Real(ns + 1), Real(0));
                Cmplx uLo = u0 + iu * Cmplx(Real(ns), Real(0));
                Cmplx q1p = S.evalQLarge(uHi, S.c1, S.negPhi, S.delta), q1c = S.evalQLarge(uLo, S.c1, S.negPhi, S.delta);
                Cmplx q2p = S.evalQLarge(uHi, S.c2, S.phi, S.delta2),   q2c = S.evalQLarge(uLo, S.c2, S.phi, S.delta2);
                if (ns <= N) { q[0][ns] = q1c; q[1][ns] = q2c; }
                for (int n = ns - 1; n >= 0; --n) {
                    Cmplx v = u0 + iu * Cmplx(Real(n + 1), Real(0));
                    Cmplx tv = S.evalT(v); auto [Pp, Pm] = S.evalPpPm(v);
                    Cmplx q1n = (tv*q1c - Pp*q1p)/Pm, q2n = (tv*q2c - Pp*q2p)/Pm;
                    if (n <= N) { q[0][n] = q1n; q[1][n] = q2n; }
                    q1p = q1c; q1c = q1n; q2p = q2c; q2c = q2n;
                }
                for (int n = ns + 1; n <= N; ++n) {
                    Cmplx v = u0 + iu * Cmplx(Real(n), Real(0));
                    q[0][n] = S.evalQLarge(v, S.c1, S.negPhi, S.delta);
                    q[1][n] = S.evalQLarge(v, S.c2, S.phi, S.delta2);
                }
            } else if (seeded == 1 && dir == -1) {
                Cmplx seedLo = u0 - iu * Cmplx(Real(ns + 1), Real(0));
                Cmplx seedAt = u0 - iu * Cmplx(Real(ns), Real(0));
                Cmplx q1p = S.evalQLarge(seedLo, S.c1, S.negPhi, S.delta), q1c = S.evalQLarge(seedAt, S.c1, S.negPhi, S.delta);
                Cmplx q2p = S.evalQLarge(seedLo, S.c2, S.phi, S.delta2),   q2c = S.evalQLarge(seedAt, S.c2, S.phi, S.delta2);
                if (ns <= N) { q[0][ns] = q1c; q[1][ns] = q2c; }
                for (int n = ns - 1; n >= 0; --n) {
                    Cmplx v = u0 - iu * Cmplx(Real(n + 1), Real(0));
                    Cmplx tv = S.evalT(v); auto [Pp, Pm] = S.evalPpPm(v);
                    Cmplx q1n = (tv*q1c - Pm*q1p)/Pp, q2n = (tv*q2c - Pm*q2p)/Pp;
                    if (n <= N) { q[0][n] = q1n; q[1][n] = q2n; }
                    q1p = q1c; q1c = q1n; q2p = q2c; q2c = q2n;
                }
                for (int n = ns + 1; n <= N; ++n) {
                    Cmplx v = u0 - iu * Cmplx(Real(n), Real(0));
                    q[0][n] = S.evalQLarge(v, S.c1, S.negPhi, S.delta);
                    q[1][n] = S.evalQLarge(v, S.c2, S.phi, S.delta2);
                }
            } else if (seeded == 0 && dir == -1) {
                /* q^down continued downward by the recursion from its values at u0, u0+i */
                QPair p = S.downPair(u0, ns);           // {q1(u0), q2(u0), q1(u0+i), q2(u0+i)}
                Cmplx qa[2] = {p.q1u, p.q2u}, qb[2] = {p.q1ui, p.q2ui};   // qa at v, qb at v+i
                for (int a = 0; a < 2; ++a) q[a][0] = qa[a];
                for (int n = 0; n < N; ++n) {
                    Cmplx v = u0 - iu * Cmplx(Real(n), Real(0));
                    Cmplx tv = S.evalT(v); auto [Pp, Pm] = S.evalPpPm(v);
                    for (int a = 0; a < 2; ++a) {
                        Cmplx qn = (tv*qa[a] - Pp*qb[a])/Pm;   // value at v - i
                        qb[a] = qa[a]; qa[a] = qn; q[a][n + 1] = qn;
                    }
                }
            } else {
                /* q^up continued upward from its values at u0, u0+i */
                QPair p = S.upPair(u0, ns);
                Cmplx qa[2] = {p.q1u, p.q2u}, qb[2] = {p.q1ui, p.q2ui};   // qa at u0, qb at u0+i
                /* recursion upward needs the value BELOW: use the grid for q(u0 - i) */
                Cmplx qlo[2];
                {
                    Cmplx seedLo = u0 - iu * Cmplx(Real(ns + 1), Real(0));
                    Cmplx seedAt = u0 - iu * Cmplx(Real(ns), Real(0));
                    Cmplx q1p = S.evalQLarge(seedLo, S.c1, S.negPhi, S.delta), q1c = S.evalQLarge(seedAt, S.c1, S.negPhi, S.delta);
                    Cmplx q2p = S.evalQLarge(seedLo, S.c2, S.phi, S.delta2),   q2c = S.evalQLarge(seedAt, S.c2, S.phi, S.delta2);
                    for (int n = ns - 1; n >= 1; --n) {
                        Cmplx v = u0 - iu * Cmplx(Real(n + 1), Real(0));
                        Cmplx tv = S.evalT(v); auto [Pp, Pm] = S.evalPpPm(v);
                        Cmplx q1n = (tv*q1c - Pm*q1p)/Pp, q2n = (tv*q2c - Pm*q2p)/Pp;
                        q1p = q1c; q1c = q1n; q2p = q2c; q2c = q2n;
                    }
                    qlo[0] = q1c; qlo[1] = q2c;          // values at u0 - i
                }
                for (int a = 0; a < 2; ++a) { q[a][0] = qa[a]; if (N >= 1) q[a][1] = qb[a]; }
                Cmplx prev[2] = {qlo[0], qlo[1]}, cur[2] = {qa[0], qa[1]};
                for (int n = 0; n < N; ++n) {
                    Cmplx v = u0 + iu * Cmplx(Real(n), Real(0));
                    Cmplx tv = S.evalT(v); auto [Pp, Pm] = S.evalPpPm(v);
                    for (int a = 0; a < 2; ++a) {
                        Cmplx qn = (tv*cur[a] - Pm*prev[a])/Pp;   // value at v + i
                        prev[a] = cur[a]; cur[a] = qn; q[a][n + 1] = qn;
                    }
                }
            }
            return q;
        };

        /* ---- residue matrices: Res q^down_i at U0 - i n = sum_l MD[i][l] q^up_l,
                                  Res q^up_j   at D0 + i n = sum_l MU[j][l] q^down_l  ---- */
        auto solve2 = [&](const Cmplx a11, const Cmplx a12, const Cmplx a21, const Cmplx a22,
                          const Cmplx b1, const Cmplx b2, Cmplx& x1, Cmplx& x2) {
            Cmplx det = a11*a22 - a12*a21;
            x1 = (b1*a22 - a12*b2)/det; x2 = (a11*b2 - a21*b1)/det;
        };
        auto residueMatrixDown = [&](const BaxterSolver& S, const Cmplx& U0,
                                     const std::vector<std::vector<Cmplx>>& qUpAtDt, Real& check) {
            /* residues of q^down at Dt_n = U0 - i n from the recursion through the zero of P_- at U0 */
            QPair p = S.downPair(U0, S.nshift);
            Cmplx qa[2] = {p.q1u, p.q2u}, qb[2] = {p.q1ui, p.q2ui};
            Cmplx tv0 = S.evalT(U0); auto [Pp0, Pm0] = S.evalPpPm(U0);
            Cmplx dPm0 = S.evalDPm(U0);
            std::vector<std::vector<Cmplx>> R(2, std::vector<Cmplx>(4));
            for (int a = 0; a < 2; ++a) {
                R[a][0] = zero;
                R[a][1] = (tv0*qa[a] - Pp0*qb[a])/dPm0;
                for (int n = 1; n < 3; ++n) {
                    Cmplx v = U0 - iu * Cmplx(Real(n), Real(0));
                    Cmplx tv = S.evalT(v); auto [Pp, Pm] = S.evalPpPm(v);
                    R[a][n + 1] = (tv*R[a][n] - Pp*R[a][n - 1])/Pm;
                }
            }
            std::vector<std::vector<Cmplx>> M(2, std::vector<Cmplx>(2));
            check = Real(0);
            if (std::getenv("BAX_DEBUG")) std::cerr << "residueMatrixDown: R[0][1..3] = " << R[0][1].re.str(8) << " " << R[0][2].re.str(8) << " " << R[0][3].re.str(8) << "  q(U0)=" << qa[0].re.str(8) << " q(U0+i)=" << qb[0].re.str(8) << " t=" << tv0.re.str(8) << " Pp=" << Pp0.re.str(8) << " dPm=" << dPm0.re.str(8) << "\n";
            for (int a = 0; a < 2; ++a) {
                solve2(qUpAtDt[0][1], qUpAtDt[1][1], qUpAtDt[0][2], qUpAtDt[1][2],
                       R[a][1], R[a][2], M[a][0], M[a][1]);
                Cmplx pred = M[a][0]*qUpAtDt[0][3] + M[a][1]*qUpAtDt[1][3];
                Real d = cabs(pred - R[a][3]) / (cabs(R[a][3]) + Real("1e-300"));
                if (d > check) check = d;
            }
            return M;
        };
        auto residueMatrixUp = [&](const BaxterSolver& S, const Cmplx& D0,
                                   const std::vector<std::vector<Cmplx>>& qDownAtUt, Real& check) {
            /* residues of q^up at Ut_n = D0 + i n from the recursion through the zero of P_+ at D0 */
            QPair p = S.upPair(D0, S.nshift);      // q^up at D0 and D0 + i
            /* value at D0 - i from the up grid */
            Cmplx qlo[2];
            {
                const int ns = S.nshift;
                Cmplx seedLo = D0 - iu * Cmplx(Real(ns + 1), Real(0));
                Cmplx seedAt = D0 - iu * Cmplx(Real(ns), Real(0));
                Cmplx q1p = S.evalQLarge(seedLo, S.c1, S.negPhi, S.delta), q1c = S.evalQLarge(seedAt, S.c1, S.negPhi, S.delta);
                Cmplx q2p = S.evalQLarge(seedLo, S.c2, S.phi, S.delta2),   q2c = S.evalQLarge(seedAt, S.c2, S.phi, S.delta2);
                for (int n = ns - 1; n >= 1; --n) {
                    Cmplx v = D0 - iu * Cmplx(Real(n + 1), Real(0));
                    Cmplx tv = S.evalT(v); auto [Pp, Pm] = S.evalPpPm(v);
                    Cmplx q1n = (tv*q1c - Pm*q1p)/Pp, q2n = (tv*q2c - Pm*q2p)/Pp;
                    q1p = q1c; q1c = q1n; q2p = q2c; q2c = q2n;
                }
                qlo[0] = q1c; qlo[1] = q2c;
            }
            Cmplx qa[2] = {p.q1u, p.q2u};
            Cmplx tv0 = S.evalT(D0); auto [Pp0, Pm0] = S.evalPpPm(D0);
            Cmplx dPp0 = S.evalDPp(D0);
            std::vector<std::vector<Cmplx>> R(2, std::vector<Cmplx>(4));
            for (int a = 0; a < 2; ++a) {
                R[a][0] = zero;
                R[a][1] = (tv0*qa[a] - Pm0*qlo[a])/dPp0;
                for (int n = 1; n < 3; ++n) {
                    Cmplx v = D0 + iu * Cmplx(Real(n), Real(0));
                    Cmplx tv = S.evalT(v); auto [Pp, Pm] = S.evalPpPm(v);
                    R[a][n + 1] = (tv*R[a][n] - Pm*R[a][n - 1])/Pp;
                }
            }
            std::vector<std::vector<Cmplx>> M(2, std::vector<Cmplx>(2));
            check = Real(0);
            for (int a = 0; a < 2; ++a) {
                solve2(qDownAtUt[0][1], qDownAtUt[1][1], qDownAtUt[0][2], qDownAtUt[1][2],
                       R[a][1], R[a][2], M[a][0], M[a][1]);
                Cmplx pred = M[a][0]*qDownAtUt[0][3] + M[a][1]*qDownAtUt[1][3];
                Real d = cabs(pred - R[a][3]) / (cabs(R[a][3]) + Real("1e-300"));
                if (d > check) check = d;
            }
            return M;
        };

        /* ---- tail closure ---------------------------------------------------- */
        /* Stirling numbers of the second kind S2[m][j], m,j <= kSBP + 30 */
        const int mMax = kSBP + 30;
        std::vector<std::vector<Real>> S2(mMax + 1, std::vector<Real>(mMax + 1, Real(0)));
        S2[0][0] = Real(1);
        for (int m = 1; m <= mMax; ++m)
            for (int j = 1; j <= m; ++j)
                S2[m][j] = Real(j) * S2[m - 1][j] + S2[m - 1][j - 1];
        std::vector<Real> factorial(mMax + 1, Real(1));
        for (int m = 1; m <= mMax; ++m) factorial[m] = factorial[m - 1] * Real(m);
        const Real bern[11] = {Real(1), Real(1)/Real(6), Real(-1)/Real(30), Real(1)/Real(42), Real(-1)/Real(30),
                               Real(5)/Real(66), Real(-691)/Real(2730), Real(7)/Real(6), Real(-3617)/Real(510),
                               Real(43867)/Real(798), Real(-174611)/Real(330)};   // B_0, B_2, ..., B_20
        auto binomC = [&](const Cmplx& b, int m) {   // binomial(beta, m)
            Cmplx r = one;
            for (int i = 0; i < m; ++i) r = r * (b - Cmplx(Real(i), Real(0))) / Cmplx(Real(i + 1), Real(0));
            return r;
        };
        /* S(beta, N) = sum_{n>N} z^n n^beta, z = e^{i omega} != 1, by kSBP-fold summation by parts */
        auto tailSBP = [&](const Cmplx& beta, const Cmplx& z, int NN) {
            const Cmplx a(Real(NN + 1), Real(0));
            const Cmplx aBeta = cpow(a, beta);
            const Cmplx zN1 = cpow(z, Cmplx(Real(NN + 1), Real(0)));
            const Cmplx ratio = z / (one - z);
            Cmplx sum = zero, pw = one;
            for (int j = 0; j < kSBP; ++j) {
                /* (Delta^j F)(a) = a^beta sum_{m>=j} j! S2(m,j) C(beta,m) a^{-m} */
                Cmplx dj = zero, am = cpow(a, Cmplx(Real(-j), Real(0)));
                for (int m = j; m <= mMax; ++m) {
                    dj = dj + Cmplx(factorial[j] * S2[m][j], Real(0)) * binomC(beta, m) * am;
                    am = am / a;
                }
                sum = sum + pw * aBeta * dj;
                pw = pw * ratio;
            }
            return zN1 * sum / (one - z);
        };
        /* S(beta, N) at z = 1: Hurwitz zeta(-beta, N+1) by Euler--Maclaurin (beta != -1) */
        auto tailEM = [&](const Cmplx& beta, int NN) {
            const Cmplx a(Real(NN + 1), Real(0));
            const Cmplx s = zero - beta;
            Cmplx res = cpow(a, one - s) / (s - one) + cpow(a, zero - s) / Cmplx(Real(2), Real(0));
            Cmplx rising = s;                                   // (s)_{2q-1}
            for (int q = 1; q <= 10; ++q) {
                Cmplx term = Cmplx(bern[q], Real(0)) / Cmplx(factorial[2*q], Real(0)) * rising *
                             cpow(a, zero - s - Cmplx(Real(2*q - 1), Real(0)));
                res = res + term;
                rising = rising * (s + Cmplx(Real(2*q - 1), Real(0))) * (s + Cmplx(Real(2*q), Real(0)));
            }
            return res;
        };
        /* -psi(N+1) by its asymptotic series */
        auto minusDigamma = [&](int NN) {
            const Real a(NN + 1);
            Real res = -mp::log(a) + Real(1)/(Real(2)*a);
            Real ap = a*a;
            for (int q = 1; q <= 10; ++q) { res += bern[q] / (Real(2*q) * ap); ap *= a*a; }
            return Cmplx(res, Real(0));
        };
        /* fit G(n) = F_n e^{-i omega n} n^{-alpha} = sum_j c_j n^{-j} on nodes n in [N/2, N] */
        struct TailResult { Cmplx value, anomaly; Real fitResidual; };
        auto closeTail = [&](const std::vector<Cmplx>& F, int nStart, const Cmplx& omega, const Cmplx& alpha) {
            TailResult out; out.value = zero; out.anomaly = zero; out.fitResidual = Real(0);
            const int m = nFit;
            std::vector<int> nodes(m);
            std::vector<Cmplx> xi(m), G(m);
            for (int p = 0; p < m; ++p) {
                Real x = Real(1) + Real(p) / Real(m - 1);              // xi in [1, 2]
                int n = (int)mp::floor(Real(N) / x + Real("0.5")).convert_to<long>();
                if (n > N) n = N; if (n < nStart) n = nStart;
                nodes[p] = n;
                xi[p] = Cmplx(Real(N) / Real(n), Real(0));
                const Cmplx nn(Real(n), Real(0));
                G[p] = F[n] * cexp(zero - iu * omega * nn) * cpow(nn, zero - alpha);
            }
            /* Vandermonde solve for b_j (Gaussian elimination) */
            std::vector<std::vector<Cmplx>> Amat(m, std::vector<Cmplx>(m));
            for (int p = 0; p < m; ++p) { Cmplx pw = one; for (int j = 0; j < m; ++j) { Amat[p][j] = pw; pw = pw * xi[p]; } }
            std::vector<Cmplx> b = G;
            for (int col = 0; col < m; ++col) {
                int piv = col; Real best = cabs(Amat[col][col]);
                for (int r2 = col + 1; r2 < m; ++r2) if (cabs(Amat[r2][col]) > best) { best = cabs(Amat[r2][col]); piv = r2; }
                std::swap(Amat[col], Amat[piv]); std::swap(b[col], b[piv]);
                for (int r2 = col + 1; r2 < m; ++r2) {
                    Cmplx f = Amat[r2][col] / Amat[col][col];
                    for (int c2 = col; c2 < m; ++c2) Amat[r2][c2] = Amat[r2][c2] - f * Amat[col][c2];
                    b[r2] = b[r2] - f * b[col];
                }
            }
            std::vector<Cmplx> coef(m);
            for (int r2 = m - 1; r2 >= 0; --r2) {
                Cmplx s = b[r2];
                for (int c2 = r2 + 1; c2 < m; ++c2) s = s - Amat[r2][c2] * coef[c2];
                coef[r2] = s / Amat[r2][r2];
            }
            /* residual at an interior check point */
            {
                int n = (nodes[0] + nodes[1]) / 2;
                const Cmplx nn(Real(n), Real(0));
                Cmplx gx = F[n] * cexp(zero - iu * omega * nn) * cpow(nn, zero - alpha);
                Cmplx fit = zero, pw = one; Cmplx x(Real(N)/Real(n), Real(0));
                for (int j = 0; j < m; ++j) { fit = fit + coef[j] * pw; pw = pw * x; }
                out.fitResidual = cabs(fit - gx) / (cabs(gx) + Real("1e-300"));
            }
            const Cmplx z = cexp(iu * omega);
            const bool zeroPhase = cabs(z - one) < Real("1e-20");
            Cmplx Npow = one;                                    // N^j
            for (int j = 0; j < m; ++j) {
                const Cmplx cj = coef[j] * Npow;                 // c_j = b_j N^j
                const Cmplx beta = alpha - Cmplx(Real(j), Real(0));
                if (zeroPhase) {
                    if (cabs(beta + one) < Real("1e-20")) {
                        out.value = out.value + cj * minusDigamma(N);
                        out.anomaly = out.anomaly + cj;
                    } else out.value = out.value + cj * tailEM(beta, N);
                } else out.value = out.value + cj * tailSBP(beta, z, N);
                Npow = Npow * Cmplx(Real(N), Real(0));
            }
            return out;
        };

        /* ---- measure sequences on a lattice ------------------------------------- */
        /* Gamma(s + x)/Gamma(1 - s + x) as a function of x on x_n = x0 + step n  */
        auto gammaRatioSeq = [&](const Cmplx& sB, const Cmplx& x0, int step, int nMax, int nStart) {
            std::vector<Cmplx> mu(nMax + 1, zero);
            Cmplx x = x0 + Cmplx(Real(step * nStart), Real(0));
            Cmplx v = cexp(g_gamma.logGamma(sB + x) - g_gamma.logGamma(one - sB + x));
            mu[nStart] = v;
            for (int n = nStart; n < nMax; ++n) {
                if (step > 0) v = v * (sB + x) / (one - sB + x);
                else          v = v * (x - sB) / (x + sB - one);
                x = x + Cmplx(Real(step), Real(0));
                mu[n + 1] = v;
            }
            return mu;
        };

        const int nSites = ext ? J + JB : J;
        const int nPol = ext ? 4 : 2;
        const int nBlocks = nSites * 2 * nPol * 2 * (J + 1);
        std::cout << nBlocks << "\n";
        Cmplx pMeasure = zero;
        for (int b2 = 0; b2 < J; ++b2) if (measureMask & (1 << b2)) pMeasure = pMeasure + Cmplx(Real(2), Real(0)) * spin[b2] - one;
        const Cmplx phases[2] = {zero - phi, phi};          // omega of q_1, q_2 for dir = +1 (unit step +i)
        const Cmplx phasesB[2] = {zero - phiB, phiB};
        const Cmplx deltasA[2] = {SA.delta, SA.delta2}, deltasB[2] = {SB.delta, SB.delta2};

        auto sameC = [&](const Cmplx& a, const Cmplx& b) { return cabs(a - b) < Real("1e-30"); };
        const std::vector<std::vector<Cmplx>> zeroM(2, std::vector<Cmplx>(2, zero));
        for (int site = 0; site < nSites; ++site) {
            const bool onB = site >= J;
            const int k = onB ? site - J : site;
            const Cmplx sk = onB ? spinB[k] : spin[k], thk = onB ? thetaB[k] : theta[k];
            const Cmplx D0 = thk - iu * sk, U0 = thk + iu * sk;
            bool ownA = false, ownB = false;
            for (int b = 0; b < J; ++b)  if (sameC(theta[b], thk) && sameC(spin[b], sk))   ownA = true;
            for (int b = 0; b < JB; ++b) if (sameC(thetaB[b], thk) && sameC(spinB[b], sk)) ownB = true;
            int maskIdx = -1;               /* the measure factor sitting at this site, if any */
            for (int b = 0; b < J; ++b)
                if ((measureMask & (1 << b)) && sameC(theta[b], thk) && sameC(spin[b], sk)) maskIdx = b;
            if (!ext) {                      /* single chain: index-based, exactly as before */
                ownA = ownB = true;
                maskIdx = (measureMask & (1 << k)) ? k : -1;
            }
            const bool poleSiteInMeasure = maskIdx >= 0;
            /* value sequences */
            auto qAdD  = towerValues(SA, 0, D0, -1), qAuD  = towerValues(SA, 1, D0, -1);
            auto qBdD  = towerValues(SB, 0, D0, -1), qBuD  = towerValues(SB, 1, D0, -1);
            auto qAdUt = towerValues(SA, 0, D0, +1), qBdUt = towerValues(SB, 0, D0, +1);
            auto qAdU  = towerValues(SA, 0, U0, +1), qAuU  = towerValues(SA, 1, U0, +1);
            auto qBdU  = towerValues(SB, 0, U0, +1), qBuU  = towerValues(SB, 1, U0, +1);
            auto qAuDt = towerValues(SA, 1, U0, -1), qBuDt = towerValues(SB, 1, U0, -1);
            if (std::getenv("BAX_DEBUG")) {
                auto show = [&](const char* name, const std::vector<std::vector<Cmplx>>& q) {
                    std::cerr << name;
                    for (int n : {0, 1, 2, 3, 100, N}) std::cerr << "  n=" << n << ": " << q[0][n].re.str(8) << (q[0][n].im < 0 ? "" : "+") << q[0][n].im.str(8) << "i |" << q[1][n].re.str(8) << (q[1][n].im < 0 ? "" : "+") << q[1][n].im.str(8) << "i";
                    std::cerr << "\n";
                };
                show("qA down at D_n ", qAdD); show("qA up at D_n   ", qAuD);
                show("qB down at D_n ", qBdD); show("qB up at D_n   ", qBuD);
                show("qA down at Ut_n", qAdUt); show("qB down at Ut_n", qBdUt);
                show("qA down at U_n ", qAdU); show("qA up at U_n   ", qAuU);
                show("qA up at Dt_n  ", qAuDt); show("qB up at Dt_n  ", qBuDt);
            }
            Real chkA1(0), chkA2(0), chkB1(0), chkB2(0);
            /* a state has residues only on the towers of the sites it owns */
            auto MDA = ownA ? residueMatrixDown(SA, U0, qAuDt, chkA1) : zeroM;   // Res q^{A down} at U0 - i n = MDA . q^{A up}
            auto MDB = ownB ? residueMatrixDown(SB, U0, qBuDt, chkB1) : zeroM;
            auto MUA = ownA ? residueMatrixUp(SA, D0, qAdUt, chkA2) : zeroM;     // Res q^{A up} at D0 + i n = MUA . q^{A down}
            auto MUB = ownB ? residueMatrixUp(SB, D0, qBdUt, chkB2) : zeroM;
            /* on the lower lattices the natural (single-phase) solutions are the q^up,
               on the upper lattices the q^down; express the other one through them:
                 q^down_i(D_n) = sum_l MAD[i][l] q^up_l(D_n),   q^up_j(U_n) = sum_l MAU[j][l] q^down_l(U_n) */
            auto basisMatrix = [&](const std::vector<std::vector<Cmplx>>& target, const std::vector<std::vector<Cmplx>>& basis) {
                std::vector<std::vector<Cmplx>> M(2, std::vector<Cmplx>(2));
                for (int a = 0; a < 2; ++a)
                    solve2(basis[0][0], basis[1][0], basis[0][1], basis[1][1], target[a][0], target[a][1], M[a][0], M[a][1]);
                return M;
            };
            auto MAD = basisMatrix(qAdD, qAuD), MBD = basisMatrix(qBdD, qBuD);
            auto MAU = basisMatrix(qAuU, qAdU), MBU = basisMatrix(qBuU, qBdU);
            /* q^down on the shadow lower lattice, needed by the value sums for a state
               that does not own this site (it is regular there) */
            auto MADt = zeroM, MBDt = zeroM;
            if (ext) {
                if (!ownA) MADt = basisMatrix(towerValues(SA, 0, U0, -1), qAuDt);
                if (!ownB) MBDt = basisMatrix(towerValues(SB, 0, U0, -1), qBuDt);
            }
            std::cerr << "baxter_solver mode 9: site " << (onB ? "B" : "") << k + 1 << " residue-matrix periodicity checks "
                      << chkA1.str(3) << " " << chkB1.str(3) << " " << chkA2.str(3) << " " << chkB2.str(3) << "\n";
            /* measure sequences */
            std::vector<Cmplx> rDown(N + 1), rUp(N + 1);
            {
                Cmplx r0 = iu * cexp(zero - g_gamma.logGamma(one - Cmplx(Real(2), Real(0)) * sk));
                rDown[0] = r0; rUp[0] = zero - r0;
                for (int n = 0; n < N; ++n) {
                    Cmplx f = (Cmplx(Real(2), Real(0)) * sk + Cmplx(Real(n), Real(0))) / Cmplx(Real(n + 1), Real(0));
                    rDown[n + 1] = rDown[n] * f; rUp[n + 1] = rUp[n] * f;
                }
            }
            std::vector<Cmplx> muOL(N + 1, one), muSU(N + 1, one), muOU(N + 1, one), muSL(N + 1, one);
            for (int b2 = 0; b2 < J; ++b2) {
                if (!(measureMask & (1 << b2))) continue;
                const Cmplx sB = spin[b2], dth = thk - theta[b2];
                if (b2 != maskIdx) {
                    auto m1 = gammaRatioSeq(sB, zero - iu * dth - sk, -1, N, 0);   // mu^down_b at D_n
                    auto m2 = gammaRatioSeq(sB, iu * dth - sk, -1, N, 0);          // mu^up_b at U_n
                    for (int n = 0; n <= N; ++n) { muOL[n] = muOL[n] * m1[n]; muOU[n] = muOU[n] * m2[n]; }
                }
                auto m3 = gammaRatioSeq(sB, zero - iu * dth - sk, +1, N, 1);    // mu^down_b at D0 + i n, n >= 1
                auto m4 = gammaRatioSeq(sB, iu * dth - sk, +1, N, 1);           // mu^up_b at U0 - i n,  n >= 1
                for (int n = 0; n <= N; ++n) { muSU[n] = muSU[n] * m3[n]; muSL[n] = muSL[n] * m4[n]; }
            }
            for (int n = 0; n <= N; ++n) {
                muOL[n] = poleSiteInMeasure ? muOL[n] * rDown[n] : zero;
                muOU[n] = poleSiteInMeasure ? muOU[n] * rUp[n] : zero;
            }
            /* plain measure VALUES on the two lower lattices (extension only):
               muVDd = mu^down on D_n, muVDu = mu^up on D_n, muVTd = mu^down on Dt_n,
               muVTu = mu^up on Dt_n (= muSL).  mu^down has a pole at its own site on D_n
               and a zero on Dt_n; those entries are not used (the WL side forbids them). */
            std::vector<Cmplx> muVDd(N + 1, one), muVDu(N + 1, one), muVTd(N + 1, one);
            if (ext) for (int b2 = 0; b2 < J; ++b2) {
                if (!(measureMask & (1 << b2))) continue;
                const Cmplx sB = spin[b2], dth = thk - theta[b2];
                auto mu1 = gammaRatioSeq(sB, iu * dth + sk, +1, N, 0);          // mu^up_b at D_n
                for (int n = 0; n <= N; ++n) muVDu[n] = muVDu[n] * mu1[n];
                if (b2 == maskIdx) {
                    for (int n = 0; n <= N; ++n) { muVDd[n] = zero; muVTd[n] = zero; }
                } else {
                    auto mu2 = gammaRatioSeq(sB, zero - iu * dth - sk, -1, N, 0); // mu^down_b at D_n
                    auto mu3 = gammaRatioSeq(sB, zero - iu * dth + sk, -1, N, 1); // mu^down_b at Dt_n
                    for (int n = 0; n <= N; ++n) { muVDd[n] = muVDd[n] * mu2[n]; muVTd[n] = muVTd[n] * mu3[n]; }
                }
            }

            /* generic value-value sum on a lattice: returns value + anomaly + fit residual */
            auto valueSum = [&](const std::vector<Cmplx>& mu, const Cmplx& uc, int dir, int nStart, int r,
                                const std::vector<Cmplx>& f, const Cmplx& omF, const Cmplx& alF,
                                const std::vector<Cmplx>& g, const Cmplx& omG, const Cmplx& alG) {
                std::vector<Cmplx> F(N + 1, zero);
                Cmplx partial = zero;
                for (int n = nStart; n <= N; ++n) {
                    const Cmplx u = uc + Cmplx(Real(0), Real(dir * n));
                    Cmplx term = mu[n] * f[n] * g[n];
                    for (int p = 0; p < r; ++p) term = term * u;
                    F[n] = term; partial = partial + term;
                }
                const Cmplx omega = omF + omG;
                const Cmplx alpha = alF + alG + pMeasure + Cmplx(Real(r), Real(0));
                TailResult t = closeTail(F, nStart, omega, alpha);
                TailResult out; out.value = partial + t.value; out.anomaly = t.anomaly; out.fitResidual = t.fitResidual;
                return out;
            };
            auto omegaOf = [&](const Cmplx phs[2], int a, int dir) { return Cmplx(Real(dir), Real(0)) * phs[a]; };

            for (int meas = 0; meas < 2; ++meas)
              for (int pol = 0; pol < nPol; ++pol)
                for (int qs = 0; qs < 2; ++qs)
                  for (int r = 0; r <= J; ++r) {
                    Cmplx val[2][2], ano[2][2];
                    Real worstFit(0);
                    auto record = [&](int i, int j, const TailResult& t) {
                        val[i][j] = t.value; ano[i][j] = t.anomaly;
                        if (t.fitResidual > worstFit) worstFit = t.fitResidual;
                    };
                    if (pol >= 2) {
                        /* value sums on the lower lattices (extension) */
                        const bool onD = (pol == 2);
                        const std::vector<Cmplx>& mu = onD ? (meas == 0 ? muVDd : muVDu) : (meas == 0 ? muVTd : muSL);
                        const Cmplx uc = onD ? D0 : U0;
                        const int nStart = onD ? 0 : 1;
                        const auto& qAu = onD ? qAuD : qAuDt;
                        const auto& qBu = onD ? qBuD : qBuDt;
                        const auto& MAx = onD ? MAD : MADt;
                        const auto& MBx = onD ? MBD : MBDt;
                        Cmplx V[2][2]; Cmplx An[2][2];
                        for (int l = 0; l < 2; ++l) for (int m2 = 0; m2 < 2; ++m2) {
                            TailResult t = valueSum(mu, uc, -1, nStart, r, qAu[l], omegaOf(phases, l, -1), deltasA[l],
                                                    qBu[m2], omegaOf(phasesB, m2, -1), deltasB[m2]);
                            V[l][m2] = t.value; An[l][m2] = t.anomaly; if (t.fitResidual > worstFit) worstFit = t.fitResidual;
                        }
                        for (int i = 0; i < 2; ++i) for (int j = 0; j < 2; ++j) {
                            if (qs == 0) {   /* q^{A down}_i = MAx . q^{A up},  q^{B up}_j */
                                val[i][j] = MAx[i][0]*V[0][j] + MAx[i][1]*V[1][j];
                                ano[i][j] = MAx[i][0]*An[0][j] + MAx[i][1]*An[1][j];
                            } else {         /* q^{A up}_i,  q^{B down}_j = MBx . q^{B up} */
                                val[i][j] = V[i][0]*MBx[j][0] + V[i][1]*MBx[j][1];
                                ano[i][j] = An[i][0]*MBx[j][0] + An[i][1]*MBx[j][1];
                            }
                        }
                    } else if (meas == 0 && pol == 0) {
                        /* ordinary lower tower D_n: natural solutions are q^{A up}, q^{B up} */
                        Cmplx V[2][2]; Cmplx An[2][2];
                        for (int l = 0; l < 2; ++l) for (int m2 = 0; m2 < 2; ++m2) {
                            TailResult t = valueSum(muOL, D0, -1, 0, r, qAuD[l], omegaOf(phases, l, -1), deltasA[l],
                                                    qBuD[m2], omegaOf(phasesB, m2, -1), deltasB[m2]);
                            V[l][m2] = t.value; An[l][m2] = t.anomaly; if (t.fitResidual > worstFit) worstFit = t.fitResidual;
                        }
                        for (int i = 0; i < 2; ++i) for (int j = 0; j < 2; ++j) {
                            if (qs == 0) {   /* q^{A down}_i = MAD . q^{A up},  q^{B up}_j natural */
                                val[i][j] = MAD[i][0]*V[0][j] + MAD[i][1]*V[1][j];
                                ano[i][j] = MAD[i][0]*An[0][j] + MAD[i][1]*An[1][j];
                            } else {         /* q^{A up}_i natural,  q^{B down}_j = MBD . q^{B up} */
                                val[i][j] = V[i][0]*MBD[j][0] + V[i][1]*MBD[j][1];
                                ano[i][j] = An[i][0]*MBD[j][0] + An[i][1]*MBD[j][1];
                            }
                        }
                    } else if (meas == 0 && pol == 1) {
                        /* shadow upper tower Ut_n = D0 + i n, n >= 1: poles of q^up */
                        if (qs == 0) {
                            /* q^{A down}_i (regular) x Res q^{B up}_j = sum_l MUB[j][l] q^{B down}_l */
                            Cmplx V[2][2]; Cmplx An[2][2];
                            for (int i = 0; i < 2; ++i) for (int l = 0; l < 2; ++l) {
                                TailResult t = valueSum(muSU, D0, +1, 1, r, qAdUt[i], omegaOf(phases, i, +1), deltasA[i],
                                                        qBdUt[l], omegaOf(phasesB, l, +1), deltasB[l]);
                                V[i][l] = t.value; An[i][l] = t.anomaly; if (t.fitResidual > worstFit) worstFit = t.fitResidual;
                            }
                            for (int i = 0; i < 2; ++i) for (int j = 0; j < 2; ++j) {
                                val[i][j] = V[i][0]*MUB[j][0] + V[i][1]*MUB[j][1];
                                ano[i][j] = An[i][0]*MUB[j][0] + An[i][1]*MUB[j][1];
                            }
                        } else {
                            /* Res q^{A up}_i = sum_l MUA[i][l] q^{A down}_l  x  q^{B down}_j (regular) */
                            Cmplx V[2][2]; Cmplx An[2][2];
                            for (int l = 0; l < 2; ++l) for (int j = 0; j < 2; ++j) {
                                TailResult t = valueSum(muSU, D0, +1, 1, r, qAdUt[l], omegaOf(phases, l, +1), deltasA[l],
                                                        qBdUt[j], omegaOf(phasesB, j, +1), deltasB[j]);
                                V[l][j] = t.value; An[l][j] = t.anomaly; if (t.fitResidual > worstFit) worstFit = t.fitResidual;
                            }
                            for (int i = 0; i < 2; ++i) for (int j = 0; j < 2; ++j) {
                                val[i][j] = MUA[i][0]*V[0][j] + MUA[i][1]*V[1][j];
                                ano[i][j] = MUA[i][0]*An[0][j] + MUA[i][1]*An[1][j];
                            }
                        }
                    } else if (meas == 1 && pol == 1) {
                        /* ordinary upper tower U_n: natural solutions are q^{A down}, q^{B down} */
                        Cmplx V[2][2]; Cmplx An[2][2];
                        for (int l = 0; l < 2; ++l) for (int m2 = 0; m2 < 2; ++m2) {
                            TailResult t = valueSum(muOU, U0, +1, 0, r, qAdU[l], omegaOf(phases, l, +1), deltasA[l],
                                                    qBdU[m2], omegaOf(phasesB, m2, +1), deltasB[m2]);
                            V[l][m2] = t.value; An[l][m2] = t.anomaly; if (t.fitResidual > worstFit) worstFit = t.fitResidual;
                        }
                        for (int i = 0; i < 2; ++i) for (int j = 0; j < 2; ++j) {
                            if (qs == 0) {   /* q^{A down}_i natural,  q^{B up}_j = MBU . q^{B down} */
                                val[i][j] = V[i][0]*MBU[j][0] + V[i][1]*MBU[j][1];
                                ano[i][j] = An[i][0]*MBU[j][0] + An[i][1]*MBU[j][1];
                            } else {         /* q^{A up}_i = MAU . q^{A down},  q^{B down}_j natural */
                                val[i][j] = MAU[i][0]*V[0][j] + MAU[i][1]*V[1][j];
                                ano[i][j] = MAU[i][0]*An[0][j] + MAU[i][1]*An[1][j];
                            }
                        }
                    } else {
                        /* shadow lower tower Dt_n = U0 - i n, n >= 1: poles of q^down */
                        if (qs == 0) {
                            /* Res q^{A down}_i = sum_l MDA[i][l] q^{A up}_l  x  q^{B up}_j */
                            Cmplx V[2][2]; Cmplx An[2][2];
                            for (int l = 0; l < 2; ++l) for (int j = 0; j < 2; ++j) {
                                TailResult t = valueSum(muSL, U0, -1, 1, r, qAuDt[l], omegaOf(phases, l, -1), deltasA[l],
                                                        qBuDt[j], omegaOf(phasesB, j, -1), deltasB[j]);
                                V[l][j] = t.value; An[l][j] = t.anomaly; if (t.fitResidual > worstFit) worstFit = t.fitResidual;
                            }
                            for (int i = 0; i < 2; ++i) for (int j = 0; j < 2; ++j) {
                                val[i][j] = MDA[i][0]*V[0][j] + MDA[i][1]*V[1][j];
                                ano[i][j] = MDA[i][0]*An[0][j] + MDA[i][1]*An[1][j];
                            }
                        } else {
                            /* q^{A up}_i (regular) x Res q^{B down}_j = sum_l MDB[j][l] q^{B up}_l */
                            Cmplx V[2][2]; Cmplx An[2][2];
                            for (int i = 0; i < 2; ++i) for (int l = 0; l < 2; ++l) {
                                TailResult t = valueSum(muSL, U0, -1, 1, r, qAuDt[i], omegaOf(phases, i, -1), deltasA[i],
                                                        qBuDt[l], omegaOf(phasesB, l, -1), deltasB[l]);
                                V[i][l] = t.value; An[i][l] = t.anomaly; if (t.fitResidual > worstFit) worstFit = t.fitResidual;
                            }
                            for (int i = 0; i < 2; ++i) for (int j = 0; j < 2; ++j) {
                                val[i][j] = V[i][0]*MDB[j][0] + V[i][1]*MDB[j][1];
                                ano[i][j] = An[i][0]*MDB[j][0] + An[i][1]*MDB[j][1];
                            }
                        }
                    }
                    for (int i = 0; i < 2; ++i) for (int j = 0; j < 2; ++j) writeCmplx(std::cout, val[i][j], Ndig);
                    for (int i = 0; i < 2; ++i) for (int j = 0; j < 2; ++j) writeCmplx(std::cout, ano[i][j], Ndig);
                    static const char* polName[4] = {"down", "up", "valuesOrdinary", "valuesShadow"};
                    std::cerr << "  site " << (onB ? "B" : "") << k + 1 << " meas " << (meas ? "up" : "down") << " poles " << polName[pol]
                              << " qs " << (qs ? "updown" : "downup") << " r " << r << " worst fit residual " << worstFit.str(3) << "\n";
                  }
        }
    }
    else if (mode == 6) {
        // ═══════════════════════════════════════════════════════════════════
        // Mode 6: Newton solver for on-shell gluing condition
        //   Γ · Ω(u; φ, h, a) = Transpose[Γ · Ω̇(u; -φ, h+S, adot)]
        //   where Γ = diag(1, c), c is a constant.
        //
        // Input (after chain header):
        //   S (integer spin)
        //   aFree[0..J-2]     (J-1 complex initial guesses, undotted)
        //   aFreeDot[0..J-2]  (J-1 complex initial guesses, dotted)
        //   c                 (initial cGamma)
        //   nEqPts u_1..u_nEqPts  (evaluation points in strip 0<Im<1)
        //   maxIter targetPrec fdEps
        // ═══════════════════════════════════════════════════════════════════

        int spinS;
        std::cin >> spinS;

        int nStored = J - 1; // protocol retains {a0,...,a_{J-2}}
        bool zeroTwist = BaxterSolver::isZero(phi);
        int nFree = zeroTwist ? std::max(0, J - 2) : nStored;
        std::vector<Cmplx> aFree(nStored), aFreeDot(nStored);
        for (int n = 0; n < nStored; ++n) aFree[n] = readCmplx(std::cin);
        for (int n = 0; n < nStored; ++n) aFreeDot[n] = readCmplx(std::cin);
        Cmplx cGamma = readCmplx(std::cin);

        int nEqPts;
        std::cin >> nEqPts;
        std::vector<Cmplx> uPts(nEqPts);
        for (int k = 0; k < nEqPts; ++k) uPts[k] = readCmplx(std::cin);

        int maxIter;
        std::cin >> maxIter;
        std::string sPrec, sEps;
        std::cin >> sPrec >> sEps;
        Real targetPrec(sPrec);
        Real fdEps(sEps);

        // Dotted twist.  On the Euclidean slice the dotted problem carries
        //   phiDot = -conj(phi),   NOT merely -phi
        // (the two agree only for a real twist).  Only the complex-twist path
        // uses the conjugate, so ComplexTwist -> False keeps the old behaviour.
        Cmplx phiDot = g_useCT ? Cmplx(-phi.re, phi.im)
                               : Cmplx(Real(0), Real(0)) - phi;
        Cmplx hDot = hVal + Cmplx(Real(spinS), Real(0));
        if (zeroTwist && J >= 2) {
            aFree[J - 2] = BaxterSolver::untwistedCasimirCoeff(hVal, theta, spin);
            aFreeDot[J - 2] = BaxterSolver::untwistedCasimirCoeff(hDot, theta, spin);
        }

        // Total unknowns: nFree (genuinely free a) + nFree (adot) + 1 (c).
        int nVars = 2 * nFree + 1;

        // We take nEq = min(nVars, 4*nEqPts) equations.
        // From each u-point we get 4 components: (1,1), (1,2), (2,1), (2,2).
        // We select equations in order: all 4 from each point until we have enough.
        int nEq = std::min(nVars, 4 * nEqPts);

        // Pack/unpack parameter vector x = {a[0],...,a[nFree-1], adot[0],...,adot[nFree-1], c}
        auto packX = [&]() -> std::vector<Cmplx> {
            std::vector<Cmplx> x(nVars);
            for (int i = 0; i < nFree; ++i) x[i] = aFree[i];
            for (int i = 0; i < nFree; ++i) x[nFree + i] = aFreeDot[i];
            x[2*nFree] = cGamma;
            return x;
        };

        auto unpackX = [&](const std::vector<Cmplx>& x) {
            for (int i = 0; i < nFree; ++i) aFree[i] = x[i];
            for (int i = 0; i < nFree; ++i) aFreeDot[i] = x[nFree + i];
            cGamma = x[2*nFree];
        };

        // Compute residual: Γ·Ω - (Γ·Ω̇)^T  with Γ=diag(1,c)
        // Returns vector of nEq complex residuals
        // Chain data remain fixed throughout Newton. Perturbing one sector
        // cannot change the other sector's Omega; perturbing c changes neither.
        BaxterSolver sol, solDot;
        sol.initChain(J, maxN, nshift, Ndig, theta, spin);
        solDot.initChain(J, maxN, nshift, Ndig, theta, spin);
        auto computeUndotted = [&](const std::vector<Cmplx>& af) {
            sol.setup(phi, hVal, af);
            return sol.computeOmegaAt(uPts);
        };
        auto computeDotted = [&](const std::vector<Cmplx>& af) {
            solDot.setup(phiDot, hDot, af);
            return solDot.computeOmegaAt(uPts);
        };
        auto residualFromOmega = [&](const std::vector<OmegaVal>& om,
                                      const std::vector<OmegaVal>& omDot) {

            // Gluing: Γ·Ω = (Γ·Ω̇)^T
            // (Γ·Ω)_ij = Γ_ii * Ω_ij = {Ω_1j, c*Ω_2j}
            // ((Γ·Ω̇)^T)_ij = (Γ·Ω̇)_ji = Γ_jj * Ω̇_ji = {Ω̇_1i, c*Ω̇_2i}_j
            //   (1,1): Ω_11 - Ω̇_11 = 0
            //   (1,2): Ω_12 - c*Ω̇_21 = 0
            //   (2,1): c*Ω_21 - Ω̇_12 = 0
            //   (2,2): c*Ω_22 - c*Ω̇_22 = 0  →  Ω_22 - Ω̇_22 = 0
            std::vector<Cmplx> F;
            F.reserve(4 * nEqPts);
            for (int k = 0; k < nEqPts; ++k) {
                F.push_back(om[k].O11 - omDot[k].O11);
                F.push_back(om[k].O12 - cGamma * omDot[k].O21);
                F.push_back(cGamma * om[k].O21 - omDot[k].O12);
                F.push_back(om[k].O22 - omDot[k].O22);
            }
            F.resize(nEq);  // trim to nEq equations
            return F;
        };

        auto computeResidual = [&]() {
            return residualFromOmega(computeUndotted(aFree), computeDotted(aFreeDot));
        };

        // ─── Newton loop ───
        Real residNorm;
        int iter;
        for (iter = 0; iter < maxIter; ++iter) {
            const auto omBase = computeUndotted(aFree);
            const auto omDotBase = computeDotted(aFreeDot);
            auto F0 = residualFromOmega(omBase, omDotBase);

            // Check convergence
            residNorm = Real(0);
            for (auto& f : F0) {
                Real v = cabs(f);
                if (v > residNorm) residNorm = v;
            }
            if (residNorm < targetPrec) break;

            // Finite-difference Jacobian
            auto x0 = packX();
            std::vector<std::vector<Cmplx>> Jac(nEq, std::vector<Cmplx>(nVars));
            for (int j = 0; j < nVars; ++j) {
                auto xp = x0;
                xp[j] = xp[j] + Cmplx(fdEps, Real(0));
                unpackX(xp);
                auto Fp = j < nFree
                    ? residualFromOmega(computeUndotted(aFree), omDotBase)
                    : j < 2*nFree
                        ? residualFromOmega(omBase, computeDotted(aFreeDot))
                        : residualFromOmega(omBase, omDotBase);
                for (int i = 0; i < nEq; ++i)
                    Jac[i][j] = (Fp[i] - F0[i]) / Cmplx(fdEps, Real(0));
            }
            unpackX(x0);  // restore

            // Solve J·δx = -F0
            auto negF = F0;
            for (auto& f : negF) f = -f;
            auto dx = solveLU(Jac, negF);

            // Update
            auto xNew = x0;
            for (int j = 0; j < nVars; ++j) xNew[j] = xNew[j] + dx[j];
            unpackX(xNew);
        }

        // Final residual
        auto Ffinal = computeResidual();
        residNorm = Real(0);
        for (auto& f : Ffinal) {
            Real v = cabs(f);
            if (v > residNorm) residNorm = v;
        }

        // Output
        std::cout << iter << "\n";
        writeCmplx(std::cout, Cmplx(residNorm, Real(0)), Ndig);
        for (int i = 0; i < nStored; ++i) writeCmplx(std::cout, aFree[i], Ndig);
        for (int i = 0; i < nStored; ++i) writeCmplx(std::cout, aFreeDot[i], Ndig);
        writeCmplx(std::cout, cGamma, Ndig);
        // Also output all 4*nEqPts residual components for the check
        for (auto& f : Ffinal) writeCmplx(std::cout, f, Ndig);
    }
    else if (mode == 7) {
        // ═══════════════════════════════════════════════════════════════════
        // Mode 7: Levenberg-Marquardt with analytic c elimination
        //
        // Key ideas:
        //  1. c elimination: for fixed (aFree, aFreeDot), the gluing equations
        //     are linear in c.  We solve c = argmin ||F(c)||² analytically.
        //  2. CR trick: F is analytic in each parameter, so ∂F/∂(Im z_k) = i·∂F/∂(Re z_k).
        //     Only one real FD perturbation per parameter needed for the full complex Jacobian.
        //  3. LM: (J†J + λI) δz = -J†F, λ adapted per iteration.
        //
        // Input protocol: same as mode 6.
        // Output format: same as mode 6 (nIter, residNorm, aFree, aFreeDot, c, residuals).
        //   Residuals: all 4*nEqPts components (not truncated).
        // ═══════════════════════════════════════════════════════════════════

        int spinS;
        std::cin >> spinS;

        int nStored = J - 1;
        bool zeroTwist = BaxterSolver::isZero(phi);
        int nFree = zeroTwist ? std::max(0, J - 2) : nStored;
        std::vector<Cmplx> aFree(nStored), aFreeDot(nStored);
        for (int n = 0; n < nStored; ++n) aFree[n] = readCmplx(std::cin);
        for (int n = 0; n < nStored; ++n) aFreeDot[n] = readCmplx(std::cin);
        readCmplx(std::cin);  // cGammaInit — ignored, c is solved analytically

        int nEqPts;
        std::cin >> nEqPts;
        std::vector<Cmplx> uPts(nEqPts);
        for (int k = 0; k < nEqPts; ++k) uPts[k] = readCmplx(std::cin);

        int maxIter;
        std::cin >> maxIter;
        std::string sPrec, sEps;
        std::cin >> sPrec >> sEps;
        Real targetPrec(sPrec);
        Real fdEps(sEps);

        // Dotted twist.  On the Euclidean slice the dotted problem carries
        //   phiDot = -conj(phi),   NOT merely -phi
        // (the two agree only for a real twist).  Only the complex-twist path
        // uses the conjugate, so ComplexTwist -> False keeps the old behaviour.
        Cmplx phiDot = g_useCT ? Cmplx(-phi.re, phi.im)
                               : Cmplx(Real(0), Real(0)) - phi;
        Cmplx hDot = hVal + Cmplx(Real(spinS), Real(0));
        if (zeroTwist && J >= 2) {
            aFree[J - 2] = BaxterSolver::untwistedCasimirCoeff(hVal, theta, spin);
            aFreeDot[J - 2] = BaxterSolver::untwistedCasimirCoeff(hDot, theta, spin);
        }

        // Reduced unknowns contain only genuinely free transfer charges in
        // each sector; at zero twist the Casimir entry is excluded.  c is
        // eliminated analytically.
        int nVars = 2 * nFree;
        int nEq   = 4 * nEqPts;  // use ALL equations

        BaxterSolver sol, solDot;
        sol.initChain(J, maxN, nshift, Ndig, theta, spin);
        solDot.initChain(J, maxN, nshift, Ndig, theta, spin);
        auto computeUndotted = [&](const std::vector<Cmplx>& af) {
            sol.setup(phi, hVal, af);
            return sol.computeOmegaAt(uPts);
        };
        auto computeDotted = [&](const std::vector<Cmplx>& afd) {
            solDot.setup(phiDot, hDot, afd);
            return solDot.computeOmegaAt(uPts);
        };
        auto computeOmegaPair = [&](const std::vector<Cmplx>& af,
                                     const std::vector<Cmplx>& afd) {
            return std::make_pair(computeUndotted(af), computeDotted(afd));
        };

        // c_opt = (Σ_k conj(Ω̇₂₁[k])·Ω₁₂[k] + conj(Ω₂₁[k])·Ω̇₁₂[k])
        //         / (Σ_k |Ω̇₂₁[k]|² + |Ω₂₁[k]|²)
        auto solveCopt = [&](const std::vector<OmegaVal>& om,
                              const std::vector<OmegaVal>& omDot) -> Cmplx
        {
            Cmplx num = {Real(0), Real(0)};
            Real  den = Real(0);
            for (int k = 0; k < nEqPts; ++k) {
                // conj(Ω̇₂₁)·Ω₁₂
                num = num + Cmplx(omDot[k].O21.re, -omDot[k].O21.im) * om[k].O12;
                // conj(Ω₂₁)·Ω̇₁₂
                num = num + Cmplx(om[k].O21.re, -om[k].O21.im) * omDot[k].O12;
                den = den + omDot[k].O21.re*omDot[k].O21.re + omDot[k].O21.im*omDot[k].O21.im
                          + om[k].O21.re*om[k].O21.re + om[k].O21.im*om[k].O21.im;
            }
            if (den == Real(0)) return {Real(0), Real(0)};
            return num / Cmplx(den, Real(0));
        };

        // Compute full residual with c analytically eliminated.
        // Returns (F_vec of length nEq, c_opt).
        auto residualFromOmega = [&](const std::vector<OmegaVal>& om,
                                      const std::vector<OmegaVal>& omDot)
            -> std::pair<std::vector<Cmplx>, Cmplx>
        {
            Cmplx c = solveCopt(om, omDot);
            std::vector<Cmplx> F;
            F.reserve(nEq);
            for (int k = 0; k < nEqPts; ++k) {
                F.push_back(om[k].O11 - omDot[k].O11);
                F.push_back(om[k].O12 - c * omDot[k].O21);
                F.push_back(c * om[k].O21 - omDot[k].O12);
                F.push_back(om[k].O22 - omDot[k].O22);
            }
            return {F, c};
        };

        auto computeResidualReduced = [&](const std::vector<Cmplx>& af,
                                           const std::vector<Cmplx>& afd) {
            auto [om, omDot] = computeOmegaPair(af, afd);
            return residualFromOmega(om, omDot);
        };

        // Norm squared of complex vector
        auto normSq = [&](const std::vector<Cmplx>& v) -> Real {
            Real s = Real(0);
            for (const auto& x : v) s = s + x.re*x.re + x.im*x.im;
            return s;
        };

        // Max |component| of complex vector
        auto maxAbs = [&](const std::vector<Cmplx>& v) -> Real {
            Real m = Real(0);
            for (const auto& x : v) { Real a = cabs(x); if (a > m) m = a; }
            return m;
        };

        // Solve LM normal equations: (J†J + λI) δz = -J†F
        // J: nEq×nVars complex;  F: nEq complex.
        auto solveLMStep = [&](const std::vector<std::vector<Cmplx>>& Jac,
                                const std::vector<Cmplx>& F,
                                const Real& lam) -> std::vector<Cmplx>
        {
            std::vector<std::vector<Cmplx>> A(nVars, std::vector<Cmplx>(nVars));
            std::vector<Cmplx> b(nVars);
            for (int k = 0; k < nVars; ++k) {
                for (int l = 0; l < nVars; ++l) {
                    Cmplx s = {Real(0), Real(0)};
                    for (int i = 0; i < nEq; ++i)
                        s = s + Cmplx(Jac[i][k].re, -Jac[i][k].im) * Jac[i][l];
                    A[k][l] = s;
                }
                A[k][k].re = A[k][k].re + lam;
                Cmplx sb = {Real(0), Real(0)};
                for (int i = 0; i < nEq; ++i)
                    sb = sb + Cmplx(Jac[i][k].re, -Jac[i][k].im) * F[i];
                b[k] = -sb;
            }
            return solveLU(A, b);
        };

        // Pack z = [aFree, aFreeDot]
        auto packZ = [&]() -> std::vector<Cmplx> {
            std::vector<Cmplx> z(nVars);
            for (int i = 0; i < nFree; ++i) z[i]        = aFree[i];
            for (int i = 0; i < nFree; ++i) z[nFree + i] = aFreeDot[i];
            return z;
        };

        auto unpackZ = [&](const std::vector<Cmplx>& z) {
            for (int i = 0; i < nFree; ++i) aFree[i]    = z[i];
            for (int i = 0; i < nFree; ++i) aFreeDot[i] = z[nFree + i];
        };

        // ─── LM loop ───
        Real lambda = Real(1);  // initialised from first Jacobian
        bool lambdaInit = false;
        Cmplx cOpt = {Real(0), Real(0)};
        Real residNorm = Real(0);
        int iter = 0;

        // When nVars == 0 there are no parameters to optimise; c is the only
        // unknown and is already eliminated analytically inside computeResidualReduced.
        // Skip the loop entirely to avoid maxIter redundant grid rebuilds.
        if (nVars == 0) {
            auto [Fonly, cOnly] = computeResidualReduced(aFree, aFreeDot);
            residNorm = maxAbs(Fonly);
            cOpt = cOnly;
            // Output
            std::cout << 0 << "\n";
            writeCmplx(std::cout, Cmplx(residNorm, Real(0)), Ndig);
            for (int i = 0; i < nStored; ++i) writeCmplx(std::cout, aFree[i], Ndig);
            for (int i = 0; i < nStored; ++i) writeCmplx(std::cout, aFreeDot[i], Ndig);
            writeCmplx(std::cout, cOpt, Ndig);
            for (const auto& f : Fonly) writeCmplx(std::cout, f, Ndig);
        } else {

        for (iter = 0; iter < maxIter; ++iter) {
            const auto [omBase, omDotBase] = computeOmegaPair(aFree, aFreeDot);
            auto [Fbase, cBase] = residualFromOmega(omBase, omDotBase);
            residNorm = maxAbs(Fbase);
            cOpt = cBase;
            if (residNorm < targetPrec) break;

            Real rBaseSq = normSq(Fbase);

            // Jacobian via real FD (CR trick: ∂F/∂Im z_k = i·∂F/∂Re z_k → not needed)
            auto z0 = packZ();
            std::vector<std::vector<Cmplx>> Jac(nEq, std::vector<Cmplx>(nVars));
            for (int j = 0; j < nVars; ++j) {
                auto zp = z0;
                zp[j].re = zp[j].re + fdEps;
                std::vector<Cmplx> afp(zp.begin(), zp.begin() + nFree);
                std::vector<Cmplx> afdp(zp.begin() + nFree, zp.end());
                // Only the perturbed sector is recomputed. The analytic c
                // elimination still uses both Omegas and is never frozen.
                auto [Fp, cp] = j < nFree
                    ? residualFromOmega(computeUndotted(afp), omDotBase)
                    : residualFromOmega(omBase, computeDotted(afdp));
                for (int i = 0; i < nEq; ++i)
                    Jac[i][j] = (Fp[i] - Fbase[i]) / Cmplx(fdEps, Real(0));
            }

            // Initialise lambda from trace(J†J)/nVars on first iteration
            if (!lambdaInit) {
                Real trJJ = Real(0);
                for (int k = 0; k < nVars; ++k)
                    for (int i = 0; i < nEq; ++i)
                        trJJ = trJJ + Jac[i][k].re*Jac[i][k].re + Jac[i][k].im*Jac[i][k].im;
                lambda = trJJ / Real(nVars) / Real(1000);
                Real lMin = Real(1); lMin /= Real(10000000000LL);  // 1e-10
                if (lambda < lMin) lambda = lMin;
                lambdaInit = true;
            }

            // LM step
            auto dz = solveLMStep(Jac, Fbase, lambda);

            // Trial point
            auto zNew = z0;
            for (int j = 0; j < nVars; ++j) zNew[j] = zNew[j] + dz[j];
            std::vector<Cmplx> afNew(zNew.begin(), zNew.begin() + nFree);
            std::vector<Cmplx> afdNew(zNew.begin() + nFree, zNew.end());
            auto [Fnew, cNew] = computeResidualReduced(afNew, afdNew);
            Real rNewSq = normSq(Fnew);

            if (rNewSq < rBaseSq) {
                // Accept: move to new point, decrease λ
                unpackZ(zNew);
                cOpt = cNew;
                lambda = lambda / Real(3);
                Real lMin = Real(1); lMin /= Real(10000000000LL);
                if (lambda < lMin) lambda = lMin;
            } else {
                // Reject: stay, increase λ
                lambda = lambda * Real(10);
                Real lMax = Real(10000000);
                if (lambda > lMax) lambda = lMax;
            }
        }

        // Final residual
        auto [Ffinal, cFinal] = computeResidualReduced(aFree, aFreeDot);
        residNorm = maxAbs(Ffinal);
        cOpt = cFinal;

        // Output (same format as mode 6; residuals: all 4*nEqPts)
        std::cout << iter << "\n";
        writeCmplx(std::cout, Cmplx(residNorm, Real(0)), Ndig);
        for (int i = 0; i < nStored; ++i) writeCmplx(std::cout, aFree[i], Ndig);
        for (int i = 0; i < nStored; ++i) writeCmplx(std::cout, aFreeDot[i], Ndig);
        writeCmplx(std::cout, cOpt, Ndig);
        for (const auto& f : Ffinal) writeCmplx(std::cout, f, Ndig);
        } // end else (nVars > 0)
    }

    return 0;
}
