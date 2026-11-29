#pragma once

#include <algorithm>
#include <array>
#include <limits>
#include <stdexcept>
#include <utility>
#include <vector>

#include <boost/multiprecision/mpfr.hpp>

namespace normquad {

template <class Real>
struct Rule1D {
    std::vector<Real> nodes;
    std::vector<Real> weights;
};

template <class Real>
static Real absolute(const Real& x) {
    using std::abs;
    return abs(x);
}

/* Cyclic Jacobi diagonalisation of a small real symmetric matrix.  Quadrature
 * orders are normally below 20, so this simple O(n^3) construction is both
 * cheaper and easier to port than a general eigensolver dependency. */
template <class Real>
static void symmetricEigensystem(std::vector<std::vector<Real>>& a,
                                 std::vector<std::vector<Real>>& vectors) {
    using std::sqrt;
    const int n = static_cast<int>(a.size());
    vectors.assign(n, std::vector<Real>(n, Real(0)));
    for (int i = 0; i < n; ++i) vectors[i][i] = Real(1);
    const Real tolerance = std::numeric_limits<Real>::epsilon() * Real(100);
    const int maxIterations = std::max(50, 100 * n * n);

    for (int iteration = 0; iteration < maxIterations; ++iteration) {
        int p = 0, q = 1;
        Real largest = Real(0);
        for (int i = 0; i < n; ++i)
            for (int j = i + 1; j < n; ++j)
                if (absolute(a[i][j]) > largest) {
                    largest = absolute(a[i][j]);
                    p = i; q = j;
                }
        if (largest <= tolerance) return;

        const Real app = a[p][p], aqq = a[q][q], apq = a[p][q];
        const Real tau = (aqq - app) / (Real(2) * apq);
        const Real sign = tau < Real(0) ? Real(-1) : Real(1);
        const Real tangent = sign / (absolute(tau) + sqrt(Real(1) + tau * tau));
        const Real cosine = Real(1) / sqrt(Real(1) + tangent * tangent);
        const Real sine = tangent * cosine;

        for (int i = 0; i < n; ++i) {
            if (i == p || i == q) continue;
            const Real aip = a[i][p], aiq = a[i][q];
            a[i][p] = a[p][i] = cosine * aip - sine * aiq;
            a[i][q] = a[q][i] = sine * aip + cosine * aiq;
        }
        a[p][p] = app - tangent * apq;
        a[q][q] = aqq + tangent * apq;
        a[p][q] = a[q][p] = Real(0);

        for (int i = 0; i < n; ++i) {
            const Real vip = vectors[i][p], viq = vectors[i][q];
            vectors[i][p] = cosine * vip - sine * viq;
            vectors[i][q] = sine * vip + cosine * viq;
        }
    }
    throw std::runtime_error("normquad: symmetric eigensolver did not converge");
}

/* Gauss-Jacobi rule on [0,1] for the weight
 *
 *                         u^alpha (1-u)^beta,
 *
 * with alpha,beta > -1.  The recurrence is formed for the conventional
 * weight (1-x)^beta (1+x)^alpha on [-1,1], then x is mapped to u. */
template <class Real>
Rule1D<Real> gaussJacobi01(int order, const Real& alpha, const Real& beta) {
    using std::sqrt;
    using boost::multiprecision::tgamma;
    if (order < 1 || alpha <= Real(-1) || beta <= Real(-1))
        throw std::invalid_argument("normquad: invalid Gauss-Jacobi parameters");

    const Real standardAlpha = beta;
    const Real standardBeta = alpha;
    const Real sum = standardAlpha + standardBeta;
    const Real zeroTolerance = std::numeric_limits<Real>::epsilon() * Real(100);
    std::vector<std::vector<Real>> matrix(order, std::vector<Real>(order, Real(0)));

    for (int k = 0; k < order; ++k) {
        const Real kk(k);
        if (k == 0 && absolute(sum) <= zeroTolerance) matrix[k][k] = Real(0);
        else matrix[k][k] =
            (standardBeta * standardBeta - standardAlpha * standardAlpha) /
            ((Real(2) * kk + sum) * (Real(2) * kk + sum + Real(2)));
    }
    for (int k = 1; k < order; ++k) {
        const Real kk(k), twoKSum = Real(2) * kk + sum;
        const Real off = Real(2) / twoKSum * sqrt(
            kk * (kk + standardAlpha) * (kk + standardBeta) * (kk + sum) /
            ((twoKSum - Real(1)) * (twoKSum + Real(1))));
        matrix[k - 1][k] = matrix[k][k - 1] = off;
    }

    std::vector<std::vector<Real>> eigenvectors;
    symmetricEigensystem(matrix, eigenvectors);
    std::vector<int> permutation(order);
    for (int i = 0; i < order; ++i) permutation[i] = i;
    std::sort(permutation.begin(), permutation.end(),
              [&](int i, int j) { return matrix[i][i] < matrix[j][j]; });

    const Real moment = tgamma(alpha + Real(1)) * tgamma(beta + Real(1)) /
                        tgamma(alpha + beta + Real(2));
    Rule1D<Real> rule;
    rule.nodes.resize(order); rule.weights.resize(order);
    for (int j = 0; j < order; ++j) {
        const int i = permutation[j];
        rule.nodes[j] = (Real(1) + matrix[i][i]) / Real(2);
        rule.weights[j] = moment * eigenvectors[0][i] * eigenvectors[0][i];
    }
    return rule;
}

template <class Real>
Rule1D<Real> gaussLegendre01(int order) {
    return gaussJacobi01(order, Real(0), Real(0));
}

template <class Real>
Rule1D<Real> mapRule(const Rule1D<Real>& rule, const Real& left, const Real& right) {
    Rule1D<Real> mapped = rule;
    const Real scale = right - left;
    for (std::size_t i = 0; i < rule.nodes.size(); ++i) {
        mapped.nodes[i] = left + scale * rule.nodes[i];
        mapped.weights[i] = scale * rule.weights[i];
    }
    return mapped;
}

template <class Real>
struct PolarNode {
    Real radius, angle, weight, duffyU;
};

/* Triangle in the (r,theta) plane.  The first vertex is the singular corner.
 * The returned weight multiplies the original integrand F(r exp(i theta)); if
 * F ~ u^power, the Jacobi weight contains u^(power+1) and u^(-power) below
 * leaves a smooth remainder.  The extra radius is the polar area measure. */
template <class Real>
std::vector<PolarNode<Real>> duffyTriangle(
        const std::array<Real,2>& singular,
        const std::array<Real,2>& a,
        const std::array<Real,2>& b,
        const Real& power,
        const Rule1D<Real>& jacobiU,
        const Rule1D<Real>& regularV) {
    using std::pow;
    const Real ar = a[0] - singular[0], at = a[1] - singular[1];
    const Real br = b[0] - singular[0], bt = b[1] - singular[1];
    const Real determinant = absolute<Real>(Real(ar * bt - at * br));
    std::vector<PolarNode<Real>> nodes;
    nodes.reserve(jacobiU.nodes.size() * regularV.nodes.size());
    for (std::size_t i = 0; i < jacobiU.nodes.size(); ++i) {
        const Real u = jacobiU.nodes[i];
        for (std::size_t j = 0; j < regularV.nodes.size(); ++j) {
            const Real v = regularV.nodes[j];
            const Real radius = singular[0] + u * ((Real(1) - v) * ar + v * br);
            const Real angle  = singular[1] + u * ((Real(1) - v) * at + v * bt);
            const Real weight = jacobiU.weights[i] * regularV.weights[j] *
                                determinant * radius * pow(u, -power);
            nodes.push_back({radius, angle, weight, u});
        }
    }
    return nodes;
}

} // namespace normquad
