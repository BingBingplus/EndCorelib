#pragma once
// ===========================================================================
//  core/lohner.h  --  Lohner's method on a doubleton, and the logNorm bound
//
//  A set is kept in the doubleton form
//
//      X = x + C r0 + B r ,
//
//  x a point, C a point matrix, r0 = E0 - m(E0) the initial displacement
//  (never changed), B a near-orthogonal matrix and r an interval vector.
//  One step of size h maps it with the Taylor expansion of order k,
//
//      phi(h, z) = sum_{i<k} h^i f^[i](z) + h^k f^[k](F) ,
//
//  where F is a full enclosure of the step.  With Xh the box hull of X and
//  xc a point of Xh, phi(h, z) = T(xc) + J (z - xc) + Rem, J the Jacobian
//  of the Taylor polynomial over Xh, so
//
//      X' = [T(xc) + Rem + J(x - xc)] + (J C) r0 + (J B) r .
//
//  The interval parts of the bracket and of J C are moved into r, and the
//  new B is the Q of a QR decomposition (columns ordered by size) of J B;
//  the Gram-Schmidt step is done in interval arithmetic, so that B
//  encloses an orthogonal matrix and B^T encloses its inverse.  When r has
//  grown 20 times wider than r0, B r is folded into C r0.
//
//  The full enclosure F over [0,h] is the range of the Taylor polynomial
//  over the box plus a remainder term, accepted once
//      sum_{i<k} [0,h]^i f^[i](Xh) + [0,h]^k f^[k](F)  is inside  F.
//
//  The step size is the one of the classical step control: the last term
//  of the expansion, of the solution and of its derivatives with respect
//  to the initial values, stays below max(absTol, relTol |x|), 1e-21.
//
//  Dense output: inside a step, the same expansion with tau <= h in place
//  of h encloses the set at time t + tau, so boxes at intermediate times
//  cost no further step.
// ===========================================================================

#include <numeric>
#include "taylor.h"

namespace ec {

// ═══════════════════════════════════════════════════════════════════════════
//  Upper bound on the logarithmic norm  mu_2(A)  over an interval matrix
// ═══════════════════════════════════════════════════════════════════════════
//  mu_2(A) = largest eigenvalue of (A + A^T)/2.  n = 1, 2: closed form.
//  n >= 3: the symmetric midpoint is diagonalised numerically (Jacobi), the
//  interval matrix is transformed with that basis (exact inverse enclosed),
//  and Gershgorin's theorem bounds the eigenvalues of the result.
inline double jacobiEigen(std::vector<double> A, int n, std::vector<double>& V) {
    V.assign(size_t(n) * n, 0.0);
    for (int i = 0; i < n; ++i) V[size_t(i) * n + i] = 1.0;
    for (int sweep = 0; sweep < 60; ++sweep) {
        double off = 0.0;
        for (int p = 0; p < n; ++p) for (int q = p + 1; q < n; ++q) off += A[size_t(p) * n + q] * A[size_t(p) * n + q];
        if (off < 1e-300) break;
        for (int p = 0; p < n; ++p)
            for (int q = p + 1; q < n; ++q) {
                const double apq = A[size_t(p) * n + q];
                if (std::fabs(apq) < 1e-300) continue;
                const double app = A[size_t(p) * n + p], aqq = A[size_t(q) * n + q];
                const double theta = (aqq - app) / (2.0 * apq);
                const double t = (theta >= 0 ? 1.0 : -1.0) / (std::fabs(theta) + std::sqrt(theta * theta + 1.0));
                const double c = 1.0 / std::sqrt(t * t + 1.0), s = t * c;
                for (int k = 0; k < n; ++k) {
                    const double akp = A[size_t(k) * n + p], akq = A[size_t(k) * n + q];
                    A[size_t(k) * n + p] = c * akp - s * akq;
                    A[size_t(k) * n + q] = s * akp + c * akq;
                }
                for (int k = 0; k < n; ++k) {
                    const double apk = A[size_t(p) * n + k], aqk = A[size_t(q) * n + k];
                    A[size_t(p) * n + k] = c * apk - s * aqk;
                    A[size_t(q) * n + k] = s * apk + c * aqk;
                }
                for (int k = 0; k < n; ++k) {
                    const double vkp = V[size_t(k) * n + p], vkq = V[size_t(k) * n + q];
                    V[size_t(k) * n + p] = c * vkp - s * vkq;
                    V[size_t(k) * n + q] = s * vkp + c * vkq;
                }
            }
    }
    return 0.0;
}

inline double logNormBound(const IMat& A) {
    const int n = A.n;
    if (n == 1) return A(0, 0).hi;
    if (n == 2) {
        const Interval a = A(0, 0), d = A(1, 1);
        const Interval b = mulD(A(0, 1) + A(1, 0), 0.5);
        const Interval hs = mulD(a + d, 0.5);
        const Interval hd = mulD(a - d, 0.5);
        const Interval disc = sqr(hd) + sqr(b);
        return (hs + sqrt(Interval(std::max(0.0, disc.lo), disc.hi))).hi;
    }
    IMat S(n);
    for (int i = 0; i < n; ++i)
        for (int j = 0; j < n; ++j) S(i, j) = mulD(A(i, j) + A(j, i), 0.5);
    std::vector<double> M(size_t(n) * n), V;
    for (int i = 0; i < n; ++i) for (int j = 0; j < n; ++j) M[size_t(i) * n + j] = mid(S(i, j));
    jacobiEigen(M, n, V);
    IMat Q(n), QT(n);
    for (int i = 0; i < n; ++i)
        for (int j = 0; j < n; ++j) { Q(i, j) = Interval(V[size_t(i) * n + j]); QT(j, i) = Q(i, j); }
    // Q^{-1} = (I - E)^{-1} Q^T with E = I - Q^T Q ; |(I-E)^{-1} - I| <= beta entrywise
    IMat E = QT * Q;
    double nrm = 0.0;
    for (int i = 0; i < n; ++i) {
        double rs = 0.0;
        for (int j = 0; j < n; ++j) {
            const Interval e = (i == j ? Interval(1.0) : Interval(0.0)) - E(i, j);
            rs = nextUp(rs + mag(e));
        }
        nrm = std::max(nrm, rs);
    }
    if (!(nrm < 0.5)) {                                   // fall back to Gershgorin on S
        double lm = -INF;
        for (int i = 0; i < n; ++i) {
            double r = S(i, i).hi;
            for (int j = 0; j < n; ++j) if (j != i) r = nextUp(r + mag(S(i, j)));
            lm = std::max(lm, r);
        }
        return lm;
    }
    const double beta = nextUp(nrm / nextDown(1.0 - nrm));
    IMat Corr = IMat::identity(n);
    for (int i = 0; i < n; ++i) for (int j = 0; j < n; ++j) Corr(i, j) += Interval(-beta, beta);
    const IMat Qinv = Corr * QT;
    const IMat T = Qinv * S * Q;
    double lm = -INF;
    for (int i = 0; i < n; ++i) {
        double r = T(i, i).hi;
        for (int j = 0; j < n; ++j) if (j != i) r = nextUp(r + mag(T(i, j)));
        lm = std::max(lm, r);
    }
    return lm;
}

// Euclidean norm (upper bound) of an interval vector
inline double normBound(const IVec& v) {
    double s = 0.0;
    for (const Interval& x : v) { const double m = mag(x); s = nextUp(s + nextUp(m * m)); }
    return nextUp(std::sqrt(s));
}

// ═══════════════════════════════════════════════════════════════════════════
//  The doubleton
// ═══════════════════════════════════════════════════════════════════════════
struct Doubleton {
    double t = 0.0;
    IVec x, r0, r;
    IMat C, B, Binv;
    IVec hull;                       // the current enclosure of the set

    void init(const IVec& E0, double t0 = 0.0) {
        const int n = int(E0.size());
        t = t0;
        x = midVec(E0);
        r0 = E0 - x;
        r.assign(size_t(n), Interval(0.0));
        C = IMat::identity(n);
        B = IMat::identity(n);
        Binv = IMat::identity(n);
        hull = E0;
    }
    IVec eval() const { return x + C * r0 + B * r; }
};

// The data of one step that dense output needs.
struct StepData {
    double t0 = 0.0, h = 0.0;
    int K = 0;
    IVec xc, deltaX, deltaY;
    std::vector<IVec> pc;            // x_[i](xc), i < K
    std::vector<IMat> jc;            // J_{f^[i]}(hull), i < K
    IVec remCoef;                    // f^[K](F)
    IVec F;                          // full enclosure over [t0, t0 + h]
    IMat C, B;                       // representation before the step
    IVec r, r0;
};

struct LohnerParams {
    int    order       = 20;         // k
    double absTol      = 1e-21;
    double relTol      = 1e-21;
    double reorgFactor = 20.0;
};

class Lohner {
public:
    Lohner(const VectorField& f, const LohnerParams& p)
        : f_(f), n_(f.n), p_(p), box_(f), pt_(f), enc_(f) {}

    const LohnerParams& params() const { return p_; }

    // One step from D: the step the step control asks for, cut back so that
    // it ends at tMax at the latest (and exactly at tMax when it would end
    // close to it).  The step goes from the double D.t to the double tNew,
    // and its length is the interval [tNew] - [D.t], so the enclosure holds
    // at exactly the stored time.  Returns false, leaving D unchanged, when
    // no step can be taken.  sd (optional) receives the data for dense output.
    bool step(Doubleton& D, double tMax, StepData* sd = nullptr) {
        if (!(tMax > D.t)) return false;
        const int K = p_.order;
        const IVec& xx = D.hull;
        if (!finite(xx)) return false;
        IVec xc = subset(D.x, xx) ? D.x : midVec(xx);
        try {
            box_.compute(xx, K, true);
            pt_.compute(xc, K - 1, false);
        } catch (const std::exception&) { return false; }

        // ── step size ─────────────────────────────────────────────────────
        // the last terms of the series of the solution and of its Jacobian
        // (whose term of order 0 is the identity) decide the step
        // and so does the remainder coefficient of the previous step, taken
        // over its full enclosure (as in CAPD's step control)
        double size0 = 1.0, cK = lastRem_;
        for (int v = 0; v < n_; ++v) {
            size0 = std::max(size0, mag(box_.coef(v, 0)));
            cK = std::max(cK, mag(box_.coef(v, K)));
            for (int b = 0; b < n_; ++b) cK = std::max(cK, mag(box_.dcoef(v, K, b)));
        }
        const double tol = std::max(p_.absTol, p_.relTol * size0);
        double hopt = (cK > 0.0) ? std::exp(std::log(tol / cK) / K) : (tMax - D.t);
        if (lastH_ > 0.0) hopt = std::min(hopt, 2.0 * lastH_);
        hopt = clearMantissa(hopt);
        double tNew = D.t + hopt;
        if (!(tNew < tMax - 0.1 * hopt)) tNew = tMax;

        // ── full enclosure and remainder, shrinking the step until accepted
        IVec F, remCoef;
        Interval Hs;
        bool ok = false;
        for (int attempt = 0; attempt < 40; ++attempt) {
            if (!(tNew > D.t)) return false;
            Hs = timeDiff(tNew, D.t);
            if (enclose(xx, Hs.hi, K, F, remCoef)) {
                const Interval hk = powi(Hs, K);
                double rw = 0.0;
                for (int v = 0; v < n_; ++v) rw = std::max(rw, width(hk * remCoef[size_t(v)]));
                if (rw <= 2.0 * tol || Hs.hi <= 1e-14 * std::max(1.0, std::fabs(D.t))) { ok = true; break; }
                // shrink to the step at which the remainder would be accepted
                const double f = std::min(0.95, 0.95 * std::exp(std::log(2.0 * tol / rw) / K));
                tNew = D.t + f * (tNew - D.t);
                continue;
            }
            tNew = D.t + 0.5 * (tNew - D.t);
        }
        if (!ok) return false;

        // ── Taylor polynomial at xc and its Jacobian over xx, at time Hs ──
        IVec y(static_cast<size_t>(n_));
        IMat J(n_);
        evalExpansion(Hs, K, remCoef, y, J);

        if (sd) fillStepData(*sd, D, xc, xx, Hs.hi, K, remCoef, F);

        // ── the doubleton update (as in CAPD's C0DoubletonSet::move) ─────
        const IVec deltaX = xx - xc;
        const IVec deltaY = D.x - xc;
        IVec nx = y + J * deltaY;                       // y + rem + J (x - xc)
        IVec bound = y + J * deltaX;
        IMat nC = J * D.C;
        IMat JB = J * D.B;
        bound = intersect(bound, nx + nC * D.r0 + JB * D.r);
        if (!finite(bound)) return false;

        IMat Cm(n_), dC(n_);
        for (size_t k = 0; k < nC.a.size(); ++k) {
            Cm.a[k] = Interval(mid(nC.a[k]));
            dC.a[k] = nC.a[k] - Cm.a[k];
        }
        IVec xm = midVec(nx);
        IVec yv = nx - xm;
        yv = yv + dC * D.r0;

        IMat Bn, Bi;
        orthonormalize(JB, D.r + yv, Bn, Bi);
        IVec rn = (Bi * JB) * D.r + Bi * yv;

        D.x = xm; D.C = Cm; D.B = Bn; D.Binv = Bi; D.r = rn;
        D.hull = bound;
        lastH_ = tNew - D.t;
        lastRem_ = 0.0;
        for (int v = 0; v < n_; ++v) lastRem_ = std::max(lastRem_, mag(remCoef[size_t(v)]));
        D.t = tNew;

        if (wmax(D.r) > p_.reorgFactor * wmax(D.r0)) {           // reorganise
            D.r0 = D.r + (D.Binv * D.C) * D.r0;
            D.C = D.B;
            D.B = IMat::identity(n_);
            D.Binv = IMat::identity(n_);
            D.r.assign(size_t(n_), Interval(0.0));
        }
        return true;
    }

    // Enclosure of the set at the time tAbs, sd.t0 < tAbs <= sd.t0 + sd.h.
    IVec denseAt(const StepData& sd, double tAbs) const {
        const int K = sd.K;
        const Interval T = timeDiff(tAbs, sd.t0);
        IVec y(static_cast<size_t>(n_));
        for (int v = 0; v < n_; ++v) {
            Interval s = sd.pc[size_t(K - 1)][size_t(v)];
            for (int i = K - 2; i >= 0; --i) s = s * T + sd.pc[size_t(i)][size_t(v)];
            y[size_t(v)] = s + powi(T, K) * sd.remCoef[size_t(v)];
        }
        IMat J(n_);
        for (size_t k = 0; k < J.a.size(); ++k) {
            Interval s = sd.jc[size_t(K - 1)].a[k];
            for (int i = K - 2; i >= 0; --i) s = s * T + sd.jc[size_t(i)].a[k];
            J.a[k] = s;
        }
        IVec bound = y + J * sd.deltaX;
        IVec rep = y + J * sd.deltaY + (J * sd.C) * sd.r0 + (J * sd.B) * sd.r;
        return intersect(intersect(bound, rep), sd.F);
    }

    void resetStep() { lastH_ = 0.0; lastRem_ = 0.0; }
    long encIters = 0, encCalls = 0;

    // Full enclosure over [0,h] of the solutions starting in the box xx,
    // with the coefficients of box_ already computed for xx up to order K.
    // Returns F and f^[K](F).
    bool enclose(const IVec& xx, double h, int K, IVec& F, IVec& remCoef) {
        ++encCalls;
        IVec phi(static_cast<size_t>(n_));
        for (int v = 0; v < n_; ++v) phi[size_t(v)] = polyRange(v, h, K);
        // first guess of the remainder: the K-th coefficient over the box
        IVec remEnc(static_cast<size_t>(n_));
        const Interval hk(0.0, powi(Interval(h), K).hi);
        for (int v = 0; v < n_; ++v) {
            const double c = std::max(mag(box_.coef(v, K)), lastRem_);
            const double g = nextUp(nextUp(hk.hi * c) * 2.0) + 1e-300;
            remEnc[size_t(v)] = Interval(-g, g);
        }
        for (int it = 0; it < 12; ++it) {
            ++encIters;
            F = phi + remEnc;
            if (!finite(F)) return false;
            try { enc_.compute(F, K, false); } catch (const std::exception&) { return false; }
            bool inside = true;
            IVec rem(static_cast<size_t>(n_));
            for (int v = 0; v < n_; ++v) {
                rem[size_t(v)] = hk * enc_.coef(v, K);
                if (!subsetInterior(rem[size_t(v)], remEnc[size_t(v)])) inside = false;
            }
            if (inside) {
                remCoef.resize(size_t(n_));
                for (int v = 0; v < n_; ++v) remCoef[size_t(v)] = enc_.coef(v, K);
                F = phi + rem;                         // the contracted enclosure
                return true;
            }
            for (int v = 0; v < n_; ++v) {
                const double g = nextUp(std::max(mag(rem[size_t(v)]), mag(remEnc[size_t(v)])) * 1.5);
                remEnc[size_t(v)] = Interval(-g, g);
            }
        }
        return false;
    }

    // the coefficients of box_ (for StepA, which works on the same box)
    TaylorSeries& boxSeries() { return box_; }

private:
    const VectorField& f_;
    int n_;
    LohnerParams p_;
    TaylorSeries box_, pt_, enc_;
    double lastH_ = 0.0;
    double lastRem_ = 0.0;           // max |f^[K](F)| of the previous step

    // y = T(H) at xc plus the remainder, J = Jacobian of the polynomial over xx
    void evalExpansion(const Interval& H, int K, const IVec& remCoef, IVec& y, IMat& J) const {
        const Interval hk = powi(H, K);
        for (int v = 0; v < n_; ++v) {
            Interval s = pt_.coef(v, K - 1);
            for (int i = K - 2; i >= 0; --i) s = s * H + pt_.coef(v, i);
            y[size_t(v)] = s + hk * remCoef[size_t(v)];
        }
        for (int a = 0; a < n_; ++a)
            for (int b = 0; b < n_; ++b) {
                Interval s = box_.dcoef(a, K - 1, b);
                for (int i = K - 2; i >= 0; --i) s = s * H + box_.dcoef(a, i, b);
                J(a, b) = s;
            }
    }

    static double clearMantissa(double h) {
        int e;
        double m = std::frexp(h, &e);
        m = std::floor(m * 32.0) / 32.0;
        return std::ldexp(m, e);
    }

    // range of  sum_{i<=K-1} t^i c_i  over t in [0,h] for component v of box_
    Interval polyRange(int v, double h, int K) const {
        const Interval Hh(0.0, h);
        // derivative over [0,h]: if it keeps its sign the polynomial is monotone
        Interval der = mulD(box_.coef(v, K - 1), double(K - 1));
        for (int i = K - 2; i >= 1; --i) der = der * Hh + mulD(box_.coef(v, i), double(i));
        const Interval T = containsZero(der) ? Hh : Interval(h);
        Interval s = box_.coef(v, K - 1);
        for (int i = K - 2; i >= 0; --i) s = s * T + box_.coef(v, i);
        return hull(s, box_.coef(v, 0));
    }

    void fillStepData(StepData& sd, const Doubleton& D, const IVec& xc, const IVec& xx,
                      double h, int K, const IVec& remCoef, const IVec& F) {
        sd.t0 = D.t; sd.h = h; sd.K = K;
        sd.xc = xc; sd.deltaX = xx - xc; sd.deltaY = D.x - xc;
        sd.pc.assign(size_t(K), IVec(size_t(n_)));
        sd.jc.assign(size_t(K), IMat(n_));
        for (int i = 0; i < K; ++i)
            for (int v = 0; v < n_; ++v) {
                sd.pc[size_t(i)][size_t(v)] = pt_.coef(v, i);
                for (int b = 0; b < n_; ++b) sd.jc[size_t(i)](v, b) = box_.dcoef(v, i, b);
            }
        sd.remCoef = remCoef;
        sd.F = F;
        sd.C = D.C; sd.B = D.B; sd.r = D.r; sd.r0 = D.r0;
    }

    // B = Q of the QR decomposition of mid(A), Gram-Schmidt in interval
    // arithmetic, columns processed in decreasing order of |A col_i| * |v_i|.
    void orthonormalize(const IMat& A, const IVec& v, IMat& Q, IMat& Qinv) const {
        const int n = n_;
        Q = IMat(n);
        for (size_t k = 0; k < A.a.size(); ++k) Q.a[k] = Interval(mid(A.a[k]));
        std::vector<double> key(static_cast<size_t>(n));
        for (int j = 0; j < n; ++j) {
            double s = 0.0;
            for (int i = 0; i < n; ++i) s += Q(i, j).lo * Q(i, j).lo;
            key[size_t(j)] = s * (1e-50 + mag(v[size_t(j)]) * mag(v[size_t(j)]));
        }
        std::vector<int> p(static_cast<size_t>(n));
        std::iota(p.begin(), p.end(), 0);
        std::stable_sort(p.begin(), p.end(), [&](int a, int b) { return key[size_t(a)] > key[size_t(b)]; });
        bool okGS = true;
        for (int idx = 0; idx < n && okGS; ++idx) {
            const int c = p[size_t(idx)];
            Interval s(0.0);
            for (int i = 0; i < n; ++i) s += sqr(Q(i, c));
            if (!(s.lo > 0.0)) { okGS = false; break; }
            const Interval nr = sqrt(s);
            for (int i = 0; i < n; ++i) Q(i, c) = Q(i, c) / nr;
            for (int jdx = idx + 1; jdx < n; ++jdx) {
                const int d = p[size_t(jdx)];
                Interval dot(0.0);
                for (int i = 0; i < n; ++i) dot += Q(i, d) * Q(i, c);
                for (int i = 0; i < n; ++i) Q(i, d) = Q(i, d) - dot * Q(i, c);
            }
        }
        if (!okGS) { Q = IMat::identity(n); Qinv = Q; return; }
        Qinv = transpose(Q);
    }
};

} // namespace ec
