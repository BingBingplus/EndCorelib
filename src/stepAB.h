#pragma once
// ===========================================================================
//  stepAB.h  --  StepA, StepB and the quantities the scaffold needs
//
//      StepA(E0, H, delta)       Subsection 4.1, Lemma 4.1
//      fullEnclosure(E, h)       an admissible full enclosure for a given h
//      StepB                     Subsection 4.2: Lohner's method (core/lohner.h)
//      h_euler(H, M, mu, delta)  equation (2.6), Lemma 2.2
//      mu_2(J_f(F)), ||f^[2](F)||
//
//  All Taylor expansions have the order k of the command line (20).
// ===========================================================================

#include <utility>
#include "core/lohner.h"

using ec::Interval;
using ec::IVec;
using ec::IMat;

class Engine {
public:
    Engine(const ec::VectorField& f, int order)
        : f_(f), n_(f.n), k_(order), lohner_(f, params(order)), a_(f), b_(f) {}

    int dim() const { return n_; }
    int order() const { return k_; }
    const ec::VectorField& field() const { return f_; }
    ec::Lohner& lohner() { return lohner_; }

    // ── StepA  (paper, Subsection 4.1) ───────────────────────────────────
    //  h <- 0
    //  While (H > h)
    //      F1 <- sum_{i<k} [0,H]^i f^[i](E0) + Box(delta)
    //      M  <- ( ||f^[k](F1)_1||, ..., ||f^[k](F1)_n|| )
    //      h  <- min{ H, min_i (delta / M_i)^{1/k} }
    //      H  <- H/2
    //  F1 <- sum_{i<k} [0,h]^i f^[i](E0) + [0,h]^k f^[k](F1)
    //  Throws when no admissible pair is found.
    //  Returns (h, F1) with F1 the contracted enclosure; Fwide receives the
    //  enclosure before the contraction, sum_{i<k} [0,H]^i f^[i](E0) + Box(delta).
    std::pair<double, IVec> stepA(const IVec& E0, double H, double delta, IVec* Fwide = nullptr) {
        const int k = k_;
        a_.compute(E0, k - 1, false);                  // D_i = f^[i](E0), i < k
        std::vector<IVec> D(static_cast<size_t>(k), IVec(static_cast<size_t>(n_)));
        for (int i = 0; i < k; ++i)
            for (int v = 0; v < n_; ++v) D[size_t(i)][size_t(v)] = a_.coef(v, i);

        double h = 0.0;
        IVec F1;
        IVec fk(static_cast<size_t>(n_));
        IVec Fh, fkh;                                  // F1 and f^[k](F1) of the current h
        while (H > h) {
            if (!(H > 1e-300)) throw std::runtime_error("StepA: no admissible step");
            F1 = polyOver(D, Interval(0.0, H));
            for (int v = 0; v < n_; ++v) F1[size_t(v)] += Interval(-delta, delta);
            double hh = H;
            try {
                if (!ec::finite(F1)) throw std::runtime_error("");
                b_.compute(F1, k, false);
                for (int v = 0; v < n_; ++v) {
                    fk[size_t(v)] = b_.coef(v, k);
                    const double M = ec::mag(fk[size_t(v)]);
                    if (!std::isfinite(M)) { hh = 0.0; break; }
                    if (M > 0.0) hh = std::min(hh, 0.999999 * std::exp(std::log(delta / M) / k));
                }
            } catch (const std::exception&) { hh = 0.0; }    // M = infinity: h = 0
            if (hh > 0.0) { h = hh; Fh = F1; fkh = fk; }
            H /= 2.0;
        }
        F1 = Fh;
        fk = fkh;
        // the last line of the pseudo-code; checked, so that rounding cannot
        // break the inclusion
        const Interval hk(0.0, ec::powi(Interval(h), k).hi);
        IVec Fc = polyOver(D, Interval(0.0, h));
        for (int v = 0; v < n_; ++v) Fc[size_t(v)] += hk * fk[size_t(v)];
        if (!ec::subset(Fc, F1)) throw std::runtime_error("StepA: inclusion failed");
        if (Fwide) *Fwide = F1;
        return {h, Fc};
    }

    // Is (E0, h, F1) admissible, i.e.
    //   P = sum_{i<k} [0,h]^i f^[i](E0) + [0,h]^k f^[k](F1)  inside  F1 ?
    // If so, P (a full enclosure as well) is returned in Fout.
    bool admissible(const IVec& E0, double h, const IVec& F1, IVec& Fout) {
        try {
            const int k = k_;
            a_.compute(E0, k - 1, false);
            std::vector<IVec> D(static_cast<size_t>(k), IVec(static_cast<size_t>(n_)));
            for (int i = 0; i < k; ++i)
                for (int v = 0; v < n_; ++v) D[size_t(i)][size_t(v)] = a_.coef(v, i);
            b_.compute(F1, k, false);
            const Interval hk(0.0, ec::powi(Interval(h), k).hi);
            Fout = polyOver(D, Interval(0.0, h));
            for (int v = 0; v < n_; ++v) Fout[size_t(v)] += hk * b_.coef(v, k);
            return ec::subset(Fout, F1);
        } catch (const std::exception&) { return false; }
    }

    // An admissible full enclosure of the step (E, h): F with
    //   sum_{i<k} [0,h]^i f^[i](E) + [0,h]^k f^[k](F)  inside  F.
    // Returns false when none is found.
    bool fullEnclosure(const IVec& E, double h, IVec& F) {
        try {
            lohner_.boxSeries().compute(E, k_, false);
            IVec rc;
            return lohner_.enclose(E, h, k_, F, rc);
        } catch (const std::exception&) { return false; }
    }

    // f(B) and J_f(B)
    IVec field(const IVec& B) { IVec fx; a_.evalField(B, fx, nullptr); return fx; }
    IMat jacobian(const IVec& B) { IVec fx; IMat J; a_.evalField(B, fx, &J); return J; }

    // an upper bound on mu_2(J_f(B))
    double logNorm(const IVec& B) {
        try { return ec::logNormBound(jacobian(B)); }
        catch (const std::exception&) { return ec::INF; }
    }

    // an upper bound on || f^[2](B) || = || J_f(B) f(B) || / 2
    double normF2(const IVec& B) {
        try {
            IVec fx; IMat J;
            a_.evalField(B, fx, &J);
            return ec::nextUp(ec::normBound(J * fx) * 0.5);
        } catch (const std::exception&) { return ec::INF; }
    }

    // ── The tightening of StepB by Lemma 2.1  (paper, Subsection 4.2) ─────
    //  (E0, h, F1) admissible, mu >= mu_2(J_f(F1)), E1 an end-enclosure of
    //  (E0, h).  With p = m(E0),
    //      q0 = sum_{i<k} h^i f^[i](p),   r0 = max_{x in E0} ||x - p||_2 e^{mu h},
    //  End(E0, h) lies in Box(B) = Box_{q0}(r0) + h^k f^[k](F1), and
    //  E1 /\ Box(B) is returned.  Box(B) contains the solution through p
    //  widened by r0 in every coordinate, so for r0 >= wmax(E1) it contains
    //  E1, and E1 is returned as it is.
    IVec tighten(const IVec& E0, const Interval& h, const IVec& F1, double mu, const IVec& E1) {
        if (!std::isfinite(mu) || F1.empty()) return E1;
        try {
            const IVec p = ec::midVec(E0);
            const double r0 = (Interval(ec::radiusAbout(E0, p)) * ec::exp(Interval(mu) * h)).hi;
            if (!(r0 < ec::wmax(E1))) return E1;
            const int k = k_;
            a_.compute(p, k - 1, false);
            std::vector<IVec> D(static_cast<size_t>(k), IVec(static_cast<size_t>(n_)));
            for (int i = 0; i < k; ++i)
                for (int v = 0; v < n_; ++v) D[size_t(i)][size_t(v)] = a_.coef(v, i);
            IVec B = polyOver(D, h);
            b_.compute(F1, k, false);
            const Interval hk = ec::powi(h, k);
            for (int v = 0; v < n_; ++v) B[size_t(v)] += hk * b_.coef(v, k) + Interval(-r0, r0);
            if (!ec::finite(B)) return E1;
            return ec::intersect(E1, B);
        } catch (const std::exception&) { return E1; }
    }

private:
    const ec::VectorField& f_;
    int n_, k_;
    ec::Lohner lohner_;
    ec::TaylorSeries a_, b_;

    static ec::LohnerParams params(int order) {
        ec::LohnerParams p;
        p.order = order;
        p.absTol = p.relTol = 1e-21;
        return p;
    }

    IVec polyOver(const std::vector<IVec>& D, const Interval& T) const {
        IVec P(static_cast<size_t>(n_));
        const int k = int(D.size());
        for (int v = 0; v < n_; ++v) {
            Interval s = D[size_t(k - 1)][size_t(v)];
            for (int i = k - 2; i >= 0; --i) s = s * T + D[size_t(i)][size_t(v)];
            P[size_t(v)] = s;
        }
        return P;
    }
};

// ═══════════════════════════════════════════════════════════════════════════
//  Tube threshold                     (paper, Lemma 2.2, equation (2.6))
// ═══════════════════════════════════════════════════════════════════════════
//                       / min{H, mu delta / (M (e^{mu H} - 1))}                   mu > 0
//  h_euler(H,M,mu,delta) = | min{H, delta / (M H)}                                mu = 0
//                       \ min{H, 2 mu delta / (2 M (e^{mu H} - 1) - mu^2 delta)}  mu < 0
//  M = 0 means that the Euler polygon is exact; 0 is returned when no tube
//  is usable (an overflowing e^{mu H}).
inline double hEuler(double H, double M, double mu, double delta) {
    if (!(H > 0.0) || !(delta > 0.0)) return 0.0;
    if (M == 0.0) return H;
    if (!std::isfinite(M) || !std::isfinite(mu)) return 0.0;
    const double e = std::expm1(mu * H);
    if (!std::isfinite(e)) return 0.0;
    double h;
    if (mu > 0.0)       h = mu * delta / (M * e);
    else if (mu == 0.0) h = delta / (M * H);
    else                h = 2.0 * mu * delta / (2.0 * M * e - mu * mu * delta);
    if (!std::isfinite(h) || h <= 0.0) return 0.0;
    return std::min(H, h);
}
