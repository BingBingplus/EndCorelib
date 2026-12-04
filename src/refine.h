#pragma once
// ===========================================================================
//  refine.h  --  S.Refine(eps0)                    (paper, Section 5)
//
//      Qout <- {}
//      FreezeFlag[i] <- False for all i = 1..m
//      While (S is not eps0-small)
//          A.  For i = 1..m
//                  If (FreezeFlag[i] = False)
//                      If (the mini-step size is less than S.G[i].h_euler)
//                          S.EulerTube(i)
//                          FreezeFlag[i] <- StageFreeze(i)
//                      Else S.Bisect(i)
//          B.  If (NeedSplit())  Qout.push(S.Split())
//          C.  If (CanTerminate())
//                  For i = 1..m:  S.G[i].delta <- 2 S.G[i].delta;  S.EulerTube(i)
//                  Return Qout
//      Return Qout
//
//  The subroutines and the conditions:
//
//      Bisect(i)        Subsection 5.1  -- halve every mini-step of stage i
//      EulerTube(i)     Subsection 5.2  -- Theorem 5.1
//      Split()          Subsection 5.3  -- halve S.E[0]; the other half goes
//                                          to a clone of S
//      StageFreeze(i)   (5.4)   e^{mu+_max T} delta_i m < eps0/8
//      NeedSplit()      (5.5)   e^{mu_max T} wmax(E_0) > eps0/(2 sqrt(n))
//      CanTerminate()   (5.6)   all FreezeFlag[i] and not NeedSplit()
//
//  Propagation.  Stage i starts from E_{i-1}, so when S.E[0] has been split
//  every stage is computed again, in the order i = 1..m, from the new E_0;
//  otherwise only the stages that Part A refines.  StepB (Lohner's method)
//  runs along the stage from the Lohner set stored at t_{i-1}, and gives
//  the boxes at the mini-step ends; each mini-step of a refined stage gets
//  a new full enclosure from its starting box (equation (2.2)) and the
//  tightening by Lemma 2.1 (Subsection 4.2), and the old boxes, which
//  enclose the same solutions, are intersected in.  A scaffold
//  whose E_0 has been split is computed again from its new E_0 before
//  Refine returns it, and so is a split-off scaffold.
//
//  `method` chooses which operators Part A may use:
//      0  Bisect + EulerTube  (Refine as above, the default)
//      1  Bisect only
//      2  none: Refine only splits, until the scaffold is eps0-small
//
//  The level of a stage is at most ELL_MAX; a stage that would have to be
//  bisected beyond it is frozen.
// ===========================================================================

#include <cmath>
#include <stdexcept>
#include "extend.h"

enum RefineMethod {
    REFINE_TUBE      = 0,
    REFINE_BISECT    = 1,
    REFINE_SPLITONLY = 2
};

constexpr int ELL_MAX = 3;

namespace endcover {
// Raised when a box would have to be halved and none of its sides can be
// halved in double precision.
struct PrecisionLimit : std::runtime_error { using std::runtime_error::runtime_error; };
}

// ═══════════════════════════════════════════════════════════════════════════
//  The global quantities of a scaffold                     (items [G4], [G5])
// ═══════════════════════════════════════════════════════════════════════════
inline double muMaxOf(const Scaffold& S) {
    double mu = -ec::INF;
    for (int i = 1; i <= S.m(); ++i)
        for (size_t j = 1; j < S.G[size_t(i)].mu.size(); ++j) mu = std::max(mu, S.G[size_t(i)].mu[j]);
    return (mu == -ec::INF) ? 0.0 : mu;
}

// (5.4)  e^{mu+_max T} delta_i m < eps0/8
inline bool StageFreeze(const Scaffold& S, int i, double eps0) {
    const double muP = std::max(muMaxOf(S), 0.0);
    const double lhs = std::exp(muP * S.T()) * S.G[size_t(i)].delta * double(S.m());
    return lhs < eps0 / 8.0;
}

// (5.5)  e^{mu_max T} wmax(E_0) > eps0 / (2 sqrt(n))
inline bool NeedSplit(const Scaffold& S, double eps0, int n) {
    const double lhs = std::exp(muMaxOf(S) * S.T()) * wmax(S.E[0]);
    return lhs > eps0 / (2.0 * std::sqrt(double(n)));
}

// (5.6)
inline bool CanTerminate(const std::vector<char>& freeze, bool needSplit) {
    if (needSplit) return false;
    for (size_t i = 1; i < freeze.size(); ++i) if (!freeze[i]) return false;
    return true;
}

// ═══════════════════════════════════════════════════════════════════════════
//  One stage, computed again from the Lohner set at t_{i-1}
// ═══════════════════════════════════════════════════════════════════════════
//  G_i may have just been bisected (its level raised by one); Gold is the
//  mini-scaffold before that.  refresh: give every mini-step a new full
//  enclosure and logNorm bound (a stage that Part A refines).
inline bool walkStage(Engine& eng, Scaffold& S, int i, ec::Doubleton& D,
                      bool refresh, const MiniScaffold& Gold, bool& fullOk) {
    ++stats().stageWalks;
    MiniScaffold& G  = S.G[size_t(i)];
    const int     N  = 1 << G.ell;
    const double  t0 = S.t[size_t(i - 1)], t1 = S.t[size_t(i)];
    const double  h1 = (t1 - t0) / double(N);

    std::vector<double> pts;
    for (int j = 1; j < N; ++j) pts.push_back(t0 + double(j) * h1);
    std::vector<IVec> at;
    eng.lohner().resetStep();
    if (!stepB(eng, D, t1, pts, at)) return false;

    std::vector<IVec> E(size_t(N) + 1);
    E[0] = S.E[size_t(i - 1)];
    for (int j = 1; j < N; ++j) E[size_t(j)] = at[size_t(j - 1)];
    E[size_t(N)] = D.hull;
    // the old boxes at the same times enclose the same solutions
    const int No = int(Gold.E.size()) - 1;
    if (No >= 1 && N % No == 0) {
        const int ratio = N / No;
        for (int j = 1; j <= N; ++j)
            if (j % ratio == 0) E[size_t(j)] = ec::intersect(E[size_t(j)], Gold.E[size_t(j / ratio)]);
    }
    E[size_t(N)] = ec::intersect(E[size_t(N)], S.E[size_t(i)]);

    if (refresh || int(G.F.size()) != N + 1) {
        G.F.assign(size_t(N) + 1, IVec());
        G.mu.assign(size_t(N) + 1, 0.0);
        fullOk = true;
        for (int j = 1; j <= N; ++j) {
            const double ta = (j == 1) ? t0 : pts[size_t(j - 2)];
            const double tb = (j == N) ? t1 : pts[size_t(j - 1)];
            const Interval hj = ec::timeDiff(tb, ta);
            IVec Fj;
            const bool found = eng.fullEnclosure(E[size_t(j - 1)], hj.hi, Fj);
            if (!found) {
                Fj = S.F[size_t(i)];               // the stage's own full enclosure
                fullOk = false;
            }
            E[size_t(j)] = ec::intersect(E[size_t(j)], Fj);
            G.F[size_t(j)] = Fj;
            G.mu[size_t(j)] = eng.logNorm(Fj);
            if (found)                              // StepB's tightening by Lemma 2.1
                E[size_t(j)] = eng.tighten(E[size_t(j - 1)], hj, Fj, G.mu[size_t(j)], E[size_t(j)]);
        }
    } else {
        for (int j = 1; j <= N; ++j) E[size_t(j)] = ec::intersect(E[size_t(j)], G.F[size_t(j)]);
    }
    G.E = E;
    S.E[size_t(i)] = E[size_t(N)];
    S.D[size_t(i)] = D;
    return true;
}

// ═══════════════════════════════════════════════════════════════════════════
//  EulerTube(i)                                    (paper, Subsection 5.2)
// ═══════════════════════════════════════════════════════════════════════════
//  Theorem 5.1 on every mini-step of stage i, with h1 = Dt_i / 2^l_i,
//  mu = max_j mu^i[j] and M >= ||f^[2]|| over the mini full enclosures:
//
//    (a) Ball_{q_j}(r0 e^{mu j h1} + gamma_j),
//        gamma_j = M h1^2 sum_{l<j} e^{mu l h1}          an end-enclosure
//    (b) Box(Ball_{q_{j-1}}(r'), Ball_{q_j}(r')),
//        r' = delta + max(r0 e^{mu (j-1) h1}, r0 e^{mu j h1})   a full enclosure
//
//  q_0, q_1, ... the Euler polygon from the midpoint of E^i[0].  When q_j
//  leaves E^i[j] the tube restarts from the midpoint of E^i[j].
//  Afterwards delta_i is halved and h^i_euler updated ([G5]).
inline void EulerTube(Engine& eng, Scaffold& S, int i) {
    ++stats().tubes;
    MiniScaffold& G  = S.G[size_t(i)];
    const int     N  = 1 << G.ell;
    const double  t0 = S.t[size_t(i - 1)], t1 = S.t[size_t(i)];
    const double  dt = t1 - t0;
    const double  h1 = dt / double(N);
    const int     n  = eng.dim();

    double mu = -ec::INF;
    IVec Fu = G.F[1];
    for (int j = 1; j <= N; ++j) { mu = std::max(mu, G.mu[size_t(j)]); Fu = ec::hull(Fu, G.F[size_t(j)]); }
    const double M = eng.normF2(Fu);
    if (!std::isfinite(mu) || !std::isfinite(M)) return;

    // the grid times differ from t0 + j h1 by rounding; widen by |f| times that
    const double fmax  = ec::normBound(eng.field(Fu));
    const double errT  = 8.0 * 2.2204460492503131e-16 * (std::max(std::fabs(t1), 1.0) + double(N) * h1);
    const double margin = ec::nextUp(fmax * errT);

    const Interval H1(h1), MU(mu), MH2 = Interval(M) * ec::sqr(H1);
    IVec q = ec::midVec(G.E[0]);
    double r0 = ec::ballRadius(G.E[0]);
    int s = 0;
    Interval gam(0.0);
    for (int j = 1; j <= N; ++j) {
        if (!ec::subset(q, G.E[size_t(j - 1)])) {            // restart (condition (2.7))
            q = ec::midVec(G.E[size_t(j - 1)]);
            r0 = ec::ballRadius(G.E[size_t(j - 1)]);
            s = 0;
            gam = Interval(0.0);
        }
        const IVec qp = q;
        const IVec fq = eng.field(q);
        for (int v = 0; v < n; ++v) q[size_t(v)] = q[size_t(v)] + H1 * fq[size_t(v)];
        const Interval eS  = ec::exp(MU * Interval(double(s)) * H1);
        const Interval eS1 = ec::exp(MU * Interval(double(s + 1)) * H1);
        gam = gam + MH2 * eS;
        const double rPrev = (Interval(r0) * eS).hi, rNext = (Interval(r0) * eS1).hi;

        const double rF = (Interval(G.delta) + Interval(std::max(rPrev, rNext)) + Interval(margin)).hi;
        G.F[size_t(j)] = ec::intersect(G.F[size_t(j)], ec::hull(ballBox(qp, rF), ballBox(q, rF)));
        G.mu[size_t(j)] = eng.logNorm(G.F[size_t(j)]);

        const double rE = (Interval(rNext) + gam + Interval(margin)).hi;
        G.E[size_t(j)] = ec::intersect(G.E[size_t(j)], ballBox(q, rE));
        ++s;
    }

    G.delta /= 2.0;
    G.tubed = true;
    S.E[size_t(i)] = G.E[size_t(N)];
    IVec Fs = G.F[1];
    double mu1 = -ec::INF;
    for (int j = 1; j <= N; ++j) { Fs = ec::hull(Fs, G.F[size_t(j)]); mu1 = std::max(mu1, G.mu[size_t(j)]); }
    S.F[size_t(i)] = Fs;
    G.hEuler = std::min({dt, G.hEuler, hEuler(dt, eng.normF2(Fs), mu1, G.delta)});
}

// ═══════════════════════════════════════════════════════════════════════════
//  Split()                                         (paper, Subsection 5.3)
// ═══════════════════════════════════════════════════════════════════════════
//  Halves S.E[0] along a longest side; E0+ replaces S.E[0], and E0- goes to
//  a clone of S, which is returned.
inline Scaffold Split(Scaffold& S) {
    IVec lower, upper;
    if (!halveLongestSide(S.E[0], lower, upper))
        throw endcover::PrecisionLimit("E_0 cannot be halved in double precision");
    ++stats().splits;
    Scaffold C = S;
    S.E[0] = lower;  S.D[0].init(lower);  S.stale = true;
    C.E[0] = upper;  C.D[0].init(upper);  C.stale = true;
    return C;
}

// ═══════════════════════════════════════════════════════════════════════════
//  Refine
// ═══════════════════════════════════════════════════════════════════════════
// The scaffolds split off are appended to Qout as soon as they are made, so
// that they are kept when Refine stops with an exception.
inline void Refine(Engine& eng, Scaffold& S, double eps0, int method, int debuglevel,
                   std::vector<Scaffold>& Qout) {
    const int n = eng.dim();
    const int m = S.m();
    std::vector<char> freeze(size_t(m) + 1, 0);

    enum { NONE, BISECT, TUBE };
    enum Pass { PHASE, FINAL_TUBE, RECOMPUTE };

    // Part A (PHASE), the EulerTube calls of Part C (FINAL_TUBE), or no
    // refinement at all (RECOMPUTE): go through the stages in the order
    // 1..m, computing again what has to be computed.
    auto partA = [&](Pass pass) {
        ec::Doubleton D;
        bool chain = S.stale;
        if (chain) D.init(S.E[0]);
        for (int i = 1; i <= m; ++i) {
            MiniScaffold& G = S.G[size_t(i)];
            const MiniScaffold Gold = G;
            const double mini = (S.t[size_t(i)] - S.t[size_t(i - 1)]) / double(1 << G.ell);
            int op = NONE;
            if (pass == FINAL_TUBE) {
                if (G.tubed && mini < G.hEuler) { G.delta *= 2.0; op = TUBE; }
            } else if (pass == PHASE && method != REFINE_SPLITONLY && !freeze[size_t(i)]) {
                if (method == REFINE_TUBE && mini < G.hEuler) op = TUBE;
                else if (G.ell < ELL_MAX) { ++G.ell; op = BISECT; ++stats().bisects; }
                else freeze[size_t(i)] = 1;
            }
            if (!chain && op == NONE) continue;
            if (!chain) D = S.D[size_t(i - 1)];
            chain = true;
            bool fullOk = true;
            if (!walkStage(eng, S, i, D, op != NONE, Gold, fullOk))
                throw std::runtime_error(failedAt("Refine: StepB cannot advance", S.t[size_t(i - 1)]));
            if (op == TUBE) {
                if (fullOk) EulerTube(eng, S, i);
                else G.delta /= 2.0;
                if (pass == PHASE) freeze[size_t(i)] = StageFreeze(S, i, eps0) ? 1 : 0;
            }
        }
        S.stale = false;
    };

    int phase = 0;
    while (wmax(S.E[size_t(m)]) > eps0) {
        ++phase; ++stats().phases;
        if (phase > 100000) throw std::runtime_error("Refine: no progress");
        int nSplit = 0;

        // ---- Part A -------------------------------------------------------
        if (m > 0) partA(PHASE);
        if (method == REFINE_SPLITONLY && wmax(S.E[size_t(m)]) <= eps0) break;

        // ---- Part B : split check, (5.5) ----------------------------------
        const bool needSplit = (method == REFINE_SPLITONLY) ? true : NeedSplit(S, eps0, n);
        if (needSplit) { Qout.push_back(Split(S)); ++nSplit; }

        // ---- Part C : terminate check, (5.6) ------------------------------
        bool done = false;
        if (method != REFINE_SPLITONLY && CanTerminate(freeze, needSplit)) {
            if (m > 0) partA(FINAL_TUBE);
            if (wmax(S.E[size_t(m)]) <= eps0) done = true;
            else { Qout.push_back(Split(S)); ++nSplit; }       // E_0 must still be halved
        }

        if (debuglevel >= progress::REFINE) {
            int nFrozen = 0;
            for (int i = 1; i <= m; ++i) nFrozen += freeze[size_t(i)];
            progress::report("    Refine phase " + std::to_string(phase)
                             + ": wmax(E_m)=" + progress::sci(wmax(S.E[size_t(m)]))
                             + " wmax(E_0)=" + progress::sci(wmax(S.E[0]))
                             + " mu_max=" + progress::num(muMaxOf(S), 3)
                             + " m=" + std::to_string(m)
                             + " frozen=" + std::to_string(nFrozen)
                             + " splits=" + std::to_string(nSplit));
        }
        if (done) break;
    }
    // S.E[1..m] from the current S.E[0]
    if (S.stale && m > 0) partA(RECOMPUTE);
}
