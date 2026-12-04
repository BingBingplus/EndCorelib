#pragma once
// ===========================================================================
//  extend.h  --  S.Extend(H, eps0)                 (paper, Section 4)
//
//      (h, F_{m+1})  <- StepA(S.E[m], H - S.T, eps0)          Subsection 4.1
//      E_{m+1}       <- StepB(S.E[m], h, F_{m+1})             Subsection 4.2
//      G_{m+1}       <- ((0, (S.E[m], E_{m+1}), (F_{m+1})), mu, (eps0, h_euler))
//
//  with mu >= mu_2(J_f(F_{m+1})) and h_euler = h_euler(h, ||f^[2](F_{m+1})||,
//  mu, eps0) of equation (2.6).
//
//  StepB is Lohner's method.  It keeps its set in the doubleton form, and
//  the scaffold stores that set at every t_i next to the box E_i; StepB
//  continues from the stored set, so that the propagation from E_0 to t_m
//  is one chain of Lohner steps.  Inside a stage, Lohner's method takes the
//  steps its step control asks for, and the boxes at intermediate times come
//  from the same steps (dense output).  The box is then tightened with the
//  logarithmic-norm estimate of Lemma 2.1 (Engine::tighten).
// ===========================================================================

#include <sstream>
#include "types.h"
#include "progress.h"

// "<what> at t=<t> (H=<H>)": failures say how far the scaffold got.
inline std::string failedAt(const char* what, double t, double H) {
    std::ostringstream os;
    os << what << " at t=" << progress::num(t) << " (H=" << progress::num(H) << ")";
    return os.str();
}
// "<what> at t=<t>"
inline std::string failedAt(const char* what, double t) {
    std::ostringstream os;
    os << what << " at t=" << progress::num(t);
    return os.str();
}

// Work counters, reported with debug >= 2.
struct Stats {
    long lohnerSteps = 0;
    long stageWalks  = 0;
    long phases      = 0;
    long splits      = 0;
    long tubes       = 0;
    long bisects     = 0;
};
inline Stats& stats() { static Stats s; return s; }

// StepB along a stage: Lohner's method from the set D to the time tEnd, with
// the enclosures at the times pts (increasing, before tEnd).  Returns false
// when Lohner's method cannot advance.
inline bool stepB(Engine& eng, ec::Doubleton& D, double tEnd,
                  const std::vector<double>& pts, std::vector<IVec>& at) {
    ec::Lohner& L = eng.lohner();
    at.assign(pts.size(), IVec());
    size_t k = 0;
    ec::StepData sd;
    while (D.t < tEnd) {
        if (!L.step(D, tEnd, pts.empty() ? nullptr : &sd)) return false;
        ++stats().lohnerSteps;
        while (k < pts.size() && pts[k] <= D.t) {
            at[k] = (pts[k] == D.t) ? D.hull : L.denseAt(sd, pts[k]);
            ++k;
        }
    }
    return true;
}

// ---------------------------------------------------------------------------
//  Extend
// ---------------------------------------------------------------------------
inline void Extend(Engine& eng, Scaffold& S, double H, double eps0, int debuglevel) {
    const int    m  = S.m();
    const IVec   Em = S.E[size_t(m)];
    const double T  = S.T();

    // StepA
    std::pair<double, IVec> a;
    IVec Fwide;
    try {
        a = eng.stepA(Em, H - T, eps0, &Fwide);
    } catch (const std::exception&) {
        throw std::runtime_error(failedAt("Extend: StepA finds no admissible step", T, H));
    }
    const double h  = a.first;
    IVec         F1 = a.second;

    // the stage [T, tNew]; F1 is certified for its exact length
    double tNew = std::min(T + h, H);
    if (!(tNew > T)) throw std::runtime_error(failedAt("Extend: stage of zero length", T, H));
    const double hc = ec::timeDiff(tNew, T).hi;
    if (hc > h) {
        IVec Fc;
        if (!eng.admissible(Em, hc, Fwide, Fc))
            throw std::runtime_error(failedAt("Extend: StepA finds no admissible step", T, H));
        F1 = Fc;
    }

    // StepB, continuing the stored Lohner set, and the tightening by Lemma 2.1
    ec::Doubleton D = S.D[size_t(m)];
    eng.lohner().resetStep();
    std::vector<IVec> none;
    if (!stepB(eng, D, tNew, {}, none))
        throw std::runtime_error(failedAt("Extend: StepB cannot advance", T, H));
    const double mu = eng.logNorm(F1);
    const IVec E1 = eng.tighten(Em, ec::timeDiff(tNew, T), F1, mu, ec::intersect(D.hull, F1));

    // G_{m+1}
    MiniScaffold G;
    G.ell    = 0;
    G.E      = {Em, E1};
    G.F      = {IVec(), F1};
    G.mu     = {0.0, mu};
    G.delta  = eps0;
    G.hEuler = hEuler(tNew - T, eng.normF2(F1), mu, eps0);

    S.t.push_back(tNew);
    S.E.push_back(E1);
    S.F.push_back(F1);
    S.G.push_back(G);
    S.D.push_back(D);

    if (debuglevel >= progress::STAGE)
        progress::report("      stage " + std::to_string(S.m())
                         + ": t=" + progress::num(tNew)
                         + " h=" + progress::sci(tNew - T)
                         + " wmax(E)=" + progress::sci(wmax(E1))
                         + " E=" + progress::box(E1));
}
