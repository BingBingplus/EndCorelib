#pragma once
// ===========================================================================
//  types.h  --  EndCover for IVP (reference implementation)
//
//  Boxes and the scaffold of
//
//      B. Zhang and C. Yap,
//      "End Cover for Initial Value Problem: Complete Validated Algorithm
//       with Complexity Analysis".
//
//  NOTATION (paper  <->  code)
//  ---------------------------------------------------------------------
//      B, B0            IVec                     axis-aligned box
//      wmax(B)          ec::wmax()               max-width          (Sec. 2.1)
//      Ball(B)          ec::ballRadius()         radius of the smallest ball
//      S = (t, E, F, G) struct Scaffold          scaffold           (Sec. 3.2)
//        S.t, S.E, S.F, S.G                      index 0..m as in the paper
//        S.D[i]         the Lohner set at t_i (StepB continues from it)
//      G[i] = ((l_i, E^i, F^i), mu^i, (delta_i, h^i_euler))
//                       struct MiniScaffold      mini-scaffold      (Sec. 5.1)
//      C                struct CoverResult       the eps-cover      (Sec. 1)
// ===========================================================================

#include <iomanip>
#include <iostream>
#include <sstream>
#include <string>
#include <vector>
#include "stepAB.h"

using ec::wmax;

// The two halves of B along a longest side: lower and upper.  A side can be
// halved when its midpoint is a double strictly between its end points.
// Returns false when no side of B can be halved.
inline bool halveLongestSide(const IVec& B, IVec& lower, IVec& upper) {
    int k = -1;
    double w = 0.0;
    for (size_t i = 0; i < B.size(); ++i) {
        const double a = B[i].lo, b = B[i].hi, c = (a + b) / 2.0;
        if (a < c && c < b && b - a > w) { k = int(i); w = b - a; }
    }
    if (k < 0) return false;
    const double a = B[size_t(k)].lo, b = B[size_t(k)].hi, c = (a + b) / 2.0;
    lower = B; lower[size_t(k)] = Interval(a, c);
    upper = B; upper[size_t(k)] = Interval(c, b);
    return true;
}

inline IVec ballBox(const IVec& q, double r) {
    IVec b(q.size());
    for (size_t k = 0; k < q.size(); ++k) b[k] = Interval(ec::nextDown(q[k].lo - r), ec::nextUp(q[k].hi + r));
    return b;
}

inline std::string boxString(const IVec& B, int prec = 6) {
    std::ostringstream os;
    os << std::fixed << std::setprecision(prec) << "{";
    for (size_t i = 0; i < B.size(); ++i)
        os << "[" << B[i].lo << ", " << B[i].hi << "]" << (i + 1 < B.size() ? "," : "");
    os << "}";
    return os.str();
}

// ═══════════════════════════════════════════════════════════════════════════
//  Data structures
// ═══════════════════════════════════════════════════════════════════════════

// Mini-scaffold  G[i] = ((l_i, E^i, F^i), mu^i, (delta_i, h^i_euler))
// (paper, Subsection 5.1, items [G1]-[G5]).  Index j of E runs over
// 0..2^l_i, of F and mu over 1..2^l_i (entry 0 unused).
struct MiniScaffold {
    int               ell = 0;      // l_i                                     [G1]
    std::vector<IVec> E;            // the mini end-enclosures                 [G3]
    std::vector<IVec> F;            // the mini full-enclosures                [G3]
    std::vector<double> mu;         // logNorm bounds of the mini-steps        [G4]
    double            delta = 0.0;  // delta_i                                 [G5]
    double            hEuler = 0.0; // h^i_euler                               [G5]
    bool              tubed = false;// EulerTube(i) has been applied
};

// Scaffold  S = (t, E, F, G)                      (paper, Subsection 3.2)
// Stage i is (E_{i-1}, Dt_i, F_i, E_i); each E_i contains End(E_0, t_i).
// D[i] is the Lohner set at t_i, from which StepB continues.
struct Scaffold {
    std::vector<double>       t;
    std::vector<IVec>         E;
    std::vector<IVec>         F;     // F[0] unused
    std::vector<MiniScaffold> G;     // G[0] unused
    std::vector<ec::Doubleton> D;
    bool stale = false;              // E[0] changed since the stages were computed

    int    m() const { return int(t.size()) - 1; }
    double T() const { return t.back(); }
};

// Init(B): the 0-stage scaffold with S.E[0] = B          (paper, Subsection 3.3)
inline Scaffold Init(const IVec& B) {
    Scaffold S;
    S.t = {0.0};
    S.E = {B};
    S.F = {B};
    S.G = {MiniScaffold()};
    ec::Doubleton d;
    d.init(B);
    S.D = {d};
    return S;
}

// Result of a cover computation.
//   E0   : the initial sub-boxes of the scaffolds behind the boxes of C
//   C    : the eps-cover of End(B0,H)
//   hull : Box(C), the "B1" column of Table 2 in the paper
struct CoverResult {
    std::vector<IVec> E0;
    std::vector<IVec> C;
    IVec              hull;
};
