#pragma once
// ===========================================================================
//  endcover.h  --  EndCover_f(B0, H, eps0) -> C    (paper, Subsection 3.3)
//
//      C <- {}                          initialise the eps0-cover
//      Q0 <- {Init(B0)}                 initialise the queue of scaffolds
//      While (Q0 != {})
//          S <- Q0.pop()
//          Q0.push(S.Refine(eps0))
//          While (S.T < H)
//              S.Extend(H, eps0)
//              Q0.push(S.Refine(eps0))
//          C.push(S.E[m])
//      Return C
//
//  When a stage cannot be added (StepA or StepB fails), the initial box of
//  the scaffold is halved and both halves start again as new scaffolds.
//
//  With debug >= 1 every processed scaffold is reported on one line; see
//  progress.h.
// ===========================================================================

#include <functional>
#include <string>
#include <vector>
#include "refine.h"

namespace endcover {

// The share of B0 that its sub-box B makes up, measured in the coordinates
// in which B0 has positive width.
inline double shareOf(const IVec& B, const IVec& B0) {
    double s = 1.0;
    for (size_t i = 0; i < B0.size(); ++i) {
        const double w0 = B0[i].hi - B0[i].lo;
        if (w0 > 0.0) s *= (B[i].hi - B[i].lo) / w0;
    }
    return s;
}

struct EndCoverResult {
    std::vector<IVec> cover;      // C
    std::vector<IVec> initBoxes;  // S.E[0] of the scaffold behind each box of C
};

inline EndCoverResult EndCover(Engine& eng, const IVec& B0, double H, double eps0,
                               int method, int debuglevel = 0) {
    struct Pending { Scaffold S; int depth; };
    std::vector<Pending> Q0;
    Q0.push_back({Init(B0), 0});
    EndCoverResult result;
    long runs = 0;
    int deepest = 0;
    double done = 0.0;

    const auto col = progress::column;
    auto report = [&](int depth, const IVec& B, const std::string& wEnd, size_t queued,
                      const std::string& outcome) {
        progress::report(col(std::to_string(runs), 5) + col(std::to_string(depth), 6)
                         + col(progress::sci(wmax(B)), 9) + col(wEnd, 10)
                         + col(std::to_string(queued), 6)
                         + col(progress::percent(done), 8) + "  " + outcome);
    };
    if (debuglevel >= progress::SUBBOX)
        progress::header(col("run", 5) + col("depth", 6) + col("wmax(B)", 9)
                         + col("wmax(E_m)", 10) + col("queue", 6) + col("done", 8)
                         + "  outcome");

    while (!Q0.empty()) {
        Pending P = std::move(Q0.back());
        Q0.pop_back();
        Scaffold& S = P.S;
        const IVec B = S.E[0];
        ++runs;
        int splitOff = 0;
        // the scaffolds that Refine splits off, moved to Q0 after every call
        // and also when a call stops with an exception
        std::vector<Scaffold> out;
        auto push = [&]() {
            for (Scaffold& c : out) { ++splitOff; Q0.push_back({std::move(c), P.depth + splitOff}); }
            out.clear();
        };
        try {
            Refine(eng, S, eps0, method, debuglevel, out);
            push();
            while (S.T() < H) {
                Extend(eng, S, H, eps0, debuglevel);
                Refine(eng, S, eps0, method, debuglevel, out);
                push();
            }
            result.cover.push_back(S.E[size_t(S.m())]);
            result.initBoxes.push_back(S.E[0]);
            done += shareOf(S.E[0], B0);
            deepest = std::max(deepest, P.depth + splitOff);
            if (debuglevel >= progress::SUBBOX) {
                std::string outcome = "resolved, m=" + std::to_string(S.m());
                if (splitOff > 0)
                    outcome += ", E_0 -> " + progress::sci(wmax(S.E[0])) + ", "
                             + std::to_string(splitOff) + " split off";
                report(P.depth, B, progress::sci(wmax(S.E[size_t(S.m())])), Q0.size(), outcome);
            }
        } catch (const PrecisionLimit&) {
            throw;
        } catch (const std::exception& ex) {
            push();
            IVec lower, upper;
            if (!halveLongestSide(S.E[0], lower, upper))
                throw PrecisionLimit(std::string(ex.what())
                    + "\nThe sub-box of B0 on which this happened cannot be halved in double precision.");
            ++stats().splits;
            Q0.push_back({Init(upper), P.depth + splitOff + 1});
            Q0.push_back({Init(lower), P.depth + splitOff + 1});
            if (debuglevel >= progress::SUBBOX)
                report(P.depth, B, "-", Q0.size(), std::string("split: ") + ex.what());
        }
    }
    if (debuglevel >= progress::SUBBOX)
        progress::report("EndCover finished: " + std::to_string(runs)
                         + (runs == 1 ? " scaffold" : " scaffolds") + " processed, deepest level "
                         + std::to_string(deepest) + ", #(C)=" + std::to_string(result.cover.size()));
    return result;
}

} // namespace endcover
