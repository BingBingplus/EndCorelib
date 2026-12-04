// ===========================================================================
//  EndCorelib.cpp  --  EndCover for the Initial Value Problem
//
//  Reference implementation for
//
//      B. Zhang and C. Yap,
//      "End Cover for Initial Value Problem: Complete Validated Algorithm
//       with Complexity Analysis".
//
//  Given an autonomous ODE  x' = f(x),  a box B0, a horizon H and an error
//  bound eps > 0, the program computes a finite set C of boxes with
//
//      End(B0,H)  subset  Union(C)  subset  End(B0,H) + [-eps,eps]^n .
//
//  ------------------------------------------------------------------------
//  USAGE
//
//    ./EndCorelib output_mode mode method stepB tubedegree n
//              var_1 ... var_n  f_1 ... f_n
//              eps order T debug
//              lo_1 hi_1 ... lo_n hi_n
//
//    output_mode  progressive output level, 0..4 (see below)
//    mode         0 = EndCover (cover all of B0)   1 = Boundary (cover dB0)
//    method       which refinement operators Refine may use (see refine.h)
//                   0 = Bisect + EulerTube + Split   (Refine of Section 5)
//                   1 = Bisect + Split
//                   2 = Split only
//    stepB        0 = Lohner's method (Subsection 4.2), the only value
//    tubedegree   0 or 1 = the Euler tube of Section 5.2, threshold (2.6)
//    n            dimension
//    eps          the error bound eps of equation (1.3)
//    order        Taylor order k used by StepB (the paper uses 20)
//    T            the horizon H
//    debug        progress reports on standard error (see progress.h)
//                   0 = silent
//                   1 = one line per scaffold taken from the queue
//                   2 = + one line per phase of Refine
//                   3 = + one line per stage appended by Extend
//    lo_i hi_i    the initial box B0
//
//  OUTPUT LEVELS (progressive: level k also prints everything below k)
//
//    0   time(ms)
//    1   + Hull(T), B1 = (mid) +- (half-width), wmax
//    2   + #(C), #E0, wmax over the individual boxes of C
//    3   + writes E0.txt, E1.txt (E1 = the cover C only), convex_hull.txt (2D)
//    4   + writes E_0.txt, E_1.txt for plotting: E_1 additionally contains
//          the images of every E0 box at times 0.1/0.4/0.7 and, in 2D, the
//          trajectories of the four corners of B0
//
//  Every run appends one row to the cumulative log "out.txt".
// ===========================================================================

#include <iostream>
#include <fstream>
#include <sstream>
#include <chrono>
#include <vector>
#include <string>
#include <iomanip>
#include <cstdlib>
#include <functional>
#include <stdexcept>
#include <cmath>
#include <algorithm>
#include <memory>

#include "boundary.h"   // EndCover, the Boundary mode, convex hull
#include "symparse.h"

using namespace std;

// ---------------------------------------------------------------------------
//  Small helpers
// ---------------------------------------------------------------------------

static const char* modeName(int m)   { return m == 0 ? "EndCover" : "Boundary"; }
static const char* methodName(int m) {
    switch (m) {
    case REFINE_TUBE:      return "tube";
    case REFINE_BISECT:    return "bisect";
    case REFINE_SPLITONLY: return "splitonly";
    default:               return "?";
    }
}

static void saveBoxes(const std::vector<IVec>& boxes, const std::string& fname,
                      bool verbose) {
    std::ofstream fout(fname);
    if (!fout) { std::cerr << "Cannot open " << fname << "\n"; return; }
    fout << std::scientific << std::setprecision(17);
    for (size_t i = 0; i < boxes.size(); ++i) {
        fout << "Box " << i << ": ";
        for (size_t d = 0; d < boxes[i].size(); ++d) {
            fout << "[" << boxes[i][d].lo << ", " << boxes[i][d].hi << "]";
            if (d + 1 < boxes[i].size()) fout << " x ";
        }
        fout << "\n";
    }
    if (verbose)
        std::cout << "written -> " << fname << " (" << boxes.size() << " boxes)\n";
}

// "(m1, m2, ...) +- (r1, r2, ...)" -- the B1 column of Table 2.
static std::string midRadString(const IVec& B) {
    std::ostringstream os;
    os << std::fixed << std::setprecision(6);
    os << "(";
    for (size_t i = 0; i < B.size(); ++i) {
        os << (B[i].lo + B[i].hi) / 2.0;
        if (i + 1 < B.size()) os << ", ";
    }
    os << ") +- (";
    for (size_t i = 0; i < B.size(); ++i) {
        os << (B[i].hi - B[i].lo) / 2.0;
        if (i + 1 < B.size()) os << ", ";
    }
    os << ")";
    return os.str();
}

// One tab-separated row per run, appended to out.txt.
static void appendLog(const std::string& tag, int mode, int method,
                      double eps, int order, double H, int n,
                      const IVec& B0, const IVec& B1,
                      size_t nCover, double timeSec) {
    const bool fresh = !std::ifstream("out.txt").good();
    std::ofstream f("out.txt", std::ios::app);
    if (!f) return;
    if (fresh) {
        f << "# EndCover run log.  One row per run; columns are tab separated.\n"
             "# tag\tmode\tmethod\teps\torder\tH\tn\tB1_mid\tB1_halfwidth"
             "\twmax(B1)\ttime_s\t#C\tB0\n";
    }
    f << std::setprecision(12);
    f << tag << '\t' << modeName(mode) << '\t' << methodName(method) << '\t'
      << eps << '\t' << order << '\t' << H << '\t' << n << '\t';
    f << '(';
    for (int i = 0; i < n; ++i) { f << (B1[size_t(i)].lo + B1[size_t(i)].hi) / 2.0; if (i + 1 < n) f << ','; }
    f << ")\t(";
    for (int i = 0; i < n; ++i) { f << (B1[size_t(i)].hi - B1[size_t(i)].lo) / 2.0; if (i + 1 < n) f << ','; }
    f << ")\t" << wmax(B1) << '\t' << timeSec << '\t' << nCover << '\t' << boxString(B0, 12) << '\n';
}

// An enclosure of End(B, s), for the plots of output mode 4.
static IVec imageAt(Engine& eng, const IVec& B, double s) {
    ec::Doubleton D;
    D.init(B);
    eng.lohner().resetStep();
    std::vector<IVec> none;
    if (!stepB(eng, D, s, {}, none)) return B;
    return D.hull;
}

static void usage() {
    std::cerr <<
      "Usage: EndCorelib output_mode mode method stepB tubedegree n \\\n"
      "               var1 ... varn  f1 ... fn \\\n"
      "               eps order T debug  lo1 hi1 ... lon hin\n\n"
      "  output_mode 0=time 1=+hull 2=+counts 3=+E0/E1 files 4=+plot files\n"
      "  mode        0=EndCover 1=Boundary\n"
      "  method      0=tube (default) 1=bisect 2=splitonly\n"
      "  stepB       0 (Lohner's method)\n"
      "  tubedegree  0 or 1: the Euler tube\n"
      "  debug       0=silent 1=per scaffold 2=+Refine phases 3=+stages (on stderr)\n";
}

// ═══════════════════════════════════════════════════════════════════════════
//  main
// ═══════════════════════════════════════════════════════════════════════════
int main(int argc, char* argv[]) {
    std::cout << std::unitbuf;
    progress::elapsed();          // the progress reports count from here

    int    output_mode = 2;
    int    mode        = 0;   // 0 = EndCover, 1 = Boundary
    int    method      = REFINE_TUBE;
    int    stepB_type  = 0;
    int    tubedegree  = 0;
    int    n           = 0;
    double eps         = 1.0;
    int    order       = 20;
    double T           = 1.0;
    int    debuglevel  = 0;
    std::vector<std::string> SVar, SFun;
    IVec B;

    // ── Argument parsing ────────────────────────────────────────────────
    try {
        if (argc < 11) throw std::runtime_error("too few arguments");

        output_mode = std::stoi(argv[1]);
        mode        = std::stoi(argv[2]);
        method      = std::stoi(argv[3]);
        stepB_type  = std::stoi(argv[4]);
        tubedegree  = std::stoi(argv[5]);
        n           = std::stoi(argv[6]);
        if (n <= 0) throw std::runtime_error("n must be > 0");
        if (mode   < 0 || mode   > 1) throw std::runtime_error("mode must be 0 or 1");
        if (method < 0 || method > 2) throw std::runtime_error("method must be 0, 1 or 2");
        if (stepB_type != 0) throw std::runtime_error("stepB must be 0 (Lohner's method)");
        if (argc < 11 + 2 * n) throw std::runtime_error("too few arguments");

        for (int i = 0; i < n; ++i) SVar.push_back(argv[7 + i]);
        for (int i = 0; i < n; ++i) SFun.push_back(argv[7 + n + i]);

        eps        = std::stod(argv[7 + 2 * n]);
        order      = std::stoi(argv[8 + 2 * n]);
        T          = std::stod(argv[9 + 2 * n]);
        debuglevel = std::stoi(argv[10 + 2 * n]);
        if (eps   <= 0.0) throw std::runtime_error("eps must be > 0");
        if (T     <= 0.0) throw std::runtime_error("T must be > 0");
        if (order <  3  ) throw std::runtime_error("order must be >= 3");
        if (debuglevel < 0) throw std::runtime_error("debug must be 0, 1, 2 or 3");
        if (tubedegree < 0 || tubedegree > 1)
            throw std::runtime_error("tubedegree must be 0 or 1: EulerTube follows the Euler"
                                     " polygon, whose step-size threshold is (2.6)");

        if (argc < 11 + 4 * n) throw std::runtime_error("missing interval bounds");
        B.resize(size_t(n));
        for (int i = 0; i < n; ++i) {
            double lo = std::stod(argv[11 + 2 * n + 2 * i]);
            double hi = std::stod(argv[11 + 2 * n + 2 * i + 1]);
            if (lo > hi) throw std::runtime_error("lo > hi in the initial box");
            B[size_t(i)] = Interval(lo, hi);
        }
    } catch (const std::exception& e) {
        std::cerr << "Argument error: " << e.what() << "\n\n";
        usage();
        return 2;
    }

    tubedegree = 1;                // 0 and 1 both select the Euler tube

    // ── Build the vector field ──────────────────────────────────────────
    for (int i = 0; i < n; ++i) SFun[size_t(i)] = expand_expression(SFun[size_t(i)]);
    std::unique_ptr<ec::VectorField> field;
    try {
        field = std::make_unique<ec::VectorField>(SVar, SFun);
    } catch (const std::exception& e) {
        std::cerr << "Cannot read the right-hand side: " << e.what() << "\n";
        return 2;
    }
    Engine eng(*field, order);

    const double eps0 = eps;
    const bool   chat = (output_mode >= 3);   // progress chatter

    if (output_mode >= 1) {
        std::cout << "EndCorelib  mode=" << modeName(mode)
                  << "  method=" << methodName(method)
                  << "  stepB=lohner"
                  << "  tubedegree=" << tubedegree
                  << "  order=" << order << "  n=" << n << "\n"
                  << "         f  = (";
        for (int i = 0; i < n; ++i) { std::cout << SFun[size_t(i)]; if (i + 1 < n) std::cout << ", "; }
        std::ostringstream b0;
        b0 << "{";
        for (int i = 0; i < n; ++i)
            b0 << "[" << B[size_t(i)].lo << ", " << B[size_t(i)].hi << "]" << (i + 1 < n ? "," : "");
        b0 << "}";
        std::cout << ")\n         B0 = " << b0.str() << "   H=" << T << "   eps=" << eps0 << "\n";
    }

    CoverResult Dat;
    Dat.hull = B;

    auto t0 = std::chrono::high_resolution_clock::now();

    try {
        if (mode == 0) {
            // ── mode 0 : EndCover                (paper, Subsection 3.3)
            endcover::EndCoverResult res = endcover::EndCover(eng, B, T, eps0, method, debuglevel);
            Dat.C  = res.cover;
            Dat.E0 = res.initBoxes;
        } else {
            // ── mode 1 : Boundary, EndCover on each face of B0
            BoundaryCover(Dat, eng, B, T, eps0, method, debuglevel, chat);
        }
    } catch (const endcover::PrecisionLimit& ex) {
        std::cerr << "[" << modeName(mode) << " stopped] double precision exhausted\n"
                  << ex.what() << "\nTry a smaller T.\n";
        return 3;
    } catch (const std::exception& ex) {
        std::cerr << "[" << modeName(mode) << " stopped] " << ex.what()
                  << "\nTry a larger eps or a smaller T.\n";
        return 3;
    }

    auto t1 = std::chrono::high_resolution_clock::now();
    const double elapsedSec =
        std::chrono::duration_cast<std::chrono::microseconds>(t1 - t0).count() / 1e6;

    if (debuglevel >= progress::REFINE) {
        const Stats& st = stats();
        progress::report("work: " + std::to_string(st.lohnerSteps) + " Lohner steps, "
                         + std::to_string(st.stageWalks) + " stage walks, "
                         + std::to_string(st.phases) + " Refine phases, "
                         + std::to_string(st.splits) + " splits, "
                         + std::to_string(st.bisects) + " bisections, "
                         + std::to_string(st.tubes) + " EulerTube calls");
    }

    // ── B1 = Box(C) : the bounding box of the cover ─────────────────────
    if (!Dat.C.empty()) {
        IVec hull = Dat.C.front();
        for (size_t i = 1; i < Dat.C.size(); ++i) hull = ec::hull(hull, Dat.C[i]);
        Dat.hull = hull;
    }
    double wmaxC = 0.0;
    for (const auto& b : Dat.C) wmaxC = std::max(wmaxC, wmax(b));

    // ── Reporting (progressive) ─────────────────────────────────────────
    std::cout << "time(ms)=" << static_cast<long long>(elapsedSec * 1000.0 + 0.5) << "\n";

    if (output_mode >= 1) {
        std::cout << std::fixed << std::setprecision(6);
        std::cout << "Hull(T=" << T << ")=" << boxString(Dat.hull, 6) << "\n"
                  << "B1=" << midRadString(Dat.hull) << "\n"
                  << "wmax(B1)=" << wmax(Dat.hull) << "\n";
    }
    if (output_mode >= 2) {
        std::cout << "#(C)=" << Dat.C.size() << "  #E0=" << Dat.E0.size()
                  << "  max_{B in C} wmax(B)=" << wmaxC << "\n";
        if (wmaxC > eps0)
            std::cout << "note: C contains boxes wider than eps; for their sub-boxes of B0,"
                         " E_0 could not\n      be halved further in double precision.\n";
    }

    // ── Files ────────────────────────────────────────────────────────────
    if (output_mode >= 3) {
        saveBoxes(Dat.E0, "E0.txt", chat);
        saveBoxes(Dat.C,  "E1.txt", chat);
        if (n == 2) saveConvexHull2D(Dat.C, "convex_hull.txt", chat);
    }

    if (output_mode >= 4) {
        // Plotting extras: images of every E0 box at intermediate times and,
        // in 2D, the trajectories of the four corners of B0.
        std::vector<double> snap = {0.1, 0.4, 0.7};
        snap.erase(std::remove_if(snap.begin(), snap.end(),
                    [&](double s){ return s > T + 1e-14; }), snap.end());

        std::vector<IVec> plotE0 = Dat.E0;
        std::vector<IVec> plotE1 = Dat.C;
        for (const auto& e0 : Dat.E0)
            for (double s : snap)
                plotE1.push_back(imageAt(eng, e0, s));

        if (n == 2) {
            std::vector<double> ct = snap;
            ct.push_back(T);
            for (int i = 0; i < 4; ++i) {
                IVec corner(2);
                corner[0] = Interval((i & 1) ? B[0].hi : B[0].lo);
                corner[1] = Interval((i & 2) ? B[1].hi : B[1].lo);
                plotE0.push_back(corner);
                for (double s : ct) plotE1.push_back(imageAt(eng, corner, s));
            }
            saveConvexHull2D(Dat.E0, "convex_hull_E0.txt", chat);
        }
        saveBoxes(plotE0, "E_0.txt", chat);
        saveBoxes(plotE1, "E_1.txt", chat);
    }

    appendLog(mode == 0 ? "EndCover" : "Boundary", mode, method,
              eps0, order, T, n, B, Dat.hull, Dat.C.size(), elapsedSec);
    return 0;
}
