// ===========================================================================
//  src/tools/trajectory.cpp  --  EndCoretraj
//
//  A validated trajectory printer, used for the top row of Figure 1 and by
//  src/repro/verify_cover.sh.
//
//  It applies StepB, Lohner's method as EndCorelib uses it, from the box B
//  to the time T, and prints the enclosures on the uniform time grid
//  0, dt, 2 dt, ..., T, one line per grid point:
//
//      t   lo_1 hi_1   lo_2 hi_2   ...   lo_n hi_n
//
//  Every printed box is a rigorous enclosure of x(t) for all x(0) in B.
//  Unlike EndCorelib this tool makes no attempt to control the width: it
//  simply shows where the validated solution goes, which is what Figure 1
//  (top right) displays.  If Lohner's method cannot advance, the program
//  stops and says so.
//
//  Usage
//      ./EndCoretraj n  var_1..var_n  f_1..f_n  order T dt  lo_1 hi_1 .. lo_n hi_n
//
//  Example (undamped pendulum from the point (0,2), to t = 20, step 0.02):
//      ./EndCoretraj 2 x y y "-sin(x)" 20 20 0.02  0 0  2 2
// ===========================================================================

#include <cmath>
#include <iomanip>
#include <iostream>
#include <memory>
#include <stdexcept>
#include <string>
#include <vector>

#include "../extend.h"
#include "../symparse.h"

static void printLine(double t, const IVec& B) {
    std::cout << t;
    for (const Interval& x : B) std::cout << ' ' << x.lo << ' ' << x.hi;
    std::cout << "\n";
}

int main(int argc, char* argv[]) {
    try {
        if (argc < 6) throw std::runtime_error("too few arguments");
        const int n = std::stoi(argv[1]);
        if (n <= 0) throw std::runtime_error("n must be > 0");
        if (argc != 5 + 4 * n) throw std::runtime_error("wrong number of arguments");

        std::vector<std::string> SVar, SFun;
        for (int i = 0; i < n; ++i) SVar.push_back(argv[2 + i]);
        for (int i = 0; i < n; ++i) SFun.push_back(expand_expression(argv[2 + n + i]));

        const int    order = std::stoi(argv[2 + 2 * n]);
        const double T     = std::stod(argv[3 + 2 * n]);
        const double dt    = std::stod(argv[4 + 2 * n]);
        if (order < 3 || !(T > 0.0) || !(dt > 0.0))
            throw std::runtime_error("need order >= 3, T > 0, dt > 0");

        IVec B(static_cast<size_t>(n));
        for (int i = 0; i < n; ++i) {
            const double lo = std::stod(argv[5 + 2 * n + 2 * i]);
            const double hi = std::stod(argv[5 + 2 * n + 2 * i + 1]);
            if (lo > hi) throw std::runtime_error("lo > hi in the initial box");
            B[size_t(i)] = Interval(lo, hi);
        }

        std::unique_ptr<ec::VectorField> f;
        try {
            f = std::make_unique<ec::VectorField>(SVar, SFun);
        } catch (const std::exception& e) {
            throw std::runtime_error(std::string("cannot read the right-hand side: ") + e.what());
        }
        Engine eng(*f, order);
        ec::Lohner& L = eng.lohner();

        // the grid 0, dt, 2 dt, ..., T
        std::vector<double> grid;
        const long steps = static_cast<long>(std::ceil(T / dt));
        for (long k = 1; k < steps; ++k) {
            const double tk = double(k) * dt;
            if (tk < T) grid.push_back(tk);
        }
        grid.push_back(T);

        std::cout << "# t";
        for (int i = 0; i < n; ++i)
            std::cout << "  " << SVar[size_t(i)] << "_lo  " << SVar[size_t(i)] << "_hi";
        std::cout << "\n" << std::setprecision(17);
        printLine(0.0, B);

        ec::Doubleton D;
        D.init(B);
        L.resetStep();
        ec::StepData sd;
        size_t k = 0;
        while (k < grid.size()) {
            if (!L.step(D, T, &sd)) {
                std::cerr << "Lohner's method cannot advance at t = " << D.t << "\n";
                return 1;
            }
            for (; k < grid.size() && grid[k] <= D.t; ++k)
                printLine(grid[k], grid[k] == D.t ? D.hull : L.denseAt(sd, grid[k]));
        }
        return 0;
    } catch (const std::exception& e) {
        std::cerr << "EndCoretraj: " << e.what() << "\n\n"
                  << "Usage: EndCoretraj n var_1..var_n f_1..f_n order T dt "
                     "lo_1 hi_1 .. lo_n hi_n\n"
                     "e.g.:  EndCoretraj 2 x y y \"-sin(x)\" 20 20 0.02  0 0  2 2\n";
        return 2;
    }
}
