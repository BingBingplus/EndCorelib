#pragma once
// ===========================================================================
//  boundary.h  --  the Boundary covering mode, and the 2-D convex hull
//
//  mode = 0 (EndCover)  EndCover covers all of B0 (see EndCorelib.cpp).
//  mode = 1 (Boundary)  EndCover is applied to each of the 2n faces of B0 --
//                       the four edges in 2D.  For a flow, the image of the
//                       boundary bounds the image of the interior, so the
//                       hull of the boundary cover is an enclosure of
//                       End(B0,H) whenever End(B0,H) is simply connected.
// ===========================================================================

#include <algorithm>
#include <fstream>
#include <iomanip>
#include <string>
#include "endcover.h"

// The faces are taken in the order x_1 = lo, x_1 = hi, x_2 = lo, ...  Each
// face is a box of B0 with one coordinate fixed, and EndCover splits it
// along its other coordinates.
inline void BoundaryCover(CoverResult& Sdata, Engine& eng, const IVec& B0, double H,
                          double eps0, int method, int debuglevel, bool verbose = true) {
    const size_t dim = B0.size();
    for (size_t fixDim = 0; fixDim < dim; ++fixDim) {
        for (int side = 0; side < 2; ++side) {
            IVec face = B0;
            const double fv = side == 0 ? B0[fixDim].lo : B0[fixDim].hi;
            face[fixDim] = Interval(fv);
            const std::string name = "face x" + std::to_string(fixDim + 1) + "=" + progress::num(fv);
            if (debuglevel >= progress::SUBBOX) progress::report(name);
            endcover::EndCoverResult res = endcover::EndCover(eng, face, H, eps0, method, debuglevel);
            Sdata.C.insert(Sdata.C.end(), res.cover.begin(), res.cover.end());
            Sdata.E0.insert(Sdata.E0.end(), res.initBoxes.begin(), res.initBoxes.end());
            if (verbose)
                std::cout << "  [Boundary] " << name << ": " << res.cover.size() << " boxes\n";
        }
    }
    Sdata.hull = B0;
    for (size_t i = 0; i < Sdata.C.size(); ++i)
        Sdata.hull = (i == 0) ? Sdata.C[0] : ec::hull(Sdata.hull, Sdata.C[i]);
}

// ═══════════════════════════════════════════════════════════════════════════
//  2-D convex hull of a box list (for plotting)
// ═══════════════════════════════════════════════════════════════════════════
struct Point2D { double x, y; };

inline double cross2D(const Point2D& o, const Point2D& a, const Point2D& b) {
    return (a.x - o.x) * (b.y - o.y) - (a.y - o.y) * (b.x - o.x);
}

inline std::vector<Point2D> convexHull2D(std::vector<Point2D> pts) {
    const int n = static_cast<int>(pts.size());
    if (n <= 1) return pts;
    std::sort(pts.begin(), pts.end(), [](const Point2D& a, const Point2D& b){
        return a.x < b.x || (a.x == b.x && a.y < b.y);
    });
    pts.erase(std::unique(pts.begin(), pts.end(), [](const Point2D& a, const Point2D& b){
        return std::abs(a.x - b.x) < 1e-14 && std::abs(a.y - b.y) < 1e-14;
    }), pts.end());
    const int m = static_cast<int>(pts.size());
    std::vector<Point2D> h(static_cast<size_t>(2 * m));
    int k = 0;
    for (int i = 0; i < m; ++i) {
        while (k >= 2 && cross2D(h[static_cast<size_t>(k-2)], h[static_cast<size_t>(k-1)],
                                 pts[static_cast<size_t>(i)]) <= 0) --k;
        h[static_cast<size_t>(k++)] = pts[static_cast<size_t>(i)];
    }
    for (int i = m-2, t = k+1; i >= 0; --i) {
        while (k >= t && cross2D(h[static_cast<size_t>(k-2)], h[static_cast<size_t>(k-1)],
                                 pts[static_cast<size_t>(i)]) <= 0) --k;
        h[static_cast<size_t>(k++)] = pts[static_cast<size_t>(i)];
    }
    h.resize(static_cast<size_t>(k - 1));
    return h;
}

inline void saveConvexHull2D(const std::vector<IVec>& boxes, const std::string& fname,
                             bool verbose = true) {
    std::vector<Point2D> pts;
    for (const auto& box : boxes) {
        if (box.size() < 2) continue;
        const double x0 = box[0].lo, x1 = box[0].hi, y0 = box[1].lo, y1 = box[1].hi;
        pts.push_back({x0, y0}); pts.push_back({x0, y1});
        pts.push_back({x1, y0}); pts.push_back({x1, y1});
    }
    auto hull = convexHull2D(pts);
    std::ofstream fout(fname);
    fout << std::fixed << std::setprecision(15);
    for (const auto& p : hull) fout << p.x << " " << p.y << "\n";
    if (!hull.empty()) fout << hull[0].x << " " << hull[0].y << "\n";
    if (verbose)
        std::cout << "convex hull -> " << fname << " (" << hull.size() << " pts)\n";
}
