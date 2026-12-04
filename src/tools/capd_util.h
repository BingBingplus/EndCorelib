#pragma once
// ===========================================================================
//  src/tools/capd_util.h  --  what the CAPD-based tools share
//
//  EndCoreaudit (src/tools/audit_cover.cpp) and capdref
//  (src/repro/competitors/capd_compare.cpp) integrate with CAPD
//  (http://capd.ii.uj.edu.pl), independently of the engine of EndCorelib in
//  src/core/.  Only these two programs need CAPD.
// ===========================================================================

#include <algorithm>
#include <string>
#include <vector>
#include "capd/capdlib.h"

using namespace capd;
using namespace std;

// wmax(B) = max_i w(B)_i          (paper, Subsection 2.1)
inline double wmax(const IVector& B) {
    double m = 0.0;
    for (int i = 0; i < B.dimension(); ++i)
        m = std::max(m, B[i].rightBound() - B[i].leftBound());
    return m;
}

// The map string "var:x,y,...;fun:f1,f2,...;" that capd::IMap parses.
inline std::string Convert_to_IMap(const std::vector<std::string>& SVar,
                                   const std::vector<std::string>& SFun) {
    std::string s = "var:";
    for (size_t i = 0; i < SVar.size(); ++i) {
        s += SVar[i];
        if (i + 1 < SVar.size()) s += ",";
    }
    s += ";fun:";
    for (size_t i = 0; i < SFun.size(); ++i) {
        s += SFun[i];
        if (i + 1 < SFun.size()) s += ",";
    }
    s += ";";
    return s;
}
