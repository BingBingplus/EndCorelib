#pragma once
// ===========================================================================
//  core/interval.h  --  interval arithmetic with outward rounding
//
//  An Interval [lo, hi] encloses a real number.  Every operation computes
//  its bounds in round-to-nearest and then moves the lower bound one unit
//  in the last place down and the upper bound one unit up.  IEEE 754
//  addition, subtraction, multiplication, division and square root are
//  correctly rounded, so the exact result lies within half a unit of the
//  computed one, and the moved bounds enclose it.
//
//  exp, log, sin and cos are evaluated in interval arithmetic from their
//  Taylor series with an explicit bound on the remainder, after an
//  argument reduction that is itself done in interval arithmetic, so their
//  enclosures do not depend on the accuracy of the C library.
//
//  The code must not be compiled with -ffast-math or with contraction of
//  floating-point expressions into fused operations.
// ===========================================================================

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <limits>
#include <stdexcept>
#include <vector>

namespace ec {

constexpr double INF = std::numeric_limits<double>::infinity();

// a double above x / below x: the next one, except that the subnormal range
// is skipped (0 widens to the smallest normal number)
inline double nextUp(double x) {
    if (!(x < INF)) return x;                       // +inf or NaN
    constexpr double tiny = std::numeric_limits<double>::min();
    if (x > -tiny && x < tiny) return (x < 0.0) ? 0.0 : tiny;
    std::uint64_t u;
    std::memcpy(&u, &x, sizeof u);
    if (x > 0.0) ++u; else --u;
    std::memcpy(&x, &u, sizeof u);
    return x;
}
inline double nextDown(double x) { return -nextUp(-x); }

struct Interval {
    double lo, hi;
    Interval() : lo(0.0), hi(0.0) {}
    Interval(double v) : lo(v), hi(v) {}                 // exact point
    Interval(double a, double b) : lo(a), hi(b) {}
};

// ── elementary queries ─────────────────────────────────────────────────────
inline double width(const Interval& x) { return nextUp(x.hi - x.lo); }   // upper bound
inline double mid(const Interval& x)   { return 0.5 * x.lo + 0.5 * x.hi; }
inline double mag(const Interval& x)   { return std::max(std::fabs(x.lo), std::fabs(x.hi)); }
inline double mig(const Interval& x) {
    if (x.lo > 0.0) return x.lo;
    if (x.hi < 0.0) return -x.hi;
    return 0.0;
}
inline bool containsZero(const Interval& x) { return x.lo <= 0.0 && x.hi >= 0.0; }
inline bool subset(const Interval& a, const Interval& b) { return b.lo <= a.lo && a.hi <= b.hi; }
inline bool subsetInterior(const Interval& a, const Interval& b) { return b.lo < a.lo && a.hi < b.hi; }
inline Interval hull(const Interval& a, const Interval& b) {
    return Interval(std::min(a.lo, b.lo), std::max(a.hi, b.hi));
}
// a n b; when the two are disjoint (possible only through rounding of two
// enclosures of the same number) a is returned.
inline Interval intersect(const Interval& a, const Interval& b) {
    const double l = std::max(a.lo, b.lo), h = std::min(a.hi, b.hi);
    return (l <= h) ? Interval(l, h) : a;
}
inline bool finite(const Interval& x) { return std::isfinite(x.lo) && std::isfinite(x.hi); }

// ── arithmetic ─────────────────────────────────────────────────────────────
inline Interval operator-(const Interval& a) { return Interval(-a.hi, -a.lo); }
inline Interval operator+(const Interval& a, const Interval& b) {
    return Interval(nextDown(a.lo + b.lo), nextUp(a.hi + b.hi));
}
inline Interval operator-(const Interval& a, const Interval& b) {
    return Interval(nextDown(a.lo - b.hi), nextUp(a.hi - b.lo));
}
inline Interval operator*(const Interval& a, const Interval& b) {
    double l, h;
    if (a.lo >= 0.0) {
        if (b.lo >= 0.0)      { l = a.lo * b.lo; h = a.hi * b.hi; }
        else if (b.hi <= 0.0) { l = a.hi * b.lo; h = a.lo * b.hi; }
        else                  { l = a.hi * b.lo; h = a.hi * b.hi; }
    } else if (a.hi <= 0.0) {
        if (b.lo >= 0.0)      { l = a.lo * b.hi; h = a.hi * b.lo; }
        else if (b.hi <= 0.0) { l = a.hi * b.hi; h = a.lo * b.lo; }
        else                  { l = a.lo * b.hi; h = a.lo * b.lo; }
    } else {
        if (b.lo >= 0.0)      { l = a.lo * b.hi; h = a.hi * b.hi; }
        else if (b.hi <= 0.0) { l = a.hi * b.lo; h = a.lo * b.lo; }
        else {
            l = std::min(a.lo * b.hi, a.hi * b.lo);
            h = std::max(a.lo * b.lo, a.hi * b.hi);
        }
    }
    return Interval(nextDown(l), nextUp(h));
}
inline Interval operator/(const Interval& a, const Interval& b) {
    if (containsZero(b)) throw std::runtime_error("interval division by an interval containing 0");
    const double q1 = a.lo / b.lo, q2 = a.lo / b.hi, q3 = a.hi / b.lo, q4 = a.hi / b.hi;
    return Interval(nextDown(std::min(std::min(q1, q2), std::min(q3, q4))),
                    nextUp(std::max(std::max(q1, q2), std::max(q3, q4))));
}
// [t1 - t0] for two doubles: exact when the difference is a double (checked
// with the error-free transformation TwoSum), otherwise widened outward.
inline Interval timeDiff(double t1, double t0) {
    const double s = t1 - t0;
    const double bb = s - t1;
    const double err = (t1 - (s - bb)) + (-t0 - bb);
    if (err == 0.0) return Interval(s);
    return (err > 0.0) ? Interval(s, nextUp(s)) : Interval(nextDown(s), s);
}

inline Interval& operator+=(Interval& a, const Interval& b) { a = a + b; return a; }
inline Interval& operator-=(Interval& a, const Interval& b) { a = a - b; return a; }
inline Interval& operator*=(Interval& a, const Interval& b) { a = a * b; return a; }

// multiplication and division by a double that is known exactly
inline Interval mulD(const Interval& a, double c) {
    if (c >= 0.0) return Interval(nextDown(a.lo * c), nextUp(a.hi * c));
    return Interval(nextDown(a.hi * c), nextUp(a.lo * c));
}
inline Interval divD(const Interval& a, double c) {
    if (c > 0.0) return Interval(nextDown(a.lo / c), nextUp(a.hi / c));
    if (c < 0.0) return Interval(nextDown(a.hi / c), nextUp(a.lo / c));
    throw std::runtime_error("interval division by 0");
}
inline Interval sqr(const Interval& a) {
    if (a.lo >= 0.0) return Interval(nextDown(a.lo * a.lo), nextUp(a.hi * a.hi));
    if (a.hi <= 0.0) return Interval(nextDown(a.hi * a.hi), nextUp(a.lo * a.lo));
    const double m = std::max(-a.lo, a.hi);
    return Interval(0.0, nextUp(m * m));
}
inline Interval powi(Interval a, int e) {            // a^e, e >= 0
    if (e == 0) return Interval(1.0);
    if (e % 2 == 0) { a = sqr(a); e /= 2; if (e == 1) return a; }
    Interval r(1.0);
    bool first = true;
    while (e > 0) {
        if (e & 1) { r = first ? a : r * a; first = false; }
        e >>= 1;
        if (e) a = sqr(a);
    }
    return r;
}
inline Interval sqrt(const Interval& a) {
    if (a.hi < 0.0) throw std::runtime_error("sqrt of a negative interval");
    const double l = a.lo <= 0.0 ? 0.0 : std::max(0.0, nextDown(std::sqrt(a.lo)));
    return Interval(l, nextUp(std::sqrt(a.hi)));
}

// ── constants (exact double bounds) ────────────────────────────────────────
inline Interval piI()  { return Interval(0x1.921fb54442d18p+1, 0x1.921fb54442d19p+1); }
inline Interval ln2I() { return Interval(0x1.62e42fefa39efp-1, 0x1.62e42fefa39f0p-1); }

// ── exp ────────────────────────────────────────────────────────────────────
// Enclosure of exp(x) for one double x.
inline Interval expPoint(double x) {
    if (x == 0.0) return Interval(1.0);
    if (x > 709.0) return Interval(std::numeric_limits<double>::max(), INF);
    if (x < -744.0) return Interval(0.0, std::numeric_limits<double>::denorm_min());
    const double k = std::nearbyint(x / 0x1.62e42fefa39efp-1);
    const Interval r = Interval(x) - mulD(ln2I(), k);          // |r| <= 0.35 + tiny
    const int N = 24;
    Interval s(1.0);
    for (int i = N; i >= 1; --i) s = Interval(1.0) + divD(r * s, double(i));
    // remainder of the series: |r|^{N+1}/(N+1)! * e^{|r|}
    double rm = mag(r), term = 1.0;
    for (int i = 1; i <= N + 1; ++i) term = nextUp(nextUp(term * rm) / double(i));
    term = nextUp(term * 1.5);                                  // e^{0.36} < 1.5
    s = s + Interval(-term, term);
    const int ke = int(k);
    double l = std::ldexp(s.lo, ke), h = std::ldexp(s.hi, ke);
    if (ke < -1000) l = 0.0;                                    // ldexp may round when subnormal
    return Interval(std::max(0.0, l), h);
}
inline Interval exp(const Interval& a) {
    return Interval(expPoint(a.lo).lo, expPoint(a.hi).hi);
}

// ── log ────────────────────────────────────────────────────────────────────
inline Interval logPoint(double x) {
    if (!(x > 0.0)) throw std::runtime_error("log of a non-positive number");
    if (x == 1.0) return Interval(0.0);
    int e;
    double m = std::frexp(x, &e);                    // x = m 2^e, m in [0.5,1)
    if (m < 0.70710678118654752) { m *= 2.0; e -= 1; }   // m in [0.707, 1.415)
    const Interval s = (Interval(m) - Interval(1.0)) / (Interval(m) + Interval(1.0));
    const Interval s2 = sqr(s);
    const int N = 18;                                 // |s| <= 0.1716
    Interval t(0.0);
    for (int i = N; i >= 0; --i) t = divD(Interval(1.0), double(2 * i + 1)) + s2 * t;
    t = s * t;
    double sm = mag(s), rem = 1.0;
    for (int i = 0; i < 2 * N + 3; ++i) rem = nextUp(rem * sm);
    rem = nextUp(rem / nextDown((2.0 * N + 3.0) * (1.0 - nextUp(sm * sm))));
    t = t + Interval(-rem, rem);
    return mulD(t, 2.0) + mulD(ln2I(), double(e));
}
inline Interval log(const Interval& a) {
    if (a.hi <= 0.0) throw std::runtime_error("log of a non-positive interval");
    const double l = a.lo > 0.0 ? logPoint(a.lo).lo : -INF;
    return Interval(l, logPoint(a.hi).hi);
}

// ── sin, cos ───────────────────────────────────────────────────────────────
// Enclosures of sin(x) and cos(x) for one double x.
inline void sinCosPoint(double x, Interval& s, Interval& c) {
    const Interval halfPi = mulD(piI(), 0.5);
    const double k = std::nearbyint(x / 0x1.921fb54442d18p+0);
    const Interval r = Interval(x) - mulD(halfPi, k);
    const Interval r2 = sqr(r);
    const int N = 14;
    // Horner: sin r = r (1 - r^2/(2*3) (1 - r^2/(4*5) (...))),
    //         cos r =    1 - r^2/(1*2) (1 - r^2/(3*4) (...))
    Interval ss(1.0), cc(1.0);
    for (int i = N; i >= 1; --i) ss = Interval(1.0) - divD(r2 * ss, double((2 * i) * (2 * i + 1)));
    ss = r * ss;
    for (int i = N; i >= 1; --i) cc = Interval(1.0) - divD(r2 * cc, double((2 * i - 1) * (2 * i)));
    // remainders: |r|^{2N+3}/(2N+3)!  and  |r|^{2N+2}/(2N+2)!
    const double rm = mag(r);
    double es = 1.0, ecs = 1.0;
    for (int j = 1; j <= 2 * N + 3; ++j) es = nextUp(nextUp(es * rm) / double(j));
    for (int j = 1; j <= 2 * N + 2; ++j) ecs = nextUp(nextUp(ecs * rm) / double(j));
    ss = ss + Interval(-es, es);
    cc = cc + Interval(-ecs, ecs);
    long q = long(std::fmod(k, 4.0));
    if (q < 0) q += 4;
    switch (q) {
    case 0: s = ss;  c = cc;  break;
    case 1: s = cc;  c = -ss; break;
    case 2: s = -ss; c = -cc; break;
    default: s = -cc; c = ss; break;
    }
    const Interval one(-1.0, 1.0);
    s = intersect(s, one);
    c = intersect(c, one);
}

// Does [a,b] possibly contain a point  base + j*2pi  (j integer)?
inline bool hitsPhase(double a, double b, const Interval& base) {
    const Interval twoPi = mulD(piI(), 2.0);
    const double j0 = std::floor((a - base.hi) / twoPi.lo) - 1.0;
    const double j1 = std::ceil((b - base.lo) / twoPi.lo) + 1.0;
    for (double j = j0; j <= j1; j += 1.0) {
        const Interval p = base + mulD(twoPi, j);
        if (p.lo <= b && a <= p.hi) return true;
    }
    return false;
}

inline Interval sin(const Interval& a) {
    if (!(width(a) < 6.0)) return Interval(-1.0, 1.0);
    Interval sl, cl, sh, ch;
    sinCosPoint(a.lo, sl, cl);
    sinCosPoint(a.hi, sh, ch);
    Interval r = hull(sl, sh);
    const Interval halfPi = mulD(piI(), 0.5);
    if (hitsPhase(a.lo, a.hi, halfPi))  r.hi = 1.0;
    if (hitsPhase(a.lo, a.hi, -halfPi)) r.lo = -1.0;
    return r;
}
inline Interval cos(const Interval& a) {
    if (!(width(a) < 6.0)) return Interval(-1.0, 1.0);
    Interval sl, cl, sh, ch;
    sinCosPoint(a.lo, sl, cl);
    sinCosPoint(a.hi, sh, ch);
    Interval r = hull(cl, ch);
    if (hitsPhase(a.lo, a.hi, Interval(0.0))) r.hi = 1.0;
    if (hitsPhase(a.lo, a.hi, piI()))         r.lo = -1.0;
    return r;
}

// ═══════════════════════════════════════════════════════════════════════════
//  Vectors and matrices of intervals
// ═══════════════════════════════════════════════════════════════════════════
using IVec = std::vector<Interval>;

struct IMat {
    int n = 0;
    std::vector<Interval> a;             // row major
    IMat() {}
    explicit IMat(int dim) : n(dim), a(size_t(dim) * dim, Interval(0.0)) {}
    Interval&       operator()(int i, int j)       { return a[size_t(i) * n + j]; }
    const Interval& operator()(int i, int j) const { return a[size_t(i) * n + j]; }
    static IMat identity(int dim) {
        IMat M(dim);
        for (int i = 0; i < dim; ++i) M(i, i) = Interval(1.0);
        return M;
    }
};

inline IVec operator+(const IVec& a, const IVec& b) {
    IVec r(a.size());
    for (size_t i = 0; i < a.size(); ++i) r[i] = a[i] + b[i];
    return r;
}
inline IVec operator-(const IVec& a, const IVec& b) {
    IVec r(a.size());
    for (size_t i = 0; i < a.size(); ++i) r[i] = a[i] - b[i];
    return r;
}
inline IVec operator*(const IMat& M, const IVec& v) {
    IVec r(size_t(M.n), Interval(0.0));
    for (int i = 0; i < M.n; ++i) {
        Interval s(0.0);
        for (int j = 0; j < M.n; ++j) s += M(i, j) * v[size_t(j)];
        r[size_t(i)] = s;
    }
    return r;
}
inline IMat operator*(const IMat& A, const IMat& B) {
    const int n = A.n;
    IMat C(n);
    for (int i = 0; i < n; ++i)
        for (int j = 0; j < n; ++j) {
            Interval s(0.0);
            for (int k = 0; k < n; ++k) s += A(i, k) * B(k, j);
            C(i, j) = s;
        }
    return C;
}
inline IMat transpose(const IMat& A) {
    IMat T(A.n);
    for (int i = 0; i < A.n; ++i)
        for (int j = 0; j < A.n; ++j) T(i, j) = A(j, i);
    return T;
}

inline double wmax(const IVec& v) {
    double w = 0.0;
    for (const Interval& x : v) w = std::max(w, x.hi - x.lo);
    return w;
}
inline IVec hull(const IVec& a, const IVec& b) {
    IVec r(a.size());
    for (size_t i = 0; i < a.size(); ++i) r[i] = hull(a[i], b[i]);
    return r;
}
inline IVec intersect(const IVec& a, const IVec& b) {
    IVec r(a.size());
    for (size_t i = 0; i < a.size(); ++i) r[i] = intersect(a[i], b[i]);
    return r;
}
inline bool subset(const IVec& a, const IVec& b) {
    for (size_t i = 0; i < a.size(); ++i) if (!subset(a[i], b[i])) return false;
    return true;
}
inline bool finite(const IVec& v) {
    for (const Interval& x : v) if (!finite(x)) return false;
    return true;
}
// the midpoint as a vector of exact (thin) intervals
inline IVec midVec(const IVec& v) {
    IVec r(v.size());
    for (size_t i = 0; i < v.size(); ++i) r[i] = Interval(mid(v[i]));
    return r;
}
// upper bound on max_{x in v} ||x - p||_2 for a point p (thin intervals)
inline double radiusAbout(const IVec& v, const IVec& p) {
    double s = 0.0;
    for (size_t i = 0; i < v.size(); ++i) {
        const double d = std::max(nextUp(v[i].hi - p[i].lo), nextUp(p[i].hi - v[i].lo));
        s = nextUp(s + nextUp(d * d));
    }
    return nextUp(std::sqrt(s));
}
// upper bound on the Euclidean norm of the radii, i.e. the radius of the
// smallest ball around the midpoint that contains the box
inline double ballRadius(const IVec& v) {
    double s = 0.0;
    for (const Interval& x : v) { const double w = nextUp(x.hi - x.lo); s = nextUp(s + nextUp(w * w)); }
    return nextUp(nextUp(std::sqrt(s)) * 0.5);
}

} // namespace ec
