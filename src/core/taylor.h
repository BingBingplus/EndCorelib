#pragma once
// ===========================================================================
//  core/taylor.h  --  the normalised Taylor coefficients f^[i]
//
//  For x' = f(x), x(0) = x0, the solution has the Taylor coefficients
//
//      x_[0] = x0,      x_[i+1] = (f(x))_[i] / (i+1),
//
//  so that  x_[i] = f^[i](x0)  in the notation of the paper.  Series
//  arithmetic on the tape of f gives (f(x))_[i] from x_[0..i]; every
//  coefficient is an interval, and x0 may be a box.
//
//  With derivatives switched on, every coefficient also carries its n
//  partial derivatives with respect to x0 (first-order forward mode), which
//  gives the Jacobians  J_{f^[i]}(x0)  that Lohner's method needs.
//
//  Layout: coefficient i, component c (c = 0 the value, c = 1..n the
//  derivatives) of tape node k lives at  W[(k*(K+1) + i)*nc + c].
// ===========================================================================

#include "expr.h"

namespace ec {

class TaylorSeries {
public:
    explicit TaylorSeries(const VectorField& f) : f_(f), n_(f.n) {}

    int order() const { return K_; }
    int dim() const { return n_; }

    // Coefficients x_[0..K] of the solution through the box x0.
    // withDer: also the derivatives of every coefficient with respect to x0.
    void compute(const IVec& x0, int K, bool withDer) {
        K_ = K;
        nc_ = withDer ? n_ + 1 : 1;
        prepare();
        for (int v = 0; v < n_; ++v) {
            s(v, 0, 0) = x0[size_t(v)];
            for (int c = 1; c < nc_; ++c) s(v, 0, c) = Interval(c == 1 + v ? 1.0 : 0.0);
        }
        for (int i = 0; i < K; ++i) {
            evalOrder(i);
            for (int v = 0; v < n_; ++v) {
                const int o = f_.out[size_t(v)];
                for (int c = 0; c < nc_; ++c)
                    s(v, i + 1, c) = divD(w(o, i, c), double(i + 1));
            }
        }
    }

    // x_[i] of component v, and its derivative with respect to x0_j
    const Interval& coef(int v, int i) const { return S_[idxS(v, i, 0)]; }
    const Interval& dcoef(int v, int i, int j) const { return S_[idxS(v, i, 1 + j)]; }

    // f(x) and, optionally, J_f(x) for a box x (order 0 of the tape)
    void evalField(const IVec& x, IVec& fx, IMat* J) {
        K_ = 0;
        nc_ = J ? n_ + 1 : 1;
        prepare();
        for (int v = 0; v < n_; ++v) {
            s(v, 0, 0) = x[size_t(v)];
            for (int c = 1; c < nc_; ++c) s(v, 0, c) = Interval(c == 1 + v ? 1.0 : 0.0);
        }
        evalOrder(0);
        fx.assign(size_t(n_), Interval(0.0));
        if (J) *J = IMat(n_);
        for (int v = 0; v < n_; ++v) {
            const int o = f_.out[size_t(v)];
            fx[size_t(v)] = w(o, 0, 0);
            if (J) for (int j = 0; j < n_; ++j) (*J)(v, j) = w(o, 0, 1 + j);
        }
    }

private:
    const VectorField& f_;
    int n_;
    int K_ = 0, nc_ = 1;
    std::vector<Interval> W_, S_;

    // Sizes the buffers; every coefficient of a non-constant node is written
    // before it is read, so only the constants need their zeros.
    void prepare() {
        const size_t nn = f_.nodes.size();
        const size_t per = size_t(K_ + 1) * size_t(nc_);
        if (W_.size() < nn * per) W_.resize(nn * per);
        if (S_.size() < size_t(n_) * per) S_.resize(size_t(n_) * per);
        for (size_t k = 0; k < nn; ++k)
            if (f_.nodes[k].op == Op::CONST)
                for (size_t q = 0; q < per; ++q) W_[k * per + q] = Interval(0.0);
    }

    size_t idxW(int k, int i, int c) const { return (size_t(k) * size_t(K_ + 1) + size_t(i)) * size_t(nc_) + size_t(c); }
    size_t idxS(int v, int i, int c) const { return (size_t(v) * size_t(K_ + 1) + size_t(i)) * size_t(nc_) + size_t(c); }
    Interval& w(int k, int i, int c) { return W_[idxW(k, i, c)]; }
    Interval& s(int v, int i, int c) { return S_[idxS(v, i, c)]; }
    const Interval* wp(int k, int i) const { return &W_[idxW(k, i, 0)]; }
    Interval* wp(int k, int i) { return &W_[idxW(k, i, 0)]; }

    // coefficient i (all components) of every node
    void evalOrder(int i) {
        const int nc = nc_;
        const size_t stride = size_t(nc);            // between consecutive orders of a node
        for (size_t k = 0; k < f_.nodes.size(); ++k) {
            const Node& nd = f_.nodes[k];
            Interval* R = wp(int(k), i);
            switch (nd.op) {
            case Op::CONST:
                if (i == 0) R[0] = nd.c;
                break;
            case Op::VAR:
                for (int c = 0; c < nc; ++c) R[c] = S_[idxS(nd.a, i, c)];
                break;
            case Op::ADD: {
                const Interval* A = wp(nd.a, i); const Interval* B = wp(nd.b, i);
                for (int c = 0; c < nc; ++c) R[c] = A[c] + B[c];
                break; }
            case Op::SUB: {
                const Interval* A = wp(nd.a, i); const Interval* B = wp(nd.b, i);
                for (int c = 0; c < nc; ++c) R[c] = A[c] - B[c];
                break; }
            case Op::NEG: {
                const Interval* A = wp(nd.a, i);
                for (int c = 0; c < nc; ++c) R[c] = -A[c];
                break; }
            case Op::ADDC: {
                const Interval* A = wp(nd.a, i);
                for (int c = 0; c < nc; ++c) R[c] = A[c];
                if (i == 0) R[0] = A[0] + nd.c;
                break; }
            case Op::MULC: {
                const Interval* A = wp(nd.a, i);
                for (int c = 0; c < nc; ++c) R[c] = A[c] * nd.c;
                break; }
            case Op::MUL: {
                const Interval* A0 = wp(nd.a, 0); const Interval* B0 = wp(nd.b, 0);
                for (int c = 0; c < nc; ++c) R[c] = Interval(0.0);
                for (int j = 0; j <= i; ++j) {
                    const Interval* A = A0 + size_t(j) * stride;
                    const Interval* B = B0 + size_t(i - j) * stride;
                    R[0] += A[0] * B[0];
                    for (int c = 1; c < nc; ++c) R[c] += A[c] * B[0] + A[0] * B[c];
                }
                break; }
            case Op::SQR: {
                const Interval* A0 = wp(nd.a, 0);
                for (int c = 0; c < nc; ++c) R[c] = Interval(0.0);
                Interval v(0.0);
                for (int j = 0; j < (i + 1) / 2; ++j)
                    v += A0[size_t(j) * stride] * A0[size_t(i - j) * stride];
                v = mulD(v, 2.0);
                if (i % 2 == 0) v += sqr(A0[size_t(i / 2) * stride]);
                R[0] = v;
                for (int c = 1; c < nc; ++c) {
                    Interval g(0.0);
                    for (int j = 0; j <= i; ++j)
                        g += A0[size_t(j) * stride + size_t(c)] * A0[size_t(i - j) * stride];
                    R[c] = mulD(g, 2.0);
                }
                break; }
            case Op::DIV: {                                  // R = A / B
                const Interval* A = wp(nd.a, i);
                const Interval* B0 = wp(nd.b, 0);
                const Interval* R0 = wp(int(k), 0);
                Interval v = A[0];
                for (int j = 1; j <= i; ++j) v -= B0[size_t(j) * stride] * R0[size_t(i - j) * stride];
                R[0] = v / B0[0];
                for (int c = 1; c < nc; ++c) {
                    Interval g = A[c];
                    for (int j = 0; j <= i; ++j) g -= R0[size_t(j) * stride] * B0[size_t(i - j) * stride + size_t(c)];
                    for (int j = 0; j < i; ++j)  g -= R0[size_t(j) * stride + size_t(c)] * B0[size_t(i - j) * stride];
                    R[c] = g / B0[0];
                }
                break; }
            case Op::SQRT: {
                const Interval* A = wp(nd.a, i);
                const Interval* R0 = wp(int(k), 0);
                if (i == 0) {
                    R[0] = sqrt(A[0]);
                    const Interval two = mulD(R[0], 2.0);
                    for (int c = 1; c < nc; ++c) R[c] = A[c] / two;
                } else {
                    Interval v = A[0];
                    for (int j = 1; j < i; ++j) v -= R0[size_t(j) * stride] * R0[size_t(i - j) * stride];
                    R[0] = v / mulD(R0[0], 2.0);
                    for (int c = 1; c < nc; ++c) {
                        Interval g(0.0);
                        for (int j = 0; j < i; ++j) g += R0[size_t(j) * stride + size_t(c)] * R0[size_t(i - j) * stride];
                        R[c] = (A[c] - mulD(g, 2.0)) / mulD(R0[0], 2.0);
                    }
                }
                break; }
            case Op::EXP: {
                const Interval* A0 = wp(nd.a, 0);
                const Interval* R0 = wp(int(k), 0);
                if (i == 0) {
                    R[0] = exp(A0[0]);
                    for (int c = 1; c < nc; ++c) R[c] = R[0] * A0[c];
                } else {
                    for (int c = 0; c < nc; ++c) R[c] = Interval(0.0);
                    for (int j = 1; j <= i; ++j) {
                        const Interval* A = A0 + size_t(j) * stride;
                        const Interval* Q = R0 + size_t(i - j) * stride;
                        const double dj = double(j);
                        R[0] += mulD(A[0] * Q[0], dj);
                        for (int c = 1; c < nc; ++c) R[c] += mulD(A[c] * Q[0] + A[0] * Q[c], dj);
                    }
                    for (int c = 0; c < nc; ++c) R[c] = divD(R[c], double(i));
                }
                break; }
            case Op::LOG: {
                const Interval* A0 = wp(nd.a, 0);
                const Interval* R0 = wp(int(k), 0);
                if (i == 0) {
                    R[0] = log(A0[0]);
                    for (int c = 1; c < nc; ++c) R[c] = A0[c] / A0[0];
                } else {
                    // i a0 w_i + sum_{j=1}^{i-1} j w_j a_{i-j} = i a_i
                    const double di = double(i);
                    Interval v = mulD(A0[size_t(i) * stride], di);
                    for (int j = 1; j < i; ++j) v -= mulD(R0[size_t(j) * stride] * A0[size_t(i - j) * stride], double(j));
                    R[0] = v / mulD(A0[0], di);
                    for (int c = 1; c < nc; ++c) {
                        Interval g = mulD(A0[size_t(i) * stride + size_t(c)], di) - mulD(A0[size_t(c)] * R[0], di);
                        for (int j = 1; j < i; ++j)
                            g -= mulD(R0[size_t(j) * stride + size_t(c)] * A0[size_t(i - j) * stride]
                                      + R0[size_t(j) * stride] * A0[size_t(i - j) * stride + size_t(c)], double(j));
                        R[c] = g / mulD(A0[0], di);
                    }
                }
                break; }
            case Op::SIN: {                         // computes the COS partner as well
                const Interval* A0 = wp(nd.a, 0);
                Interval* Sn = R;
                Interval* Cs = wp(nd.partner, i);
                const Interval* S0 = wp(int(k), 0);
                const Interval* C0 = wp(nd.partner, 0);
                if (i == 0) {
                    Sn[0] = sin(A0[0]);
                    Cs[0] = cos(A0[0]);
                    for (int c = 1; c < nc; ++c) { Sn[c] = Cs[0] * A0[c]; Cs[c] = -(Sn[0] * A0[c]); }
                } else {
                    for (int c = 0; c < nc; ++c) { Sn[c] = Interval(0.0); Cs[c] = Interval(0.0); }
                    for (int j = 1; j <= i; ++j) {
                        const Interval* A = A0 + size_t(j) * stride;
                        const Interval* Cq = C0 + size_t(i - j) * stride;
                        const Interval* Sq = S0 + size_t(i - j) * stride;
                        const double dj = double(j);
                        Sn[0] += mulD(A[0] * Cq[0], dj);
                        Cs[0] -= mulD(A[0] * Sq[0], dj);
                        for (int c = 1; c < nc; ++c) {
                            Sn[c] += mulD(A[c] * Cq[0] + A[0] * Cq[c], dj);
                            Cs[c] -= mulD(A[c] * Sq[0] + A[0] * Sq[c], dj);
                        }
                    }
                    for (int c = 0; c < nc; ++c) { Sn[c] = divD(Sn[c], double(i)); Cs[c] = divD(Cs[c], double(i)); }
                }
                break; }
            case Op::COS:
                break;                              // filled by its SIN partner
            }
        }
    }
};

} // namespace ec
