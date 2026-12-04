#pragma once
// ===========================================================================
//  core/expr.h  --  the vector field f as an evaluation tape
//
//  The right-hand sides f_1..f_n are parsed into one list of nodes in
//  evaluation order (a tape).  Equal subexpressions share one node, and
//  subexpressions without variables are evaluated once, in interval
//  arithmetic, to constant nodes.
//
//  Grammar:   expr   := term   { ('+'|'-') term }
//             term   := unary  { ('*'|'/') unary }
//             unary  := ('+'|'-') unary | power
//             power  := primary [ '^' unary ]
//             primary:= number | name | name '(' expr ')' | '(' expr ')'
//  Functions: sin cos tan exp log (or ln) sqrt sqr; the constant pi.
//  x^p for a constant p that is an integer is a product; for other p it is
//  exp(p log x).
//
//  A decimal constant that is not an integer below 2^53 is enclosed by the
//  two doubles next to it, so constants such as 0.056 are taken exactly.
// ===========================================================================

#include <cctype>
#include <cstdlib>
#include <map>
#include <sstream>
#include <string>
#include <tuple>
#include <vector>
#include "interval.h"

namespace ec {

enum class Op { CONST, VAR, ADD, SUB, NEG, MUL, DIV, ADDC, MULC, SQR, SQRT, EXP, LOG, SIN, COS };

struct Node {
    Op       op;
    int      a = -1, b = -1;   // operands; VAR: a = variable index
    Interval c;                // CONST / ADDC / MULC constant
    int      partner = -1;     // SIN <-> COS
};

class VectorField {
public:
    int n = 0;
    std::vector<std::string> names;
    std::vector<Node> nodes;
    std::vector<int>  out;      // out[i] = node of f_i

    VectorField() {}
    VectorField(const std::vector<std::string>& vars, const std::vector<std::string>& funs) {
        n = int(vars.size());
        names = vars;
        for (int i = 0; i < n; ++i) mkVar(i);
        for (const std::string& s : funs) {
            src_ = s; pos_ = 0;
            int r = parseExpr();
            skipWs();
            if (pos_ != src_.size())
                throw std::runtime_error("cannot read the right-hand side '" + s + "' at '" + src_.substr(pos_) + "'");
            out.push_back(r);
        }
        prune();
    }

    bool isConst(int k) const { return nodes[size_t(k)].op == Op::CONST; }

private:
    // Drop the nodes that no output depends on (constants folded into
    // ADDC/MULC nodes); the variables stay first.
    void prune() {
        std::vector<char> live(nodes.size(), 0);
        for (int i = 0; i < n; ++i) live[size_t(i)] = 1;
        for (int o : out) live[size_t(o)] = 1;
        for (size_t k = nodes.size(); k-- > 0;) {
            if (!live[k]) continue;
            const Node& d = nodes[k];
            if (d.op == Op::VAR || d.op == Op::CONST) continue;
            if (d.a >= 0) live[size_t(d.a)] = 1;
            if (d.b >= 0) live[size_t(d.b)] = 1;
            if (d.partner >= 0) live[size_t(d.partner)] = 1;
        }
        std::vector<int> idx(nodes.size(), -1);
        std::vector<Node> kept;
        for (size_t k = 0; k < nodes.size(); ++k)
            if (live[k]) { idx[k] = int(kept.size()); kept.push_back(nodes[k]); }
        for (Node& d : kept) {
            if (d.op != Op::VAR && d.op != Op::CONST) {
                if (d.a >= 0) d.a = idx[size_t(d.a)];
                if (d.b >= 0) d.b = idx[size_t(d.b)];
            }
            if (d.partner >= 0) d.partner = idx[size_t(d.partner)];
        }
        for (int& o : out) o = idx[size_t(o)];
        nodes.swap(kept);
        memo_.clear();
    }

    std::map<std::tuple<int, int, int, double, double>, int> memo_;
    std::string src_;
    size_t pos_ = 0;

    int push(const Node& nd) {
        auto key = std::make_tuple(int(nd.op), nd.a, nd.b, nd.c.lo, nd.c.hi);
        auto it = memo_.find(key);
        if (it != memo_.end()) return it->second;
        nodes.push_back(nd);
        const int k = int(nodes.size()) - 1;
        memo_[key] = k;
        return k;
    }
    int mkConst(const Interval& c) { Node d; d.op = Op::CONST; d.c = c; return push(d); }
    int mkVar(int i) { Node d; d.op = Op::VAR; d.a = i; return push(d); }
    const Interval& cval(int k) const { return nodes[size_t(k)].c; }
    static bool isExact(const Interval& c, double v) { return c.lo == v && c.hi == v; }

    int mkNeg(int a) {
        if (isConst(a)) return mkConst(-cval(a));
        if (nodes[size_t(a)].op == Op::NEG) return nodes[size_t(a)].a;
        Node d; d.op = Op::NEG; d.a = a; return push(d);
    }
    int mkAddC(int a, const Interval& c) {
        if (isExact(c, 0.0)) return a;
        Node d; d.op = Op::ADDC; d.a = a; d.c = c; return push(d);
    }
    int mkMulC(int a, const Interval& c) {
        if (isExact(c, 1.0)) return a;
        if (isExact(c, 0.0)) return mkConst(Interval(0.0));
        if (isExact(c, -1.0)) return mkNeg(a);
        Node d; d.op = Op::MULC; d.a = a; d.c = c; return push(d);
    }
    int mkAdd(int a, int b) {
        if (isConst(a) && isConst(b)) return mkConst(cval(a) + cval(b));
        if (isConst(a)) return mkAddC(b, cval(a));
        if (isConst(b)) return mkAddC(a, cval(b));
        if (a > b) std::swap(a, b);
        Node d; d.op = Op::ADD; d.a = a; d.b = b; return push(d);
    }
    int mkSub(int a, int b) {
        if (isConst(a) && isConst(b)) return mkConst(cval(a) - cval(b));
        if (isConst(b)) return mkAddC(a, -cval(b));
        if (isConst(a)) return mkAddC(mkNeg(b), cval(a));
        if (a == b) return mkConst(Interval(0.0));
        Node d; d.op = Op::SUB; d.a = a; d.b = b; return push(d);
    }
    int mkMul(int a, int b) {
        if (isConst(a) && isConst(b)) return mkConst(cval(a) * cval(b));
        if (isConst(a)) return mkMulC(b, cval(a));
        if (isConst(b)) return mkMulC(a, cval(b));
        if (a == b) { Node d; d.op = Op::SQR; d.a = a; return push(d); }
        if (a > b) std::swap(a, b);
        Node d; d.op = Op::MUL; d.a = a; d.b = b; return push(d);
    }
    int mkDiv(int a, int b) {
        if (isConst(b)) {
            if (containsZero(cval(b))) throw std::runtime_error("division by zero in the right-hand side");
            if (isConst(a)) return mkConst(cval(a) / cval(b));
            return mkMulC(a, Interval(1.0) / cval(b));
        }
        Node d; d.op = Op::DIV; d.a = a; d.b = b; return push(d);
    }
    int mkFun(const std::string& name, int a) {
        if (name == "sqr") return mkMul(a, a);
        if (isConst(a)) {
            const Interval x = cval(a);
            if (name == "sin")  return mkConst(sin(x));
            if (name == "cos")  return mkConst(cos(x));
            if (name == "tan")  return mkConst(sin(x) / cos(x));
            if (name == "exp")  return mkConst(exp(x));
            if (name == "log" || name == "ln") return mkConst(log(x));
            if (name == "sqrt") return mkConst(sqrt(x));
        }
        if (name == "sin" || name == "cos" || name == "tan") {
            Node s; s.op = Op::SIN; s.a = a;
            const int si = push(s);
            Node c; c.op = Op::COS; c.a = a; c.partner = si;
            const int ci = push(c);
            nodes[size_t(si)].partner = ci;
            if (name == "sin") return si;
            if (name == "cos") return ci;
            return mkDiv(si, ci);
        }
        Node d; d.a = a;
        if (name == "exp") d.op = Op::EXP;
        else if (name == "log" || name == "ln") d.op = Op::LOG;
        else if (name == "sqrt") d.op = Op::SQRT;
        else throw std::runtime_error("unsupported function '" + name + "'");
        return push(d);
    }
    int mkPow(int a, int b) {
        if (isConst(b)) {
            const Interval p = cval(b);
            if (p.lo == p.hi && std::nearbyint(p.lo) == p.lo && std::fabs(p.lo) <= 64) {
                int e = int(p.lo);
                if (isConst(a)) {
                    Interval r = powi(cval(a), std::abs(e));
                    return mkConst(e < 0 ? Interval(1.0) / r : r);
                }
                int r = -1, base = a, k = std::abs(e);
                if (k == 0) return mkConst(Interval(1.0));
                while (k > 0) {                                 // binary powering
                    if (k & 1) r = (r < 0) ? base : mkMul(r, base);
                    k >>= 1;
                    if (k) base = mkMul(base, base);
                }
                return e < 0 ? mkDiv(mkConst(Interval(1.0)), r) : r;
            }
        }
        return mkFun("exp", mkMul(b, mkFun("log", a)));
    }

    // ── recursive descent ────────────────────────────────────────────────
    void skipWs() { while (pos_ < src_.size() && std::isspace((unsigned char)src_[pos_])) ++pos_; }
    bool eat(char ch) { skipWs(); if (pos_ < src_.size() && src_[pos_] == ch) { ++pos_; return true; } return false; }

    int parseExpr() {
        int r = parseTerm();
        for (;;) {
            if (eat('+')) r = mkAdd(r, parseTerm());
            else if (eat('-')) r = mkSub(r, parseTerm());
            else return r;
        }
    }
    int parseTerm() {
        int r = parseUnary();
        for (;;) {
            skipWs();
            if (pos_ + 1 < src_.size() && src_[pos_] == '*' && src_[pos_ + 1] == '*') return r; // '**' handled in power
            if (eat('*')) r = mkMul(r, parseUnary());
            else if (eat('/')) r = mkDiv(r, parseUnary());
            else return r;
        }
    }
    int parseUnary() {
        if (eat('-')) return mkNeg(parseUnary());
        if (eat('+')) return parseUnary();
        return parsePower();
    }
    int parsePower() {
        int base = parsePrimary();
        skipWs();
        if (eat('^')) return mkPow(base, parseUnary());
        if (pos_ + 1 < src_.size() && src_[pos_] == '*' && src_[pos_ + 1] == '*') {
            pos_ += 2;
            return mkPow(base, parseUnary());
        }
        return base;
    }
    int parsePrimary() {
        skipWs();
        if (pos_ >= src_.size()) throw std::runtime_error("unexpected end of '" + src_ + "'");
        const char ch = src_[pos_];
        if (ch == '(') {
            ++pos_;
            int r = parseExpr();
            if (!eat(')')) throw std::runtime_error("missing ')' in '" + src_ + "'");
            return r;
        }
        if (std::isdigit((unsigned char)ch) || ch == '.') return parseNumber();
        if (std::isalpha((unsigned char)ch) || ch == '_') {
            size_t j = pos_;
            while (j < src_.size() && (std::isalnum((unsigned char)src_[j]) || src_[j] == '_')) ++j;
            const std::string name = src_.substr(pos_, j - pos_);
            pos_ = j;
            if (eat('(')) {
                int arg = parseExpr();
                if (!eat(')')) throw std::runtime_error("missing ')' after " + name + "( in '" + src_ + "'");
                return mkFun(name, arg);
            }
            if (name == "pi") return mkConst(piI());
            for (int i = 0; i < n; ++i) if (names[size_t(i)] == name) return mkVar(i);
            throw std::runtime_error("unknown name '" + name + "' in '" + src_ + "'");
        }
        throw std::runtime_error(std::string("unexpected '") + ch + "' in '" + src_ + "'");
    }
    int parseNumber() {
        const size_t start = pos_;
        bool exact = true;
        while (pos_ < src_.size() && std::isdigit((unsigned char)src_[pos_])) ++pos_;
        if (pos_ < src_.size() && src_[pos_] == '.') {
            exact = false; ++pos_;
            while (pos_ < src_.size() && std::isdigit((unsigned char)src_[pos_])) ++pos_;
        }
        if (pos_ < src_.size() && (src_[pos_] == 'e' || src_[pos_] == 'E')) {
            size_t j = pos_ + 1;
            if (j < src_.size() && (src_[j] == '+' || src_[j] == '-')) ++j;
            if (j < src_.size() && std::isdigit((unsigned char)src_[j])) {
                exact = false; pos_ = j;
                while (pos_ < src_.size() && std::isdigit((unsigned char)src_[pos_])) ++pos_;
            }
        }
        const std::string tok = src_.substr(start, pos_ - start);
        const double v = std::strtod(tok.c_str(), nullptr);
        if (exact && v < 9007199254740992.0) return mkConst(Interval(v));
        // a decimal fraction: exact only if the value has a short binary expansion
        // that the decimal string reproduces; otherwise enclose it.
        return mkConst(Interval(nextDown(v), nextUp(v)));
    }
};

} // namespace ec
