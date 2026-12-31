/** @file src/plotting.cpp
 *  @brief Function plotting: expression evaluation, sampling and view layout
 *  @author hdkghc
 *  @version 0.2
 *  Copyright (C) 2026 hdkghc (peitongxin@outlook.com)

    This program is free software: you can redistribute it and/or modify
    it under the terms of the GNU General Public License as published by
    the Free Software Foundation, either version 3 of the License, or
    (at your option) any later version.

    This program is distributed in the hope that it will be useful,
    but WITHOUT ANY WARRANTY; without even the implied warranty of
    MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
    GNU General Public License for more details.

    You should have received a copy of the GNU General Public License
    along with this program.  If not, see <https://www.gnu.org/licenses/>.
 */
#include "cao2/plotting/plotting.hpp"

#include <algorithm>
#include <cctype>
#include <cmath>
#include <cstdlib>
#include <limits>

namespace cao2 {
namespace plotting {

namespace {

constexpr double kPi = 3.14159265358979323846;
constexpr double kE = 2.71828182845904523536;
constexpr double kInf = std::numeric_limits<double>::infinity();
constexpr double kNaN = std::numeric_limits<double>::quiet_NaN();

struct FuncDef {
    const char* name;
    int id;
    int arity;
};

// Unary ids 0..21, binary ids 22..25 (evaluated in Expression::evalNode).
const FuncDef kFunctions[] = {
    {"sin", 0, 1},    {"cos", 1, 1},    {"tan", 2, 1},    {"asin", 3, 1},
    {"acos", 4, 1},   {"atan", 5, 1},   {"sinh", 6, 1},   {"cosh", 7, 1},
    {"tanh", 8, 1},   {"asinh", 9, 1},  {"acosh", 10, 1}, {"atanh", 11, 1},
    {"exp", 12, 1},   {"ln", 13, 1},    {"log", 13, 1},   {"log10", 14, 1},
    {"sqrt", 15, 1},  {"cbrt", 16, 1},  {"abs", 17, 1},   {"sign", 18, 1},
    {"floor", 19, 1}, {"ceil", 20, 1},  {"round", 21, 1}, {"pow", 22, 2},
    {"atan2", 23, 2}, {"min", 24, 2},   {"max", 25, 2},
};

const FuncDef* findFunction(const std::string& name) {
    for (const FuncDef& f : kFunctions) {
        if (name == f.name) return &f;
    }
    return nullptr;
}

enum class TokKind {
    End, Number, Ident, Plus, Minus, Star, Slash, Caret, LParen, RParen, Comma
};

struct Token {
    TokKind kind = TokKind::End;
    double number = 0.0;
    std::string text;
    size_t pos = 0;
};

class Lexer {
public:
    explicit Lexer(const std::string& src) : src_(src) {}

    bool next(Token& tok, std::string& err) {
        while (pos_ < src_.size() &&
               std::isspace(static_cast<unsigned char>(src_[pos_])))
            ++pos_;
        tok = Token{};
        tok.pos = pos_;
        if (pos_ >= src_.size()) {
            tok.kind = TokKind::End;
            return true;
        }
        const char c = src_[pos_];
        if (std::isdigit(static_cast<unsigned char>(c)) ||
            (c == '.' && pos_ + 1 < src_.size() &&
             std::isdigit(static_cast<unsigned char>(src_[pos_ + 1])))) {
            const size_t start = pos_;
            while (pos_ < src_.size() &&
                   std::isdigit(static_cast<unsigned char>(src_[pos_])))
                ++pos_;
            if (pos_ < src_.size() && src_[pos_] == '.') {
                ++pos_;
                while (pos_ < src_.size() &&
                       std::isdigit(static_cast<unsigned char>(src_[pos_])))
                    ++pos_;
            }
            if (pos_ < src_.size() && (src_[pos_] == 'e' || src_[pos_] == 'E')) {
                size_t ep = pos_ + 1;
                if (ep < src_.size() && (src_[ep] == '+' || src_[ep] == '-')) ++ep;
                if (ep < src_.size() &&
                    std::isdigit(static_cast<unsigned char>(src_[ep]))) {
                    pos_ = ep;
                    while (pos_ < src_.size() &&
                           std::isdigit(static_cast<unsigned char>(src_[pos_])))
                        ++pos_;
                }
            }
            tok.kind = TokKind::Number;
            tok.text = src_.substr(start, pos_ - start);
            tok.number = std::strtod(tok.text.c_str(), nullptr);
            return true;
        }
        if (std::isalpha(static_cast<unsigned char>(c)) || c == '_') {
            const size_t start = pos_;
            while (pos_ < src_.size()) {
                const char ch = src_[pos_];
                if (!std::isalnum(static_cast<unsigned char>(ch)) && ch != '_') break;
                ++pos_;
            }
            tok.kind = TokKind::Ident;
            tok.text = src_.substr(start, pos_ - start);
            for (char& ch : tok.text)
                ch = static_cast<char>(std::tolower(static_cast<unsigned char>(ch)));
            return true;
        }
        ++pos_;
        switch (c) {
        case '+': tok.kind = TokKind::Plus; return true;
        case '-': tok.kind = TokKind::Minus; return true;
        case '*': tok.kind = TokKind::Star; return true;
        case '/': tok.kind = TokKind::Slash; return true;
        case '^': tok.kind = TokKind::Caret; return true;
        case '(': tok.kind = TokKind::LParen; return true;
        case ')': tok.kind = TokKind::RParen; return true;
        case ',': tok.kind = TokKind::Comma; return true;
        default:
            err = std::string("unexpected character '") + c + "' at position " +
                  std::to_string(pos_ - 1);
            return false;
        }
    }

private:
    std::string src_;
    size_t pos_ = 0;
};

} // namespace

class ExpressionParser {
public:
    ExpressionParser(const std::string& src, std::vector<Expression::Node>& nodes,
                     bool& usesX, bool& usesT)
        : lexer_(src), nodes_(nodes), usesX_(usesX), usesT_(usesT) {}

    bool parse(int& root) {
        if (!advance()) return false;
        if (cur_.kind == TokKind::End) {
            error_ = "empty expression";
            return false;
        }
        const int r = parseExpr();
        if (r < 0) return false;
        if (cur_.kind != TokKind::End) {
            fail("unexpected trailing input at position " + std::to_string(cur_.pos));
            return false;
        }
        root = r;
        return true;
    }

    const std::string& error() const { return error_; }

private:
    using Node = Expression::Node;
    using Kind = Expression::Node::Kind;

    bool advance() {
        std::string err;
        if (!lexer_.next(cur_, err)) {
            if (error_.empty()) error_ = err;
            return false;
        }
        return true;
    }

    void fail(const std::string& msg) {
        if (error_.empty()) error_ = msg;
    }

    int makeNode(const Node& n) {
        nodes_.push_back(n);
        return static_cast<int>(nodes_.size()) - 1;
    }

    int makeNumber(double v) {
        Node n;
        n.kind = Kind::Number;
        n.value = v;
        return makeNode(n);
    }

    int makeBinary(Kind kind, int a, int b) {
        Node n;
        n.kind = kind;
        n.a = a;
        n.b = b;
        return makeNode(n);
    }

    int parseExpr() {
        int left = parseTerm();
        if (left < 0) return -1;
        while (cur_.kind == TokKind::Plus || cur_.kind == TokKind::Minus) {
            const bool add = (cur_.kind == TokKind::Plus);
            if (!advance()) return -1;
            const int right = parseTerm();
            if (right < 0) return -1;
            left = makeBinary(add ? Kind::Add : Kind::Sub, left, right);
        }
        return left;
    }

    int parseTerm() {
        int left = parseUnary();
        if (left < 0) return -1;
        for (;;) {
            if (cur_.kind == TokKind::Star || cur_.kind == TokKind::Slash) {
                const bool mul = (cur_.kind == TokKind::Star);
                if (!advance()) return -1;
                const int right = parseUnary();
                if (right < 0) return -1;
                left = makeBinary(mul ? Kind::Mul : Kind::Div, left, right);
            } else if (cur_.kind == TokKind::Number || cur_.kind == TokKind::Ident ||
                       cur_.kind == TokKind::LParen) {
                const int right = parseUnary();
                if (right < 0) return -1;
                left = makeBinary(Kind::Mul, left, right);
            } else {
                break;
            }
        }
        return left;
    }

    int parseUnary() {
        if (cur_.kind == TokKind::Minus) {
            if (!advance()) return -1;
            const int v = parseUnary();
            if (v < 0) return -1;
            Node n;
            n.kind = Kind::Neg;
            n.a = v;
            return makeNode(n);
        }
        if (cur_.kind == TokKind::Plus) {
            if (!advance()) return -1;
            return parseUnary();
        }
        return parsePower();
    }

    int parsePower() {
        const int base = parsePrimary();
        if (base < 0) return -1;
        if (cur_.kind == TokKind::Caret) {
            if (!advance()) return -1;
            const int exponent = parseUnary();
            if (exponent < 0) return -1;
            return makeBinary(Kind::Pow, base, exponent);
        }
        return base;
    }

    int parsePrimary() {
        if (cur_.kind == TokKind::Number) {
            const double v = cur_.number;
            if (!advance()) return -1;
            return makeNumber(v);
        }
        if (cur_.kind == TokKind::LParen) {
            if (!advance()) return -1;
            const int v = parseExpr();
            if (v < 0) return -1;
            if (cur_.kind != TokKind::RParen) {
                fail("missing ')'");
                return -1;
            }
            if (!advance()) return -1;
            return v;
        }
        if (cur_.kind == TokKind::Ident) {
            const std::string name = cur_.text;
            if (!advance()) return -1;
            const FuncDef* fn = findFunction(name);
            if (fn) {
                if (cur_.kind != TokKind::LParen) {
                    fail("expected '(' after function '" + name + "'");
                    return -1;
                }
                if (!advance()) return -1;
                std::vector<int> args;
                if (cur_.kind != TokKind::RParen) {
                    for (;;) {
                        const int a = parseExpr();
                        if (a < 0) return -1;
                        args.push_back(a);
                        if (cur_.kind == TokKind::Comma) {
                            if (!advance()) return -1;
                            continue;
                        }
                        break;
                    }
                }
                if (cur_.kind != TokKind::RParen) {
                    fail("missing ')' in call to '" + name + "'");
                    return -1;
                }
                if (!advance()) return -1;
                if (static_cast<int>(args.size()) != fn->arity) {
                    fail("function '" + name + "' expects " +
                         std::to_string(fn->arity) + " argument(s)");
                    return -1;
                }
                Node n;
                n.kind = (fn->arity == 1) ? Kind::Unary : Kind::Binary;
                n.func = fn->id;
                n.a = args[0];
                n.b = (fn->arity == 2) ? args[1] : -1;
                return makeNode(n);
            }
            if (name == "pi") return makeNumber(kPi);
            if (name == "e") return makeNumber(kE);
            if (name == "tau") return makeNumber(2.0 * kPi);
            if (name == "x") {
                usesX_ = true;
                Node n;
                n.kind = Kind::X;
                return makeNode(n);
            }
            if (name == "t" || name == "theta") {
                usesT_ = true;
                Node n;
                n.kind = Kind::T;
                return makeNode(n);
            }
            fail("unknown identifier '" + name + "'");
            return -1;
        }
        fail("unexpected token at position " + std::to_string(cur_.pos));
        return -1;
    }

    Lexer lexer_;
    Token cur_;
    std::vector<Expression::Node>& nodes_;
    bool& usesX_;
    bool& usesT_;
    std::string error_;
};

const char* version() { return "plotting-0.2"; }

Expression::Expression() { compile(""); }

Expression::Expression(const std::string& source) { compile(source); }

bool Expression::compile(const std::string& source) {
    nodes_.clear();
    root_ = -1;
    ok_ = false;
    usesX_ = false;
    usesT_ = false;
    error_.clear();
    ExpressionParser parser(source, nodes_, usesX_, usesT_);
    int root = -1;
    if (!parser.parse(root)) {
        error_ = parser.error();
        return false;
    }
    root_ = root;
    ok_ = true;
    return true;
}

double Expression::eval(double x, double t) const {
    if (!ok_ || root_ < 0) return kNaN;
    return evalNode(root_, x, t);
}

double Expression::evalNode(int index, double x, double t) const {
    if (index < 0 || static_cast<size_t>(index) >= nodes_.size()) return kNaN;
    const Node& n = nodes_[static_cast<size_t>(index)];
    switch (n.kind) {
    case Node::Kind::Number: return n.value;
    case Node::Kind::X: return x;
    case Node::Kind::T: return t;
    case Node::Kind::Neg: return -evalNode(n.a, x, t);
    case Node::Kind::Add: return evalNode(n.a, x, t) + evalNode(n.b, x, t);
    case Node::Kind::Sub: return evalNode(n.a, x, t) - evalNode(n.b, x, t);
    case Node::Kind::Mul: return evalNode(n.a, x, t) * evalNode(n.b, x, t);
    case Node::Kind::Div: return evalNode(n.a, x, t) / evalNode(n.b, x, t);
    case Node::Kind::Pow: return std::pow(evalNode(n.a, x, t), evalNode(n.b, x, t));
    case Node::Kind::Unary: {
        const double v = evalNode(n.a, x, t);
        switch (n.func) {
        case 0: return std::sin(v);
        case 1: return std::cos(v);
        case 2: return std::tan(v);
        case 3: return std::asin(v);
        case 4: return std::acos(v);
        case 5: return std::atan(v);
        case 6: return std::sinh(v);
        case 7: return std::cosh(v);
        case 8: return std::tanh(v);
        case 9: return std::asinh(v);
        case 10: return std::acosh(v);
        case 11: return std::atanh(v);
        case 12: return std::exp(v);
        case 13: return std::log(v);
        case 14: return std::log10(v);
        case 15: return std::sqrt(v);
        case 16: return std::cbrt(v);
        case 17: return std::fabs(v);
        case 18: return (v > 0.0) ? 1.0 : ((v < 0.0) ? -1.0 : 0.0);
        case 19: return std::floor(v);
        case 20: return std::ceil(v);
        case 21: return std::round(v);
        default: return kNaN;
        }
    }
    case Node::Kind::Binary: {
        const double a = evalNode(n.a, x, t);
        const double b = evalNode(n.b, x, t);
        switch (n.func) {
        case 22: return std::pow(a, b);
        case 23: return std::atan2(a, b);
        case 24: return std::min(a, b);
        case 25: return std::max(a, b);
        default: return kNaN;
        }
    }
    }
    return kNaN;
}

bool validateExpression(const std::string& expr, std::string* error) {
    const Expression e(expr);
    if (error) *error = e.error();
    return e.ok();
}

double evaluate(const std::string& expr, double x, bool* ok) {
    const Expression e(expr);
    if (ok) *ok = e.ok();
    if (!e.ok()) return kNaN;
    return e.eval(x, 0.0);
}

std::vector<Point> sampleFunction(const std::string& expr,
                                  const Viewport& vp, size_t samples) {
    std::vector<Point> out;
    if (samples == 0) return out;
    if (!(vp.xmax > vp.xmin)) return out;
    const Expression e(expr);
    if (!e.ok()) return out;
    out.reserve(samples);
    if (samples == 1) {
        out.push_back({vp.xmin, e.eval(vp.xmin, 0.0)});
        return out;
    }
    const double step = (vp.xmax - vp.xmin) / static_cast<double>(samples - 1);
    for (size_t i = 0; i < samples; ++i) {
        const double x = (i + 1 == samples) ? vp.xmax
                                            : vp.xmin + step * static_cast<double>(i);
        out.push_back({x, e.eval(x, 0.0)});
    }
    return out;
}

Curve sampleParametric(const std::string& xExpr, const std::string& yExpr,
                       double tmin, double tmax, size_t samples) {
    Curve c;
    const Expression xe(xExpr);
    if (!xe.ok()) {
        c.error = "x expression: " + xe.error();
        return c;
    }
    const Expression ye(yExpr);
    if (!ye.ok()) {
        c.error = "y expression: " + ye.error();
        return c;
    }
    if (samples == 0) {
        c.error = "samples must be > 0";
        return c;
    }
    if (!(tmax > tmin)) {
        c.error = "empty parameter range";
        return c;
    }
    c.points.reserve(samples);
    const double step = (tmax - tmin) / static_cast<double>(samples > 1 ? samples - 1 : 1);
    for (size_t i = 0; i < samples; ++i) {
        double t = tmin;
        if (samples > 1) t = (i + 1 == samples) ? tmax : tmin + step * static_cast<double>(i);
        c.points.push_back({xe.eval(0.0, t), ye.eval(0.0, t)});
    }
    c.ok = true;
    return c;
}

Curve samplePolar(const std::string& rExpr, double thetaMin, double thetaMax,
                  size_t samples) {
    Curve c;
    const Expression re(rExpr);
    if (!re.ok()) {
        c.error = "r expression: " + re.error();
        return c;
    }
    if (samples == 0) {
        c.error = "samples must be > 0";
        return c;
    }
    if (!(thetaMax > thetaMin)) {
        c.error = "empty parameter range";
        return c;
    }
    c.points.reserve(samples);
    const double step =
        (thetaMax - thetaMin) / static_cast<double>(samples > 1 ? samples - 1 : 1);
    for (size_t i = 0; i < samples; ++i) {
        double t = thetaMin;
        if (samples > 1)
            t = (i + 1 == samples) ? thetaMax : thetaMin + step * static_cast<double>(i);
        const double r = re.eval(0.0, t);
        c.points.push_back({r * std::cos(t), r * std::sin(t)});
    }
    c.ok = true;
    return c;
}

Viewport autoFit(const std::vector<Point>& points, double margin) {
    double xmin = kInf, xmax = -kInf, ymin = kInf, ymax = -kInf;
    bool any = false;
    for (const Point& p : points) {
        if (!std::isfinite(p.x) || !std::isfinite(p.y)) continue;
        any = true;
        xmin = std::min(xmin, p.x);
        xmax = std::max(xmax, p.x);
        ymin = std::min(ymin, p.y);
        ymax = std::max(ymax, p.y);
    }
    Viewport vp;
    if (!any) return vp;
    const double m = (margin > 0.0) ? margin : 0.0;
    const double sx = xmax - xmin;
    const double sy = ymax - ymin;
    const double padX = (sx > 0.0) ? sx * m : 1.0;
    const double padY = (sy > 0.0) ? sy * m : 1.0;
    vp.xmin = xmin - padX;
    vp.xmax = xmax + padX;
    vp.ymin = ymin - padY;
    vp.ymax = ymax + padY;
    return vp;
}

void autoFitY(const std::vector<Point>& points, Viewport& vp, double margin) {
    double ymin = kInf, ymax = -kInf;
    bool any = false;
    for (const Point& p : points) {
        if (!std::isfinite(p.x) || !std::isfinite(p.y)) continue;
        any = true;
        ymin = std::min(ymin, p.y);
        ymax = std::max(ymax, p.y);
    }
    if (!any) return;
    const double m = (margin > 0.0) ? margin : 0.0;
    const double sy = ymax - ymin;
    const double padY = (sy > 0.0) ? sy * m : 1.0;
    vp.ymin = ymin - padY;
    vp.ymax = ymax + padY;
}

double niceStep(double range, int targetTicks) {
    if (!(range > 0.0) || targetTicks <= 0) return 1.0;
    const double raw = range / static_cast<double>(targetTicks);
    const double mag = std::pow(10.0, std::floor(std::log10(raw)));
    const double norm = raw / mag;
    double nice = 10.0;
    if (norm <= 1.0)
        nice = 1.0;
    else if (norm <= 2.0)
        nice = 2.0;
    else if (norm <= 5.0)
        nice = 5.0;
    return nice * mag;
}

std::vector<double> ticks(double lo, double hi, int targetTicks) {
    std::vector<double> out;
    if (!std::isfinite(lo) || !std::isfinite(hi) || targetTicks <= 0) return out;
    if (hi < lo) std::swap(lo, hi);
    if (hi == lo) {
        out.push_back(lo);
        return out;
    }
    const double step = niceStep(hi - lo, targetTicks);
    if (!(step > 0.0)) return out;
    const long long k0 = static_cast<long long>(std::ceil(lo / step - 1e-9));
    for (long long i = 0; i < 10000; ++i) {
        const double v = static_cast<double>(k0 + i) * step;
        if (v > hi + step * 1e-9) break;
        out.push_back(std::fabs(v) < step * 1e-9 ? 0.0 : v);
    }
    return out;
}

double viewportToPixelX(double x, const Viewport& vp, int width) {
    if (width <= 0 || !(vp.xmax > vp.xmin) || !std::isfinite(x)) return kNaN;
    return (x - vp.xmin) / (vp.xmax - vp.xmin) * static_cast<double>(width - 1);
}

double viewportToPixelY(double y, const Viewport& vp, int height) {
    if (height <= 0 || !(vp.ymax > vp.ymin) || !std::isfinite(y)) return kNaN;
    return (vp.ymax - y) / (vp.ymax - vp.ymin) * static_cast<double>(height - 1);
}

std::vector<PixelPoint> mapToPixels(const std::vector<Point>& points,
                                    const Viewport& vp, int width, int height) {
    std::vector<PixelPoint> out;
    if (width <= 0 || height <= 0 || !(vp.xmax > vp.xmin) || !(vp.ymax > vp.ymin))
        return out;
    out.reserve(points.size());
    for (const Point& p : points) {
        PixelPoint pp;
        const double px = viewportToPixelX(p.x, vp, width);
        const double py = viewportToPixelY(p.y, vp, height);
        if (std::isfinite(px) && std::isfinite(py) && std::fabs(px) < 1e9 &&
            std::fabs(py) < 1e9) {
            pp.x = static_cast<int>(std::lround(px));
            pp.y = static_cast<int>(std::lround(py));
            pp.valid = true;
        }
        out.push_back(pp);
    }
    return out;
}

} // namespace plotting
} // namespace cao2
