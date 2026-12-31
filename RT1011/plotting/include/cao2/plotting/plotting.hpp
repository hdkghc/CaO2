/** @file include/cao2/plotting/plotting.hpp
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
#ifndef CAO2_PLOTTING_HPP_
#define CAO2_PLOTTING_HPP_

#include <cstddef>
#include <string>
#include <vector>

namespace cao2 {
namespace plotting {

const char* version();

struct Point { double x = 0, y = 0; };
struct Viewport { double xmin = -10, xmax = 10, ymin = -10, ymax = 10; };

class ExpressionParser;

/**
 * @brief Compiled scalar expression in variables x and t.
 * @details Self-contained recursive-descent compiler to a compact node array
 *          (no heap allocation per node, no CAS pool dependency). Supports
 *          + - * / ^, unary signs, implicit multiplication (2x, x sin(x)),
 *          parentheses and commas, constants pi / e / tau, variables x and
 *          t (theta is an alias of t), and the functions sin cos tan asin
 *          acos atan sinh cosh tanh asinh acosh atanh exp ln log log10 sqrt
 *          cbrt abs sign floor ceil round plus two-argument pow atan2 min max.
 */
class Expression {
public:
    Expression();
    explicit Expression(const std::string& source);

    bool compile(const std::string& source);
    bool ok() const { return ok_; }
    const std::string& error() const { return error_; }

    /// evaluate; IEEE inf/nan propagate (e.g. 1/0, sqrt(-1))
    double eval(double x = 0.0, double t = 0.0) const;

    bool usesX() const { return usesX_; }
    bool usesT() const { return usesT_; }

private:
    struct Node {
        enum class Kind : unsigned char {
            Number, X, T, Neg, Add, Sub, Mul, Div, Pow, Unary, Binary
        };
        // layout: 8 + 12 + 1 -> 24 bytes (was 32 before reordering)
        double value = 0.0;
        int func = -1;
        int a = -1;
        int b = -1;
        Kind kind = Kind::Number;
    };

    std::vector<Node> nodes_;
    int root_ = -1;
    bool ok_ = false;
    bool usesX_ = false;
    bool usesT_ = false;
    std::string error_;

    double evalNode(int index, double x, double t) const;
    friend class ExpressionParser;
};

/// syntax check only; writes a message into error when non-null
bool validateExpression(const std::string& expr, std::string* error = nullptr);

/// one-shot evaluation; ok is set to false on syntax errors
double evaluate(const std::string& expr, double x = 0.0, bool* ok = nullptr);

/**
 * @brief Sample y = f(x) over the viewport.
 * @details Non-finite results (domain gaps, poles) are kept as NaN y values
 *          so a renderer can break the polyline there. Empty when the
 *          expression is invalid, samples == 0, or xmax <= xmin.
 */
std::vector<Point> sampleFunction(const std::string& expr,
                                  const Viewport& vp, size_t samples = 256);

struct Curve {
    std::vector<Point> points;
    bool ok = false;
    std::string error;
};

/// (x(t), y(t)) for t in [tmin, tmax]; both expressions evaluated with t
Curve sampleParametric(const std::string& xExpr, const std::string& yExpr,
                       double tmin, double tmax, size_t samples = 256);

/// polar r(t): x = r cos t, y = r sin t; rExpr uses t (theta alias)
Curve samplePolar(const std::string& rExpr,
                  double thetaMin, double thetaMax, size_t samples = 256);

/// bounding box of the finite points, padded by margin (fraction of span)
Viewport autoFit(const std::vector<Point>& points, double margin = 0.05);
/// refit only the y range of vp, keeping its x range
void autoFitY(const std::vector<Point>& points, Viewport& vp, double margin = 0.05);

/// 1/2/5 x 10^k step that splits range into about targetTicks intervals
double niceStep(double range, int targetTicks = 5);
/// tick positions inside [lo, hi] using niceStep
std::vector<double> ticks(double lo, double hi, int targetTicks = 5);

// ---- pixel mapping for renderers ----
struct PixelPoint { int x = 0, y = 0; bool valid = false; };
/// NaN when the viewport or width/height is degenerate
double viewportToPixelX(double x, const Viewport& vp, int width);
double viewportToPixelY(double y, const Viewport& vp, int height);
/// empty when width/height <= 0 or the viewport has no span
std::vector<PixelPoint> mapToPixels(const std::vector<Point>& points,
                                    const Viewport& vp, int width, int height);

// ---- numerical calculus on compiled expressions ----
/// central 5-point derivative f'(x); ok set to false when expr is invalid
double differentiate(const std::string& expr, double x, bool* ok = nullptr);
/// composite Simpson integral of f over [a, b]; intervals is rounded up to an
/// even number (>= 2). ok = false on invalid expression / intervals <= 0 / NaN
double integrate(const std::string& expr, double a, double b, int intervals = 1000,
                 bool* ok = nullptr);
/// roots of f in [xmin, xmax]: sign-change brackets refined by bisection and
/// checked against |f| <= 1e-6 (rejects poles); ascending, duplicates merged
std::vector<double> findRoots(const std::string& expr, double xmin, double xmax,
                              size_t samples = 512, bool* ok = nullptr);
/// x positions in [xmin, xmax] where exprA(x) == exprB(x), ascending
std::vector<double> intersections(const std::string& exprA, const std::string& exprB,
                                  double xmin, double xmax, size_t samples = 512);

/// sample y = f'(x) on the same grid as sampleFunction (NaN at poles / gaps)
std::vector<Point> sampleDerivative(const std::string& expr, const Viewport& vp,
                                    size_t samples = 256);

// ---- SVG export ----
/// render curves to a standalone SVG document; empty string when width/height
/// are too small or the viewport/curves are degenerate. Axes, ticks, grid and
/// a colour palette are drawn automatically; NaN points break the polyline.
std::string renderSvg(const std::vector<std::vector<Point>>& curves, const Viewport& vp,
                      int width = 640, int height = 480, bool grid = true);
std::string renderSvg(const std::vector<Curve>& curves, const Viewport& vp,
                      int width = 640, int height = 480, bool grid = true);

} // namespace plotting
} // namespace cao2
#endif
