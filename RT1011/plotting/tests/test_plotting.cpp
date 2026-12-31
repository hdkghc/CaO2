/** @file tests/test_plotting.cpp
 *  @brief Tests for the plotting module (expression eval, sampling, layout)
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
#include <algorithm>
#include <cmath>
#include <iostream>
#include <string>
#include <vector>

#include "cao2/plotting/plotting.hpp"

using namespace cao2::plotting;

static int g_fail = 0;

#define CHECK(cond)                                                          \
    do {                                                                     \
        if (!(cond)) {                                                       \
            std::cerr << "FAIL line " << __LINE__ << ": " #cond << "\n";     \
            ++g_fail;                                                        \
        }                                                                    \
    } while (0)

#define CHECK_NEAR(got, want, tol)                                            \
    do {                                                                      \
        const double g_ = (got);                                              \
        const double w_ = (want);                                             \
        if (!(std::fabs(g_ - w_) <= (tol))) {                                 \
            std::cerr << "FAIL line " << __LINE__ << ": " #got " = " << g_    \
                      << " want " << w_ << " (tol " << (tol) << ")\n";        \
            ++g_fail;                                                         \
        }                                                                     \
    } while (0)

int main() {
    CHECK(std::string(version()).rfind("plotting", 0) == 0);

    // ---- expression evaluation ----
    Expression e("x^2 + 2*x + 1");
    CHECK(e.ok());
    CHECK(e.usesX());
    CHECK(!e.usesT());
    CHECK_NEAR(e.eval(3.0), 16.0, 1e-12);
    CHECK_NEAR(e.eval(-1.0), 0.0, 1e-12);
    CHECK_NEAR(evaluate("2x", 3.0), 6.0, 1e-12);
    CHECK_NEAR(evaluate("2(x+1)", 3.0), 8.0, 1e-12);
    CHECK_NEAR(evaluate("(x+1)(x-1)", 3.0), 8.0, 1e-12);
    CHECK_NEAR(evaluate("x sin(x)", 0.0), 0.0, 1e-12);
    CHECK_NEAR(evaluate("sin(pi/2)"), 1.0, 1e-12);
    CHECK_NEAR(evaluate("cos(0)"), 1.0, 1e-12);
    CHECK_NEAR(evaluate("tan(pi/4)"), 1.0, 1e-12);
    CHECK_NEAR(evaluate("-x^2", 2.0), -4.0, 1e-12);
    CHECK_NEAR(evaluate("2^3^2"), 512.0, 1e-12);
    CHECK_NEAR(evaluate("2^-2"), 0.25, 1e-12);
    CHECK_NEAR(evaluate("sqrt(16)"), 4.0, 1e-12);
    CHECK_NEAR(evaluate("cbrt(27)"), 3.0, 1e-12);
    CHECK_NEAR(evaluate("abs(-3)"), 3.0, 1e-12);
    CHECK_NEAR(evaluate("sign(-2)"), -1.0, 1e-12);
    CHECK_NEAR(evaluate("floor(2.7)"), 2.0, 1e-12);
    CHECK_NEAR(evaluate("ceil(2.1)"), 3.0, 1e-12);
    CHECK_NEAR(evaluate("round(2.5)"), 3.0, 1e-12);
    CHECK_NEAR(evaluate("exp(0)"), 1.0, 1e-12);
    CHECK_NEAR(evaluate("log(e)"), 1.0, 1e-12);
    CHECK_NEAR(evaluate("ln(e)"), 1.0, 1e-12);
    CHECK_NEAR(evaluate("log10(1000)"), 3.0, 1e-12);
    CHECK_NEAR(evaluate("pow(2, 10)"), 1024.0, 1e-12);
    CHECK_NEAR(evaluate("max(2, 5)"), 5.0, 1e-12);
    CHECK_NEAR(evaluate("min(2, 5)"), 2.0, 1e-12);
    CHECK_NEAR(evaluate("atan2(1, 1)"), 3.14159265358979323846 / 4.0, 1e-12);
    CHECK_NEAR(evaluate("1e-3 * 1000"), 1.0, 1e-12);
    CHECK_NEAR(evaluate("2e"), 5.436563656918090, 1e-9);
    CHECK_NEAR(Expression("t^2").eval(0.0, 3.0), 9.0, 1e-12);
    CHECK_NEAR(evaluate("tau"), 6.283185307179586, 1e-12);

    bool ok = false;
    const double infVal = evaluate("1/0", 1.0, &ok);
    CHECK(ok);
    CHECK(std::isinf(infVal));
    const double nanVal = evaluate("sqrt(-1)", 1.0, &ok);
    CHECK(ok);
    CHECK(std::isnan(nanVal));

    Expression param("sin(t) + x");
    CHECK(param.usesX() && param.usesT());
    CHECK_NEAR(param.eval(1.0, 0.0), 1.0, 1e-12);
    CHECK_NEAR(param.eval(0.0, 3.14159265358979323846 / 2.0), 1.0, 1e-12);
    Expression theta("2*theta");
    CHECK(theta.usesT());
    CHECK_NEAR(theta.eval(0.0, 1.5), 3.0, 1e-12);

    // ---- compile errors ----
    CHECK(!Expression("").ok());
    CHECK(!Expression("x +").ok());
    CHECK(!Expression("(x+1").ok());
    CHECK(!Expression("foo(x)").ok());
    CHECK(!Expression("y + 1").ok());
    CHECK(!Expression("sin(x, 1)").ok());
    CHECK(!Expression("x @ 1").ok());
    CHECK(!validateExpression("1 +* 2"));
    std::string err;
    CHECK(!validateExpression("x +", &err));
    CHECK(!err.empty());
    CHECK(validateExpression("x^2 - 1"));

    // ---- function sampling ----
    Viewport vp;
    vp.xmin = -1;
    vp.xmax = 1;
    const std::vector<Point> pts = sampleFunction("x^2", vp, 3);
    CHECK(pts.size() == 3);
    if (pts.size() == 3) {
        CHECK_NEAR(pts[0].x, -1.0, 1e-12);
        CHECK_NEAR(pts[0].y, 1.0, 1e-12);
        CHECK_NEAR(pts[1].x, 0.0, 1e-12);
        CHECK_NEAR(pts[1].y, 0.0, 1e-12);
        CHECK_NEAR(pts[2].x, 1.0, 1e-12);
        CHECK_NEAR(pts[2].y, 1.0, 1e-12);
    }
    CHECK(sampleFunction("bogus(x)", vp, 10).empty());
    CHECK(sampleFunction("x", vp, 0).empty());
    Viewport badVp;
    badVp.xmin = 1;
    badVp.xmax = -1;
    CHECK(sampleFunction("x", badVp, 10).empty());
    const std::vector<Point> single = sampleFunction("x + 1", vp, 1);
    CHECK(single.size() == 1);
    if (single.size() == 1) {
        CHECK_NEAR(single[0].x, -1.0, 1e-12);
        CHECK_NEAR(single[0].y, 0.0, 1e-12);
    }
    const std::vector<Point> sqrtPts = sampleFunction("sqrt(x)", vp, 5);
    CHECK(sqrtPts.size() == 5);
    if (sqrtPts.size() == 5) {
        CHECK(std::isnan(sqrtPts[0].y));
        CHECK_NEAR(sqrtPts[2].y, 0.0, 1e-12);
        CHECK_NEAR(sqrtPts[4].y, 1.0, 1e-12);
    }
    const std::vector<Point> defaultPts = sampleFunction("x", Viewport{}, 11);
    CHECK(defaultPts.size() == 11);
    if (defaultPts.size() == 11) {
        CHECK_NEAR(defaultPts.front().x, -10.0, 1e-12);
        CHECK_NEAR(defaultPts.back().x, 10.0, 1e-12);
    }

    // ---- parametric / polar ----
    const double kPi = 3.14159265358979323846;
    const Curve circle = sampleParametric("cos(t)", "sin(t)", 0.0, 2.0 * kPi, 65);
    CHECK(circle.ok);
    CHECK(circle.points.size() == 65);
    if (circle.ok && circle.points.size() == 65) {
        double maxErr = 0.0;
        for (const Point& p : circle.points) {
            maxErr = std::max(maxErr, std::fabs(std::sqrt(p.x * p.x + p.y * p.y) - 1.0));
        }
        CHECK(maxErr < 1e-12);
        CHECK_NEAR(circle.points.front().x, 1.0, 1e-12);
        CHECK_NEAR(circle.points.back().x, 1.0, 1e-12);
    }
    CHECK(!sampleParametric("cos(t)", "bad(t)", 0.0, 1.0, 10).ok);
    CHECK(!sampleParametric("cos(t)", "sin(t)", 1.0, 1.0, 10).ok);
    CHECK(!sampleParametric("cos(t)", "sin(t)", 0.0, 1.0, 0).ok);
    const Curve polarCircle = samplePolar("1", 0.0, 2.0 * kPi, 33);
    CHECK(polarCircle.ok);
    CHECK(polarCircle.points.size() == 33);
    if (polarCircle.ok && polarCircle.points.size() == 33) {
        double maxErr = 0.0;
        for (const Point& p : polarCircle.points) {
            maxErr = std::max(maxErr, std::fabs(std::sqrt(p.x * p.x + p.y * p.y) - 1.0));
        }
        CHECK(maxErr < 1e-12);
    }
    const Curve rose = samplePolar("2*sin(3*theta)", 0.0, kPi, 121);
    CHECK(rose.ok);
    if (rose.ok) {
        CHECK(rose.points.size() == 121);
        double maxR = 0.0;
        for (const Point& p : rose.points) {
            maxR = std::max(maxR, std::sqrt(p.x * p.x + p.y * p.y));
        }
        CHECK_NEAR(maxR, 2.0, 1e-9);
    }
    CHECK(!samplePolar("oops(1)", 0.0, 1.0, 8).ok);

    // ---- viewport fitting ----
    const std::vector<Point> data = {{0, 0}, {2, 4}, {1, 2}};
    const Viewport fit = autoFit(data, 0.1);
    CHECK_NEAR(fit.xmin, -0.2, 1e-12);
    CHECK_NEAR(fit.xmax, 2.2, 1e-12);
    CHECK_NEAR(fit.ymin, -0.4, 1e-12);
    CHECK_NEAR(fit.ymax, 4.4, 1e-12);
    Viewport yOnly = {1, 3, 0, 1};
    autoFitY(data, yOnly, 0.25);
    CHECK_NEAR(yOnly.xmin, 1.0, 1e-12);
    CHECK_NEAR(yOnly.xmax, 3.0, 1e-12);
    CHECK_NEAR(yOnly.ymin, -1.0, 1e-12);
    CHECK_NEAR(yOnly.ymax, 5.0, 1e-12);
    const Viewport noneFit = autoFit({{0, std::nan("")}, {std::nan(""), 1}}, 0.1);
    CHECK_NEAR(noneFit.xmin, -10.0, 1e-12);
    CHECK_NEAR(noneFit.xmax, 10.0, 1e-12);
    const Viewport flat = autoFit({{5, 5}}, 0.1);
    CHECK_NEAR(flat.xmin, 4.0, 1e-12);
    CHECK_NEAR(flat.xmax, 6.0, 1e-12);
    CHECK_NEAR(flat.ymin, 4.0, 1e-12);
    CHECK_NEAR(flat.ymax, 6.0, 1e-12);

    // ---- ticks ----
    CHECK_NEAR(niceStep(10.0, 5), 2.0, 1e-12);
    CHECK_NEAR(niceStep(1.0, 5), 0.2, 1e-12);
    CHECK_NEAR(niceStep(0.0, 5), 1.0, 1e-12);
    const std::vector<double> tk = ticks(-10.0, 10.0, 5);
    CHECK(tk.size() == 5);
    if (!tk.empty()) {
        CHECK_NEAR(tk.front(), -10.0, 1e-12);
        CHECK_NEAR(tk.back(), 10.0, 1e-12);
    }
    const std::vector<double> tk2 = ticks(0.0, 1.0, 5);
    CHECK(tk2.size() == 6);
    if (tk2.size() == 6) {
        CHECK_NEAR(tk2[0], 0.0, 1e-12);
        CHECK_NEAR(tk2[3], 0.6, 1e-12);
        CHECK_NEAR(tk2[5], 1.0, 1e-12);
    }
    const std::vector<double> tkSwap = ticks(10.0, -10.0, 5);
    CHECK(tkSwap.size() == 5);
    const std::vector<double> tkSingle = ticks(3.0, 3.0, 5);
    CHECK(tkSingle.size() == 1 && tkSingle[0] == 3.0);
    CHECK(ticks(0.0, 1.0, 0).empty());

    // ---- pixel mapping ----
    Viewport screen;
    screen.xmin = 0;
    screen.xmax = 10;
    screen.ymin = 0;
    screen.ymax = 10;
    CHECK_NEAR(viewportToPixelX(0.0, screen, 101), 0.0, 1e-12);
    CHECK_NEAR(viewportToPixelX(10.0, screen, 101), 100.0, 1e-12);
    CHECK_NEAR(viewportToPixelX(5.0, screen, 101), 50.0, 1e-12);
    CHECK_NEAR(viewportToPixelY(0.0, screen, 51), 50.0, 1e-12);
    CHECK_NEAR(viewportToPixelY(10.0, screen, 51), 0.0, 1e-12);
    CHECK_NEAR(viewportToPixelY(5.0, screen, 51), 25.0, 1e-12);
    CHECK(std::isnan(viewportToPixelX(1.0, screen, 0)));
    CHECK(std::isnan(viewportToPixelY(1.0, screen, 0)));
    const std::vector<PixelPoint> pixels =
        mapToPixels({{0, 0}, {10, 10}, {5, 5}, {std::nan(""), 1}}, screen, 101, 51);
    CHECK(pixels.size() == 4);
    if (pixels.size() == 4) {
        CHECK(pixels[0].valid && pixels[0].x == 0 && pixels[0].y == 50);
        CHECK(pixels[1].valid && pixels[1].x == 100 && pixels[1].y == 0);
        CHECK(pixels[2].valid && pixels[2].x == 50 && pixels[2].y == 25);
        CHECK(!pixels[3].valid);
    }
    CHECK(mapToPixels({{0, 0}}, screen, 0, 10).empty());
    Viewport degenerate = {0, 0, 0, 10};
    CHECK(mapToPixels({{0, 0}}, degenerate, 10, 10).empty());

    // ---- numerical calculus ----
    bool cok = false;
    CHECK_NEAR(differentiate("x^3", 2.0, &cok), 12.0, 1e-4);
    CHECK(cok);
    CHECK_NEAR(differentiate("sin(x)", 0.0), 1.0, 1e-8);
    CHECK_NEAR(differentiate("3", 5.0), 0.0, 1e-9);
    CHECK(std::isnan(differentiate("x+", 1.0, &cok)));
    CHECK(!cok);
    CHECK_NEAR(integrate("x^2", 0.0, 1.0), 1.0 / 3.0, 1e-9);
    CHECK_NEAR(integrate("sin(x)", 0.0, 3.14159265358979323846), 2.0, 1e-6);
    CHECK_NEAR(integrate("x", 0.0, 1.0, 3), 0.5, 1e-9);  // odd intervals rounded up
    CHECK_NEAR(integrate("x", 1.0, 1.0), 0.0, 1e-12);
    CHECK(std::isnan(integrate("x", 0.0, 1.0, 0, &cok)));
    CHECK(!cok);

    const std::vector<double> sq = findRoots("x^2-2", -2.0, 2.0, 256, &cok);
    CHECK(cok);
    CHECK(sq.size() == 2);
    if (sq.size() == 2) {
        CHECK_NEAR(sq[0], -std::sqrt(2.0), 1e-8);
        CHECK_NEAR(sq[1], std::sqrt(2.0), 1e-8);
    }
    const std::vector<double> lin = findRoots("x", -1.0, 1.0);
    CHECK(lin.size() == 1);
    if (lin.size() == 1) CHECK_NEAR(lin[0], 0.0, 1e-12);
    CHECK(findRoots("1/x", -1.0, 1.0, 512).empty());
    const std::vector<double> sinRoots = findRoots("sin(x)", 0.0, 10.0, 1024);
    CHECK(sinRoots.size() == 4);
    if (sinRoots.size() == 4) {
        CHECK_NEAR(sinRoots[0], 0.0, 1e-8);
        CHECK_NEAR(sinRoots[1], 3.14159265358979323846, 1e-6);
        CHECK_NEAR(sinRoots[2], 2.0 * 3.14159265358979323846, 1e-6);
        CHECK_NEAR(sinRoots[3], 3.0 * 3.14159265358979323846, 1e-6);
    }
    CHECK(findRoots("x+", -1.0, 1.0, 64, &cok).empty() && !cok);
    CHECK(findRoots("x", 2.0, 2.0).empty());
    const std::vector<double> cross = intersections("x^2", "x", 0.0, 2.0);
    CHECK(cross.size() == 2);
    if (cross.size() == 2) {
        CHECK_NEAR(cross[0], 0.0, 1e-9);
        CHECK_NEAR(cross[1], 1.0, 1e-8);
    }
    CHECK(intersections("x", "x+1", -1.0, 1.0).empty());
    CHECK(intersections("x", "x", 2.0, 2.0).empty());
    CHECK(intersections("x+", "x", -1.0, 1.0).empty());

    const Viewport dview = {-2, 2, -5, 5};
    const std::vector<Point> dpts = sampleDerivative("x^2", dview, 5);
    CHECK(dpts.size() == 5);
    if (dpts.size() == 5) {
        CHECK_NEAR(dpts[0].x, -2.0, 1e-12);
        CHECK_NEAR(dpts[0].y, -4.0, 1e-4);
        CHECK_NEAR(dpts[2].y, 0.0, 1e-8);
        CHECK_NEAR(dpts[4].x, 2.0, 1e-12);
        CHECK_NEAR(dpts[4].y, 4.0, 1e-4);
    }
    CHECK(sampleDerivative("x+", dview, 5).empty());
    CHECK(sampleDerivative("x^2", dview, 0).empty());

    // ---- SVG export ----
    const Viewport sv = {-1, 1, -1, 1};
    const std::string svg = renderSvg(std::vector<std::vector<Point>>{{{-1, 1}, {0, 0}, {1, 1}}}, sv, 320, 240);
    CHECK(svg.find("<svg") != std::string::npos);
    CHECK(svg.find("<polyline") != std::string::npos);
    CHECK(svg.find("</svg>") != std::string::npos);
    CHECK(svg.find("x1=") != std::string::npos);
    CHECK(renderSvg(std::vector<std::vector<Point>>{{{-1, 1}}}, sv, 50, 50).empty());
    CHECK(renderSvg(std::vector<std::vector<Point>>{}, sv, 320, 240).empty());
    const Viewport badView = {0, 0, -1, 1};
    CHECK(renderSvg(std::vector<std::vector<Point>>{{{-1, 1}}}, badView, 320, 240).empty());
    // NaN breaks the polyline into separate segments
    const std::string svgBreak = renderSvg(std::vector<std::vector<Point>>{{{-1, 0}, {-0.5, 0}, {0, std::nan("")}, {0.5, 0}, {1, 0}}}, sv, 200, 150);
    size_t segments = 0;
    for (size_t pos = 0; (pos = svgBreak.find("<polyline", pos)) != std::string::npos; ++pos)
        ++segments;
    CHECK(segments == 2);
    Curve c1;
    c1.ok = true;
    c1.points = sampleFunction("x^2", sv, 16);
    const std::string svgCurve = renderSvg(std::vector<Curve>{c1}, sv, 320, 240, false);
    CHECK(svgCurve.find("<polyline") != std::string::npos);
    CHECK(svgCurve.find("stroke=\"#e0e0e0\"") == std::string::npos);  // grid disabled

    if (g_fail == 0) {
        std::cout << "plotting: all checks passed\n";
        return 0;
    }
    std::cerr << "plotting: " << g_fail << " check(s) failed\n";
    return 1;
}
