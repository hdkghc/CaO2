/** @file src/main.cpp
 *  @brief GTK calculator simulator front-end (CAS, plotting, circuit, stats,
 *         distributions, digital logic)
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

#include <gtk/gtk.h>

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <string>
#include <vector>

#include "backend.hpp"
#include "cao2/plotting/plotting.hpp"

using cao2::gui::describeDistribution;
using cao2::gui::describeGate;
using cao2::gui::describeStats;
using cao2::gui::evalCas;
using cao2::gui::minimizeDigital;
using cao2::gui::parseNumbers;
using cao2::gui::runCircuit;

namespace {

const char* kExampleNetlist =
    "* RC 低通示例：V1 阶跃经 R1 给 C1 充电\n"
    "V1 in 0 PULSE(0 5 0 1u 1u 10m 20m)\n"
    "R1 in out 1k\n"
    "C1 out 0 1u\n"
    ".op\n"
    ".tran 0.2m 2m\n"
    ".end\n";

struct PlotState {
    std::string expr;
    bool showDerivative = false;
    bool autoY = true;
    bool hasCurve = false;
    cao2::plotting::Viewport vp;
    std::vector<cao2::plotting::Point> points;
    std::vector<cao2::plotting::Point> derivPoints;
};
PlotState g_plot;

// ---- small widget helpers ----

GtkWidget* makeTextArea(bool editable, const char* initial = "") {
    GtkWidget* view = gtk_text_view_new();
    gtk_text_view_set_monospace(GTK_TEXT_VIEW(view), TRUE);
    gtk_text_view_set_editable(GTK_TEXT_VIEW(view), editable ? TRUE : FALSE);
    gtk_text_view_set_wrap_mode(GTK_TEXT_VIEW(view), GTK_WRAP_WORD_CHAR);
    gtk_text_view_set_left_margin(GTK_TEXT_VIEW(view), 6);
    gtk_text_view_set_right_margin(GTK_TEXT_VIEW(view), 6);
    gtk_text_view_set_top_margin(GTK_TEXT_VIEW(view), 6);
    gtk_text_view_set_bottom_margin(GTK_TEXT_VIEW(view), 6);
    if (initial && *initial) {
        gtk_text_buffer_set_text(gtk_text_view_get_buffer(GTK_TEXT_VIEW(view)), initial, -1);
    }
    GtkWidget* scroll = gtk_scrolled_window_new(nullptr, nullptr);
    gtk_scrolled_window_set_policy(GTK_SCROLLED_WINDOW(scroll), GTK_POLICY_AUTOMATIC,
                                   GTK_POLICY_AUTOMATIC);
    gtk_container_add(GTK_CONTAINER(scroll), view);
    gtk_widget_set_hexpand(scroll, TRUE);
    gtk_widget_set_vexpand(scroll, TRUE);
    return scroll;
}

GtkWidget* textViewOf(GtkWidget* scroll) {
    return gtk_bin_get_child(GTK_BIN(scroll));
}

void setText(GtkWidget* scroll, const std::string& text) {
    GtkTextBuffer* buf = gtk_text_view_get_buffer(GTK_TEXT_VIEW(textViewOf(scroll)));
    gtk_text_buffer_set_text(buf, text.c_str(), -1);
}

std::string getText(GtkWidget* scroll) {
    GtkTextBuffer* buf = gtk_text_view_get_buffer(GTK_TEXT_VIEW(textViewOf(scroll)));
    GtkTextIter start, end;
    gtk_text_buffer_get_bounds(buf, &start, &end);
    gchar* raw = gtk_text_buffer_get_text(buf, &start, &end, FALSE);
    std::string out = raw ? raw : "";
    g_free(raw);
    return out;
}

void appendLine(GtkWidget* scroll, const std::string& text) {
    GtkTextBuffer* buf = gtk_text_view_get_buffer(GTK_TEXT_VIEW(textViewOf(scroll)));
    GtkTextIter end;
    gtk_text_buffer_get_end_iter(buf, &end);
    gtk_text_buffer_insert(buf, &end, text.c_str(), -1);
}

GtkWidget* makeEntry(const char* initial) {
    GtkWidget* e = gtk_entry_new();
    gtk_entry_set_text(GTK_ENTRY(e), initial);
    gtk_widget_set_hexpand(e, TRUE);
    return e;
}

GtkWidget* row(std::initializer_list<GtkWidget*> widgets) {
    GtkWidget* box = gtk_box_new(GTK_ORIENTATION_HORIZONTAL, 6);
    for (GtkWidget* w : widgets) gtk_box_pack_start(GTK_BOX(box), w, FALSE, FALSE, 0);
    return box;
}

void addPage(GtkWidget* nb, GtkWidget* page, const char* title) {
    gtk_notebook_append_page(GTK_NOTEBOOK(nb), page, gtk_label_new(title));
}

GtkWidget* makePage() {
    GtkWidget* box = gtk_box_new(GTK_ORIENTATION_VERTICAL, 6);
    gtk_widget_set_margin_start(box, 10);
    gtk_widget_set_margin_end(box, 10);
    gtk_widget_set_margin_top(box, 10);
    gtk_widget_set_margin_bottom(box, 10);
    return box;
}

// ---- CAS tab ----

GtkWidget* g_casEntry = nullptr;
GtkWidget* g_casOutput = nullptr;

void onCasEvaluate(GtkWidget* /*w*/, gpointer /*data*/) {
    std::string in = gtk_entry_get_text(GTK_ENTRY(g_casEntry));
    if (in.find_first_not_of(" \t\r\n") == std::string::npos) return;
    appendLine(g_casOutput, "> " + in + "\n" + evalCas(in) + "\n\n");
    gtk_entry_set_text(GTK_ENTRY(g_casEntry), "");
}

// ---- Plot tab ----

GtkWidget* g_plotExpr = nullptr;
GtkWidget* g_plotXmin = nullptr;
GtkWidget* g_plotXmax = nullptr;
GtkWidget* g_plotYmin = nullptr;
GtkWidget* g_plotYmax = nullptr;
GtkWidget* g_plotDeriv = nullptr;
GtkWidget* g_plotAutoY = nullptr;
GtkWidget* g_plotArea = nullptr;
GtkWidget* g_plotStatus = nullptr;

bool readDouble(GtkWidget* entry, double& out) {
    const char* s = gtk_entry_get_text(GTK_ENTRY(entry));
    char* end = nullptr;
    out = std::strtod(s, &end);
    return end != s && *end == '\0' && std::isfinite(out);
}

gboolean onPlotDraw(GtkWidget* widget, cairo_t* cr, gpointer /*data*/) {
    const int width = gtk_widget_get_allocated_width(widget);
    const int height = gtk_widget_get_allocated_height(widget);
    cairo_set_source_rgb(cr, 1.0, 1.0, 1.0);
    cairo_paint(cr);
    if (!g_plot.hasCurve || g_plot.points.empty()) return FALSE;
    const double left = 52, right = 14, top = 12, bottom = 28;
    const double pw = width - left - right, ph = height - top - bottom;
    if (pw <= 10 || ph <= 10) return FALSE;
    auto px = [&](double x) {
        return left + (x - g_plot.vp.xmin) / (g_plot.vp.xmax - g_plot.vp.xmin) * pw;
    };
    auto py = [&](double y) {
        return top + (g_plot.vp.ymax - y) / (g_plot.vp.ymax - g_plot.vp.ymin) * ph;
    };
    cairo_set_line_width(cr, 1.0);
    cairo_set_source_rgb(cr, 0.88, 0.88, 0.88);
    const std::vector<double> xt = cao2::plotting::ticks(g_plot.vp.xmin, g_plot.vp.xmax, 6);
    const std::vector<double> yt = cao2::plotting::ticks(g_plot.vp.ymin, g_plot.vp.ymax, 5);
    for (double x : xt) {
        cairo_move_to(cr, px(x), top);
        cairo_line_to(cr, px(x), top + ph);
    }
    for (double y : yt) {
        cairo_move_to(cr, left, py(y));
        cairo_line_to(cr, left + pw, py(y));
    }
    cairo_stroke(cr);
    cairo_set_source_rgb(cr, 0.55, 0.55, 0.55);
    if (g_plot.vp.ymin < 0 && g_plot.vp.ymax > 0) {
        cairo_move_to(cr, left, py(0));
        cairo_line_to(cr, left + pw, py(0));
    }
    if (g_plot.vp.xmin < 0 && g_plot.vp.xmax > 0) {
        cairo_move_to(cr, px(0), top);
        cairo_line_to(cr, px(0), top + ph);
    }
    cairo_stroke(cr);
    cairo_set_source_rgb(cr, 0.25, 0.25, 0.25);
    cairo_set_font_size(cr, 11.0);
    for (double x : xt) {
        char buf[32];
        std::snprintf(buf, sizeof(buf), "%.4g", x);
        cairo_move_to(cr, px(x) - 12, top + ph + 16);
        cairo_show_text(cr, buf);
    }
    for (double y : yt) {
        char buf[32];
        std::snprintf(buf, sizeof(buf), "%.4g", y);
        cairo_move_to(cr, 4, py(y) + 4);
        cairo_show_text(cr, buf);
    }
    auto drawCurve = [&](const std::vector<cao2::plotting::Point>& pts, double r, double g,
                         double b) {
        cairo_set_source_rgb(cr, r, g, b);
        cairo_set_line_width(cr, 2.0);
        bool pen = false;
        for (const auto& p : pts) {
            if (!std::isfinite(p.x) || !std::isfinite(p.y)) {
                pen = false;
                continue;
            }
            const double cx = std::max(left, std::min(left + pw, px(p.x)));
            const double cy = std::max(top, std::min(top + ph, py(p.y)));
            if (!pen) {
                cairo_move_to(cr, cx, cy);
                pen = true;
            } else {
                cairo_line_to(cr, cx, cy);
            }
        }
        cairo_stroke(cr);
    };
    drawCurve(g_plot.points, 0.12, 0.47, 0.71);
    if (g_plot.showDerivative && !g_plot.derivPoints.empty()) {
        drawCurve(g_plot.derivPoints, 0.84, 0.15, 0.16);
    }
    cairo_set_source_rgb(cr, 0.2, 0.2, 0.2);
    cairo_set_line_width(cr, 1.0);
    cairo_rectangle(cr, left, top, pw, ph);
    cairo_stroke(cr);
    return FALSE;
}

void refreshPlot() {
    if (!g_plot.hasCurve || g_plot.points.empty()) return;
    if (g_plot.autoY) {
        cao2::plotting::Viewport vp = g_plot.vp;
        cao2::plotting::autoFitY(g_plot.points, vp, 0.08);
        g_plot.vp.ymin = vp.ymin;
        g_plot.vp.ymax = vp.ymax;
    }
    if (g_plot.showDerivative) {
        g_plot.derivPoints = cao2::plotting::sampleDerivative(g_plot.expr, g_plot.vp, 600);
    } else {
        g_plot.derivPoints.clear();
    }
    gtk_widget_queue_draw(g_plotArea);
}

void onPlotRun(GtkWidget* /*w*/, gpointer /*data*/) {
    std::string expr = gtk_entry_get_text(GTK_ENTRY(g_plotExpr));
    double xmin = -10, xmax = 10, ymin = -10, ymax = 10;
    if (expr.empty()) {
        gtk_label_set_text(GTK_LABEL(g_plotStatus), "请输入函数表达式，例如 sin(x)");
        return;
    }
    if (!readDouble(g_plotXmin, xmin) || !readDouble(g_plotXmax, xmax) ||
        !readDouble(g_plotYmin, ymin) || !readDouble(g_plotYmax, ymax) || !(xmax > xmin)) {
        gtk_label_set_text(GTK_LABEL(g_plotStatus), "视口参数无效");
        return;
    }
    cao2::plotting::Viewport vp{xmin, xmax, ymin, ymax};
    const std::vector<cao2::plotting::Point> pts =
        cao2::plotting::sampleFunction(expr, vp, 600);
    if (pts.empty()) {
        gtk_label_set_text(GTK_LABEL(g_plotStatus), "表达式无效或视口退化");
        return;
    }
    g_plot.expr = expr;
    g_plot.vp = vp;
    g_plot.points = pts;
    g_plot.hasCurve = true;
    g_plot.showDerivative = gtk_toggle_button_get_active(GTK_TOGGLE_BUTTON(g_plotDeriv)) != FALSE;
    g_plot.autoY = gtk_toggle_button_get_active(GTK_TOGGLE_BUTTON(g_plotAutoY)) != FALSE;
    refreshPlot();
    gtk_label_set_text(GTK_LABEL(g_plotStatus), ("已绘制: y = " + expr).c_str());
}

void onPlotExport(GtkWidget* parent, gpointer /*data*/) {
    if (!g_plot.hasCurve || g_plot.points.empty()) return;
    GtkWidget* dlg = gtk_file_chooser_dialog_new(
        "导出 SVG", GTK_WINDOW(gtk_widget_get_toplevel(parent)), GTK_FILE_CHOOSER_ACTION_SAVE,
        "_取消", GTK_RESPONSE_CANCEL, "_保存", GTK_RESPONSE_ACCEPT, nullptr);
    gtk_file_chooser_set_current_name(GTK_FILE_CHOOSER(dlg), "cao2-plot.svg");
    if (gtk_dialog_run(GTK_DIALOG(dlg)) == GTK_RESPONSE_ACCEPT) {
        char* path = gtk_file_chooser_get_filename(GTK_FILE_CHOOSER(dlg));
        std::vector<cao2::plotting::Curve> curves;
        cao2::plotting::Curve c;
        c.ok = true;
        c.points = g_plot.points;
        curves.push_back(c);
        if (g_plot.showDerivative && !g_plot.derivPoints.empty()) {
            cao2::plotting::Curve d;
            d.ok = true;
            d.points = g_plot.derivPoints;
            curves.push_back(d);
        }
        const std::string svg = cao2::plotting::renderSvg(curves, g_plot.vp, 800, 560);
        std::ofstream ofs(path);
        ofs << svg;
        ofs.close();
        gtk_label_set_text(GTK_LABEL(g_plotStatus), (std::string("已导出: ") + path).c_str());
        g_free(path);
    }
    gtk_widget_destroy(dlg);
}

// ---- Circuit tab ----

GtkWidget* g_circuitNetlist = nullptr;
GtkWidget* g_circuitOutput = nullptr;
GtkWidget* g_circuitExample = nullptr;

void onCircuitRun(GtkWidget* /*w*/, gpointer /*data*/) {
    setText(g_circuitOutput, runCircuit(getText(g_circuitNetlist)));
}

void onCircuitLoadExample(GtkWidget* /*w*/, gpointer /*data*/) {
    const int idx = gtk_combo_box_get_active(GTK_COMBO_BOX(g_circuitExample));
    const std::string text = cao2::gui::circuitExample(idx);
    if (!text.empty()) {
        setText(g_circuitNetlist, text);
        setText(g_circuitOutput, "");
    }
}

// ---- Statistics tab ----

GtkWidget* g_statsData = nullptr;
GtkWidget* g_statsOutput = nullptr;

void onStatsRun(GtkWidget* /*w*/, gpointer /*data*/) {
    setText(g_statsOutput, describeStats(gtk_entry_get_text(GTK_ENTRY(g_statsData))));
}

// ---- Distribution tab ----

GtkWidget* g_distFamily = nullptr;
GtkWidget* g_distParams = nullptr;
GtkWidget* g_distX = nullptr;
GtkWidget* g_distOutput = nullptr;

void onDistRun(GtkWidget* /*w*/, gpointer /*data*/) {
    gchar* famRaw = gtk_combo_box_text_get_active_text(GTK_COMBO_BOX_TEXT(g_distFamily));
    const std::string family = famRaw ? famRaw : "";
    g_free(famRaw);
    const std::string paramsText = gtk_entry_get_text(GTK_ENTRY(g_distParams));
    std::string err;
    const std::vector<double> params = parseNumbers(paramsText, &err);
    if (!err.empty()) {
        setText(g_distOutput, err);
        return;
    }
    double x = 0.0;
    if (!readDouble(g_distX, x)) {
        setText(g_distOutput, "x 无效");
        return;
    }
    setText(g_distOutput, describeDistribution(family, params, x));
}

// ---- Digital tab ----

GtkWidget* g_digGate = nullptr;
GtkWidget* g_digInputs = nullptr;
GtkWidget* g_digVars = nullptr;
GtkWidget* g_digMinterms = nullptr;
GtkWidget* g_digOutput = nullptr;

void onDigitalGate(GtkWidget* /*w*/, gpointer /*data*/) {
    const int n = gtk_spin_button_get_value_as_int(GTK_SPIN_BUTTON(g_digInputs));
    appendLine(g_digOutput, "真值表 [" + std::string(gtk_entry_get_text(GTK_ENTRY(g_digGate))) +
                                "]\n" +
                                describeGate(gtk_entry_get_text(GTK_ENTRY(g_digGate)), n));
}

void onDigitalMin(GtkWidget* /*w*/, gpointer /*data*/) {
    const int nVars = gtk_spin_button_get_value_as_int(GTK_SPIN_BUTTON(g_digVars));
    std::string err;
    const std::string raw = gtk_entry_get_text(GTK_ENTRY(g_digMinterms));
    std::string cleaned = raw;
    for (char& c : cleaned) {
        if (c == ',' || c == ';') c = ' ';
    }
    const std::vector<double> nums = parseNumbers(cleaned, &err);
    std::vector<unsigned> minterms;
    if (err.empty()) {
        for (double v : nums) {
            if (v < 0 || v != std::floor(v)) {
                err = "最小项必须是非负整数";
                break;
            }
            minterms.push_back(static_cast<unsigned>(v));
        }
    }
    const std::string out = err.empty() ? minimizeDigital(nVars, minterms) : err;
    appendLine(g_digOutput, "SOP (" + std::to_string(nVars) + " 变量): " + out + "\n");
}

// ---- headless self test ----

int runSelfTest() {
    int fail = 0;
    auto check = [&](bool cond, const char* what) {
        if (!cond) {
            std::fprintf(stderr, "selftest FAIL: %s\n", what);
            ++fail;
        }
    };
    check(evalCas("diff(x^3,x)") == "3*x^2", "cas diff");
    check(evalCas("solve(x^2-5*x+6=0,x)").find("3") != std::string::npos, "cas solve");
    check(evalCas("x+").rfind("ERR", 0) == 0, "cas error");
    const std::string op = runCircuit("V1 in 0 DC 10\nR1 in out 1k\nR2 out 0 1k\n.op\n.end\n");
    check(op.find("V(out) = 5") != std::string::npos, "circuit op");
    check(runCircuit("R1 a 0\n").find("解析错误") != std::string::npos, "circuit parse error");
    check(describeStats("1 2 3 4").find("均值 = 2.5") != std::string::npos, "stats mean");
    check(describeStats("x").find("无法解析") != std::string::npos, "stats error");
    check(describeDistribution("normal", {0, 1}, 0).find("F(0) = 0.5") != std::string::npos,
          "distribution normal");
    check(describeDistribution("nope", {}, 1).find("无效") != std::string::npos,
          "distribution error");
    check(minimizeDigital(2, {2, 3}) == "A", "digital qm");
    check(describeGate("xor", 2).find("0 0 | 0") != std::string::npos, "digital gate");
    check(describeGate("bad", 2).find("未知") != std::string::npos, "digital gate error");
    check(cao2::gui::circuitExampleNames().size() == 9, "circuit examples");
    check(cao2::gui::circuitExample(0).find("R1") != std::string::npos, "circuit example text");
    check(cao2::gui::circuitExample(99).empty(), "circuit example bounds");
    check(!cao2::plotting::sampleFunction("sin(x)", {-3.14, 3.14, -1, 1}, 32).empty(),
          "plotting sample");
    return fail == 0 ? 0 : 1;
}

} // namespace

int main(int argc, char* argv[]) {
    for (int i = 1; i < argc; ++i) {
        if (std::strcmp(argv[i], "--selftest") == 0) return runSelfTest();
    }
    gtk_init(&argc, &argv);

    GtkWidget* window = gtk_window_new(GTK_WINDOW_TOPLEVEL);
    gtk_window_set_title(GTK_WINDOW(window), "CaO2 Simulator (GTK)");
    gtk_window_set_default_size(GTK_WINDOW(window), 920, 680);
    g_signal_connect(window, "destroy", G_CALLBACK(gtk_main_quit), nullptr);

    GtkWidget* nb = gtk_notebook_new();
    gtk_container_add(GTK_CONTAINER(window), nb);

    // ---- CAS ----
    {
        GtkWidget* page = makePage();
        g_casEntry = makeEntry("diff(x^3,x)");
        GtkWidget* btn = gtk_button_new_with_label("求值");
        g_signal_connect(g_casEntry, "activate", G_CALLBACK(onCasEvaluate), nullptr);
        g_signal_connect(btn, "clicked", G_CALLBACK(onCasEvaluate), nullptr);
        gtk_box_pack_start(GTK_BOX(page), row({g_casEntry, btn}), FALSE, FALSE, 0);
        GtkWidget* hint = gtk_label_new(
            "示例: diff(x^3,x)  integrate(sin(x),x)  solve(x^2-5*x+6=0,x)  "
            "limit(sin(x)/x,x,0)  factor(x^4-1)  taylor(sin(x),x,0,5)");
        gtk_label_set_xalign(GTK_LABEL(hint), 0.0f);
        gtk_box_pack_start(GTK_BOX(page), hint, FALSE, FALSE, 0);
        g_casOutput = makeTextArea(FALSE, "");
        gtk_box_pack_start(GTK_BOX(page), g_casOutput, TRUE, TRUE, 0);
        addPage(nb, page, "计算器");
    }
    // ---- Plot ----
    {
        GtkWidget* page = makePage();
        g_plotExpr = makeEntry("sin(x)/x");
        g_plotXmin = makeEntry("-10");
        g_plotXmax = makeEntry("10");
        g_plotYmin = makeEntry("-2");
        g_plotYmax = makeEntry("2");
        gtk_box_pack_start(GTK_BOX(page),
                           row({gtk_label_new("y="), g_plotExpr, gtk_label_new("x:"), g_plotXmin,
                                g_plotXmax, gtk_label_new("y:"), g_plotYmin, g_plotYmax}),
                           FALSE, FALSE, 0);
        g_plotDeriv = gtk_check_button_new_with_label("显示导数");
        g_plotAutoY = gtk_check_button_new_with_label("自动 y 轴");
        gtk_toggle_button_set_active(GTK_TOGGLE_BUTTON(g_plotAutoY), TRUE);
        GtkWidget* run = gtk_button_new_with_label("绘图");
        GtkWidget* exp = gtk_button_new_with_label("导出 SVG");
        g_signal_connect(run, "clicked", G_CALLBACK(onPlotRun), nullptr);
        g_signal_connect(exp, "clicked", G_CALLBACK(onPlotExport), nullptr);
        gtk_box_pack_start(GTK_BOX(page), row({g_plotDeriv, g_plotAutoY, run, exp}), FALSE, FALSE,
                           0);
        g_plotStatus = gtk_label_new("输入函数后点击“绘图”");
        gtk_label_set_xalign(GTK_LABEL(g_plotStatus), 0.0f);
        gtk_box_pack_start(GTK_BOX(page), g_plotStatus, FALSE, FALSE, 0);
        g_plotArea = gtk_drawing_area_new();
        gtk_widget_set_hexpand(g_plotArea, TRUE);
        gtk_widget_set_vexpand(g_plotArea, TRUE);
        gtk_widget_set_size_request(g_plotArea, 400, 320);
        g_signal_connect(g_plotArea, "draw", G_CALLBACK(onPlotDraw), nullptr);
        gtk_box_pack_start(GTK_BOX(page), g_plotArea, TRUE, TRUE, 0);
        addPage(nb, page, "绘图");
    }
    // ---- Circuit ----
    {
        GtkWidget* page = makePage();
        GtkWidget* netlist = makeTextArea(TRUE, kExampleNetlist);
        GtkWidget* run = gtk_button_new_with_label("运行网表");
        g_signal_connect(run, "clicked", G_CALLBACK(onCircuitRun), nullptr);
        GtkWidget* examples = gtk_combo_box_text_new();
        for (const std::string& name : cao2::gui::circuitExampleNames()) {
            gtk_combo_box_text_append_text(GTK_COMBO_BOX_TEXT(examples), name.c_str());
        }
        gtk_combo_box_set_active(GTK_COMBO_BOX(examples), 0);
        GtkWidget* loadBtn = gtk_button_new_with_label("载入示例");
        g_signal_connect(loadBtn, "clicked", G_CALLBACK(onCircuitLoadExample), nullptr);
        g_circuitExample = examples;
        gtk_box_pack_start(GTK_BOX(page), row({examples, loadBtn, run}), FALSE, FALSE, 0);
        GtkWidget* paned = gtk_paned_new(GTK_ORIENTATION_VERTICAL);
        gtk_paned_pack1(GTK_PANED(paned), netlist, TRUE, TRUE);
        g_circuitOutput = makeTextArea(FALSE, "");
        gtk_paned_pack2(GTK_PANED(paned), g_circuitOutput, TRUE, TRUE);
        gtk_box_pack_start(GTK_BOX(page), paned, TRUE, TRUE, 0);
        g_circuitNetlist = netlist;
        addPage(nb, page, "电路 SPICE");
    }
    // ---- Statistics ----
    {
        GtkWidget* page = makePage();
        g_statsData = makeEntry("1 2 3 4 5 6 7 8 9 10");
        GtkWidget* run = gtk_button_new_with_label("统计");
        g_signal_connect(g_statsData, "activate", G_CALLBACK(onStatsRun), nullptr);
        g_signal_connect(run, "clicked", G_CALLBACK(onStatsRun), nullptr);
        gtk_box_pack_start(GTK_BOX(page), row({gtk_label_new("数据:"), g_statsData, run}), FALSE,
                           FALSE, 0);
        g_statsOutput = makeTextArea(FALSE, "");
        gtk_box_pack_start(GTK_BOX(page), g_statsOutput, TRUE, TRUE, 0);
        addPage(nb, page, "统计");
    }
    // ---- Distribution ----
    {
        GtkWidget* page = makePage();
        g_distFamily = gtk_combo_box_text_new();
        const char* families[] = {
            "normal",      "uniform",     "exponential",  "binomial",       "poisson",
            "geometric",   "negativebinomial", "hypergeometric", "gamma",   "chisquare",
            "studentt",    "f",           "lognormal",    "logistic",       "beta",
            "weibull",     "cauchy",      "laplace",      "rayleigh",       "triangular",
            "bernoulli",   "discreteuniform"};
        for (const char* f : families) {
            gtk_combo_box_text_append_text(GTK_COMBO_BOX_TEXT(g_distFamily), f);
        }
        gtk_combo_box_set_active(GTK_COMBO_BOX(g_distFamily), 0);
        g_distParams = makeEntry("0 1");
        g_distX = makeEntry("1.96");
        GtkWidget* run = gtk_button_new_with_label("计算");
        g_signal_connect(run, "clicked", G_CALLBACK(onDistRun), nullptr);
        gtk_box_pack_start(GTK_BOX(page),
                           row({gtk_label_new("分布:"), g_distFamily, gtk_label_new("参数:"),
                                g_distParams, gtk_label_new("x/p:"), g_distX, run}),
                           FALSE, FALSE, 0);
        g_distOutput = makeTextArea(FALSE, "");
        gtk_box_pack_start(GTK_BOX(page), g_distOutput, TRUE, TRUE, 0);
        addPage(nb, page, "概率分布");
    }
    // ---- Digital ----
    {
        GtkWidget* page = makePage();
        g_digGate = makeEntry("xor");
        g_digInputs = gtk_spin_button_new_with_range(1, 8, 1);
        gtk_spin_button_set_value(GTK_SPIN_BUTTON(g_digInputs), 2);
        GtkWidget* gateBtn = gtk_button_new_with_label("真值表");
        g_signal_connect(gateBtn, "clicked", G_CALLBACK(onDigitalGate), nullptr);
        gtk_box_pack_start(GTK_BOX(page),
                           row({gtk_label_new("门类型:"), g_digGate, gtk_label_new("输入数:"),
                                g_digInputs, gateBtn}),
                           FALSE, FALSE, 0);
        g_digVars = gtk_spin_button_new_with_range(1, 8, 1);
        gtk_spin_button_set_value(GTK_SPIN_BUTTON(g_digVars), 3);
        g_digMinterms = makeEntry("1 3 5 7");
        GtkWidget* minBtn = gtk_button_new_with_label("最小化 SOP");
        g_signal_connect(minBtn, "clicked", G_CALLBACK(onDigitalMin), nullptr);
        gtk_box_pack_start(GTK_BOX(page),
                           row({gtk_label_new("变量数:"), g_digVars, gtk_label_new("最小项:"),
                                g_digMinterms, minBtn}),
                           FALSE, FALSE, 0);
        g_digOutput = makeTextArea(FALSE, "");
        gtk_box_pack_start(GTK_BOX(page), g_digOutput, TRUE, TRUE, 0);
        addPage(nb, page, "数字逻辑");
    }

    gtk_widget_show_all(window);
    gtk_main();
    return 0;
}
