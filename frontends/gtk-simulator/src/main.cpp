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
#include <array>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <memory>
#include <string>
#include <vector>

#include "backend.hpp"
#include "cao2/circuit/spice.hpp"
#include "cao2/plotting/plotting.hpp"
#include "digital_schematic.hpp"
#include "digital_view.hpp"
#include "schematic.hpp"
#include "schematic_view.hpp"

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
GtkWidget* g_circuitStatus = nullptr;
GtkWidget* g_circuitCanvas = nullptr;
GtkWidget* g_circuitChannel = nullptr;
GtkWidget* g_circuitSpeed = nullptr;
GtkWidget* g_circuitTunable = nullptr;
GtkWidget* g_circuitTunableValue = nullptr;

cao2::gui::CircuitLive* g_live = nullptr;
guint g_liveTimer = 0;
gint64 g_liveLastUs = 0;
std::string g_liveMessage;

// interactive circuit-diagram page (shares this file's capture scripting)
constexpr int kSchematicTab = 3;
std::unique_ptr<cao2::gui::SchematicPage> g_schematicPage;
constexpr int kDigitalTab = 4;
std::unique_ptr<cao2::gui::DigitalPage> g_digitalPage;

void stopLiveTimer() {
    if (g_liveTimer != 0) {
        g_source_remove(g_liveTimer);
        g_liveTimer = 0;
    }
}

void onCircuitRun(GtkWidget* /*w*/, gpointer /*data*/) {
    setText(g_circuitOutput, runCircuit(getText(g_circuitNetlist)));
}

void onCircuitLoadExample(GtkWidget* /*w*/, gpointer /*data*/) {
    stopLiveTimer();
    const int idx = gtk_combo_box_get_active(GTK_COMBO_BOX(g_circuitExample));
    const std::string text = cao2::gui::circuitExample(idx);
    if (!text.empty()) {
        setText(g_circuitNetlist, text);
        setText(g_circuitOutput, "");
    }
}

double liveSpeedFactor() {
    const int idx = gtk_combo_box_get_active(GTK_COMBO_BOX(g_circuitSpeed));
    // circuit time per wall-clock second; millisecond-scale circuits need slow
    // motion (0.001x = 1 ms of circuit time per second) to be watchable
    static const double kFactors[] = {0.001, 0.01, 0.1, 1.0, 10.0, 100.0, 1000.0};
    if (idx < 0 || idx >= static_cast<int>(sizeof(kFactors) / sizeof(kFactors[0]))) return 0.001;
    return kFactors[idx];
}

void rebuildChannelCombo() {
    if (!g_circuitChannel || !g_live) return;
    const int prev = gtk_combo_box_get_active(GTK_COMBO_BOX(g_circuitChannel));
    GtkComboBoxText* combo = GTK_COMBO_BOX_TEXT(g_circuitChannel);
    gtk_combo_box_text_remove_all(combo);
    const int n = g_live->loaded() ? g_live->channelCount() : 0;
    for (int i = 0; i < n; ++i) {
        gtk_combo_box_text_append_text(combo, g_live->channelName(i).c_str());
    }
    if (n > 0) gtk_combo_box_set_active(GTK_COMBO_BOX(g_circuitChannel),
                                        (prev >= 0 && prev < n) ? prev : 0);
}

std::string formatValue(double v) {
    char buf[40];
    std::snprintf(buf, sizeof(buf), "%.6g", v);
    return std::string(buf);
}

void syncTunableEntry() {
    if (!g_live || !g_circuitTunable || !g_circuitTunableValue) return;
    const int i = gtk_combo_box_get_active(GTK_COMBO_BOX(g_circuitTunable));
    if (!g_live->loaded() || i < 0 || i >= g_live->tunableCount()) {
        gtk_entry_set_text(GTK_ENTRY(g_circuitTunableValue), "");
        return;
    }
    gtk_entry_set_text(GTK_ENTRY(g_circuitTunableValue),
                       formatValue(g_live->tunableValue(i)).c_str());
}

void rebuildTunableCombo() {
    if (!g_live || !g_circuitTunable) return;
    GtkComboBoxText* combo = GTK_COMBO_BOX_TEXT(g_circuitTunable);
    gtk_combo_box_text_remove_all(combo);
    const int n = g_live->loaded() ? g_live->tunableCount() : 0;
    for (int i = 0; i < n; ++i) {
        gtk_combo_box_text_append_text(combo, g_live->tunableLabel(i).c_str());
    }
    if (n > 0) gtk_combo_box_set_active(GTK_COMBO_BOX(g_circuitTunable), 0);
    syncTunableEntry();
}

void updateLiveStatus() {
    if (!g_circuitStatus || !g_live) return;
    std::string s = g_live->status();
    const int ch = gtk_combo_box_get_active(GTK_COMBO_BOX(g_circuitChannel));
    if (g_live->loaded() && ch >= 0) {
        const std::string sum = g_live->channelSummary(ch);
        if (!sum.empty()) s += "    " + sum;
    }
    if (g_live->loaded() && !g_live->finished() && !g_live->failed() && g_liveTimer == 0 &&
        g_live->stepCount() > 0) {
        s += "  [已暂停]";
    }
    const int markerCount = static_cast<int>(g_live->markers().size());
    if (markerCount > 0) s += "  [已调参 " + std::to_string(markerCount) + " 次]";
    if (!g_liveMessage.empty()) s += "    " + g_liveMessage;
    gtk_label_set_text(GTK_LABEL(g_circuitStatus), s.c_str());
}

gboolean onLiveTick(gpointer /*data*/) {
    gint64 now = g_get_monotonic_time();
    double elapsed = static_cast<double>(now - g_liveLastUs) / 1e6;
    g_liveLastUs = now;
    if (elapsed < 0.0) elapsed = 0.0;
    if (elapsed > 0.25) elapsed = 0.25;  // ignore long stalls (debugger, window drag)
    g_live->advanceRealtime(elapsed, liveSpeedFactor(), 4000);
    updateLiveStatus();
    if (g_circuitCanvas) gtk_widget_queue_draw(g_circuitCanvas);
    if (g_live->finished() || g_live->failed()) {
        g_liveTimer = 0;
        return G_SOURCE_REMOVE;
    }
    return G_SOURCE_CONTINUE;
}

void onLiveRun(GtkWidget* /*w*/, gpointer /*data*/) {
    stopLiveTimer();
    g_liveMessage.clear();
    if (!g_live->load(getText(g_circuitNetlist))) {
        rebuildChannelCombo();
        rebuildTunableCombo();
        updateLiveStatus();
        if (g_circuitCanvas) gtk_widget_queue_draw(g_circuitCanvas);
        return;
    }
    setText(g_circuitOutput, "");
    rebuildChannelCombo();
    rebuildTunableCombo();
    updateLiveStatus();
    if (g_circuitCanvas) gtk_widget_queue_draw(g_circuitCanvas);
    g_liveLastUs = g_get_monotonic_time();
    g_liveTimer = g_timeout_add(33, onLiveTick, nullptr);
}

void onLivePause(GtkWidget* /*w*/, gpointer /*data*/) {
    stopLiveTimer();
    updateLiveStatus();
    if (g_circuitCanvas) gtk_widget_queue_draw(g_circuitCanvas);
}

void onLiveResume(GtkWidget* /*w*/, gpointer /*data*/) {
    if (!g_live->loaded()) {
        onLiveRun(nullptr, nullptr);
        return;
    }
    if (g_liveTimer != 0 || g_live->finished() || g_live->failed()) {
        updateLiveStatus();
        return;
    }
    g_liveLastUs = g_get_monotonic_time();
    g_liveTimer = g_timeout_add(33, onLiveTick, nullptr);
    updateLiveStatus();
}

void onLiveStep(GtkWidget* /*w*/, gpointer /*data*/) {
    stopLiveTimer();
    g_liveMessage.clear();
    if (!g_live->loaded()) {
        if (!g_live->load(getText(g_circuitNetlist))) {
            rebuildChannelCombo();
            rebuildTunableCombo();
            updateLiveStatus();
            if (g_circuitCanvas) gtk_widget_queue_draw(g_circuitCanvas);
            return;
        }
        rebuildChannelCombo();
        rebuildTunableCombo();
    }
    g_live->step();
    updateLiveStatus();
    if (g_circuitCanvas) gtk_widget_queue_draw(g_circuitCanvas);
}

void onLiveReset(GtkWidget* /*w*/, gpointer /*data*/) {
    stopLiveTimer();
    g_liveMessage.clear();
    if (g_live->loaded()) g_live->reset();
    syncTunableEntry();
    updateLiveStatus();
    if (g_circuitCanvas) gtk_widget_queue_draw(g_circuitCanvas);
}

void onTunableChanged(GtkWidget* /*w*/, gpointer /*data*/) { syncTunableEntry(); }

void onApplyTunable(GtkWidget* /*w*/, gpointer /*data*/) {
    if (!g_live || !g_live->loaded()) {
        g_liveMessage = "请先点击“实时运行”载入网表";
        updateLiveStatus();
        return;
    }
    if (g_live->finished() || g_live->failed()) {
        g_liveMessage = "仿真已结束，请先“重置”再调参";
        updateLiveStatus();
        return;
    }
    const int i = gtk_combo_box_get_active(GTK_COMBO_BOX(g_circuitTunable));
    double v = 0.0;
    if (i < 0 || !readDouble(g_circuitTunableValue, v)) {
        g_liveMessage = "调参被拒绝：请输入有效数值";
        updateLiveStatus();
        return;
    }
    if (!g_live->setTunableValue(i, v)) {
        g_liveMessage = "调参被拒绝：R/C/L 必须 > 0，源值须为有限数";
        updateLiveStatus();
        return;
    }
    g_liveMessage = "已改 " + g_live->tunableLabel(i) + " = " + formatValue(v) + "（作用于后续步）";
    syncTunableEntry();
    updateLiveStatus();
    if (g_circuitCanvas) gtk_widget_queue_draw(g_circuitCanvas);
}

void onLiveChannelChanged(GtkWidget* /*w*/, gpointer /*data*/) {
    updateLiveStatus();
    if (g_circuitCanvas) gtk_widget_queue_draw(g_circuitCanvas);
}

gboolean onCircuitDraw(GtkWidget* widget, cairo_t* cr, gpointer /*data*/) {
    const int width = gtk_widget_get_allocated_width(widget);
    const int height = gtk_widget_get_allocated_height(widget);
    cairo_set_source_rgb(cr, 1.0, 1.0, 1.0);
    cairo_paint(cr);
    cairo_set_font_size(cr, 12.0);
    if (!g_live || !g_live->loaded() || g_live->channelCount() <= 0) {
        cairo_set_source_rgb(cr, 0.5, 0.5, 0.5);
        const char* hint = (g_live && !g_live->error().empty())
                               ? g_live->error().c_str()
                               : "输入带 .tran step stop 的网表，点击“实时运行”开始动态模拟";
        cairo_move_to(cr, 12, height / 2.0);
        cairo_show_text(cr, hint);
        return FALSE;
    }
    const int ch = gtk_combo_box_get_active(GTK_COMBO_BOX(g_circuitChannel));
    const std::vector<double>& trace = g_live->channelTrace(ch);
    const std::vector<double>& times = g_live->timeTrace();
    if (ch < 0 || trace.size() < 2) {
        cairo_set_source_rgb(cr, 0.5, 0.5, 0.5);
        cairo_move_to(cr, 12, height / 2.0);
        cairo_show_text(cr, "t = 0，等待步进…");
        return FALSE;
    }
    const double left = 64.0, right = 16.0, top = 14.0, bottom = 30.0;
    const double pw = width - left - right, ph = height - top - bottom;
    if (pw <= 10.0 || ph <= 10.0) return FALSE;

    double xmin = 0.0;
    double xmax = g_live->stopTime();
    if (!(xmax > xmin)) xmax = times.back();
    if (!(xmax > xmin)) xmax = 1.0;
    double ymin = trace[0], ymax = trace[0];
    for (double v : trace) {
        ymin = std::min(ymin, v);
        ymax = std::max(ymax, v);
    }
    double span = ymax - ymin;
    if (!(span > 0.0)) span = std::max(1.0, std::fabs(ymax) * 0.1);
    ymin -= span * 0.08;
    ymax += span * 0.08;

    auto px = [&](double t) { return left + (t - xmin) / (xmax - xmin) * pw; };
    auto py = [&](double v) { return top + (ymax - v) / (ymax - ymin) * ph; };

    // grid
    cairo_set_line_width(cr, 1.0);
    cairo_set_source_rgb(cr, 0.88, 0.88, 0.88);
    const std::vector<double> xt = cao2::plotting::ticks(xmin, xmax, 6);
    const std::vector<double> yt = cao2::plotting::ticks(ymin, ymax, 5);
    for (double t : xt) {
        cairo_move_to(cr, px(t), top);
        cairo_line_to(cr, px(t), top + ph);
    }
    for (double v : yt) {
        cairo_move_to(cr, left, py(v));
        cairo_line_to(cr, left + pw, py(v));
    }
    cairo_stroke(cr);
    cairo_set_source_rgb(cr, 0.25, 0.25, 0.25);
    cairo_set_font_size(cr, 10.0);
    for (double t : xt) {
        char buf[32];
        std::snprintf(buf, sizeof(buf), "%.4g", t);
        cairo_text_extents_t te;
        cairo_text_extents(cr, buf, &te);
        double lx = px(t) - te.width / 2.0;
        if (lx + te.width > left + pw) lx = left + pw - te.width;
        if (lx < left) lx = left;
        cairo_move_to(cr, lx, top + ph + 14);
        cairo_show_text(cr, buf);
    }
    for (double v : yt) {
        char buf[32];
        std::snprintf(buf, sizeof(buf), "%.4g", v);
        cairo_move_to(cr, 4, py(v) + 3);
        cairo_show_text(cr, buf);
    }
    cairo_set_font_size(cr, 11.0);
    cairo_move_to(cr, left + 4, top + 12);
    cairo_show_text(cr, g_live->channelName(ch).c_str());

    // trace (polyline for short runs, per-column min/max envelope for long ones)
    cairo_set_source_rgb(cr, 0.10, 0.45, 0.85);
    cairo_set_line_width(cr, 1.6);
    if (trace.size() <= 4000) {
        cairo_move_to(cr, px(times[0]), py(trace[0]));
        for (std::size_t k = 1; k < trace.size(); ++k) {
            cairo_line_to(cr, px(times[k]), py(trace[k]));
        }
    } else {
        const int cols = static_cast<int>(std::ceil(pw));
        struct Bucket {
            bool has = false;
            double lo = 0.0;
            double hi = 0.0;
        };
        std::vector<Bucket> buckets(static_cast<std::size_t>(cols) + 1);
        for (std::size_t k = 0; k < trace.size(); ++k) {
            const double frac = (times[k] - xmin) / (xmax - xmin);
            int c = static_cast<int>(std::floor(frac * cols));
            if (c < 0) c = 0;
            if (c > cols) c = cols;
            Bucket& b = buckets[static_cast<std::size_t>(c)];
            if (!b.has) {
                b.has = true;
                b.lo = b.hi = trace[k];
            } else {
                b.lo = std::min(b.lo, trace[k]);
                b.hi = std::max(b.hi, trace[k]);
            }
        }
        bool started = false;
        for (int c = 0; c <= cols; ++c) {
            const Bucket& b = buckets[static_cast<std::size_t>(c)];
            if (!b.has) continue;
            const double x = left + static_cast<double>(c) / cols * pw;
            if (!started) {
                cairo_move_to(cr, x, py(b.hi));
                started = true;
            } else {
                cairo_line_to(cr, x, py(b.hi));
            }
            cairo_line_to(cr, x, py(b.lo));
        }
    }
    cairo_stroke(cr);

    // parameter-change markers: dashed amber vertical lines at tuning times
    const std::vector<double> marks = g_live->markers();
    if (!marks.empty()) {
        const double dash[] = {5.0, 4.0};
        cairo_set_source_rgba(cr, 0.90, 0.52, 0.08, 0.95);
        cairo_set_line_width(cr, 1.3);
        cairo_set_dash(cr, dash, 2, 0.0);
        for (double tm : marks) {
            if (tm < xmin || tm > xmax) continue;
            cairo_move_to(cr, px(tm), top);
            cairo_line_to(cr, px(tm), top + ph);
        }
        cairo_stroke(cr);
        cairo_set_dash(cr, nullptr, 0, 0.0);
        cairo_set_font_size(cr, 10.0);
        cairo_set_source_rgb(cr, 0.80, 0.42, 0.05);
        for (double tm : marks) {
            if (tm < xmin || tm > xmax) continue;
            cairo_move_to(cr, px(tm) + 3, top + 10);
            cairo_show_text(cr, "调参");
        }
    }

    // playhead at the latest sample
    const double xNow = px(times.back());
    cairo_set_source_rgba(cr, 0.85, 0.25, 0.15, 0.8);
    cairo_set_line_width(cr, 1.0);
    cairo_set_dash(cr, nullptr, 0, 0.0);
    cairo_move_to(cr, xNow, top);
    cairo_line_to(cr, xNow, top + ph);
    cairo_stroke(cr);
    return FALSE;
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

// ---- offscreen capture (works on Wayland where no screenshot tool is needed) ----

static std::string g_gateParamName;

struct CaptureAction {
    enum Kind { Pump, Step, Tune, Channel, Speed, Demo, Gate, GateParam };
    Kind kind = Pump;
    double a = 0.0;
    double b = 0.0;
};

bool writeWidgetPng(GtkWidget* widget, const std::string& path) {
    // The toplevel's own allocation can still be flagged "needs allocate" on
    // Wayland even when it is mapped and its child is laid out; the content
    // child (notebook) covers the whole client area and draws reliably.
    GtkWidget* target = widget;
    if (GTK_IS_WINDOW(widget)) {
        GtkWidget* child = gtk_bin_get_child(GTK_BIN(widget));
        if (child && gtk_widget_get_mapped(child)) target = child;
    }
    const int width = gtk_widget_get_allocated_width(target);
    const int height = gtk_widget_get_allocated_height(target);
    if (width <= 0 || height <= 0) return false;
    // Re-apply the current allocation to settle the layout flags, then draw
    GtkAllocation alloc;
    gtk_widget_get_allocation(target, &alloc);
    gtk_widget_size_allocate(target, &alloc);
    cairo_surface_t* surface = cairo_image_surface_create(CAIRO_FORMAT_ARGB32, width, height);
    if (cairo_surface_status(surface) != CAIRO_STATUS_SUCCESS) {
        cairo_surface_destroy(surface);
        return false;
    }
    cairo_t* cr = cairo_create(surface);
    gtk_widget_draw(target, cr);
    cairo_destroy(cr);
    const bool ok = cairo_surface_write_to_png(surface, path.c_str()) == CAIRO_STATUS_SUCCESS;
    cairo_surface_destroy(surface);
    return ok;
}

void pumpMainLoop(double seconds) {
    const gint64 endUs = g_get_monotonic_time() + static_cast<gint64>(seconds * 1e6);
    do {
        // dispatch pending sources (Wayland configure/frame events arrive via
        // the GLib context, not the GDK event queue), with a per-pass bound
        for (int k = 0; k < 32; ++k) gtk_main_iteration_do(FALSE);
        if (g_get_monotonic_time() < endUs) g_usleep(3000);
    } while (g_get_monotonic_time() < endUs);
}

int runCapture(GtkWidget* notebook, GtkWidget* window, int tab,
               const std::vector<CaptureAction>& actions, const std::string& path) {
    if (tab >= 0) gtk_notebook_set_current_page(GTK_NOTEBOOK(notebook), tab);
    pumpMainLoop(0.35);
    const bool onSchematic =
        g_schematicPage && gtk_notebook_get_current_page(GTK_NOTEBOOK(notebook)) == kSchematicTab;
    const bool onDigital =
        g_digitalPage && gtk_notebook_get_current_page(GTK_NOTEBOOK(notebook)) == kDigitalTab;
    for (const CaptureAction& act : actions) {
        if (act.kind == CaptureAction::Demo) {
            if (onSchematic) {
                g_schematicPage->loadDemo(static_cast<int>(act.a));
                pumpMainLoop(0.08);
            } else if (onDigital) {
                g_digitalPage->loadDemo(static_cast<int>(act.a));
                pumpMainLoop(0.08);
            }
            continue;
        }
        if (act.kind == CaptureAction::Gate) {
            if (onSchematic) {
                if (g_schematicPage->selectGateByIndex(static_cast<int>(act.a)))
                    g_schematicPage->setSelectedGateModel(static_cast<int>(act.b));
                pumpMainLoop(0.08);
            }
            continue;
        }
        if (act.kind == CaptureAction::GateParam) {
            if (onSchematic) {
                g_schematicPage->applyGateParam(g_gateParamName, act.a);
                pumpMainLoop(0.08);
            }
            continue;
        }
        if (act.kind == CaptureAction::Pump) {
            if (onSchematic) {
                g_schematicPage->startLive();
                pumpMainLoop(act.a);
                g_schematicPage->pauseLive();
                pumpMainLoop(0.05);
            } else if (onDigital) {
                g_digitalPage->startLive();
                pumpMainLoop(act.a);
                g_digitalPage->pauseLive();
                pumpMainLoop(0.05);
            } else {
                if (g_circuitNetlist) {
                    if (!g_live->loaded()) {
                        onLiveRun(nullptr, nullptr);
                    } else if (!g_live->finished() && !g_live->failed()) {
                        onLiveResume(nullptr, nullptr);
                    }
                }
                pumpMainLoop(act.a);
                if (g_live && g_liveTimer != 0) onLivePause(nullptr, nullptr);
            }
        } else if (act.kind == CaptureAction::Step) {
            if (onSchematic) {
                const int n = act.a > 0 ? static_cast<int>(act.a) : 1;
                g_schematicPage->advanceSteps(n);
                pumpMainLoop(0.08);
            } else if (onDigital) {
                g_digitalPage->stepTicks(act.a > 0 ? static_cast<int>(act.a) : 1);
                pumpMainLoop(0.08);
            } else {
                const int count = static_cast<int>(act.a);
                for (int k = 0; k < count; ++k) onLiveStep(nullptr, nullptr);
                pumpMainLoop(0.08);
            }
        } else if (act.kind == CaptureAction::Tune) {
            if (onSchematic) {
                if (g_schematicPage->selectComponentByIndex(static_cast<int>(act.a))) {
                    g_schematicPage->startLive();
                    g_schematicPage->applyValueFromEntry(act.b);
                    pumpMainLoop(0.08);
                    g_schematicPage->pauseLive();
                }
                pumpMainLoop(0.05);
            } else if (onDigital) {
                g_digitalPage->setSwitchByIndex(static_cast<int>(act.a), act.b != 0.0 ? 1 : 0);
                pumpMainLoop(0.06);
            } else if (g_circuitTunable && g_circuitTunableValue) {
                gtk_combo_box_set_active(GTK_COMBO_BOX(g_circuitTunable),
                                         static_cast<int>(act.a));
                gtk_entry_set_text(GTK_ENTRY(g_circuitTunableValue), formatValue(act.b).c_str());
                onApplyTunable(nullptr, nullptr);
                pumpMainLoop(0.08);
            }
        } else if (act.kind == CaptureAction::Channel) {
            if (!onSchematic && !onDigital && g_circuitChannel) {
                gtk_combo_box_set_active(GTK_COMBO_BOX(g_circuitChannel),
                                         static_cast<int>(act.a));
                onLiveChannelChanged(nullptr, nullptr);
                pumpMainLoop(0.05);
            }
        } else if (act.kind == CaptureAction::Speed) {
            if (onSchematic) {
                g_schematicPage->setSpeedIndex(static_cast<int>(act.a));
                pumpMainLoop(0.05);
            } else if (onDigital) {
                g_digitalPage->setSpeedIndex(static_cast<int>(act.a));
                pumpMainLoop(0.05);
            } else if (g_circuitSpeed) {
                gtk_combo_box_set_active(GTK_COMBO_BOX(g_circuitSpeed),
                                         static_cast<int>(act.a));
                pumpMainLoop(0.05);
            }
        }
    }
    pumpMainLoop(0.2);
    const bool ok = writeWidgetPng(window, path);
    if (!ok) std::fprintf(stderr, "capture failed: %s\n", path.c_str());
    return ok ? 0 : 1;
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
    {
        using namespace cao2::gui;
        Schematic sch = demoRcSchematic();
        const SchematicNetlist nl = sch.toNetlist(1e-4, 1e-2);
        check(nl.ok && nl.nodeCount == 2, "schematic netlist");
        check(nl.nodeNames.size() == 3 && nl.nodeNames[1] == "n1" && nl.nodeNames[2] == "n2",
              "schematic node names");
        check(nl.componentElement.size() == 4 && nl.componentElement[1] == 1,
              "schematic element map");
        CircuitLive schLive;
        check(schLive.load(nl.text), "schematic live load");
        check(schLive.advance(100) == 100 && schLive.finished(), "schematic live run");
        check(schLive.channelTrace(1).back() > 4.9, "schematic rc charge");
        double sv = 0.0, si = 0.0, sp = 0.0;
        check(schLive.elementState(1, sv, si, sp), "schematic element state");
        Schematic noGnd;
        noGnd.addComponent(SchematicComponent::Kind::Resistor, 2, 2, true, 1000.0);
        check(!noGnd.toNetlist(1e-4, 1e-2).ok, "schematic needs ground");
        double eng = 0.0;
        check(cao2::circuit::spice::parseSpiceNumber("4.7k", eng) && eng == 4700.0,
              "spice number");
        // mixed-signal gate chip on the same schematic (CMOS + ideal models)
        check(demoMixCount() == 2, "schematic mix count");
        for (int mix = 0; mix < demoMixCount(); ++mix) {
            Schematic schMix = demoMixSchematic(mix);
            const SchematicNetlist nm = schMix.toNetlist(5e-6, 3e-3);
            check(nm.ok && nm.gateNet.size() == 2 && schMix.gates().size() == 2,
                  "schematic mix netlist");
            CircuitLive ml;
            check(ml.load(nm.text), "schematic mix live load");
            check(ml.advance(150) == 150, "schematic mix live run");
            double v1 = 0.0, v2 = 0.0;
            const int out1 = nm.gateNet[0].pinNodes.back();
            const int out2 = nm.gateNet[1].pinNodes.back();
            check(ml.nodeVoltage(nm.nodeNames[out1], v1) && v1 > 4.2, "schematic mix u1 high");
            check(ml.nodeVoltage(nm.nodeNames[out2], v2) && v2 < 0.05, "schematic mix u2 low");
            std::vector<std::array<double, 3>> tc(static_cast<std::size_t>(ml.elementCount()),
                                                  {0.0, 0.0, 0.0});
            for (int e = 0; e < ml.elementCount(); ++e) {
                double c[3] = {0.0, 0.0, 0.0};
                ml.elementTerminalCurrents(e, c);
                tc[static_cast<std::size_t>(e)] = {c[0], c[1], c[2]};
            }
            check(!schematicWireCurrents(schMix, nm, tc).empty(), "schematic mix wire flows");
            ml.setElementValue(0, 5.0);
            check(ml.advance(300) == 300, "schematic mix flip run");
            check(ml.nodeVoltage(nm.nodeNames[out1], v1) && v1 < 0.3, "schematic mix flip u1 low");
            check(ml.nodeVoltage(nm.nodeNames[out2], v2) && v2 > 4.5, "schematic mix flip u2 high");
        }
        // sequential IC demo: D flip-flop clock sequence (ideal model)
        {
            Schematic schSeq = demoSeqSchematic();
            const SchematicNetlist ns = schSeq.toNetlist(5e-6, 3e-2);
            check(ns.ok && ns.gateNet.size() == 1 && schSeq.gates().size() == 1 &&
                      schSeq.components().size() == 11,
                  "schematic seq netlist");
            CircuitLive sl;
            check(sl.load(ns.text), "schematic seq live load");
            check(sl.advance(150) == 150, "schematic seq settle");
            const int qn =
                ns.gateNet[0].pinNodes[static_cast<std::size_t>(schSeq.gates()[0].mainOutPin())];
            double q = -1.0;
            check(sl.setElementValue(ns.componentElement[0], 0.0), "schematic seq D=0");
            check(sl.setElementValue(ns.componentElement[2], 5.0), "schematic seq clk edge");
            check(sl.advance(300) == 300, "schematic seq clock run");
            check(sl.nodeVoltage(ns.nodeNames[qn], q) && q < 0.3, "schematic seq Q low");
            check(sl.setElementValue(ns.componentElement[2], 0.0), "schematic seq clk low");
            check(sl.advance(150) == 150, "schematic seq gap run");
            check(sl.setElementValue(ns.componentElement[0], 5.0), "schematic seq D=5");
            check(sl.advance(100) == 100, "schematic seq D run");
            check(sl.setElementValue(ns.componentElement[2], 5.0), "schematic seq clk edge 2");
            check(sl.advance(300) == 300, "schematic seq clock run 2");
            check(sl.nodeVoltage(ns.nodeNames[qn], q) && q > 4.6, "schematic seq Q high");
        }
    }
    {
        using namespace cao2::gui;
        DigitalSchematic adder = digitalDemo(0);
        DigitalBuild ab = adder.build();
        check(ab.ok && ab.nets.netCount == 4, "digital schematic nets");
        check(ab.ok && ab.sim.elementCount() == 6, "digital schematic elements");
        const int sumNet = ab.nets.pinNetOf(2, 2);
        const int carryNet = ab.nets.pinNetOf(3, 2);
        check(ab.sim.netValue(sumNet) == 0 && ab.sim.netValue(carryNet) == 0,
              "digital half adder idle");
        DigitalSchematic divider = digitalDemo(1);
        DigitalBuild vb = divider.build();
        check(vb.ok && vb.nets.netCount == 3, "digital divider build");
        const int qNet = vb.nets.pinNetOf(1, 2);
        vb.sim.tick();
        vb.sim.tick();
        vb.sim.tick();
        check(vb.sim.netValue(qNet) == 1, "digital divider toggles");
        check(digitalDemoCount() == 2 &&
                  std::string(DigitalSchematic::kindName(DigitalComponent::Kind::Xor)).find(
                      "XOR") != std::string::npos,
              "digital schematic labels");
    }
    {
        cao2::gui::CircuitLive live;
        check(!live.loaded(), "live not loaded");
        check(!live.load("R1 a 0 1k\n.op\n.end\n"), "live needs .tran");
        check(!live.error().empty(), "live error text");
        const std::string rc =
            "V1 in 0 PULSE(0 5 0 1u 1u 10m 20m)\nR1 in out 1k\nC1 out 0 1u\n.tran 0.2m 2m\n.end\n";
        check(live.load(rc), "live load");
        check(live.totalSteps() == 10, "live total steps");
        check(live.channelCount() == 5, "live channels");
        check(live.channelName(2) == "I(v1)", "live channel name v1");
        check(live.channelName(3) == "I(r1)", "live channel name r1");
        check(live.step(), "live step");
        check(live.stepCount() == 1, "live step count");
        check(live.channelTrace(1).size() == 2, "live trace size");
        check(live.tunableCount() == 2, "live tunable count");
        check(live.tunableLabel(0) == "R1 (Ω)", "live tunable label");
        check(live.tunableValue(0) == 1000.0, "live tunable value");
        check(!live.setTunableValue(0, 0.0), "live tunable rejects R<=0");
        check(live.setTunableValue(0, 2000.0), "live tunable set");
        check(live.markers().size() == 1, "live marker recorded");
        check(live.advanceRealtime(live.dt(), 1.0, 100) == 1, "live realtime pacing");
        live.reset();
        check(live.stepCount() == 0 && live.channelTrace(1).size() == 1, "live reset");
        check(live.markers().empty(), "live reset clears markers");
        check(live.tunableValue(0) == 2000.0, "live reset keeps tuned value");
        check(live.advance(100) == 10 && live.finished(), "live finish");
        check(!live.step(), "live step past end");
    }
    return fail == 0 ? 0 : 1;
}

} // namespace

int main(int argc, char* argv[]) {
    std::string capturePath;
    int captureTab = -1;
    std::vector<CaptureAction> captureActions;
    for (int i = 1; i < argc; ++i) {
        const char* a = argv[i];
        if (std::strcmp(a, "--selftest") == 0) return runSelfTest();
        if (std::strcmp(a, "--capture") == 0 && i + 1 < argc) {
            capturePath = argv[++i];
        } else if (std::strcmp(a, "--tab") == 0 && i + 1 < argc) {
            captureTab = std::atoi(argv[++i]);
        } else if (std::strcmp(a, "--live-seconds") == 0 && i + 1 < argc) {
            CaptureAction act;
            act.kind = CaptureAction::Pump;
            act.a = std::atof(argv[++i]);
            captureActions.push_back(act);
        } else if (std::strcmp(a, "--step") == 0 && i + 1 < argc) {
            CaptureAction act;
            act.kind = CaptureAction::Step;
            act.a = std::atof(argv[++i]);
            captureActions.push_back(act);
        } else if (std::strcmp(a, "--channel") == 0 && i + 1 < argc) {
            CaptureAction act;
            act.kind = CaptureAction::Channel;
            act.a = std::atof(argv[++i]);
            captureActions.push_back(act);
        } else if (std::strcmp(a, "--speed") == 0 && i + 1 < argc) {
            CaptureAction act;
            act.kind = CaptureAction::Speed;
            act.a = std::atof(argv[++i]);
            captureActions.push_back(act);
        } else if (std::strcmp(a, "--demo") == 0 && i + 1 < argc) {
            CaptureAction act;
            act.kind = CaptureAction::Demo;
            act.a = std::atof(argv[++i]);
            captureActions.push_back(act);
        } else if (std::strcmp(a, "--gate-param") == 0 && i + 1 < argc) {
            const char* spec = argv[++i];
            char name[32] = {0};
            double val = 0.0;
            if (std::sscanf(spec, "%31[^:=]=%lf", name, &val) == 2) {
                g_gateParamName = name;
                CaptureAction act;
                act.kind = CaptureAction::GateParam;
                act.a = val;
                captureActions.push_back(act);
            } else {
                std::fprintf(stderr, "ignoring invalid --gate-param spec: %s\n", spec);
            }
        } else if (std::strcmp(a, "--gate") == 0 && i + 1 < argc) {
            const char* spec = argv[++i];
            int idx = 0, model = 1;
            if (std::sscanf(spec, "%d:%d", &idx, &model) == 2 ||
                std::sscanf(spec, "%d=%d", &idx, &model) == 2) {
                CaptureAction act;
                act.kind = CaptureAction::Gate;
                act.a = idx;
                act.b = model;
                captureActions.push_back(act);
            } else {
                std::fprintf(stderr, "ignoring invalid --gate spec: %s\n", spec);
            }
        } else if (std::strcmp(a, "--tune") == 0 && i + 1 < argc) {
            const char* spec = argv[++i];
            int idx = 0;
            double val = 0.0;
            if (std::sscanf(spec, "%d:%lf", &idx, &val) == 2 ||
                std::sscanf(spec, "%d=%lf", &idx, &val) == 2) {
                CaptureAction act;
                act.kind = CaptureAction::Tune;
                act.a = idx;
                act.b = val;
                captureActions.push_back(act);
            } else {
                std::fprintf(stderr, "ignoring invalid --tune spec: %s\n", spec);
            }
        }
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

        // real-time stepping controls
        GtkWidget* liveRun = gtk_button_new_with_label("实时运行");
        GtkWidget* livePause = gtk_button_new_with_label("暂停");
        GtkWidget* liveResume = gtk_button_new_with_label("继续");
        GtkWidget* liveStep = gtk_button_new_with_label("单步");
        GtkWidget* liveReset = gtk_button_new_with_label("重置");
        g_signal_connect(liveRun, "clicked", G_CALLBACK(onLiveRun), nullptr);
        g_signal_connect(livePause, "clicked", G_CALLBACK(onLivePause), nullptr);
        g_signal_connect(liveResume, "clicked", G_CALLBACK(onLiveResume), nullptr);
        g_signal_connect(liveStep, "clicked", G_CALLBACK(onLiveStep), nullptr);
        g_signal_connect(liveReset, "clicked", G_CALLBACK(onLiveReset), nullptr);
        g_circuitChannel = gtk_combo_box_text_new();
        g_signal_connect(g_circuitChannel, "changed", G_CALLBACK(onLiveChannelChanged), nullptr);
        gtk_widget_set_size_request(g_circuitChannel, 110, -1);
        g_circuitSpeed = gtk_combo_box_text_new();
        const char* speeds[] = {"0.001x 慢放", "0.01x", "0.1x",
                                "1x 实时",     "10x",   "100x", "1000x"};
        for (const char* s : speeds) {
            gtk_combo_box_text_append_text(GTK_COMBO_BOX_TEXT(g_circuitSpeed), s);
        }
        gtk_combo_box_set_active(GTK_COMBO_BOX(g_circuitSpeed), 0);
        gtk_box_pack_start(GTK_BOX(page),
                           row({liveRun, livePause, liveResume, liveStep, liveReset,
                                gtk_label_new("通道:"), g_circuitChannel, gtk_label_new("速度:"),
                                g_circuitSpeed}),
                           FALSE, FALSE, 0);
        // runtime parameter tuning row
        g_circuitTunable = gtk_combo_box_text_new();
        g_signal_connect(g_circuitTunable, "changed", G_CALLBACK(onTunableChanged), nullptr);
        gtk_widget_set_size_request(g_circuitTunable, 120, -1);
        g_circuitTunableValue = makeEntry("");
        gtk_widget_set_hexpand(g_circuitTunableValue, FALSE);
        gtk_widget_set_size_request(g_circuitTunableValue, 96, -1);
        GtkWidget* applyTune = gtk_button_new_with_label("应用");
        g_signal_connect(applyTune, "clicked", G_CALLBACK(onApplyTunable), nullptr);
        g_signal_connect(g_circuitTunableValue, "activate", G_CALLBACK(onApplyTunable), nullptr);
        GtkWidget* tuneHint = gtk_label_new("运行中可改 R/C/L 或直流源，作用于后续步");
        gtk_label_set_xalign(GTK_LABEL(tuneHint), 0.0f);
        gtk_box_pack_start(GTK_BOX(page),
                           row({gtk_label_new("调参:"), g_circuitTunable, g_circuitTunableValue,
                                applyTune, tuneHint}),
                           FALSE, FALSE, 0);
        g_circuitStatus = gtk_label_new("实时模式：输入带 .tran 指令的网表，点击“实时运行”");
        gtk_label_set_xalign(GTK_LABEL(g_circuitStatus), 0.0f);
        gtk_label_set_ellipsize(GTK_LABEL(g_circuitStatus), PANGO_ELLIPSIZE_END);
        gtk_box_pack_start(GTK_BOX(page), g_circuitStatus, FALSE, FALSE, 0);
        g_circuitCanvas = gtk_drawing_area_new();
        gtk_widget_set_size_request(g_circuitCanvas, 400, 200);
        gtk_widget_set_hexpand(g_circuitCanvas, TRUE);
        g_signal_connect(g_circuitCanvas, "draw", G_CALLBACK(onCircuitDraw), nullptr);
        gtk_box_pack_start(GTK_BOX(page), g_circuitCanvas, TRUE, TRUE, 0);

        GtkWidget* paned = gtk_paned_new(GTK_ORIENTATION_VERTICAL);
        gtk_paned_pack1(GTK_PANED(paned), netlist, TRUE, FALSE);
        g_circuitOutput = makeTextArea(FALSE, "");
        gtk_widget_set_size_request(g_circuitOutput, -1, 80);
        gtk_paned_pack2(GTK_PANED(paned), g_circuitOutput, FALSE, FALSE);
        gtk_widget_set_size_request(paned, -1, 212);
        gtk_box_pack_start(GTK_BOX(page), paned, TRUE, TRUE, 0);
        g_circuitNetlist = netlist;
        g_live = new cao2::gui::CircuitLive();
        addPage(nb, page, "电路 SPICE");
    }
    // ---- Schematic (interactive circuit diagram) ----
    {
        g_schematicPage.reset(new cao2::gui::SchematicPage());
        addPage(nb, g_schematicPage->widget(), "电路图");
    }
    // ---- Digital circuit (KiCad-style logic schematic + simulator) ----
    {
        g_digitalPage.reset(new cao2::gui::DigitalPage());
        addPage(nb, g_digitalPage->widget(), "数字电路");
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
    if (!capturePath.empty()) {
        const int rc = runCapture(nb, window, captureTab, captureActions, capturePath);
        stopLiveTimer();
        g_digitalPage.reset();
        g_schematicPage.reset();
        delete g_live;
        g_live = nullptr;
        return rc;
    }
    gtk_main();
    stopLiveTimer();
    g_digitalPage.reset();
    g_schematicPage.reset();
    delete g_live;
    g_live = nullptr;
    return 0;
}
