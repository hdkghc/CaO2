/** @file src/digital_view.cpp
 *  @brief KiCad-style digital logic schematic editor + simulator page (GTK3)
 *  @author hdkghc
 *  @version 0.1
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
#include "digital_view.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <string>
#include <utility>
#include <vector>

#include "digital_schematic.hpp"

namespace cao2 {
namespace gui {

namespace {

using Kind = DigitalComponent::Kind;
using cao2::digital::DigitalSim;

constexpr double kCell = 40.0;
constexpr double kPi = 3.14159265358979323846;
constexpr int kWaveCapacity = 160;
constexpr int kWaveMaxRows = 6;

struct Color {
    double r, g, b;
};

const Color kInk{0.52, 0.0, 0.0};        // KiCad symbol / reference maroon
const Color kPaper{0.985, 0.98, 0.955};  // sheet background
const Color kGridDot{0.79, 0.78, 0.74};
const Color kWireIdle{0.0, 0.52, 0.0};
const Color kSelect{0.0, 0.58, 0.88};
const Color kPreview{0.05, 0.58, 0.25};
const Color kBad{0.86, 0.12, 0.10};
const Color kText{0.18, 0.16, 0.14};
const Color kSunken{0.90, 0.89, 0.85};

Color stateColor(int v) {
    if (v == 1) return Color{0.84, 0.16, 0.12};
    if (v == 0) return Color{0.12, 0.34, 0.74};
    return Color{0.56, 0.56, 0.56};
}

void setColor(cairo_t* cr, const Color& c) { cairo_set_source_rgb(cr, c.r, c.g, c.b); }

void setColorA(cairo_t* cr, const Color& c, double a) {
    cairo_set_source_rgba(cr, c.r, c.g, c.b, a);
}

enum class Align { Left, Center, Right };

void setFont(cairo_t* cr, double size, bool bold) {
    cairo_select_font_face(cr, "Sans", CAIRO_FONT_SLANT_NORMAL,
                           bold ? CAIRO_FONT_WEIGHT_BOLD : CAIRO_FONT_WEIGHT_NORMAL);
    cairo_set_font_size(cr, size);
}

void drawText(cairo_t* cr, double x, double y, const std::string& text, const Color& c,
              double size, bool bold, Align align) {
    if (text.empty()) return;
    setFont(cr, size, bold);
    setColor(cr, c);
    cairo_text_extents_t te;
    cairo_text_extents(cr, text.c_str(), &te);
    double tx = x;
    if (align == Align::Center) tx = x - te.width * 0.5 - te.x_bearing;
    if (align == Align::Right) tx = x - te.width - te.x_bearing;
    cairo_move_to(cr, tx, y);
    cairo_show_text(cr, text.c_str());
    cairo_new_path(cr);
}

struct Geom {
    double ox = 0.0;
    double oy = 0.0;
};

Geom geomFor(GtkWidget* w) {
    int cw = w ? gtk_widget_get_allocated_width(w) : 0;
    int ch = w ? gtk_widget_get_allocated_height(w) : 0;
    if (cw <= 1) cw = 820;
    if (ch <= 1) ch = 420;
    const double gw = DigitalSchematic::kCols * kCell;
    const double gh = DigitalSchematic::kRows * kCell;
    Geom g;
    g.ox = std::floor((static_cast<double>(cw) - gw) * 0.5);
    g.oy = std::floor((static_cast<double>(ch) - gh) * 0.5);
    return g;
}

// Local (unrotated, cell units) hit / selection boxes per symbol kind.
void symbolBounds(Kind kind, double& x0, double& x1, double& y0, double& y1) {
    switch (kind) {
    case Kind::Switch:
    case Kind::Clock:
        x0 = -1.24;
        x1 = 0.16;
        y0 = -0.62;
        y1 = 0.62;
        break;
    case Kind::Led:
        x0 = 0.0;
        x1 = 1.06;
        y0 = -0.62;
        y1 = 0.62;
        break;
    case Kind::Not:
        x0 = -0.66;
        x1 = 0.88;
        y0 = -0.88;
        y1 = 0.88;
        break;
    case Kind::And:
    case Kind::Or:
    case Kind::Nand:
    case Kind::Nor:
    case Kind::Xor:
    case Kind::Xnor:
        x0 = -0.84;
        x1 = 1.0;
        y0 = -1.06;
        y1 = 1.06;
        break;
    case Kind::DFlipFlop:
        x0 = -1.06;
        x1 = 1.06;
        y0 = -1.06;
        y1 = 1.06;
        break;
    }
}

void localToScreen(double ax, double ay, int rot, double lx, double ly, double& sx,
                   double& sy) {
    for (int k = 0; k < rot; ++k) {
        const double nx = -ly;
        const double ny = lx;
        lx = nx;
        ly = ny;
    }
    sx = ax + lx;
    sy = ay + ly;
}

void screenToLocal(double ax, double ay, int rot, double sx, double sy, double& lx,
                   double& ly) {
    lx = sx - ax;
    ly = sy - ay;
    for (int k = 0; k < (4 - rot) % 4; ++k) {
        const double nx = ly;
        const double ny = -lx;
        lx = nx;
        ly = ny;
    }
}

double distToSegment(double px, double py, double ax, double ay, double bx, double by) {
    const double dx = bx - ax, dy = by - ay;
    const double len2 = dx * dx + dy * dy;
    double t = len2 > 0.0 ? ((px - ax) * dx + (py - ay) * dy) / len2 : 0.0;
    t = std::max(0.0, std::min(1.0, t));
    return std::hypot(px - (ax + t * dx), py - (ay + t * dy));
}

std::vector<std::array<int, 4>> routeSegments(int sx, int sy, int tx, int ty) {
    std::vector<std::array<int, 4>> segs;
    if (sx == tx && sy == ty) return segs;
    if (sx == tx || sy == ty) {
        segs.push_back({sx, sy, tx, ty});
        return segs;
    }
    int cx = sx, cy = sy;
    if (std::abs(tx - sx) >= std::abs(ty - sy)) {
        cx = tx;
        cy = sy;
    } else {
        cx = sx;
        cy = ty;
    }
    segs.push_back({sx, sy, cx, cy});
    segs.push_back({cx, cy, tx, ty});
    return segs;
}

// ---- symbol drawing in local pixels (pin pitch = one cell = 40 px) ----

void strokePaperFill(cairo_t* cr) {
    setColor(cr, kPaper);
    cairo_fill_preserve(cr);
    setColor(cr, kInk);
    cairo_stroke(cr);
}

void drawAndBody(cairo_t* cr) {
    cairo_move_to(cr, -20.0, -40.0);
    cairo_line_to(cr, 0.0, -40.0);
    cairo_curve_to(cr, 24.0, -38.0, 24.0, 38.0, 0.0, 40.0);
    cairo_line_to(cr, -20.0, 40.0);
    cairo_close_path(cr);
    strokePaperFill(cr);
}

void drawOrBody(cairo_t* cr) {
    cairo_move_to(cr, -26.0, -40.0);
    cairo_curve_to(cr, -8.0, -40.0, -8.0, 40.0, -26.0, 40.0);
    cairo_curve_to(cr, 0.0, 40.0, 18.0, 24.0, 28.0, 0.0);
    cairo_curve_to(cr, 18.0, -24.0, 0.0, -40.0, -26.0, -40.0);
    cairo_close_path(cr);
    strokePaperFill(cr);
}

void drawGate(cairo_t* cr, Kind kind, const std::string& name) {
    cairo_set_line_cap(cr, CAIRO_LINE_CAP_ROUND);
    cairo_set_line_join(cr, CAIRO_LINE_JOIN_ROUND);
    setColor(cr, kInk);
    cairo_set_line_width(cr, 1.8);
    if (kind == Kind::Not) {
        cairo_move_to(cr, -40.0, 0.0);
        cairo_line_to(cr, -18.0, 0.0);
        cairo_move_to(cr, 27.0, 0.0);
        cairo_line_to(cr, 40.0, 0.0);
        cairo_stroke(cr);
        cairo_move_to(cr, -18.0, -30.0);
        cairo_line_to(cr, -18.0, 30.0);
        cairo_line_to(cr, 16.0, 0.0);
        cairo_close_path(cr);
        strokePaperFill(cr);
        cairo_arc(cr, 22.0, 0.0, 5.0, 0.0, 2.0 * kPi);
        strokePaperFill(cr);
        drawText(cr, 0.0, -36.0, name, kInk, 10.5, true, Align::Center);
        return;
    }
    const bool orShape = kind == Kind::Or || kind == Kind::Nor || kind == Kind::Xor ||
                         kind == Kind::Xnor;
    const bool xorShape = kind == Kind::Xor || kind == Kind::Xnor;
    const bool bubble = kind == Kind::Nand || kind == Kind::Nor;
    // input stubs
    cairo_move_to(cr, -40.0, -40.0);
    cairo_line_to(cr, orShape ? -26.0 : -20.0, -40.0);
    cairo_move_to(cr, -40.0, 40.0);
    cairo_line_to(cr, orShape ? -26.0 : -20.0, 40.0);
    // output stub
    if (orShape) {
        if (bubble) {
            cairo_move_to(cr, 36.5, 0.0);
        } else {
            cairo_move_to(cr, 27.0, 0.0);
        }
    } else {
        if (bubble) {
            cairo_move_to(cr, 27.5, 0.0);
        } else {
            cairo_move_to(cr, 18.0, 0.0);
        }
    }
    cairo_line_to(cr, 40.0, 0.0);
    cairo_stroke(cr);
    if (orShape) {
        drawOrBody(cr);
        if (bubble) {
            cairo_arc(cr, 32.0, 0.0, 4.5, 0.0, 2.0 * kPi);
            strokePaperFill(cr);
        }
        if (xorShape) {
            setColor(cr, kInk);
            cairo_set_line_width(cr, 1.8);
            cairo_move_to(cr, -33.0, -40.0);
            cairo_curve_to(cr, -15.0, -40.0, -15.0, 40.0, -33.0, 40.0);
            cairo_stroke(cr);
        }
    } else {
        drawAndBody(cr);
        if (bubble) {
            cairo_arc(cr, 23.0, 0.0, 4.5, 0.0, 2.0 * kPi);
            strokePaperFill(cr);
        }
    }
    drawText(cr, 0.0, -48.0, name, kInk, 10.5, true, Align::Center);
}

void drawSwitch(cairo_t* cr, const DigitalComponent& c) {
    setColor(cr, kInk);
    cairo_set_line_width(cr, 1.8);
    cairo_move_to(cr, -6.0, 0.0);
    cairo_line_to(cr, 0.0, 0.0);
    cairo_stroke(cr);
    cairo_rectangle(cr, -46.0, -18.0, 40.0, 36.0);
    strokePaperFill(cr);
    drawText(cr, -26.0, 5.5, c.state ? "1" : "0", stateColor(c.state), 15.0, true,
             Align::Center);
    drawText(cr, -26.0, -24.0, c.name, kInk, 10.0, true, Align::Center);
}

void drawClock(cairo_t* cr, const DigitalComponent& c) {
    setColor(cr, kInk);
    cairo_set_line_width(cr, 1.8);
    cairo_move_to(cr, -6.0, 0.0);
    cairo_line_to(cr, 0.0, 0.0);
    cairo_stroke(cr);
    cairo_rectangle(cr, -46.0, -18.0, 40.0, 36.0);
    strokePaperFill(cr);
    setColor(cr, kInk);
    cairo_set_line_width(cr, 1.6);
    cairo_move_to(cr, -40.0, 6.0);
    cairo_line_to(cr, -33.0, 6.0);
    cairo_line_to(cr, -33.0, -6.0);
    cairo_line_to(cr, -26.0, -6.0);
    cairo_line_to(cr, -26.0, 6.0);
    cairo_line_to(cr, -19.0, 6.0);
    cairo_line_to(cr, -19.0, -6.0);
    cairo_line_to(cr, -12.0, -6.0);
    cairo_line_to(cr, -12.0, 6.0);
    cairo_stroke(cr);
    drawText(cr, -26.0, -24.0, c.name, kInk, 10.0, true, Align::Center);
}

void drawLed(cairo_t* cr, const DigitalComponent& c, int level) {
    setColor(cr, kInk);
    cairo_set_line_width(cr, 1.8);
    cairo_move_to(cr, 0.0, 0.0);
    cairo_line_to(cr, 14.0, 0.0);
    cairo_stroke(cr);
    if (level == 1) {
        cairo_arc(cr, 26.0, 0.0, 17.0, 0.0, 2.0 * kPi);
        setColorA(cr, Color{0.98, 0.42, 0.25}, 0.24);
        cairo_fill(cr);
        cairo_arc(cr, 26.0, 0.0, 11.0, 0.0, 2.0 * kPi);
        setColor(cr, Color{0.93, 0.25, 0.16});
        cairo_fill_preserve(cr);
        setColor(cr, kInk);
        cairo_stroke(cr);
        setColor(cr, Color{0.90, 0.24, 0.15});
        cairo_set_line_width(cr, 1.5);
        cairo_move_to(cr, 34.0, -9.0);
        cairo_line_to(cr, 39.0, -15.0);
        cairo_move_to(cr, 38.0, -2.0);
        cairo_line_to(cr, 44.0, -5.0);
        cairo_stroke(cr);
    } else {
        cairo_arc(cr, 26.0, 0.0, 11.0, 0.0, 2.0 * kPi);
        setColor(cr, level == 0 ? Color{0.84, 0.87, 0.92} : Color{0.80, 0.80, 0.80});
        cairo_fill_preserve(cr);
        setColor(cr, kInk);
        cairo_stroke(cr);
    }
    drawText(cr, 26.0, -21.0, c.name, kInk, 10.0, true, Align::Center);
}

void drawDff(cairo_t* cr, const DigitalComponent& c) {
    setColor(cr, kInk);
    cairo_set_line_width(cr, 1.9);
    cairo_rectangle(cr, -40.0, -40.0, 80.0, 80.0);
    strokePaperFill(cr);
    // clock input chevron inside the body at the CLK pin
    setColor(cr, kInk);
    cairo_set_line_width(cr, 1.5);
    cairo_move_to(cr, -39.0, 31.0);
    cairo_line_to(cr, -33.0, 35.5);
    cairo_line_to(cr, -39.0, 40.0);
    cairo_stroke(cr);
    drawText(cr, -33.0, -24.0, "D", kInk, 9.5, false, Align::Left);
    drawText(cr, -29.0, 29.0, "CLK", kInk, 8.0, false, Align::Left);
    drawText(cr, 33.0, -24.0, "Q", kInk, 9.5, false, Align::Right);
    drawText(cr, 33.0, 29.0, "Q", kInk, 9.5, false, Align::Right);
    // overline on ~Q
    setFont(cr, 9.5, false);
    cairo_text_extents_t te;
    cairo_text_extents(cr, "Q", &te);
    setColor(cr, kInk);
    cairo_set_line_width(cr, 1.2);
    cairo_move_to(cr, 33.0 - te.width - te.x_bearing, 19.5);
    cairo_line_to(cr, 33.0 + 1.0, 19.5);
    cairo_stroke(cr);
    drawText(cr, 0.0, -48.0, c.name, kInk, 10.5, true, Align::Center);
}

struct Junction {
    int x = 0;
    int y = 0;
    int net = -1;
};

} // namespace

// ============================================================================
// Page implementation
// ============================================================================

struct DigitalPage::Impl {
    enum class Tool { Select, Place, Wire };
    enum class Sel { None, Comp, Wire };

    DigitalSchematic model;
    DigitalBuild built;
    bool simReady = false;
    std::string msg;

    guint timer = 0;
    gint64 lastUs = 0;
    double accumulator = 0.0;

    struct WaveRow {
        int net = -1;
        std::string label;
    };
    std::vector<WaveRow> waveRows;
    std::vector<std::vector<int>> waveSamples;

    Tool tool = Tool::Select;
    Kind placeKind = Kind::Switch;
    int ghostRot = 0;
    bool pointerKnown = false;
    double pointerX = 0.0;
    double pointerY = 0.0;
    bool syncing = false;

    Sel sel = Sel::None;
    int selId = -1;
    int selWire = -1;

    bool dragging = false;
    int dragId = -1;
    int dragStartGx = 0;
    int dragStartGy = 0;
    int dragOrigX = 0;
    int dragOrigY = 0;
    bool dragMoved = false;

    bool wireChain = false;
    int wireStartX = 0;
    int wireStartY = 0;

    GtkWidget* page = nullptr;
    GtkWidget* canvas = nullptr;
    GtkWidget* waveArea = nullptr;
    GtkWidget* wireBtn = nullptr;
    GtkWidget* demoCombo = nullptr;
    GtkWidget* runBtn = nullptr;
    GtkWidget* speedCombo = nullptr;
    GtkWidget* statusLabel = nullptr;
    struct PaletteEntry {
        Kind kind;
        GtkWidget* button;
    };
    std::vector<PaletteEntry> palette;

    ~Impl() { stopTimer(); }

    // ---------------- construction ----------------
    void init() {
        page = gtk_box_new(GTK_ORIENTATION_VERTICAL, 4);
        gtk_widget_set_margin_start(page, 8);
        gtk_widget_set_margin_end(page, 8);
        gtk_widget_set_margin_top(page, 6);
        gtk_widget_set_margin_bottom(page, 6);

        // row 0: edit tools + demo selector
        GtkWidget* row0 = gtk_box_new(GTK_ORIENTATION_HORIZONTAL, 6);
        wireBtn = gtk_toggle_button_new_with_label("画线 (W)");
        GtkWidget* rotBtn = gtk_button_new_with_label("旋转 (R)");
        GtkWidget* delBtn = gtk_button_new_with_label("删除 (Del)");
        GtkWidget* clearBtn = gtk_button_new_with_label("清空");
        demoCombo = gtk_combo_box_text_new();
        for (int i = 0; i < digitalDemoCount(); ++i)
            gtk_combo_box_text_append_text(GTK_COMBO_BOX_TEXT(demoCombo), digitalDemoName(i));
        gtk_combo_box_set_active(GTK_COMBO_BOX(demoCombo), 0);
        gtk_widget_set_size_request(demoCombo, 168, -1);
        GtkWidget* loadBtn = gtk_button_new_with_label("载入");
        g_signal_connect(wireBtn, "toggled", G_CALLBACK(cbWireToggled), this);
        g_signal_connect(rotBtn, "clicked", G_CALLBACK(cbRotate), this);
        g_signal_connect(delBtn, "clicked", G_CALLBACK(cbDelete), this);
        g_signal_connect(clearBtn, "clicked", G_CALLBACK(cbClear), this);
        g_signal_connect(loadBtn, "clicked", G_CALLBACK(cbLoadDemo), this);
        gtk_box_pack_start(GTK_BOX(row0), wireBtn, FALSE, FALSE, 0);
        gtk_box_pack_start(GTK_BOX(row0), rotBtn, FALSE, FALSE, 0);
        gtk_box_pack_start(GTK_BOX(row0), delBtn, FALSE, FALSE, 0);
        gtk_box_pack_start(GTK_BOX(row0), clearBtn, FALSE, FALSE, 0);
        gtk_box_pack_start(GTK_BOX(row0), gtk_label_new("示例:"), FALSE, FALSE, 4);
        gtk_box_pack_start(GTK_BOX(row0), demoCombo, FALSE, FALSE, 0);
        gtk_box_pack_start(GTK_BOX(row0), loadBtn, FALSE, FALSE, 0);
        gtk_box_pack_start(GTK_BOX(page), row0, FALSE, FALSE, 0);

        // row 1: simulation controls + status
        GtkWidget* row1 = gtk_box_new(GTK_ORIENTATION_HORIZONTAL, 6);
        runBtn = gtk_button_new_with_label("运行");
        GtkWidget* stepBtn = gtk_button_new_with_label("单拍");
        GtkWidget* resetBtn = gtk_button_new_with_label("重置");
        speedCombo = gtk_combo_box_text_new();
        static const char* kSpeedLabels[] = {"1 拍/秒",  "2 拍/秒",  "4 拍/秒",
                                             "10 拍/秒", "20 拍/秒", "50 拍/秒"};
        for (const char* s : kSpeedLabels)
            gtk_combo_box_text_append_text(GTK_COMBO_BOX_TEXT(speedCombo), s);
        gtk_combo_box_set_active(GTK_COMBO_BOX(speedCombo), 2);
        gtk_widget_set_size_request(speedCombo, 92, -1);
        g_signal_connect(runBtn, "clicked", G_CALLBACK(cbRun), this);
        g_signal_connect(stepBtn, "clicked", G_CALLBACK(cbStep), this);
        g_signal_connect(resetBtn, "clicked", G_CALLBACK(cbReset), this);
        statusLabel = gtk_label_new("");
        gtk_label_set_xalign(GTK_LABEL(statusLabel), 0.0f);
        gtk_label_set_ellipsize(GTK_LABEL(statusLabel), PANGO_ELLIPSIZE_END);
        gtk_widget_set_hexpand(statusLabel, TRUE);
        gtk_box_pack_start(GTK_BOX(row1), runBtn, FALSE, FALSE, 0);
        gtk_box_pack_start(GTK_BOX(row1), stepBtn, FALSE, FALSE, 0);
        gtk_box_pack_start(GTK_BOX(row1), resetBtn, FALSE, FALSE, 0);
        gtk_box_pack_start(GTK_BOX(row1), gtk_label_new("速度:"), FALSE, FALSE, 2);
        gtk_box_pack_start(GTK_BOX(row1), speedCombo, FALSE, FALSE, 0);
        gtk_box_pack_start(GTK_BOX(row1), statusLabel, TRUE, TRUE, 4);
        gtk_box_pack_start(GTK_BOX(page), row1, FALSE, FALSE, 0);

        // main area: symbol palette | schematic + timing diagram
        GtkWidget* mainBox = gtk_box_new(GTK_ORIENTATION_HORIZONTAL, 6);
        GtkWidget* sidebar = gtk_box_new(GTK_ORIENTATION_VERTICAL, 1);
        gtk_widget_set_size_request(sidebar, 122, -1);
        {
            GtkCssProvider* css = gtk_css_provider_new();
            gtk_css_provider_load_from_data(
                css, "button { padding: 2px 4px; min-height: 16px; }", -1, nullptr);
            gtk_style_context_add_provider(gtk_widget_get_style_context(sidebar),
                                           GTK_STYLE_PROVIDER(css),
                                           GTK_STYLE_PROVIDER_PRIORITY_APPLICATION);
            g_object_unref(css);
        }
        GtkWidget* libTitle = gtk_label_new("元件库");
        gtk_label_set_xalign(GTK_LABEL(libTitle), 0.0f);
        PangoAttrList* attrs = pango_attr_list_new();
        pango_attr_list_insert(attrs, pango_attr_weight_new(PANGO_WEIGHT_BOLD));
        gtk_label_set_attributes(GTK_LABEL(libTitle), attrs);
        pango_attr_list_unref(attrs);
        gtk_box_pack_start(GTK_BOX(sidebar), libTitle, FALSE, FALSE, 0);

        const char* groups[] = {"输入", "逻辑门", "时序", "输出"};
        const Kind kinds[] = {Kind::Switch, Kind::Clock, Kind::And, Kind::Or,
                              Kind::Not, Kind::Nand, Kind::Nor, Kind::Xor,
                              Kind::Xnor, Kind::DFlipFlop, Kind::Led};
        const char* groupOf[] = {"输入", "输入", "逻辑门", "逻辑门", "逻辑门", "逻辑门",
                                 "逻辑门", "逻辑门", "逻辑门", "时序", "输出"};
        for (const char* grp : groups) {
            GtkWidget* header = gtk_label_new(grp);
            gtk_label_set_xalign(GTK_LABEL(header), 0.0f);
            PangoAttrList* ha = pango_attr_list_new();
            PangoAttribute* sz = pango_attr_size_new(9 * PANGO_SCALE);
            pango_attr_list_insert(ha, sz);
            pango_attr_list_insert(ha, pango_attr_foreground_new(40000, 40000, 40000));
            gtk_label_set_attributes(GTK_LABEL(header), ha);
            pango_attr_list_unref(ha);
            gtk_widget_set_margin_top(header, 3);
            gtk_box_pack_start(GTK_BOX(sidebar), header, FALSE, FALSE, 0);
            for (int i = 0; i < 11; ++i) {
                if (std::string(groupOf[i]) != grp) continue;
                GtkWidget* btn = gtk_toggle_button_new_with_label(
                    DigitalSchematic::kindName(kinds[i]));
                gtk_widget_set_focus_on_click(btn, FALSE);
                gtk_widget_set_tooltip_text(btn, DigitalSchematic::kindName(kinds[i]));
                g_object_set_data(G_OBJECT(btn), "dk", GINT_TO_POINTER(static_cast<int>(kinds[i])));
                g_signal_connect(btn, "toggled", G_CALLBACK(cbPalette), this);
                gtk_box_pack_start(GTK_BOX(sidebar), btn, FALSE, FALSE, 0);
                palette.push_back(PaletteEntry{kinds[i], btn});
            }
        }
        GtkWidget* hint = gtk_label_new("点击画布放置 · R 旋转\n点击开关切换 0/1\n右键/Esc 取消工具");
        gtk_label_set_xalign(GTK_LABEL(hint), 0.0f);
        gtk_label_set_justify(GTK_LABEL(hint), GTK_JUSTIFY_LEFT);
        PangoAttrList* hattrs = pango_attr_list_new();
        pango_attr_list_insert(hattrs, pango_attr_size_new(8 * PANGO_SCALE));
        pango_attr_list_insert(hattrs, pango_attr_foreground_new(42000, 42000, 42000));
        gtk_label_set_attributes(GTK_LABEL(hint), hattrs);
        pango_attr_list_unref(hattrs);
        gtk_widget_set_margin_top(hint, 6);
        gtk_box_pack_end(GTK_BOX(sidebar), hint, FALSE, FALSE, 0);
        gtk_box_pack_start(GTK_BOX(mainBox), sidebar, FALSE, FALSE, 0);

        GtkWidget* right = gtk_box_new(GTK_ORIENTATION_VERTICAL, 4);
        gtk_widget_set_hexpand(right, TRUE);
        gtk_widget_set_vexpand(right, TRUE);
        canvas = gtk_drawing_area_new();
        gtk_widget_set_size_request(canvas, 420, 300);
        gtk_widget_set_hexpand(canvas, TRUE);
        gtk_widget_set_vexpand(canvas, TRUE);
        gtk_widget_set_can_focus(canvas, TRUE);
        gtk_widget_add_events(canvas, GDK_BUTTON_PRESS_MASK | GDK_BUTTON_RELEASE_MASK |
                                          GDK_POINTER_MOTION_MASK | GDK_KEY_PRESS_MASK |
                                          GDK_LEAVE_NOTIFY_MASK);
        g_signal_connect(canvas, "draw", G_CALLBACK(cbDraw), this);
        g_signal_connect(canvas, "button-press-event", G_CALLBACK(cbPress), this);
        g_signal_connect(canvas, "button-release-event", G_CALLBACK(cbRelease), this);
        g_signal_connect(canvas, "motion-notify-event", G_CALLBACK(cbMotion), this);
        g_signal_connect(canvas, "key-press-event", G_CALLBACK(cbKey), this);
        g_signal_connect(canvas, "leave-notify-event", G_CALLBACK(cbLeave), this);
        gtk_box_pack_start(GTK_BOX(right), canvas, TRUE, TRUE, 0);

        waveArea = gtk_drawing_area_new();
        gtk_widget_set_size_request(waveArea, -1, 108);
        gtk_widget_set_hexpand(waveArea, TRUE);
        g_signal_connect(waveArea, "draw", G_CALLBACK(cbWaveDraw), this);
        gtk_box_pack_start(GTK_BOX(right), waveArea, FALSE, FALSE, 0);
        gtk_box_pack_start(GTK_BOX(mainBox), right, TRUE, TRUE, 0);
        gtk_box_pack_start(GTK_BOX(page), mainBox, TRUE, TRUE, 0);

        loadDemo(0);
        refresh();
    }

    // ---------------- simulation plumbing ----------------
    int speedIndex() const {
        const int idx = speedCombo ? gtk_combo_box_get_active(GTK_COMBO_BOX(speedCombo)) : 2;
        return (idx < 0 || idx >= 6) ? 2 : idx;
    }

    int ticksPerSecond() const {
        static const int kRates[] = {1, 2, 4, 10, 20, 50};
        return kRates[speedIndex()];
    }

    void stopTimer() {
        if (timer != 0) {
            g_source_remove(timer);
            timer = 0;
        }
    }

    void computeWaveRows() {
        waveRows.clear();
        if (!built.ok) return;
        auto addRow = [&](int net, const std::string& label) {
            if (net < 0 || static_cast<int>(waveRows.size()) >= kWaveMaxRows) return;
            for (const WaveRow& r : waveRows)
                if (r.net == net) return;
            waveRows.push_back(WaveRow{net, label});
        };
        for (int ci = 0; ci < static_cast<int>(model.components().size()); ++ci) {
            const DigitalComponent& c = model.components()[static_cast<std::size_t>(ci)];
            if (c.kind == Kind::Switch || c.kind == Kind::Clock) {
                addRow(built.nets.pinNetOf(ci, 0), c.name);
            } else if (c.kind == Kind::DFlipFlop) {
                addRow(built.nets.pinNetOf(ci, 2), c.name + ".Q");
            } else if (c.kind == Kind::Led) {
                addRow(built.nets.pinNetOf(ci, 0), c.name);
            }
        }
    }

    void recordWaveSample() {
        if (!simReady || waveRows.empty()) return;
        std::vector<int> sample;
        sample.reserve(waveRows.size());
        for (const WaveRow& r : waveRows) sample.push_back(built.sim.netValue(r.net));
        waveSamples.push_back(std::move(sample));
        if (static_cast<int>(waveSamples.size()) > kWaveCapacity)
            waveSamples.erase(waveSamples.begin());
    }

    void rebuildSim() {
        built = model.build();
        simReady = built.ok;
        waveRows.clear();
        waveSamples.clear();
        if (simReady) {
            computeWaveRows();
            recordWaveSample();
        } else {
            stopTimer();
        }
    }

    gboolean onTimer() {
        const gint64 now = g_get_monotonic_time();
        double elapsed = static_cast<double>(now - lastUs) / 1e6;
        lastUs = now;
        if (elapsed < 0.0) elapsed = 0.0;
        if (elapsed > 0.25) elapsed = 0.25;
        if (!simReady) {
            timer = 0;
            refresh();
            return FALSE;
        }
        accumulator += elapsed * static_cast<double>(ticksPerSecond());
        int n = 0;
        while (accumulator >= 1.0 && n < 200) {
            built.sim.tick();
            recordWaveSample();
            accumulator -= 1.0;
            ++n;
        }
        if (accumulator > 20.0) accumulator = 0.0;
        refresh();
        return TRUE;
    }

    void startLive() {
        if (timer != 0) return;
        if (!simReady) {
            rebuildSim();
            if (!simReady) {
                refresh();
                return;
            }
        }
        msg.clear();
        accumulator = 0.0;
        lastUs = g_get_monotonic_time();
        timer = g_timeout_add(40, cbTimer, this);
        refresh();
    }

    void pauseLive() {
        stopTimer();
        refresh();
    }

    void resetSim() {
        stopTimer();
        rebuildSim();
        msg = "已重置到 t = 0（开关状态保留）";
        refresh();
    }

    void stepTicks(int count) {
        stopTimer();
        if (!simReady) {
            rebuildSim();
            if (!simReady) {
                refresh();
                return;
            }
        }
        if (count < 1) count = 1;
        for (int k = 0; k < count; ++k) {
            built.sim.tick();
            recordWaveSample();
        }
        msg = "单拍 ×" + std::to_string(count);
        refresh();
    }

    // ---------------- status / refresh ----------------
    std::string statusLine() const {
        std::string s;
        if (!simReady) {
            s = built.error.empty() ? "画布为空" : built.error;
        } else {
            s = "元件 " + std::to_string(model.components().size()) + " · 网络 " +
                std::to_string(built.nets.netCount) + " · t = " +
                std::to_string(built.sim.time()) + " 拍";
            s += (timer != 0) ? "  [运行中 " + std::to_string(ticksPerSecond()) + " 拍/秒]"
                              : "  [已暂停]";
        }
        if (sel == Sel::Comp) {
            const DigitalComponent* c = model.component(selId);
            if (c) {
                s += "    " + c->name;
                if (c->kind == Kind::Switch) s += " = " + std::to_string(c->state);
                if (c->kind == Kind::Clock)
                    s += "（半周期 " + std::to_string(c->halfPeriod) + " 拍）";
            }
        }
        if (!msg.empty()) s += "    " + msg;
        return s;
    }

    void refresh() {
        if (runBtn) gtk_button_set_label(GTK_BUTTON(runBtn), timer != 0 ? "暂停" : "运行");
        if (statusLabel) gtk_label_set_text(GTK_LABEL(statusLabel), statusLine().c_str());
        if (canvas) gtk_widget_queue_draw(canvas);
        if (waveArea) gtk_widget_queue_draw(waveArea);
    }

    void syncToolButtons() {
        syncing = true;
        for (const PaletteEntry& pe : palette) {
            gtk_toggle_button_set_active(GTK_TOGGLE_BUTTON(pe.button),
                                         tool == Tool::Place && pe.kind == placeKind);
        }
        if (wireBtn) gtk_toggle_button_set_active(GTK_TOGGLE_BUTTON(wireBtn), tool == Tool::Wire);
        syncing = false;
    }

    // ---------------- tool switching ----------------
    void enterPlace(Kind kind, int rot) {
        tool = Tool::Place;
        placeKind = kind;
        ghostRot = ((rot % 4) + 4) % 4;
        wireChain = false;
        sel = Sel::None;
        selId = -1;
        selWire = -1;
        msg = std::string("放置 ") + DigitalSchematic::kindName(kind) +
              "：点击画布放置（R 旋转，右键/Esc 取消）";
        syncToolButtons();
        refresh();
    }

    void enterWire() {
        tool = Tool::Wire;
        wireChain = false;
        sel = Sel::None;
        selId = -1;
        selWire = -1;
        msg = "画线：依次点击起点、终点（自动水平/垂直折线，右键/Esc 结束）";
        syncToolButtons();
        refresh();
    }

    void enterSelect() {
        tool = Tool::Select;
        wireChain = false;
        syncToolButtons();
        refresh();
    }

    void cancelTool() {
        if (tool == Tool::Wire && wireChain) {
            wireChain = false;
            msg = "已结束当前导线";
            refresh();
            return;
        }
        if (tool != Tool::Select) {
            enterSelect();
            msg.clear();
            refresh();
            return;
        }
        sel = Sel::None;
        selId = -1;
        selWire = -1;
        refresh();
    }

    // ---------------- selection & editing ----------------
    void selectComp(int id) {
        sel = Sel::Comp;
        selId = id;
        selWire = -1;
        refresh();
    }

    void selectWire(int idx) {
        sel = Sel::Wire;
        selWire = idx;
        selId = -1;
        refresh();
    }

    void selectNone() {
        sel = Sel::None;
        selId = -1;
        selWire = -1;
        refresh();
    }

    void toggleSwitchId(int id) {
        const DigitalComponent* c = model.component(id);
        if (!c || c->kind != Kind::Switch) return;
        if (!model.toggleSwitch(id)) return;
        const int ci = model.findComponent(id);
        if (simReady && ci >= 0 &&
            ci < static_cast<int>(built.componentSim.size())) {
            const int el = built.componentSim[static_cast<std::size_t>(ci)];
            if (el >= 0) {
                built.sim.setSource(el, c->state);
                built.sim.settle();
                recordWaveSample();
            }
        }
        msg = c->name + " = " + (c->state ? "1" : "0");
        refresh();
    }

    void placeAt(int gx, int gy) {
        const int id = model.addComponent(placeKind, gx, gy, ghostRot);
        if (id < 0) {
            msg = "无法放置：位置超出画布或已被占用";
            refresh();
            return;
        }
        const std::string name = model.component(id)->name;
        sel = Sel::Comp;
        selId = id;
        selWire = -1;
        rebuildSim();
        msg = "已放置 " + name + "（可继续点击放置，右键/Esc 取消）";
        refresh();
    }

    void handleWireClick(int gx, int gy) {
        if (!wireChain) {
            wireChain = true;
            wireStartX = gx;
            wireStartY = gy;
            msg = "画线：点击终点（自动折线，右键/Esc 结束）";
            refresh();
            return;
        }
        if (gx == wireStartX && gy == wireStartY) return;
        const std::vector<std::array<int, 4>> segs =
            routeSegments(wireStartX, wireStartY, gx, gy);
        int added = 0;
        for (const std::array<int, 4>& s : segs) {
            if (model.addWire(s[0], s[1], s[2], s[3])) ++added;
        }
        if (added > 0) {
            rebuildSim();
            msg = "已添加导线（" + std::to_string(added) + " 段）";
        } else {
            msg = "该段导线已存在";
        }
        wireStartX = gx;
        wireStartY = gy;
        refresh();
    }

    void rotateSelected() {
        if (tool == Tool::Place) {
            ghostRot = (ghostRot + 1) % 4;
            msg = "放置方向 " + std::to_string(ghostRot * 90) + "°";
            refresh();
            return;
        }
        if (sel != Sel::Comp) {
            msg = "先选中一个元件（或在放置前旋转）";
            refresh();
            return;
        }
        const DigitalComponent* c = model.component(selId);
        if (!c) return;
        const std::string name = c->name;
        if (!model.setComponentRotation(selId, c->rot + 1)) {
            msg = "旋转后超出画布或与其它元件重叠";
            refresh();
            return;
        }
        rebuildSim();
        msg = "已旋转 " + name;
        refresh();
    }

    void deleteSelected() {
        if (sel == Sel::Comp) {
            const DigitalComponent* c = model.component(selId);
            const std::string what = c ? c->name : std::string("元件");
            if (!model.removeComponent(selId)) return;
            sel = Sel::None;
            selId = -1;
            selWire = -1;
            rebuildSim();
            msg = "已删除 " + what;
            refresh();
        } else if (sel == Sel::Wire) {
            if (!model.removeWire(selWire)) return;
            sel = Sel::None;
            selWire = -1;
            rebuildSim();
            msg = "已删除导线";
            refresh();
        } else {
            msg = "先选中一个元件或导线";
            refresh();
        }
    }

    void clearAll() {
        stopTimer();
        model.clear();
        sel = Sel::None;
        selId = -1;
        selWire = -1;
        tool = Tool::Select;
        wireChain = false;
        rebuildSim();
        msg = "画布已清空";
        syncToolButtons();
        refresh();
    }

    void loadDemo(int index) {
        stopTimer();
        if (index < 0 || index >= digitalDemoCount()) index = 0;
        if (demoCombo) gtk_combo_box_set_active(GTK_COMBO_BOX(demoCombo), index);
        model = digitalDemo(index);
        sel = Sel::None;
        selId = -1;
        selWire = -1;
        tool = Tool::Select;
        wireChain = false;
        rebuildSim();
        msg = std::string("已载入示例：") + digitalDemoName(index);
        syncToolButtons();
        refresh();
    }

    // ---------------- hit testing ----------------
    bool snapVertex(double px, double py, int& gx, int& gy, bool clamp) const {
        const Geom g = geomFor(canvas);
        int x = static_cast<int>(std::lround((px - g.ox) / kCell));
        int y = static_cast<int>(std::lround((py - g.oy) / kCell));
        if (clamp) {
            x = std::max(0, std::min(DigitalSchematic::kCols, x));
            y = std::max(0, std::min(DigitalSchematic::kRows, y));
        } else if (x < 0 || x > DigitalSchematic::kCols || y < 0 ||
                   y > DigitalSchematic::kRows) {
            return false;
        }
        gx = x;
        gy = y;
        return true;
    }

    int componentIndexAt(double px, double py) const {
        const Geom g = geomFor(canvas);
        const std::vector<DigitalComponent>& comps = model.components();
        for (int i = static_cast<int>(comps.size()) - 1; i >= 0; --i) {
            const DigitalComponent& c = comps[static_cast<std::size_t>(i)];
            for (int pi = 0; pi < c.pinCount(); ++pi) {
                const DigitalPin p = c.pin(pi);
                if (std::hypot(px - (g.ox + p.x * kCell), py - (g.oy + p.y * kCell)) <= 11.0)
                    return i;
            }
            double lx = 0.0, ly = 0.0;
            screenToLocal(g.ox + c.x * kCell, g.oy + c.y * kCell, c.rot, px, py, lx, ly);
            lx /= kCell;
            ly /= kCell;
            double x0 = 0.0, x1 = 0.0, y0 = 0.0, y1 = 0.0;
            symbolBounds(c.kind, x0, x1, y0, y1);
            if (lx >= x0 && lx <= x1 && ly >= y0 && ly <= y1) return i;
        }
        return -1;
    }

    int wireIndexAt(double px, double py) const {
        const Geom g = geomFor(canvas);
        const std::vector<DigitalWire>& wires = model.wires();
        for (int i = static_cast<int>(wires.size()) - 1; i >= 0; --i) {
            const DigitalWire& w = wires[static_cast<std::size_t>(i)];
            const double d = distToSegment(px, py, g.ox + w.x1 * kCell, g.oy + w.y1 * kCell,
                                           g.ox + w.x2 * kCell, g.oy + w.y2 * kCell);
            if (d <= 6.0) return i;
        }
        return -1;
    }

    void onPress(double px, double py, guint button) {
        pointerKnown = true;
        pointerX = px;
        pointerY = py;
        if (canvas) gtk_widget_grab_focus(canvas);
        if (button == 3) {
            cancelTool();
            return;
        }
        if (button != 1) return;
        int gx = 0, gy = 0;
        if (tool == Tool::Place) {
            if (!snapVertex(px, py, gx, gy, true)) return;
            if (!snapVertex(px, py, gx, gy, false)) {
                msg = "无法放置：位置超出画布";
                refresh();
                return;
            }
            placeAt(gx, gy);
            return;
        }
        if (tool == Tool::Wire) {
            if (!snapVertex(px, py, gx, gy, false)) return;
            handleWireClick(gx, gy);
            return;
        }
        const int ci = componentIndexAt(px, py);
        if (ci >= 0) {
            const DigitalComponent& c = model.components()[static_cast<std::size_t>(ci)];
            selectComp(c.id);
            dragging = true;
            dragId = c.id;
            dragMoved = false;
            dragOrigX = c.x;
            dragOrigY = c.y;
            snapVertex(px, py, dragStartGx, dragStartGy, true);
            return;
        }
        const int wi = wireIndexAt(px, py);
        if (wi >= 0) {
            selectWire(wi);
            msg.clear();
            refresh();
            return;
        }
        selectNone();
    }

    void onMotion(double px, double py) {
        pointerKnown = true;
        pointerX = px;
        pointerY = py;
        if (dragging) {
            const DigitalComponent* c = model.component(dragId);
            if (!c) return;
            int gx = 0, gy = 0;
            snapVertex(px, py, gx, gy, true);
            const int nx = dragOrigX + (gx - dragStartGx);
            const int ny = dragOrigY + (gy - dragStartGy);
            if (nx != c->x || ny != c->y) {
                if (model.moveComponent(dragId, nx, ny)) {
                    dragMoved = true;
                    if (canvas) gtk_widget_queue_draw(canvas);
                }
            }
            return;
        }
        if (tool == Tool::Place || tool == Tool::Wire) {
            if (canvas) gtk_widget_queue_draw(canvas);
        }
    }

    void onRelease() {
        if (!dragging) return;
        dragging = false;
        const bool moved = dragMoved;
        const int id = dragId;
        dragId = -1;
        dragMoved = false;
        if (moved) {
            rebuildSim();
            msg = "已移动元件";
            refresh();
            return;
        }
        const DigitalComponent* c = model.component(id);
        if (c && c->kind == Kind::Switch) toggleSwitchId(id);
    }

    void onKey(guint keyval) {
        switch (keyval) {
        case GDK_KEY_Escape:
            cancelTool();
            break;
        case GDK_KEY_r:
        case GDK_KEY_R:
            rotateSelected();
            break;
        case GDK_KEY_Delete:
        case GDK_KEY_BackSpace:
            deleteSelected();
            break;
        case GDK_KEY_w:
        case GDK_KEY_W:
            if (tool == Tool::Wire) {
                enterSelect();
                msg.clear();
            } else {
                enterWire();
            }
            break;
        case GDK_KEY_Return:
        case GDK_KEY_KP_Enter:
            if (tool == Tool::Wire && wireChain) {
                wireChain = false;
                msg = "已完成导线";
                refresh();
            }
            break;
        case GDK_KEY_space:
            if (sel == Sel::Comp) toggleSwitchId(selId);
            break;
        default:
            break;
        }
    }

    // ---------------- drawing: schematic ----------------
    void drawJunctionDots(cairo_t* cr, const Geom& g) {
        struct V {
            int pins = 0;
            int branches = 0;
            bool endpoint = false;
            int net = -1;
        };
        const int cols = DigitalSchematic::kCols, rows = DigitalSchematic::kRows;
        std::vector<V> grid(static_cast<std::size_t>((cols + 1) * (rows + 1)));
        auto at = [&](int x, int y) -> V& {
            return grid[static_cast<std::size_t>(y * (cols + 1) + x)];
        };
        for (int ci = 0; ci < static_cast<int>(model.components().size()); ++ci) {
            const DigitalComponent& c = model.components()[static_cast<std::size_t>(ci)];
            for (int pi = 0; pi < c.pinCount(); ++pi) {
                const DigitalPin p = c.pin(pi);
                V& v = at(p.x, p.y);
                ++v.pins;
                if (built.ok && v.net < 0) v.net = built.nets.pinNetOf(ci, pi);
            }
        }
        for (int wi = 0; wi < static_cast<int>(model.wires().size()); ++wi) {
            const DigitalWire& w = model.wires()[static_cast<std::size_t>(wi)];
            const int wn = built.ok && wi < static_cast<int>(built.nets.wireNet.size())
                               ? built.nets.wireNet[static_cast<std::size_t>(wi)]
                               : -1;
            if (w.y1 == w.y2) {
                for (int x = w.x1; x <= w.x2; ++x) {
                    V& v = at(x, w.y1);
                    if (x == w.x1 || x == w.x2) {
                        v.branches += 1;
                        v.endpoint = true;
                    } else {
                        v.branches += 2;
                    }
                    if (wn >= 0 && v.net < 0) v.net = wn;
                }
            } else {
                for (int y = w.y1; y <= w.y2; ++y) {
                    V& v = at(w.x1, y);
                    if (y == w.y1 || y == w.y2) {
                        v.branches += 1;
                        v.endpoint = true;
                    } else {
                        v.branches += 2;
                    }
                    if (wn >= 0 && v.net < 0) v.net = wn;
                }
            }
        }
        for (int y = 0; y <= rows; ++y) {
            for (int x = 0; x <= cols; ++x) {
                const V& v = at(x, y);
                if (v.branches < 3 || (!v.endpoint && v.pins == 0)) continue;
                const int level = (simReady && v.net >= 0) ? built.sim.netValue(v.net) : -2;
                const Color col = level == -2 ? kWireIdle : stateColor(level);
                setColor(cr, col);
                cairo_arc(cr, g.ox + x * kCell, g.oy + y * kCell, 4.0, 0.0, 2.0 * kPi);
                cairo_fill(cr);
            }
        }
    }

    void drawComponent(cairo_t* cr, const DigitalComponent& c, double ax, double ay, int ci,
                       bool withState) {
        int ledLevel = -2;
        if (withState && simReady && ci >= 0 && ci < static_cast<int>(model.components().size())) {
            const int net = built.nets.pinNetOf(ci, 0);
            if (net >= 0) ledLevel = built.sim.netValue(net);
        }
        cairo_save(cr);
        cairo_translate(cr, ax, ay);
        cairo_rotate(cr, c.rot * kPi / 2.0);
        switch (c.kind) {
        case Kind::Switch: drawSwitch(cr, c); break;
        case Kind::Clock: drawClock(cr, c); break;
        case Kind::Led: drawLed(cr, c, ledLevel); break;
        case Kind::DFlipFlop: drawDff(cr, c); break;
        case Kind::Not:
        case Kind::And:
        case Kind::Or:
        case Kind::Nand:
        case Kind::Nor:
        case Kind::Xor:
        case Kind::Xnor: drawGate(cr, c.kind, c.name); break;
        }
        cairo_restore(cr);

        // pin end circles coloured by net state
        for (int pi = 0; pi < c.pinCount(); ++pi) {
            const DigitalPin p = c.pin(pi);
            const double px = ax - c.x * kCell + p.x * kCell;
            const double py = ay - c.y * kCell + p.y * kCell;
            int level = -2;
            if (withState && simReady && ci >= 0 && ci < static_cast<int>(model.components().size())) {
                const int net = built.nets.pinNetOf(ci, pi);
                if (net >= 0) level = built.sim.netValue(net);
            }
            cairo_arc(cr, px, py, 2.8, 0.0, 2.0 * kPi);
            if (level != -2)
                setColor(cr, stateColor(level));
            else
                setColor(cr, kPaper);
            cairo_fill_preserve(cr);
            setColor(cr, kInk);
            cairo_set_line_width(cr, 1.1);
            cairo_stroke(cr);
        }
    }

    void drawSelectionBox(cairo_t* cr, const DigitalComponent& c, const Geom& g) {
        double x0 = 0.0, x1 = 0.0, y0 = 0.0, y1 = 0.0;
        symbolBounds(c.kind, x0, x1, y0, y1);
        const double ax = g.ox + c.x * kCell, ay = g.oy + c.y * kCell;
        const double cx[4] = {x0, x1, x1, x0};
        const double cy[4] = {y0, y0, y1, y1};
        double sx[4], sy[4];
        for (int i = 0; i < 4; ++i) {
            localToScreen(ax, ay, c.rot, cx[i] * kCell, cy[i] * kCell, sx[i], sy[i]);
        }
        cairo_save(cr);
        cairo_set_dash(cr, nullptr, 0, 0.0);
        setColor(cr, kSelect);
        cairo_set_line_width(cr, 1.7);
        cairo_move_to(cr, sx[0], sy[0]);
        for (int i = 1; i < 4; ++i) cairo_line_to(cr, sx[i], sy[i]);
        cairo_close_path(cr);
        cairo_stroke(cr);
        // corner handles
        for (int i = 0; i < 4; ++i) {
            cairo_rectangle(cr, sx[i] - 3.0, sy[i] - 3.0, 6.0, 6.0);
            setColor(cr, kPaper);
            cairo_fill_preserve(cr);
            setColor(cr, kSelect);
            cairo_set_line_width(cr, 1.3);
            cairo_stroke(cr);
        }
        cairo_restore(cr);
    }

    void draw(GtkWidget* w, cairo_t* cr) {
        const int W = gtk_widget_get_allocated_width(w);
        const int H = gtk_widget_get_allocated_height(w);
        setColor(cr, kPaper);
        cairo_paint(cr);
        if (W <= 4 || H <= 4) return;
        const Geom g = geomFor(w);
        const double gw = DigitalSchematic::kCols * kCell;
        const double gh = DigitalSchematic::kRows * kCell;

        // sheet border + grid dots
        cairo_rectangle(cr, g.ox - 10.0, g.oy - 10.0, gw + 20.0, gh + 20.0);
        setColor(cr, Color{0.86, 0.84, 0.78});
        cairo_set_line_width(cr, 1.0);
        cairo_stroke(cr);
        setColor(cr, kGridDot);
        for (int gy = 0; gy <= DigitalSchematic::kRows; ++gy) {
            for (int gx = 0; gx <= DigitalSchematic::kCols; ++gx) {
                cairo_new_sub_path(cr);
                cairo_arc(cr, g.ox + gx * kCell, g.oy + gy * kCell, 1.05, 0.0, 2.0 * kPi);
            }
        }
        cairo_fill(cr);

        // wires (coloured by logic state)
        const std::vector<DigitalWire>& wires = model.wires();
        for (int wi = 0; wi < static_cast<int>(wires.size()); ++wi) {
            const DigitalWire& wr = wires[static_cast<std::size_t>(wi)];
            const double x1 = g.ox + wr.x1 * kCell, y1 = g.oy + wr.y1 * kCell;
            const double x2 = g.ox + wr.x2 * kCell, y2 = g.oy + wr.y2 * kCell;
            const bool selected = sel == Sel::Wire && selWire == wi;
            if (selected) {
                setColorA(cr, kSelect, 0.35);
                cairo_set_line_width(cr, 9.0);
                cairo_set_line_cap(cr, CAIRO_LINE_CAP_ROUND);
                cairo_move_to(cr, x1, y1);
                cairo_line_to(cr, x2, y2);
                cairo_stroke(cr);
            }
            int level = -2;
            if (simReady && wi < static_cast<int>(built.nets.wireNet.size())) {
                const int net = built.nets.wireNet[static_cast<std::size_t>(wi)];
                if (net >= 0) level = built.sim.netValue(net);
            }
            setColor(cr, level == -2 ? kWireIdle : stateColor(level));
            cairo_set_line_width(cr, selected ? 3.0 : 2.4);
            cairo_set_line_cap(cr, CAIRO_LINE_CAP_ROUND);
            cairo_move_to(cr, x1, y1);
            cairo_line_to(cr, x2, y2);
            cairo_stroke(cr);
        }
        drawJunctionDots(cr, g);

        // components
        const std::vector<DigitalComponent>& comps = model.components();
        for (int ci = 0; ci < static_cast<int>(comps.size()); ++ci) {
            const DigitalComponent& c = comps[static_cast<std::size_t>(ci)];
            drawComponent(cr, c, g.ox + c.x * kCell, g.oy + c.y * kCell, ci, true);
        }
        if (sel == Sel::Comp) {
            const DigitalComponent* c = model.component(selId);
            if (c) drawSelectionBox(cr, *c, g);
        }

        // ghost symbol while placing
        if (tool == Tool::Place && pointerKnown) {
            int gx = 0, gy = 0;
            snapVertex(pointerX, pointerY, gx, gy, true);
            const bool can = model.canPlace(placeKind, gx, gy, ghostRot);
            DigitalComponent ghost;
            ghost.kind = placeKind;
            ghost.x = gx;
            ghost.y = gy;
            ghost.rot = ghostRot;
            ghost.state = 0;
            ghost.halfPeriod = 2;
            ghost.name = std::string(DigitalSchematic::kindPrefix(placeKind)) + "?";
            cairo_push_group(cr);
            drawComponent(cr, ghost, g.ox + gx * kCell, g.oy + gy * kCell, -1, false);
            cairo_pop_group_to_source(cr);
            cairo_paint_with_alpha(cr, 0.55);
            // footprint frame / anchor marker
            double x0 = 0.0, x1 = 0.0, y0 = 0.0, y1 = 0.0;
            symbolBounds(placeKind, x0, x1, y0, y1);
            double sx[4], sy[4];
            const double ax = g.ox + gx * kCell, ay = g.oy + gy * kCell;
            const double cx[4] = {x0, x1, x1, x0};
            const double cy[4] = {y0, y0, y1, y1};
            for (int i = 0; i < 4; ++i)
                localToScreen(ax, ay, ghostRot, cx[i] * kCell, cy[i] * kCell, sx[i], sy[i]);
            cairo_set_dash(cr, nullptr, 0, 0.0);
            setColor(cr, can ? kPreview : kBad);
            cairo_set_line_width(cr, 1.4);
            cairo_move_to(cr, sx[0], sy[0]);
            for (int i = 1; i < 4; ++i) cairo_line_to(cr, sx[i], sy[i]);
            cairo_close_path(cr);
            cairo_stroke(cr);
            cairo_arc(cr, ax, ay, 4.0, 0.0, 2.0 * kPi);
            setColorA(cr, can ? kPreview : kBad, 0.85);
            cairo_fill(cr);
        }

        // wire preview / cursor snap
        if (tool == Tool::Wire && pointerKnown) {
            int gx = 0, gy = 0;
            snapVertex(pointerX, pointerY, gx, gy, true);
            const double hx = g.ox + gx * kCell, hy = g.oy + gy * kCell;
            cairo_set_dash(cr, nullptr, 0, 0.0);
            if (wireChain) {
                const std::vector<std::array<int, 4>> segs =
                    routeSegments(wireStartX, wireStartY, gx, gy);
                setColorA(cr, kPreview, 0.85);
                cairo_set_line_width(cr, 2.2);
                cairo_set_line_cap(cr, CAIRO_LINE_CAP_ROUND);
                for (const std::array<int, 4>& s : segs) {
                    cairo_move_to(cr, g.ox + s[0] * kCell, g.oy + s[1] * kCell);
                    cairo_line_to(cr, g.ox + s[2] * kCell, g.oy + s[3] * kCell);
                    cairo_stroke(cr);
                }
                const double sx0 = g.ox + wireStartX * kCell, sy0 = g.oy + wireStartY * kCell;
                setColor(cr, kPreview);
                cairo_arc(cr, sx0, sy0, 4.2, 0.0, 2.0 * kPi);
                cairo_fill(cr);
                cairo_arc(cr, hx, hy, 4.6, 0.0, 2.0 * kPi);
                cairo_set_line_width(cr, 1.6);
                cairo_stroke(cr);
            } else {
                setColor(cr, kPreview);
                cairo_set_line_width(cr, 1.5);
                cairo_arc(cr, hx, hy, 4.0, 0.0, 2.0 * kPi);
                cairo_stroke(cr);
                cairo_move_to(cr, hx - 7.0, hy);
                cairo_line_to(cr, hx + 7.0, hy);
                cairo_move_to(cr, hx, hy - 7.0);
                cairo_line_to(cr, hx, hy + 7.0);
                cairo_stroke(cr);
            }
        }
    }

    // ---------------- drawing: timing diagram ----------------
    void drawWave(GtkWidget* w, cairo_t* cr) {
        const int W = gtk_widget_get_allocated_width(w);
        const int H = gtk_widget_get_allocated_height(w);
        cairo_set_source_rgb(cr, 0.995, 0.993, 0.982);
        cairo_paint(cr);
        if (W <= 4 || H <= 4) return;
        cairo_rectangle(cr, 0.5, 0.5, W - 1.0, H - 1.0);
        setColor(cr, Color{0.80, 0.78, 0.72});
        cairo_set_line_width(cr, 1.0);
        cairo_stroke(cr);
        if (waveRows.empty() || !simReady) {
            drawText(cr, 12.0, H * 0.5 + 4.0, "时序波形：放置开关 / 时钟 / D 触发器 / LED 后显示",
                     Color{0.45, 0.45, 0.45}, 10.5, false, Align::Left);
            return;
        }
        const double left = 72.0;
        const double right = 10.0;
        const double top = 18.0;
        const double bottom = 6.0;
        const double plotX = left;
        const double plotW = std::max(40.0, static_cast<double>(W) - left - right);
        const int rows = static_cast<int>(waveRows.size());
        const double rowH = (static_cast<double>(H) - top - bottom) / static_cast<double>(rows);
        const int nSamples = static_cast<int>(waveSamples.size());
        const int window = std::min(kWaveCapacity, std::max(24, nSamples));
        const int visible = std::min(nSamples, window);
        const double cellW = plotW / static_cast<double>(window);
        for (int r = 0; r < rows; ++r) {
            const double yMid = top + (static_cast<double>(r) + 0.5) * rowH;
            const double yHi = yMid - rowH * 0.30;
            const double yLo = yMid + rowH * 0.30;
            // row background + separator
            if (r > 0) {
                setColor(cr, Color{0.90, 0.89, 0.85});
                cairo_set_line_width(cr, 0.8);
                cairo_move_to(cr, 4.0, top + r * rowH);
                cairo_line_to(cr, W - 4.0, top + r * rowH);
                cairo_stroke(cr);
            }
            if (r < static_cast<int>(waveRows.size())) {
                const std::string& label = waveRows[static_cast<std::size_t>(r)].label;
                drawText(cr, 8.0, yMid + 3.5, label, kText, 9.5, false, Align::Left);
            }
            // faint high/low guides
            setColor(cr, Color{0.93, 0.925, 0.89});
            cairo_set_line_width(cr, 0.7);
            cairo_move_to(cr, plotX, yHi);
            cairo_line_to(cr, plotX + plotW, yHi);
            cairo_move_to(cr, plotX, yLo);
            cairo_line_to(cr, plotX + plotW, yLo);
            cairo_stroke(cr);
            if (nSamples == 0) continue;
            const int startIdx = nSamples - visible;
            double prevY = 0.0;
            for (int k = 0; k < visible; ++k) {
                const int v = waveSamples[static_cast<std::size_t>(startIdx + k)]
                                             [static_cast<std::size_t>(r)];
                const double x = W - right - static_cast<double>(visible - k) * cellW;
                const double y = v == 1 ? yHi : (v == 0 ? yLo : yMid);
                const Color col = stateColor(v);
                setColor(cr, col);
                cairo_set_line_width(cr, 1.8);
                if (k > 0 && std::fabs(prevY - y) > 0.01) {
                    cairo_move_to(cr, x, prevY);
                    cairo_line_to(cr, x, y);
                    cairo_stroke(cr);
                }
                if (v == -1) {
                    setColorA(cr, col, 0.55);
                    cairo_set_line_width(cr, 1.2);
                }
                cairo_move_to(cr, x, y);
                cairo_line_to(cr, x + cellW, y);
                cairo_stroke(cr);
                prevY = y;
            }
        }
        // tick counter in the top margin of the plot
        const std::string tLabel = "t=" + std::to_string(built.sim.time()) + " 拍";
        drawText(cr, W - right - 2.0, 12.5, tLabel, Color{0.40, 0.38, 0.35}, 8.5, false,
                 Align::Right);
    }

    // ---------------- GTK callbacks ----------------
    static gboolean cbTimer(gpointer data) {
        return static_cast<Impl*>(data)->onTimer();
    }
    static void cbPalette(GtkToggleButton* btn, gpointer data) {
        Impl* self = static_cast<Impl*>(data);
        if (self->syncing) return;
        const Kind kind = static_cast<Kind>(
            GPOINTER_TO_INT(g_object_get_data(G_OBJECT(btn), "dk")));
        if (gtk_toggle_button_get_active(btn)) {
            self->enterPlace(kind, 0);
        } else if (self->tool == Tool::Place && self->placeKind == kind) {
            self->enterSelect();
            self->msg.clear();
            self->refresh();
        }
    }
    static void cbWireToggled(GtkToggleButton* btn, gpointer data) {
        Impl* self = static_cast<Impl*>(data);
        if (self->syncing) return;
        if (gtk_toggle_button_get_active(btn)) {
            self->enterWire();
        } else if (self->tool == Tool::Wire) {
            self->enterSelect();
            self->msg.clear();
            self->refresh();
        }
    }
    static void cbRotate(GtkWidget* /*w*/, gpointer data) {
        static_cast<Impl*>(data)->rotateSelected();
    }
    static void cbDelete(GtkWidget* /*w*/, gpointer data) {
        static_cast<Impl*>(data)->deleteSelected();
    }
    static void cbClear(GtkWidget* /*w*/, gpointer data) {
        static_cast<Impl*>(data)->clearAll();
    }
    static void cbLoadDemo(GtkWidget* /*w*/, gpointer data) {
        Impl* self = static_cast<Impl*>(data);
        const int idx = self->demoCombo ? gtk_combo_box_get_active(GTK_COMBO_BOX(self->demoCombo))
                                        : 0;
        self->loadDemo(idx < 0 ? 0 : idx);
    }
    static void cbRun(GtkWidget* /*w*/, gpointer data) {
        Impl* self = static_cast<Impl*>(data);
        if (self->timer != 0)
            self->pauseLive();
        else
            self->startLive();
    }
    static void cbStep(GtkWidget* /*w*/, gpointer data) {
        static_cast<Impl*>(data)->stepTicks(1);
    }
    static void cbReset(GtkWidget* /*w*/, gpointer data) {
        static_cast<Impl*>(data)->resetSim();
    }
    static gboolean cbDraw(GtkWidget* w, cairo_t* cr, gpointer data) {
        static_cast<Impl*>(data)->draw(w, cr);
        return TRUE;
    }
    static gboolean cbWaveDraw(GtkWidget* w, cairo_t* cr, gpointer data) {
        static_cast<Impl*>(data)->drawWave(w, cr);
        return TRUE;
    }
    static gboolean cbPress(GtkWidget* /*w*/, GdkEventButton* ev, gpointer data) {
        Impl* self = static_cast<Impl*>(data);
        if (ev->type != GDK_BUTTON_PRESS) return FALSE;
        self->onPress(ev->x, ev->y, ev->button);
        return TRUE;
    }
    static gboolean cbRelease(GtkWidget* /*w*/, GdkEventButton* ev, gpointer data) {
        Impl* self = static_cast<Impl*>(data);
        if (ev->button != 1) return FALSE;
        self->onRelease();
        return TRUE;
    }
    static gboolean cbMotion(GtkWidget* /*w*/, GdkEventMotion* ev, gpointer data) {
        static_cast<Impl*>(data)->onMotion(ev->x, ev->y);
        return TRUE;
    }
    static gboolean cbKey(GtkWidget* /*w*/, GdkEventKey* ev, gpointer data) {
        static_cast<Impl*>(data)->onKey(ev->keyval);
        return TRUE;
    }
    static gboolean cbLeave(GtkWidget* /*w*/, GdkEventCrossing* /*ev*/, gpointer data) {
        Impl* self = static_cast<Impl*>(data);
        self->pointerKnown = false;
        if (self->canvas) gtk_widget_queue_draw(self->canvas);
        return FALSE;
    }

    // ---------------- scripted helpers ----------------
    bool setSwitchByIndex(int ordinal, int value) {
        int seen = 0;
        for (int ci = 0; ci < static_cast<int>(model.components().size()); ++ci) {
            const DigitalComponent& c = model.components()[static_cast<std::size_t>(ci)];
            if (c.kind != Kind::Switch) continue;
            if (seen == ordinal) {
                const int id = c.id;
                if (!model.setSwitchState(id, value ? 1 : 0)) return false;
                const DigitalComponent* c2 = model.component(id);
                if (simReady && ci < static_cast<int>(built.componentSim.size())) {
                    const int el = built.componentSim[static_cast<std::size_t>(ci)];
                    if (el >= 0) {
                        built.sim.setSource(el, c2->state);
                        built.sim.settle();
                        recordWaveSample();
                    }
                }
                msg = c2->name + " = " + (c2->state ? "1" : "0");
                refresh();
                return true;
            }
            ++seen;
        }
        return false;
    }
};

// ============================================================================
// DigitalPage facade
// ============================================================================

DigitalPage::DigitalPage() : impl_(new Impl()) { impl_->init(); }
DigitalPage::~DigitalPage() = default;

GtkWidget* DigitalPage::widget() const { return impl_->page; }

void DigitalPage::startLive() { impl_->startLive(); }
void DigitalPage::pauseLive() { impl_->pauseLive(); }
void DigitalPage::resetSim() { impl_->resetSim(); }
void DigitalPage::stepTicks(int count) { impl_->stepTicks(count); }
void DigitalPage::loadDemo(int index) { impl_->loadDemo(index < 0 ? 0 : index); }

bool DigitalPage::setSwitchByIndex(int switchOrdinal, int value) {
    return impl_->setSwitchByIndex(switchOrdinal, value);
}

int DigitalPage::switchCount() const {
    int n = 0;
    for (const DigitalComponent& c : impl_->model.components())
        if (c.kind == Kind::Switch) ++n;
    return n;
}

void DigitalPage::setSpeedIndex(int index) {
    if (!impl_->speedCombo) return;
    if (index < 0 || index >= 6) return;
    gtk_combo_box_set_active(GTK_COMBO_BOX(impl_->speedCombo), index);
}

bool DigitalPage::selectComponentByIndex(int index) {
    if (index < 0 || index >= static_cast<int>(impl_->model.components().size())) return false;
    impl_->sel = Impl::Sel::Comp;
    impl_->selId = impl_->model.components()[static_cast<std::size_t>(index)].id;
    impl_->selWire = -1;
    impl_->msg.clear();
    impl_->refresh();
    return true;
}

std::string DigitalPage::statusText() const { return impl_->statusLine(); }

int DigitalPage::componentCount() const {
    return static_cast<int>(impl_->model.components().size());
}

} // namespace gui
} // namespace cao2
