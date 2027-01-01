/** @file src/schematic_view.cpp
 *  @brief Interactive schematic editor + live animation page (GTK3)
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
#include "schematic_view.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <map>
#include <string>
#include <vector>

#include "backend.hpp"
#include "cao2/circuit/spice.hpp"
#include "schematic.hpp"

namespace cao2 {
namespace gui {

namespace {

using Kind = SchematicComponent::Kind;

constexpr double kCell = 44.0;
constexpr double kPi = 3.14159265358979323846;

struct Geom {
    double ox = 0.0;
    double oy = 0.0;
};

Geom geomFor(GtkWidget* canvas) {
    int w = canvas ? gtk_widget_get_allocated_width(canvas) : 0;
    int h = canvas ? gtk_widget_get_allocated_height(canvas) : 0;
    if (w <= 1) w = 900;
    if (h <= 1) h = 480;
    const double gw = Schematic::kCols * kCell;
    const double gh = Schematic::kRows * kCell;
    Geom g;
    g.ox = std::round((static_cast<double>(w) - gw) * 0.5);
    g.oy = std::round((static_cast<double>(h) - gh) * 0.5);
    return g;
}

std::string formatSi(double v, const char* unit) {
    if (!std::isfinite(v)) return "?";
    const double a = std::fabs(v);
    const char* prefix = "";
    double s = v;
    if (a >= 1e9) {
        prefix = " G";
        s = v / 1e9;
    } else if (a >= 1e6) {
        prefix = " M";
        s = v / 1e6;
    } else if (a >= 1e3) {
        prefix = " k";
        s = v / 1e3;
    } else if (a >= 1.0 || a == 0.0) {
        prefix = " ";
        s = v;
    } else if (a >= 1e-3) {
        prefix = " m";
        s = v / 1e-3;
    } else if (a >= 1e-6) {
        prefix = " µ";
        s = v / 1e-6;
    } else if (a >= 1e-9) {
        prefix = " n";
        s = v / 1e-9;
    } else {
        prefix = " p";
        s = v / 1e-12;
    }
    char buf[56];
    std::snprintf(buf, sizeof(buf), "%.4g%s%s", s, prefix, unit);
    return std::string(buf);
}

void setFont(cairo_t* cr, double size, bool bold) {
    cairo_select_font_face(cr, "Sans", CAIRO_FONT_SLANT_NORMAL,
                           bold ? CAIRO_FONT_WEIGHT_BOLD : CAIRO_FONT_WEIGHT_NORMAL);
    cairo_set_font_size(cr, size);
}

void drawText(cairo_t* cr, double x, double y, const std::string& text, double r, double g,
              double b, double size, bool bold, bool center) {
    if (text.empty()) return;
    setFont(cr, size, bold);
    cairo_set_source_rgb(cr, r, g, b);
    cairo_text_extents_t te;
    cairo_text_extents(cr, text.c_str(), &te);
    const double tx = center ? x - te.width * 0.5 - te.x_bearing : x;
    cairo_move_to(cr, tx, y);
    cairo_show_text(cr, text.c_str());
    cairo_new_path(cr);
}

void drawGround(cairo_t* cr, double x, double y) {
    cairo_set_source_rgb(cr, 0.13, 0.15, 0.18);
    cairo_set_line_width(cr, 1.8);
    cairo_set_line_cap(cr, CAIRO_LINE_CAP_ROUND);
    cairo_move_to(cr, x, y);
    cairo_line_to(cr, x, y + 9.0);
    cairo_move_to(cr, x - 9.0, y + 9.0);
    cairo_line_to(cr, x + 9.0, y + 9.0);
    cairo_move_to(cr, x - 6.0, y + 13.0);
    cairo_line_to(cr, x + 6.0, y + 13.0);
    cairo_move_to(cr, x - 3.0, y + 17.0);
    cairo_line_to(cr, x + 3.0, y + 17.0);
    cairo_stroke(cr);
}

// Draws a two-terminal symbol in local coordinates: pin A at (0, 0), pin B
// at (kCell, 0), rotated to the actual pin direction.
void drawSymbol(cairo_t* cr, const SchematicComponent& c, double ax, double ay, double bx,
                double by) {
    const double L = kCell;
    const double inkR = 0.13, inkG = 0.15, inkB = 0.18;
    cairo_save(cr);
    cairo_translate(cr, ax, ay);
    cairo_rotate(cr, std::atan2(by - ay, bx - ax));
    const double unitScale = L / 36.0;  // geometry below is authored on a 36 px pin pitch
    cairo_scale(cr, unitScale, unitScale);
    const double L36 = 36.0;
    cairo_set_line_cap(cr, CAIRO_LINE_CAP_ROUND);
    cairo_set_line_join(cr, CAIRO_LINE_JOIN_ROUND);

    switch (c.kind) {
    case Kind::Resistor: {
        cairo_set_source_rgb(cr, inkR, inkG, inkB);
        cairo_set_line_width(cr, 1.8);
        cairo_move_to(cr, 0.0, 0.0);
        cairo_line_to(cr, 8.0, 0.0);
        cairo_move_to(cr, 28.0, 0.0);
        cairo_line_to(cr, L36, 0.0);
        cairo_stroke(cr);
        cairo_rectangle(cr, 8.0, -6.0, 20.0, 12.0);
        cairo_set_source_rgb(cr, 1.0, 1.0, 1.0);
        cairo_fill_preserve(cr);
        cairo_set_source_rgb(cr, inkR, inkG, inkB);
        cairo_stroke(cr);
        break;
    }
    case Kind::Capacitor: {
        cairo_set_source_rgb(cr, inkR, inkG, inkB);
        cairo_set_line_width(cr, 1.8);
        cairo_move_to(cr, 0.0, 0.0);
        cairo_line_to(cr, 15.0, 0.0);
        cairo_move_to(cr, 21.0, 0.0);
        cairo_line_to(cr, L36, 0.0);
        cairo_stroke(cr);
        cairo_set_line_width(cr, 2.4);
        cairo_move_to(cr, 15.0, -9.0);
        cairo_line_to(cr, 15.0, 9.0);
        cairo_move_to(cr, 21.0, -9.0);
        cairo_line_to(cr, 21.0, 9.0);
        cairo_stroke(cr);
        break;
    }
    case Kind::Inductor: {
        cairo_set_source_rgb(cr, inkR, inkG, inkB);
        cairo_set_line_width(cr, 1.8);
        cairo_move_to(cr, 0.0, 0.0);
        cairo_line_to(cr, 7.0, 0.0);
        cairo_move_to(cr, 29.0, 0.0);
        cairo_line_to(cr, L36, 0.0);
        cairo_stroke(cr);
        cairo_move_to(cr, 7.0, 0.0);
        for (int k = 0; k < 4; ++k) {
            for (int u = 1; u <= 8; ++u) {
                const double frac = static_cast<double>(u) / 8.0;
                const double sx = 7.0 + 5.5 * static_cast<double>(k) + 5.5 * frac;
                const double sy = -7.0 * std::sin(kPi * frac);
                cairo_line_to(cr, sx, sy);
            }
        }
        cairo_stroke(cr);
        break;
    }
    case Kind::VoltageSource: {
        cairo_set_source_rgb(cr, inkR, inkG, inkB);
        cairo_set_line_width(cr, 1.8);
        cairo_move_to(cr, 0.0, 0.0);
        cairo_line_to(cr, 7.0, 0.0);
        cairo_move_to(cr, 29.0, 0.0);
        cairo_line_to(cr, L36, 0.0);
        cairo_stroke(cr);
        cairo_arc(cr, 18.0, 0.0, 11.0, 0.0, 2.0 * kPi);
        cairo_set_source_rgb(cr, 1.0, 1.0, 1.0);
        cairo_fill_preserve(cr);
        cairo_set_source_rgb(cr, inkR, inkG, inkB);
        cairo_stroke(cr);
        // "+" on the pin A side, "-" on the pin B side
        cairo_move_to(cr, 11.0, 0.0);
        cairo_line_to(cr, 16.0, 0.0);
        cairo_move_to(cr, 13.5, -2.5);
        cairo_line_to(cr, 13.5, 2.5);
        cairo_move_to(cr, 21.0, 0.0);
        cairo_line_to(cr, 25.0, 0.0);
        cairo_stroke(cr);
        break;
    }
    case Kind::CurrentSource: {
        cairo_set_source_rgb(cr, inkR, inkG, inkB);
        cairo_set_line_width(cr, 1.8);
        cairo_move_to(cr, 0.0, 0.0);
        cairo_line_to(cr, 7.0, 0.0);
        cairo_move_to(cr, 29.0, 0.0);
        cairo_line_to(cr, L36, 0.0);
        cairo_stroke(cr);
        cairo_arc(cr, 18.0, 0.0, 11.0, 0.0, 2.0 * kPi);
        cairo_set_source_rgb(cr, 1.0, 1.0, 1.0);
        cairo_fill_preserve(cr);
        cairo_set_source_rgb(cr, inkR, inkG, inkB);
        cairo_stroke(cr);
        // arrow from pin A to pin B
        cairo_move_to(cr, 11.5, 0.0);
        cairo_line_to(cr, 24.0, 0.0);
        cairo_move_to(cr, 24.0, 0.0);
        cairo_line_to(cr, 19.5, -4.0);
        cairo_move_to(cr, 24.0, 0.0);
        cairo_line_to(cr, 19.5, 4.0);
        cairo_stroke(cr);
        break;
    }
    case Kind::Diode: {
        cairo_set_source_rgb(cr, inkR, inkG, inkB);
        cairo_set_line_width(cr, 1.8);
        cairo_move_to(cr, 0.0, 0.0);
        cairo_line_to(cr, 11.0, 0.0);
        cairo_move_to(cr, 25.0, 0.0);
        cairo_line_to(cr, L36, 0.0);
        cairo_stroke(cr);
        cairo_move_to(cr, 11.0, -7.0);
        cairo_line_to(cr, 11.0, 7.0);
        cairo_line_to(cr, 25.0, 0.0);
        cairo_close_path(cr);
        cairo_set_source_rgb(cr, 1.0, 1.0, 1.0);
        cairo_fill_preserve(cr);
        cairo_set_source_rgb(cr, inkR, inkG, inkB);
        cairo_stroke(cr);
        cairo_set_line_width(cr, 2.4);
        cairo_move_to(cr, 25.0, -7.0);
        cairo_line_to(cr, 25.0, 7.0);
        cairo_stroke(cr);
        break;
    }
    case Kind::Ground:
        break;
    }
    cairo_restore(cr);
}

constexpr int kGateKindCount = 12;

GateKind gateKindFromIndex(int idx) {
    static const GateKind kGates[] = {GateKind::Not,     GateKind::And,   GateKind::Or,
                                      GateKind::Nand,    GateKind::Nor,   GateKind::Xor,
                                      GateKind::Xnor,    GateKind::SrLatch, GateKind::DLatch,
                                      GateKind::DFlop,   GateKind::JKFlop, GateKind::TFlop};
    if (idx < 0 || idx >= kGateKindCount) return GateKind::And;
    return kGates[idx];
}

GateModel gateModelFromIndex(int idx) {
    static const GateModel kModels[] = {GateModel::Ideal, GateModel::Cmos, GateModel::Bjt};
    if (idx < 0 || idx >= 3) return GateModel::Cmos;
    return kModels[idx];
}

// ---- gate chip glyph (drawn on a 40 px pin pitch, scaled to the grid cell) ----
void gateBodyFill(cairo_t* cr, double fr, double fg, double fb) {
    cairo_set_source_rgb(cr, fr, fg, fb);
    cairo_fill_preserve(cr);
    cairo_set_source_rgb(cr, 0.13, 0.16, 0.20);
    cairo_stroke(cr);
}

void gateAndBody(cairo_t* cr) {
    cairo_move_to(cr, -20.0, -40.0);
    cairo_line_to(cr, 0.0, -40.0);
    cairo_curve_to(cr, 24.0, -38.0, 24.0, 38.0, 0.0, 40.0);
    cairo_line_to(cr, -20.0, 40.0);
    cairo_close_path(cr);
}

void gateOrBody(cairo_t* cr) {
    cairo_move_to(cr, -26.0, -40.0);
    cairo_curve_to(cr, -8.0, -40.0, -8.0, 40.0, -26.0, 40.0);
    cairo_curve_to(cr, 0.0, 40.0, 18.0, 24.0, 28.0, 0.0);
    cairo_curve_to(cr, 18.0, -24.0, 0.0, -40.0, -26.0, -40.0);
    cairo_close_path(cr);
}

void drawGateChip(cairo_t* cr, const SchematicGate& g, double cx, double cy, double cell,
                  double fr, double fg, double fb) {
    const double s = cell / 40.0;
    cairo_save(cr);
    cairo_translate(cr, cx, cy);
    cairo_scale(cr, s, s);
    cairo_set_line_cap(cr, CAIRO_LINE_CAP_ROUND);
    cairo_set_line_join(cr, CAIRO_LINE_JOIN_ROUND);
    cairo_set_line_width(cr, 1.7);
    cairo_set_source_rgb(cr, 0.13, 0.16, 0.20);
    if (g.kind == GateKind::Not) {
        cairo_move_to(cr, -40.0, 0.0);
        cairo_line_to(cr, -18.0, 0.0);
        cairo_move_to(cr, 27.0, 0.0);
        cairo_line_to(cr, 40.0, 0.0);
        cairo_stroke(cr);
        cairo_move_to(cr, -18.0, -30.0);
        cairo_line_to(cr, -18.0, 30.0);
        cairo_line_to(cr, 16.0, 0.0);
        cairo_close_path(cr);
        gateBodyFill(cr, fr, fg, fb);
        cairo_arc(cr, 22.0, 0.0, 5.0, 0.0, 2.0 * kPi);
        gateBodyFill(cr, fr, fg, fb);
        cairo_restore(cr);
        return;
    }
    if (g.sequential()) {
        // rectangular IC body with pin stubs, clock triangle and pin labels
        auto localY = [&](int pin) {
            return static_cast<double>((g.pinY(pin) - g.y - 1) * 40);
        };
        cairo_set_source_rgb(cr, 0.13, 0.16, 0.20);
        for (int p = 0; p < g.pinCount(); ++p) {
            const double py = localY(p);
            const bool right = p >= g.mainOutPin();
            cairo_move_to(cr, right ? 28.0 : -40.0, py);
            cairo_line_to(cr, right ? 40.0 : -28.0, py);
        }
        cairo_stroke(cr);
        cairo_rectangle(cr, -28.0, -40.0, 56.0, 80.0);
        gateBodyFill(cr, fr, fg, fb);
        const bool hasClock = g.kind == GateKind::DFlop || g.kind == GateKind::JKFlop ||
                              g.kind == GateKind::TFlop;
        if (hasClock) {
            cairo_move_to(cr, -28.0, -6.0);
            cairo_line_to(cr, -19.0, 0.0);
            cairo_line_to(cr, -28.0, 6.0);
            cairo_close_path(cr);
            gateBodyFill(cr, fr, fg, fb);
        }
        const char* leftLabel = nullptr;
        const char* bottomLabel = nullptr;
        switch (g.kind) {
        case GateKind::SrLatch: leftLabel = "S"; bottomLabel = "R"; break;
        case GateKind::DLatch: leftLabel = "D"; bottomLabel = "EN"; break;
        case GateKind::DFlop: leftLabel = "D"; break;
        case GateKind::JKFlop: leftLabel = "J"; bottomLabel = "K"; break;
        case GateKind::TFlop: leftLabel = "T"; break;
        default: break;
        }
        if (leftLabel) drawText(cr, -20.0, -36.5, leftLabel, 0.13, 0.16, 0.20, 12.0, true, true);
        if (bottomLabel)
            drawText(cr, -20.0, 36.5, bottomLabel, 0.13, 0.16, 0.20, 12.0, true, true);
        drawText(cr, 20.0, -36.5, "Q", 0.13, 0.16, 0.20, 12.0, true, true);
        drawText(cr, 20.0, 36.5, "Q\u0304", 0.13, 0.16, 0.20, 12.0, true, true);
        cairo_restore(cr);
        return;
    }
    const bool orShape =
        g.kind == GateKind::Or || g.kind == GateKind::Nor || g.kind == GateKind::Xor ||
        g.kind == GateKind::Xnor;
    const bool xorShape = g.kind == GateKind::Xor || g.kind == GateKind::Xnor;
    const bool bubble = g.kind == GateKind::Nand || g.kind == GateKind::Nor;
    // input / output pin stubs
    cairo_move_to(cr, -40.0, -40.0);
    cairo_line_to(cr, orShape ? -26.0 : -20.0, -40.0);
    cairo_move_to(cr, -40.0, 40.0);
    cairo_line_to(cr, orShape ? -26.0 : -20.0, 40.0);
    if (orShape)
        cairo_move_to(cr, bubble ? 36.5 : 27.0, 0.0);
    else
        cairo_move_to(cr, bubble ? 27.5 : 18.0, 0.0);
    cairo_line_to(cr, 40.0, 0.0);
    cairo_stroke(cr);
    cairo_set_source_rgb(cr, 0.13, 0.16, 0.20);
    if (orShape) {
        gateOrBody(cr);
        gateBodyFill(cr, fr, fg, fb);
        if (bubble) {
            cairo_arc(cr, 32.0, 0.0, 4.5, 0.0, 2.0 * kPi);
            gateBodyFill(cr, fr, fg, fb);
        }
        if (xorShape) {
            cairo_set_source_rgb(cr, 0.13, 0.16, 0.20);
            cairo_set_line_width(cr, 1.7);
            cairo_move_to(cr, -33.0, -40.0);
            cairo_curve_to(cr, -15.0, -40.0, -15.0, 40.0, -33.0, 40.0);
            cairo_stroke(cr);
        }
    } else {
        gateAndBody(cr);
        gateBodyFill(cr, fr, fg, fb);
        if (bubble) {
            cairo_arc(cr, 23.0, 0.0, 4.5, 0.0, 2.0 * kPi);
            gateBodyFill(cr, fr, fg, fb);
        }
    }
    cairo_restore(cr);
}

long long segmentKey(int x1, int y1, int x2, int y2) {
    return (static_cast<long long>(x1) << 24) | (static_cast<long long>(y1) << 16) |
           (static_cast<long long>(x2) << 8) | static_cast<long long>(y2);
}

long long segmentKey(const SchematicWireCurrent& w) {
    return segmentKey(w.x1, w.y1, w.x2, w.y2);
}

const char* kSpeedLabels[] = {"0.001x 慢放", "0.01x", "0.1x", "1x 实时", "10x", "100x", "1000x"};
const double kSpeedFactors[] = {0.001, 0.01, 0.1, 1.0, 10.0, 100.0, 1000.0};

Kind kindFromIndex(int idx) {
    static const Kind kKinds[] = {Kind::Resistor,     Kind::Capacitor, Kind::Inductor,
                                  Kind::VoltageSource, Kind::CurrentSource, Kind::Diode,
                                  Kind::Ground};
    if (idx < 0 || idx >= 7) return Kind::Resistor;
    return kKinds[idx];
}

double defaultFor(Kind k) {
    switch (k) {
    case Kind::Resistor: return 1000.0;
    case Kind::Capacitor: return 1e-6;
    case Kind::Inductor: return 1e-3;
    case Kind::VoltageSource: return 5.0;
    case Kind::CurrentSource: return 1e-3;
    case Kind::Diode:
    case Kind::Ground: return 0.0;
    }
    return 0.0;
}

} // namespace

struct SchematicPage::Impl {
    enum class Sel { None, Comp, Gate, Wire };

    Schematic model;
    SchematicNetlist net;
    CircuitLive live;
    bool liveLoaded = false;
    std::string error;
    std::string msg;
    double dt = 5e-5;
    double stop = 5e-3;
    guint timer = 0;
    gint64 lastUs = 0;
    std::vector<double> dotPhase;
    std::vector<SchematicWireCurrent> wireFlows;
    std::map<long long, double> wirePhase;

    Sel sel = Sel::None;
    int selId = -1;
    int selWire = -1;

    bool dragging = false;
    bool dragGate = false;
    int dragId = -1;
    int dragOffX = 0;
    int dragOffY = 0;
    bool dragMoved = false;

    bool wireMode = false;
    bool wiring = false;
    int wireStartX = 0, wireStartY = 0;
    int wireCurX = 0, wireCurY = 0;

    GtkWidget* page = nullptr;
    GtkWidget* canvas = nullptr;
    GtkWidget* kindCombo = nullptr;
    GtkWidget* gateKindCombo = nullptr;     ///< palette: kind of gate to add
    GtkWidget* demoCombo = nullptr;
    GtkWidget* valueEntry = nullptr;
    GtkWidget* dtEntry = nullptr;
    GtkWidget* stopEntry = nullptr;
    GtkWidget* startBtn = nullptr;
    GtkWidget* speedCombo = nullptr;
    GtkWidget* loopCheck = nullptr;
    GtkWidget* statusLabel = nullptr;
    // gate parameter rows (shown only while a gate chip is selected)
    GtkWidget* gateRow1 = nullptr;
    GtkWidget* gateRow2 = nullptr;
    GtkWidget* gateSelKindCombo = nullptr;
    GtkWidget* gateModelCombo = nullptr;
    GtkWidget* gateVddEntry = nullptr;
    GtkWidget* gateVthEntry = nullptr;
    GtkWidget* gateRonEntry = nullptr;
    GtkWidget* gateRoffEntry = nullptr;
    GtkWidget* gateVtoEntry = nullptr;
    GtkWidget* gateKpEntry = nullptr;
    GtkWidget* gateRbEntry = nullptr;
    GtkWidget* gateRcEntry = nullptr;
    GtkWidget* gateBetaEntry = nullptr;
    GtkWidget* idealBox = nullptr;
    GtkWidget* cmosBox = nullptr;
    GtkWidget* bjtBox = nullptr;
    bool syncingGateUi = false;

    // ---------------- construction ----------------
    void init() {
        page = gtk_box_new(GTK_ORIENTATION_VERTICAL, 6);
        gtk_widget_set_margin_start(page, 10);
        gtk_widget_set_margin_end(page, 10);
        gtk_widget_set_margin_top(page, 10);
        gtk_widget_set_margin_bottom(page, 10);

        // row 0: component palette + gate-chip palette + edit tools + demo loader
        GtkWidget* row0 = gtk_box_new(GTK_ORIENTATION_HORIZONTAL, 6);
        kindCombo = gtk_combo_box_text_new();
        for (int i = 0; i < 7; ++i) {
            gtk_combo_box_text_append_text(GTK_COMBO_BOX_TEXT(kindCombo),
                                           Schematic::kindName(kindFromIndex(i)));
        }
        gtk_combo_box_set_active(GTK_COMBO_BOX(kindCombo), 0);
        gtk_widget_set_size_request(kindCombo, 104, -1);
        GtkWidget* addBtn = gtk_button_new_with_label("添加");
        GtkWidget* wireBtn = gtk_toggle_button_new_with_label("画线");
        GtkWidget* rotBtn = gtk_button_new_with_label("旋转");
        GtkWidget* delBtn = gtk_button_new_with_label("删除");
        GtkWidget* clearBtn = gtk_button_new_with_label("清空");
        gateKindCombo = gtk_combo_box_text_new();
        for (int i = 0; i < kGateKindCount; ++i) {
            gtk_combo_box_text_append_text(GTK_COMBO_BOX_TEXT(gateKindCombo),
                                           Schematic::gateKindName(gateKindFromIndex(i)));
        }
        gtk_combo_box_set_active(GTK_COMBO_BOX(gateKindCombo), 1);  // 与门
        gtk_widget_set_size_request(gateKindCombo, 78, -1);
        GtkWidget* addGateBtn = gtk_button_new_with_label("添加门");
        demoCombo = gtk_combo_box_text_new();
        gtk_combo_box_text_append_text(GTK_COMBO_BOX_TEXT(demoCombo), "RC 低通");
        gtk_combo_box_text_append_text(GTK_COMBO_BOX_TEXT(demoCombo), "CMOS 门混合");
        gtk_combo_box_text_append_text(GTK_COMBO_BOX_TEXT(demoCombo), "BJT 门混合");
        gtk_combo_box_text_append_text(GTK_COMBO_BOX_TEXT(demoCombo), "D 触发器混合");
        gtk_combo_box_set_active(GTK_COMBO_BOX(demoCombo), 0);
        gtk_widget_set_size_request(demoCombo, 112, -1);
        GtkWidget* demoBtn = gtk_button_new_with_label("载入");
        g_signal_connect(addBtn, "clicked", G_CALLBACK(cbAdd), this);
        g_signal_connect(wireBtn, "toggled", G_CALLBACK(cbWireToggled), this);
        g_signal_connect(rotBtn, "clicked", G_CALLBACK(cbRotate), this);
        g_signal_connect(delBtn, "clicked", G_CALLBACK(cbDelete), this);
        g_signal_connect(clearBtn, "clicked", G_CALLBACK(cbClear), this);
        g_signal_connect(addGateBtn, "clicked", G_CALLBACK(cbAddGate), this);
        g_signal_connect(demoBtn, "clicked", G_CALLBACK(cbDemo), this);
        gtk_box_pack_start(GTK_BOX(row0), gtk_label_new("元件:"), FALSE, FALSE, 0);
        gtk_box_pack_start(GTK_BOX(row0), kindCombo, FALSE, FALSE, 0);
        gtk_box_pack_start(GTK_BOX(row0), addBtn, FALSE, FALSE, 0);
        gtk_box_pack_start(GTK_BOX(row0), wireBtn, FALSE, FALSE, 0);
        gtk_box_pack_start(GTK_BOX(row0), rotBtn, FALSE, FALSE, 0);
        gtk_box_pack_start(GTK_BOX(row0), delBtn, FALSE, FALSE, 0);
        gtk_box_pack_start(GTK_BOX(row0), clearBtn, FALSE, FALSE, 0);
        gtk_box_pack_start(GTK_BOX(row0), gtk_label_new("门:"), FALSE, FALSE, 0);
        gtk_box_pack_start(GTK_BOX(row0), gateKindCombo, FALSE, FALSE, 0);
        gtk_box_pack_start(GTK_BOX(row0), addGateBtn, FALSE, FALSE, 0);
        gtk_box_pack_start(GTK_BOX(row0), demoCombo, FALSE, FALSE, 0);
        gtk_box_pack_start(GTK_BOX(row0), demoBtn, FALSE, FALSE, 0);
        gtk_box_pack_start(GTK_BOX(page), row0, FALSE, FALSE, 0);

        // row 1: properties + timing + run controls
        GtkWidget* row1 = gtk_box_new(GTK_ORIENTATION_HORIZONTAL, 6);
        valueEntry = gtk_entry_new();
        gtk_widget_set_size_request(valueEntry, 92, -1);
        gtk_entry_set_width_chars(GTK_ENTRY(valueEntry), 8);
        gtk_widget_set_sensitive(valueEntry, FALSE);
        GtkWidget* applyBtn = gtk_button_new_with_label("应用");
        g_signal_connect(valueEntry, "activate", G_CALLBACK(cbApplyValue), this);
        g_signal_connect(applyBtn, "clicked", G_CALLBACK(cbApplyValue), this);

        dtEntry = gtk_entry_new();
        gtk_entry_set_width_chars(GTK_ENTRY(dtEntry), 5);
        gtk_widget_set_size_request(dtEntry, 58, -1);
        gtk_entry_set_text(GTK_ENTRY(dtEntry), "50u");
        stopEntry = gtk_entry_new();
        gtk_entry_set_width_chars(GTK_ENTRY(stopEntry), 5);
        gtk_widget_set_size_request(stopEntry, 58, -1);
        gtk_entry_set_text(GTK_ENTRY(stopEntry), "5m");
        g_signal_connect(dtEntry, "activate", G_CALLBACK(cbStartStop), this);
        g_signal_connect(stopEntry, "activate", G_CALLBACK(cbStartStop), this);

        startBtn = gtk_button_new_with_label("开始");
        g_signal_connect(startBtn, "clicked", G_CALLBACK(cbStartClicked), this);
        GtkWidget* resetBtn = gtk_button_new_with_label("重置");
        g_signal_connect(resetBtn, "clicked", G_CALLBACK(cbReset), this);

        speedCombo = gtk_combo_box_text_new();
        for (const char* label : kSpeedLabels)
            gtk_combo_box_text_append_text(GTK_COMBO_BOX_TEXT(speedCombo), label);
        gtk_combo_box_set_active(GTK_COMBO_BOX(speedCombo), 0);
        loopCheck = gtk_check_button_new_with_label("循环");
        gtk_toggle_button_set_active(GTK_TOGGLE_BUTTON(loopCheck), TRUE);

        gtk_box_pack_start(GTK_BOX(row1), gtk_label_new("选中:"), FALSE, FALSE, 0);
        gtk_box_pack_start(GTK_BOX(row1), valueEntry, FALSE, FALSE, 0);
        gtk_box_pack_start(GTK_BOX(row1), applyBtn, FALSE, FALSE, 0);
        gtk_box_pack_start(GTK_BOX(row1), gtk_label_new("dt:"), FALSE, FALSE, 0);
        gtk_box_pack_start(GTK_BOX(row1), dtEntry, FALSE, FALSE, 0);
        gtk_box_pack_start(GTK_BOX(row1), gtk_label_new("时长:"), FALSE, FALSE, 0);
        gtk_box_pack_start(GTK_BOX(row1), stopEntry, FALSE, FALSE, 0);
        gtk_box_pack_start(GTK_BOX(row1), startBtn, FALSE, FALSE, 0);
        gtk_box_pack_start(GTK_BOX(row1), resetBtn, FALSE, FALSE, 0);
        gtk_box_pack_start(GTK_BOX(row1), gtk_label_new("速度:"), FALSE, FALSE, 0);
        gtk_box_pack_start(GTK_BOX(row1), speedCombo, FALSE, FALSE, 0);
        gtk_box_pack_start(GTK_BOX(row1), loopCheck, FALSE, FALSE, 0);
        gtk_box_pack_start(GTK_BOX(page), row1, FALSE, FALSE, 0);

        // gate parameter rows (shown only while a gate chip is selected)
        auto smallEntry = [](const char* initText, int chars) -> GtkWidget* {
            GtkWidget* e = gtk_entry_new();
            gtk_entry_set_width_chars(GTK_ENTRY(e), chars);
            gtk_widget_set_size_request(e, chars * 9 + 14, -1);
            gtk_entry_set_text(GTK_ENTRY(e), initText);
            return e;
        };
        auto labeledEntry = [&](const char* label, GtkWidget** entry, const char* initText,
                                int chars) -> GtkWidget* {
            GtkWidget* box = gtk_box_new(GTK_ORIENTATION_HORIZONTAL, 3);
            gtk_box_pack_start(GTK_BOX(box), gtk_label_new(label), FALSE, FALSE, 0);
            *entry = smallEntry(initText, chars);
            g_signal_connect(*entry, "activate", G_CALLBACK(cbGateApply), this);
            gtk_box_pack_start(GTK_BOX(box), *entry, FALSE, FALSE, 0);
            return box;
        };
        gateRow1 = gtk_box_new(GTK_ORIENTATION_HORIZONTAL, 6);
        gateSelKindCombo = gtk_combo_box_text_new();
        for (int i = 0; i < kGateKindCount; ++i)
            gtk_combo_box_text_append_text(GTK_COMBO_BOX_TEXT(gateSelKindCombo),
                                           Schematic::gateKindName(gateKindFromIndex(i)));
        gtk_combo_box_set_active(GTK_COMBO_BOX(gateSelKindCombo), 1);
        g_signal_connect(gateSelKindCombo, "changed", G_CALLBACK(cbGateUiChanged), this);
        gateModelCombo = gtk_combo_box_text_new();
        for (int i = 0; i < 3; ++i)
            gtk_combo_box_text_append_text(GTK_COMBO_BOX_TEXT(gateModelCombo),
                                           Schematic::gateModelName(gateModelFromIndex(i)));
        gtk_combo_box_set_active(GTK_COMBO_BOX(gateModelCombo), 1);
        g_signal_connect(gateModelCombo, "changed", G_CALLBACK(cbGateUiChanged), this);
        gateVddEntry = smallEntry("5", 5);
        g_signal_connect(gateVddEntry, "activate", G_CALLBACK(cbGateApply), this);
        GtkWidget* gateApplyBtn = gtk_button_new_with_label("应用门参数");
        g_signal_connect(gateApplyBtn, "clicked", G_CALLBACK(cbGateApply), this);
        gtk_box_pack_start(GTK_BOX(gateRow1), gtk_label_new("门型:"), FALSE, FALSE, 0);
        gtk_box_pack_start(GTK_BOX(gateRow1), gateSelKindCombo, FALSE, FALSE, 0);
        gtk_box_pack_start(GTK_BOX(gateRow1), gtk_label_new("模型:"), FALSE, FALSE, 0);
        gtk_box_pack_start(GTK_BOX(gateRow1), gateModelCombo, FALSE, FALSE, 0);
        gtk_box_pack_start(GTK_BOX(gateRow1), gtk_label_new("Vdd:"), FALSE, FALSE, 0);
        gtk_box_pack_start(GTK_BOX(gateRow1), gateVddEntry, FALSE, FALSE, 0);
        gtk_box_pack_start(GTK_BOX(gateRow1), gateApplyBtn, FALSE, FALSE, 0);
        gtk_box_pack_start(GTK_BOX(page), gateRow1, FALSE, FALSE, 0);
        gtk_widget_show_all(gateRow1);
        gtk_widget_set_no_show_all(gateRow1, TRUE);
        gtk_widget_set_visible(gateRow1, FALSE);

        gateRow2 = gtk_box_new(GTK_ORIENTATION_HORIZONTAL, 14);
        idealBox = gtk_box_new(GTK_ORIENTATION_HORIZONTAL, 8);
        gtk_box_pack_start(GTK_BOX(idealBox),
                           labeledEntry("阈值Vth:", &gateVthEntry, "2.5", 5), FALSE, FALSE, 0);
        gtk_box_pack_start(GTK_BOX(idealBox),
                           labeledEntry("导通Ron:", &gateRonEntry, "10", 5), FALSE, FALSE, 0);
        gtk_box_pack_start(GTK_BOX(idealBox),
                           labeledEntry("关断Roff:", &gateRoffEntry, "1g", 5), FALSE, FALSE, 0);
        cmosBox = gtk_box_new(GTK_ORIENTATION_HORIZONTAL, 8);
        gtk_box_pack_start(GTK_BOX(cmosBox),
                           labeledEntry("阈值Vto:", &gateVtoEntry, "0.8", 5), FALSE, FALSE, 0);
        gtk_box_pack_start(GTK_BOX(cmosBox),
                           labeledEntry("跨导Kp:", &gateKpEntry, "10m", 5), FALSE, FALSE, 0);
        bjtBox = gtk_box_new(GTK_ORIENTATION_HORIZONTAL, 8);
        gtk_box_pack_start(GTK_BOX(bjtBox),
                           labeledEntry("基极Rb:", &gateRbEntry, "10k", 5), FALSE, FALSE, 0);
        gtk_box_pack_start(GTK_BOX(bjtBox),
                           labeledEntry("上拉Rc:", &gateRcEntry, "1k", 5), FALSE, FALSE, 0);
        gtk_box_pack_start(GTK_BOX(bjtBox),
                           labeledEntry("增益β:", &gateBetaEntry, "100", 5), FALSE, FALSE, 0);
        GtkWidget* modelBoxes[3] = {idealBox, cmosBox, bjtBox};
        for (GtkWidget* box : modelBoxes) {
            gtk_box_pack_start(GTK_BOX(gateRow2), box, FALSE, FALSE, 0);
            gtk_widget_show_all(box);
            gtk_widget_set_no_show_all(box, TRUE);
            gtk_widget_set_visible(box, FALSE);
        }
        gtk_box_pack_start(GTK_BOX(page), gateRow2, FALSE, FALSE, 0);
        gtk_widget_show_all(gateRow2);
        gtk_widget_set_no_show_all(gateRow2, TRUE);
        gtk_widget_set_visible(gateRow2, FALSE);

        statusLabel = gtk_label_new("");
        gtk_label_set_xalign(GTK_LABEL(statusLabel), 0.0f);
        gtk_label_set_ellipsize(GTK_LABEL(statusLabel), PANGO_ELLIPSIZE_END);
        gtk_box_pack_start(GTK_BOX(page), statusLabel, FALSE, FALSE, 0);

        canvas = gtk_drawing_area_new();
        gtk_widget_set_size_request(canvas, 420, 320);
        gtk_widget_set_hexpand(canvas, TRUE);
        gtk_widget_set_vexpand(canvas, TRUE);
        gtk_widget_add_events(canvas, GDK_BUTTON_PRESS_MASK | GDK_BUTTON_RELEASE_MASK |
                                          GDK_POINTER_MOTION_MASK);
        g_signal_connect(canvas, "draw", G_CALLBACK(cbDraw), this);
        g_signal_connect(canvas, "button-press-event", G_CALLBACK(cbPress), this);
        g_signal_connect(canvas, "button-release-event", G_CALLBACK(cbRelease), this);
        g_signal_connect(canvas, "motion-notify-event", G_CALLBACK(cbMotion), this);
        gtk_box_pack_start(GTK_BOX(page), canvas, TRUE, TRUE, 0);

        // built-in RC demo loaded and ready to run
        model = demoRcSchematic();
        rebuild();
        refresh();
    }

    // ---------------- simulation plumbing ----------------
    bool rebuild() {
        SchematicNetlist nl = model.toNetlist(dt, stop);
        net = nl;
        dotPhase.assign(model.components().size(), 0.0);
        wireFlows.clear();
        wirePhase.clear();
        if (!nl.ok) {
            error = nl.error;
            liveLoaded = false;
            return false;
        }
        if (!live.load(nl.text)) {
            error = live.error();
            liveLoaded = false;
            return false;
        }
        error.clear();
        liveLoaded = true;
        return true;
    }

    void stopTimer() {
        if (timer != 0) {
            g_source_remove(timer);
            timer = 0;
        }
    }

    double speedFactor() const {
        const int idx = speedCombo ? gtk_combo_box_get_active(GTK_COMBO_BOX(speedCombo)) : 0;
        if (idx < 0 || idx >= static_cast<int>(sizeof(kSpeedFactors) / sizeof(kSpeedFactors[0])))
            return 0.001;
        return kSpeedFactors[idx];
    }

    bool loopActive() const {
        return loopCheck && gtk_toggle_button_get_active(GTK_TOGGLE_BUTTON(loopCheck));
    }

    void advanceDots(double elapsed) {
        const std::vector<SchematicComponent>& comps = model.components();
        if (!liveLoaded) return;
        if (dotPhase.size() != comps.size()) dotPhase.assign(comps.size(), 0.0);
        std::vector<double> currents(comps.size(), 0.0);
        double iRef = 0.0;
        for (std::size_t i = 0; i < comps.size(); ++i) {
            const int ord = (i < net.componentElement.size()) ? net.componentElement[i] : -1;
            if (ord < 0) continue;
            double v = 0.0, cur = 0.0, pw = 0.0;
            if (live.elementState(ord, v, cur, pw)) {
                currents[i] = cur;
                iRef = std::max(iRef, std::fabs(cur));
            }
        }
        // wire flow animation from KCL estimation on the wire graph, using the
        // full terminal currents (covers gate chip subcircuits and BJT/MOS pins)
        if (net.ok && live.elementCount() > 0) {
            const int elems = live.elementCount();
            std::vector<std::array<double, 3>> tcur(static_cast<std::size_t>(elems),
                                                    {0.0, 0.0, 0.0});
            for (int e = 0; e < elems; ++e) {
                double c[3] = {0.0, 0.0, 0.0};
                live.elementTerminalCurrents(e, c);
                tcur[static_cast<std::size_t>(e)] = {c[0], c[1], c[2]};
            }
            wireFlows = schematicWireCurrents(model, net, tcur);
        } else {
            wireFlows.clear();
        }
        double flowRef = iRef;
        for (const SchematicWireCurrent& w : wireFlows)
            flowRef = std::max(flowRef, std::fabs(w.current));
        if (flowRef > 1e-15) {
            for (const SchematicWireCurrent& w : wireFlows) {
                if (std::fabs(w.current) < flowRef * 0.02) continue;
                const double speed = 0.35 + 0.65 * std::min(1.0, std::fabs(w.current) / flowRef);
                const double dir = w.current > 0 ? 1.0 : -1.0;
                double p = wirePhase[segmentKey(w)] + dir * elapsed * speed * 1.1;
                p -= std::floor(p);
                wirePhase[segmentKey(w)] = p;
            }
        }
        if (!(iRef > 1e-15)) return;
        for (std::size_t i = 0; i < comps.size(); ++i) {
            if (comps[i].kind == Kind::Ground) continue;
            if (std::fabs(currents[i]) < iRef * 0.02) continue;
            const double speed = 0.35 + 0.65 * std::min(1.0, std::fabs(currents[i]) / iRef);
            const double dir = currents[i] > 0 ? 1.0 : -1.0;
            double p = dotPhase[i] + dir * elapsed * speed * 1.1;
            p -= std::floor(p);
            dotPhase[i] = p;
        }
    }

    gboolean onTick() {
        const gint64 now = g_get_monotonic_time();
        double elapsed = static_cast<double>(now - lastUs) / 1e6;
        lastUs = now;
        if (elapsed < 0.0) elapsed = 0.0;
        if (elapsed > 0.25) elapsed = 0.25;
        if (!liveLoaded) {
            timer = 0;
            refresh();
            return FALSE;
        }
        live.advanceRealtime(elapsed, speedFactor(), 2000);
        advanceDots(elapsed);
        if (live.failed()) {
            timer = 0;
            error = live.error();
            refresh();
            return FALSE;
        }
        if (live.finished()) {
            if (loopActive()) {
                live.reset();
                std::fill(dotPhase.begin(), dotPhase.end(), 0.0);
                wirePhase.clear();
                wireFlows.clear();
            } else {
                timer = 0;
                refresh();
                return FALSE;
            }
        }
        refresh();
        return TRUE;
    }

    void startLive() {
        if (timer != 0) return;
        double newDt = dt, newStop = stop;
        if (!dtEntry || !stopEntry ||
            !cao2::circuit::spice::parseSpiceNumber(gtk_entry_get_text(GTK_ENTRY(dtEntry)), newDt) ||
            !cao2::circuit::spice::parseSpiceNumber(gtk_entry_get_text(GTK_ENTRY(stopEntry)),
                                                    newStop)) {
            msg = "dt / 时长无效（示例 50u、5m）";
            refresh();
            return;
        }
        if (!(newDt > 0.0) || !(newStop > 0.0) || newDt > newStop * (1.0 + 1e-12)) {
            msg = "dt 和时长需为正数，且 dt 不能大于时长";
            refresh();
            return;
        }
        const bool timingChanged = newDt != dt || newStop != stop;
        dt = newDt;
        stop = newStop;
        if (!liveLoaded || timingChanged) {
            if (!rebuild()) {
                msg = "无法仿真: " + error;
                refresh();
                return;
            }
        }
        if (live.finished() || live.failed()) {
            live.reset();
            std::fill(dotPhase.begin(), dotPhase.end(), 0.0);
            wirePhase.clear();
            wireFlows.clear();
        }
        msg.clear();
        lastUs = g_get_monotonic_time();
        timer = g_timeout_add(33, cbTick, this);
        refresh();
    }

    void pauseLive() {
        stopTimer();
        refresh();
    }

    void resetLive() {
        stopTimer();
        if (!liveLoaded) {
            if (!rebuild()) {
                refresh();
                return;
            }
        } else {
            live.reset();
        }
        std::fill(dotPhase.begin(), dotPhase.end(), 0.0);
        wirePhase.clear();
        wireFlows.clear();
        msg = "已重置";
        refresh();
    }

    // ---------------- status / refresh ----------------
    std::string statusLine() const {
        std::string s;
        if (!error.empty()) {
            s = "电路错误: " + error;
        } else if (!liveLoaded) {
            s = "添加元件、连好导线并接地后点击“开始”";
        } else {
            s = live.status();
            s += (timer != 0) ? "  [运行中]" : "  [已暂停]";
        }
        if (sel == Sel::Gate) {
            const SchematicGate* g = model.gate(selId);
            if (g) {
                std::string rd = g->name + " " + Schematic::gateKindName(g->kind) + " [" +
                                 Schematic::gateModelName(g->model) + "]";
                const int gi = model.findGate(selId);
                if (liveLoaded && gi >= 0 && gi < static_cast<int>(net.gateNet.size()) &&
                    !net.gateNet[static_cast<std::size_t>(gi)].pinNodes.empty()) {
                    const int outPin = g->mainOutPin();
                    if (outPin >= 0 &&
                        outPin < static_cast<int>(net.gateNet[static_cast<std::size_t>(gi)]
                                                      .pinNodes.size())) {
                        const int outNode = net.gateNet[static_cast<std::size_t>(gi)]
                                                .pinNodes[static_cast<std::size_t>(outPin)];
                        double v = 0.0;
                        if (live.nodeVoltage(net.nodeNames[static_cast<std::size_t>(outNode)], v)) {
                            const char* tag = g->sequential() ? "  Q=" : "  出=";
                            rd += tag + formatSi(v, "V") + (v > g->vdd * 0.5 ? " 高" : " 低");
                        }
                    }
                }
                s += "    " + rd;
            }
        } else if (sel == Sel::Comp) {
            const SchematicComponent* c = model.component(selId);
            if (c) {
                std::string rd;
                if (c->kind == Kind::Ground) {
                    rd = "GND";
                } else if (c->kind == Kind::Diode) {
                    rd = c->name + " (二极管)";
                } else {
                    rd = c->name + " = " + Schematic::formatValue(c->kind, c->value);
                }
                const int ci = model.findComponent(selId);
                if (liveLoaded && ci >= 0 &&
                    ci < static_cast<int>(net.componentElement.size())) {
                    const int ord = net.componentElement[static_cast<std::size_t>(ci)];
                    double v = 0.0, i = 0.0, p = 0.0;
                    if (ord >= 0 && live.elementState(ord, v, i, p)) {
                        rd += "   V=" + formatSi(v, "V") + "  I=" + formatSi(i, "A") +
                              "  P=" + formatSi(p, "W");
                    }
                }
                s += "    " + rd;
            }
        }
        if (!msg.empty()) s += "    " + msg;
        return s;
    }

    void refresh() {
        if (startBtn)
            gtk_button_set_label(GTK_BUTTON(startBtn), timer != 0 ? "暂停" : "开始");
        if (statusLabel) gtk_label_set_text(GTK_LABEL(statusLabel), statusLine().c_str());
        if (canvas) gtk_widget_queue_draw(canvas);
    }

    void syncValueEntry() {
        if (!valueEntry) return;
        const SchematicComponent* c = (sel == Sel::Comp) ? model.component(selId) : nullptr;
        if (c && c->kind != Kind::Ground && c->kind != Kind::Diode) {
            char buf[48];
            std::snprintf(buf, sizeof(buf), "%.6g", c->value);
            gtk_entry_set_text(GTK_ENTRY(valueEntry), buf);
            gtk_widget_set_sensitive(valueEntry, TRUE);
        } else {
            gtk_entry_set_text(GTK_ENTRY(valueEntry), "");
            gtk_widget_set_sensitive(valueEntry, FALSE);
        }
    }

    // ---------------- selection & actions ----------------
    static std::string fmtParam(double v) {
        char buf[48];
        std::snprintf(buf, sizeof(buf), "%.6g", v);
        return std::string(buf);
    }

    /// Show / hide the gate parameter panel to match the current selection.
    void refreshGateRows() {
        if (!gateRow1 || !gateRow2) return;
        const SchematicGate* g = (sel == Sel::Gate) ? model.gate(selId) : nullptr;
        if (!g) {
            gtk_widget_set_visible(gateRow1, FALSE);
            gtk_widget_set_visible(gateRow2, FALSE);
            return;
        }
        syncingGateUi = true;
        int kindIdx = 1;
        for (int i = 0; i < kGateKindCount; ++i)
            if (gateKindFromIndex(i) == g->kind) kindIdx = i;
        const int modelIdx = g->model == GateModel::Ideal ? 0 : (g->model == GateModel::Cmos ? 1 : 2);
        gtk_combo_box_set_active(GTK_COMBO_BOX(gateSelKindCombo), kindIdx);
        gtk_combo_box_set_active(GTK_COMBO_BOX(gateModelCombo), modelIdx);
        gtk_entry_set_text(GTK_ENTRY(gateVddEntry), fmtParam(g->vdd).c_str());
        gtk_entry_set_text(GTK_ENTRY(gateVthEntry), fmtParam(g->vth).c_str());
        gtk_entry_set_text(GTK_ENTRY(gateRonEntry), fmtParam(g->ron).c_str());
        gtk_entry_set_text(GTK_ENTRY(gateRoffEntry), fmtParam(g->roff).c_str());
        gtk_entry_set_text(GTK_ENTRY(gateVtoEntry), fmtParam(g->vto).c_str());
        gtk_entry_set_text(GTK_ENTRY(gateKpEntry), fmtParam(g->kp).c_str());
        gtk_entry_set_text(GTK_ENTRY(gateRbEntry), fmtParam(g->rBase).c_str());
        gtk_entry_set_text(GTK_ENTRY(gateRcEntry), fmtParam(g->rPull).c_str());
        gtk_entry_set_text(GTK_ENTRY(gateBetaEntry), fmtParam(g->beta).c_str());
        gtk_widget_set_visible(gateRow1, TRUE);
        gtk_widget_set_visible(gateRow2, TRUE);
        gtk_widget_set_visible(idealBox, g->model == GateModel::Ideal);
        gtk_widget_set_visible(cmosBox, g->model == GateModel::Cmos);
        gtk_widget_set_visible(bjtBox, g->model == GateModel::Bjt);
        syncingGateUi = false;
    }

    void selectComponent(int id) {
        sel = Sel::Comp;
        selId = id;
        selWire = -1;
        msg.clear();
        syncValueEntry();
        refreshGateRows();
        refresh();
    }

    void selectGate(int id) {
        sel = Sel::Gate;
        selId = id;
        selWire = -1;
        msg.clear();
        syncValueEntry();
        refreshGateRows();
        refresh();
    }

    void selectWire(int idx) {
        sel = Sel::Wire;
        selWire = idx;
        selId = -1;
        msg.clear();
        syncValueEntry();
        refreshGateRows();
        refresh();
    }

    void selectNone() {
        sel = Sel::None;
        selId = -1;
        selWire = -1;
        msg.clear();
        syncValueEntry();
        refreshGateRows();
        refresh();
    }

    void structuralChanged() {
        const bool ok = rebuild();
        if (!ok) {
            stopTimer();
            msg = "电路错误: " + error;
        }
        refreshGateRows();
        lastUs = g_get_monotonic_time();
        refresh();
    }

    void addFromUi() {
        const Kind kind =
            kindFromIndex(gtk_combo_box_get_active(GTK_COMBO_BOX(kindCombo)));
        const double val = defaultFor(kind);
        int id = -1;
        if (kind == Kind::Ground) {
            for (int y = 2; y <= Schematic::kRows - 2 && id < 0; ++y)
                for (int x = 2; x <= Schematic::kCols - 2 && id < 0; ++x)
                    id = model.addComponent(kind, x, y, true, 0.0);
        } else {
            for (int y = 2; y <= Schematic::kRows - 2 && id < 0; ++y)
                for (int x = 2; x <= Schematic::kCols - 3 && id < 0; ++x)
                    id = model.addComponent(kind, x, y, true, val);
            for (int y = 2; y <= Schematic::kRows - 3 && id < 0; ++y)
                for (int x = 2; x <= Schematic::kCols - 2 && id < 0; ++x)
                    id = model.addComponent(kind, x, y, false, val);
        }
        if (id < 0) {
            msg = "画布已满，找不到空位";
            refresh();
            return;
        }
        sel = Sel::Comp;
        selId = id;
        selWire = -1;
        msg = std::string("已添加 ") +
              (kind == Kind::Ground ? std::string("GND") : model.component(id)->name);
        syncValueEntry();
        structuralChanged();
    }

    void rotateSelected() {
        if (sel != Sel::Comp) {
            msg = "先选中一个元件";
            refresh();
            return;
        }
        const SchematicComponent* c = model.component(selId);
        if (!c) return;
        if (c->kind == Kind::Ground) {
            msg = "接地符号无需旋转";
            refresh();
            return;
        }
        const std::string name = c->name;
        if (!model.setComponentOrientation(selId, !c->horizontal)) {
            msg = "旋转后会越界或与其它元件重叠";
            refresh();
            return;
        }
        msg = "已旋转 " + name;
        structuralChanged();
    }

    void deleteSelected() {
        if (sel == Sel::Comp) {
            const SchematicComponent* c = model.component(selId);
            const std::string what = (c && !c->name.empty()) ? c->name : std::string("GND");
            if (!model.removeComponent(selId)) return;
            sel = Sel::None;
            selId = -1;
            selWire = -1;
            syncValueEntry();
            refreshGateRows();
            msg = "已删除 " + what;
            structuralChanged();
        } else if (sel == Sel::Gate) {
            const SchematicGate* g = model.gate(selId);
            const std::string what =
                g ? (g->name + " " + Schematic::gateKindName(g->kind)) : std::string("门芯片");
            if (!model.removeGate(selId)) return;
            sel = Sel::None;
            selId = -1;
            selWire = -1;
            syncValueEntry();
            refreshGateRows();
            msg = "已删除 " + what;
            structuralChanged();
        } else if (sel == Sel::Wire) {
            if (!model.removeWire(selWire)) return;
            sel = Sel::None;
            selWire = -1;
            msg = "已删除导线";
            structuralChanged();
        } else {
            msg = "先选中一个元件、门芯片或导线";
            refresh();
        }
    }

    void clearAll() {
        stopTimer();
        model.clear();
        sel = Sel::None;
        selId = -1;
        selWire = -1;
        liveLoaded = false;
        error.clear();
        dotPhase.clear();
        wireFlows.clear();
        wirePhase.clear();
        msg = "画布已清空";
        syncValueEntry();
        refreshGateRows();
        refresh();
    }

    void addGateFromUi() {
        const GateKind kind =
            gateKindFromIndex(gtk_combo_box_get_active(GTK_COMBO_BOX(gateKindCombo)));
        const GateModel gm = GateModel::Cmos;  // switch model in the parameter panel afterwards
        int id = -1;
        for (int y = 1; y <= Schematic::kRows - 2 && id < 0; ++y)
            for (int x = 1; x <= Schematic::kCols - 2 && id < 0; ++x)
                id = model.addGate(kind, x, y, gm);
        if (id < 0) {
            msg = "没有空位放置门芯片（需要 2x2 的空白网格）";
            refresh();
            return;
        }
        const SchematicGate* g = model.gate(id);
        sel = Sel::Gate;
        selId = id;
        selWire = -1;
        msg = std::string("已添加 ") +
              (g ? g->name + " " + Schematic::gateKindName(g->kind) + " [" +
                       Schematic::gateModelName(g->model) + "]"
                 : std::string("门芯片"));
        syncValueEntry();
        structuralChanged();
    }

    void gateUiChanged() {
        if (syncingGateUi) return;
        SchematicGate* g = (sel == Sel::Gate) ? model.gate(selId) : nullptr;
        if (!g) return;
        const GateKind nk =
            gateKindFromIndex(gtk_combo_box_get_active(GTK_COMBO_BOX(gateSelKindCombo)));
        const GateModel nm =
            gateModelFromIndex(gtk_combo_box_get_active(GTK_COMBO_BOX(gateModelCombo)));
        if (nk == g->kind && nm == g->model) return;
        SchematicGate t = *g;
        t.kind = nk;
        t.model = nm;
        if (!model.updateGate(t)) {
            msg = "门参数不适用于新设置，已恢复";
            refreshGateRows();
            refresh();
            return;
        }
        msg = g->name + " -> " + Schematic::gateKindName(nk) + " [" +
              Schematic::gateModelName(nm) + "]";
        structuralChanged();
    }

    void applyGateFromUi() {
        if (syncingGateUi) return;
        SchematicGate* g = (sel == Sel::Gate) ? model.gate(selId) : nullptr;
        if (!g) {
            msg = "先选中一个门芯片";
            refresh();
            return;
        }
        SchematicGate t = *g;
        auto read = [](GtkWidget* e, double& out) -> bool {
            return e &&
                   cao2::circuit::spice::parseSpiceNumber(gtk_entry_get_text(GTK_ENTRY(e)), out);
        };
        bool ok = read(gateVddEntry, t.vdd);
        if (ok) {
            switch (t.model) {
            case GateModel::Ideal:
                ok = read(gateVthEntry, t.vth) && read(gateRonEntry, t.ron) &&
                     read(gateRoffEntry, t.roff);
                break;
            case GateModel::Cmos:
                ok = read(gateVtoEntry, t.vto) && read(gateKpEntry, t.kp);
                break;
            case GateModel::Bjt:
                ok = read(gateRbEntry, t.rBase) && read(gateRcEntry, t.rPull) &&
                     read(gateBetaEntry, t.beta);
                break;
            }
        }
        if (!ok) {
            msg = "门参数格式无效（可用 2.5、10k、1g、2m 等写法）";
            refresh();
            return;
        }
        const std::string name = t.name;
        if (!model.updateGate(t)) {
            msg = "参数超出有效范围（0<Vth<Vdd、Ron>0、Roff>Ron、0<Vto<Vdd、Kp/Rb/Rc/β>0）";
            refresh();
            return;
        }
        const bool wasRunning = (timer != 0);
        structuralChanged();
        if (error.empty()) {
            msg = "已更新 " + name + " 参数" + (wasRunning ? "（仿真已按新参数继续）" : "（已重新载入）");
        }
        refreshGateRows();
        refresh();
    }

    void loadDemo(int index) {
        stopTimer();
        if (index <= 0) {
            model = demoRcSchematic();
            msg = "已载入 RC 低通示例";
        } else if (index == 3) {
            model = demoSeqSchematic();
            msg = "已载入 D 触发器混合示例（DFlop/理想 + RC）";
        } else {
            const int mix = index - 1;
            model = demoMixSchematic(mix);
            msg = mix == 0 ? "已载入 CMOS 门混合示例（NAND/CMOS + 理想 NOT）"
                           : "已载入 BJT 门混合示例（NAND/BJT + 理想 NOT）";
        }
        if (demoCombo) gtk_combo_box_set_active(GTK_COMBO_BOX(demoCombo), index < 0 ? 0 : index);
        sel = Sel::None;
        selId = -1;
        selWire = -1;
        liveLoaded = false;
        error.clear();
        dotPhase.clear();
        wireFlows.clear();
        wirePhase.clear();
        syncValueEntry();
        structuralChanged();
    }

    int advanceSteps(int steps) {
        if (steps <= 0) return 0;
        stopTimer();
        if (!liveLoaded) {
            if (!rebuild()) {
                refresh();
                return 0;
            }
        } else if (live.finished() || live.failed()) {
            live.reset();
            wireFlows.clear();
            wirePhase.clear();
        }
        const int done = live.advance(steps);
        advanceDots(0.0);
        refresh();
        return done;
    }

    bool applyValueFromUi() {
        if (sel != Sel::Comp) {
            msg = "先选中一个元件";
            refresh();
            return false;
        }
        const int ci = model.findComponent(selId);
        const SchematicComponent* c = model.component(selId);
        if (ci < 0 || !c) return false;
        if (c->kind == Kind::Diode || c->kind == Kind::Ground) {
            msg = "该元件使用固定模型，数值不可修改";
            refresh();
            return false;
        }
        double v = 0.0;
        if (!cao2::circuit::spice::parseSpiceNumber(
                gtk_entry_get_text(GTK_ENTRY(valueEntry)), v)) {
            msg = "数值无效（可用 1k、4.7u、2.2meg 等写法）";
            refresh();
            return false;
        }
        const Kind kind = c->kind;
        const std::string name = c->name;
        if (!model.setComponentValue(selId, v)) {
            msg = "数值无效：R/C/L 需大于 0，源值需为有限数";
            refresh();
            return false;
        }
        const std::string shown = Schematic::formatValue(kind, v);
        bool liveUpdated = false;
        if (liveLoaded && ci < static_cast<int>(net.componentElement.size())) {
            const int ord = net.componentElement[static_cast<std::size_t>(ci)];
            if (ord >= 0 && live.setElementValue(ord, v)) liveUpdated = true;
        }
        bool ok = true;
        if (liveUpdated) {
            msg = "已改 " + name + "（实时生效）";
        } else {
            const bool rebuilt = rebuild();
            msg = "已改 " + name + " = " + shown +
                  (rebuilt ? "（已重载）" : "（无法仿真）");
            ok = rebuilt;
        }
        syncValueEntry();
        refresh();
        return ok;
    }

    void setSpeedIndex(int index) {
        if (!speedCombo) return;
        if (index < 0 || index >= static_cast<int>(sizeof(kSpeedLabels) / sizeof(kSpeedLabels[0])))
            return;
        gtk_combo_box_set_active(GTK_COMBO_BOX(speedCombo), index);
    }

    // ---------------- hit testing & pointer handlers ----------------
    bool snapVertex(double px, double py, int& gx, int& gy) const {
        const Geom g = geomFor(canvas);
        const int x = static_cast<int>(std::lround((px - g.ox) / kCell));
        const int y = static_cast<int>(std::lround((py - g.oy) / kCell));
        if (x < 0 || x > Schematic::kCols || y < 0 || y > Schematic::kRows) return false;
        gx = x;
        gy = y;
        return true;
    }

    static double distToSegment(double px, double py, double ax, double ay, double bx, double by) {
        const double dx = bx - ax, dy = by - ay;
        const double len2 = dx * dx + dy * dy;
        double t = len2 > 0.0 ? ((px - ax) * dx + (py - ay) * dy) / len2 : 0.0;
        t = std::max(0.0, std::min(1.0, t));
        const double qx = ax + t * dx, qy = ay + t * dy;
        return std::hypot(px - qx, py - qy);
    }

    int componentIndexAt(double px, double py) const {
        const Geom g = geomFor(canvas);
        const std::vector<SchematicComponent>& comps = model.components();
        for (int i = static_cast<int>(comps.size()) - 1; i >= 0; --i) {
            const SchematicComponent& c = comps[static_cast<std::size_t>(i)];
            const double ax = g.ox + c.x * kCell, ay = g.oy + c.y * kCell;
            if (c.kind == Kind::Ground) {
                if (std::hypot(px - ax, py - ay) <= 15.0) return i;
                continue;
            }
            const double bx = g.ox + c.pinBx() * kCell, by = g.oy + c.pinBy() * kCell;
            if (distToSegment(px, py, ax, ay, bx, by) <= 13.0) return i;
        }
        return -1;
    }

    int gateIndexAt(double px, double py) const {
        const Geom g = geomFor(canvas);
        const std::vector<SchematicGate>& gates = model.gates();
        for (int i = static_cast<int>(gates.size()) - 1; i >= 0; --i) {
            const SchematicGate& gt = gates[static_cast<std::size_t>(i)];
            const double x0 = g.ox + gt.x * kCell, y0 = g.oy + gt.y * kCell;
            const double x1 = g.ox + (gt.x + 2) * kCell, y1 = g.oy + (gt.y + 2) * kCell;
            if (px >= x0 - 6.0 && px <= x1 + 6.0 && py >= y0 - 14.0 && py <= y1 + 6.0) return i;
        }
        return -1;
    }

    int wireIndexAt(double px, double py) const {
        const Geom g = geomFor(canvas);
        const std::vector<SchematicWire>& wires = model.wires();
        for (int i = static_cast<int>(wires.size()) - 1; i >= 0; --i) {
            const SchematicWire& w = wires[static_cast<std::size_t>(i)];
            const double ax = g.ox + w.x1 * kCell, ay = g.oy + w.y1 * kCell;
            const double bx = g.ox + w.x2 * kCell, by = g.oy + w.y2 * kCell;
            if (distToSegment(px, py, ax, ay, bx, by) <= 6.0) return i;
        }
        return -1;
    }

    void onPress(double px, double py) {
        if (wireMode) {
            int gx = 0, gy = 0;
            if (!snapVertex(px, py, gx, gy)) return;
            wiring = true;
            wireStartX = wireCurX = gx;
            wireStartY = wireCurY = gy;
            refresh();
            return;
        }
        const int gi = gateIndexAt(px, py);
        if (gi >= 0) {
            const SchematicGate& gt = model.gates()[static_cast<std::size_t>(gi)];
            selectGate(gt.id);
            const Geom g = geomFor(canvas);
            const int sgx = static_cast<int>(std::lround((px - g.ox) / kCell));
            const int sgy = static_cast<int>(std::lround((py - g.oy) / kCell));
            dragging = true;
            dragGate = true;
            dragId = gt.id;
            dragOffX = gt.x - sgx;
            dragOffY = gt.y - sgy;
            dragMoved = false;
            return;
        }
        const int ci = componentIndexAt(px, py);
        if (ci >= 0) {
            const SchematicComponent& c = model.components()[static_cast<std::size_t>(ci)];
            selectComponent(c.id);
            const Geom g = geomFor(canvas);
            const int sgx = static_cast<int>(std::lround((px - g.ox) / kCell));
            const int sgy = static_cast<int>(std::lround((py - g.oy) / kCell));
            dragging = true;
            dragGate = false;
            dragId = c.id;
            dragOffX = c.x - sgx;
            dragOffY = c.y - sgy;
            dragMoved = false;
            return;
        }
        const int wi = wireIndexAt(px, py);
        if (wi >= 0) {
            selectWire(wi);
            return;
        }
        selectNone();
    }

    void onMotion(double px, double py) {
        if (wiring) {
            const Geom g = geomFor(canvas);
            int gx = static_cast<int>(std::lround((px - g.ox) / kCell));
            int gy = static_cast<int>(std::lround((py - g.oy) / kCell));
            gx = std::max(0, std::min(Schematic::kCols, gx));
            gy = std::max(0, std::min(Schematic::kRows, gy));
            if (gx != wireCurX || gy != wireCurY) {
                wireCurX = gx;
                wireCurY = gy;
                if (canvas) gtk_widget_queue_draw(canvas);
            }
            return;
        }
        if (dragging && dragGate) {
            const SchematicGate* gt = model.gate(dragId);
            if (!gt) return;
            const Geom g = geomFor(canvas);
            const int sgx = static_cast<int>(std::lround((px - g.ox) / kCell));
            const int sgy = static_cast<int>(std::lround((py - g.oy) / kCell));
            const int nx = sgx + dragOffX;
            const int ny = sgy + dragOffY;
            if (nx != gt->x || ny != gt->y) {
                if (model.moveGate(dragId, nx, ny)) {
                    dragMoved = true;
                    if (canvas) gtk_widget_queue_draw(canvas);
                }
            }
            return;
        }
        if (dragging) {
            const SchematicComponent* c = model.component(dragId);
            if (!c) return;
            const Geom g = geomFor(canvas);
            const int sgx = static_cast<int>(std::lround((px - g.ox) / kCell));
            const int sgy = static_cast<int>(std::lround((py - g.oy) / kCell));
            const int nx = sgx + dragOffX;
            const int ny = sgy + dragOffY;
            if (nx != c->x || ny != c->y) {
                if (model.moveComponent(dragId, nx, ny)) {
                    dragMoved = true;
                    if (canvas) gtk_widget_queue_draw(canvas);
                }
            }
        }
    }

    void onRelease() {
        if (wiring) {
            wiring = false;
            const bool distinct = !(wireStartX == wireCurX && wireStartY == wireCurY);
            const bool aligned = (wireStartX == wireCurX) || (wireStartY == wireCurY);
            if (distinct && aligned) {
                if (model.addWire(wireStartX, wireStartY, wireCurX, wireCurY)) {
                    msg = "已添加导线";
                    structuralChanged();
                    return;
                }
                msg = "该段导线已存在";
            } else if (distinct) {
                msg = "导线需水平或垂直（在同一行或列）";
            }
            refresh();
            return;
        }
        if (dragging) {
            dragging = false;
            const bool moved = dragMoved;
            const bool wasGate = dragGate;
            dragGate = false;
            dragId = -1;
            dragMoved = false;
            if (moved) {
                msg = wasGate ? "已移动门芯片" : "已移动元件";
                structuralChanged();
            }
        }
    }

    // ---------------- drawing ----------------
    void draw(cairo_t* cr) {
        const int W = gtk_widget_get_allocated_width(canvas);
        const int H = gtk_widget_get_allocated_height(canvas);
        cairo_set_source_rgb(cr, 1.0, 1.0, 1.0);
        cairo_paint(cr);
        if (W <= 4 || H <= 4) return;
        const Geom g = geomFor(canvas);
        auto X = [&](int gx) { return g.ox + gx * kCell; };
        auto Y = [&](int gy) { return g.oy + gy * kCell; };

        // grid dots
        cairo_set_source_rgb(cr, 0.80, 0.83, 0.88);
        for (int gy = 0; gy <= Schematic::kRows; ++gy) {
            for (int gx = 0; gx <= Schematic::kCols; ++gx) {
                cairo_new_sub_path(cr);
                cairo_arc(cr, X(gx), Y(gy), 1.1, 0.0, 2.0 * kPi);
            }
        }
        cairo_fill(cr);

        const std::vector<SchematicComponent>& comps = model.components();
        const std::vector<SchematicWire>& wires = model.wires();
        const bool hasLive = liveLoaded && live.loaded() && net.ok;

        std::vector<double> nodeV(static_cast<std::size_t>(net.nodeCount) + 1, 0.0);
        double vmax = 1e-12;
        if (hasLive) {
            for (int n = 1; n <= net.nodeCount; ++n) {
                const std::vector<double>& tr = live.channelTrace(n - 1);
                if (!tr.empty()) {
                    nodeV[static_cast<std::size_t>(n)] = tr.back();
                    vmax = std::max(vmax, std::fabs(tr.back()));
                }
            }
        }
        auto colorForVoltage = [&](int node, double& r, double& gg, double& b) {
            if (!hasLive) {
                r = 0.32;
                gg = 0.35;
                b = 0.40;
                return;
            }
            double t = nodeV[static_cast<std::size_t>(node)] / vmax;
            if (t > 1.0) t = 1.0;
            if (t < -1.0) t = -1.0;
            if (t >= 0.0) {
                r = 0.55 + (0.90 - 0.55) * t;
                gg = 0.55 + (0.18 - 0.55) * t;
                b = 0.55 + (0.12 - 0.55) * t;
            } else {
                const double a = -t;
                r = 0.55 + (0.10 - 0.55) * a;
                gg = 0.55 + (0.34 - 0.55) * a;
                b = 0.55 + (0.86 - 0.55) * a;
            }
        };

        // wires
        cairo_set_line_cap(cr, CAIRO_LINE_CAP_ROUND);
        for (std::size_t wi = 0; wi < wires.size(); ++wi) {
            const SchematicWire& w = wires[wi];
            const bool isSel = (sel == Sel::Wire && selWire == static_cast<int>(wi));
            if (isSel) {
                cairo_set_source_rgba(cr, 0.21, 0.52, 0.89, 0.28);
                cairo_set_line_width(cr, 9.0);
                cairo_move_to(cr, X(w.x1), Y(w.y1));
                cairo_line_to(cr, X(w.x2), Y(w.y2));
                cairo_stroke(cr);
            }
            double r = 0.32, gg = 0.35, b = 0.40;
            if (hasLive && wi < net.wireNode.size())
                colorForVoltage(net.wireNode[wi], r, gg, b);
            cairo_set_source_rgb(cr, r, gg, b);
            cairo_set_line_width(cr, 2.6);
            cairo_move_to(cr, X(w.x1), Y(w.y1));
            cairo_line_to(cr, X(w.x2), Y(w.y2));
            cairo_stroke(cr);
        }

        // gate chips (same grid as the analog parts; fill reflects output level)
        const std::vector<SchematicGate>& gates = model.gates();
        for (std::size_t gi = 0; gi < gates.size(); ++gi) {
            const SchematicGate& gt = gates[gi];
            const bool isSel = (sel == Sel::Gate && selId == gt.id);
            const double x0 = X(gt.x), y0 = Y(gt.y);
            if (isSel) {
                cairo_set_source_rgba(cr, 0.21, 0.52, 0.89, 0.12);
                cairo_rectangle(cr, x0 - 3.0, y0 - 3.0, 2.0 * kCell + 6.0, 2.0 * kCell + 6.0);
                cairo_fill(cr);
                cairo_set_source_rgba(cr, 0.21, 0.52, 0.89, 0.85);
                cairo_set_line_width(cr, 1.6);
                const double dash[] = {7.0, 5.0};
                cairo_set_dash(cr, dash, 2, 0.0);
                cairo_rectangle(cr, x0 - 3.0, y0 - 3.0, 2.0 * kCell + 6.0, 2.0 * kCell + 6.0);
                cairo_stroke(cr);
                cairo_set_dash(cr, nullptr, 0, 0.0);
            }
            double fr = 0.985, fg = 0.98, fb = 0.955;
            const int outPin = gt.mainOutPin();
            const bool haveOut = hasLive && live.stepCount() > 0 && gi < net.gateNet.size() &&
                                 outPin >= 0 &&
                                 outPin < static_cast<int>(net.gateNet[gi].pinNodes.size());
            if (haveOut && gt.vdd > 0.0) {
                const int outNode = net.gateNet[gi].pinNodes[static_cast<std::size_t>(outPin)];
                double vout = 0.0;
                if (outNode > 0 && outNode <= net.nodeCount)
                    vout = nodeV[static_cast<std::size_t>(outNode)];
                double t = vout / gt.vdd;
                t = std::max(0.0, std::min(1.0, t));
                fr = 0.80 + (1.00 - 0.80) * t;
                fg = 0.88 + (0.84 - 0.88) * t;
                fb = 0.97 + (0.56 - 0.97) * t;
            }
            drawGateChip(cr, gt, X(gt.x + 1), Y(gt.y + 1), kCell, fr, fg, fb);
            for (int p = 0; p < gt.pinCount(); ++p) {
                const double px = X(gt.pinX(p)), py = Y(gt.pinY(p));
                double r = 0.13, gg = 0.15, b = 0.18;
                if (hasLive && live.stepCount() > 0 && gi < net.gateNet.size() &&
                    p < static_cast<int>(net.gateNet[gi].pinNodes.size())) {
                    const int node =
                        net.gateNet[gi].pinNodes[static_cast<std::size_t>(p)];
                    colorForVoltage(node, r, gg, b);
                }
                cairo_set_source_rgb(cr, r, gg, b);
                cairo_arc(cr, px, py, 2.6, 0.0, 2.0 * kPi);
                cairo_fill(cr);
            }
            const std::string label = gt.name + " " + Schematic::gateKindName(gt.kind) + "·" +
                                      Schematic::gateModelTag(gt.model);
            drawText(cr, X(gt.x + 1), Y(gt.y) - 7.0, label, 0.10, 0.12, 0.16, 11.0, true, true);
        }

        // symbols
        for (const SchematicComponent& c : comps) {
            const bool isSel = (sel == Sel::Comp && selId == c.id);
            if (c.kind == Kind::Ground) {
                if (isSel) {
                    cairo_set_source_rgba(cr, 0.21, 0.52, 0.89, 0.25);
                    cairo_arc(cr, X(c.x), Y(c.y), 13.0, 0.0, 2.0 * kPi);
                    cairo_fill(cr);
                }
                drawGround(cr, X(c.x), Y(c.y));
                cairo_set_source_rgb(cr, 0.13, 0.15, 0.18);
                cairo_arc(cr, X(c.x), Y(c.y), 2.0, 0.0, 2.0 * kPi);
                cairo_fill(cr);
                continue;
            }
            const double ax = X(c.x), ay = Y(c.y);
            const double bx = X(c.pinBx()), by = Y(c.pinBy());
            if (isSel) {
                cairo_set_source_rgba(cr, 0.21, 0.52, 0.89, 0.24);
                cairo_set_line_width(cr, 13.0);
                cairo_set_line_cap(cr, CAIRO_LINE_CAP_ROUND);
                cairo_move_to(cr, ax, ay);
                cairo_line_to(cr, bx, by);
                cairo_stroke(cr);
            }
            drawSymbol(cr, c, ax, ay, bx, by);
            cairo_set_source_rgb(cr, 0.13, 0.15, 0.18);
            cairo_arc(cr, ax, ay, 2.0, 0.0, 2.0 * kPi);
            cairo_fill(cr);
            cairo_arc(cr, bx, by, 2.0, 0.0, 2.0 * kPi);
            cairo_fill(cr);
        }

        // symbol labels
        for (const SchematicComponent& c : comps) {
            if (c.kind == Kind::Ground) {
                drawText(cr, X(c.x) + 13.0, Y(c.y) + 13.0, "GND", 0.40, 0.43, 0.48, 11.0, false,
                         false);
                continue;
            }
            const double ax = X(c.x), ay = Y(c.y);
            const double bx = X(c.pinBx()), by = Y(c.pinBy());
            const double mx = (ax + bx) * 0.5, my = (ay + by) * 0.5;
            if (c.horizontal) {
                drawText(cr, mx, my - 16.0, c.name, 0.10, 0.12, 0.16, 12.0, true, true);
                drawText(cr, mx, my + 23.0, Schematic::formatValue(c.kind, c.value), 0.36, 0.40,
                         0.46, 11.0, false, true);
            } else {
                drawText(cr, mx + 19.0, my - 1.0, c.name, 0.10, 0.12, 0.16, 12.0, true, false);
                drawText(cr, mx + 19.0, my + 14.0, Schematic::formatValue(c.kind, c.value), 0.36,
                         0.40, 0.46, 11.0, false, false);
            }
        }

        // node voltage labels on the longest wire of each net (after first step)
        if (hasLive && live.stepCount() > 0) {
            for (int n = 1; n <= net.nodeCount; ++n) {
                int best = -1;
                int bestLen = -1;
                for (std::size_t wi = 0; wi < wires.size() && wi < net.wireNode.size(); ++wi) {
                    if (net.wireNode[wi] != n) continue;
                    const int len =
                        (wires[wi].x2 - wires[wi].x1) + (wires[wi].y2 - wires[wi].y1);
                    if (len > bestLen) {
                        bestLen = len;
                        best = static_cast<int>(wi);
                    }
                }
                if (best < 0) continue;
                const SchematicWire& w = wires[static_cast<std::size_t>(best)];
                const double mx = (X(w.x1) + X(w.x2)) * 0.5;
                const double my = (Y(w.y1) + Y(w.y2)) * 0.5;
                const std::string txt = formatSi(nodeV[static_cast<std::size_t>(n)], "V");
                if (w.y1 == w.y2)
                    drawText(cr, mx, my + 17.0, txt, 0.22, 0.25, 0.30, 11.0, false, true);
                else
                    drawText(cr, mx + 8.0, my + 4.0, txt, 0.22, 0.25, 0.30, 11.0, false, false);
            }
        }

        // moving current dots along components (pin A -> pin B for positive I)
        if (hasLive && comps.size() == dotPhase.size()) {
            std::vector<double> currents(comps.size(), 0.0);
            double iRef = 0.0;
            for (std::size_t i = 0; i < comps.size(); ++i) {
                const int ord = (i < net.componentElement.size()) ? net.componentElement[i] : -1;
                if (ord < 0) continue;
                const std::vector<double>& tr = live.channelTrace(net.nodeCount + ord);
                if (!tr.empty()) {
                    currents[i] = tr.back();
                    iRef = std::max(iRef, std::fabs(tr.back()));
                }
            }
            if (iRef > 1e-15) {
                for (std::size_t i = 0; i < comps.size(); ++i) {
                    if (comps[i].kind == Kind::Ground) continue;
                    if (std::fabs(currents[i]) < iRef * 0.02) continue;
                    const double ax = X(comps[i].x), ay = Y(comps[i].y);
                    const double bx = X(comps[i].pinBx()), by = Y(comps[i].pinBy());
                    const double alpha =
                        0.45 + 0.45 * std::min(1.0, std::fabs(currents[i]) / iRef);
                    cairo_set_source_rgba(cr, 1.0, 0.55, 0.05, alpha);
                    for (int k = 0; k < 3; ++k) {
                        double f = dotPhase[i] + static_cast<double>(k) / 3.0;
                        f -= std::floor(f);
                        cairo_new_sub_path(cr);
                        cairo_arc(cr, ax + (bx - ax) * f, ay + (by - ay) * f, 2.8, 0.0,
                                  2.0 * kPi);
                    }
                    cairo_fill(cr);
                }
            }
        }

        // moving current dots on wires (KCL-estimated flow per unit segment)
        if (hasLive && live.stepCount() > 0 && !wireFlows.empty()) {
            double flowRef = 1e-15;
            for (const SchematicWireCurrent& w : wireFlows)
                flowRef = std::max(flowRef, std::fabs(w.current));
            for (const SchematicWireCurrent& w : wireFlows) {
                if (std::fabs(w.current) < flowRef * 0.02) continue;
                const long long key = segmentKey(w);
                double p = 0.0;
                auto it = wirePhase.find(key);
                if (it != wirePhase.end()) p = it->second;
                const double ax = X(w.x1), ay = Y(w.y1);
                const double bx = X(w.x2), by = Y(w.y2);
                const double alpha =
                    0.45 + 0.40 * std::min(1.0, std::fabs(w.current) / flowRef);
                cairo_set_source_rgba(cr, 1.0, 0.55, 0.05, alpha);
                cairo_arc(cr, ax + (bx - ax) * p, ay + (by - ay) * p, 2.7, 0.0, 2.0 * kPi);
                cairo_fill(cr);
            }
        }

        // wire drag preview
        if (wireMode && wiring) {
            const bool aligned = (wireStartX == wireCurX) || (wireStartY == wireCurY);
            const bool distinct = !(wireStartX == wireCurX && wireStartY == wireCurY);
            if (aligned)
                cairo_set_source_rgba(cr, 0.15, 0.45, 0.85, 0.85);
            else
                cairo_set_source_rgba(cr, 0.85, 0.25, 0.20, 0.85);
            cairo_set_line_width(cr, 2.2);
            const double dash[] = {6.0, 4.0};
            cairo_set_dash(cr, dash, 2, 0.0);
            cairo_move_to(cr, X(wireStartX), Y(wireStartY));
            cairo_line_to(cr, X(wireCurX), Y(wireCurY));
            cairo_stroke(cr);
            cairo_set_dash(cr, nullptr, 0, 0.0);
            if (distinct && aligned) {
                cairo_arc(cr, X(wireCurX), Y(wireCurY), 4.0, 0.0, 2.0 * kPi);
                cairo_stroke(cr);
            }
        }
    }

    // ---------------- GTK callbacks ----------------
    static gboolean cbTick(gpointer data) {
        Impl* d = static_cast<Impl*>(data);
        return d->onTick();
    }
    static void cbAdd(GtkWidget*, gpointer data) { static_cast<Impl*>(data)->addFromUi(); }
    static void cbWireToggled(GtkToggleButton* btn, gpointer data) {
        Impl* d = static_cast<Impl*>(data);
        d->wireMode = gtk_toggle_button_get_active(btn) != FALSE;
        d->wiring = false;
        d->msg = d->wireMode ? "画线：在网格点按下并拖到同一行/列的另一点" : "";
        d->refresh();
    }
    static void cbRotate(GtkWidget*, gpointer data) {
        static_cast<Impl*>(data)->rotateSelected();
    }
    static void cbDelete(GtkWidget*, gpointer data) {
        static_cast<Impl*>(data)->deleteSelected();
    }
    static void cbClear(GtkWidget*, gpointer data) { static_cast<Impl*>(data)->clearAll(); }
    static void cbDemo(GtkWidget*, gpointer data) {
        Impl* d = static_cast<Impl*>(data);
        d->loadDemo(gtk_combo_box_get_active(GTK_COMBO_BOX(d->demoCombo)));
    }
    static void cbAddGate(GtkWidget*, gpointer data) {
        static_cast<Impl*>(data)->addGateFromUi();
    }
    static void cbGateUiChanged(GtkWidget*, gpointer data) {
        static_cast<Impl*>(data)->gateUiChanged();
    }
    static void cbGateApply(GtkWidget*, gpointer data) {
        static_cast<Impl*>(data)->applyGateFromUi();
    }
    static void cbApplyValue(GtkWidget*, gpointer data) {
        static_cast<Impl*>(data)->applyValueFromUi();
    }
    static void cbStartClicked(GtkWidget*, gpointer data) {
        Impl* d = static_cast<Impl*>(data);
        if (d->timer != 0)
            d->pauseLive();
        else
            d->startLive();
    }
    static void cbStartStop(GtkWidget*, gpointer data) {
        static_cast<Impl*>(data)->startLive();
    }
    static void cbReset(GtkWidget*, gpointer data) {
        static_cast<Impl*>(data)->resetLive();
    }
    static gboolean cbDraw(GtkWidget*, cairo_t* cr, gpointer data) {
        static_cast<Impl*>(data)->draw(cr);
        return FALSE;
    }
    static gboolean cbPress(GtkWidget*, GdkEventButton* ev, gpointer data) {
        if (ev->type != GDK_BUTTON_PRESS || ev->button != 1) return FALSE;
        static_cast<Impl*>(data)->onPress(ev->x, ev->y);
        return TRUE;
    }
    static gboolean cbRelease(GtkWidget*, GdkEventButton* ev, gpointer data) {
        if (ev->button != 1) return FALSE;
        static_cast<Impl*>(data)->onRelease();
        return TRUE;
    }
    static gboolean cbMotion(GtkWidget*, GdkEventMotion* ev, gpointer data) {
        static_cast<Impl*>(data)->onMotion(ev->x, ev->y);
        return FALSE;
    }
};

SchematicPage::SchematicPage() : impl_(new Impl()) { impl_->init(); }
SchematicPage::~SchematicPage() { impl_->stopTimer(); }

GtkWidget* SchematicPage::widget() const { return impl_->page; }
void SchematicPage::startLive() { impl_->startLive(); }
void SchematicPage::pauseLive() { impl_->pauseLive(); }
void SchematicPage::resetLive() { impl_->resetLive(); }

bool SchematicPage::selectComponentByIndex(int index) {
    Impl& d = *impl_;
    if (index < 0 || index >= static_cast<int>(d.model.components().size())) return false;
    d.selectComponent(d.model.components()[static_cast<std::size_t>(index)].id);
    return true;
}

bool SchematicPage::applyValueFromEntry(double value) {
    Impl& d = *impl_;
    if (!d.valueEntry) return false;
    char buf[48];
    std::snprintf(buf, sizeof(buf), "%.9g", value);
    gtk_entry_set_text(GTK_ENTRY(d.valueEntry), buf);
    return d.applyValueFromUi();
}

bool SchematicPage::selectGateByIndex(int index) {
    Impl& d = *impl_;
    if (index < 0 || index >= static_cast<int>(d.model.gates().size())) return false;
    d.selectGate(d.model.gates()[static_cast<std::size_t>(index)].id);
    return true;
}

bool SchematicPage::setSelectedGateModel(int modelIndex) {
    Impl& d = *impl_;
    if (d.sel != Impl::Sel::Gate || !d.model.gate(d.selId)) return false;
    if (modelIndex < 0 || modelIndex > 2) return false;
    const int before = gtk_combo_box_get_active(GTK_COMBO_BOX(d.gateModelCombo));
    gtk_combo_box_set_active(GTK_COMBO_BOX(d.gateModelCombo), modelIndex);
    if (before == modelIndex) d.gateUiChanged();  // "changed" not fired when unchanged
    return d.sel == Impl::Sel::Gate && d.model.gate(d.selId) &&
           d.model.gate(d.selId)->model == gateModelFromIndex(modelIndex);
}

bool SchematicPage::applyGateParam(const std::string& name, double value) {
    Impl& d = *impl_;
    if (d.sel != Impl::Sel::Gate || !d.model.gate(d.selId)) return false;
    GtkWidget* e = nullptr;
    if (name == "vdd")
        e = d.gateVddEntry;
    else if (name == "vth")
        e = d.gateVthEntry;
    else if (name == "ron")
        e = d.gateRonEntry;
    else if (name == "roff")
        e = d.gateRoffEntry;
    else if (name == "vto")
        e = d.gateVtoEntry;
    else if (name == "kp")
        e = d.gateKpEntry;
    else if (name == "rb")
        e = d.gateRbEntry;
    else if (name == "rc")
        e = d.gateRcEntry;
    else if (name == "beta")
        e = d.gateBetaEntry;
    else
        return false;
    if (!e) return false;
    char buf[48];
    std::snprintf(buf, sizeof(buf), "%.9g", value);
    gtk_entry_set_text(GTK_ENTRY(e), buf);
    d.applyGateFromUi();
    return d.error.empty() && d.model.gate(d.selId) != nullptr;
}

int SchematicPage::advanceSteps(int steps) { return impl_->advanceSteps(steps); }
void SchematicPage::loadDemo(int index) { impl_->loadDemo(index < 0 ? 0 : (index > 3 ? 0 : index)); }
void SchematicPage::setSpeedIndex(int index) { impl_->setSpeedIndex(index); }
std::string SchematicPage::statusText() const { return impl_->statusLine(); }
int SchematicPage::componentCount() const {
    return static_cast<int>(impl_->model.components().size());
}
int SchematicPage::gateCount() const { return static_cast<int>(impl_->model.gates().size()); }

} // namespace gui
} // namespace cao2
