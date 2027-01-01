/** @file src/schematic_view.hpp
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
#ifndef CAO2_GUI_SCHEMATIC_VIEW_HPP_
#define CAO2_GUI_SCHEMATIC_VIEW_HPP_

#include <gtk/gtk.h>

#include <memory>
#include <string>

namespace cao2 {
namespace gui {

/// Interactive circuit-diagram page: place components on a grid, wire them
/// with drag gestures, edit values and simulate live with colored nets and
/// moving current dots (in the spirit of browser circuit simulators).
class SchematicPage {
public:
    SchematicPage();
    ~SchematicPage();
    SchematicPage(const SchematicPage&) = delete;
    SchematicPage& operator=(const SchematicPage&) = delete;

    GtkWidget* widget() const;

    // --- scripted UI helpers (used by --capture; same code paths as the UI) ---
    void startLive();
    void pauseLive();
    void resetLive();
    bool selectComponentByIndex(int index);  ///< select i-th model component
    bool selectGateByIndex(int index);       ///< select i-th gate chip
    bool applyValueFromEntry(double value);  ///< fills value entry and applies
    bool setSelectedGateModel(int modelIndex);  ///< 0 ideal / 1 CMOS / 2 BJT
    bool applyGateParam(const std::string& name, double value);  ///< vdd/vth/ron/roff/vto/kp/rb/rc/beta
    int advanceSteps(int steps);             ///< deterministic stepping, returns steps taken
    void loadDemo(int index);                ///< 0 RC, 1 CMOS mix, 2 BJT mix
    void setSpeedIndex(int index);
    std::string statusText() const;
    int componentCount() const;
    int gateCount() const;

private:
    struct Impl;
    std::unique_ptr<Impl> impl_;
};

} // namespace gui
} // namespace cao2
#endif
