/** @file src/digital_view.hpp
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
#ifndef CAO2_GUI_DIGITAL_VIEW_HPP_
#define CAO2_GUI_DIGITAL_VIEW_HPP_

#include <gtk/gtk.h>

#include <memory>
#include <string>

namespace cao2 {
namespace gui {

/// Digital circuit workspace: a symbol palette, a KiCad-Eeschema-style
/// schematic canvas (ghost placement, click-click orthogonal wiring, drag,
/// rotate, delete, junction dots) and a live logic simulation with coloured
/// nets, LEDs, clickable switches, clocks and a timing-diagram strip.
class DigitalPage {
public:
    DigitalPage();
    ~DigitalPage();
    DigitalPage(const DigitalPage&) = delete;
    DigitalPage& operator=(const DigitalPage&) = delete;

    GtkWidget* widget() const;

    // --- scripted UI helpers (used by --capture; same code paths as the UI) ---
    void startLive();
    void pauseLive();
    void resetSim();
    void stepTicks(int count);
    void loadDemo(int index);
    bool setSwitchByIndex(int switchOrdinal, int value);
    int switchCount() const;
    void setSpeedIndex(int index);
    bool selectComponentByIndex(int index);
    std::string statusText() const;
    int componentCount() const;

private:
    struct Impl;
    std::unique_ptr<Impl> impl_;
};

} // namespace gui
} // namespace cao2
#endif
