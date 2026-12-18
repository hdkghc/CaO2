/** @file src/main.cpp
 *  @brief GTK calculator simulator front-end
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

#include <gtk/gtk.h>
#include <string>

#include "cas/parser.hpp"
#include "cas/printer.hpp"
#include "cas/simplify.hpp"

using namespace CAS;

static GtkWidget* g_entry = nullptr;
static GtkWidget* g_result = nullptr;

// evaluate one line with the CAS engine
static void on_evaluate(GtkWidget* /*btn*/, gpointer /*data*/) {
    const gchar* text = gtk_entry_get_text(GTK_ENTRY(g_entry));
    Parser p;
    Exptree* tree = p.parse(text);
    if (!tree) {
        gtk_label_set_text(GTK_LABEL(g_result), ("ERR: " + p.getError()).c_str());
        return;
    }
    Exptree* result = simplify(tree);
    std::string out = printTree(result);
    freeTree(result);
    gtk_label_set_text(GTK_LABEL(g_result), out.c_str());
}

static void on_quit(GtkWidget* /*btn*/, gpointer /*data*/) {
    gtk_main_quit();
}

int main(int argc, char* argv[]) {
    gtk_init(&argc, &argv);

    GtkWidget* window = gtk_window_new(GTK_WINDOW_TOPLEVEL);
    gtk_window_set_title(GTK_WINDOW(window), "CaO2 Simulator (GTK)");
    gtk_window_set_default_size(GTK_WINDOW(window), 480, 240);
    gtk_container_set_border_width(GTK_CONTAINER(window), 12);
    g_signal_connect(window, "destroy", G_CALLBACK(gtk_main_quit), nullptr);

    GtkWidget* box = gtk_box_new(GTK_ORIENTATION_VERTICAL, 8);
    gtk_container_add(GTK_CONTAINER(window), box);

    g_entry = gtk_entry_new();
    gtk_entry_set_placeholder_text(GTK_ENTRY(g_entry), "e.g. diff(x^3,x) or solve(x^2-5*x+6=0,x)");
    gtk_box_pack_start(GTK_BOX(box), g_entry, FALSE, FALSE, 0);

    GtkWidget* eval = gtk_button_new_with_label("Evaluate (=)");
    g_signal_connect(eval, "clicked", G_CALLBACK(on_evaluate), nullptr);
    gtk_box_pack_start(GTK_BOX(box), eval, FALSE, FALSE, 0);

    g_result = gtk_label_new("result");
    gtk_label_set_selectable(GTK_LABEL(g_result), TRUE);
    gtk_label_set_line_wrap(GTK_LABEL(g_result), TRUE);
    gtk_box_pack_start(GTK_BOX(box), g_result, FALSE, FALSE, 0);

    GtkWidget* quit = gtk_button_new_with_label("Quit");
    g_signal_connect(quit, "clicked", G_CALLBACK(on_quit), nullptr);
    gtk_box_pack_start(GTK_BOX(box), quit, FALSE, FALSE, 0);

    gtk_widget_show_all(window);
    gtk_main();
    return 0;
}
