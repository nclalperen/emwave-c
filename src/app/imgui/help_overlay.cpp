#include "help_overlay.h"

void draw_help_overlay(UiSession& ui) {
    ImGuiIO& io = ImGui::GetIO();
    if (!ui.show_help_overlay) return;
    ImGui::SetNextWindowSize(ImVec2(600.0f, 400.0f), ImGuiCond_FirstUseEver);
    ImGui::SetNextWindowPos(ImVec2(io.DisplaySize.x * 0.5f, io.DisplaySize.y * 0.5f),
                            ImGuiCond_Appearing,
                            ImVec2(0.5f, 0.5f));
    ImGui::PushStyleColor(ImGuiCol_WindowBg, ImVec4(0.08f, 0.08f, 0.10f, 1.0f));
    ImGui::PushStyleColor(ImGuiCol_ChildBg, ImVec4(0.08f, 0.08f, 0.10f, 1.0f));
    ImGui::PushStyleVar(ImGuiStyleVar_WindowRounding, 6.0f);
    ImGui::PushStyleVar(ImGuiStyleVar_WindowBorderSize, 1.0f);
    bool help_open = ImGui::Begin("Keyboard Shortcuts & Help",
                                  &ui.show_help_overlay,
                                  ImGuiWindowFlags_NoCollapse | ImGuiWindowFlags_NoDocking);
    if (help_open) {
        if (ImGui::BeginTabBar("HelpTabs")) {
            if (ImGui::BeginTabItem("Shortcuts")) {
                ImGui::TextUnformatted("File Operations");
                ImGui::Separator();
                ImGui::Columns(2, "file_ops_cols", false);
                ImGui::SetColumnWidth(0, 140.0f);
                ImGui::TextUnformatted("Ctrl+S");
                ImGui::NextColumn();
                ImGui::TextUnformatted("Save configuration");
                ImGui::NextColumn();
                ImGui::TextUnformatted("F2");
                ImGui::NextColumn();
                ImGui::TextUnformatted("Save screenshot");
                ImGui::NextColumn();
                ImGui::TextUnformatted("F3");
                ImGui::NextColumn();
                ImGui::TextUnformatted("Export scope FFT");
                ImGui::NextColumn();
                ImGui::TextUnformatted("F5");
                ImGui::NextColumn();
                ImGui::TextUnformatted("Load waveguide preset");
                ImGui::NextColumn();
                ImGui::TextUnformatted("F6");
                ImGui::NextColumn();
                ImGui::TextUnformatted("Load CPW filter preset");
                ImGui::Columns(1);

                ImGui::Separator();
                ImGui::TextWrapped("Workflow:");
                ImGui::BulletText(
                    "Direct manipulation: Paint materials (M/U/I/O/P), drag sources with mouse");
                ImGui::BulletText(
                    "Presets: F5 (waveguide), F6 (CPW filter)");
                ImGui::BulletText(
                    "Save/Load: Ctrl+S saves to configs/saved_config.json");
                ImGui::BulletText(
                    "Materials menu \xE2\x86\x92 Material Browser to select materials");
                ImGui::BulletText(
                    "Numpad 1-8: Quick-select materials");
                ImGui::BulletText(
                    "I/O/P keys only in legacy mode (no material selected)");
                ImGui::BulletText("Viewports: Alt+1/2/3/4 for Single/H/V/Quad; hover sets active");
                ImGui::BulletText("Viz mode per viewport via toolbar; sync zoom/pan toggles available");
                ImGui::BulletText("Zoom: Mouse wheel, Ctrl+= / Ctrl+-, Reset: Ctrl+0 or Home");
                ImGui::BulletText("Pan: Middle drag or Shift+Right drag, Arrow keys (Shift = fast)");

                ImGui::Separator();
                ImGui::TextUnformatted("Press F1 again to close this window.");
                ImGui::EndTabItem();
            }
            if (ImGui::BeginTabItem("Materials & Visualization")) {
                ImGui::TextUnformatted("Material Library:");
                ImGui::BulletText("Materials menu \xE2\x86\x92 Material Browser");
                ImGui::BulletText("Select from 11 curated EM materials");
                ImGui::BulletText("4 Metals: Copper, Gold, Silver, Aluminum");
                ImGui::BulletText("7 Dielectrics: Air, FR4, Rogers, Teflon, Silicon, Glass, Alumina");
                ImGui::BulletText("Each material has accurate \xCE\xB5\xE1\xB5\xBD, tan(δ), σ values");
                ImGui::BulletText("Numpad 1-8: Quick-select materials");
                ImGui::BulletText("I/O/P: Legacy manual mode (when no material selected)");
                ImGui::Spacing();
                ImGui::TextUnformatted("Material Visualization:");
                ImGui::BulletText("E key: Cycle view modes (Field \xE2\x86\x92 Material \xE2\x86\x92 Overlay)");
                ImGui::BulletText("View menu \xE2\x86\x92 toggles for overlay alpha, outlines, legend");
                ImGui::BulletText("Material legend lists library materials with colors");
                ImGui::Spacing();
                ImGui::TextUnformatted("View Modes:");
                ImGui::BulletText("Field: Standard Ez field visualization");
                ImGui::BulletText("Material: Show eps distribution with material colors");
                ImGui::BulletText("Overlay: Field + semi-transparent material layer");
                ImGui::BulletText("Per-viewport viz: toolbar selector (Field/Material/Overlay/Magnitude)");
                ImGui::BulletText("Layouts: Alt+1/2/3/4 (Single/Horz/Vert/Quad), hover sets active pane");
                ImGui::BulletText("Sync: optional sync zoom/pan toggles in toolbar");
                ImGui::Spacing();
                ImGui::TextUnformatted("S-Parameters:");
                ImGui::BulletText("Analysis menu \xE2\x86\x92 S-Parameters window");
                ImGui::BulletText("Plots show S21 vs frequency, and S11 and VSWR if the file has them");
                ImGui::BulletText("-3 dB bandwidth markers derived from peak S21");
                ImGui::BulletText("Export enhanced CSV with VSWR and annotations");
                ImGui::BulletText("Smith Chart window visualizes reflection coefficients");
                ImGui::EndTabItem();
            }
            ImGui::EndTabBar();
        }
    }
    ImGui::End();
    ImGui::PopStyleVar(2);
    ImGui::PopStyleColor(2);
}
