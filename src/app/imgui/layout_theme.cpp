#include "layout_theme.h"

#include "ui_render.h"
#include "imgui_internal.h"

#include <algorithm>

void draw_toolbar_icon(ImDrawList* dl, ImVec2 pos, ImVec2 size, ToolbarIcon icon, ImU32 col) {
    if (!dl) return;
    const float w = size.x;
    const float h = size.y;
    const float cx = pos.x + w * 0.5f;
    const float cy = pos.y + h * 0.5f;
    const float r  = ImMin(w, h) * 0.22f;
    const float thick = 2.0f;
    switch (icon) {
        case ICON_SRC_ADD: {
            dl->AddCircleFilled(ImVec2(pos.x + w * 0.2f, pos.y + h * 0.75f), r * 0.9f, col);
            dl->AddLine(ImVec2(pos.x + w * 0.35f, pos.y + h * 0.6f), ImVec2(pos.x + w * 0.85f, pos.y + h * 0.2f), col, thick);
            dl->AddLine(ImVec2(pos.x + w * 0.35f, pos.y + h * 0.4f), ImVec2(pos.x + w * 0.8f, pos.y + h * 0.05f), col, thick * 0.8f);
            dl->AddLine(ImVec2(pos.x + w * 0.12f, pos.y + h * 0.15f), ImVec2(pos.x + w * 0.32f, pos.y + h * 0.15f), col, thick);
            dl->AddLine(ImVec2(pos.x + w * 0.22f, pos.y + h * 0.05f), ImVec2(pos.x + w * 0.22f, pos.y + h * 0.25f), col, thick);
        } break;
        case ICON_BLOCK_ADD: {
            ImVec2 p0(pos.x + w * 0.18f, pos.y + h * 0.22f);
            ImVec2 p1(pos.x + w * 0.82f, pos.y + h * 0.22f);
            ImVec2 p2(pos.x + w * 0.82f, pos.y + h * 0.72f);
            ImVec2 p3(pos.x + w * 0.18f, pos.y + h * 0.72f);
            dl->AddRect(p0, p2, col, 2.0f, 0, thick);
            dl->AddLine(ImVec2(cx, p0.y), ImVec2(cx, p2.y), col, thick);
            dl->AddLine(ImVec2(p0.x, cy), ImVec2(p1.x, cy), col, thick);
            dl->AddLine(ImVec2(pos.x + w * 0.1f, pos.y + h * 0.1f), ImVec2(pos.x + w * 0.28f, pos.y + h * 0.1f), col, thick);
            dl->AddLine(ImVec2(pos.x + w * 0.19f, pos.y + h * 0.02f), ImVec2(pos.x + w * 0.19f, pos.y + h * 0.18f), col, thick);
        } break;
        case ICON_REGION: {
            dl->AddRect(ImVec2(pos.x + w * 0.22f, pos.y + h * 0.22f),
                        ImVec2(pos.x + w * 0.78f, pos.y + h * 0.78f),
                        col, 2.0f, 0, thick);
            dl->AddRect(ImVec2(pos.x + w * 0.1f, pos.y + h * 0.1f),
                        ImVec2(pos.x + w * 0.9f, pos.y + h * 0.9f),
                        col, 2.0f, 0, thick * 0.6f);
        } break;
        case ICON_SNAP: {
            dl->AddRect(ImVec2(pos.x + w * 0.2f, pos.y + h * 0.2f),
                        ImVec2(pos.x + w * 0.8f, pos.y + h * 0.8f),
                        col, 3.0f, 0, thick);
            dl->AddLine(ImVec2(pos.x + w * 0.2f, cy), ImVec2(pos.x + w * 0.8f, cy), col, thick);
            dl->AddLine(ImVec2(cx, pos.y + h * 0.2f), ImVec2(cx, pos.y + h * 0.8f), col, thick);
        } break;
        case ICON_PAINT: {
            dl->AddLine(ImVec2(pos.x + w * 0.25f, pos.y + h * 0.25f),
                        ImVec2(pos.x + w * 0.7f, pos.y + h * 0.7f), col, thick);
            dl->AddRect(ImVec2(pos.x + w * 0.6f, pos.y + h * 0.18f),
                        ImVec2(pos.x + w * 0.8f, pos.y + h * 0.38f),
                        col, 2.0f, 0, thick);
            dl->AddLine(ImVec2(pos.x + w * 0.18f, pos.y + h * 0.72f),
                        ImVec2(pos.x + w * 0.35f, pos.y + h * 0.55f), col, thick);
        } break;
        case ICON_RESET_VIEW: {
            dl->AddTriangle(ImVec2(cx, pos.y + h * 0.18f),
                            ImVec2(pos.x + w * 0.22f, pos.y + h * 0.45f),
                            ImVec2(pos.x + w * 0.78f, pos.y + h * 0.45f),
                            col, thick);
            dl->AddRect(ImVec2(pos.x + w * 0.28f, pos.y + h * 0.5f),
                        ImVec2(pos.x + w * 0.72f, pos.y + h * 0.85f),
                        col, 1.5f, 1.5f, thick);
            dl->AddLine(ImVec2(cx, pos.y + h * 0.5f), ImVec2(cx, pos.y + h * 0.85f), col, thick);
        } break;
        case ICON_LAYOUT: {
            dl->AddRect(ImVec2(pos.x + w * 0.12f, pos.y + h * 0.18f),
                        ImVec2(pos.x + w * 0.88f, pos.y + h * 0.82f),
                        col, 2.0f, 0, thick);
            dl->AddLine(ImVec2(pos.x + w * 0.4f, pos.y + h * 0.18f),
                        ImVec2(pos.x + w * 0.4f, pos.y + h * 0.82f), col, thick);
            dl->AddLine(ImVec2(pos.x + w * 0.6f, pos.y + h * 0.18f),
                        ImVec2(pos.x + w * 0.6f, pos.y + h * 0.82f), col, thick);
            dl->AddLine(ImVec2(pos.x + w * 0.12f, pos.y + h * 0.6f),
                        ImVec2(pos.x + w * 0.88f, pos.y + h * 0.6f), col, thick);
        } break;
        case ICON_COMPOSER: {
            dl->AddCircle(ImVec2(cx, cy), ImMin(w, h) * 0.42f, col, 32, thick);
            dl->AddCircle(ImVec2(cx, cy), ImMin(w, h) * 0.18f, col, 32, thick);
            dl->AddLine(ImVec2(cx, pos.y + h * 0.12f), ImVec2(cx, pos.y + h * 0.22f), col, thick);
            dl->AddLine(ImVec2(cx, pos.y + h * 0.78f), ImVec2(cx, pos.y + h * 0.88f), col, thick);
        } break;
        case ICON_HELP: {
            dl->AddCircle(ImVec2(cx, cy), ImMin(w, h) * 0.42f, col, 32, thick);
            dl->AddBezierQuadratic(ImVec2(pos.x + w * 0.32f, pos.y + h * 0.36f),
                                   ImVec2(pos.x + w * 0.5f, pos.y + h * 0.2f),
                                   ImVec2(pos.x + w * 0.6f, pos.y + h * 0.36f),
                                   col, thick);
            dl->AddCircleFilled(ImVec2(cx, pos.y + h * 0.72f), 2.0f, col);
        } break;
        default:
            break;
    }
}

const char* const kToolbarWindowName = "##Toolbar";

void apply_layout_preset(ImGuiID dockspace_id, LayoutPreset preset) {
    if (dockspace_id == 0) return;
    ImGui::DockBuilderRemoveNode(dockspace_id);
    ImGui::DockBuilderAddNode(dockspace_id, ImGuiDockNodeFlags_DockSpace);

    // The splits are computed from the node size, which a new node does not have yet
    const ImVec2 size = ImGui::GetContentRegionAvail();
    ImGui::DockBuilderSetNodeSize(dockspace_id, size);
    const float toolbar_w = 64.0f;
    const float side_w = std::max(270.0f, size.x * 0.18f);

    ImGuiID dock_center = dockspace_id;
    ImGuiID dock_bottom = ImGui::DockBuilderSplitNode(dockspace_id, ImGuiDir_Down, 0.22f, nullptr, &dock_center);
    ImGuiID dock_toolbar = ImGui::DockBuilderSplitNode(dock_center, ImGuiDir_Left, toolbar_w / size.x, nullptr, &dock_center);
    ImGuiID dock_left = ImGui::DockBuilderSplitNode(dock_center, ImGuiDir_Left, side_w / (size.x - toolbar_w), nullptr, &dock_center);
    ImGuiID dock_right = ImGui::DockBuilderSplitNode(dock_center, ImGuiDir_Right, side_w / (size.x - toolbar_w - side_w), nullptr, &dock_center);

    // Split left into top/mid/bottom
    ImGuiID left_top = 0, left_rest = 0;
    ImGui::DockBuilderSplitNode(dock_left, ImGuiDir_Down, 0.38f, &left_top, &left_rest);
    ImGuiID left_mid = 0, left_bottom = 0;
    ImGui::DockBuilderSplitNode(left_rest, ImGuiDir_Down, 0.5f, &left_mid, &left_bottom);

    // Split right into top/mid
    ImGuiID right_top = 0, right_mid = 0;
    ImGui::DockBuilderSplitNode(dock_right, ImGuiDir_Down, 0.5f, &right_top, &right_mid);

    switch (preset) {
        case LAYOUT_BEGINNER: {
            ImGui::DockBuilderDockWindow(kToolbarWindowName, dock_toolbar);
            ImGui::DockBuilderDockWindow("Viewport", dock_center);
            ImGui::DockBuilderDockWindow("Scenes", left_top);
            ImGui::DockBuilderDockWindow("Grid & Domain", left_top);
            ImGui::DockBuilderDockWindow("Materials / Blocks", left_mid);
            ImGui::DockBuilderDockWindow("Material Legend", left_mid);
            ImGui::DockBuilderDockWindow("Sources", left_bottom);
            ImGui::DockBuilderDockWindow("Probes", right_top);
            ImGui::DockBuilderDockWindow("Run Controls", right_mid);
            ImGui::DockBuilderDockWindow("Run Settings", right_mid);
            ImGui::DockBuilderDockWindow("Scope", dock_bottom);
            ImGui::DockBuilderDockWindow("Log", dock_bottom);
            break;
        }
        case LAYOUT_POWER_USER: {
            ImGui::DockBuilderDockWindow(kToolbarWindowName, dock_toolbar);
            ImGui::DockBuilderDockWindow("Viewport", dock_center);
            ImGui::DockBuilderDockWindow("Scenes", left_top);
            ImGui::DockBuilderDockWindow("Grid & Domain", left_top);
            ImGui::DockBuilderDockWindow("Materials / Blocks", left_mid);
            ImGui::DockBuilderDockWindow("Material Legend", left_mid);
            ImGui::DockBuilderDockWindow("Sources", left_bottom);
            ImGui::DockBuilderDockWindow("Scope", dock_bottom);
            ImGui::DockBuilderDockWindow("Log", dock_bottom);
            ImGui::DockBuilderDockWindow("Probes", right_top);
            ImGui::DockBuilderDockWindow("Run Controls", right_mid);
            ImGui::DockBuilderDockWindow("Run Settings", right_mid);
            break;
        }
        case LAYOUT_ANALYSIS: {
            ImGui::DockBuilderDockWindow(kToolbarWindowName, dock_toolbar);
            ImGui::DockBuilderDockWindow("Viewport", dock_center);
            ImGui::DockBuilderDockWindow("Scenes", left_top);
            ImGui::DockBuilderDockWindow("Grid & Domain", left_top);
            ImGui::DockBuilderDockWindow("Materials / Blocks", left_mid);
            ImGui::DockBuilderDockWindow("Material Legend", left_mid);
            ImGui::DockBuilderDockWindow("Sources", left_bottom);
            ImGui::DockBuilderDockWindow("Scope", dock_bottom);
            ImGui::DockBuilderDockWindow("Log", dock_bottom);
            ImGui::DockBuilderDockWindow("S-Parameters", right_top);
            ImGui::DockBuilderDockWindow("Smith Chart", right_mid);
            ImGui::DockBuilderDockWindow("Probes", right_top);
            ImGui::DockBuilderDockWindow("Run Controls", right_mid);
            ImGui::DockBuilderDockWindow("Run Settings", right_mid);
            break;
        }
        case LAYOUT_CANVAS_FIRST: {
            ImGui::DockBuilderDockWindow(kToolbarWindowName, dock_toolbar);
            ImGui::DockBuilderDockWindow("Viewport", dock_center);
            ImGui::DockBuilderDockWindow("Scenes", left_top);
            ImGui::DockBuilderDockWindow("Grid & Domain", left_top);
            ImGui::DockBuilderDockWindow("Materials / Blocks", left_mid);
            ImGui::DockBuilderDockWindow("Material Legend", left_mid);
            ImGui::DockBuilderDockWindow("Sources", left_bottom);
            ImGui::DockBuilderDockWindow("Run Controls", right_top);
            ImGui::DockBuilderDockWindow("Run Settings", right_top);
            ImGui::DockBuilderDockWindow("Probes", right_mid);
            ImGui::DockBuilderDockWindow("Scope", dock_bottom);
            ImGui::DockBuilderDockWindow("Log", dock_bottom);
            break;
        }
        default:
            break;
    }

    // Toolbar node flags to hide tab bar
    if (ImGuiDockNode* n = ImGui::DockBuilderGetNode(dock_toolbar)) {
        n->LocalFlags |= ImGuiDockNodeFlags_NoTabBar | ImGuiDockNodeFlags_NoDockingOverMe;
    }

    ImGui::DockBuilderFinish(dockspace_id);
}

const char* theme_preset_name(ThemePreset preset) {
    switch (preset) {
        case THEME_PRESET_DARK_PRO: return "Dark Professional";
        case THEME_PRESET_BLENDER: return "Blender Inspired";
        case THEME_PRESET_LIGHT: return "Light Mode";
        case THEME_PRESET_HIGH_CONTRAST: return "High Contrast";
        default: return "Unknown";
    }
}

static const ImVec4 ACCENT_PALETTES[6] = {
    ImVec4(0.26f, 0.59f, 0.98f, 1.00f),
    ImVec4(0.20f, 0.70f, 0.50f, 1.00f),
    ImVec4(0.90f, 0.40f, 0.20f, 1.00f),
    ImVec4(0.70f, 0.30f, 0.80f, 1.00f),
    ImVec4(0.90f, 0.20f, 0.30f, 1.00f),
    ImVec4(0.90f, 0.70f, 0.10f, 1.00f)
};

const char* const ACCENT_NAMES[6] = {
    "Blue", "Teal", "Orange", "Purple", "Red", "Gold"
};

ImVec4 accent_from_palette(int accent_id) {
    if (accent_id < 0 || accent_id >= 6) accent_id = 0;
    return ACCENT_PALETTES[accent_id];
}

static void apply_accent_to_style(ImGuiStyle& style, const ImVec4& accent) {
    ImVec4 hover = ImVec4(std::min(accent.x + 0.08f, 1.0f),
                          std::min(accent.y + 0.08f, 1.0f),
                          std::min(accent.z + 0.08f, 1.0f),
                          accent.w);
    ImVec4 active = ImVec4(std::min(accent.x + 0.12f, 1.0f),
                           std::min(accent.y + 0.12f, 1.0f),
                           std::min(accent.z + 0.12f, 1.0f),
                           accent.w);

    style.Colors[ImGuiCol_Header] = accent;
    style.Colors[ImGuiCol_HeaderHovered] = hover;
    style.Colors[ImGuiCol_HeaderActive] = active;
    style.Colors[ImGuiCol_Button] =
        ImVec4(accent.x * 0.5f, accent.y * 0.5f, accent.z * 0.5f, 0.70f);
    style.Colors[ImGuiCol_ButtonHovered] = hover;
    style.Colors[ImGuiCol_ButtonActive] = active;
    style.Colors[ImGuiCol_CheckMark] = active;
    style.Colors[ImGuiCol_SliderGrab] = accent;
    style.Colors[ImGuiCol_SliderGrabActive] = active;
    style.Colors[ImGuiCol_Tab] =
        ImVec4(accent.x * 0.55f, accent.y * 0.55f, accent.z * 0.55f, 0.80f);
    style.Colors[ImGuiCol_TabHovered] = hover;
    style.Colors[ImGuiCol_TabActive] = active;
}

static void apply_theme(ThemePreset preset, const ImVec4& accent) {
    ImGuiStyle& style = ImGui::GetStyle();
    ImGui::StyleColorsDark();

    style.WindowRounding = 6.0f;
    style.FrameRounding = 4.0f;
    style.GrabRounding = 3.0f;
    style.TabRounding = 4.0f;
    style.ScrollbarSize = 14.0f;
    style.FramePadding = ImVec2(8.0f, 4.0f);
    style.ItemSpacing = ImVec2(8.0f, 6.0f);
    style.ItemInnerSpacing = ImVec2(6.0f, 4.0f);
    style.IndentSpacing = 20.0f;
    style.WindowPadding = ImVec2(8.0f, 8.0f);

    ImVec4* colors = style.Colors;
    switch (preset) {
        case THEME_PRESET_DARK_PRO: {
            colors[ImGuiCol_WindowBg] = ImVec4(0.10f, 0.10f, 0.11f, 1.00f);
            colors[ImGuiCol_ChildBg] = ImVec4(0.12f, 0.12f, 0.13f, 1.00f);
            colors[ImGuiCol_FrameBg] = ImVec4(0.18f, 0.18f, 0.20f, 1.00f);
            colors[ImGuiCol_FrameBgHovered] = ImVec4(0.25f, 0.25f, 0.28f, 1.00f);
            colors[ImGuiCol_FrameBgActive] = ImVec4(0.30f, 0.30f, 0.35f, 1.00f);
            colors[ImGuiCol_TitleBg] = ImVec4(0.08f, 0.08f, 0.09f, 1.00f);
            colors[ImGuiCol_TitleBgActive] = ImVec4(0.12f, 0.12f, 0.15f, 1.00f);
            break;
        }
        case THEME_PRESET_BLENDER: {
            colors[ImGuiCol_WindowBg] = ImVec4(0.16f, 0.16f, 0.16f, 1.00f);
            colors[ImGuiCol_ChildBg] = ImVec4(0.18f, 0.18f, 0.18f, 1.00f);
            colors[ImGuiCol_FrameBg] = ImVec4(0.22f, 0.22f, 0.24f, 1.00f);
            colors[ImGuiCol_TitleBg] = ImVec4(0.12f, 0.12f, 0.12f, 1.00f);
            colors[ImGuiCol_TitleBgActive] = ImVec4(0.26f, 0.46f, 0.76f, 1.00f);
            break;
        }
        case THEME_PRESET_LIGHT: {
            ImGui::StyleColorsLight();
            style = ImGui::GetStyle();
            style.WindowRounding = 6.0f;
            style.FrameRounding = 4.0f;
            style.TabRounding = 4.0f;
            style.FramePadding = ImVec2(8.0f, 5.0f);
            colors = style.Colors;
            colors[ImGuiCol_WindowBg] = ImVec4(0.95f, 0.95f, 0.96f, 1.00f);
            colors[ImGuiCol_ChildBg] = ImVec4(0.97f, 0.97f, 0.98f, 1.00f);
            colors[ImGuiCol_FrameBg] = ImVec4(0.90f, 0.90f, 0.92f, 1.00f);
            colors[ImGuiCol_FrameBgHovered] = ImVec4(0.86f, 0.90f, 0.96f, 1.00f);
            colors[ImGuiCol_TitleBg] = ImVec4(0.88f, 0.88f, 0.90f, 1.00f);
            colors[ImGuiCol_TitleBgActive] = ImVec4(0.82f, 0.84f, 0.88f, 1.00f);
            break;
        }
        case THEME_PRESET_HIGH_CONTRAST: {
            ImGui::StyleColorsDark();
            style = ImGui::GetStyle();
            style.WindowRounding = 0.0f;
            style.FrameRounding = 0.0f;
            style.TabRounding = 0.0f;
            colors = style.Colors;
            colors[ImGuiCol_WindowBg] = ImVec4(0.02f, 0.02f, 0.02f, 1.00f);
            colors[ImGuiCol_ChildBg] = ImVec4(0.03f, 0.03f, 0.03f, 1.00f);
            colors[ImGuiCol_Text] = ImVec4(1.00f, 1.00f, 1.00f, 1.00f);
            colors[ImGuiCol_FrameBg] = ImVec4(0.10f, 0.10f, 0.10f, 1.00f);
            colors[ImGuiCol_FrameBgHovered] = ImVec4(0.15f, 0.15f, 0.15f, 1.00f);
            colors[ImGuiCol_FrameBgActive] = ImVec4(0.20f, 0.20f, 0.20f, 1.00f);
            break;
        }
        default:
            break;
    }

    apply_accent_to_style(style, accent);
}

static SDL_Color theme_viewport_clear_color(ThemePreset preset) {
    SDL_Color color;
    switch (preset) {
        case THEME_PRESET_LIGHT:
            color = SDL_Color{235, 236, 240, 255};
            break;
        case THEME_PRESET_HIGH_CONTRAST:
            color = SDL_Color{4, 4, 4, 255};
            break;
        case THEME_PRESET_BLENDER:
        case THEME_PRESET_DARK_PRO:
        default:
            color = SDL_Color{8, 8, 10, 255};
            break;
    }
    return color;
}

const char* const kColormapNames[kColormapCount] = {"Classic", "Viridis", "Plasma"};

void refresh_theme(UiSession& ui) {
    apply_theme(ui.current_theme, ui.app.accent_color);
    ui.viewport_clear_color = theme_viewport_clear_color(ui.current_theme);
    ThemeMode render_theme = (ui.current_theme == THEME_PRESET_LIGHT) ? THEME_LIGHT : THEME_DARK;
    ui_render_set_theme(render_theme, ui.current_accent);
    ui.app.theme_preset = (int)ui.current_theme;
}
