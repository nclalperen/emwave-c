// Shared application state and the in-app log.
#ifndef EMWAVE_IMGUI_APP_STATE_H
#define EMWAVE_IMGUI_APP_STATE_H

#include "config.h"
#include "types.h"
#include "app_bootstrap.h"
#include "ui_render.h"

#include "imgui.h"

#include <SDL2/SDL.h>

#include <vector>

struct ImGuiWindow;

enum ViewportLayout {
    VIEWPORT_SINGLE = 0,
    VIEWPORT_HORIZONTAL = 1,
    VIEWPORT_VERTICAL = 2,
    VIEWPORT_QUAD = 3
};

enum ViewportViz {
    VIEWPORT_VIZ_EZ = 0,
    VIEWPORT_VIZ_EZ_ABS = 1,
    VIEWPORT_VIZ_HX = 2,
    VIEWPORT_VIZ_HY = 3,
    VIEWPORT_VIZ_HMAG = 4,
    VIEWPORT_VIZ_SX = 5,
    VIEWPORT_VIZ_SY = 6,
    VIEWPORT_VIZ_S_MAG = 7,
    VIEWPORT_VIZ_EX = 8,
    VIEWPORT_VIZ_EY = 9,
    VIEWPORT_VIZ_HZ = 10,
    VIEWPORT_VIZ_MATERIAL = 11,
    VIEWPORT_VIZ_OVERLAY = 12
};

/* The view whose colour scale this one uses: |Ez| and Overlay show Ez, all others have their own. */
inline ViewportViz viz_scale_view(ViewportViz viz) {
    return (viz == VIEWPORT_VIZ_EZ_ABS || viz == VIEWPORT_VIZ_OVERLAY) ? VIEWPORT_VIZ_EZ : viz;
}

/* Ex, Ey and Hz are not simulated, and Material shows no field. */
inline bool viz_has_scale(ViewportViz viz) {
    return viz_scale_view(viz) <= VIEWPORT_VIZ_S_MAG;
}

struct ColorScale {
    double vmax = 0.0;     // 0 = start at the view's own size
    bool settled = false;  // taken after the wave had crossed the field, so L may keep it
};

struct ViewportInstance {
    ImVec2 pos;
    ImVec2 size;
    float zoom;
    float pan_x;
    float pan_y;
    ViewportViz viz_mode;
    bool active;
    bool valid;
    bool show_grid;
    bool show_sources;
    bool show_vectors;
};

enum ComposerItemType {
    COMPOSER_FIELD_VIEW = 0,
    COMPOSER_REGION = 1,
    COMPOSER_SCOPE = 2,
    COMPOSER_FFT = 3,
    COMPOSER_LEGEND = 4,
    COMPOSER_MEAS = 5,
    COMPOSER_SMITH = 6
};

struct ComposerItem {
    int id;
    ComposerItemType type;
    int viewport_idx;   // for field items
    ImVec2 pos;         // page space (px)
    ImVec2 size;        // page space (px)
    bool selected;
    ImVec4 region_norm; // x0,y0,x1,y1 normalized (for region captures)
};

struct ComposerPage {
    char name[32];
    int res_w;
    int res_h;
    ImVec4 bg;
    bool transparent_bg;
    char output_name[64];
    int output_format;  // 0=BMP,1=PNG seq,2=MP4,3=GIF
    int fps;
    int frames;
    int video_kbps;     // target video bitrate for MP4
    std::vector<ComposerItem> items;
};

struct HeadlessComposerOpts {
    bool enabled;
    bool verbose;
    int fmt;        // 0 bmp,1 png,2 mp4,3 gif
    int fps;
    int frames;
    int res_w;
    int res_h;
    int tmpl_idx;   // -1 = none
    char output_name[64];
    char layout_path[260];
};

struct DistanceMeasurement {
    ImVec2 a;
    ImVec2 b;
    double distance_m;
    double angle_deg;
};

struct AreaMeasurement {
    std::vector<ImVec2> vertices;
    bool closed;
    double area_m2;
    double perimeter_m;
};

struct Annotation {
    ImVec2 grid_pos;
    char text[128];
    ImVec4 color;
    float font_size;
    bool visible;
};

struct MeasurementHistory {
    std::vector<DistanceMeasurement> distances;
    std::vector<AreaMeasurement> areas;
    std::vector<Annotation> annotations;
};

struct AppState {
    bool basic_mode;
    int selected_source;
    int selected_block;
    bool placing_source;
    bool placing_block;
    bool block_first_set;
    int block_first_i;
    int block_first_j;
    bool new_block_modal_open;
    bool new_block_request_open;
    float new_block_x0;
    float new_block_y0;
    float new_block_x1;
    float new_block_y1;
    float new_block_epsr;
    float new_block_sigma;
    int new_block_tag; // 0=dielectric,1=PEC,2=PMC
    float new_block_cell_w;
    float new_block_cell_h;
    // Region picker (composer)
    bool pick_region_active;
    int pick_region_viewport;
    bool region_capture_ready;
    bool region_capture_modal_open;
    int region_capture_viewport;
    int region_capture_page;
    ImVec4 region_capture_norm; // x0,y0,x1,y1 in 0..1
    int last_click_i;
    int last_click_j;
    bool show_scope_window;
    bool show_scene_panel;
    bool show_sources_panel;
    bool show_blocks_panel;
    bool show_run_panel;
    bool show_grid_panel;
    bool show_run_settings_panel;
    bool show_probes_panel;
    bool show_log_panel;
    bool show_expression_panel;
    bool show_scenes_panel;
    int theme_preset;
    ImVec4 accent_color;
    /* Simple log buffer */
    char log_lines[128][256];
    int log_count;
    ImVec2 viewport_pos;
    ImVec2 viewport_size;
    bool viewport_valid;
    /* Viewport transform */
    float viewport_zoom;
    float viewport_pan_x;
    float viewport_pan_y;
    bool viewport_panning;
    ImGuiWindow* field_window;  // the picture area inside the Viewport panel, null while it is hidden
    ImVec2 pan_start_mouse;
    ImVec2 pan_start_offset;
    float hud_zoom_value;
    float hud_zoom_timer;
    ImVec2 hud_pan_value;
    float hud_pan_timer;
    bool show_axis_overlay;
    bool ruler_mode;
    bool ruler_first_point_set;
    ImVec2 ruler_point_a;
    ImVec2 ruler_point_b;
    bool show_context_menu;
    ImVec2 context_menu_pos;
    int context_menu_cell_i;
    int context_menu_cell_j;
    /* Window state */
    int window_width;
    int window_height;
    /* Material browser */
    int selected_material_id;
    int paint_material_id;
    bool material_browser_open;
    char material_search[64];
    bool filter_metals;
    bool filter_dielectrics;
    /* Material visualization */
    bool show_material_legend;
    bool filter_blocks_by_material;
    bool auto_filter_blocks_on_select;
    bool highlight_blocks_by_material;
    bool show_material_outlines;
    float material_overlay_alpha;
    std::vector<double> sparam_freq_hz;
    std::vector<double> sparam_freq_ghz;
    std::vector<double> sparam_s21_mag;
    std::vector<double> sparam_s21_db;
    // Empty when the loaded file has no measured S11
    std::vector<double> sparam_vswr;
    std::vector<double> sparam_s11_mag;
    std::vector<double> sparam_s11_db;
    std::vector<double> sparam_s11_re;
    std::vector<double> sparam_s11_im;
    bool sparam_window_open;
    bool sparam_data_loaded;
    double sparam_peak_db;
    double sparam_peak_freq_hz;
    double sparam_f_low_hz;
    double sparam_f_high_hz;
    double sparam_f_center_hz;
    double sparam_bandwidth_hz;
    char sparam_csv_path[260];
    bool smith_chart_open;
    bool smith_show_impedance;
    bool smith_show_vswr_circles;
    double smith_z0;
    int smith_freq_index;
    bool request_rebootstrap;
    char rebootstrap_message[128];

    // Multi-viewport state
    ViewportLayout viewport_layout;
    ViewportInstance viewports[4];
    int active_viewport_idx;
    bool sync_zoom;
    bool sync_pan;

    // Measurements (Work Item #39)
    bool area_mode;
    AreaMeasurement current_area;
    bool annotation_mode;
    bool annotation_popup_open;
    bool view_config_popup_open;  // "Cfg" box of the viewport toolbar
    bool context_menu_open;       // right-click menu of the field
    Annotation temp_annotation;
    MeasurementHistory measurements;
    bool show_measurement_history;
    bool show_distance_measurements;
    bool show_area_measurements;
    bool show_annotations;

    // Toolbar source tool / modal
    bool new_source_modal_open;
    bool new_source_request_open;
    bool new_source_pause_was_paused;
    int new_source_cell_i;
    int new_source_cell_j;
    int new_source_field;      // 0=Ez,1=Hx,2=Hy
    int new_source_type;       // SourceType enum
    int new_source_tab;        // 0=Basic,1=Expression
    int new_source_template;   // expression template index
    float new_source_amp;
    float new_source_freq_ghz;
    float new_source_phase_deg;
    float new_source_sigma2;
    char new_source_expr[SOURCE_EXPR_MAX_LEN];

    // Print Composer
    bool show_print_composer;
    std::vector<ComposerPage> composer_pages;
    int composer_active_page;
    int composer_next_item_id;
    char composer_status[128];
    char composer_last_export_path[260];
    SDL_Texture* composer_preview_tex;
    ImVec2 composer_preview_tex_size;
    std::vector<SDL_Texture*> composer_preview_frames;
    int composer_preview_frame_idx;
    int composer_preview_frame_count;
    float composer_preview_fps;
    float composer_preview_time;
    bool composer_preview_playing;
    int composer_preview_max_frames;
    int composer_preview_target_width;
    bool composer_preview_mutate_sim;
    std::vector<ComposerPage> composer_user_templates;
    bool composer_dragging;
    int composer_drag_item;
    ImVec2 composer_drag_offset;
    bool composer_resizing;
    int composer_resize_item;
    int composer_resize_corner;
    ImVec2 composer_resize_start_pos;
    ImVec2 composer_resize_start_size;
    ImVec2 composer_resize_start_mouse;
    bool composer_request_export;
    int composer_request_page;
    bool composer_request_export_all;
    bool composer_request_animation;
    int composer_animation_steps_per_frame;
    bool composer_snap;
    float composer_snap_step;
    bool composer_canvas_grid;
    int composer_canvas_grid_step;
    bool composer_headless_verbose;
    bool show_toolbar_panel;
    // Region pick state
    bool composer_pick_region_active;
    bool composer_pick_region_dragging;
    int composer_pick_region_viewport;
    int composer_pick_region_page;
    int composer_pick_region_target_item;
    ImVec2 composer_pick_region_start_norm;
    ImVec2 composer_pick_region_end_norm;
    bool composer_pick_region_snap;
};

struct WizardState {
    SimulationConfig cfg;
    bool open;
    bool advanced;
};

enum LayoutPreset {
    LAYOUT_BEGINNER = 0,
    LAYOUT_POWER_USER = 1,
    LAYOUT_ANALYSIS = 2,
    LAYOUT_CANVAS_FIRST = 3
};

// Theme and visual styling helpers -----------------------------------------

enum ThemePreset {
    THEME_PRESET_DARK_PRO = 0,
    THEME_PRESET_BLENDER = 1,
    THEME_PRESET_LIGHT = 2,
    THEME_PRESET_HIGH_CONTRAST = 3
};

/* Everything the main loop and the panels share: the running simulation, the
   renderer, the UI state and the per-session tool settings. */
struct UiSession {
    SimulationBootstrap bootstrap;
    SimulationState* sim = nullptr;
    RenderContext* render = nullptr;
    WizardState wizard;
    AppState app = {};
    Scope scope = {};

    int scale = 0;
    int width = 0;
    int height = 0;
    bool running = true;
    bool paused = false;
    int steps_per_frame = 5;      // Speed control

    // Tools
    bool paint_mode = false;
    int paint_material_id = -1;   // Material ID for painting (-1 legacy)
    int paint_material_type = 0;  // Legacy: 0=PEC, 1=PMC, 2=dielectric
    double paint_epsilon = 4.0;   // Legacy dielectric epsilon
    int paint_brush_size = 3;     // Radius in grid cells
    bool show_help_overlay = false;
    bool dragging_source = false;
    int dragged_source_idx = -1;
    bool left_press_in_field = false;  // the held left button went down in the field, not in a menu
    bool shift_right_panning = false;
    int panning_viewport_idx = -1;

    // Layout and theme
    LayoutPreset current_layout = LAYOUT_POWER_USER;
    bool layout_dirty = false;
    bool layout_load_requested = false;
    bool viewport_to_middle = true;  // at the start, and after a layout that does not place the Viewport
    ImGuiID dockspace_id = 0;
    std::vector<ImGuiID> tabs_to_front;  // of a loaded layout, one frame later
    bool layout_just_loaded = false;
    bool layout_initialized = false;
    bool has_saved_layout = false;
    ThemePreset current_theme = THEME_PRESET_DARK_PRO;
    int current_colormap = 0;     // 0=Classic, 1=Viridis, 2=Plasma
    int current_accent = 0;       // 0-5 accent palette index
    SDL_Color viewport_clear_color = {};
    ViewportLayout last_layout = VIEWPORT_SINGLE;

    // Colour and scope scaling
    bool auto_rescale = true;
    bool hold_color = false;
    bool hold_scope = false;
    ColorScale color_scales[VIEWPORT_VIZ_S_MAG + 1];  // by viz_scale_view()
    double scope_vmax = 1.0;

    // Frame timing
    double fps_avg = 0.0;
    Uint64 prev_counter = 0;

    // The field is drawn into this texture and shown as an ImGui image
    SDL_Texture* viewport_texture = nullptr;
    SDL_Texture* field_texture = nullptr;
    int field_tex_w = 0;
    int field_tex_h = 0;
};

constexpr int kMinWindowWidth = 1280;
constexpr int kMinWindowHeight = 720;

void wizard_init_from_config(WizardState& w, const SimulationConfig* cfg);
void ui_log_add(AppState* app, const char* fmt, ...);
void app_state_init(AppState& app);

#endif
