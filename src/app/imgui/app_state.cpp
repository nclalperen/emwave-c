#include "app_state.h"

#include "viewport.h"

#include "config_loader.h"

#include <cstdarg>
#include <cstdio>
#include <cstring>

void wizard_init_from_config(WizardState& w, const SimulationConfig* cfg) {
    if (cfg) {
        w.cfg = *cfg;
    } else {
        w.cfg = SIM_CONFIG_DEFAULTS;
    }
    w.open = true;
    w.advanced = false;
}

void ui_log_add(AppState* app, const char* fmt, ...) {
    if (!app) return;
    if (app->log_count >= 128) {
        app->log_count = 0;
    }
    va_list args;
    va_start(args, fmt);
    vsnprintf(app->log_lines[app->log_count], sizeof(app->log_lines[app->log_count]), fmt, args);
    va_end(args);
    app->log_count++;
}

void app_state_init(AppState& app) {
    app.basic_mode = true;
    app.selected_source = 0;
    app.selected_block = 0;
    app.placing_source = false;
    app.placing_block = false;
    app.block_first_set = false;
    app.block_first_i = app.block_first_j = -1;
    app.last_click_i = app.last_click_j = -1;
    app.show_scope_window = true;
    app.show_scene_panel = true;
    app.show_sources_panel = true;
    app.show_blocks_panel = true;
    app.show_run_panel = true;
    app.show_grid_panel = true;
    app.show_run_settings_panel = true;
    app.show_probes_panel = true;
    app.show_log_panel = true;
    app.show_expression_panel = true;
    app.show_scenes_panel = true;
    app.show_toolbar_panel = true;
    app.show_grid_overlay = true;
    app.theme_preset = 0;
    app.accent_color = ImVec4(0.26f, 0.59f, 0.98f, 1.0f);
    app.log_count = 0;
    app.viewport_pos = ImVec2(0.0f, 0.0f);
    app.viewport_size = ImVec2(0.0f, 0.0f);
    app.viewport_valid = false;
    app.viewport_zoom = 1.0f;
    app.viewport_pan_x = 0.0f;
    app.viewport_pan_y = 0.0f;
    app.viewport_panning = false;
    app.toolbar_screen_min = ImVec2(0.0f, 0.0f);
    app.toolbar_screen_size = ImVec2(0.0f, 0.0f);
    app.toolbar_valid = false;
    app.pan_start_mouse = ImVec2(0.0f, 0.0f);
    app.pan_start_offset = ImVec2(0.0f, 0.0f);
    app.hud_zoom_value = kDefaultViewportZoom;
    app.hud_zoom_timer = 0.0f;
    app.hud_pan_value = ImVec2(0.0f, 0.0f);
    app.hud_pan_timer = 0.0f;
    app.show_axis_overlay = true;
    app.ruler_mode = false;
    app.ruler_first_point_set = false;
    app.ruler_point_a = ImVec2(0.0f, 0.0f);
    app.ruler_point_b = ImVec2(0.0f, 0.0f);
    app.show_context_menu = false;
    app.context_menu_pos = ImVec2(0.0f, 0.0f);
    app.context_menu_cell_i = 0;
    app.context_menu_cell_j = 0;
    app.window_width = 0;
    app.window_height = 0;
    app.selected_material_id = -1;
    app.paint_material_id = -1;
    app.material_browser_open = false;
    app.material_search[0] = '\0';
    app.filter_metals = true;
    app.filter_dielectrics = true;
    app.show_material_legend = true;
    app.filter_blocks_by_material = false;
    app.auto_filter_blocks_on_select = true;
    app.highlight_blocks_by_material = true;
    app.filter_blocks_by_material = false;
    app.visualization_mode = 0;
    app.show_material_outlines = false;
    app.material_overlay_alpha = 0.5f;
    app.sparam_window_open = false;
    app.sparam_data_loaded = false;
    app.sparam_peak_db = 0.0;
    app.sparam_peak_freq_hz = 0.0;
    app.sparam_f_low_hz = 0.0;
    app.sparam_f_high_hz = 0.0;
    app.sparam_f_center_hz = 0.0;
    app.sparam_bandwidth_hz = 0.0;
    std::strncpy(app.sparam_csv_path, "sweep_s21.csv", sizeof(app.sparam_csv_path));
    app.sparam_csv_path[sizeof(app.sparam_csv_path) - 1] = '\0';
    app.smith_chart_open = false;
    app.smith_show_impedance = true;
    app.smith_show_vswr_circles = true;
    app.smith_z0 = 50.0;
    app.smith_freq_index = 0;
    app.request_rebootstrap = false;
    app.rebootstrap_message[0] = '\0';
    app.viewport_layout = VIEWPORT_SINGLE;
    for (int i = 0; i < 4; ++i) {
        app.viewports[i].pos = ImVec2(0.0f, 0.0f);
        app.viewports[i].size = ImVec2(0.0f, 0.0f);
        app.viewports[i].zoom = 1.0f;
        app.viewports[i].pan_x = 0.0f;
        app.viewports[i].pan_y = 0.0f;
        app.viewports[i].viz_mode = VIEWPORT_VIZ_EZ;
        app.viewports[i].active = (i == 0);
        app.viewports[i].valid = (i == 0);
        app.viewports[i].show_grid = true;
        app.viewports[i].show_sources = true;
        app.viewports[i].show_vectors = false;
    }
    app.active_viewport_idx = 0;
    app.sync_zoom = false;
    app.sync_pan = false;
    app.area_mode = false;
    app.annotation_mode = false;
    app.annotation_popup_open = false;
    app.view_config_popup_open = false;
    app.context_menu_open = false;
    app.temp_annotation.text[0] = '\0';
    app.temp_annotation.color = ImVec4(1.0f, 1.0f, 0.2f, 1.0f);
    app.temp_annotation.font_size = 14.0f;
    app.temp_annotation.visible = false;
    app.current_area.vertices.clear();
    app.current_area.closed = false;
    app.current_area.area_m2 = 0.0;
    app.current_area.perimeter_m = 0.0;
    app.measurements.distances.clear();
    app.measurements.areas.clear();
    app.measurements.annotations.clear();
    app.show_measurement_history = false;
    app.show_distance_measurements = true;
    app.show_area_measurements = true;
    app.show_annotations = true;
    app.new_source_modal_open = false;
    app.new_source_request_open = false;
    app.new_source_pause_was_paused = false;
    app.new_source_cell_i = -1;
    app.new_source_cell_j = -1;
    app.new_source_field = 0;
    app.new_source_type = (int)SRC_CW;
    app.new_source_tab = 0;
    app.new_source_template = 0;
    app.new_source_amp = 1.0f;
    app.new_source_freq_ghz = 1.0f;
    app.new_source_phase_deg = 0.0f;
    app.new_source_sigma2 = 4.0f;
    app.new_source_expr[0] = '\0';
    app.show_print_composer = false;
    app.composer_pages.clear();
    app.composer_active_page = 0;
    app.composer_next_item_id = 1;
    app.composer_status[0] = '\0';
    app.composer_dragging = false;
    app.composer_drag_item = -1;
    app.composer_drag_offset = ImVec2(0, 0);
    app.composer_resizing = false;
    app.composer_resize_item = -1;
    app.composer_resize_corner = -1;
    app.composer_resize_start_pos = ImVec2(0, 0);
    app.composer_resize_start_size = ImVec2(0, 0);
    app.composer_resize_start_mouse = ImVec2(0, 0);
    app.composer_request_export = false;
    app.composer_request_page = 0;
    app.composer_request_export_all = false;
    app.composer_request_animation = false;
    ui_log_add(&app, "Simulation started");
    app.placing_block = false;
    app.block_first_set = false;
    app.block_first_i = app.block_first_j = -1;
    app.new_block_modal_open = false;
    app.new_block_request_open = false;
    app.new_block_x0 = app.new_block_y0 = 0.0f;
    app.new_block_epsr = 4.0f;
    app.new_block_sigma = 0.0f;
    app.new_block_tag = 0;
    app.new_block_cell_w = 1.0f;
    app.new_block_cell_h = 1.0f;
    app.pick_region_active = false;
    app.pick_region_viewport = -1;
    app.region_capture_ready = false;
    app.region_capture_modal_open = false;
    app.region_capture_viewport = 0;
    app.region_capture_page = 0;
    app.region_capture_norm = ImVec4(0, 0, 1, 1);
    app.viewports[0].viz_mode = VIEWPORT_VIZ_EZ;
    app.viewports[1].viz_mode = VIEWPORT_VIZ_EZ;
    app.viewports[2].viz_mode = VIEWPORT_VIZ_EZ;
    app.viewports[3].viz_mode = VIEWPORT_VIZ_EZ;
}
