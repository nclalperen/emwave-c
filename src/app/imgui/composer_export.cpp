#include "composer_export.h"

#include "capture.h"
#include "composer.h"
#include "composer_render.h"

#include "fdtd_core.h"
#include "ui_render.h"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <filesystem>
#include <fstream>
#include <string>
#include <system_error>
#include <vector>

#ifdef _WIN32
#include <direct.h>
#include <process.h>
#else
#include <sys/stat.h>
#endif

static const std::string& ffmpeg_command();
static std::string join_args(const std::vector<std::string>& args);
static void log_ffmpeg_attempt(const char* cmd, int rc);

/* The last page export that failed in this frame. process_composer_requests() shows it at the end of
 * the frame, since a button that exports several pages writes "Exported" when it is done. */
static std::string s_failed_export;

static bool export_composer_page_stub(AppState* app, SDL_Renderer* renderer, int page_idx) {
    if (!app || !renderer) return false;
    ensure_composer_initialized(app);
    if (page_idx < 0 || page_idx >= (int)app->composer_pages.size()) return false;
    const ComposerPage& page = app->composer_pages[page_idx];
    SDL_Texture* old_target = SDL_GetRenderTarget(renderer);
    SDL_Texture* tex = SDL_CreateTexture(renderer,
                                         SDL_PIXELFORMAT_RGBA8888,
                                         SDL_TEXTUREACCESS_TARGET,
                                         page.res_w,
                                         page.res_h);
    if (!tex) return false;
    SDL_SetRenderTarget(renderer, tex);
    SDL_SetRenderDrawBlendMode(renderer, SDL_BLENDMODE_BLEND);
    SDL_SetRenderDrawColor(renderer,
                           (Uint8)(page.bg.x * 255),
                           (Uint8)(page.bg.y * 255),
                           (Uint8)(page.bg.z * 255),
                           (Uint8)(page.bg.w * 255));
    SDL_RenderClear(renderer);
    for (const auto& item : page.items) {
        SDL_Rect r;
        r.x = (int)std::lround(item.pos.x);
        r.y = (int)std::lround(item.pos.y);
        r.w = (int)std::lround(item.size.x);
        r.h = (int)std::lround(item.size.y);
        ImU32 col = composer_item_color(item);
        SDL_SetRenderDrawColor(renderer,
                               (Uint8)((col >> IM_COL32_R_SHIFT) & 0xFF),
                               (Uint8)((col >> IM_COL32_G_SHIFT) & 0xFF),
                               (Uint8)((col >> IM_COL32_B_SHIFT) & 0xFF),
                               220);
        SDL_RenderFillRect(renderer, &r);
        SDL_SetRenderDrawColor(renderer, 255, 255, 255, 255);
        SDL_RenderDrawRect(renderer, &r);
    }
    SDL_SetRenderTarget(renderer, old_target);

    SDL_Surface* surf = SDL_CreateRGBSurfaceWithFormat(0, page.res_w, page.res_h, 32, SDL_PIXELFORMAT_RGBA32);
    if (!surf) {
        SDL_DestroyTexture(tex);
        return false;
    }
    if (SDL_RenderReadPixels(renderer, NULL, surf->format->format, surf->pixels, surf->pitch) != 0) {
        SDL_FreeSurface(surf);
        SDL_DestroyTexture(tex);
        return false;
    }

#ifdef _WIN32
    _mkdir("recordings");
#else
    mkdir("recordings", 0755);
#endif
    char out_path[260];
    std::snprintf(out_path, sizeof(out_path), "recordings/composer_page_%d.png", page_idx + 1);
    SDL_SaveBMP(surf, out_path);
    SDL_FreeSurface(surf);
    SDL_DestroyTexture(tex);
    std::snprintf(app->composer_status, sizeof(app->composer_status), "Exported %s", out_path);
    ui_log_add(app, "Composer exported: %s", out_path);
    return true;
}

bool export_composer_page(AppState* app,
                          RenderContext* render,
                          SimulationState* sim,
                          const Scope* scope,
                          int page_idx) {
    bool any_field = false;
    bool any_field_blitted = false;
    SDL_Surface* out = render_composer_page_surface(app, render, sim, scope, page_idx, &any_field, &any_field_blitted);
    if (!out) {
        s_failed_export = "Export failed (page " + std::to_string(page_idx + 1) + ")";
        return false;
    }
    const ComposerPage& page = app->composer_pages[page_idx];

#ifdef _WIN32
    _mkdir("recordings");
#else
    mkdir("recordings", 0755);
#endif
    char out_path[260];
    const char* base = page.output_name[0] ? page.output_name : "composer_page";
    const char* ext = "bmp";
    bool saved = false;
    std::string ffmpeg_cmd = ffmpeg_command();
    bool ffmpeg_ok = !ffmpeg_cmd.empty();

    if (page.output_format == 0) {
        ext = "bmp";
        std::snprintf(out_path, sizeof(out_path), "recordings/%s.%s", base, ext);
        saved = (SDL_SaveBMP(out, out_path) == 0);
    } else if (page.output_format == 1) {
        ext = "png";
        std::snprintf(out_path, sizeof(out_path), "recordings/%s.%s", base, ext);
        if (ffmpeg_ok) {
            // Use ffmpeg to encode a single-frame PNG from raw RGBA
            std::vector<std::string> args;
            args.push_back(ffmpeg_cmd);
            args.push_back("-y");
            args.push_back("-f");
            args.push_back("rawvideo");
            args.push_back("-pix_fmt");
            args.push_back("rgba");
            args.push_back("-s");
            char sizebuf[32];
            std::snprintf(sizebuf, sizeof(sizebuf), "%dx%d", page.res_w, page.res_h);
            args.push_back(sizebuf);
            args.push_back("-i");
            args.push_back("-");
            args.push_back("-frames:v");
            args.push_back("1");
            args.push_back("-update");
            args.push_back("1");
            args.push_back("-f");
            args.push_back("image2");
            args.push_back(out_path);
#ifdef _WIN32
            std::string cmdline = "\"" + ffmpeg_cmd + "\"";
            for (size_t i = 1; i < args.size(); ++i) cmdline += " " + args[i];
            FILE* pipe = _popen(cmdline.c_str(), "wb");
#else
            std::string cmdline = join_args(args);
            FILE* pipe = popen(cmdline.c_str(), "w");
#endif
            if (pipe) {
                SDL_Surface* conv = SDL_ConvertSurfaceFormat(out, SDL_PIXELFORMAT_RGBA32, 0);
                if (conv) {
                    size_t bytes = (size_t)conv->w * 4 * (size_t)conv->h;
                    size_t written = fwrite(conv->pixels, 1, bytes, pipe);
                    saved = (written == bytes);
                    SDL_FreeSurface(conv);
                }
#ifdef _WIN32
                int rc = _pclose(pipe);
#else
                int rc = pclose(pipe);
#endif
                saved = saved && rc == 0;
            }
            log_ffmpeg_attempt(cmdline.c_str(), saved ? 0 : -1);
        }
        if (!saved) {
            saved = save_surface_png(std::string(out_path), out);
        }
    } else if (page.output_format == 2 || page.output_format == 3) {
        // MP4 or GIF via ffmpeg; if ffmpeg missing/fails, fall back to PNG
        ext = (page.output_format == 2) ? "mp4" : "gif";
        std::snprintf(out_path, sizeof(out_path), "recordings/%s.%s", base, ext);
        if (ffmpeg_ok) {
            // Write a single-frame raw stream to ffmpeg
            std::vector<std::string> args;
            args.push_back(ffmpeg_cmd);
            args.push_back("-y");
            args.push_back("-f");
            args.push_back("rawvideo");
            args.push_back("-pix_fmt");
            args.push_back("rgba");
            args.push_back("-s");
            char sizebuf[32];
            std::snprintf(sizebuf, sizeof(sizebuf), "%dx%d", page.res_w, page.res_h);
            args.push_back(sizebuf);
            args.push_back("-i");
            args.push_back("-");
            if (page.output_format == 2) {
                int kbps = page.video_kbps > 0 ? page.video_kbps : 4000;
                kbps = std::clamp(kbps, 1000, 50000);
                args.push_back("-c:v");
                args.push_back("mpeg4");
                args.push_back("-b:v");
                args.push_back(std::to_string(kbps * 1000));
                args.push_back("-maxrate");
                args.push_back(std::to_string(kbps * 1000));
                args.push_back("-bufsize");
                args.push_back(std::to_string(kbps * 2000));
                args.push_back("-pix_fmt");
                args.push_back("yuv420p");
            } else {
                args.push_back("-filter_complex");
                args.push_back("fps=15,scale=iw:ih:flags=lanczos");
            }
            args.push_back(out_path);

            // Launch ffmpeg with stdin pipe
#ifdef _WIN32
            // Use _popen for simplicity
            std::string cmdline = "\"" + ffmpeg_cmd + "\"";
            for (size_t i = 1; i < args.size(); ++i) {
                cmdline += " " + args[i];
            }
            FILE* pipe = _popen(cmdline.c_str(), "wb");
#else
            std::string cmdline = ffmpeg_cmd;
            for (size_t i = 1; i < args.size(); ++i) {
                cmdline += " " + args[i];
            }
            FILE* pipe = popen(cmdline.c_str(), "w");
#endif
            if (pipe) {
                SDL_Surface* conv = SDL_ConvertSurfaceFormat(out, SDL_PIXELFORMAT_RGBA32, 0);
                if (conv) {
                    size_t bytes = conv->pitch * conv->h;
                    size_t written = fwrite(conv->pixels, 1, bytes, pipe);
                    saved = (written == bytes);
                    SDL_FreeSurface(conv);
                }
#ifdef _WIN32
                _pclose(pipe);
#else
                pclose(pipe);
#endif
            } else {
                saved = false;
            }
            log_ffmpeg_attempt(cmdline.c_str(), saved ? 0 : -1);
        }
        if (!saved) {
            // fallback to PNG
            std::snprintf(out_path, sizeof(out_path), "recordings/%s.png", base);
            saved = save_surface_png(std::string(out_path), out);
            if (ffmpeg_ok) {
                ui_log_add(app, "FFmpeg export failed, saved PNG instead: %s", out_path);
            } else {
                ui_log_add(app, "FFmpeg not found, saved PNG instead: %s", out_path);
            }
        }
    }
    SDL_FreeSurface(out);
    if (saved) {
        if (any_field && !any_field_blitted) {
            std::snprintf(app->composer_status, sizeof(app->composer_status), "Exported %s (placeholders used)", out_path);
            ui_log_add(app, "Composer exported with placeholders (viewport not visible): %s", out_path);
        } else {
            std::snprintf(app->composer_status, sizeof(app->composer_status), "Exported %s", out_path);
            ui_log_add(app, "Composer exported: %s", out_path);
        }
        std::filesystem::path p(out_path);
        std::snprintf(app->composer_last_export_path, sizeof(app->composer_last_export_path), "%s", p.parent_path().string().c_str());
    } else {
        std::snprintf(app->composer_status, sizeof(app->composer_status), "Export failed: %s", out_path);
        s_failed_export = app->composer_status;
        ui_log_add(app, "Composer export failed: %s", out_path);
    }
    return true;
}

bool export_composer_animation(AppState* app,
                               RenderContext* render,
                               SimulationState* sim,
                               const Scope* scope,
                               int page_idx,
                               bool preview_only) {
    if (!app || !render || !render->renderer || !sim) return false;
    ensure_composer_initialized(app);
    if (page_idx < 0 || page_idx >= (int)app->composer_pages.size()) return false;
    const ComposerPage& page = app->composer_pages[page_idx];
    int frames = std::max(1, page.frames);
    int fps = std::clamp(page.fps, 5, 60);
    bool any_field = false;
    bool any_field_blitted = false;
    int steps_per_frame = std::max(1, app->composer_animation_steps_per_frame);
    // We'll render each frame after stepping sim (mutating sim in-place)
    SDL_Surface* surface = nullptr;

#ifdef _WIN32
    _mkdir("recordings");
#else
    mkdir("recordings", 0755);
#endif
    const char* base = page.output_name[0] ? page.output_name : "composer_page";
    bool saved = false;
    char out_path[260];
    std::string ffmpeg_cmd = ffmpeg_command();
    bool ffmpeg_ok = !ffmpeg_cmd.empty();
    std::error_code ec;

    bool fallback_png = false;
    int effective_format = page.output_format;
    if (!preview_only && (page.output_format == 2 || page.output_format == 3) && !ffmpeg_ok) {
        // Fallback to PNG sequence if ffmpeg unavailable
        effective_format = 1;
        fallback_png = true;
    }

    if (effective_format == 0 || effective_format == 1) {
        // PNG sequence (prefer ffmpeg pipe for correctness; fallback to BMP)
        std::filesystem::path dir = std::filesystem::path("recordings") / (std::string(base) + "_frames");
        std::filesystem::remove_all(dir, ec);
        std::filesystem::create_directories(dir, ec);
        if (ffmpeg_ok && !fallback_png) {
            // Stream frames to ffmpeg to emit numbered PNGs
            std::vector<std::string> args;
            args.push_back(ffmpeg_cmd);
            args.push_back("-y");
            args.push_back("-f");
            args.push_back("rawvideo");
            args.push_back("-pix_fmt");
            args.push_back("rgba");
            args.push_back("-s");
            char sizebuf[32];
            std::snprintf(sizebuf, sizeof(sizebuf), "%dx%d", page.res_w, page.res_h);
            args.push_back(sizebuf);
            args.push_back("-r");
            args.push_back(std::to_string(fps));
            args.push_back("-i");
            args.push_back("-");
            args.push_back(std::string(dir.string()) + "/frame_%04d.png");
#ifdef _WIN32
            std::string cmdline = "\"" + ffmpeg_cmd + "\"";
            for (size_t i = 1; i < args.size(); ++i) cmdline += " " + args[i];
            FILE* pipe = _popen(cmdline.c_str(), "wb");
#else
            std::string cmdline = join_args(args);
            FILE* pipe = popen(cmdline.c_str(), "w");
#endif
            if (pipe) {
                bool ok = true;
                for (int i = 0; i < frames && ok; ++i) {
                    if (i > 0) {
                        for (int s = 0; s < steps_per_frame; ++s) fdtd_step(sim);
                    }
                    SDL_Surface* frame_surface = render_composer_page_surface(app, render, sim, scope, page_idx, &any_field, &any_field_blitted);
                    SDL_Surface* conv = frame_surface ? SDL_ConvertSurfaceFormat(frame_surface, SDL_PIXELFORMAT_RGBA32, 0) : nullptr;
                    if (frame_surface) SDL_FreeSurface(frame_surface);
                    if (!conv) { ok = false; break; }
                    size_t bytes = (size_t)conv->w * 4 * (size_t)conv->h;
                    size_t written = fwrite(conv->pixels, 1, bytes, pipe);
                    SDL_FreeSurface(conv);
                    if (written != bytes) { ok = false; break; }
                }
#ifdef _WIN32
                int rc = _pclose(pipe);
#else
                int rc = pclose(pipe);
#endif
                saved = ok && (rc == 0);
                log_ffmpeg_attempt(cmdline.c_str(), saved ? 0 : -1);
            }
        }
        if (!saved) {
            // Fallback: BMP sequence
            saved = true;
            for (int i = 0; i < frames; ++i) {
                for (int s = 0; s < steps_per_frame; ++s) fdtd_step(sim);
                SDL_Surface* frame_surface = render_composer_page_surface(app, render, sim, scope, page_idx, &any_field, &any_field_blitted);
                if (!frame_surface) { saved = false; break; }
                char frame_path[512];
                std::snprintf(frame_path, sizeof(frame_path), "%s/frame_%04d.bmp", dir.string().c_str(), i);
                int ok = SDL_SaveBMP(frame_surface, frame_path);
                SDL_FreeSurface(frame_surface);
                if (ok != 0) { saved = false; break; }
            }
        }
        std::snprintf(out_path, sizeof(out_path), "%s", dir.string().c_str());
    } else {
        // MP4 or GIF via ffmpeg rawvideo pipe (no PNG decode)
        const char* ext = (effective_format == 2) ? "mp4" : "gif";
        std::filesystem::path video_path = std::filesystem::path("recordings") / (std::string(base) + "." + ext);
        std::snprintf(out_path, sizeof(out_path), "%s", video_path.string().c_str());
        saved = false;

        if (ffmpeg_ok && !preview_only) {
            std::vector<std::string> args;
            args.push_back(ffmpeg_cmd);
            args.push_back("-y");
            args.push_back("-f");
            args.push_back("rawvideo");
            args.push_back("-pix_fmt");
            args.push_back("rgba");
            args.push_back("-s");
            char sizebuf[32];
            std::snprintf(sizebuf, sizeof(sizebuf), "%dx%d", page.res_w, page.res_h);
            args.push_back(sizebuf);
            args.push_back("-r");
            args.push_back(std::to_string(fps));
            args.push_back("-i");
            args.push_back("-");
            if (effective_format == 2) {
                int kbps = page.video_kbps > 0 ? page.video_kbps : 4000;
                kbps = std::clamp(kbps, 1000, 50000);
                args.push_back("-c:v");
                args.push_back("mpeg4");
                args.push_back("-b:v");
                args.push_back(std::to_string(kbps * 1000));
                args.push_back("-maxrate");
                args.push_back(std::to_string(kbps * 1000));
                args.push_back("-bufsize");
                args.push_back(std::to_string(kbps * 2000));
                args.push_back("-pix_fmt");
                args.push_back("yuv420p");
            } else {
                args.push_back("-vf");
                args.push_back("fps=" + std::to_string(fps) + ",scale=iw:ih:flags=lanczos");
            }
            args.push_back(video_path.string());

#ifdef _WIN32
            std::string cmdline = "\"" + ffmpeg_cmd + "\"";
            for (size_t i = 1; i < args.size(); ++i) {
                cmdline += " " + args[i];
            }
            FILE* pipe = _popen(cmdline.c_str(), "wb");
#else
            std::string cmdline = join_args(args);
            FILE* pipe = popen(cmdline.c_str(), "w");
#endif
            if (pipe) {
                bool ok = true;
                for (int i = 0; i < frames && ok; ++i) {
                    if (i > 0) {
                        for (int s = 0; s < steps_per_frame; ++s) {
                            fdtd_step(sim);
                        }
                    }
                    SDL_Surface* frame_surface = render_composer_page_surface(app, render, sim, scope, page_idx, &any_field, &any_field_blitted);
                    SDL_Surface* conv = frame_surface ? SDL_ConvertSurfaceFormat(frame_surface, SDL_PIXELFORMAT_RGBA32, 0) : nullptr;
                    if (frame_surface) SDL_FreeSurface(frame_surface);
                    if (!conv) {
                        ok = false;
                        break;
                    }
                    size_t bytes = (size_t)conv->pitch * (size_t)conv->h;
                    size_t written = fwrite(conv->pixels, 1, bytes, pipe);
                    SDL_FreeSurface(conv);
                    if (written != bytes) {
                        ok = false;
                        break;
                    }
                }
#ifdef _WIN32
                int rc = _pclose(pipe);
#else
                int rc = pclose(pipe);
#endif
                saved = ok && (rc == 0);
                log_ffmpeg_attempt(cmdline.c_str(), rc);
            } else {
                log_ffmpeg_attempt(ffmpeg_cmd.c_str(), -1);
                saved = false;
            }
        }
    }

    if (preview_only) {
        std::snprintf(app->composer_status, sizeof(app->composer_status), "Preview done (%d frames @ %d fps)", frames, fps);
        return saved;
    }
    if (saved) {
        std::snprintf(app->composer_status,
                      sizeof(app->composer_status),
                      fallback_png ? "Animation exported PNG sequence: %s" : "Animation exported: %s",
                      out_path);
        std::filesystem::path p(out_path);
        std::snprintf(app->composer_last_export_path, sizeof(app->composer_last_export_path), "%s", p.parent_path().string().c_str());
        ui_log_add(app,
                   fallback_png ? "Composer animation exported PNG sequence: %s (%d frames @ %d fps)"
                                : "Composer animation exported: %s (%d frames @ %d fps)",
                   out_path,
                   frames,
                   fps);
    } else {
        std::snprintf(app->composer_status, sizeof(app->composer_status), "Animation export failed");
        ui_log_add(app, "Composer animation export failed");
    }
    return saved;
}

static std::string ffmpeg_base_dir() {
    char* base = SDL_GetBasePath();
    if (!base) return std::string();
    std::string path(base);
    SDL_free(base);
    return path;
}

static const std::string& ffmpeg_command() {
    static bool initialized = false;
    static std::string cmd;
    if (initialized) return cmd;
    initialized = true;

    const char* env_path = std::getenv("FFMPEG_PATH");
    std::vector<std::filesystem::path> candidates;
    if (env_path && env_path[0] != '\0') {
        candidates.emplace_back(env_path);
    }
#ifdef _WIN32
    candidates.emplace_back("ffmpeg\\bin\\ffmpeg.exe");
    candidates.emplace_back("ffmpeg\\ffmpeg.exe");
    candidates.emplace_back(".\\ffmpeg.exe");
    candidates.emplace_back("..\\ffmpeg\\bin\\ffmpeg.exe");
    candidates.emplace_back("..\\..\\ffmpeg\\bin\\ffmpeg.exe");
#else
    candidates.emplace_back("ffmpeg/bin/ffmpeg");
    candidates.emplace_back("ffmpeg/ffmpeg");
    candidates.emplace_back("./ffmpeg");
    candidates.emplace_back("../ffmpeg/bin/ffmpeg");
    candidates.emplace_back("../../ffmpeg/bin/ffmpeg");
#endif

    std::string base_dir = ffmpeg_base_dir();
    if (!base_dir.empty()) {
        std::filesystem::path base_path(base_dir);
#ifdef _WIN32
        candidates.emplace_back(base_path / "ffmpeg" / "bin" / "ffmpeg.exe");
#else
        candidates.emplace_back(base_path / "ffmpeg" / "bin" / "ffmpeg");
#endif
    }

    for (const auto& c : candidates) {
        if (std::filesystem::exists(c)) {
            std::filesystem::path abs = std::filesystem::absolute(c);
            cmd = abs.string();
            return cmd;
        }
    }

#ifdef _WIN32
    if (std::system("ffmpeg -version >NUL 2>&1") == 0) {
        cmd = "ffmpeg";
    }
#else
    if (std::system("ffmpeg -version >/dev/null 2>&1") == 0) {
        cmd = "ffmpeg";
    }
#endif
    return cmd;
}

bool has_ffmpeg() {
    return !ffmpeg_command().empty();
}

static std::string join_args(const std::vector<std::string>& args) {
    std::string out;
    for (size_t i = 0; i < args.size(); ++i) {
        if (i) out.push_back(' ');
        out += args[i];
    }
    return out;
}

static int run_ffmpeg(const std::vector<std::string>& args) {
    if (args.empty()) return -1;
#ifdef _WIN32
    std::vector<const char*> cargs;
    cargs.reserve(args.size() + 1);
    for (const auto& s : args) cargs.push_back(s.c_str());
    cargs.push_back(nullptr);
    return _spawnv(_P_WAIT, args[0].c_str(), cargs.data());
#else
    std::string cmd = join_args(args);
    return std::system(cmd.c_str());
#endif
}

static void log_ffmpeg_attempt(const char* cmd, int rc) {
    if (!cmd) return;
    std::error_code ec;
    std::filesystem::create_directories("recordings", ec);
    std::ofstream f("recordings/ffmpeg_last.txt", std::ios::out | std::ios::trunc);
    if (!f) return;
    f << "rc=" << rc << "\n";
    f << "cmd:\n" << cmd << "\n";
}

void process_composer_requests(UiSession& ui) {
    AppState& app = ui.app;
    SimulationState* sim = ui.sim;
    RenderContext* render = ui.render;
    if (app.composer_request_animation) {
        bool ok = export_composer_animation(&app, render, sim, &ui.scope, app.composer_request_page, false);
        if (!ok) {
            std::snprintf(app.composer_status,
                          sizeof(app.composer_status),
                          "Animation export failed (page %d)",
                          app.composer_request_page + 1);
            ui_log_add(&app, "Composer animation export failed for page %d", app.composer_request_page + 1);
        }
        app.composer_request_animation = false;
    } else if (app.composer_request_export) {
        bool ok = export_composer_page(&app, render, sim, &ui.scope, app.composer_request_page);
        if (!ok) {
            std::snprintf(app.composer_status,
                          sizeof(app.composer_status),
                          "Export failed (page %d)",
                          app.composer_request_page + 1);
            ui_log_add(&app, "Composer export failed for page %d", app.composer_request_page + 1);
        }
        app.composer_request_export = false;
    }
    if (app.composer_request_export_all) {
        for (int pi = 0; pi < (int)app.composer_pages.size(); ++pi) {
            bool ok = export_composer_page(&app, render, sim, &ui.scope, pi);
            if (!ok) {
                ui_log_add(&app, "Composer export failed for page %d", pi + 1);
            }
        }
        std::snprintf(app.composer_status,
                      sizeof(app.composer_status),
                      "Exported all pages (%zu)",
                      app.composer_pages.size());
        app.composer_request_export_all = false;
    }
    if (!s_failed_export.empty()) {
        std::snprintf(app.composer_status, sizeof(app.composer_status), "%s", s_failed_export.c_str());
        s_failed_export.clear();
    }
}
