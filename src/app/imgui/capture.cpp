#include "capture.h"

#include "png_writer.h"

#include <cstdio>
#include <cstring>
#include <ctime>
#include <filesystem>
#include <string>
#include <system_error>

static SDL_Surface* capture_screen_surface(SDL_Renderer* renderer, int* out_w, int* out_h) {
    if (!renderer) return nullptr;
    int w = 0, h = 0;
    SDL_GetRendererOutputSize(renderer, &w, &h);
    if (out_w) *out_w = w;
    if (out_h) *out_h = h;
    SDL_Surface* surf = SDL_CreateRGBSurfaceWithFormat(0, w, h, 32, SDL_PIXELFORMAT_RGBA32);
    if (!surf) return nullptr;
    if (SDL_RenderReadPixels(renderer, NULL, surf->format->format, surf->pixels, surf->pitch) != 0) {
        SDL_FreeSurface(surf);
        return nullptr;
    }
    return surf;
}

SDL_Surface* capture_frame(SDL_Renderer* renderer, const SDL_Rect& area) {
    if (!renderer) return nullptr;
    SDL_Rect frame = {0, 0, 0, 0};
    SDL_Rect src;
    if (SDL_GetRendererOutputSize(renderer, &frame.w, &frame.h) != 0) return nullptr;
    if (!SDL_IntersectRect(&area, &frame, &src)) return nullptr;

    SDL_Surface* surface = SDL_CreateRGBSurfaceWithFormat(0, src.w, src.h, 24, SDL_PIXELFORMAT_RGB24);
    if (!surface) return nullptr;
    if (SDL_RenderReadPixels(renderer, &src, surface->format->format, surface->pixels, surface->pitch) != 0) {
        SDL_FreeSurface(surface);
        return nullptr;
    }
    return surface;
}

bool save_surface_png(const std::string& path, SDL_Surface* surf) {
    if (!surf) return false;
    SDL_Surface* conv = SDL_ConvertSurfaceFormat(surf, SDL_PIXELFORMAT_RGBA32, 0);
    if (!conv) return false;
    int ok = stbi_write_png(path.c_str(),
                            conv->w,
                            conv->h,
                            4,
                            conv->pixels,
                            conv->pitch);
    SDL_FreeSurface(conv);
    return ok == 1;
}

bool save_surface_png(const std::filesystem::path& path, SDL_Surface* surf) {
    return save_surface_png(path.u8string(), surf);
}

std::filesystem::path make_snapshot_path(const char* prefix) {
    std::error_code ec; // without the folder, saving the picture fails
    std::filesystem::create_directories("recordings", ec);
    time_t now = time(nullptr);
    struct tm* tm_info = localtime(&now);
    char fname[128];
    std::snprintf(fname,
                  sizeof(fname),
                  "%s_%04d%02d%02d_%02d%02d%02d",
                  prefix,
                  tm_info->tm_year + 1900,
                  tm_info->tm_mon + 1,
                  tm_info->tm_mday,
                  tm_info->tm_hour,
                  tm_info->tm_min,
                  tm_info->tm_sec);
    const std::filesystem::path folder = "recordings";
    std::filesystem::path path = folder / (std::string(fname) + ".png");
    for (int n = 2; std::filesystem::exists(path, ec); ++n) {
        path = folder / (std::string(fname) + "_" + std::to_string(n) + ".png");
    }
    return path;
}
