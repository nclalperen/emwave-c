#include "capture.h"

#include "png_writer.h"

#include <cmath>
#include <cstdio>
#include <cstring>
#include <ctime>
#include <filesystem>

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

SDL_Surface* capture_frame(SDL_Renderer* renderer,
                           int width,
                           int height,
                           float scale_factor) {
    if (!renderer) return nullptr;
    int out_w = (int)std::lround(width * scale_factor);
    int out_h = (int)std::lround(height * scale_factor);
    if (out_w < 2) out_w = 2;
    if (out_h < 2) out_h = 2;
    out_w = (out_w / 2) * 2;
    out_h = (out_h / 2) * 2;

    SDL_Surface* surface = SDL_CreateRGBSurface(0, out_w, out_h, 24,
                                                0x00FF0000,
                                                0x0000FF00,
                                                0x000000FF,
                                                0);
    if (!surface) return nullptr;

    SDL_Rect src = {0, 0, width, height};
    if (SDL_RenderReadPixels(renderer, &src, SDL_PIXELFORMAT_RGB24, surface->pixels, surface->pitch) != 0) {
        SDL_FreeSurface(surface);
        return nullptr;
    }

    if (out_w != width || out_h != height) {
        SDL_Surface* scaled = SDL_CreateRGBSurface(0, out_w, out_h, 24,
                                                   0x00FF0000,
                                                   0x0000FF00,
                                                   0x000000FF,
                                                   0);
        if (!scaled) {
            SDL_FreeSurface(surface);
            return nullptr;
        }
        SDL_BlitScaled(surface, nullptr, scaled, nullptr);
        SDL_FreeSurface(surface);
        surface = scaled;
    }
    return surface;
}

bool save_surface_png(const std::filesystem::path& path, SDL_Surface* surf) {
    if (!surf) return false;
    SDL_Surface* conv = SDL_ConvertSurfaceFormat(surf, SDL_PIXELFORMAT_RGBA32, 0);
    if (!conv) return false;
    int ok = stbi_write_png(path.string().c_str(),
                            conv->w,
                            conv->h,
                            4,
                            conv->pixels,
                            conv->pitch);
    SDL_FreeSurface(conv);
    return ok == 1;
}

std::filesystem::path make_snapshot_path(const char* prefix) {
    std::filesystem::create_directories("recordings");
    time_t now = time(nullptr);
    struct tm* tm_info = localtime(&now);
    char fname[128];
    std::snprintf(fname,
                  sizeof(fname),
                  "%s_%04d%02d%02d_%02d%02d%02d.png",
                  prefix,
                  tm_info->tm_year + 1900,
                  tm_info->tm_mon + 1,
                  tm_info->tm_mday,
                  tm_info->tm_hour,
                  tm_info->tm_min,
                  tm_info->tm_sec);
    return std::filesystem::path("recordings") / fname;
}
