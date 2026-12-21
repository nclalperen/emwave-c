// Reading back frames from the renderer and saving them as PNG.
#ifndef EMWAVE_IMGUI_CAPTURE_H
#define EMWAVE_IMGUI_CAPTURE_H

#include "app_state.h"

#include <filesystem>

SDL_Surface* capture_frame(SDL_Renderer* renderer,
                           int width,
                           int height,
                           float scale_factor);
bool save_surface_png(const std::filesystem::path& path, SDL_Surface* surf);
/* Creates recordings/ and returns recordings/<prefix>_<local time>.png. */
std::filesystem::path make_snapshot_path(const char* prefix);

#endif
