// Reading back frames from the renderer and saving them as PNG.
#ifndef EMWAVE_IMGUI_CAPTURE_H
#define EMWAVE_IMGUI_CAPTURE_H

#include "app_state.h"

#include <filesystem>
#include <string>

/* Reads the part of `area` that lies inside the frame. Call it after drawing and before SDL_RenderPresent(). */
SDL_Surface* capture_frame(SDL_Renderer* renderer, const SDL_Rect& area);
/* A path given as a string is UTF-8, like all text in the app. */
bool save_surface_png(const std::string& path, SDL_Surface* surf);
bool save_surface_png(const std::filesystem::path& path, SDL_Surface* surf);
/* Returns recordings/<prefix>_<local time>.png, with a number added if that file exists, and creates recordings/ if it can. */
std::filesystem::path make_snapshot_path(const char* prefix);

#endif
