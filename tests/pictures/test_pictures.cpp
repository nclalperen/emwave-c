/* Saves pictures with the apps' own code. check_pictures.py then opens them with a
 * reader that shares no code with the apps and compares every pixel.
 *
 * Next to each picture goes <name>.raw with the expected pixels as plain RGBA bytes. */
#include "imgui/capture.h"
#include "imgui/png_writer.h"
#include "ui_render.h"

#include <algorithm>
#include <cstdint>
#include <cstdio>
#include <filesystem>
#include <fstream>
#include <iterator>
#include <string>
#include <vector>

static std::string g_dir;
static FILE* g_list = nullptr;

static bool fail(const char* what) {
    std::fprintf(stderr, "%s failed: %s\n", what, SDL_GetError());
    return false;
}

static bool expect_picture(const std::string& file, int w, int h, const std::vector<uint8_t>& rgba) {
    std::ofstream f(std::filesystem::u8path(g_dir + "/" + file + ".raw"), std::ios::binary);
    f.write((const char*)rgba.data(), (std::streamsize)rgba.size());
    f.close();
    if (!f) return fail("writing the expected pixels");
    std::fprintf(g_list, "%s %d %d\n", file.c_str(), w, h);
    return true;
}

/* Pixels without any pattern that a wrong offset could hide behind. */
static std::vector<uint8_t> noise(size_t n) {
    std::vector<uint8_t> v(n);
    uint32_t x = 2463534242u;
    for (auto& b : v) {
        x ^= x << 13;
        x ^= x >> 17;
        x ^= x << 5;
        b = (uint8_t)(x >> 24);
    }
    return v;
}

static bool test_large_png() {
    const int w = 1280, h = 800;
    std::vector<uint8_t> rgba = noise((size_t)w * h * 4);
    if (stbi_write_png((g_dir + "/large.png").c_str(), w, h, 4, rgba.data(), w * 4) != 1)
        return fail("large.png");
    return expect_picture("large.png", w, h, rgba);
}

/* Rows with unused bytes at their end, as surfaces with 3 bytes per pixel have them. */
static bool test_padded_rows() {
    const int w = 5, h = 3, stride = 16;
    std::vector<uint8_t> rgb = noise((size_t)stride * h);
    if (stbi_write_png((g_dir + "/padded.png").c_str(), w, h, 3, rgb.data(), stride) != 1)
        return fail("padded.png");
    std::vector<uint8_t> rgba;
    for (int y = 0; y < h; ++y)
        for (int x = 0; x < w; ++x) {
            const uint8_t* p = &rgb[(size_t)y * stride + x * 3];
            rgba.insert(rgba.end(), {p[0], p[1], p[2], 255});
        }
    return expect_picture("padded.png", w, h, rgba);
}

/* Left third red, middle green, right blue, and the top row white. */
static const int kFrameW = 640, kFrameH = 480;

static std::vector<uint8_t> frame_pixels(int w, int h, int x0 = 0, int y0 = 0) {
    std::vector<uint8_t> rgba;
    for (int y = y0; y < y0 + h; ++y)
        for (int x = x0; x < x0 + w; ++x) {
            const bool top = y == 0;
            rgba.insert(rgba.end(), {(uint8_t)(top || x < 100 ? 255 : 0),
                                     (uint8_t)(top || (x >= 100 && x < 200) ? 255 : 0),
                                     (uint8_t)(top || x >= 200 ? 255 : 0),
                                     255});
        }
    return rgba;
}

static void draw_frame(SDL_Renderer* r) {
    const SDL_Rect red = {0, 0, 100, kFrameH};
    const SDL_Rect green = {100, 0, 100, kFrameH};
    const SDL_Rect blue = {200, 0, kFrameW - 200, kFrameH};
    const SDL_Rect white = {0, 0, kFrameW, 1};
    SDL_SetRenderDrawColor(r, 255, 0, 0, 255);
    SDL_RenderFillRect(r, &red);
    SDL_SetRenderDrawColor(r, 0, 255, 0, 255);
    SDL_RenderFillRect(r, &green);
    SDL_SetRenderDrawColor(r, 0, 0, 255, 255);
    SDL_RenderFillRect(r, &blue);
    SDL_SetRenderDrawColor(r, 255, 255, 255, 255);
    SDL_RenderFillRect(r, &white);
}

static bool test_snapshots(SDL_Renderer* renderer) {
    /* A viewport can have any place and size: the whole frame, odd and even sizes away from the
     * corner, and one that reaches past the frame on the left and at the bottom. */
    const SDL_Rect areas[] = {{0, 0, kFrameW, kFrameH}, {77, 0, 301, 201}, {93, 41, 300, 200}, {-10, 400, 160, 99}};
    for (const SDL_Rect& area : areas) {
        const int x = std::max(area.x, 0), y = area.y;
        const int w = area.x + area.w - x, h = std::min(area.h, kFrameH - y);
        const std::string name = "snapshot" + std::to_string(area.w);
        SDL_Surface* snap = capture_frame(renderer, area);
        if (!snap) return fail("capture_frame");
        bool ok = save_surface_png(g_dir + "/" + name + ".png", snap) &&
                  SDL_SaveBMP(snap, (g_dir + "/" + name + ".bmp").c_str()) == 0;
        SDL_FreeSurface(snap);
        if (!ok) return fail(name.c_str());
        if (!expect_picture(name + ".png", w, h, frame_pixels(w, h, x, y)) ||
            !expect_picture(name + ".bmp", w, h, frame_pixels(w, h, x, y)))
            return false;
    }

    /* The simple app's screenshot. */
    RenderContext ctx{};
    ctx.renderer = renderer;
    if (!save_screenshot(&ctx, (g_dir + "/screenshot.bmp").c_str())) return fail("save_screenshot");
    return expect_picture("screenshot.bmp", kFrameW, kFrameH, frame_pixels(kFrameW, kFrameH));
}

/* Letters outside ASCII, and one that no Western or Turkish code page has. */
static bool test_file_names() {
    const std::string names[] = {u8"\u00f6\u00e7\u0131\u015f.png", u8"\u6ce2.png"};
    const std::vector<uint8_t> rgba = noise(4 * 4 * 4);
    for (const std::string& name : names) {
        SDL_Surface* surf = SDL_CreateRGBSurfaceWithFormat(0, 4, 4, 32, SDL_PIXELFORMAT_RGBA32);
        if (!surf) return fail("creating a surface");
        std::copy(rgba.begin(), rgba.end(), (uint8_t*)surf->pixels);
        const std::filesystem::path file = std::filesystem::u8path(g_dir + "/" + name);
        std::error_code ec;
        std::filesystem::remove(file, ec);
        bool ok = save_surface_png(g_dir + "/" + name, surf) && std::filesystem::exists(file);
        SDL_FreeSurface(surf);
        if (!ok) return fail("saving under a name with other letters");
        if (!expect_picture(name, 4, 4, rgba)) return false;
    }
    return true;
}

/* Snapshots taken within one second must all be kept. */
static bool test_quick_snapshots() {
    namespace fs = std::filesystem;
    const fs::path start = fs::current_path();
    const fs::path folder = fs::path(g_dir) / "quick";
    fs::remove_all(folder);
    fs::create_directories(folder);
    fs::current_path(folder);
    SDL_Surface* surf = SDL_CreateRGBSurfaceWithFormat(0, 4, 4, 32, SDL_PIXELFORMAT_RGBA32);
    bool ok = surf != nullptr;
    for (int i = 0; ok && i < 3; ++i) ok = save_surface_png(make_snapshot_path("viewport"), surf);
    SDL_FreeSurface(surf);
    ok = ok && std::distance(fs::directory_iterator("recordings"), fs::directory_iterator()) == 3;
    fs::current_path(start);
    return ok || fail("keeping three quick snapshots");
}

/* A file named "recordings" where the folder should be must not end the app. */
static bool test_blocked_folder() {
    namespace fs = std::filesystem;
    const fs::path start = fs::current_path();
    const fs::path blocked = fs::path(g_dir) / "blocked";
    fs::create_directories(blocked);
    fs::current_path(blocked);
    if (FILE* f = std::fopen("recordings", "wb")) std::fclose(f);
    SDL_Surface* surf = SDL_CreateRGBSurfaceWithFormat(0, 4, 4, 32, SDL_PIXELFORMAT_RGBA32);
    bool ok = surf && !save_surface_png(make_snapshot_path("viewport"), surf);
    SDL_FreeSurface(surf);
    fs::current_path(start);
    return ok || fail("noticing that recordings can't be made");
}

int main(int argc, char** argv) {
    if (argc != 2) return 2;
    g_dir = argv[1];
    g_list = std::fopen((g_dir + "/pictures.txt").c_str(), "w");
    if (!g_list) return 2;

    /* Draws into memory, so the test needs no window. */
    SDL_Surface* frame = SDL_CreateRGBSurfaceWithFormat(0, kFrameW, kFrameH, 32, SDL_PIXELFORMAT_ARGB8888);
    SDL_Renderer* renderer = frame ? SDL_CreateSoftwareRenderer(frame) : nullptr;
    bool ok = renderer || fail("creating a renderer");
    if (ok) {
        draw_frame(renderer);
        ok = test_large_png() && test_padded_rows() && test_snapshots(renderer) && test_file_names() &&
             test_quick_snapshots() && test_blocked_folder();
    }
    if (renderer) SDL_DestroyRenderer(renderer);
    SDL_FreeSurface(frame);
    std::fclose(g_list);
    return ok ? 0 : 1;
}
