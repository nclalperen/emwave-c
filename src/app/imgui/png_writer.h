// Minimal PNG encoder (stored/uncompressed deflate blocks).
#ifndef EMWAVE_IMGUI_PNG_WRITER_H
#define EMWAVE_IMGUI_PNG_WRITER_H

/* Writes 8-bit pixels with `comp` channels; returns 1 on success. `filename` is UTF-8. */
int stbi_write_png(const char* filename, int w, int h, int comp, const void* data, int stride_bytes);

#endif
