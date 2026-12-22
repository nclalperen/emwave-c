#include "png_writer.h"

#include <cassert>
#include <climits>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>

#ifdef _WIN32
#define WIN32_LEAN_AND_MEAN
#include <windows.h>
#endif

#define STBIW_MALLOC(sz)           malloc(sz)
#define STBIW_FREE(p)              free(p)
#define STBIW_MEMMOVE(a,b,sz)      memmove(a,b,sz)
#define STBIW_MEMCPY(a,b,sz)       memcpy(a,b,sz)
#define STBIW_ASSERT(x)            assert(x)
#define STBIW_MIN(a,b)             ((a) < (b) ? (a) : (b))
#define STBIW_MAX(a,b)             ((a) > (b) ? (a) : (b))
#define STBIW_UCHAR(x)             (unsigned char)(x)
#define STBIW_ZLIB_QUALITY 8

static void _stbiw_write_bytes(FILE* f, const void* data, int len) {
    if (!f || !data || len <= 0) return;
    fwrite(data, 1, (size_t)len, f);
}

// CRC
static unsigned int stb_crc32(unsigned char* buffer, int len) {
    static unsigned int crc_table[256];
    static int init = 0;
    if (!init) {
        for (unsigned int i = 0; i < 256; i++) {
            unsigned int c = i;
            for (int j = 0; j < 8; j++) {
                c = (c & 1) ? 0xedb88320 ^ (c >> 1) : c >> 1;
            }
            crc_table[i] = c;
        }
        init = 1;
    }
    unsigned int c = 0xffffffff;
    for (int i = 0; i < len; ++i)
        c = crc_table[(c ^ buffer[i]) & 0xff] ^ (c >> 8);
    return c ^ 0xffffffff;
}

// zlib (very small, not optimized)
static unsigned char* _stbiw__zlib_compress(unsigned char* data, int data_len, int* out_len, int quality) {
    (void)quality;
    // naive: store uncompressed (zlib with no compression)
    int header_size = 2;
    int adler_size = 4;
    const int max_block = 65535; // a block's length field has 16 bits
    int block_overhead = 5; // block header + len + nlen
    size_t blocks = ((size_t)data_len + max_block - 1) / max_block;
    size_t needed = header_size + blocks * block_overhead + (size_t)data_len + adler_size;
    if (needed > INT_MAX - 4) return nullptr; // the chunk writer counts in int
    unsigned char* out = (unsigned char*)STBIW_MALLOC(needed);
    if (!out) return nullptr;
    unsigned char* p = out;
    *p++ = 0x78; // CMF
    *p++ = 0x01; // FLG (no compression)
    for (int pos = 0; pos < data_len;) {
        int left = data_len - pos;
        unsigned short len = (unsigned short)STBIW_MIN(left, max_block);
        unsigned short nlen = ~len;
        *p++ = (left == len) ? 1 : 0; // uncompressed block, 1 marks the last one
        *p++ = (unsigned char)(len & 0xFF);
        *p++ = (unsigned char)(len >> 8);
        *p++ = (unsigned char)(nlen & 0xFF);
        *p++ = (unsigned char)(nlen >> 8);
        STBIW_MEMCPY(p, data + pos, len);
        p += len;
        pos += len;
    }
    // Adler-32
    unsigned int s1 = 1, s2 = 0;
    for (int i = 0; i < data_len; ++i) {
        s1 = (s1 + data[i]) % 65521;
        s2 = (s2 + s1) % 65521;
    }
    unsigned int adler = (s2 << 16) | s1;
    *p++ = (unsigned char)((adler >> 24) & 0xFF);
    *p++ = (unsigned char)((adler >> 16) & 0xFF);
    *p++ = (unsigned char)((adler >> 8) & 0xFF);
    *p++ = (unsigned char)(adler & 0xFF);
    *out_len = (int)(p - out);
    return out;
}

static void _stbiw_write32be(FILE* f, unsigned int v) {
    unsigned char b[4];
    b[0] = (unsigned char)((v >> 24) & 0xFF);
    b[1] = (unsigned char)((v >> 16) & 0xFF);
    b[2] = (unsigned char)((v >> 8) & 0xFF);
    b[3] = (unsigned char)(v & 0xFF);
    _stbiw_write_bytes(f, b, 4);
}

static void _stbiw_write_chunk(FILE* f, const char* tag, unsigned char* data, int len) {
    unsigned char len_bytes[4];
    len_bytes[0] = (unsigned char)((len >> 24) & 0xFF);
    len_bytes[1] = (unsigned char)((len >> 16) & 0xFF);
    len_bytes[2] = (unsigned char)((len >> 8) & 0xFF);
    len_bytes[3] = (unsigned char)(len & 0xFF);
    _stbiw_write_bytes(f, len_bytes, 4);
    _stbiw_write_bytes(f, tag, 4);
    if (data) _stbiw_write_bytes(f, data, len);
    unsigned char crc_src[4096];
    int crc_len = len + 4;
    if (crc_len > (int)sizeof(crc_src)) {
        unsigned char* tmp = (unsigned char*)STBIW_MALLOC(crc_len);
        STBIW_MEMCPY(tmp, tag, 4);
        if (data) STBIW_MEMCPY(tmp + 4, data, len);
        unsigned int crc = stb_crc32(tmp, crc_len);
        STBIW_FREE(tmp);
        unsigned char crc_bytes[4];
        crc_bytes[0] = (unsigned char)((crc >> 24) & 0xFF);
        crc_bytes[1] = (unsigned char)((crc >> 16) & 0xFF);
        crc_bytes[2] = (unsigned char)((crc >> 8) & 0xFF);
        crc_bytes[3] = (unsigned char)(crc & 0xFF);
        _stbiw_write_bytes(f, crc_bytes, 4);
    } else {
        STBIW_MEMCPY(crc_src, tag, 4);
        if (data) STBIW_MEMCPY(crc_src + 4, data, len);
        unsigned int crc = stb_crc32(crc_src, crc_len);
        unsigned char crc_bytes[4];
        crc_bytes[0] = (unsigned char)((crc >> 24) & 0xFF);
        crc_bytes[1] = (unsigned char)((crc >> 16) & 0xFF);
        crc_bytes[2] = (unsigned char)((crc >> 8) & 0xFF);
        crc_bytes[3] = (unsigned char)(crc & 0xFF);
        _stbiw_write_bytes(f, crc_bytes, 4);
    }
}

static FILE* open_for_writing(const char* filename) {
#ifdef _WIN32
    // fopen() would read the name in the Windows code page
    wchar_t wide[1024];
    if (MultiByteToWideChar(CP_UTF8, MB_ERR_INVALID_CHARS, filename, -1, wide, 1024) > 0) {
        return _wfopen(wide, L"wb");
    }
    // Not UTF-8: a name from the command line comes in the code page
#endif
    return fopen(filename, "wb");
}

int stbi_write_png(const char* filename, int w, int h, int comp, const void* data, int stride_bytes) {
    if (!filename || !data || w <= 0 || h <= 0) return 0;
    if (comp != 3 && comp != 4) return 0;
    if (w > (INT_MAX / h - 1) / comp) return 0; // too large for the int sizes below
    FILE* f = open_for_writing(filename);
    if (!f) return 0;

    static const unsigned char sig[8] = {137,80,78,71,13,10,26,10};
    _stbiw_write_bytes(f, sig, 8);

    unsigned char ihdr[13];
    ihdr[0] = (unsigned char)((w >> 24) & 0xFF);
    ihdr[1] = (unsigned char)((w >> 16) & 0xFF);
    ihdr[2] = (unsigned char)((w >> 8) & 0xFF);
    ihdr[3] = (unsigned char)(w & 0xFF);
    ihdr[4] = (unsigned char)((h >> 24) & 0xFF);
    ihdr[5] = (unsigned char)((h >> 16) & 0xFF);
    ihdr[6] = (unsigned char)((h >> 8) & 0xFF);
    ihdr[7] = (unsigned char)(h & 0xFF);
    ihdr[8] = 8; // bit depth
    ihdr[9] = (unsigned char)(comp == 3 ? 2 : 6); // color type
    ihdr[10] = 0; // compression
    ihdr[11] = 0; // filter
    ihdr[12] = 0; // interlace
    _stbiw_write_chunk(f, "IHDR", ihdr, 13);

    // Pack data with filter byte per row (0)
    int stride = stride_bytes ? stride_bytes : (w * comp);
    int row_len = w * comp; // a source row can be longer than its pixels
    int raw_len = (row_len + 1) * h;
    unsigned char* raw = (unsigned char*)STBIW_MALLOC(raw_len);
    if (!raw) { fclose(f); return 0; }
    const unsigned char* src = (const unsigned char*)data;
    for (int y = 0; y < h; ++y) {
        unsigned char* row = raw + (size_t)y * (row_len + 1);
        row[0] = 0; // filter type 0
        STBIW_MEMCPY(row + 1, src + (ptrdiff_t)y * stride, row_len);
    }

    int zlen = 0;
    unsigned char* zdata = _stbiw__zlib_compress(raw, raw_len, &zlen, STBIW_ZLIB_QUALITY);
    STBIW_FREE(raw);
    if (!zdata) { fclose(f); return 0; }
    _stbiw_write_chunk(f, "IDAT", zdata, zlen);
    STBIW_FREE(zdata);

    _stbiw_write_chunk(f, "IEND", nullptr, 0);
    fclose(f);
    return 1;
}
