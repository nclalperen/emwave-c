"""Opens the pictures that test_pictures saved and compares them with the expected pixels.

usage: check_pictures.py <folder>

Uses only Python's standard library and follows the PNG and BMP formats strictly.
"""
import pathlib
import struct
import sys
import zlib


def need(condition, message):
    if not condition:
        raise ValueError(message)


def read_png(data):
    need(data[:8] == b"\x89PNG\r\n\x1a\n", "no PNG signature")
    pos, chunks = 8, []
    while pos < len(data):
        size, tag = struct.unpack_from(">I4s", data, pos)
        body = data[pos + 8:pos + 8 + size]
        need(len(body) == size, "the file ends inside a chunk")
        (crc,) = struct.unpack_from(">I", data, pos + 8 + size)
        need(crc == zlib.crc32(tag + body), f"wrong checksum in {tag}")
        chunks.append((tag, body))
        pos += 12 + size
    need(chunks[0][0] == b"IHDR" and chunks[-1] == (b"IEND", b""), "wrong first or last chunk")
    w, h, depth, kind, compression, filtering, interlace = struct.unpack(">IIBBBBB", chunks[0][1])
    need(depth == 8 and kind in (2, 6), "not 8-bit RGB or RGBA")
    need((compression, filtering, interlace) == (0, 0, 0), "unexpected methods")

    unpacker = zlib.decompressobj()
    raw = unpacker.decompress(b"".join(body for tag, body in chunks if tag == b"IDAT"))
    need(unpacker.eof and not unpacker.unused_data, "damaged picture data")
    channels = 3 if kind == 2 else 4
    row = w * channels
    need(len(raw) == (row + 1) * h, "wrong amount of picture data")
    pixels = bytearray()
    for y in range(h):
        start = y * (row + 1)
        need(raw[start] == 0, "this reader knows only unfiltered rows")
        pixels += raw[start + 1:start + 1 + row]
    return w, h, to_rgba(pixels, channels, (0, 1, 2))


def read_bmp(data):
    need(data[:2] == b"BM", "no BMP signature")
    (offset,) = struct.unpack_from("<I", data, 10)
    w, h, _, bits, compression = struct.unpack_from("<iiHHI", data, 18)
    need(bits == 24 and compression == 0 and h > 0, "not a plain 24-bit BMP")
    stride = (w * 3 + 3) // 4 * 4
    need(len(data) >= offset + stride * h, "the file is too short")
    pixels = bytearray()
    for y in reversed(range(h)):
        start = offset + y * stride
        pixels += data[start:start + w * 3]
    return w, h, to_rgba(pixels, 3, (2, 1, 0))  # BMP stores blue first


def to_rgba(pixels, channels, order):
    count = len(pixels) // channels
    rgba = bytearray(b"\xff" * (count * 4))
    for target, source in enumerate(order):
        rgba[target::4] = pixels[source::channels]
    if channels == 4:
        rgba[3::4] = pixels[3::4]
    return bytes(rgba)


def main():
    sys.stdout.reconfigure(errors="backslashreplace")  # names can have any letter
    folder = pathlib.Path(sys.argv[1])
    listed = (folder / "pictures.txt").read_text(encoding="utf-8").split("\n")[:-1]
    need(listed, "no pictures to check")
    failed = 0
    for line in listed:
        name, w, h = line.split()
        size = (int(w), int(h))
        try:
            reader = read_png if name.endswith(".png") else read_bmp
            width, height, pixels = reader((folder / name).read_bytes())
            need((width, height) == size, f"is {width} x {height}, not {w} x {h}")
            expected = (folder / f"{name}.raw").read_bytes()
            wrong = next((i for i in range(0, len(expected), 4)
                          if pixels[i:i + 4] != expected[i:i + 4]), None)
            if wrong is not None:
                y, x = divmod(wrong // 4, width)
                need(False, f"pixel {x},{y} is {tuple(pixels[wrong:wrong + 4])}, "
                            f"not {tuple(expected[wrong:wrong + 4])}")
            print(f"ok      {name}")
        except (ValueError, zlib.error, struct.error) as error:
            failed += 1
            print(f"FAILED  {name}: {error}")
    return 1 if failed else 0


sys.exit(main())
