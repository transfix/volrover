#!/usr/bin/env python3
"""tests/arirov/png_compare.py: compare a snapshot with its golden image.

    png_compare.py ACTUAL GOLDEN

Passes when no channel of more than 0.002% of the pixels differs by more than 40, libcvc's
tolerance for its own goldens (src/cvcGL/test/cvcgl_ari_golden.cpp: it holds across Mesa versions
and GPUs, and still fails a widget moved by a pixel or a value changed by one step). Prints how
many pixels differ by more than 0, 8, 24 and 40. With no golden, says where the actual image is,
to commit as the golden once it has been looked at, and fails.

Standard library only: it reads 8-bit, non-interlaced RGB and RGBA PNGs, what arigl writes.
"""
import struct
import sys
import zlib

TOLERANCE = 40
FRACTION = 0.00002


def read_png(path):
    with open(path, "rb") as f:
        data = f.read()
    if data[:8] != b"\x89PNG\r\n\x1a\n":
        raise ValueError(f"{path}: not a PNG")
    pos, width, height, channels, idat = 8, 0, 0, 0, []
    while pos < len(data):
        (length,) = struct.unpack(">I", data[pos:pos + 4])
        kind = data[pos + 4:pos + 8]
        body = data[pos + 8:pos + 8 + length]
        pos += 12 + length
        if kind == b"IHDR":
            width, height, depth, color, _, _, interlace = struct.unpack(">IIBBBBB", body)
            if depth != 8 or color not in (2, 6) or interlace:
                raise ValueError(f"{path}: only 8-bit non-interlaced RGB or RGBA is read")
            channels = 3 if color == 2 else 4
        elif kind == b"IDAT":
            idat.append(body)
        elif kind == b"IEND":
            break
    raw = zlib.decompress(b"".join(idat))
    stride = width * channels
    rows, prev = [], bytearray(stride)
    for y in range(height):
        start = y * (stride + 1)
        kind, line = raw[start], bytearray(raw[start + 1:start + 1 + stride])
        for i in range(stride):
            a = line[i - channels] if i >= channels else 0
            b = prev[i]
            c = prev[i - channels] if i >= channels else 0
            if kind == 1:
                line[i] = (line[i] + a) & 0xFF
            elif kind == 2:
                line[i] = (line[i] + b) & 0xFF
            elif kind == 3:
                line[i] = (line[i] + (a + b) // 2) & 0xFF
            elif kind == 4:
                p = a + b - c
                pa, pb, pc = abs(p - a), abs(p - b), abs(p - c)
                pred = a if pa <= pb and pa <= pc else (b if pb <= pc else c)
                line[i] = (line[i] + pred) & 0xFF
        rows.append(line)
        prev = line
    return width, height, channels, rows


def main(argv):
    if len(argv) != 3:
        print(__doc__.strip().splitlines()[2].strip(), file=sys.stderr)
        return 2
    actual, golden = argv[1], argv[2]
    try:
        gw, gh, gc, grows = read_png(golden)
    except FileNotFoundError:
        print(f"no golden at {golden}; the snapshot is {actual}: look at it, then commit it there")
        return 1
    aw, ah, ac, arows = read_png(actual)
    if (aw, ah) != (gw, gh):
        print(f"{actual} is {aw}x{ah}, its golden {gw}x{gh}")
        return 1
    over = [0, 0, 0, 0]
    largest = 0
    for y in range(ah):
        a, g = arows[y], grows[y]
        for x in range(aw):
            d = max(abs(a[x * ac + k] - g[x * gc + k]) for k in range(3))
            largest = max(largest, d)
            for i, t in enumerate((0, 8, 24, TOLERANCE)):
                if d > t:
                    over[i] += 1
    allowed = int(aw * ah * FRACTION)
    verdict = "matches" if over[3] <= allowed else "differs from"
    print(f"{actual} {verdict} its golden: largest channel difference {largest}; px differing by"
          f" >0/>8/>24/>{TOLERANCE}: {over[0]}/{over[1]}/{over[2]}/{over[3]} (at most {allowed}"
          f" beyond {TOLERANCE})")
    return 0 if over[3] <= allowed else 1


if __name__ == "__main__":
    sys.exit(main(sys.argv))
