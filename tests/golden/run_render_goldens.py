#!/usr/bin/env python3
"""Generate and compare PNG baselines: legacy OpenGL and publication images."""

import argparse
import os
import shutil
import struct
import subprocess
import sys
import tempfile
import zlib

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.dirname(os.path.dirname(HERE))
MANIFEST = os.path.join(HERE, "render_manifest.txt")
EXPECTED = os.path.join(HERE, "render_expected")
PIXEL_TOLERANCE = 24
# Between Linux llvmpipe and an Apple GPU, molecule images differ by about one
# pixel in 800x600; surface images draw lines and edges one pixel apart, which
# SHIFT_TOLERANT_STYLES below allows. A wrong atom-number label ("H6" for "H8")
# changes about 24 pixels, and a missing atom, bond or label changes hundreds,
# so the limit is an absolute count, not a fraction of the image: it must stay
# far below what the smallest real regression changes.
MAX_MISMATCHED_PIXELS = 4
# Styles whose images are drawn with lines (contours, wire meshes) or smooth
# shaded surfaces, which different GPUs place up to one pixel apart. For these
# compare() also accepts a pixel that matches one in its 3x3 neighbourhood, in
# both directions. Every other style is compared strictly: they carry atom
# labels, and a swapped digit ("3" for "8") changes about 24 pixels that the
# shift allowance absorbs (measured). Surface styles draw no labels.
SHIFT_TOLERANT_STYLES = frozenset([
    "orbital-solid", "orbital-wire", "orbital-transparent", "orbital-beta",
    "density-mep", "orbital-2d", "density-1d", "orbital-2d-dashed", "orbital-2d-wide",
    # Same drawing as "default", a separate name so only exam30-hbonds is
    # shift tolerant: the Apple GPU puts 6 sphere/bond edge pixels one pixel
    # off (2 left after the shift allowance). Owner-approved for that image only.
    "hbonds",
])
# Styles compared by colour group instead of exact shade (owner-approved for
# the wireframe orbital image only). Where wire lines of the two lobes and the
# grid cross, which line wins a depth tie, and so the shade of the pixel
# (ff4242 against bf0303, 0707e0 against 7171ff), differs between Linux
# llvmpipe and an Apple GPU. Measured on water-orbital-wire: 1361 direct
# mismatches, 1087 after the 1-pixel shift allowance, of which 1081 are line
# pixels in both images with a different shade; radius 3 would still leave
# 714, so it is shade, not position. Pixels are compared by colour_group()
# with the same symmetric 3x3 shift allowance, against
# the style's limit in STYLE_PIXEL_LIMITS. Swapped lobe colours, a missing surface or missing
# triangles change the groups and still fail.
COLOUR_GROUP_STYLES = frozenset(["orbital-wire"])
# Limits in place of MAX_MISMATCHED_PIXELS, per style. The repository owner
# approved each entry for its style only.
STYLE_PIXEL_LIMITS = {
    # An Apple GPU draws 5 line tips one pixel short of the Linux reference
    # (257,124; 542,124; 475,131; 257,475; 542,475 in water-orbital-wire),
    # which the shift allowance cannot absorb, and the count varies by a few
    # pixels from run to run. The smallest real fault measured (every 10th
    # triangle's lines missing) leaves 54 pixels. Owner-approved.
    "orbital-wire": 16,
    # An Apple GPU draws the outer tips of the thick contours one pixel longer
    # or shorter (278,195; 278,404; 446,413; 542,100; 542,183; 566,164 in
    # water-orbital-2d-wide): 6 pixels after the shift allowance, 9 direct.
    # Owner-approved, the same limit as orbital-wire.
    "orbital-2d-wide": 16,
}
# Pixels with max-min channel spread below this are neutral (grey, black,
# grey-white). The reference has no pixel with a spread between 16 and 63:
# neutral pixels are below 16, line colours at 64 and above.
NEUTRAL_CHROMA = 40


def read_manifest():
    entries = []
    with open(MANIFEST, encoding="utf-8") as manifest:
        for raw in manifest:
            line = raw.split("#", 1)[0].strip()
            if line:
                fields = [field.strip() for field in line.split("|")]
                if len(fields) == 3:
                    fields.append("800x600")
                entries.append(tuple(fields))
    return entries


def read_png(path):
    with open(path, "rb") as source:
        data = source.read()
    if data[:8] != b"\x89PNG\r\n\x1a\n":
        raise ValueError("not a PNG")

    offset = 8
    width = height = None
    color_type = depth = None
    compressed = bytearray()
    palette = []
    while offset < len(data):
        length = struct.unpack(">I", data[offset:offset + 4])[0]
        kind = data[offset + 4:offset + 8]
        payload = data[offset + 8:offset + 8 + length]
        offset += 12 + length
        if kind == b"IHDR":
            width, height, depth, color_type, compression, filter_method, interlace = struct.unpack(">IIBBBBB", payload)
            if depth != 8 or compression != 0 or filter_method != 0 or interlace != 0:
                raise ValueError("unsupported PNG encoding")
        elif kind == b"PLTE":
            palette = [tuple(payload[i:i + 3]) for i in range(0, len(payload), 3)]
        elif kind == b"IDAT":
            compressed.extend(payload)
        elif kind == b"IEND":
            break

    if width is None or height is None:
        raise ValueError("missing PNG header")

    channels = {0: 1, 2: 3, 3: 1, 6: 4}[color_type]
    raw = zlib.decompress(compressed)
    stride = width * channels
    rows = []
    previous = bytearray(stride)
    pos = 0
    for y in range(height):
        filter_type = raw[pos]
        pos += 1
        scan = bytearray(raw[pos:pos + stride])
        pos += stride
        for x in range(stride):
            left = scan[x - channels] if x >= channels else 0
            up = previous[x]
            upper_left = previous[x - channels] if x >= channels else 0
            if filter_type == 1:
                scan[x] = (scan[x] + left) & 0xff
            elif filter_type == 2:
                scan[x] = (scan[x] + up) & 0xff
            elif filter_type == 3:
                scan[x] = (scan[x] + ((left + up) // 2)) & 0xff
            elif filter_type == 4:
                prediction = left + up - upper_left
                pa = abs(prediction - left)
                pb = abs(prediction - up)
                pc = abs(prediction - upper_left)
                if pa <= pb and pa <= pc:
                    predictor = left
                elif pb <= pc:
                    predictor = up
                else:
                    predictor = upper_left
                scan[x] = (scan[x] + predictor) & 0xff
            elif filter_type != 0:
                raise ValueError("unsupported PNG filter")
        rows.append(scan)
        previous = scan

    pixels = []
    for row in rows:
        for x in range(width):
            if color_type == 2:
                i = x * 3
                pixels.append(row[i:i + 3] + b"\xff")
            elif color_type == 6:
                i = x * 4
                pixels.append(row[i:i + 4])
            elif color_type == 3:
                pixels.append(bytes(palette[row[x]] + (255,)))
            else:
                value = row[x]
                pixels.append(bytes((value, value, value, 255)))
    return width, height, pixels


def channel_difference(first, second):
    return max(abs(a - b) for a, b in zip(first, second))


def within_tolerance(pixel, others, width, height, x, y):
    """True if pixel is within tolerance of any pixel in the 3x3 block at x, y."""
    for ny in range(max(y - 1, 0), min(y + 2, height)):
        for nx in range(max(x - 1, 0), min(x + 2, width)):
            if channel_difference(pixel, others[ny * width + nx]) <= PIXEL_TOLERANCE:
                return True
    return False


def colour_group(pixel, background):
    """Classify a pixel: 'background' (within PIXEL_TOLERANCE of background),
    'neutral' (channel spread below NEUTRAL_CHROMA: grey, black, grey-white),
    otherwise the dominant channel: 'red', 'green' or 'blue'."""
    if channel_difference(pixel, background) <= PIXEL_TOLERANCE:
        return "background"
    red, green, blue = pixel[0], pixel[1], pixel[2]
    top = max(red, green, blue)
    if top - min(red, green, blue) < NEUTRAL_CHROMA:
        return "neutral"
    if red == top:
        return "red"
    return "green" if green == top else "blue"


def group_nearby(group, groups, width, height, x, y):
    """True if group occurs in the 3x3 block at x, y of the grid of groups."""
    for ny in range(max(y - 1, 0), min(y + 2, height)):
        for nx in range(max(x - 1, 0), min(x + 2, width)):
            if groups[ny * width + nx] == group:
                return True
    return False


def compare(expected_path, actual_path, allow_shift=False, by_group=False, style=None):
    """Return (messages, mismatch indices); no messages means the images match.

    With allow_shift, a pixel that differs directly still matches if the actual pixel is within
    tolerance of an expected pixel in the 3x3 block around it and the expected
    pixel is within tolerance of an actual pixel in that block. Lines and edges
    that a GPU rasterizes one pixel off pass; a missing or added feature does
    not, because the check must hold in both directions.

    With by_group, pixels are compared by colour_group() instead of by channel
    values (background is the expected image's top-left pixel), with the same
    3x3 allowance. See COLOUR_GROUP_STYLES."""
    ew, eh, ep = read_png(expected_path)
    aw, ah, ap = read_png(actual_path)
    if (ew, eh) != (aw, ah):
        return ["dimensions: expected %dx%d, got %dx%d" % (ew, eh, aw, ah)], []
    if by_group:
        allow_shift = True
        background = ep[0]
        egroups = [colour_group(p, background) for p in ep]
        agroups = [colour_group(p, background) for p in ap]

    direct = 0
    mismatched = []
    maximum = 0
    min_x = aw
    min_y = ah
    max_x = -1
    max_y = -1
    for y in range(ah):
        for x in range(aw):
            i = y * aw + x
            difference = channel_difference(ep[i], ap[i])
            if by_group:
                if egroups[i] == agroups[i]:
                    continue
                direct += 1
                if (group_nearby(agroups[i], egroups, aw, ah, x, y) and
                        group_nearby(egroups[i], agroups, aw, ah, x, y)):
                    continue
            else:
                if difference <= PIXEL_TOLERANCE:
                    continue
                direct += 1
                if (allow_shift and within_tolerance(ap[i], ep, aw, ah, x, y) and
                        within_tolerance(ep[i], ap, aw, ah, x, y)):
                    continue
            mismatched.append(i)
            min_x = min(min_x, x)
            min_y = min(min_y, y)
            max_x = max(max_x, x)
            max_y = max(max_y, y)
            maximum = max(maximum, difference)
    limit = STYLE_PIXEL_LIMITS.get(style, MAX_MISMATCHED_PIXELS)
    if len(mismatched) > limit:
        bounding = "%d,%d-%d,%d" % (min_x, min_y, max_x, max_y)
        rule = (" by colour group with a 1-pixel shift allowed" if by_group else
                " after allowing a 1-pixel shift" if allow_shift else "")
        return (["pixels: %d mismatched%s (%d before); "
                 "max channel difference %d; bounding box %s" %
                 (len(mismatched), rule, direct, maximum, bounding)], mismatched)
    return [], mismatched


def write_png(path, width, height, pixels):
    rows = bytearray()
    for y in range(height):
        rows.append(0)
        for pixel in pixels[y * width:(y + 1) * width]:
            rows.extend(pixel[:3])

    def chunk(kind, payload):
        body = kind + payload
        return struct.pack(">I", len(payload)) + body + struct.pack(">I", zlib.crc32(body))

    with open(path, "wb") as target:
        target.write(b"\x89PNG\r\n\x1a\n")
        target.write(chunk(b"IHDR", struct.pack(">IIBBBBB", width, height, 8, 2, 0, 0, 0)))
        target.write(chunk(b"IDAT", zlib.compress(bytes(rows))))
        target.write(chunk(b"IEND", b""))


def save_failure(name, actual_path, expected_path, mismatched):
    """Keep the failing image, and a difference image, if the environment asks."""
    directory = os.environ.get("MMP_RENDER_FAILURES_DIR")
    if not directory:
        return
    os.makedirs(directory, exist_ok=True)
    shutil.copyfile(actual_path, os.path.join(directory, name + ".png"))
    if not mismatched:
        return
    # Actual image faded to grey, mismatched pixels in red.
    width, height, pixels = read_png(actual_path)
    faded = [bytes((200 + p[0] // 5, 200 + p[1] // 5, 200 + p[2] // 5, 255)) for p in pixels]
    for i in mismatched:
        faded[i] = b"\xff\x00\x00\xff"
    write_png(os.path.join(directory, name + ".diff.png"), width, height, faded)


def run(app, mode, entry, output):
    input_rel, style, name, size = entry
    command = [app, mode, os.path.join(REPO, input_rel), style, output, size]
    process = subprocess.run(command, capture_output=True, text=True, timeout=600)
    return process.returncode, process.stderr


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--app", required=True)
    parser.add_argument("--update", action="store_true")
    parser.add_argument("--check", action="store_true")
    parser.add_argument("--publication", action="store_true",
                        help="the publication images (--publication-image; publication_manifest.txt)")
    parser.add_argument("entry", nargs="*", help="optional input style name size")
    args = parser.parse_args()

    global MANIFEST, EXPECTED
    mode = "--render-image"
    if args.publication:
        mode = "--publication-image"
        MANIFEST = os.path.join(HERE, "publication_manifest.txt")
        EXPECTED = os.path.join(HERE, "publication_expected")

    entries = read_manifest()
    if args.entry:
        if len(args.entry) == 3:
            entries = [entry for entry in entries
                       if entry[0] == args.entry[0] and entry[1] == args.entry[1] and entry[2] == args.entry[2]]
        elif len(args.entry) == 1:
            entries = [entry for entry in entries if args.entry[0] in entry[0]]
        if not entries:
            print("no matching render golden")
            return 1

    os.makedirs(EXPECTED, exist_ok=True)
    failures = 0
    with tempfile.TemporaryDirectory() as tmp:
        for entry in entries:
            name = entry[2]
            output = os.path.join(tmp, name + ".png")
            status, stderr = run(args.app, mode, entry, output)
            if status != 0 or not os.path.exists(output):
                print("FAIL    %s/%s: exit %d\n%s" % (entry[0], entry[1], status, stderr))
                failures += 1
                continue
            expected = os.path.join(EXPECTED, name + ".png")
            if args.update:
                os.replace(output, expected)
                print("UPDATED %s/%s" % (entry[0], entry[1]))
                continue
            if not os.path.exists(expected):
                print("FAIL    %s/%s: no baseline %s" % (entry[0], entry[1], expected))
                failures += 1
                continue
            try:
                differences, mismatched = compare(expected, output, entry[1] in SHIFT_TOLERANT_STYLES,
                                              entry[1] in COLOUR_GROUP_STYLES, entry[1])
            except Exception as exc:
                print("FAIL    %s/%s: %s" % (entry[0], entry[1], exc))
                failures += 1
                continue
            if differences:
                save_failure(name, output, expected, mismatched)
                print("FAIL    %s/%s:\n    %s" % (entry[0], entry[1], "\n    ".join(differences)))
                failures += 1
            else:
                print("ok      %s/%s" % (entry[0], entry[1]))
    return 1 if failures else 0


if __name__ == "__main__":
    sys.exit(main())
