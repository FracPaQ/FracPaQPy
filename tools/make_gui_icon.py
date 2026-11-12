#!/usr/bin/env python3
"""Build the GUI application icon (fracpaqpy/gui/resources/fracpaq_icon_1024.png)
from the small square logo fracpaq_icon.jpg: pad to a square, upscale with a
Lanczos filter and place it on a rounded white tile with a margin, as macOS Dock
icons expect.  Re-run this if a higher-resolution original logo becomes available:

    python tools/make_gui_icon.py [path/to/original.png]
"""
import sys
from pathlib import Path

from PIL import Image, ImageDraw

RES = Path(__file__).resolve().parents[1] / "fracpaqpy" / "gui" / "resources"
SIZE = 1024
MARGIN = 100           # transparent margin round the tile (Apple grid ~ 10 %)
RADIUS = 185           # tile corner radius
INSET = 70             # white border between tile edge and logo


def main(src=RES / "fracpaq_icon.jpg"):
    logo = Image.open(src).convert("RGB")
    # crop the logo's own white border so it fills the tile
    mask = logo.convert("L").point(lambda v: 255 if v < 200 else 0)
    if mask.getbbox():
        logo = logo.crop(mask.getbbox())
    side = max(logo.size)
    square = Image.new("RGB", (side, side), (255, 255, 255))
    square.paste(logo, ((side - logo.width) // 2, (side - logo.height) // 2))
    inner = SIZE - 2 * (MARGIN + INSET)
    square = square.resize((inner, inner), Image.LANCZOS)

    icon = Image.new("RGBA", (SIZE, SIZE), (0, 0, 0, 0))
    tile = Image.new("L", (SIZE, SIZE), 0)
    ImageDraw.Draw(tile).rounded_rectangle(
        (MARGIN, MARGIN, SIZE - MARGIN, SIZE - MARGIN), RADIUS, fill=255)
    icon.paste((255, 255, 255, 255), (0, 0), tile)
    icon.paste(square, (MARGIN + INSET, MARGIN + INSET))
    out = RES / "fracpaq_icon_1024.png"
    icon.save(out)
    print(f"wrote {out}")


if __name__ == "__main__":
    main(*sys.argv[1:2])
