"""Convert static/base/home_left.png and home_right.png to small WebP assets.

- Crops away fully transparent margins (keeps the artwork tight).
- Preserves the alpha channel so the molecules can sit on the navbar gradient.
- Encodes with WebP (lossy + exact alpha) at a fraction of the original size.

Run from the project root:  python tools/make_navbar_decor_webp.py
"""

import os

from PIL import Image

BASE_DIR = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
SRC_DIR = os.path.join(BASE_DIR, "static", "base")

# Displayed as ~150px tall in the navbar, so export at 2x for crisp HiDPI.
TARGET_HEIGHT = 320
QUALITY = 82

SOURCES = ("home_left", "home_right")


def convert(name: str) -> None:
    src = os.path.join(SRC_DIR, f"{name}.png")
    dst = os.path.join(SRC_DIR, f"{name}.webp")

    image = Image.open(src).convert("RGBA")

    # Trim transparent borders so the decoration hugs its own artwork.
    alpha = image.getchannel("A")
    bbox = alpha.point(lambda value: 255 if value > 8 else 0).getbbox()
    if bbox:
        image = image.crop(bbox)

    width = max(1, round(image.width * TARGET_HEIGHT / image.height))
    image = image.resize((width, TARGET_HEIGHT), Image.LANCZOS)

    image.save(dst, "WEBP", quality=QUALITY, method=6, exact=True)

    before = os.path.getsize(src)
    after = os.path.getsize(dst)
    print(
        f"{name}: {image.width}x{image.height} "
        f"{before / 1024:.0f} KB -> {after / 1024:.0f} KB "
        f"({after / before * 100:.1f}%)"
    )


if __name__ == "__main__":
    for asset in SOURCES:
        convert(asset)
