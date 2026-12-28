"""Generate optimized overview images for the home page.

The source image is `static/home/overview.png`. It is converted to WebP
(a compact, widely supported format) in several width variants:

- overview-768.webp   : mobile / small screens
- overview-1200.webp  : tablet / medium screens
- overview-2048.webp  : desktop / large screens
- overview-full.webp  : native resolution, used by the zoomable lightbox

Requirements: pip install Pillow

Usage:
    python scripts/optimize_overview_image.py [source_image]
"""
import sys
from pathlib import Path

try:
    from PIL import Image
except ImportError:
    raise ImportError("Pillow is required. Run: pip install Pillow")


OUT_DIR = Path(__file__).resolve().parents[1] / "static" / "home"

# Default source image path. The PNG source is not shipped in static/ (it is
# 2.8 MB); pass its location explicitly to regenerate the variants:
#     python scripts/optimize_overview_image.py path/to/overview.png
DEFAULT_SRC = OUT_DIR / "overview.png"


# Image variants: (filename_suffix, max_width, quality_webp)
VARIANTS = [
    ("768", 768, 78),    # Mobile/small screens
    ("1200", 1200, 80),  # Tablet/medium screens
    ("2048", 2048, 82),  # Desktop/large screens
]

# Native-resolution variant used by the image viewer (lightbox)
FULL_QUALITY = 86


def flatten_rgba(img: Image.Image, bg_color: tuple = (255, 255, 255)) -> Image.Image:
    """Convert RGBA image to RGB with white background."""
    if img.mode == "RGBA":
        bg = Image.new("RGB", img.size, bg_color)
        bg.paste(img, mask=img.split()[3])
        return bg
    return img.convert("RGB") if img.mode != "RGB" else img


def resize_image(img: Image.Image, target_w: int) -> Image.Image:
    """Resize image maintaining aspect ratio."""
    w, h = img.size
    if target_w >= w:
        return img
    target_h = round(h * target_w / w)
    return img.resize((target_w, target_h), Image.Resampling.LANCZOS)


def save_webp(img: Image.Image, path: Path, quality: int) -> None:
    """Save image as WebP format."""
    img.save(path, "WEBP", quality=quality, method=6)
    print(f"  Saved WebP: {path.name} ({path.stat().st_size // 1024} KB)")


def main() -> None:
    """Generate all optimized image variants."""
    src_path = Path(sys.argv[1]) if len(sys.argv) > 1 else DEFAULT_SRC

    if not src_path.exists():
        print(f"\n{'='*60}")
        print(f"ERROR: source image not found: {src_path}")
        print(f"{'='*60}\n")
        return

    print(f"\nProcessing source image...")
    source = Image.open(src_path)
    print(f"Source: {src_path.name} ({source.size[0]}x{source.size[1]})")

    rgb = flatten_rgba(source.convert("RGBA"))

    print(f"\nGenerating optimized variants...")
    print(f"{'-'*60}")

    for suffix, target_w, q_webp in VARIANTS:
        print(f"\nSize variant: {target_w}px max width")
        out = resize_image(rgb, target_w)
        save_webp(out, OUT_DIR / f"overview-{suffix}.webp", q_webp)

    print(f"\nNative resolution variant (image viewer)")
    save_webp(rgb, OUT_DIR / "overview-full.webp", FULL_QUALITY)

    print(f"\n{'='*60}")
    print("Image optimization complete!")
    print(f"{'='*60}")
    print("\nGenerated files:")
    for suffix, _, _ in VARIANTS:
        file_path = OUT_DIR / f"overview-{suffix}.webp"
        if file_path.exists():
            size_kb = file_path.stat().st_size // 1024
            print(f"  + {file_path.name:25} ({size_kb:4} KB)")

    fallback = OUT_DIR / "overview-full.webp"
    if fallback.exists():
        size_kb = fallback.stat().st_size // 1024
        print(f"  + {fallback.name:25} ({size_kb:4} KB) [viewer]")

    print("\nNext steps:")
    print("  1. Ensure all generated files are in static/home/")
    print("  2. The HTML has been updated to use responsive images")
    print("  3. Clear browser cache to test the new images")


if __name__ == "__main__":
    main()
