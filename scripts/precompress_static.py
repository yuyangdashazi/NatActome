"""Pre-compress static assets so nginx can serve them without per-request CPU.

Ketcher's standalone bundle alone is ~23 MB of JavaScript. nginx does not
compress `.js` by default (`gzip_types` only ships with `text/html`), so without
this step every visitor downloads the full 23 MB. Compressing ahead of time and
serving the result with `gzip_static on;` / `brotli_static on;` brings that down
to ~6.9 MB (gzip) or ~4.8 MB (brotli).

Next to every compressible file the script writes:

    <file>.gz     gzip, level 9
    <file>.br     brotli, quality 11 (skipped when the module is unavailable)

Files are skipped when the compressed copy is already newer than the source, so
the script can be re-run safely after a deploy.

Requirements:
    pip install brotli        # optional, but strongly recommended

Usage:
    python scripts/precompress_static.py
    python scripts/precompress_static.py --force
    python scripts/precompress_static.py --dir static/plugins/ketcher
"""

import argparse
import gzip
import os
import sys
import time
from pathlib import Path

BASE_DIR = Path(__file__).resolve().parents[1]
DEFAULT_DIR = BASE_DIR / "static"

# Only text based formats benefit; images, fonts and archives are already
# compressed and would just cost CPU.
COMPRESSIBLE_SUFFIXES = {
    ".js",
    ".mjs",
    ".css",
    ".html",
    ".htm",
    ".json",
    ".svg",
    ".map",
    ".txt",
    ".xml",
    ".wasm",
}

SKIP_DIRS = {".git", "node_modules", "__pycache__"}

GZIP_LEVEL = 9
BROTLI_QUALITY = 11

try:
    import brotli
except ImportError:  # pragma: no cover - optional dependency
    brotli = None


def human(size):
    value = float(size)
    for unit in ("B", "KB", "MB", "GB"):
        if value < 1024 or unit == "GB":
            return f"{value:.1f} {unit}"
        value /= 1024
    return f"{value:.1f} GB"


def iter_candidates(root, min_size):
    for dirpath, dirnames, filenames in os.walk(root):
        dirnames[:] = [d for d in dirnames if d not in SKIP_DIRS]
        for name in filenames:
            path = Path(dirpath) / name
            if path.suffix.lower() not in COMPRESSIBLE_SUFFIXES:
                continue
            try:
                size = path.stat().st_size
            except OSError:
                continue
            if size < min_size:
                continue
            yield path, size


def is_stale(source, target, force):
    if force or not target.exists():
        return True
    return target.stat().st_mtime < source.stat().st_mtime


def write_gzip(source, target, raw):
    with open(target, "wb") as fh:
        with gzip.GzipFile(filename="", mode="wb", fileobj=fh, compresslevel=GZIP_LEVEL, mtime=0) as gz:
            gz.write(raw)


def write_brotli(source, target, raw):
    with open(target, "wb") as fh:
        fh.write(brotli.compress(raw, quality=BROTLI_QUALITY))


def main(argv=None):
    parser = argparse.ArgumentParser(description="Generate .gz/.br copies of static assets.")
    parser.add_argument("--dir", default=str(DEFAULT_DIR), help="directory to scan (default: static/)")
    parser.add_argument("--min-size", type=int, default=1024, help="skip files smaller than this many bytes")
    parser.add_argument("--force", action="store_true", help="recompress even if the .gz/.br copy is up to date")
    parser.add_argument("--no-brotli", action="store_true", help="only generate .gz files")
    args = parser.parse_args(argv)

    root = Path(args.dir).resolve()
    if not root.is_dir():
        parser.error(f"not a directory: {root}")

    use_brotli = brotli is not None and not args.no_brotli
    if brotli is None and not args.no_brotli:
        print("brotli module not found - only .gz files will be generated (pip install brotli)")

    started = time.time()
    count = 0
    raw_total = 0
    gz_total = 0
    br_total = 0

    for path, size in iter_candidates(root, args.min_size):
        gz_path = path.with_name(path.name + ".gz")
        br_path = path.with_name(path.name + ".br")

        need_gz = is_stale(path, gz_path, args.force)
        need_br = use_brotli and is_stale(path, br_path, args.force)
        if not need_gz and not need_br:
            continue

        try:
            raw = path.read_bytes()
        except OSError as exc:
            print(f"  ! {path}: {exc}")
            continue

        if need_gz:
            write_gzip(path, gz_path, raw)
            gz_total += gz_path.stat().st_size
        if need_br:
            write_brotli(path, br_path, raw)
            br_total += br_path.stat().st_size

        count += 1
        raw_total += size

        best = br_path.stat().st_size if need_br else (gz_path.stat().st_size if need_gz else size)
        print(f"  {path.relative_to(root)}: {human(size)} -> {human(best)}")

    elapsed = time.time() - started
    print()
    print(f"compressed {count} file(s) in {elapsed:.1f}s")
    if count:
        print(f"source total: {human(raw_total)}")
        if gz_total:
            print(f"gzip total:   {human(gz_total)}")
        if br_total:
            print(f"brotli total: {human(br_total)}")

    if count and brotli is None:
        print("tip: `pip install brotli` gives ~30 % smaller files than gzip")

    return 0


if __name__ == "__main__":
    sys.exit(main())
