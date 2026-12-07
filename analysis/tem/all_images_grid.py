#!/usr/bin/env python3
"""Grid of ALL TEM overview images (not only the annotated cells), true to scale and sorted by size.

Every overview PNG of the TEM workflow (<png_dir>/<site>/*.png) is shown once, all at the same
physical scale (the PNGs all have the same pixel size: MRC pixel 1.766 nm x preview factor 4 =
7.064 nm). Size = area of the image (width x height), i.e. of the acquired montage around the cell,
not of the segmented cell itself.

Layout: the images are sorted by area (largest first) and placed in reading order, left to right in
rows ("shelves"), so the size order can be read from the top left to the bottom right. Every tile has
its rank and site in the lower left corner. The row width is chosen by bisection so that the figure is
about square. Scale bar (10 um) in the header.

Images are reduced to the thumbnails of step 10 (cached in --thumb_dir/f<scale_factor>/, shared with
10_collection_montages.py) and then by --grid_factor once more (default 2 -> 56.5 nm per pixel).

Outputs in --outdir (default <data_root>/analysis/tem/all_images_grid/<timestamp>/):
  all_images_by_size.jpg    the grid
  all_images_by_size.tsv    rank, name, site, size in um, area, path of the PNG
  failed_images.tsv         PNGs that could not be read (only if any)

usage: python3 all_images_grid.py [--png_dir DIR] [--thumb_dir DIR] [--outdir DIR]
       [--scale_factor 4] [--grid_factor 2] [--order desc|asc] [--sites ATH,BAR] [--workers 6]
"""
import argparse
import csv
import glob
import importlib.util
import os
import sys
import time
from multiprocessing import Pool

from PIL import Image, ImageDraw

Image.MAX_IMAGE_PIXELS = None

## shared helpers (thumbnails, fonts, constants) from step 10
_spec = importlib.util.spec_from_file_location(
    "collection_montages", os.path.join(os.path.dirname(os.path.abspath(__file__)), "10_collection_montages.py"))
cm = importlib.util.module_from_spec(_spec)
sys.modules["collection_montages"] = cm   # so that the worker processes can unpickle make_thumb
_spec.loader.exec_module(cm)

GAP = 8
JPEG_MAX = 65500


def parse_args():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    root = os.environ.get("TREC_DATA_ROOT", "/mnt/c/projects/trec_biobank")
    p.add_argument("--png_dir", default=os.environ.get("TEM_PNG_DIR", os.path.join(root, "pngs")))
    p.add_argument("--thumb_dir", default=os.environ.get("TEM_THUMB_DIR", os.path.join(root, "png_thumbs")))
    p.add_argument("--outdir", default=None)
    p.add_argument("--scale_factor", type=int, default=4, help="thumbnail reduction (cache of step 10)")
    p.add_argument("--grid_factor", type=float, default=2, help="extra reduction of the thumbnails in the grid")
    p.add_argument("--order", choices=["desc", "asc"], default="desc", help="largest first (desc) or smallest first")
    p.add_argument("--sites", default="", help="comma-separated site folders (default: all)")
    p.add_argument("--workers", type=int, default=6, help="parallel thumbnail jobs (large PNGs need a few GB RAM)")
    p.add_argument("--quality", type=int, default=85)
    return p.parse_args()


def shelf_pack(sizes, width):
    """Tiles in the given order, left to right, new row when full. Returns positions and height."""
    pos, x, y, row_h = [], 0, 0, 0
    for w, h in sizes:
        if x > 0 and x + w > width:
            x, y, row_h = 0, y + row_h + GAP, 0
        pos.append((x, y))
        x += w + GAP
        row_h = max(row_h, h)
    return pos, y + row_h


def choose_width(sizes):
    widest = max(w for w, _ in sizes)
    area = sum((w + GAP) * (h + GAP) for w, h in sizes)
    lo, hi = widest, max(widest, int(area ** 0.5 * 2) + 1)
    while hi - lo > 16:
        mid = (lo + hi) // 2
        if shelf_pack(sizes, mid)[1] > mid:
            lo = mid
        else:
            hi = mid
    return hi


def main():
    args = parse_args()
    sites = [s for s in args.sites.split(",") if s]
    pngs = sorted(f for f in glob.glob(os.path.join(args.png_dir, "*", "*.png"))
                  if not sites or os.path.basename(os.path.dirname(f)) in sites)
    if not pngs:
        raise SystemExit(f"no PNGs in {args.png_dir}/<site>/")
    outdir = args.outdir or os.path.join(os.environ.get("TREC_DATA_ROOT", "/mnt/c/projects/trec_biobank"),
                                         "analysis", "tem", "all_images_grid", time.strftime("%Y%m%d_%H%M%S"))
    os.makedirs(outdir, exist_ok=True)

    ## size from the PNG header (no decoding), thumbnail from the cache of step 10
    thumb_root = os.path.join(args.thumb_dir, f"f{args.scale_factor}")
    images, jobs = [], []
    for png in pngs:
        site = os.path.basename(os.path.dirname(png))
        stem = os.path.splitext(os.path.basename(png))[0]
        with Image.open(png) as im:
            w, h = im.size
        name = stem.replace("_correctionblend_gradientcorrected", "").replace("_correctionblend", "")
        thumb = os.path.join(thumb_root, site, stem + ".jpg")
        images.append(dict(name=name, site=site, png=png, thumb=thumb, w=w, h=h))
        jobs.append((name, png, thumb, args.scale_factor))
    print(f"{len(images)} PNGs; thumbnails in {thumb_root} (missing ones are made now)", flush=True)
    with Pool(args.workers) as pool:
        results = pool.map(cm.make_thumb, jobs, chunksize=1)
    failed = {n: e for n, t, e in results if t is None}
    if failed:
        with open(os.path.join(outdir, "failed_images.tsv"), "w", newline="") as fh:
            wr = csv.writer(fh, delimiter="\t")
            wr.writerow(["name", "error"])
            wr.writerows(failed.items())
        print(f"{len(failed)} PNGs could not be read, see failed_images.tsv", flush=True)
    images = [im for im in images if im["name"] not in failed]

    ## sort by area, ties by width; tile size in grid pixels (same factor for all -> true scale)
    images.sort(key=lambda d: (d["w"] * d["h"], d["w"]), reverse=(args.order == "desc"))
    factor = args.scale_factor * args.grid_factor
    nm_per_px = cm.PNG_PIXEL_NM * factor
    sizes = [(max(1, round(d["w"] / factor)), max(1, round(d["h"] / factor))) for d in images]
    width = choose_width(sizes)
    positions, height = shelf_pack(sizes, width)

    header = max(120, width // 60)
    canvas_w, canvas_h = width + 2 * GAP, header + height + 2 * GAP
    if max(canvas_w, canvas_h) > JPEG_MAX:
        raise SystemExit(f"grid would be {canvas_w} x {canvas_h} px (JPEG limit {JPEG_MAX}): increase --grid_factor")
    canvas = Image.new("L", (canvas_w, canvas_h), 255)
    draw = ImageDraw.Draw(canvas)
    order_txt = "largest first" if args.order == "desc" else "smallest first"
    draw.text((GAP * 3, header * 0.2), f"All TEM overview images ({len(images)}), sorted by image area, {order_txt}",
              fill=0, font=cm.font(int(header * 0.4), bold=True))
    bar_px = round(10000 / nm_per_px)
    bx, by = canvas_w - GAP * 6 - bar_px, int(header * 0.3)
    draw.rectangle([bx, by, bx + bar_px, by + int(header * 0.15)], fill=0)
    draw.text((bx - int(header * 0.1), by), "10 µm", fill=0, font=cm.font(int(header * 0.3)), anchor="ra")

    label_font = cm.font(max(14, header // 7))
    for rank, (d, (w, h), (x, y)) in enumerate(zip(images, sizes, positions), start=1):
        with Image.open(d["thumb"]) as im:
            tile = im.convert("L").resize((w, h), Image.LANCZOS)
        td = ImageDraw.Draw(tile)
        txt = f"{rank} {d['site']}"
        tb = td.textbbox((0, 0), txt, font=label_font)
        td.rectangle([0, h - (tb[3] - tb[1]) - 8, min(w, tb[2] - tb[0] + 8), h], fill=0)
        td.text((4, h - (tb[3] - tb[1]) - 6 - tb[1]), txt, fill=255, font=label_font)
        canvas.paste(tile, (GAP + x, header + GAP + y))
        d["rank"] = rank

    out_jpg = os.path.join(outdir, "all_images_by_size.jpg")
    canvas.save(out_jpg, "JPEG", quality=args.quality)
    with open(os.path.join(outdir, "all_images_by_size.tsv"), "w", newline="") as fh:
        wr = csv.writer(fh, delimiter="\t")
        wr.writerow(["rank", "name", "site", "width_um", "height_um", "area_um2", "png"])
        um = cm.PNG_PIXEL_NM / 1000
        for d in images:
            wr.writerow([d["rank"], d["name"], d["site"], f"{d['w'] * um:.1f}", f"{d['h'] * um:.1f}",
                         f"{d['w'] * d['h'] * um * um:.0f}", d["png"]])
    print(f"{out_jpg}: {canvas_w} x {canvas_h} px, {nm_per_px:.1f} nm per pixel", flush=True)


if __name__ == "__main__":
    main()
