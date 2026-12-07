"""Extract the embedded TEM images of an Illustrator file (saved with PDF compatibility) for fig3.R.

usage: python3 extract_ai_images.py <file.ai> <out_dir>
       (needs pymupdf and pillow: pip install --target <dir> pymupdf pillow; PYTHONPATH=<dir>)

Writes panelNN_<w>x<h>px.png in layout order (row by row, top to bottom, left to right) at the
embedded resolution, uncropped (clipping and vector parts such as arrowheads are not included).
Two images that overlap at the same position (an image split diagonally with a transparency mask,
panels 07 / 08 of Marco_biobank.ai) are also written combined as they appear in the layout:
panelNN_MM_combined_<w>x<h>px.png. No pixel size is stored in the file.
"""
import os
import sys

import pymupdf
from PIL import Image

src, out = sys.argv[1], sys.argv[2]
os.makedirs(out, exist_ok=True)
doc = pymupdf.open(src)
page = doc[0]


def rgba(xref):
    """image with its soft mask (alpha) as a PIL RGBA image"""
    pix = pymupdf.Pixmap(pymupdf.csRGB, pymupdf.Pixmap(doc, xref))
    smask = doc.xref_get_key(xref, "SMask")
    if smask[0] == "xref":
        pix = pymupdf.Pixmap(pix, pymupdf.Pixmap(doc, int(smask[1].split()[0])))
    else:
        pix = pymupdf.Pixmap(pix, 1)
    return Image.frombytes("RGBA", (pix.width, pix.height), pix.samples)


## images with their placement (pt), in layout order (rows of 20 pt)
items = []
for img in page.get_images(full=True):
    xref = img[0]
    rect = page.get_image_rects(xref)[0]
    items.append((round(rect.y0 / 20), rect.x0, xref, rect, bool(img[1])))
items.sort()

for i, (_, _, xref, rect, _) in enumerate(items, 1):
    info = doc.extract_image(xref)
    name = f"panel{i:02d}_{info['width']}x{info['height']}px.{info['ext']}"
    with open(os.path.join(out, name), "wb") as f:
        f.write(info["image"])
    print(name, f"at x={rect.x0:.0f}, y={rect.y0:.0f} pt, {rect.width:.0f} x {rect.height:.0f} pt")

## masked images placed on top of each other (same position within 5 pt) -> combined image
for i, (_, _, xa, ra, ma) in enumerate(items, 1):
    for j, (_, _, xb, rb, mb) in enumerate(items[i:], i + 1):
        if not (ma and mb) or abs(ra.x0 - rb.x0) > 5 or abs(ra.y0 - rb.y0) > 5:
            continue
        a, b = rgba(xa), rgba(xb)
        sx, sy = a.width / ra.width, a.height / ra.height
        canvas = Image.new("RGBA", a.size, (255, 255, 255, 255))
        canvas.alpha_composite(a)
        b = b.resize((round(rb.width * sx), round(rb.height * sy)), Image.LANCZOS)
        canvas.alpha_composite(b, (round((rb.x0 - ra.x0) * sx), round((rb.y0 - ra.y0) * sy)))
        name = f"panel{i:02d}_{j:02d}_combined_{a.width}x{a.height}px.png"
        canvas.convert("L").save(os.path.join(out, name))
        print(name, "(combined)")
