#!/usr/bin/env python3
"""Diversity figure of the TREC symposium poster (panels A-R), true to scale, from the TEM overview PNGs.

Scripted version of figure_diversity.pdf, which was arranged by hand in diversity.pptx (slide 1). The
layout (position and size of every panel, in mm on the poster) and the crop of every image were read
from that slide once and are in the PANELS table below; edit it to change the figure.

Scale: all overview PNGs have the same pixel size (MRC pixel 1.766 nm x preview factor 4 = 7.064 nm;
burned-in scale bar 5 um). In PowerPoint the panels were scaled by hand (scales differ by up to 7%);
here every panel is drawn at exactly MM_PER_UM mm per um, so all burned-in scale bars have the same
length (17.5 mm at 3.5 mm/um). Each panel keeps its box from the slide: the image window is the box
size at this scale, anchored at the bottom-right corner of the PowerPoint crop (where the scale bar
is), i.e. a panel shows slightly more or less background on the left / top than in PowerPoint. Where the
window reaches beyond the image, it is shifted inwards (or padded white if the image is too small).

Panel I: its original PNG is not in the poster folder or in the TEM PNG collection; the copy embedded
in diversity.pptx was saved as panel_I_from_diversity_pptx.png. Panel C is taken from the TEM PNG
collection (pngs/KRI/..._gradientcorrected.png; identical to the image in the pptx).

usage: python3 poster_figure_diversity.py [--dir DIR] [--out STEM] [--dpi 600] [--mm_per_um 3.5]
outputs: <dir>/<stem>.png and <stem>.pdf (poster size: 1 mm in the figure = 1 mm on the poster)
"""
import argparse
import os

from PIL import Image, ImageDraw, ImageFont

Image.MAX_IMAGE_PIXELS = None

PNG_UM_PER_PX = 0.007064   # pixel size of the overview PNGs (um)
MM_PER_UM = 3.5            # figure scale (PowerPoint: 3.40-3.64, median 3.48)
LETTER_PT = 16             # panel letters (as in the pptx)
LETTER_OFFSET_MM = (1.5, 1.0)
FONT_BOLD = "/usr/share/fonts/truetype/dejavu/DejaVuSans-Bold.ttf"

## letter, box x, y, width, height (mm, from the top left of the figure),
## anchor = right and bottom edge of the PowerPoint crop (px in the source image), source PNG
## (relative to --dir, or absolute)
PANELS = [
    ("A",   0.0,   1.0, 108.1, 322.4, 4400, 13122, "245756_E5_Cut1_c001_117659905_BAR_20to200_20240321_AM_01_epo_03_P2_correctionblend.png"),
    ("B", 109.4,   0.0, 141.3,  79.1, 5700,  3192, "245756_H2_Cut1_c001_116115270_BAR_10to40_20240316_PM_01_epo_P3_correctionblend.png"),
    ("C", 252.8,   0.0, 112.2,  98.0, 4750,  4590, "/mnt/c/projects/trec_biobank/pngs/KRI/245756_J2_Cut2_c024_116114744_KRI_10to40_20230805_AM_01_epo_01_correctionblend_gradientcorrected.png"),
    ("D", 109.3,  81.0, 116.0,  91.2, 4973,  4043, "245756_T1_Cut1_c032_116114649_KRI_10to40_20230802_PM_01_epo_02_P1_correctionblend.png"),
    ("E", 227.2,  99.4, 104.0,  73.9, 4094,  3211, "245756_J2_Cut2_c033_116114744_KRI_10to40_20230805_AM_01_epo_01_correctionblend.png"),
    ("F", 333.1, 100.0,  34.9,  23.3, 1508,  1410, "1_C1_Cut1_c018_116114875_BIL_20to200_20231007_TARA_epo_04_P2_correctionblend.png"),
    ("G", 333.1, 125.9,  52.1,  47.4, 2176,  2275, "1_C1_Cut1_c004_116114875_BIL_20to200_20231007_TARA_epo_04_P2_correctionblend.png"),
    ("H", 109.4, 174.0,  88.8,  86.0, 3696,  3847, "245756_T1_Cut1_c081_116114649_KRI_10to40_20230802_PM_01_epo_02_P1_correctionblend.png"),
    ("I", 200.4, 178.1,  91.3,  77.8, 3847,  3332, "panel_I_from_diversity_pptx.png"),
    ("J", 293.8, 175.9,  66.8,  73.7, 2984,  3332, "245756_L1_Cut1_c008_116115038_NAP_10to40_20240416_AM_01_epo_03_P2_correctionblend.png"),
    ("K", 109.3, 262.9,  74.5,  59.5, 3127,  2762, "1_C1_Cut1_c010_116114875_BIL_20to200_20231007_TARA_epo_04_P2_correctionblend.png"),
    ("L", 186.6, 262.8, 104.7, 116.8, 4400,  4973, "245756_K6_Cut1_c003_112518928_ATH_20to200_20240708_AM_01_epo_01_P1_correctionblend.png"),
    ("M", 293.5, 252.2,  67.0,  50.6, 2850,  2176, "245756_L1_Cut1_c011_116115038_NAP_10to40_20240416_AM_01_epo_03_P2_correctionblend.png"),
    ("N", 293.8, 305.4,  52.5,  61.3, 2366,  2736, "245756_E5_Cut1_c002_117659905_BAR_20to200_20240321_AM_01_epo_03_P2_correctionblend.png"),
    ("O",   0.0, 324.3, 176.2, 180.9, 7181,  7559, "245756_G1_Cut1_c005_117659905_BAR_20to200_20240321_AM_01_epo_03_P1_correctionblend.png"),
    ("P", 178.0, 382.4, 140.2, 126.0, 5700,  5120, "245756_H2_Cut1_c013_116115270_BAR_10to40_20240316_PM_01_epo_P3_correctionblend.png"),
    ("Q", 320.1, 369.3,  56.8,  56.4, 2520,  2520, "245756_L1_Cut1_c009_116115038_NAP_10to40_20240416_AM_01_epo_03_P2_correctionblend.png"),
    ("R", 320.1, 428.3,  59.8,  68.0, 2537,  2850, "245756_H2_Cut1_c009_116115270_BAR_10to40_20240316_PM_01_epo_P3_correctionblend.png"),
]


def parse_args():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--dir", default="/mnt/c/projects/trec_biobank/plots/poster_trec_symposium",
                   help="folder with the PNGs; outputs are written here")
    p.add_argument("--out", default="figure_diversity_scripted", help="file name stem of the outputs")
    p.add_argument("--dpi", type=int, default=600, help="resolution of the outputs (at poster size)")
    p.add_argument("--mm_per_um", type=float, default=MM_PER_UM, help="figure scale (mm on the poster per um)")
    return p.parse_args()


def window(anchor, size, extent):
    """[start, end) of a window of the given size ending at anchor, shifted inside [0, extent) if possible."""
    end = anchor
    start = end - size
    if start < 0:
        start, end = 0, size
    if end > extent:
        end = extent
        start = end - size   # negative if the image is too small -> padded
    return start, end


def main():
    args = parse_args()
    px_per_mm = args.dpi / 25.4
    src_mm_per_px = args.mm_per_um * PNG_UM_PER_PX
    width_mm = max(x + w for _, x, _, w, _, _, _, _ in PANELS)
    height_mm = max(y + h for _, _, y, _, h, _, _, _ in PANELS)
    canvas = Image.new("RGB", (round(width_mm * px_per_mm), round(height_mm * px_per_mm)), "white")
    draw = ImageDraw.Draw(canvas)
    try:
        letter_font = ImageFont.truetype(FONT_BOLD, round(LETTER_PT / 72 * args.dpi))
    except OSError:
        letter_font = ImageFont.load_default()

    for letter, x, y, w, h, anchor_r, anchor_b, src in PANELS:
        path = src if os.path.isabs(src) else os.path.join(args.dir, src)
        with Image.open(path) as im:
            if im.mode != "RGBA":
                im = im.convert("RGBA")
            win_w, win_h = round(w / src_mm_per_px), round(h / src_mm_per_px)
            l, r = window(anchor_r, win_w, im.width)
            t, b = window(anchor_b, win_h, im.height)
            if l < 0 or t < 0:
                print(f"{letter}: image smaller than the box at this scale, padded white")
            crop = im.crop((l, t, r, b))   # outside the image: transparent
        tile = Image.new("RGBA", crop.size, (255, 255, 255, 255))
        tile.alpha_composite(crop)
        box_px = (round(x * px_per_mm), round(y * px_per_mm))
        size_px = (round((x + w) * px_per_mm) - box_px[0], round((y + h) * px_per_mm) - box_px[1])
        canvas.paste(tile.convert("RGB").resize(size_px, Image.LANCZOS), box_px)
        draw.text((box_px[0] + LETTER_OFFSET_MM[0] * px_per_mm, box_px[1] + LETTER_OFFSET_MM[1] * px_per_mm),
                  letter, fill="black", font=letter_font)
        print(f"{letter}: {os.path.basename(src)[:60]}  window {r - l} x {b - t} px", flush=True)

    out = os.path.join(args.dir, args.out)
    canvas.save(out + ".png", dpi=(args.dpi, args.dpi))
    canvas.save(out + ".pdf", resolution=args.dpi)
    bar_mm = 5 * args.mm_per_um
    print(f"{out}.png / .pdf: {width_mm:.0f} x {height_mm:.0f} mm, {canvas.width} x {canvas.height} px at {args.dpi} dpi; "
          f"scale {args.mm_per_um} mm per um (5 um bar = {bar_mm:.1f} mm)")


if __name__ == "__main__":
    main()
