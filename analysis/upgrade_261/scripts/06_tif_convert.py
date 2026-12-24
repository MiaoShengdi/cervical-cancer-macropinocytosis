# 06_tif_convert.py  Convert 300-dpi PNG figures to submission-ready TIFF (white background, <=10 MB)
import os, glob
from PIL import Image
Image.MAX_IMAGE_PIXELS = None
root = r"E:/宫颈癌巨胞饮(Macropinocytosis)探究/多组学整合_巨胞饮/upgrade_261"
out_root = os.path.join(root, "06_integration", "figures_tif")
os.makedirs(out_root, exist_ok=True)

def convert(src, dst, target_w=2362):
    im = Image.open(src).convert("RGBA")
    bg = Image.new("RGB", im.size, (255, 255, 255))
    bg.paste(im, mask=im.split()[-1])
    w = min(target_w, im.size[0])
    h = round(im.size[1] * w / im.size[0])
    im2 = bg.resize((w, h), Image.LANCZOS)
    for comp, width in [("tiff_lzw", target_w), ("tiff_deflate", target_w), ("tiff_deflate", 2008)]:
        if width != w:
            im2 = bg.resize((width, round(im.size[1] * width / im.size[0])), Image.LANCZOS)
        im2.save(dst, format="TIFF", dpi=(300, 300), compression=comp)
        if os.path.getsize(dst) <= 10 * 1024 * 1024:
            return os.path.getsize(dst), im2.size
    return os.path.getsize(dst), im2.size

srcs = sorted(glob.glob(os.path.join(root, "06_integration/figures/*.png")))
for s in srcs:
    name = os.path.splitext(os.path.basename(s))[0] + ".tif"
    dst = os.path.join(out_root, name)
    size, dims = convert(s, dst)
    print(f"{name}: {dims[0]}x{dims[1]} px, {size/1024/1024:.2f} MB")
# bulk reference figures keep their own folder copy
bd = os.path.join(root, "01_bulk_reference/figures_tif"); os.makedirs(bd, exist_ok=True)
for s in sorted(glob.glob(os.path.join(root, "01_bulk_reference/figures/*.png"))):
    name = os.path.splitext(os.path.basename(s))[0] + ".tif"
    dst = os.path.join(bd, name)
    size, dims = convert(s, dst)
    print(f"bulk/{name}: {dims[0]}x{dims[1]} px, {size/1024/1024:.2f} MB")