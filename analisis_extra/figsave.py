"""FASE 3 (15-dic), project 03 - common figure export: PDF (vector, text as text), TIFF 600 dpi RGB without alpha (LZW, white
background) and PNG 300 dpi for the Word file. Reports the final width in mm (journal maximum 190 mm)."""
import io
from PIL import Image
import matplotlib
matplotlib.rcParams["pdf.fonttype"] = 42


def save(fig, out_dir, name, dpi_tif=600):
    kw = dict(bbox_inches="tight", pad_inches=0.02, facecolor="white")
    fig.savefig(out_dir / f"{name}.pdf", **kw)
    buf = io.BytesIO(); fig.savefig(buf, format="png", dpi=dpi_tif, **kw); buf.seek(0)
    im = Image.open(buf).convert("RGB")
    im.save(out_dir / f"{name}.tif", compression="tiff_lzw", dpi=(dpi_tif, dpi_tif))
    w_mm = im.size[0] / dpi_tif * 25.4; h_mm = im.size[1] / dpi_tif * 25.4
    im.resize((round(im.size[0] * 300 / dpi_tif), round(im.size[1] * 300 / dpi_tif)), Image.LANCZOS).save(
        out_dir / f"{name}.png", dpi=(300, 300))
    print(f"{name}: {w_mm:.1f} x {h_mm:.1f} mm")
    return w_mm, h_mm
