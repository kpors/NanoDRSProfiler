#!/usr/bin/env python3
"""Combine PNG figures into one PDF, one figure per page, in the given order.

    python pngs_to_pdf.py --out all.pdf a.png b.png ...
"""
import argparse

import matplotlib

matplotlib.use("Agg")
import matplotlib.image as mpimg
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--out", required=True)
    ap.add_argument("pngs", nargs="+")
    args = ap.parse_args()

    with PdfPages(args.out) as pdf:
        for png in args.pngs:
            img = mpimg.imread(png)
            h, w = img.shape[:2]
            fig = plt.figure(figsize=(8.27, 8.27 * h / w))  # A4 width, keep aspect ratio
            ax = fig.add_axes([0, 0, 1, 1])
            ax.imshow(img)
            ax.axis("off")
            pdf.savefig(fig, dpi=300)
            plt.close(fig)
    print(f"[pngs_to_pdf] wrote {args.out} ({len(args.pngs)} pages)")


if __name__ == "__main__":
    main()
