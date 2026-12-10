#!/usr/bin/env python3
"""Convert the solver's .ppm heatmaps to .png (and optionally an animation).

    python3 tools/ppm2png.py out/*.ppm
    python3 tools/ppm2png.py --gif out/frames/*.ppm

Falls back to ImageMagick / ffmpeg if Pillow is not installed.
"""
import sys, os, glob, subprocess, shutil

def main():
    args = sys.argv[1:]
    make_gif = "--gif" in args
    files = sorted(f for a in args if a != "--gif" for f in glob.glob(a))
    if not files:
        sys.exit("usage: ppm2png.py [--gif] FILE.ppm ...")
    try:
        from PIL import Image
    except ImportError:
        Image = None

    pngs = []
    for f in files:
        out = os.path.splitext(f)[0] + ".png"
        if Image:
            Image.open(f).save(out)
        elif shutil.which("convert"):
            subprocess.run(["convert", f, out], check=True)
        else:
            sys.exit("need Pillow (pip install pillow) or ImageMagick")
        pngs.append(out)
        print(out)

    if make_gif and pngs:
        gif = os.path.join(os.path.dirname(pngs[0]) or ".", "diffusion.gif")
        if Image:
            frames = [Image.open(p) for p in pngs]
            frames[0].save(gif, save_all=True, append_images=frames[1:],
                           duration=60, loop=0)
        elif shutil.which("convert"):
            subprocess.run(["convert", "-delay", "6", "-loop", "0"] + pngs + [gif], check=True)
        print("animation:", gif)

if __name__ == "__main__":
    main()
