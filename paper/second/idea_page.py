"""The idea of the method for the readme: ../docs/idea-light.png and
../docs/idea-dark.png.

    uv run python second/idea_page.py

The drawing of figures-2/idea.pdf with no paper under it, so that it
stands on a page of any colour. The scene is that of `idea`. The letters
are dark for a light page and light for a dark one.
"""

import io
import os

import numpy as np
from PIL import Image

import idea
from light import HERE, seen
from look import FULL, INK, SOFT, plt

OUT = os.path.join(HERE, "..", "..", "docs")
WIDE = 1800  # points of the picture across: twice what the readme shows
LETTERS = {"light": (INK, SOFT), "dark": ("#eceef6", "#a9abc4")}
# The colour that light.c gives a shadow on the paper, at its blue of 0.35.
SHADOW = seen(np.array([0.065, 0.065, 0.2225]))


def stacks(camera, s, wide, high, dark):
    """The stacks alone, with how much of the page each point hides. As
    `on_the_page` has it for white paper: what hides next to nothing hides
    nothing, and a shadow that goes on over the side of the picture fades
    before it. On a dark page a shadow is black, since its blue would
    glow there."""
    p = s.drawn(camera, samples=idea.SAMPLES, level=idea.LEVEL, shade=idea.SHADE, opaque=False)
    h, w = p.shape[:2]
    faint = np.clip((0.045 - 0.935 * p[..., 3]) / 0.030, 0.0, 1.0)
    p[..., 3] *= 1.0 - faint * faint * (3.0 - 2.0 * faint)
    side = np.minimum(np.minimum(np.arange(h), np.arange(h)[::-1])[:, None], np.minimum(np.arange(w), np.arange(w)[::-1])[None, :]) / (0.035 * h)
    shadow = np.clip(1.0 - np.abs(p[..., :3] - SHADOW).max(axis=-1) / 0.12, 0.0, 1.0) * (p[..., 3] < 0.999)
    p[..., 3] *= 1.0 - shadow * (1.0 - np.clip(side, 0.0, 1.0))
    if dark:
        p[..., :3] *= 1.0 - shadow[..., None]
    whole = Image.fromarray((np.clip(p, 0.0, 1.0) * 255 + 0.5).astype(np.uint8), "RGBA")
    # Made smaller with the colours weighed by what they hide, so that no
    # edge takes the colour of the nothing beside it.
    return whole.convert("RGBa").resize((wide, high), Image.LANCZOS).convert("RGBA")


def letters(camera, schemes, moves, ink, soft):
    """The names and the turns alone, on nothing."""
    figure = plt.figure(figsize=(FULL, FULL * idea.HIGH_SEEN / idea.WIDE_SEEN))
    axis = figure.add_axes([0, 0, 1, 1])
    broad = camera.shape[0] / camera.shape[1]
    axis.set_xlim(0, broad)
    axis.set_ylim(0, 1)
    axis.axis("off")
    idea.written(axis, camera.see, schemes, moves, ink, soft)
    kept = io.BytesIO()
    figure.savefig(kept, format="png", dpi=WIDE / FULL, transparent=True)
    plt.close(figure)
    return Image.open(kept).convert("RGBA")


def main():
    s, camera, schemes, moves = idea.scene()
    os.makedirs(OUT, exist_ok=True)
    for page, (ink, soft) in LETTERS.items():
        over = letters(camera, schemes, moves, ink, soft)
        picture = Image.alpha_composite(stacks(camera, s, *over.size, page == "dark"), over)
        picture.save(os.path.join(OUT, "idea-%s.png" % page), optimize=True)
        print("docs/idea-%s.png" % page, picture.size)


if __name__ == "__main__":
    main()
