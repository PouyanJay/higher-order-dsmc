"""Scenes for light.c, and where their things stand in the picture.

A scene is made of balls, round bars, sheets and surfaces, in any unit of
length, with z up. `Camera` looks at it, and tells at which place of the
picture a place of the scene is, so that a figure can set its words and
its lines there as type and not as paint. A picture that was made once is
kept in .cache under a name made of the whole scene.
"""

import hashlib
import os
import struct
import subprocess

import numpy as np
from matplotlib.colors import to_rgb

HERE = os.path.dirname(os.path.abspath(__file__))
CACHE = os.path.join(HERE, ".cache")
# A quick look while a figure is being made: LOOK=0.25 makes every picture
# a quarter as fine.
LOOK = float(os.environ.get("LOOK", "1"))


def program():
    source, made = os.path.join(HERE, "light.c"), os.path.join(CACHE, "light")
    if os.path.exists(made) and os.path.getmtime(made) > os.path.getmtime(source):
        return made
    os.makedirs(CACHE, exist_ok=True)
    base = ["clang", "-O3", "-ffast-math", "-std=c11", source, "-o", made, "-lm", "-lpthread"]
    kits = "/Library/Developer/CommandLineTools/SDKs"
    tries = [base] + [base + ["-isysroot", os.path.join(kits, k)] for k in sorted(os.listdir(kits) if os.path.isdir(kits) else [], reverse=True)]
    for command in tries:
        done = subprocess.run(command, capture_output=True, text=True)
        if done.returncode == 0:
            return made
    raise SystemExit(done.stderr)


def linear(colour):
    c = np.asarray(to_rgb(colour) if isinstance(colour, (str, tuple)) else colour, float)
    return np.where(c <= 0.04045, c / 12.92, ((c + 0.055) / 1.055) ** 2.4)


def seen(c):
    c = np.clip(c, 0.0, 1.0)
    return np.where(c <= 0.0031308, 12.92 * c, 1.055 * c ** (1 / 2.4) - 0.055)


def unit(a):
    a = np.asarray(a, float)
    return a / np.linalg.norm(a)


class Camera:
    """Looks at `at` from the bearing `turn` and the height `rise` (both in
    degrees), and shows `high` of the scene from top to bottom. With `lens`
    (degrees) things farther off are smaller, and without it they are not."""

    def __init__(self, at, turn, rise, high, shape, lens=None):
        self.at, self.high, self.shape = np.asarray(at, float), high, shape
        t, r = np.radians(turn), np.radians(rise)
        back = np.array([np.cos(r) * np.cos(t), np.cos(r) * np.sin(t), np.sin(r)])
        self.ahead = -back
        self.right = unit(np.cross(self.ahead, (0, 0, 1))) if rise < 89.9 else np.array([-np.sin(t), np.cos(t), 0.0])
        self.up = np.cross(self.right, self.ahead)
        self.flat = lens is None
        self.half = 0.5 * high if self.flat else np.tan(0.5 * np.radians(lens))
        away = 60.0 * high if self.flat else 0.5 * high / self.half
        self.eye = self.at + back * away

    def see(self, places):
        """Places of the scene as places of the picture, across from 0 to
        its breadth over its height and up from 0 to 1."""
        p = np.atleast_2d(np.asarray(places, float)) - self.eye
        x, y, z = p @ self.right, p @ self.up, p @ self.ahead
        if not self.flat:
            x, y = x / z, y / z
        broad = self.shape[0] / self.shape[1]
        out = np.column_stack([0.5 * broad + 0.5 * x / self.half, 0.5 + 0.5 * y / self.half])
        return out[0] if np.ndim(places) == 1 else out


def fitted(places, turn, rise, shape, lens=None, room=(0.04, 0.04, 0.04, 0.04)):
    """The camera that has all the places in its picture, with `room` left
    at the left, the right, the foot and the head of it (as shares)."""
    places = np.atleast_2d(np.asarray(places, float))
    at, high = 0.5 * (places.min(axis=0) + places.max(axis=0)), np.ptp(places, axis=0).max()
    broad = shape[0] / shape[1]
    left, right, foot, head = room
    for _ in range(60):
        camera = Camera(at, turn, rise, high, shape, lens)
        p = camera.see(places)
        low, over = p.min(axis=0), p.max(axis=0)
        size = max((over[0] - low[0]) / (broad * (1 - left - right)), (over[1] - low[1]) / (1 - foot - head))
        want = np.array([broad * 0.5 * (1 + left - right), 0.5 * (1 + foot - head)])
        move = 0.5 * (low + over) - want
        at = at + high * (camera.right * move[0] + camera.up * move[1])
        high *= size
    return Camera(at, turn, rise, high, shape, lens)


class Scene:
    def __init__(self):
        self.balls, self.bars, self.tris, self.stuffs, self.pictures = [], [], [], [], []

    def stuff(self, shine=0.04, rough=0.12, clear=0.0, glow=0.0, picture=None, smooth=True, shadow=1.0):
        which = -1
        if picture is not None:
            p = np.asarray(picture)
            p = (np.clip(p[..., :3], 0, 1) * 255 + 0.5).astype(np.uint8) if p.dtype != np.uint8 else p[..., :3]
            self.pictures.append(np.ascontiguousarray(p))
            which = len(self.pictures) - 1
        self.stuffs.append(struct.pack("<4f4i", shine, rough, clear, glow, which, int(smooth), int(round(100 * shadow)), 0))
        return len(self.stuffs) - 1

    def ball(self, at, size, colour, stuff):
        self.balls.append(np.concatenate([at, [size], linear(colour)]).astype("<f4").tobytes() + struct.pack("<i", stuff))

    def bar(self, a, b, size, colour, stuff, other=None, end=None):
        self.bars.append(np.concatenate([a, [size], b, [size if end is None else end], linear(colour), linear(colour if other is None else other)]).astype("<f4").tobytes() + struct.pack("<i", stuff))

    def line(self, places, size, colour, stuff, colours=None):
        """A round bar along a line of places."""
        for k in range(len(places) - 1):
            a, b = (colour, None) if colours is None else (colours[k], colours[k + 1])
            self.bar(places[k], places[k + 1], size, a, stuff, b)

    def arrow(self, a, b, size, colour, stuff, head=3.0, long=7.0):
        a, b = np.asarray(a, float), np.asarray(b, float)
        neck = b - unit(b - a) * size * long
        self.bar(a, neck, size, colour, stuff)
        self.cone(neck, b, size * head, colour, stuff)

    def cone(self, a, b, size, colour, stuff, many=40):
        a, b = np.asarray(a, float), np.asarray(b, float)
        d = unit(b - a)
        e = unit(np.cross(d, (0, 0, 1) if abs(d[2]) < 0.9 else (1, 0, 0)))
        f = np.cross(d, e)
        t = np.linspace(0, 2 * np.pi, many + 1)
        ring = a + size * (np.cos(t)[:, None] * e + np.sin(t)[:, None] * f)
        for k in range(many):
            n = [unit(np.cos(s) * e + np.sin(s) * f + 0.3 * d) for s in (t[k], t[k + 1])]
            self.tri((ring[k], ring[k + 1], b), colour, stuff, normals=(n[0], n[1], unit(n[0] + n[1])))
            self.tri((ring[k + 1], ring[k], a), colour, stuff)

    def tri(self, places, colour, stuff, normals=None, uv=((0, 0), (1, 0), (0, 1)), colours=None):
        p = np.asarray(places, float)
        if normals is None:
            normals = np.repeat([np.cross(p[1] - p[0], p[2] - p[0])], 3, axis=0)
            normals = normals / max(np.linalg.norm(normals[0]), 1e-20)
        c = np.array([linear(colour)] * 3) if colours is None else np.array([linear(x) for x in colours])
        self.tris.append(np.concatenate([p.ravel(), np.asarray(normals, float).ravel(), np.asarray(uv, float).ravel(), c.ravel()]).astype("<f4").tobytes() + struct.pack("<i", stuff))

    def sheet(self, corner, u, w, colour, stuff):
        """A flat piece with four corners. Its picture, if it has one, has
        its foot along u."""
        a, u, w = (np.asarray(x, float) for x in (corner, u, w))
        self.tri((a, a + u, a + u + w), colour, stuff, uv=((0, 0), (1, 0), (1, 1)))
        self.tri((a, a + u + w, a + w), colour, stuff, uv=((0, 0), (1, 1), (0, 1)))

    def box(self, low, high, colour, stuff):
        (a, b, c), (d, e, f) = low, high
        x, y, z = (d - a, 0, 0), (0, e - b, 0), (0, 0, f - c)
        for corner, u, w in (((a, b, f), x, y), ((a, b, c), y, x), ((a, b, c), x, z), ((d, b, c), y, z), ((d, e, c), (a - d, 0, 0), z), ((a, e, c), (0, b - e, 0), z)):
            self.sheet(corner, u, w, colour, stuff)

    def surface(self, x, y, z, stuff, colour="#ffffff", uv=None, turned=False):
        """A smooth surface through the places of three arrays of one
        shape. Its picture runs along the second axis across, and along
        the first up, unless `uv` says otherwise."""
        p = np.stack([np.broadcast_to(a, np.shape(z)) for a in (x, y, z)], axis=-1).astype(float)
        du, dv = np.gradient(p, axis=1), np.gradient(p, axis=0)
        n = np.cross(du, dv)
        n /= np.maximum(np.linalg.norm(n, axis=-1, keepdims=True), 1e-20)
        rows, cols = p.shape[:2]
        if uv is None:
            uv = np.stack(np.meshgrid(np.linspace(0, 1, cols), np.linspace(0, 1, rows)), axis=-1)
        a, b, c, d = (slice(None, -1), slice(None, -1)), (slice(None, -1), slice(1, None)), (slice(1, None), slice(1, None)), (slice(1, None), slice(None, -1))
        col = np.asarray(linear(colour), "<f4")
        for corners in ((a, b, c), (a, c, d)):
            blocks = [np.concatenate([f[s].reshape(-1, f.shape[-1]) for s in corners], axis=1) for f in (p, n, uv)]
            many = len(blocks[0])
            whole = np.concatenate(blocks + [np.tile(col, (many, 3))], axis=1).astype("<f4")
            out = np.empty((many, 34), "<f4")
            out[:, :33] = whole
            out[:, 33] = np.frombuffer(struct.pack("<i", stuff), "<f4")[0]
            self.tris.append(out.tobytes())

    def drawn(self, camera, samples=400, level=None, lamp=(-0.45, -0.75, 1.5), spread=0.16, lamp_share=0.52, shade=0.8, blue=0.35, bounces=6, opaque=True):
        """The picture, as an array of red, green and blue on white paper
        (or, if not `opaque`, with how much of the paper it hides). `level`
        is the height of the paper that the things stand on."""
        wide, high = (max(8, int(round(s * LOOK))) for s in camera.shape)
        lamp = unit(lamp)
        count = [sum(len(x) for x in some) // size for some, size in ((self.balls, 32), (self.bars, 60), (self.tris, 136))]
        head = struct.pack("<12i", wide, high, samples, bounces, *count, len(self.stuffs), len(self.pictures), int(camera.flat), int(level is not None), 0)
        head += struct.pack("<22f", *camera.eye, *camera.right, *camera.up, *camera.ahead, camera.half, level or 0.0, *lamp, spread, lamp_share, shade, blue, 0.0)
        parts = [head] + self.stuffs + self.balls + self.bars + self.tris
        for p in self.pictures:
            parts += [struct.pack("<2i", p.shape[1], p.shape[0]), p.tobytes()]
        whole = b"".join(parts)
        made = program()
        with open(os.path.join(HERE, "light.c"), "rb") as f:
            name = hashlib.sha1(whole + f.read()).hexdigest()[:20]
        kept = os.path.join(CACHE, name + ".npy")
        if not os.path.exists(kept):
            scene, out = os.path.join(CACHE, name + ".scene"), os.path.join(CACHE, name + ".out")
            with open(scene, "wb") as f:
                f.write(whole)
            subprocess.run([made, scene, out], check=True)
            np.save(kept, np.fromfile(out, "<f4").reshape(high, wide, 4).astype(np.float16))
            os.remove(scene)
            os.remove(out)
        picture = np.load(kept).astype(float)
        if opaque:
            return seen(picture[..., :3] + (1.0 - picture[..., 3:4]))
        a = np.clip(picture[..., 3:4], 0, 1)
        return np.concatenate([seen(np.where(a > 1e-3, picture[..., :3] / np.maximum(a, 1e-3), 0)), a], axis=-1)


def on_the_page(picture):
    """The picture with its ground as white as the page: what is nearly
    white becomes white, and a shadow that goes on over the side of the
    picture fades before it."""
    p = np.clip(np.asarray(picture, float), 0.0, 1.0).copy()
    least = p[..., :3].min(axis=-1, keepdims=True)
    share = np.clip((least - 0.955) / 0.030, 0.0, 1.0)
    h, w = p.shape[:2]
    side = np.minimum.outer(np.minimum(np.arange(h), np.arange(h)[::-1]), np.full(w, 10**9))
    side = np.minimum(side, np.minimum(np.arange(w), np.arange(w)[::-1])[None, :]) / (0.035 * h)
    # Only what is grey fades at the side: the ground, not what stands on it.
    grey = np.clip(1.0 - np.ptp(p[..., :3], axis=-1) / 0.035, 0.0, 1.0)
    fade = ((1.0 - np.clip(side, 0.0, 1.0)) * grey)[..., None]
    share = np.maximum(share * share * (3.0 - 2.0 * share), fade)
    p[..., :3] += (1.0 - p[..., :3]) * share
    return p


def show(axis, picture, camera, **more):
    """Sets a picture into an axis whose unit is the height of the picture,
    and returns what turns a place of the scene into a place of the axis."""
    broad = camera.shape[0] / camera.shape[1]
    more.setdefault("zorder", 1)
    axis.imshow(on_the_page(picture), extent=(0, broad, 0, 1), interpolation="lanczos" if LOOK >= 1 else "bilinear", **more)
    axis.set_xlim(0, broad)
    axis.set_ylim(0, 1)
    axis.set_aspect("equal")
    axis.axis("off")
    return camera.see
