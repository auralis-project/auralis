"""Read the CR1 mean curves from the two panels of each published JPEG."""
from hashlib import sha256
from pathlib import Path

import numpy as np
from scipy.ndimage import map_coordinates

FREQ = [63, 80, 100, 125, 160, 200, 250, 315, 400, 500, 630, 800,
        1000, 1250, 1600, 2000, 2500, 3150, 4000]

# The axis calibration only applies to the original uncropped JPEGs.
HASHES = {
    4: "e1f27fa8eb6acb026af365477444e855cd6c864ca6a0bca96864b1275d28f774",
    5: "85e1cc8d8ae0893375b6fdf9f207e2d627317d8b245eb96ab9711e6b0570ffa8",
    6: "deb89fb3899a6ccf241af8641815d93f7a92bfbf65c7248ecf31e5872870c539",
    7: "9e9d864ab8d56ec3fb5641c1f84b529f9f43dc6bc6432519c3aec62dbf114219",
}

# Tick centres in pixels and vertical scales of figures 4 through 7.
PANELS = {
    "EDT": ((1231, 589), (43.5, 502.5), ((160, 561.5, 0, 10), (702, 1105, 0, 10))),
    "T30": ((1271, 606), (45, 516.5), ((165.5, 580, 0, 10), (725, 1141, 0, 10))),
    "Ts": ((1280, 612), (45, 522), ((166.5, 585, 0, 700), (730.5, 1149, 0, 300))),
    "C80": ((1326, 634), (47, 541), ((172, 606, -10, 4), (757, 1190.5, -5, 20))),
}


def circle_centres(blue, xs, ys):
    """Match the blue open markers, downweighting straight line segments."""
    angles = np.arange(48) * np.pi / 24
    radii = [3., 5.9, 9.]
    centres = []
    for x in xs:
        scores = []
        for r in radii:
            px = np.broadcast_to(x + r * np.cos(angles), (len(ys), len(angles)))
            py = ys[:, None] + r * np.sin(angles)
            scores.append(map_coordinates(blue, [py, px], order=1).mean(axis=1))
        score = scores[1] - .5 * (scores[0] + scores[2])
        centres.append(ys[score.argmax()])
    return np.array(centres)


def line_centres(red, xs, ys):
    """Find the connected red polyline on the fixed log frequency grid."""
    # Dynamic programming keeps adjacent segments connected through colour overlaps.
    def path(candidates):
        history = []
        best = np.zeros(len(candidates[0]))
        for i, (x0, x1) in enumerate(zip(xs[:-1], xs[1:])):
            u, v = candidates[i], candidates[i+1]
            score = np.zeros((len(u), len(v)))
            for x in np.arange(np.ceil(x0), x1, dtype=int):
                t = (x - x0) / (x1 - x0)
                y = (1-t) * u[:, None] + t * v[None, :]
                score += np.interp(y, np.arange(len(red)), red[:, x])
            score += best[:, None]
            history.append(score.argmax(axis=0))
            best = score.max(axis=0)
        idx = [best.argmax()]
        for previous in reversed(history):
            idx.append(previous[idx[-1]])
        return np.array([a[i] for a, i in zip(candidates, reversed(idx))])

    coarse = path([ys[::4]] * len(xs))
    return path([y + np.arange(-3, 3.1, .25) for y in coarse])


def read(folder):
    """Return BRAS and Treble means, plus one vertical pixel in parameter units."""
    from PIL import Image

    for number, (key, (size, (top, bottom), panels)) in enumerate(PANELS.items(), 4):
        path = Path(folder) / f"fig{number}.jpg"
        if sha256(path.read_bytes()).hexdigest() != HASHES[number]:
            raise ValueError(f"Check axis calibration against the new figure {number}")
        with Image.open(path) as image:
            if image.size != size:
                raise ValueError(f"Unexpected image size in figure {number}")
            r, g, b = np.asarray(image.convert("RGB"), float).transpose(2, 0, 1)
        for source, (left, right, low, high) in enumerate(panels, 1):
            xs = np.linspace(left, right, len(FREQ))
            ys = np.arange(top, bottom, .5)
            red = np.maximum(0, r - np.maximum(g, b))
            blue = np.maximum(0, b - np.maximum(g, r))
            if key != "C80":
                for channel in (red, blue):
                    channel[:int(top+115), int(left+.29*(right-left)):int(right)] = 0
            scale = (high - low) / (bottom - top)
            a = circle_centres(blue, xs, ys)
            t = line_centres(red, xs, ys)
            yield key, source, low + (bottom-a)*scale, low + (bottom-t)*scale, scale
