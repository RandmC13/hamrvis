"""The pixel mesh of a granular (MARS/LLB) run.

MARS is not atomistic: its magnetic unit is a whole cell (grain) with a uniform spin, and the run
records no in-plane discretisation finer than that. VAMPIRE analyses sit at the atom scale because
VAMPIRE's own output is an atom grid; a granular run has no such resolution, so the analysis has to
provide it. The resolution a readback-style analysis needs is the one readback simulations use: the
media discretised into pixels, a pixel's magnetisation the weighted mean of what its area covers.
This module rasterises the run's exact cell polygons onto a fine square pixel grid.

- a pixel's magnetisation is the area-weighted mean of the cells it overlaps; the pixel holds
  (num, den) with num = sum of (overlap/pitch^2) * m_z over its cells and den the same weights without
  m_z, so the magnetisation is num/den and den is the pixel's magnetic-coverage fraction (the part of
  the pixel no cell covers carries no spin and simply contributes nothing).
- the overlap area is the exact polygon/square intersection (Sutherland-Hodgman clipping), not a
  sampling estimate.
- the grid pitch is the analysis resolution: of the order of VAMPIRE's native atom pixels (typically
  < 1 nm), default 0.5 nm, overridable at reduce time (the reduce --pixel option).
- track membership is by area: a cell belongs to the track whose band, |y - centre| <= TW/2, holds the
  majority of the cell's area (band_fractions, exact polygon/strip intersection). VAMPIRE's
  centre-based on-track test is untouched.

All coordinates are the film frame, nm.
"""
import numpy as np

_EPS = 1e-9           # nm, coordinates
_EPS_CROSS = 1e-6     # nm^2, cross products (convexity, point-in-polygon)


def _shoelace(points):
    """Signed area of a vertex list (degenerate if fewer than 3 vertices)."""
    n = len(points)
    if n < 3:
        return 0.0
    a = 0.0
    for i in range(n):
        x1, y1 = points[i]
        x2, y2 = points[(i + 1) % n]
        a += x1 * y2 - x2 * y1
    return a / 2.0


def _clip_square(poly, xmin, xmax, ymin, ymax):
    """Sutherland-Hodgman clip of the simple polygon `poly` to the square [xmin, xmax] x [ymin, ymax]."""
    out = list(poly)
    for axis, c, keep_hi in ((0, xmin, False), (0, xmax, True), (1, ymin, False), (1, ymax, True)):
        if not out:
            return out
        nxt = []
        n = len(out)
        for i in range(n):
            a, b = out[i], out[(i + 1) % n]
            a_in = a[axis] <= c + _EPS if keep_hi else a[axis] >= c - _EPS
            b_in = b[axis] <= c + _EPS if keep_hi else b[axis] >= c - _EPS
            if a_in:
                nxt.append(a)
            if a_in != b_in:
                t = (c - a[axis]) / (b[axis] - a[axis])
                nxt.append((a[0] + t * (b[0] - a[0]), a[1] + t * (b[1] - a[1])))
        out = nxt
    return out


def _winding(poly):
    """True if the polygon counter-clockwise (the interior left of every edge), False clockwise, None
    when all its edges are collinear (area 0)."""
    n = len(poly)
    for i in range(n):
        ax, ay = poly[i]
        bx, by = poly[(i + 1) % n]
        cx, cy = poly[(i + 2) % n]
        c = (bx - ax) * (cy - by) - (by - ay) * (cx - bx)
        if abs(c) >= _EPS_CROSS:
            return c > 0
    return None


def _convex(poly):
    ccw = _winding(poly)
    if ccw is None:
        return False
    n = len(poly)
    for i in range(n):
        ax, ay = poly[i]
        bx, by = poly[(i + 1) % n]
        cx, cy = poly[(i + 2) % n]
        c = (bx - ax) * (cy - by) - (by - ay) * (cx - bx)
        if c > _EPS_CROSS and not ccw or c < -_EPS_CROSS and ccw:
            return False
    return True


def _in_convex(poly, pts):
    """One boolean per (n,2) point: inside the (convex, non-zero-area) polygon, the boundary included."""
    ccw = _winding(poly)                    # _convex was checked by the caller; None would be a bug
    out = None
    for i in range(len(poly)):
        a, b = poly[i], poly[(i + 1) % len(poly)]
        cross = (b[0] - a[0]) * (pts[:, 1] - a[1]) - (b[1] - a[1]) * (pts[:, 0] - a[0])
        inside = cross >= -_EPS_CROSS if ccw else cross <= _EPS_CROSS
        out = inside if out is None else out & inside
    return out


def rasterize(polys, pitch, margin_px=1):
    """Rasterise the cells' polygons onto a square pixel grid of side `pitch`:

    polys: one (V, 2) array of film coordinates per cell (the bundle's grains.outline, grain order).
    The grid covers the cells' bounding box grown by margin_px pixels. Returns the geometry and, per
    (pixel, cell) overlap, the fraction of the pixel's area the cell covers (weight, in (0, 1]):

        x0, y0    grid corners; pixel (i, j) is [x0 + i p, x0 + (i + 1) p) x [y0 + j p, y0 + (j + 1) p)
        nx, ny    grid size
        pixel, cell, weight: one row per overlap; weight 1.0 = the pixel square lies wholly in the cell.
    """
    p = float(pitch)
    pts = np.concatenate([np.asarray(v, np.float64) for v in polys])
    x0 = float(pts[:, 0].min()) - margin_px * p
    y0 = float(pts[:, 1].min()) - margin_px * p
    nx = int(np.ceil((float(pts[:, 0].max()) - x0) / p)) + 1
    ny = int(np.ceil((float(pts[:, 1].max()) - y0) / p)) + 1

    pixel, cell, weight = [], [], []
    for ci, poly_pts in enumerate(polys):
        poly = [(float(a), float(b)) for a, b in poly_pts]
        if _winding(poly) is None or not _convex(poly):
            convex = False
        else:
            convex = True
        xs = np.asarray(poly, float)[:, 0]
        ys = np.asarray(poly, float)[:, 1]
        px = max(0, int(np.floor((xs.min() - x0) / p)) - 1)
        py = max(0, int(np.floor((ys.min() - y0) / p)) - 1)
        qx = min(nx - 1, int(np.ceil((xs.max() - x0) / p)) + 1)
        qy = min(ny - 1, int(np.ceil((ys.max() - y0) / p)) + 1)
        if px > qx or py > qy:
            continue
        w, h = qx - px + 1, qy - py + 1
        # one weight per pixel in the cell's window: 1.0 where the pixel square lies wholly in the
        # cell (a square is the convex hull of its corners; a convex cell containing all four corners
        # contains the square), else the exact clipped fraction
        wgt = np.zeros(w * h)
        if convex:
            gi, gj = np.meshgrid(np.arange(px, qx + 1), np.arange(py, qy + 1))
            cx0, cy0 = x0 + gi.ravel() * p, y0 + gj.ravel() * p
            corners = np.stack((cx0, cy0, cx0 + p, cy0, cx0 + p, cy0 + p, cx0, cy0 + p), axis=1) \
                .reshape(-1, 4, 2)    # one row (4 corners, 2 coords) per pixel
            inside = True
            for c in range(4):
                inside &= _in_convex(poly, corners[:, c, :])
            wgt[inside] = 1.0
            exact = np.where(~inside)[0]
        else:
            exact = np.arange(w * h)
        for k in exact:
            i = px + int(k) % w
            j = py + int(k) // w
            a = abs(_shoelace(_clip_square(poly, x0 + i * p, x0 + (i + 1) * p, y0 + j * p, y0 + (j + 1) * p)))
            if a > 0:
                wgt[k] = min(a / (p * p), 1.0)
        for k in np.nonzero(wgt)[0]:
            i = px + int(k) % w
            j = py + int(k) // w
            pixel.append(j * nx + i)
            cell.append(ci)
            weight.append(float(wgt[k]))
    if not pixel:
        raise SystemExit(f"the pixel mesh is empty: the cells' polygons do not resolve onto the {p:g} nm grid")
    return dict(x0=x0, y0=y0, nx=nx, ny=ny,
                pixel=np.asarray(pixel, np.int64), cell=np.asarray(cell, np.int64),
                weight=np.asarray(weight, np.float64))


def band_fractions(polys, bands):
    """For each cell, the fraction of its area inside each y band (exact polygon/strip intersection).

    bands: one (centre, width) per band in nm; the band is centre - width/2 <= y < centre + width/2.
    Adjacent bands (centres TW apart, width TW) tile the plane in y, so a cell straddling a boundary
    has its area split exactly. Returns (n_cells, n_bands) float64."""
    out = np.zeros((len(polys), len(bands)), float)
    for ci, poly_pts in enumerate(polys):
        poly = [(float(a), float(b)) for a, b in poly_pts]
        area = abs(_shoelace(poly))
        if area <= 0:
            continue
        for bi, (centre, width) in enumerate(bands):
            inside = _clip_square(poly, -np.inf, np.inf, centre - width / 2, centre + width / 2)
            out[ci, bi] = abs(_shoelace(inside)) / area
    return out


def pixel_array(polys, values, pitch, margin_px=1):
    """Rasterize, weight and accumulate `values` (one number per cell, the cells' order).

    Returns (arr, rast): the (ny, nx, 2) float32 array with [num, den] per pixel (num = sum of
    weight * value, den = sum of weight; a pixel no cell covers has den = 0, i.e. its magnetisation
    is undefined, not zero) and the `rasterize` result describing the grid it lies on."""
    r = rasterize(polys, pitch, margin_px)
    ny, nx = r["ny"], r["nx"]
    v = np.asarray(values, np.float64)
    w, ci = r["weight"], r["cell"]
    pj, pi = r["pixel"] // nx, r["pixel"] % nx
    num, den = np.zeros((ny, nx), np.float64), np.zeros((ny, nx), np.float64)
    np.add.at(num, (pj, pi), w * v[ci])
    np.add.at(den, (pj, pi), w)
    acc = np.empty((ny, nx, 2), np.float32)
    acc[..., 0], acc[..., 1] = num.astype(np.float32), den.astype(np.float32)
    return acc, r
