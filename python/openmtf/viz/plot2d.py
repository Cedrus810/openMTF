"""2D views with Matplotlib (P7-M1): line, plane, scatter and matrix maps.

Defaults follow the original's DISLIN routines (plot.f90 drawcurve/drawscatter/drawmatcolor/drawplane) and
settings (define.f90); each function returns ``(figure, params)`` where ``params`` records every display choice so
the picture can be reproduced from the same data. Matplotlib is imported lazily, with the Agg backend unless a
backend was already chosen, so the functions work without a display.
"""
from __future__ import annotations

import numpy as np

from .data import BOHR_TO_ANGSTROM, CP_TYPE_NAMES, Curve, Matrix, Molecule, PlaneField, Scatter, Topology

# Defaults of the original (graph1Dwidth/height, graph2Dwidth/height in settings.ini; README of P7-R)
LINE_SIZE_PX = (1600, 1000)
PLANE_SIZE_PX = (1500, 1200)
DPI = 200

# setcolor/clridx2RGB of plot.f90:1951-2016
ORIGINAL_COLORS = {
    1: (1.0, 0.0, 0.0), 2: (0.0, 1.0, 0.0), 3: (0.0, 0.0, 1.0), 4: (1.0, 1.0, 1.0), 5: (0.0, 0.0, 0.0),
    6: (0.65, 0.65, 0.7), 7: (0.0, 1.0, 1.0), 8: (1.0, 1.0, 0.0), 9: (1.0, 0.5, 0.0), 10: (1.0, 0.0, 1.0),
    11: (0.7, 0.0, 0.0), 12: (0.0, 0.7, 0.0), 13: (0.4, 0.0, 0.84), 14: (0.7, 0.5, 0.4), 15: (0.0, 0.0, 0.5),
    16: (1.0, 0.5, 1.0),
}
# CP colours of 2D maps (CP3n3RGB_2D ... of define.f90:420)
CP_COLORS_2D = {1: (0.72, 0.0, 0.72), 2: (0.0, 0.0, 1.0), 3: (1.0, 0.5, 0.0), 4: (0.0, 1.0, 0.0)}
DISSHOW_BOHR = 0.5  # disshowlabel / disshowCP / disshowpath of define.f90:416


def colormap(name: str):
    """A Matplotlib colormap; 'dislin_rain' is the original's colour-filled map table (sampled from its output)."""
    import matplotlib
    from matplotlib.colors import ListedColormap

    if name == "dislin_rain":
        from ._colormaps import DISLIN_RAIN

        return ListedColormap(DISLIN_RAIN, name="dislin_rain")
    return matplotlib.colormaps[name]


def _plt():
    import matplotlib

    if matplotlib.get_backend().lower() not in ("agg", "pdf", "svg") and not _has_display():
        matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    return plt


def _has_display() -> bool:
    import os

    return bool(os.environ.get("DISPLAY") or os.environ.get("WAYLAND_DISPLAY"))


def _figure(size_px, ax=None):
    plt = _plt()
    if ax is not None:
        return ax.figure, ax
    fig, ax = plt.subplots(figsize=(size_px[0] / DPI, size_px[1] / DPI), dpi=DPI)
    return fig, ax


def save(fig, out, dpi: int = DPI) -> str:
    """Write a figure; the format comes from the extension (png, svg, pdf, eps, ...)."""
    fig.savefig(str(out), dpi=dpi, bbox_inches="tight")
    return str(out)


def _unit_scale(unit: str) -> tuple[float, str]:
    if unit in ("angstrom", "A", "Angstrom"):
        return BOHR_TO_ANGSTROM, "Angstrom"
    if unit in ("bohr", "Bohr"):
        return 1.0, "Bohr"
    raise ValueError(f"unit must be 'bohr' or 'angstrom', not {unit!r}")


def original_contour_levels(kind: str = "general") -> np.ndarray:
    """Default contour values of gencontour (0123dim.f90:3266): 'general' (+-1e-3, +-2/4/8 x 10^k x 1e-3, k=0..9)
    or 'elf' (0 to 1 by 0.05, used for ELF and LOL)."""
    if kind == "elf":
        return np.arange(21) * 0.05
    pos = [1e-3]
    for i in range(10):
        pos += [2e-3 * 10**i, 4e-3 * 10**i, 8e-3 * 10**i]
    pos = np.array(pos)
    return np.concatenate([pos, -pos])


# ---------------------------------------------------------------------------------------------------- line


def plot_line(curve: Curve, unit: str = "bohr", log_y: bool = False, x_range=None, y_range=None, vline=None,
              color: int | str = 1, linewidth: float = 2.0, y_label: str | None = None, size_px=LINE_SIZE_PX, ax=None):
    """Curve map of main function 3 (plot.f90:812 drawcurve): red line, grey dashed Y=0 line, red marks at the
    positions of the two end atoms; X in Bohr or Angstrom; linear or log10 Y."""
    scale, uname = _unit_scale(unit)
    fig, ax = _figure(size_px, ax)
    x = curve.x_bohr * scale
    y = np.asarray(curve.y, dtype=float)
    rgb = ORIGINAL_COLORS[color] if isinstance(color, int) else color
    ax.plot(x, y, color=rgb, lw=linewidth)
    if log_y:
        ax.set_yscale("log")
    else:
        ax.axhline(0.0, color=(0.6, 0.6, 0.6), ls="--", lw=0.8, zorder=0)
    if vline is not None:
        ax.axvline(float(vline) * scale, color=(0.6, 0.6, 0.6), ls="--", lw=max(linewidth - 1, 0.5))
    xr = tuple(x_range) if x_range is not None else (float(x.min()), float(x.max()))
    ax.set_xlim(*xr)
    if y_range is not None:
        ax.set_ylim(*y_range)
    if curve.marks_bohr:
        ylow = ax.get_ylim()[0]
        ax.plot(np.asarray(curve.marks_bohr) * scale, [ylow, ylow][: len(curve.marks_bohr)], "o", color=(0.9, 0, 0),
                ms=6, clip_on=False, zorder=5)
    ax.set_xlabel(f"Position ({uname})")
    ax.set_ylabel(y_label or curve.y_label)
    ax.tick_params(direction="in", top=True, right=True)
    params = {"view": "line", "unit": unit, "log_y": log_y, "x_range": list(map(float, xr)),
              "y_range": [float(v) for v in ax.get_ylim()], "vline": vline, "color": list(rgb), "linewidth": linewidth,
              "size_px": list(size_px), "points": int(len(x)), "source": curve.source}
    return fig, params


# ---------------------------------------------------------------------------------------------------- plane


def plot_plane(field: PlaneField, kind: str = "fill+contour", molecule: Molecule | None = None,
               topology: Topology | None = None, unit: str = "bohr", levels=None, vmin=None, vmax=None,
               cmap: str = "dislin_rain", contour_color=5, label_atoms: bool | None = None, gradient_density: float = 1.5,
               size_px=PLANE_SIZE_PX, ax=None):
    """Plane map of main function 4 (plot.f90:1095 drawplane).

    ``kind`` is a '+'-joined set of: 'fill' (colour-filled map, the original's DISLIN rainbow), 'contour' (contour lines: positive solid,
    negative dashed, black), 'gradient' (gradient lines), 'vector' (vector field). ``levels`` = None takes the
    original's default contour values, 'elf' its ELF/LOL values, or an explicit list. ``vmin``/``vmax`` truncate the
    colour range (values outside are drawn with the end colours, as iclrtrans>0 truncation in the original).

    Gradient lines and vectors use central differences of the sampled values; the original integrates the analytic
    gradient, so lines near nuclei can differ (display only)."""
    parts = set(kind.split("+"))
    unknown = parts - {"fill", "contour", "gradient", "vector"}
    if unknown:
        raise ValueError(f"unknown plane map kind(s): {sorted(unknown)}")
    scale, uname = _unit_scale(unit)
    fig, ax = _figure(size_px, ax)
    x = field.x_bohr * scale
    y = field.y_bohr * scale
    z = field.values.T  # rows along y for matplotlib
    lo = float(np.nanmin(field.values)) if vmin is None else float(vmin)
    hi = float(np.nanmax(field.values)) if vmax is None else float(vmax)
    params = {"view": "plane", "kind": kind, "unit": unit, "shape": list(field.shape), "source": field.source,
              "size_px": list(size_px)}
    if "fill" in parts:
        im = ax.imshow(np.clip(z, lo, hi), origin="lower", extent=(x[0], x[-1], y[0], y[-1]), cmap=colormap(cmap), vmin=lo,
                       vmax=hi, interpolation="bilinear", aspect="equal")
        cb = fig.colorbar(im, ax=ax, fraction=0.046, pad=0.04)
        cb.set_label(field.label)
        params.update(cmap=cmap, vmin=lo, vmax=hi)
    if "contour" in parts:
        if levels is None:
            lv = original_contour_levels("general")
        elif isinstance(levels, str):
            lv = original_contour_levels(levels)
        else:
            lv = np.asarray(levels, dtype=float)
        lv = np.unique(lv)
        rgb = ORIGINAL_COLORS[contour_color] if isinstance(contour_color, int) else contour_color
        pos, neg = lv[lv >= 0], lv[lv < 0]
        if len(pos):
            ax.contour(x, y, z, levels=pos, colors=[rgb], linestyles="solid", linewidths=0.8)
        if len(neg):
            ax.contour(x, y, z, levels=neg, colors=[rgb], linestyles="dashed", linewidths=0.8)
        params.update(levels=lv.tolist(), contour_color=list(rgb))
    if "gradient" in parts or "vector" in parts:
        gx, gy = field.gradient()
        if "gradient" in parts:
            ax.streamplot(x, y, gx.T, gy.T, color=ORIGINAL_COLORS[6], density=gradient_density, linewidth=0.6,
                          arrowsize=0.6)
            params["gradient_density"] = gradient_density
        if "vector" in parts:
            step = max(1, min(field.shape) // 40)
            mag = np.hypot(gx, gy)
            with np.errstate(invalid="ignore", divide="ignore"):
                ux, uy = np.where(mag > 0, gx / mag, 0), np.where(mag > 0, gy / mag, 0)
            X, Y = np.meshgrid(x[::step], y[::step], indexing="ij")
            ax.quiver(X, Y, ux[::step, ::step], uy[::step, ::step], color="k", scale=45, width=0.002)
            params["vector_step"] = step
        params["gradient"] = "central differences of the sampled plane values"
    if label_atoms is None:  # the original labels atoms on every map type except the pure colour-filled map
        label_atoms = parts != {"fill"}
    if molecule is not None and label_atoms:
        xy, dist = field.project(molecule.xyz_bohr)
        on = np.abs(dist) <= DISSHOW_BOHR
        labels = molecule.labels()
        import matplotlib.patheffects as pe

        for k in np.nonzero(on)[0]:
            ax.plot(xy[k, 0] * scale, xy[k, 1] * scale, "o", color="k", ms=3, zorder=6)
            ax.annotate(labels[k], (xy[k, 0] * scale, xy[k, 1] * scale), color=ORIGINAL_COLORS[1], fontsize=8,
                        xytext=(3, 3), textcoords="offset points", zorder=7,
                        path_effects=[pe.withStroke(linewidth=2, foreground="white")])
        params["atoms_shown"] = (np.nonzero(on)[0] + 1).tolist()
    if topology is not None:
        _overlay_topology(ax, field, topology, scale, params)
    ax.set_xlim(x[0], x[-1])
    ax.set_ylim(y[0], y[-1])
    ax.set_aspect("equal")
    ax.set_xlabel(f"X ({uname})")
    ax.set_ylabel(f"Y ({uname})")
    ax.tick_params(direction="in", top=True, right=True)
    return fig, params


def _overlay_topology(ax, field: PlaneField, topo: Topology, scale: float, params: dict) -> None:
    if len(topo.cps_bohr):
        xy, dist = field.project(topo.cps_bohr)
        shown = []
        for k in np.nonzero(np.abs(dist) <= DISSHOW_BOHR)[0]:
            t = int(topo.cp_types[k])
            ax.plot(xy[k, 0] * scale, xy[k, 1] * scale, "o", color=CP_COLORS_2D.get(t, "k"), ms=5, mec="k", mew=0.3,
                    zorder=8)
            shown.append(int(k) + 1)
        params["cps_shown"] = shown
    for path in topo.paths_bohr:
        xy, dist = field.project(path)
        seg = np.where(np.abs(dist) <= DISSHOW_BOHR, 1.0, np.nan)
        ax.plot(xy[:, 0] * scale * seg, xy[:, 1] * scale * seg, color=(0.65, 0.4, 0.1), lw=1.0, zorder=7)
    params["paths"] = len(topo.paths_bohr)
    params["cp_types"] = CP_TYPE_NAMES


# ---------------------------------------------------------------------------------------------------- scatter / matrix


def plot_scatter(sc: Scatter, x_range=None, y_range=None, ratio: str = "4:3", marker_size: float = 1.0,
                 size_px=None, ax=None):
    """Scatter map (plot.f90:934 drawscatter): black dots, second set red; 4:3 or 1:1."""
    w = LINE_SIZE_PX[0]
    size_px = size_px or ((w, w * 3 // 4) if ratio == "4:3" else (w, w))
    fig, ax = _figure(size_px, ax)
    ax.scatter(sc.x, sc.y, s=marker_size, c="k", marker="s", linewidths=0, rasterized=len(sc.x) > 20000)
    if sc.x2 is not None:
        ax.scatter(sc.x2, sc.y2, s=marker_size, c="r", marker="s", linewidths=0, rasterized=len(sc.x2) > 20000)
    xr = tuple(x_range) if x_range is not None else (float(np.min(sc.x)), float(np.max(sc.x)))
    yr = tuple(y_range) if y_range is not None else (float(np.min(sc.y)), float(np.max(sc.y)))
    ax.set_xlim(*xr)
    ax.set_ylim(*yr)
    ax.set_xlabel(sc.x_label)
    ax.set_ylabel(sc.y_label)
    ax.tick_params(direction="in", top=True, right=True)
    params = {"view": "scatter", "x_range": list(map(float, xr)), "y_range": list(map(float, yr)), "ratio": ratio,
              "points": int(len(sc.x)), "points2": int(len(sc.x2)) if sc.x2 is not None else 0,
              "marker_size": marker_size, "size_px": list(size_px), "source": sc.source}
    return fig, params


def plot_matrix(m: Matrix, cmap: str = "dislin_rain", vmin=None, vmax=None, interpolation: str = "nearest",
                size_px=PLANE_SIZE_PX, ax=None):
    """Colour map of a matrix (plot.f90:1021 drawmatcolor). ``values[i, j]``: i along X, j along Y; values outside
    [vmin, vmax] are drawn with the end colours (truncation as iclrtrans>0)."""
    fig, ax = _figure(size_px, ax)
    v = np.asarray(m.values, dtype=float)
    lo = float(np.nanmin(v)) if vmin is None else float(vmin)
    hi = float(np.nanmax(v)) if vmax is None else float(vmax)
    nx, ny = v.shape
    xr = m.x_range or (0.5, nx + 0.5)
    yr = m.y_range or (0.5, ny + 0.5)
    im = ax.imshow(np.clip(v.T, lo, hi), origin="lower", extent=(xr[0], xr[1], yr[0], yr[1]), cmap=colormap(cmap), vmin=lo,
                   vmax=hi, interpolation=interpolation, aspect="auto")
    cb = fig.colorbar(im, ax=ax)
    cb.set_label(m.label)
    ax.set_xlabel(m.x_label)
    ax.set_ylabel(m.y_label)
    params = {"view": "matrix", "shape": [nx, ny], "cmap": cmap, "vmin": lo, "vmax": hi,
              "interpolation": interpolation, "x_range": list(xr), "y_range": list(yr), "size_px": list(size_px),
              "source": m.source}
    return fig, params
