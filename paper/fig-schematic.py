"""
Schematic of the objects in the chain (MDs, T2s, T4s, T8s) in the upper-left quadrant of the
x-y view of the v06 barrel tracker.

The modules are drawn as in fig-detector.py, from the digitized hits of muonGun events.
The objects are drawn by hand: each one lies along a straight line from the origin at angle PHI,
like an infinite-momentum track, and each MD sits where that line crosses its double-layer.
T2s, T4s, and T8s are rectangles around their MDs, T2s, and T4s.

Data is stored on /ceph at UCSD UAF
"""
import style

import logging
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
from matplotlib.lines import Line2D
from matplotlib.patches import FancyBboxPatch, Patch
from matplotlib.transforms import Affine2D
import pyLCIO
logger = logging.getLogger(__name__)

DETECTOR = "v06"
RESOLUTION = "10um"
SAMPLE_DIR = f"/ceph/users/atuna/work/maia/maia_datasets/samples/{DETECTOR}/muonGun_pT_2p0_2p1/{RESOLUTION}"
FILE_NUMBERS = range(300, 302)
INPUTS = [f"{SAMPLE_DIR}/muonGun_pT_2p0_2p1_digi_{number}.slcio" for number in FILE_NUMBERS]
OUTPUT_FILE = "fig-schematic.pdf"
COLLECTIONS = [
    "IBTrackerHits",
    "OBTrackerHits",
]
INNER_TRACKER_BARREL = 3
OUTER_TRACKER_BARREL = 5
FIRST_GDL = {
    # global double-layer of the innermost double-layer in each system
    INNER_TRACKER_BARREL: 0,
    OUTER_TRACKER_BARREL: 4,
}
OUTLIER_DISTANCE = 5 # mm
SCHEMATIC = [
    # object, angle from +x (degrees), innermost global double-layer
    ("t8", 135, 0),
    ("t4", 160, 4),
    ("t2", 105, 2),
    ("t2", 172, 6),
    ("md", 170, 2),
    ("md", 177, 3),
    ("md", 110, 4),
    ("md", 95, 5),
    ("md", 98, 5),
    ("md", 100, 6),
    ("md", 120, 7),
    ("md", 125, 7),
]
CHILDREN = {
    # object: object it is made of, and the gdl offsets of the two children
    "t8": ("t4", [0, 4]),
    "t4": ("t2", [0, 2]),
    "t2": ("md", [0, 1]),
}
BOX = {
    # object: half-width and radial padding of the rectangle (mm)
    "t2": (30, 30),
    "t4": (60, 60),
    "t8": (90, 90),
}
ROUNDING = {
    # object: radius of the rectangle's corners (mm), at most its half-width
    "t2": 10,
    "t4": 15,
    "t8": 20,
}
NICKNAME = {
    "md": "MD",
    "t2": "T2",
    "t4": "T4",
    "t8": "T8",
}
COLOR = {
    "md": "#000000",
    "t2": "#89CFF0",
    "t4": "#2171b5",
    "t8": "#08306b",
}
LABEL = {
    "MD": (-230, 1240, COLOR["md"]),
    "T2": (-1280, 160, COLOR["t2"]),
    "T4": (-1110, 500, COLOR["t4"]),
    "T8": (-720, 900, COLOR["t8"]),
}
MODULE_COLOR = "#00000040"
BOX_LINE_WIDTH = 6.0
MODULE_LINE_WIDTH = 0.25
MD_COLOR = "black"
MD_SIZE = 12
X_LIMITS = (-1500, 50) # mm
Y_LIMITS = (-50, 1500) # mm
DO_LEGEND = False


def main():
    logging.basicConfig(level=logging.INFO,
                        format="%(asctime)s [%(levelname)s] %(message)s")
    hits = get_hits(INPUTS)
    hits = decode_cellid(hits)
    modules = get_modules(hits)
    objects = get_objects()
    with PdfPages(OUTPUT_FILE) as pdf:
        plot_schematic(modules, objects, pdf)


def get_hits(fnames: list[str]) -> pd.DataFrame:
    """Position and cellID of every hit in the barrel tracker collections."""
    hits = []
    for fname in fnames:
        logger.info(f"Reading {fname} ...")
        reader = pyLCIO.IOIMPL.LCFactory.getInstance().createLCReader()
        reader.open(fname)
        for event in reader:
            for colname in COLLECTIONS:
                for hit in event.getCollection(colname):
                    position = hit.getPositionVec()
                    hits.append((position.X(), position.Y(), position.Z(), hit.getCellID0()))
        reader.close()
    return pd.DataFrame(hits, columns=["x", "y", "z", "cellid0"])


def decode_cellid(df: pd.DataFrame) -> pd.DataFrame:
    """
    Decode system, layer, module, and z-staggering from cellID0.
    Actual StaggeredTrackerReadoutID: system:5,side:-2,layer:13,module:11,sensor:1
    Effective StaggeredTrackerReadoutID: system:5,side:-2,sensor:8,layer:5,module:11,ignore:1
    """
    df["cellid0"] = df["cellid0"].astype(np.int64)
    df["system"] = np.right_shift(df["cellid0"], 0) & 0b1_1111
    df["sensor"] = np.right_shift(df["cellid0"], 7) & 0b1111_1111
    df["layer"] = np.right_shift(df["cellid0"], 15) & 0b1_1111
    df["module"] = np.right_shift(df["cellid0"], 20) & 0b111_1111_1111
    df["ignore"] = np.right_shift(df["cellid0"], 31) & 0b1
    if df["ignore"].sum() != 0:
        raise ValueError("Hits with ignore=1 should not happen!")
    df["zstaggered"] = (
        ((df["z"] >= 0) & (df["sensor"] % 2 == 0)) |
        ((df["z"] < 0) & (df["sensor"] % 2 == 1))
    )
    return df


def get_modules(df: pd.DataFrame) -> pd.DataFrame:
    """
    The two ends of each module in x-y, one row per (system, layer, module, zstaggered),
    with its global double-layer and whether it is the upper layer of the double-layer.
    """
    rows = []
    for (system, layer, module, zstaggered), group in df.groupby(["system", "layer", "module", "zstaggered"]):
        (x0, x1), (y0, y1) = get_module_ends(group)
        rows.append((system, layer, x0, y0, x1, y1))
    modules = pd.DataFrame(rows, columns=["system", "layer", "x0", "y0", "x1", "y1"])
    modules["gdl"] = modules["system"].map(FIRST_GDL) + modules["layer"] // 2
    modules["upper"] = (modules["layer"] % 2 == 1)
    logger.info(f"Modules: {len(modules)}")
    return modules


def get_module_ends(df: pd.DataFrame) -> tuple[list[float], list[float]]:
    """
    The two ends of a module in x-y, from its hits:
    rotate the hits by minus the module's phi (from the median x and y),
    so the module lies along y' at fixed x', drop hits more than OUTLIER_DISTANCE
    from the median x', take the min and max y', and rotate back.
    """
    angle = np.arctan2(df["y"].median(), df["x"].median())
    cos_angle = np.cos(-angle)
    sin_angle = np.sin(-angle)
    xp = cos_angle * df["x"] - sin_angle * df["y"]
    yp = sin_angle * df["x"] + cos_angle * df["y"]
    outlier = np.abs(xp - xp.median()) > OUTLIER_DISTANCE
    xp_avg = xp[~outlier].median()
    x_ends, y_ends = [], []
    for yp_end in [yp[~outlier].min(), yp[~outlier].max()]:
        x_ends.append(cos_angle * xp_avg + sin_angle * yp_end)
        y_ends.append(-sin_angle * xp_avg + cos_angle * yp_end)
    return x_ends, y_ends


def get_objects() -> list[tuple[str, float, list[int]]]:
    """
    Every object in SCHEMATIC and all of its children, as (object, phi in degrees, gdls of its MDs).
    For example, a T2 at gdl 4 has MDs at gdl 4 and 5.
    """
    objects = []
    def add(obj: str, phi: float, gdl: int) -> list[int]:
        if obj == "md":
            gdls = [gdl]
        else:
            child, offsets = CHILDREN[obj]
            gdls = [g for offset in offsets for g in add(child, phi, gdl + offset)]
        objects.append((obj, phi, gdls))
        return gdls
    for obj, phi, gdl in SCHEMATIC:
        add(obj, phi, gdl)
    counts = pd.Series([obj for obj, _, _ in objects]).value_counts().to_dict()
    logger.info(f"Objects: {counts}")
    return objects


def get_md_radius(modules: pd.DataFrame, phi: float, gdl: int) -> float:
    """
    The radius of an MD along the line from the origin at angle phi:
    the average of where the line crosses the lower and the upper layer of the double-layer.
    """
    radii = [get_crossing_radius(modules[(modules["gdl"] == gdl) & (modules["upper"] == upper)], phi)
             for upper in [False, True]]
    return np.mean(radii)


def get_crossing_radius(modules: pd.DataFrame, phi: float) -> float:
    """
    The average radius where the line from the origin at angle phi crosses the modules.
    Solves t * (cos phi, sin phi) = p0 + s * (p1 - p0) for t > 0 and 0 <= s <= 1.
    """
    ux, uy = np.cos(np.radians(phi)), np.sin(np.radians(phi))
    dx, dy = modules["x1"] - modules["x0"], modules["y1"] - modules["y0"]
    det = dx * uy - dy * ux
    s = (modules["x0"] * uy - modules["y0"] * ux) / -det
    t = (modules["x0"] * dy - modules["y0"] * dx) / -det
    crossed = (s >= 0) & (s <= 1) & (t > 0)
    if not crossed.any():
        raise ValueError(f"No module crossed at phi = {phi} degrees")
    return t[crossed].mean()


def plot_schematic(modules: pd.DataFrame,
                   objects: list[tuple[str, float, list[int]]],
                   pdf: PdfPages,
                   ) -> None:
    """The modules in the background, an outlined rectangle for each T2, T4, T8, and a marker for each MD."""
    fig, ax = plt.subplots()
    fig.subplots_adjust(left=0.02, bottom=0.02, right=0.98, top=0.98)
    for _, module in modules.iterrows():
        ax.plot([module["x0"], module["x1"]], [module["y0"], module["y1"]],
                color=MODULE_COLOR, linewidth=MODULE_LINE_WIDTH, zorder=0)
    for obj, phi, gdls in objects:
        radii = [get_md_radius(modules, phi, gdl) for gdl in gdls]
        if obj == "md":
            ax.plot(radii[0] * np.cos(np.radians(phi)),
                    radii[0] * np.sin(np.radians(phi)),
                    marker="o",
                    markersize=MD_SIZE,
                    color=MD_COLOR)
        else:
            ax.add_patch(get_box(ax, phi, min(radii), max(radii), obj))
    if DO_LEGEND:
        handles = [Line2D([], [], marker="o", markersize=MD_SIZE, color=MD_COLOR, linestyle="",
                        label=NICKNAME["md"])]
        handles += [Patch(facecolor="none", edgecolor=COLOR[obj], linewidth=BOX_LINE_WIDTH,
                        label=NICKNAME[obj]) for obj in ["t2", "t4", "t8"]]
        ax.legend(handles=handles, loc="upper left", frameon=False)
    else:
        args = dict(fontsize=30)
        for label, (x, y, color) in LABEL.items():
            ax.text(x, y, label, color=color, **args)
        # ax.text(-200, 600, "T2", color=COLOR["t2"], **args)
        # ax.text(-230, 1240, "MD", color=MD_COLOR, **args)
        # ax.text(-1280, 160, "T2", color=COLOR["t2"], **args)
        # ax.text(-1110, 500, "T4", color=COLOR["t4"], **args)
        # ax.text(-720, 900, "T8", color=COLOR["t8"], **args)
    ax.set_xlim(*X_LIMITS)
    ax.set_ylim(*Y_LIMITS)
    ax.set_aspect("equal")
    ax.axis("off")
    pdf.savefig(fig)
    plt.close(fig)


def get_box(ax: plt.Axes, phi: float, r_min: float, r_max: float, obj: str) -> FancyBboxPatch:
    """
    A rectangle with rounded corners along the line from the origin at angle phi,
    around radii r_min to r_max. It is drawn along +x, then rotated by phi about the origin.
    """
    half_width, padding = BOX[obj]
    box = FancyBboxPatch(
        (r_min - padding, -half_width),
        (r_max - r_min) + 2 * padding,
        2 * half_width,
        boxstyle=f"round,pad=0,rounding_size={ROUNDING[obj]}",
        facecolor="none",
        edgecolor=COLOR[obj],
        linewidth=BOX_LINE_WIDTH,
    )
    box.set_transform(Affine2D().rotate_deg(phi) + ax.transData)
    return box


if __name__ == "__main__":
    main()
