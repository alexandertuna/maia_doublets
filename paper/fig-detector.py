"""
Plot of the x-y view of the inner and outer tracker barrels.

Each line is one module, drawn from the digitized hits of muonGun events: the hits in a
module are rotated to the module's phi, and the line spans their extent in that frame.
Colors alternate between the lower and upper layer of each double-layer.

Data is stored on /ceph at UCSD UAF
"""
import style

import logging
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
import pyLCIO
logger = logging.getLogger(__name__)

DETECTOR = "v06"
RESOLUTION = "10um"
DETECTOR_NAME = {
    "v06": "Grouped double-layers",
    "v07": "Equal-spaced double-layers"
}[DETECTOR]
SAMPLE_DIR = f"/ceph/users/atuna/work/maia/maia_datasets/samples/{DETECTOR}/muonGun_pT_2p0_2p1/{RESOLUTION}"
FILE_NUMBERS = range(300, 310)
INPUTS = [f"{SAMPLE_DIR}/muonGun_pT_2p0_2p1_digi_{number}.slcio" for number in FILE_NUMBERS]
OUTPUT_FILE = "fig-detector.pdf"
COLLECTIONS = [
    "IBTrackerHits",
    "OBTrackerHits",
]
INNER_TRACKER_BARREL = 3
OUTER_TRACKER_BARREL = 5
COLOR = {
    # lower layer, upper layer of each double-layer
    INNER_TRACKER_BARREL: ("#9ecae1", "#2171b5"),
    OUTER_TRACKER_BARREL: ("#9ecae1", "#2171b5"),
}
LINE_WIDTH = 0.3
XY_LIMIT = 1550 # mm
OUTLIER_DISTANCE = 5 # mm
LAYER_LABELS = {
    # text, y position (mm), fontsize
    "v06": [
        ("IT, L0-L3", 210, None),
        ("IT, L4-L7", 590, None),
        ("OT, L0-L3", 950, None),
        ("OT, L4-L7", 1190, None),
    ],
    "v07": [
        ("IT, L0-L1", 160, 10),
        ("IT, L2-L3", 300, 10),
        ("IT, L4-L5", 440, 10),
        ("IT, L6-L7", 580, 10),
        ("OT, L0-L1", 850, 12),
        ("OT, L2-L3", 1050, 12),
        ("OT, L4-L5", 1260, 12),
        ("OT, L6-L7", 1480, 12),
    ],
}[DETECTOR]


def main():
    logging.basicConfig(level=logging.INFO,
                        format="%(asctime)s [%(levelname)s] %(message)s")
    hits = get_hits(INPUTS)
    hits = decode_cellid(hits)
    with PdfPages(OUTPUT_FILE) as pdf:
        plot_barrel_xy(hits, pdf)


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


def plot_barrel_xy(df: pd.DataFrame, pdf: PdfPages) -> None:
    """One line per (system, layer, module, zstaggered), plus labels for each group of layers."""
    fig, ax = plt.subplots()
    for (system, layer, module, zstaggered), group in df.groupby(["system", "layer", "module", "zstaggered"]):
        x_ends, y_ends = get_module_ends(group)
        ax.plot(x_ends, y_ends, c=COLOR[system][layer % 2], lw=LINE_WIDTH)
    for text, y, fontsize in LAYER_LABELS:
        ax.text(0, y, text, ha="center", fontsize=fontsize)
    ax.text(0.02, 1.01, DETECTOR_NAME, transform=ax.transAxes)
    ax.set_xlabel("Hit x [mm]")
    ax.set_ylabel("Hit y [mm]")
    ax.set_xlim(-XY_LIMIT, XY_LIMIT)
    ax.set_ylim(-XY_LIMIT, XY_LIMIT)
    pdf.savefig(fig)
    plt.close(fig)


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


if __name__ == "__main__":
    main()
