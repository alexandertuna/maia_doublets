"""
Plot of the average BIB yield per event for each object in the chain (hits, MDs, T2s, T4s, T8s),
for each hit resolution side by side.

Background: neutrinoGun100 (100% BIB), up to the first MAX_FILES files for each resolution,
one event per file. The yield is divided by the number of files used for that resolution.
Each resolution uses its own calibration, so the cuts are wider for worse resolution.
Each object builder only uses inputs which passed their cuts (e.g. T8s are built from T4s
with t4_ok), so counting objects with their own ok flag reproduces a run with all cuts.
If no objects survive, the 95% CL upper limit is drawn as a bar with a down arrow.

Data is stored on /ceph at UCSD UAF
"""
import style

import glob
import os
import logging
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
logger = logging.getLogger(__name__)

DETECTOR = "v06"
RESOLUTIONS = ["00um", "10um", "20um", "30um"]
DETECTOR_NAME = {
    "v06": "Grouped double-layers",
    "v07": "Equal-spaced double-layers"
}[DETECTOR]
OUTPUT_DIR = "/ceph/users/atuna/work/maia/maia_doublets/output"
MAX_FILES = 5
OUTPUT_FILE = "fig-yield-per-resolution.pdf"
OBJECTS = [
    "hits",
    "mds",
    "t2s",
    "t4s",
    "t8s",
]
NICKNAME = {
    "hits": "Hits",
    "mds": "MDs",
    "t2s": "T2s",
    "t4s": "T4s",
    "t8s": "T8s",
}
OKAY = {
    "hits": None,
    "mds": "md_ok",
    "t2s": "t2_ok",
    "t4s": "t4_ok",
    "t8s": "t8_ok",
}
ZERO_EVENTS_AT_95_CL = 3.0
YIELD_YLIM = (0.08, 1.7e8)
BAR_WIDTH = 0.8 / len(RESOLUTIONS)
LABEL = {
    "00um": "σ = 0 μm",
    "10um": "σ = 10 μm",
    "20um": "σ = 20 μm",
    "30um": "σ = 30 μm",
}
COLOR = {
    # light to dark blue as the resolution gets worse
    "00um": "#9ecae1",
    "10um": "#4292c6",
    "20um": "#2171b5",
    "30um": "#08306b",
}


def main():
    logging.basicConfig(level=logging.INFO,
                        format="%(asctime)s [%(levelname)s] %(message)s")
    yields, n_files = {}, {}
    for resolution in RESOLUTIONS:
        yields[resolution], n_files[resolution] = load_background_yields(resolution)
    with PdfPages(OUTPUT_FILE) as pdf:
        plot(yields, n_files, pdf)


def load_background_yields(resolution: str) -> tuple[dict[str, float], int]:
    """Average number of ok objects per event, for each object, and the number of files."""
    yields = {}
    for obj in OBJECTS:
        fpaths = get_background_filenames(resolution, obj)
        total = 0
        for fpath in fpaths:
            logger.info(f"Loading {fpath} ...")
            df = pd.read_pickle(fpath)
            total += (df[OKAY[obj]].sum() if (OKAY[obj] is not None and len(df) > 0) else len(df))
        yields[obj] = total / len(fpaths)
        logger.info(f"Background {resolution} {obj}: {total} in {len(fpaths)} files "
                    f"= {yields[obj]:.3f} per event")
    return yields, len(fpaths)


def get_background_filenames(resolution: str, obj: str) -> list[str]:
    """
    The first MAX_FILES files like {DETECTOR}_neutrinoGun100_digi_{resolution}/{obj}_123.pkl,
    sorted by number. The glob skips the merged {obj}.pkl in the same directory.
    """
    pattern = f"{OUTPUT_DIR}/{DETECTOR}_neutrinoGun100_digi_{resolution}/{obj}_*.pkl"
    fpaths = glob.glob(pattern)
    if not fpaths:
        raise FileNotFoundError(f"No files found for {pattern}")
    def file_number(fpath: str) -> int:
        return int(os.path.basename(fpath).removesuffix(".pkl").split("_")[-1])
    return sorted(fpaths, key=file_number)[:MAX_FILES]


def plot(yields: dict[str, dict[str, float]],
         n_files: dict[str, int],
         pdf: PdfPages,
         ) -> None:
    """One bar per resolution for each object, side by side, with a 95% CL upper limit for any empty bar."""
    centers = np.arange(len(OBJECTS))
    fig, ax = plt.subplots()
    ax.set_ylabel("Average BIB yield per event")
    ax.semilogy()
    ax.set_ylim(*YIELD_YLIM)
    for i_resolution, resolution in enumerate(RESOLUTIONS):
        offset = (i_resolution - (len(RESOLUTIONS) - 1) / 2) * BAR_WIDTH
        ax.bar(
            centers + offset,
            [yields[resolution][obj] for obj in OBJECTS],
            width=BAR_WIDTH,
            color=COLOR[resolution],
            edgecolor="black",
            linewidth=1.0,
            label=LABEL[resolution],
        )
        for center, obj in zip(centers, OBJECTS):
            if yields[resolution][obj] == 0:
                draw_upper_limit(ax, center + offset, ZERO_EVENTS_AT_95_CL / n_files[resolution],
                                 COLOR[resolution])
    ax.set_xticks(centers, [NICKNAME[obj] for obj in OBJECTS])
    ax.set_xlim(centers[0] - 0.5, centers[-1] + 0.5)

    # major y-ticks at each power of ten from 1e-1 to 1e7, minor ticks at 2-9 times each
    ax.set_yticks([10 ** i for i in range(-1, 8)], minor=False)
    ax.set_yticks([j * 10 ** i for i in range(-1, 8) for j in range(2, 10)], minor=True)

    ax.text(0.02, 1.015, "Background", color="black", transform=ax.transAxes)
    ax.text(0.98, 1.015, DETECTOR_NAME, ha="right", transform=ax.transAxes)
    ax.legend(loc="upper right", frameon=False)
    pdf.savefig(fig)
    plt.close(fig)


def draw_upper_limit(ax: plt.Axes, center: float, upper_limit: float, color: str) -> None:
    """A horizontal bar (most of a bar's width) at the upper limit with an arrow pointing down."""
    logger.info(f"Upper limit at x = {center:.3f}: {upper_limit} (95% CL objects per event)")
    if upper_limit <= ax.get_ylim()[0]:
        return
    half_width = 0.35 * BAR_WIDTH
    ax.hlines(y=upper_limit, xmin=center - half_width, xmax=center + half_width, color=color)
    ax.annotate("",
                xy=(center, upper_limit),
                xytext=(center, upper_limit / 2.5),
                arrowprops=dict(arrowstyle="<-", color=color),
                )


if __name__ == "__main__":
    main()
