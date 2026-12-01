"""
Plot of the average BIB yield per event (bars, left axis) and the signal muon efficiency
(markers, right axis) for each object in the chain: hits, MDs, T2s, T4s, T8s.

Background: neutrinoGun100 (100% BIB), first MAX_FILES files, one event per file.
Signal: muonGun_pT_2p0_2p1. The efficiency is the fraction of fiducial muons which have
at least one truth-matched object passing all cuts.

Each object builder only uses inputs which passed their cuts (e.g. T8s are built from T4s
with t4_ok), so keeping objects with their own ok flag reproduces a run with all cuts.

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
RESOLUTION = "10um"
DETECTOR_NAME = {
    "v06": "Grouped double-layers",
    "v07": "Equal-spaced double-layers"
}[DETECTOR]
DETECTOR_TAG = f"{DETECTOR_NAME}, σ = {RESOLUTION.replace('um', 'μm')}"
OUTPUT_DIR = "/ceph/users/atuna/work/maia/maia_doublets/output"
BACKGROUND_DIR = f"{OUTPUT_DIR}/{DETECTOR}_neutrinoGun100_digi_{RESOLUTION}"
SIGNAL_DIR = f"{OUTPUT_DIR}/{DETECTOR}_muonGun_pT_2p0_2p1_digi_{RESOLUTION}"
MAX_FILES = 10
OUTPUT_FILE = "fig-yield-and-efficiency.pdf"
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
UNIQUE_COLS = ["file", "i_event", "i_mcp"]
MCP_COLS = UNIQUE_COLS + [
    "mcp_pdg",
    "mcp_q",
    "mcp_pt",
    "mcp_eta",
    "mcp_vertex_r",
    "mcp_vertex_z",
]
MUON = 13
MIN_PT = 1.5 # GeV
MAX_VERTEX_R = 0.01 # mm
MAX_VERTEX_Z = 0.01 # mm
BARREL_TRACKER_MAX_ETA = 0.65
ZERO_EVENTS_AT_95_CL = 3.0
YIELD_YLIM = (0.08, 1.7e8)
EFFICIENCY_YLIM = (0.65, 1.02)
COLOR_BACKGROUND = "lightgrey"
COLOR_SIGNAL = "#1f77b4"


def main():
    logging.basicConfig(level=logging.INFO,
                        format="%(asctime)s [%(levelname)s] %(message)s")
    yields, n_files = load_background_yields()
    muons = load_signal_muons()
    efficiencies = calculate_efficiencies(muons)
    with PdfPages(OUTPUT_FILE) as pdf:
        plot(yields, n_files, efficiencies, pdf)


def load_background_yields() -> tuple[dict[str, float], int]:
    """Average number of ok objects per event, for each object, and the number of files."""
    yields = {}
    for obj in OBJECTS:
        fpaths = get_background_filenames(obj)
        total = 0
        for fpath in fpaths:
            logger.info(f"Loading {fpath} ...")
            df = pd.read_pickle(fpath)
            total += (df[OKAY[obj]].sum() if (OKAY[obj] is not None and len(df) > 0) else len(df))
        yields[obj] = total / len(fpaths)
        logger.info(f"Background {obj}: {total} in {len(fpaths)} files = {yields[obj]:.3f} per event")
    return yields, len(fpaths)


def get_background_filenames(obj: str) -> list[str]:
    """
    The first MAX_FILES files like {BACKGROUND_DIR}/{obj}_123.pkl, sorted by number.
    The glob skips the merged {obj}.pkl in the same directory.
    """
    pattern = f"{BACKGROUND_DIR}/{obj}_*.pkl"
    fpaths = glob.glob(pattern)
    if not fpaths:
        raise FileNotFoundError(f"No files found for {pattern}")
    def file_number(fpath: str) -> int:
        return int(os.path.basename(fpath).removesuffix(".pkl").split("_")[-1])
    return sorted(fpaths, key=file_number)[:MAX_FILES]


def load_signal_muons() -> pd.DataFrame:
    """Signal MCParticles which satisfy the efficiency denominator."""
    fpath = f"{SIGNAL_DIR}/mcps.pkl"
    logger.info(f"Loading {fpath} ...")
    mcps = pd.read_pickle(fpath)[MCP_COLS]
    mask = (
        (np.abs(mcps["mcp_pdg"]) == MUON) &
        (mcps["mcp_q"] != 0) &
        (mcps["mcp_pt"] > MIN_PT) &
        (mcps["mcp_vertex_r"] < MAX_VERTEX_R) &
        (np.abs(mcps["mcp_vertex_z"]) < MAX_VERTEX_Z) &
        (np.abs(mcps["mcp_eta"]) < BARREL_TRACKER_MAX_ETA)
    )
    muons = mcps[mask]
    if len(muons) == 0:
        raise ValueError("No signal mcps found that satisfy denominator criteria")
    if muons.duplicated(subset=UNIQUE_COLS).any():
        raise ValueError("Denominator has duplicated rows!")
    logger.info(f"Signal muons in denominator: {len(muons)} of {len(mcps)} mcps")
    return muons


def calculate_efficiencies(muons: pd.DataFrame) -> dict[str, float]:
    """
    Efficiency for each object: the fraction of muons in the denominator
    which have at least one ok object truth-matched to them.
    """
    denom = muons[UNIQUE_COLS]
    efficiencies = {}
    for obj in OBJECTS:
        fpath = f"{SIGNAL_DIR}/{obj}.pkl"
        logger.info(f"Loading {fpath} ...")
        df = pd.read_pickle(fpath)
        if OKAY[obj] is not None:
            df = df[df[OKAY[obj]]]
        matched = df[UNIQUE_COLS].drop_duplicates()
        del df
        numer = pd.merge(matched, denom, on=UNIQUE_COLS, how="inner")
        efficiencies[obj] = len(numer) / len(denom)
        logger.info(f"Efficiency for {obj}: "
                    f"{len(numer)} / {len(denom)} = {efficiencies[obj]:.6f}")
    return efficiencies


def plot(yields: dict[str, float],
         n_files: int,
         efficiencies: dict[str, float],
         pdf: PdfPages,
         ) -> None:
    x_vals = [NICKNAME[obj] for obj in OBJECTS]
    bins = np.arange(len(x_vals) + 1) - 0.5

    # background yields
    fig, ax_l = plt.subplots()
    fig.subplots_adjust(left=0.13, right=0.88)
    ax_l.hist(
        x_vals,
        bins=bins,
        weights=[yields[obj] for obj in OBJECTS],
        histtype="stepfilled",
        color=COLOR_BACKGROUND,
        edgecolor="black",
        linewidth=1.0,
    )
    ax_l.set_ylabel("Average BIB yield per event")
    ax_l.semilogy()
    ymin, ymax = YIELD_YLIM
    ax_l.set_ylim(ymin, ymax)

    # if no objects survive in the last bin, draw the 95% CL upper limit as a bar with a down arrow
    if yields[OBJECTS[-1]] == 0:
        upper_limit = ZERO_EVENTS_AT_95_CL / n_files
        logger.info(f"Upper limit for last bin: {upper_limit} (95% CL objects per event)")
        if upper_limit > ymin:
            center = len(x_vals) - 1
            ax_l.hlines(y=upper_limit, xmin=center - 0.15, xmax=center + 0.15, color="black")
            ax_l.annotate("",
                          xy=(center, upper_limit),
                          xytext=(center, upper_limit / 2.5),
                          arrowprops=dict(arrowstyle="<-"),
                          )

    # major y-ticks at each power of ten from 1e-1 to 1e7, minor ticks at 2-9 times each
    ax_l.set_yticks([10 ** i for i in range(-1, 8)], minor=False)
    ax_l.set_yticks([j * 10 ** i for i in range(-1, 8) for j in range(2, 10)], minor=True)

    # signal efficiency
    ax_r = ax_l.twinx()
    ax_r.plot(x_vals, [efficiencies[obj] for obj in OBJECTS], marker="o", color=COLOR_SIGNAL)
    ax_r.set_ylabel(r"Efficiency for $\geq 1$ reconstructed object",
                    color=COLOR_SIGNAL, labelpad=10)
    ax_r.set_ylim(*EFFICIENCY_YLIM)
    ax_r.tick_params(axis="y", colors=COLOR_SIGNAL)
    ax_r.axhline(y=1.0, xmin=0.5, color=COLOR_SIGNAL, linestyle="--", linewidth=1.0)

    # labels above the axes
    ax_l.text(0.02, 1.015, "Background", color="black", transform=ax_l.transAxes)
    ax_r.text(0.57, 1.010, r"Muons with $p_{\mathrm{T}}$ = 2 GeV", color=COLOR_SIGNAL, transform=ax_r.transAxes)

    # detector info
    args = dict(transform=ax_l.transAxes, ha="center")
    ax_l.text(0.80, 0.45, DETECTOR_NAME.split()[0], **args)
    ax_l.text(0.80, 0.40, "double-layers", **args)
    ax_l.text(0.80, 0.35, f"σ = {RESOLUTION.replace('um', 'μm')}", **args)

    pdf.savefig(fig)
    plt.close(fig)


if __name__ == "__main__":
    main()
