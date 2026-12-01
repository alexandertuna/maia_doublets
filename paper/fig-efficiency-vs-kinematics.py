"""
Plots of the signal muon efficiency versus muon pT and versus muon eta,
for at least one T4 and for at least one T8 passing all cuts.

  fig-efficiency-vs-pt.pdf: muonGun_pT_0_10, no pT cut in the denominator.
  fig-efficiency-vs-eta.pdf: muonGun_pT_2p0_2p1, i.e. at fixed pT.

The efficiency is the fraction of fiducial muons which have at least one truth-matched
object passing all cuts. Each object builder only uses inputs which passed their cuts
(e.g. T8s are built from T4s with t4_ok), so keeping objects with their own ok flag
reproduces a run with all cuts.

Data is stored on /ceph at UCSD UAF
"""
import style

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
PT_DIR = f"{OUTPUT_DIR}/{DETECTOR}_muonGun_pT_0_10_digi_{RESOLUTION}"
ETA_DIR = f"{OUTPUT_DIR}/{DETECTOR}_muonGun_pT_2p0_2p1_digi_{RESOLUTION}"
PT_BINS = np.linspace(0, 10, 41) # GeV
ETA_BINS = np.linspace(-0.65, 0.65, 66)
PLOTS = [
    # kinematic, sample directory, bins, output file
    ("mcp_pt", PT_DIR, PT_BINS, "fig-efficiency-vs-pt.pdf"),
    ("mcp_eta", ETA_DIR, ETA_BINS, "fig-efficiency-vs-eta.pdf"),
]
XLABEL = {
    "mcp_pt": r"Muon $p_T$ [GeV]",
    "mcp_eta": r"Muon $\eta$",
}
YLIM = {
    "mcp_pt": (0.7, 1.02),
    "mcp_eta": (0.7, 1.02),
}
LEGEND_LOC = {
    "mcp_pt": "lower right",
    "mcp_eta": "lower center",
}
OBJECTS = [
    "t4s",
    "t8s",
]
OKAY = {
    "t4s": "t4_ok",
    "t8s": "t8_ok",
}
LABEL = {
    "t4s": r"$\geq 1$ T4",
    "t8s": r"$\geq 1$ T8",
}
COLOR = {
    "t4s": "#83BAE2",
    "t8s": "#1f77b4",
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


def main():
    logging.basicConfig(level=logging.INFO,
                        format="%(asctime)s [%(levelname)s] %(message)s")
    for kin, sample_dir, bins, output_file in PLOTS:
        muons = load_signal_muons(sample_dir, cut_pt=(kin != "mcp_pt"))
        found = load_found_muons(sample_dir, muons)
        with PdfPages(output_file) as pdf:
            plot_efficiency(muons, found, kin, bins, pdf)


def load_signal_muons(sample_dir: str, cut_pt: bool) -> pd.DataFrame:
    """Signal MCParticles which satisfy the efficiency denominator."""
    fpath = f"{sample_dir}/mcps.pkl"
    logger.info(f"Loading {fpath} ...")
    mcps = pd.read_pickle(fpath)[MCP_COLS]
    mask = (
        (np.abs(mcps["mcp_pdg"]) == MUON) &
        (mcps["mcp_q"] != 0) &
        (mcps["mcp_vertex_r"] < MAX_VERTEX_R) &
        (np.abs(mcps["mcp_vertex_z"]) < MAX_VERTEX_Z) &
        (np.abs(mcps["mcp_eta"]) < BARREL_TRACKER_MAX_ETA)
    )
    if cut_pt:
        mask &= (mcps["mcp_pt"] > MIN_PT)
    muons = mcps[mask]
    if len(muons) == 0:
        raise ValueError("No signal mcps found that satisfy denominator criteria")
    if muons.duplicated(subset=UNIQUE_COLS).any():
        raise ValueError("Denominator has duplicated rows!")
    logger.info(f"Signal muons in denominator: {len(muons)} of {len(mcps)} mcps")
    return muons


def load_found_muons(sample_dir: str, muons: pd.DataFrame) -> dict[str, pd.DataFrame]:
    """For each object, the muons which have at least one ok object truth-matched to them."""
    found = {}
    for obj in OBJECTS:
        fpath = f"{sample_dir}/{obj}.pkl"
        logger.info(f"Loading {fpath} ...")
        df = pd.read_pickle(fpath)
        matched = df[df[OKAY[obj]]][UNIQUE_COLS].drop_duplicates()
        del df
        found[obj] = pd.merge(muons, matched, on=UNIQUE_COLS, how="inner")
        logger.info(f"Efficiency for {obj}: {len(found[obj])} / {len(muons)} "
                    f"= {len(found[obj]) / len(muons):.6f}")
    return found


def plot_efficiency(muons: pd.DataFrame,
                    found: dict[str, pd.DataFrame],
                    kin: str,
                    bins: np.ndarray,
                    pdf: PdfPages,
                    ) -> None:
    """Efficiency versus kin for each object, with binomial uncertainties."""
    n_denom, _ = np.histogram(muons[kin], bins=bins)
    if np.any(n_denom == 0):
        raise ValueError(f"Empty denominator bins for {kin}: {bins[:-1][n_denom == 0]}")
    centers = 0.5 * (bins[1:] + bins[:-1])
    fig, ax = plt.subplots()
    for obj in OBJECTS:
        n_numer, _ = np.histogram(found[obj][kin], bins=bins)
        eff = n_numer / n_denom
        err = np.sqrt(eff * (1 - eff) / n_denom)
        ax.errorbar(centers, eff, yerr=err, label=LABEL[obj], color=COLOR[obj],
                    marker="o", markersize=1, linestyle="-", linewidth=3)
    ax.set_xlabel(XLABEL[kin])
    ax.set_ylabel("Efficiency")
    ax.set_xlim(bins[0], bins[-1])
    ax.set_ylim(*YLIM[kin])
    # r"$\geq1$ T4"
    ax.text(0.50, 0.43, "At least one T4", transform=ax.transAxes, color=COLOR["t4s"], fontsize=22)
    ax.text(0.50, 0.37, "At least one T8", transform=ax.transAxes, color=COLOR["t8s"], fontsize=22)
    ax.text(0.05, 1.01, DETECTOR_TAG, transform=ax.transAxes)
    pdf.savefig(fig)
    plt.close(fig)


if __name__ == "__main__":
    main()
