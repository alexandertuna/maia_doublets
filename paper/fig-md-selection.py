"""
Plots of the mini-doublet (MD) selection variables for muons and BIB in one double-layer:

  fig-md-dr.pdf: |md_dr|, the distance of closest approach to the origin in x-y.
  fig-md-dz.pdf: |md_dz|, the z-intercept at r = 0 of the line through the two hits in r-z.
  fig-md-roc.pdf: muon inefficiency versus BIB efficiency for a cut |md_dr| < x or |md_dz| < x.

Muons: truth-matched, detectable MDs in global double-layer GDL[LAYERS] of muonGun_pT_2p0_2p1,
made without cuts.
BIB: all MDs in LAYERS of neutrinoGun10, made without cuts (every pair of hits in a module).
The dashed lines and markers show the MD cut in the calibration CALIB_FILE.

Data is stored on /ceph at UCSD UAF
"""
import style

import json
import logging
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
logger = logging.getLogger(__name__)

DETECTOR = "v06"
RESOLUTION = "10um"
LAYERS = "OTB0_OTB1"
GDL = {
    "ITB0_ITB1": 0,
    "ITB2_ITB3": 1,
    "ITB4_ITB5": 2,
    "ITB6_ITB7": 3,
    "OTB0_OTB1": 4,
    "OTB2_OTB3": 5,
    "OTB4_OTB5": 6,
    "OTB6_OTB7": 7,
}[LAYERS]
BASE_DIR = "/ceph/users/atuna/work/maia/maia_doublets"
MUON_FILE = f"{BASE_DIR}/output/{DETECTOR}_muonGun_pT_2p0_2p1_digi_{RESOLUTION}/mds.pkl"
BIB_FILE = f"{BASE_DIR}/output/{DETECTOR}_neutrinoGun10_digi_{RESOLUTION}/no_cuts/mds_{LAYERS}.pkl"
CALIB_FILE = f"{BASE_DIR}/maia_doublets/calibs/{DETECTOR}_digi_{RESOLUTION}.json"
NO_MCP = np.uint32(0xffffffff)
VARIABLES = [
    # column, output file
    ("md_dr", "fig-md-dr.pdf"),
    ("md_dz", "fig-md-dz.pdf"),
]
ROC_FILE = "fig-md-roc.pdf"
BINS = {
    "md_dr": np.logspace(0, 4, 161), # mm
    "md_dz": np.logspace(-3, 5, 161), # mm
    # "md_dr": np.logspace(-5, 4, 91), # mm
    # "md_dz": np.logspace(-4, 5, 91), # mm
}
XLABEL = {
    "md_dr": r"MD $|\Delta r|$ [mm]",
    "md_dz": r"MD $|\Delta z|$ [mm]",
}
ROC_LABEL = {
    "md_dr": r"$|\Delta r|$",
    "md_dz": r"$|\Delta z|$",
}
ROC_COLOR = {
    "md_dr": "#1f77b4",
    "md_dz": "#ff7f0e",
}
COLOR_MUON = "#1f77b4"
COLOR_BIB = "lightgrey"


def main():
    logging.basicConfig(level=logging.INFO,
                        format="%(asctime)s [%(levelname)s] %(message)s")
    muons = load_muon_mds()
    bib = load_bib_mds()
    cuts = load_cuts()
    for var, output_file in VARIABLES:
        with PdfPages(output_file) as pdf:
            plot_distribution(muons[var], bib[var], var, cuts[var], pdf)
    with PdfPages(ROC_FILE) as pdf:
        plot_roc(muons, bib, cuts, pdf)


def load_muon_mds() -> pd.DataFrame:
    """
    |md_dr| and |md_dz| of truth-matched, detectable muon MDs in global double-layer GDL.
    Detectable means both hits are the first exit of a fiducial MCParticle through their layer.
    """
    logger.info(f"Loading {MUON_FILE} ...")
    df = pd.read_pickle(MUON_FILE)
    mask = (
        (df["md_gdoublelayer"] == GDL) &
        (df["i_mcp"] != NO_MCP) &
        (df["md_detectable"] == True)
    )
    mds = df[mask][["md_dr", "md_dz"]].abs()
    logger.info(f"Muon MDs: {len(mds)} truth-matched and detectable in gdl {GDL}, of {len(df)}")
    return mds


def load_bib_mds() -> pd.DataFrame:
    """|md_dr| and |md_dz| of all BIB MDs in LAYERS."""
    logger.info(f"Loading {BIB_FILE} ...")
    df = pd.read_pickle(BIB_FILE)
    if not (df["md_gdoublelayer"] == GDL).all():
        raise ValueError(f"Expected only gdl {GDL} in {BIB_FILE}")
    mds = df[["md_dr", "md_dz"]].abs()
    logger.info(f"BIB MDs: {len(mds)}")
    return mds


def load_cuts() -> dict[str, float]:
    """The MD cut on each variable in global double-layer GDL, from the calibration."""
    with open(CALIB_FILE) as fi:
        calib = json.load(fi)
    cuts = {var: calib[var][str(GDL)] for var, _ in VARIABLES}
    logger.info(f"MD cuts for gdl {GDL}: {cuts}")
    return cuts


def plot_distribution(muon: pd.Series, bib: pd.Series, var: str, cut: float, pdf: PdfPages) -> None:
    """Fraction of MDs per bin for muons and BIB, on log-log axes."""
    bins = BINS[var]
    for name, values in [("muon", muon), ("BIB", bib)]:
        n_under, n_over = (values < bins[0]).sum(), (values > bins[-1]).sum()
        logger.info(f"{var} {name}: {n_under} below and {n_over} above the binning")
    fig, ax = plt.subplots()
    ax.hist(bib, bins=bins, weights=np.full(len(bib), 1 / len(bib)),
            histtype="stepfilled", color=COLOR_BIB, edgecolor="black", label="BIB")
    ax.hist(muon, bins=bins, weights=np.full(len(muon), 1 / len(muon)),
            histtype="step", color=COLOR_MUON, linewidth=2, label="Muons")
    # ax.axvline(cut, color="black", linestyle="--", linewidth=1)
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlabel(XLABEL[var])
    ax.set_ylabel("Fraction of MDs")
    ax.set_xlim(bins[0], bins[-1])
    ax.set_ylim(3e-5, None)
    ax.text(0.02, 1.01, LAYERS.replace("_", ", "), transform=ax.transAxes)
    ax.legend(loc="upper left", frameon=False)
    pdf.savefig(fig)
    plt.close(fig)


def plot_roc(muons: pd.DataFrame, bib: pd.DataFrame, cuts: dict[str, float], pdf: PdfPages) -> None:
    """
    For a cut |var| < x, the fraction of muon MDs lost versus the fraction of BIB MDs kept,
    scanning x over every muon value. The last point (no muons lost) is off the log axis.
    """
    fig, ax = plt.subplots()
    for var, _ in VARIABLES:
        muon_sorted = np.sort(muons[var].to_numpy())
        bib_sorted = np.sort(bib[var].to_numpy())
        muon_eff = np.arange(1, len(muon_sorted) + 1) / len(muon_sorted)
        bib_eff = np.searchsorted(bib_sorted, muon_sorted, side="right") / len(bib_sorted)
        ax.plot(bib_eff, 1 - muon_eff, color=ROC_COLOR[var], label=ROC_LABEL[var])

        # working point
        muon_eff_cut = np.mean(muon_sorted < cuts[var])
        bib_eff_cut = np.mean(bib_sorted < cuts[var])
        logger.info(f"{var} < {cuts[var]} mm: muon efficiency {muon_eff_cut:.4f}, "
                    f"BIB efficiency {bib_eff_cut:.4f}")
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlabel("BIB MD efficiency")
    ax.set_ylabel("Muon MD inefficiency")
    ax.set_ylim(top=1)
    ax.text(0.02, 1.01, LAYERS.replace("_", ", "), transform=ax.transAxes)
    ax.legend(loc="lower left", frameon=False)
    pdf.savefig(fig)
    plt.close(fig)


if __name__ == "__main__":
    main()
