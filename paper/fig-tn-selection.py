"""
Plots of the T4 and T8 fit-quality variables for signal muons:

  fig-t4-selection.pdf: chi2_xy and chi2_sz of T4s in the inner (IT) and outer (OT) tracker.
  fig-t8-selection.pdf: chi2_xy and chi2_sz of T8s.

The "chi2" variables are sums of squared residuals in mm^2, not divided by any resolution:
chi2_xy uses the distances of the hits from the circle through them in x-y, and
chi2_sz uses the residuals of a straight-line fit of z versus arc length s.

Muons: truth-matched, detectable objects in muonGun_pT_2p0_2p1, before their own cuts.
Each object builder only uses inputs which passed their cuts, so T4s are built from T2s
with t2_ok, and T8s from T4s with t4_ok.
BIB is not shown: too few BIB T4s and T8s survive to make meaningful distributions.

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
BASE_DIR = "/ceph/users/atuna/work/maia/maia_doublets"
INPUT_DIR = f"{BASE_DIR}/output/{DETECTOR}_muonGun_pT_2p0_2p1_digi_{RESOLUTION}"
CALIB_FILE = f"{BASE_DIR}/maia_doublets/calibs/{DETECTOR}_digi_{RESOLUTION}.json"
NO_MCP = np.uint32(0xffffffff)
PLOTS = [
    # object, output file
    ("t4", "fig-t4-selection.pdf"),
    ("t8", "fig-t8-selection.pdf"),
]
REGIONS = {
    # object: list of (global double-layer, label)
    "t4": [
        (0, "IT"),
        # (4, "OT"),
    ],
    "t8": [(0, None)],
}
VARIABLES = [
    "chi2_xy",
    "chi2_sz",
]
BINS = {
    "t4": np.logspace(-6, 2, 161), # mm^2
    "t8": np.logspace(-4, 3, 141), # mm^2
    # "t4": np.linspace(0, 2, 201), # mm^2
    # "t8": np.linspace(0, 2, 201), # mm^2
}
HEADER = {
    "t4": "Muon T4s",
    "t8": "Muon T8s",
}
VARIABLE_LABEL = {
    "chi2_xy": "$xy$",
    "chi2_sz": "$sz$",
}
COLOR = {
    "chi2_xy": "#1f77b4",
    "chi2_sz": "#ff7f0e",
}
LINESTYLE = {
    "IT": "-",
    "OT": "--",
    None: "-",
}


def main():
    logging.basicConfig(level=logging.INFO,
                        format="%(asctime)s [%(levelname)s] %(message)s")
    for tn, output_file in PLOTS:
        df = load_muon_tns(tn)
        with PdfPages(output_file) as pdf:
            plot_chi2(df, tn, pdf)


def load_muon_tns(tn: str) -> pd.DataFrame:
    """Global double-layer and chi2 variables of truth-matched, detectable muon objects."""
    fpath = f"{INPUT_DIR}/{tn}s.pkl"
    logger.info(f"Loading {fpath} ...")
    df = pd.read_pickle(fpath)
    mask = (
        (df["i_mcp"] != NO_MCP) &
        (df[f"{tn}_detectable"] == True)
    )
    columns = [f"{tn}_gdoublelayer"] + [f"{tn}_{var}" for var in VARIABLES]
    tns = df[mask][columns]
    logger.info(f"Muon {tn}s: {len(tns)} truth-matched and detectable, of {len(df)}")
    # expected = {gdl for gdl, _ in REGIONS[tn]}
    # if not set(tns[f"{tn}_gdoublelayer"].unique()) <= expected:
    #     raise ValueError(f"Expected only gdl {expected} in {fpath}")
    return tns


def plot_chi2(df: pd.DataFrame, tn: str, pdf: PdfPages) -> None:
    """Fraction of objects per bin for each chi2 variable and region, on log-log axes."""
    bins = BINS[tn]
    fig, ax = plt.subplots()
    for gdl, region in REGIONS[tn]:
        values_in_region = df[df[f"{tn}_gdoublelayer"] == gdl]
        for var in VARIABLES:
            values = values_in_region[f"{tn}_{var}"]
            n_under, n_over = (values < bins[0]).sum(), (values > bins[-1]).sum()
            logger.info(f"{tn} {region} {var}: {n_under} below and {n_over} above the binning")
            label = VARIABLE_LABEL[var] if region is None else f"{region}, {VARIABLE_LABEL[var]}"
            ax.hist(values, bins=bins, weights=np.full(len(values), 1 / len(values)),
                    histtype="step", color=COLOR[var], linestyle=LINESTYLE[region],
                    linewidth=2, label=label)
    ax.set_xscale("log")
    # ax.set_yscale("log")
    ax.set_xlabel(r"Sum of squared residuals [mm$^2$]")
    ax.set_ylabel(f"Fraction of {tn.upper()}s")
    ax.set_xlim(bins[0], bins[-1])
    ax.text(0.02, 1.01, HEADER[tn], transform=ax.transAxes)
    ax.legend(loc="upper right", frameon=False)
    pdf.savefig(fig)
    plt.close(fig)


if __name__ == "__main__":
    main()
