"""
Plot of neutrinoGun object multiplicity as a function of BIB percentage.

Data is stored on /ceph at UCSD UAF
"""
import style

import glob
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages

RESOLUTION = "10um"
DETECTOR = "v06"
DETECTOR_NAME = {
    "v06": "Grouped double-layers",
    "v07": "Equal-spaced double-layers"
}[DETECTOR]
DETECTOR_TAG = f"{DETECTOR_NAME}, σ = {RESOLUTION.replace('um', 'μm')}"
NEUTRINOGUNS = {
    10: f"/ceph/users/atuna/work/maia/maia_doublets/output/{DETECTOR}_neutrinoGun10_digi_{RESOLUTION}",
    20: f"/ceph/users/atuna/work/maia/maia_doublets/output/{DETECTOR}_neutrinoGun20_digi_{RESOLUTION}",
    30: f"/ceph/users/atuna/work/maia/maia_doublets/output/{DETECTOR}_neutrinoGun30_digi_{RESOLUTION}",
    40: f"/ceph/users/atuna/work/maia/maia_doublets/output/{DETECTOR}_neutrinoGun40_digi_{RESOLUTION}",
    50: f"/ceph/users/atuna/work/maia/maia_doublets/output/{DETECTOR}_neutrinoGun50_digi_{RESOLUTION}",
    60: f"/ceph/users/atuna/work/maia/maia_doublets/output/{DETECTOR}_neutrinoGun60_digi_{RESOLUTION}",
    70: f"/ceph/users/atuna/work/maia/maia_doublets/output/{DETECTOR}_neutrinoGun70_digi_{RESOLUTION}",
    80: f"/ceph/users/atuna/work/maia/maia_doublets/output/{DETECTOR}_neutrinoGun80_digi_{RESOLUTION}",
    90: f"/ceph/users/atuna/work/maia/maia_doublets/output/{DETECTOR}_neutrinoGun90_digi_{RESOLUTION}",
    100: f"/ceph/users/atuna/work/maia/maia_doublets/output/{DETECTOR}_neutrinoGun100_digi_{RESOLUTION}",
    110: f"/ceph/users/atuna/work/maia/maia_doublets/output/{DETECTOR}_neutrinoGun110_digi_{RESOLUTION}",
    120: f"/ceph/users/atuna/work/maia/maia_doublets/output/{DETECTOR}_neutrinoGun120_digi_{RESOLUTION}",
}
PERCENTAGES = sorted(NEUTRINOGUNS.keys())
MAX_FILES = 10
OBJECTS = [
    "hits",
    "mds",
    "t2s",
    "t4s",
    # "t8s",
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
COLOR = {
    "hits": "red",
    "mds": "blue",
    "t2s": "green",
    "t4s": "orange",
    "t8s": "purple",
}
POWER_LAW_COORDS = {
    "hits": (0.16, 0.81),
    "mds": (0.19, 0.59),
    "t2s": (0.25, 0.35),
    "t4s": (0.50, 0.26),
    "t8s": (0.50, 0.50),
}


def main():
    plot = ScalingPlot()
    with PdfPages("fig-scaling.pdf") as pdf:
        plot.plot(pdf)


class ScalingPlot:

    def __init__(self):
        self.load_data()


    def load_data(self) -> None:
        self.data = {}
        for percentage, dirpath in NEUTRINOGUNS.items():
            self.data[percentage] = self.load_data_one_percentage(dirpath)


    def load_data_one_percentage(self, dirpath) -> dict:
        return {
            obj: self.load_data_one_object(dirpath, obj)
            for obj in OBJECTS
        }


    def load_data_one_object(self, dirpath: str, obj: str) -> float:
        """
        For example, load all the mds which have `md_ok=True`.
        And find the average number of mds per event like this.
        """
        okay = OKAY[obj]
        pklpath = f"{dirpath}/{obj}_*.pkl"
        fpaths = sorted(glob.glob(pklpath))[:MAX_FILES]
        if not fpaths:
            raise FileNotFoundError(f"No files found for {pklpath}")
        total = 0
        for fpath in fpaths:
            print(f"Loading {fpath} ...")
            df = pd.read_pickle(fpath)
            total += (df[okay].sum() if (okay is not None and len(df) > 0) else len(df))
        return total / len(fpaths)


    def plot(self, pdf):
        fig, ax = plt.subplots()
        for obj in OBJECTS:
            yields = np.array([self.data[percentage][obj] for percentage in PERCENTAGES])
            percentages = np.array(PERCENTAGES)
            ax.plot(percentages, yields, label=obj, marker="o", linestyle="None", color=COLOR[obj])

            # fit to power law
            mask = yields > 0
            text_x, text_y = POWER_LAW_COORDS[obj]
            name = NICKNAME[obj]
            coeffs = np.polyfit(np.log(percentages[mask]), np.log(yields[mask]), 1)
            fit = np.exp(coeffs[1]) * percentages ** coeffs[0]
            ax.plot(percentages[mask], fit[mask], linestyle="--", color=COLOR[obj])
            kwargs = dict(color=COLOR[obj], transform=ax.transAxes)
            ax.text(text_x, text_y, f"{name}: $N \\propto f^{{{coeffs[0]:.1f}}}$", **kwargs)

        padding_lo, padding_hi = 10, 9
        ax.set_xlim([min(percentages) - padding_lo, max(percentages) + padding_hi])
        ax.set_xlabel("Percentage of BIB considered")
        ax.set_ylabel("Average multiplicity per event", labelpad=20)
        ax.text(0.05, 1.01, DETECTOR_TAG, transform=ax.transAxes)

        # lin x, lin y
        # pdf.savefig(fig)

        # lin x, log y
        ax.semilogy()
        pdf.savefig(fig)

        # log x, log y
        # ax.semilogx()
        # ax.semilogy()
        # pdf.savefig(fig)

        # fin
        plt.close(fig)



if __name__ == "__main__":
    main()
