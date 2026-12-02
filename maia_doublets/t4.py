"""
This module defines the T4Maker class, which creates a T4 from two T2s.
All T2s in layers 0-3 are considered for combination with T2s in layers 4-7.
The T2s are combined if they satisfy goodness criteria.
To avoid filling the memory with all possible combinations, combination is done with a groupby approach.

"""

import numpy as np
import pandas as pd
import logging
logger = logging.getLogger(__name__)

from maia_doublets.constants import BYTE_TO_MB, NO_MCP
from maia_doublets.constants import N_T4_PHI_SLICES
from maia_doublets.constants import N_LAYERS_IN_T4
from maia_doublets.constants import N_T8_PHI_SLICES, N_T8_ETA_SLICES, DETECTOR_MAX_ETA
from maia_doublets.constants import SPEED_OF_LIGHT, MAGNETIC_FIELD

class T4Maker:

    def __init__(
        self,
        signal: bool,
        cut_t4s: bool,
        calibs: dict,
        t2s: pd.DataFrame,
    ):
        self.df = None
        self.cutflow = None
        self.signal = signal
        self.cut_t4s = cut_t4s
        self.t2s = t2s.copy()
        memory = self.t2s.memory_usage(deep=True).sum() * BYTE_TO_MB
        logger.info(f"Making T4s. T2 dataframe size: {memory:.2f} MB")

        self.T4_DZ_CUT = calibs.get("t4_dz", np.zeros((10, 10)))
        self.T4_DR_CUT = calibs.get("t4_dr", np.zeros((10, 10)))
        self.T4_CHI2_XY_CUT = calibs.get("t4_chi2_xy", np.zeros((10, 10)))
        self.T4_CHI2_SZ_CUT = calibs.get("t4_chi2_sz", np.zeros((10, 10)))

        # how to merge lower and upper T2s into T4s
        self.merge_keys = [
            "file",
            "i_event",
            "t2_phi_slice",
            "t2_eta_slice",
        ]

        self.filter_t2s()
        self.sort_t2s()
        self.make_t4s()


    def filter_t2s(self):
        # only consider "good" t2s
        logger.info("Filtering T2s for T4s ...")
        self.t2s = self.t2s[ self.t2s["t2_ok"] ]
        memory = self.t2s.memory_usage(deep=True).sum() * BYTE_TO_MB
        logger.info(f"Memory usage after filtering T2s: {memory:.1f} MB")


    def sort_t2s(self):
        # sort T2s intuitively
        logger.info("Sorting T2s ...")
        cols = [
            "file",
            "i_event",
            "t2_gdoublelayer",
        ]
        self.t2s = self.t2s.sort_values(by=cols).reset_index(drop=True)


    def make_t4s(self) -> None:
        """
        Todo: add description of this T4-making algorithm
        """

        # split t2s into global doublelayer once, up front
        logger.info(f"Splitting T2s ...")
        t2s = {
            gdl: group.reset_index(drop=True)
            for gdl, group
            in self.t2s.groupby("t2_gdoublelayer", sort=True)
        }

        # make T4s from neighboring doublelayers
        gdoublelayer_pairs = [
            (0, 2), # IT
            (4, 6), # OT
        ]
        all_t4s, all_cutflows = [], []
        for (lower, upper) in gdoublelayer_pairs:
            if (lower not in t2s) or (upper not in t2s):
                logger.warning(f"No T2s in gdl={lower} and/or gdl={upper}, skipping ...")
                continue
            logger.info(f"Making T4s from gdl={lower} and gdl={upper} ...")
            lower_df = t2s[lower]
            upper_df = t2s[upper]
            t4s, cutflow = self.make_t4s_from_lower_upper(lower_df, upper_df)
            for col in cutflow:
                logger.info(f"T4s cutflow, gdl={lower}-{upper}, {col}: {cutflow[col]}")
            all_t4s.append(t4s)
            all_cutflows.append(cutflow)

        # check if any T4s were made
        if not all_t4s:
            logger.warning("No T4s were made!")
            self.df = pd.DataFrame()
            self.cutflow = pd.DataFrame()
            return

        # merge dataframes
        logger.info(f"Merging {len(all_t4s)} groups of T4s ...")
        self.df = pd.concat(all_t4s, ignore_index=True)

        # merge cutflow
        self.cutflow = pd.DataFrame(all_cutflows)
        for col in self.cutflow.columns:
            logger.info(f"T4s cutflow, {col}: {self.cutflow[col].sum()}")

        # announce memory
        memory = self.df.memory_usage(deep=True).sum() * BYTE_TO_MB
        logger.info(f"Memory usage of T4s: {memory:.1f} MB")



    def make_t4s_from_lower_upper(self, lower: pd.DataFrame, upper: pd.DataFrame) -> tuple[pd.DataFrame, list[dict]]:
        """
        Given an lower df and upper df, make T4s from their combinations
            For example, lower df could be T2s which span OT layers 0-3 (global doublelayer 4),
            and upper df could be T2s which span OT layers 4-7 (global doublelayer 6).
        """
        # get combinations of lower and upper
        # within neighboring phi/eta slices,
        # merging one phi slice of lower T2s at a time to limit memory
        logger.info(f"Total number of lower T2s: {len(lower)}")
        logger.info(f"Total number of upper T2s: {len(upper)}")
        lower_by_phi = {phi_slice: group for phi_slice, group in lower.groupby("t2_phi_slice", sort=False)}
        cands, cutflow = [], {}
        for phi_shift in (-1, 0, 1):
            for eta_shift in (-1, 0, 1):
                shifted = upper.assign(
                    t2_phi_slice=(upper["t2_phi_slice"] + phi_shift) % N_T4_PHI_SLICES,
                    t2_eta_slice=(upper["t2_eta_slice"] + eta_shift),
                )
                shifted_by_phi = {phi_slice: group for phi_slice, group in shifted.groupby("t2_phi_slice", sort=False)}
                n_merged, n_kept = 0, 0
                for phi_slice, lower_slice in lower_by_phi.items():
                    if phi_slice not in shifted_by_phi:
                        continue
                    t4s = lower_slice.merge(shifted_by_phi[phi_slice], on=self.merge_keys, suffixes=("_lower", "_upper"))
                    n_merged += len(t4s)

                    # when cutting, apply all cuts per slice to save memory:
                    # dz/dr first (cheap), then features and the remaining cuts
                    if self.cut_t4s:
                        t4s = self.add_basic_t4_features(t4s)
                        gdl_l = t4s["t2_gdoublelayer_lower"]
                        gdl_u = t4s["t2_gdoublelayer_upper"]
                        ok_dz = np.abs(t4s["t4_dz"]) < self.T4_DZ_CUT[gdl_l, gdl_u]
                        ok_dr = np.abs(t4s["t4_dr"]) < self.T4_DR_CUT[gdl_l, gdl_u]
                        t4s = t4s[ok_dz & ok_dr]
                        n_kept += len(t4s)
                        if len(t4s) == 0:
                            continue
                        t4s, slice_cutflow = self.consolidate_t4_features(t4s.copy())
                        for col, count in slice_cutflow.items():
                            cutflow[col] = cutflow.get(col, 0) + count

                    cands.append(t4s)
                logger.info(f"Merged phi_shift={phi_shift}, eta_shift={eta_shift}: {n_merged} candidates, {n_kept} pass dz/dr ...")

        # combine candidates into one dataframe
        logger.info(f"Concatenating T4s ...")
        t4s = pd.concat(cands, ignore_index=True) if cands else pd.DataFrame()

        # calculate T4 features and cuts, if not done per slice
        if not self.cut_t4s:
            t4s, cutflow = self.consolidate_t4_features(t4s)
        return t4s, cutflow


    def add_basic_t4_features(self, t4s: pd.DataFrame) -> pd.DataFrame:

        # the global doublelayer
        t4s["t4_gdoublelayer"] = t4s["t2_gdoublelayer_lower"]

        # rz projection
        slope_rz = np.divide(t4s["t2_z_upper"] - t4s["t2_z_lower"],
                             t4s["t2_r_upper"] - t4s["t2_r_lower"])
        t4s["t4_dz"] = t4s["t2_z_lower"] - t4s["t2_r_lower"] * slope_rz

        # xy projection
        slope_xy = np.divide(t4s["t2_y_upper"] - t4s["t2_y_lower"],
                             t4s["t2_x_upper"] - t4s["t2_x_lower"])
        intercept_xy = t4s["t2_y_lower"] - t4s["t2_x_lower"] * slope_xy
        t4s["t4_dr"] = np.abs(intercept_xy) / np.sqrt(1 + slope_xy**2)

        return t4s


    def consolidate_t4_features(self, t4s: pd.DataFrame) -> tuple[pd.DataFrame, list[dict]]:

        t4s = self.add_basic_t4_features(t4s)

        # assign truth info
        mcp_ok = t4s["i_mcp_lower"] == t4s["i_mcp_upper"]
        t4s["i_mcp"] = t4s["i_mcp_lower"].where(mcp_ok, NO_MCP)
        if self.signal:
            t4s["t4_first_exit"] = t4s["t2_first_exit_lower"] & t4s["t2_first_exit_upper"]
            t4s["t4_from_fiducial_mcp"] = t4s["t2_from_fiducial_mcp_lower"] & t4s["t2_from_fiducial_mcp_upper"]
            t4s["t4_detectable"] = mcp_ok & t4s["t2_detectable_lower"] & t4s["t2_detectable_upper"]
            for attr in [
                "mcp_pt",
                "mcp_eta",
                "mcp_phi",
                "mcp_pdg",
                "mcp_q",
                "mcp_vertex_r",
                "mcp_vertex_z",
                "mcp_qoverpt",
            ]:
                t4s[attr] = t4s[f"{attr}_lower"].where(mcp_ok, 0)

        # collect new columns
        new = {}

        # pass-through the hit positions as float64 for now
        for coord in ["x", "y", "r", "z"]:
            new[f"t4_{coord}_0"] = t4s[f"t2_{coord}_0_lower"].astype(np.float64)
            new[f"t4_{coord}_1"] = t4s[f"t2_{coord}_1_lower"].astype(np.float64)
            new[f"t4_{coord}_2"] = t4s[f"t2_{coord}_2_lower"].astype(np.float64)
            new[f"t4_{coord}_3"] = t4s[f"t2_{coord}_3_lower"].astype(np.float64)
            new[f"t4_{coord}_4"] = t4s[f"t2_{coord}_0_upper"].astype(np.float64)
            new[f"t4_{coord}_5"] = t4s[f"t2_{coord}_1_upper"].astype(np.float64)
            new[f"t4_{coord}_6"] = t4s[f"t2_{coord}_2_upper"].astype(np.float64)
            new[f"t4_{coord}_7"] = t4s[f"t2_{coord}_3_upper"].astype(np.float64)

        # more features
        new["t4_deta"] = t4s["t2_eta_upper"] - t4s["t2_eta_lower"]
        new["t4_dphi"] = t4s["t2_phi_upper"] - t4s["t2_phi_lower"]
        new["t4_dphi"] = (new["t4_dphi"] + np.pi) % (2 * np.pi) - np.pi
        new["t4_eta"] = 0.5 * (t4s["t2_eta_upper"] + t4s["t2_eta_lower"])
        new["t4_x"] = 0.5 * (t4s["t2_x_upper"] + t4s["t2_x_lower"])
        new["t4_y"] = 0.5 * (t4s["t2_y_upper"] + t4s["t2_y_lower"])
        new["t4_z"] = 0.5 * (t4s["t2_z_upper"] + t4s["t2_z_lower"])
        new["t4_r"] = 0.5 * (t4s["t2_r_upper"] + t4s["t2_r_lower"])
        new["t4_phi"] = np.arctan2(new["t4_y"], new["t4_x"])
        new["t4_phi_slice"] = np.floor((new["t4_phi"] + np.pi) / (2 * np.pi) * N_T8_PHI_SLICES).astype(np.int16)
        new["t4_eta_slice"] = np.floor((new["t4_eta"] + DETECTOR_MAX_ETA) / (2 * DETECTOR_MAX_ETA) * N_T8_ETA_SLICES).astype(np.int16)

        # angle differences (handle wraparound)
        new["t4_dtheta_rz"] = t4s["t2_theta_rz_upper"] - t4s["t2_theta_rz_lower"]
        new["t4_dtheta_rz"] = (new["t4_dtheta_rz"] + np.pi) % (2 * np.pi) - np.pi

        # find the circle (radius, x_center, y_center) formed from three hits of interest
        BAD_CHI2 = 1e6
        i0, i1, i2 = 0, 4, 7
        circle_d = 2 * (new[f"t4_x_{i0}"] * (new[f"t4_y_{i1}"] - new[f"t4_y_{i2}"]) +
                        new[f"t4_x_{i1}"] * (new[f"t4_y_{i2}"] - new[f"t4_y_{i0}"]) +
                        new[f"t4_x_{i2}"] * (new[f"t4_y_{i0}"] - new[f"t4_y_{i1}"]))
        circle_x = np.divide(new[f"t4_r_{i0}"]**2 * (new[f"t4_y_{i1}"] - new[f"t4_y_{i2}"]) +
                             new[f"t4_r_{i1}"]**2 * (new[f"t4_y_{i2}"] - new[f"t4_y_{i0}"]) +
                             new[f"t4_r_{i2}"]**2 * (new[f"t4_y_{i0}"] - new[f"t4_y_{i1}"]),
                             circle_d)
        circle_y = np.divide(new[f"t4_r_{i0}"]**2 * (new[f"t4_x_{i2}"] - new[f"t4_x_{i1}"]) +
                             new[f"t4_r_{i1}"]**2 * (new[f"t4_x_{i0}"] - new[f"t4_x_{i2}"]) +
                             new[f"t4_r_{i2}"]**2 * (new[f"t4_x_{i1}"] - new[f"t4_x_{i0}"]),
                             circle_d)
        circle_r = np.sqrt((new[f"t4_x_{i0}"] - circle_x)**2 + (new[f"t4_y_{i0}"] - circle_y)**2)
        circle_ok = circle_d != 0
        new["t4_pt"] = SPEED_OF_LIGHT * MAGNETIC_FIELD * circle_r * 1e-6
        if np.any(~circle_ok):
            logger.warning(f"Found {np.sum(~circle_ok)} invalid circles with circle_d = 0")
            raise ValueError("Invalid circles found, cannot calculate chi2_xy")

        # calculate the average diff
        diff2s = []
        for ix in range(N_LAYERS_IN_T4):
            circle_diff = np.sqrt((new[f"t4_x_{ix}"] - circle_x)**2 + (new[f"t4_y_{ix}"] - circle_y)**2) - circle_r
            diff2s.append(np.where(circle_ok, circle_diff**2, BAD_CHI2))
            new[f"t4_chi2_xy_{ix}"] = diff2s[-1]
        new[f"t4_chi2_xy"] = np.sum(diff2s, axis=0)

        # calculate chi2 for sz fit, where s is the arc length along the circle
        phis = [ np.arctan2(new[f"t4_y_{it}"] - circle_y, new[f"t4_x_{it}"] - circle_x) for it in range(N_LAYERS_IN_T4) ]
        dphis = [ (phi - phis[0] + np.pi) % (2 * np.pi) - np.pi for phi in phis ]
        pathlengths = [ circle_r * dphi for dphi in dphis ]
        for it in range(N_LAYERS_IN_T4):
            new[f"t4_s_{it}"] = pathlengths[it]

        # -------------------------- <Claude derivation> --------------------------
        # stack per-hit columns
        s_all = np.stack(pathlengths, axis=1)
        z_all = np.stack([ new[f"t4_z_{it}"] for it in range(N_LAYERS_IN_T4) ], axis=1)

        # row-wise least-squares line: z = z0_ref + tanlambda * s
        s_mean = s_all.mean(axis=1, keepdims=True)
        z_mean = z_all.mean(axis=1, keepdims=True)
        ds, dz = s_all - s_mean, z_all - z_mean
        s_ss = (ds * ds).sum(axis=1)                                 # (N,)
        s_sz = (ds * dz).sum(axis=1)                                 # (N,)
        tanlambda = s_sz / s_ss                                      # (N,)
        z0_ref    = z_mean.ravel() - tanlambda * s_mean.ravel()      # (N,)

        # residuals + quality metric, one per track
        resid = z_all - (z0_ref[:, None] + tanlambda[:, None] * s_all)
        resid2 = (resid ** 2).sum(axis=1)
        new[f"t4_chi2_sz"] = np.where(circle_ok, resid2, BAD_CHI2)
        for it in range(N_LAYERS_IN_T4):
            new[f"t4_chi2_sz_{it}"] = np.where(circle_ok, resid[:, it] ** 2, BAD_CHI2)
        # -------------------------- </Claude derivation> --------------------------

        # downscope the hit positions to float32
        for coord in ["x", "y", "r", "z"]:
            new[f"t4_{coord}_0"] = new[f"t4_{coord}_0"].astype(np.float32)
            new[f"t4_{coord}_1"] = new[f"t4_{coord}_1"].astype(np.float32)
            new[f"t4_{coord}_2"] = new[f"t4_{coord}_2"].astype(np.float32)
            new[f"t4_{coord}_3"] = new[f"t4_{coord}_3"].astype(np.float32)
            new[f"t4_{coord}_4"] = new[f"t4_{coord}_4"].astype(np.float32)
            new[f"t4_{coord}_5"] = new[f"t4_{coord}_5"].astype(np.float32)
            new[f"t4_{coord}_6"] = new[f"t4_{coord}_6"].astype(np.float32)
            new[f"t4_{coord}_7"] = new[f"t4_{coord}_7"].astype(np.float32)

        # rename some things
        rename = {
            "t2_system": "t4_system",
            "t2_system_lower": "t4_system_lower",
            "t2_system_upper": "t4_system_upper",
            "t2_gdoublelayer_lower": "t4_gdoublelayer_lower",
            "t2_gdoublelayer_upper": "t4_gdoublelayer_upper",
            "t2_module_lower": "t4_module_lower",
            "t2_module_upper": "t4_module_upper",
            "t2_sensor_lower": "t4_sensor_lower",
            "t2_sensor_upper": "t4_sensor_upper",
            "t2_dr_lower": "t4_dr_lower",
            "t2_dr_upper": "t4_dr_upper",
            "t2_dz_lower": "t4_dz_lower",
            "t2_dz_upper": "t4_dz_upper",
            "t2_ok_lower": "t4_t2_ok_lower",
            "t2_ok_upper": "t4_t2_ok_upper",
        }
        t4s = t4s.rename(columns=rename)

        # drop other cols
        dropcols = ["i_mcp_lower", "i_mcp_upper"]
        dropcols.extend([col for col in t4s.columns if col.startswith("hit_")])
        dropcols.extend([col for col in t4s.columns if col.startswith("md_")])
        dropcols.extend([col for col in t4s.columns if col.startswith("t2_")])
        dropcols.extend([col for col in t4s.columns if col.startswith("mcp_") and col.endswith("_lower")])
        dropcols.extend([col for col in t4s.columns if col.startswith("mcp_") and col.endswith("_upper")])
        t4s.drop(columns=dropcols, errors="ignore", inplace=True)

        # record some numbers
        cutflow = {"all": len(t4s)}

        # record some cut results
        gdl_l = t4s["t4_gdoublelayer_lower"]
        gdl_u = t4s["t4_gdoublelayer_upper"]
        t4s["t4_ok_dz"] = np.abs(t4s["t4_dz"]) < self.T4_DZ_CUT[gdl_l, gdl_u]
        t4s["t4_ok_dr"] = np.abs(t4s["t4_dr"]) < self.T4_DR_CUT[gdl_l, gdl_u]
        t4s["t4_ok_dphi"] = np.abs(new["t4_dphi"]) < np.pi / 2.0
        t4s["t4_ok_chi2_xy"] = np.abs(new[f"t4_chi2_xy"]) < self.T4_CHI2_XY_CUT[gdl_l, gdl_u]
        t4s["t4_ok_chi2_sz"] = np.abs(new[f"t4_chi2_sz"]) < self.T4_CHI2_SZ_CUT[gdl_l, gdl_u]
        t4s["t4_ok"] = (
            t4s["t4_ok_dphi"] &
            t4s["t4_ok_dz"] &
            t4s["t4_ok_dr"] &
            t4s["t4_ok_chi2_xy"] &
            t4s["t4_ok_chi2_sz"] &
            np.ones(len(t4s), dtype=bool)
        )
        if self.signal:
            t4s["t4_ok_mcp"] = t4s["i_mcp"] != NO_MCP
            t4s["t4_ok_first_exit"] = t4s["t4_first_exit"] == True
            t4s["t4_ok_from_fiducial_mcp"] = t4s["t4_from_fiducial_mcp"] == True

        # merge new columns into the df
        t4s = pd.concat([t4s, pd.DataFrame(new, index=t4s.index)], axis=1)

        # remove as desired
        for cut in [col for col in t4s.columns if col.startswith("t4_ok")]:
            cutflow[cut] = np.sum(t4s[cut])
        if self.cut_t4s:
            t4s = t4s[t4s["t4_ok"]]

        # fin
        return t4s, cutflow


