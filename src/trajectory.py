"""
Wellbore trajectory from directional surveys using the Minimum Curvature Method.

Input  : MD (ft), inclination (deg), azimuth (deg)
Output : TVD, North, East (ft), dogleg (deg) and dogleg severity DLS (deg/100 ft)

For two survey stations (I1, A1) and (I2, A2) separated by dMD:
    beta = arccos( cos(I2 - I1) - sin I1 sin I2 (1 - cos(A2 - A1)) )   dogleg angle
    RF   = (2 / beta) tan(beta / 2)       ratio factor (1 when beta -> 0)
    dN   = dMD/2 (sin I1 cos A1 + sin I2 cos A2) RF
    dE   = dMD/2 (sin I1 sin A1 + sin I2 sin A2) RF
    dTVD = dMD/2 (cos I1 + cos I2) RF
"""

import numpy as np
import pandas as pd


def minimum_curvature(md, inc_deg, azi_deg) -> pd.DataFrame:
    md = np.asarray(md, dtype=float)
    inc = np.radians(np.asarray(inc_deg, dtype=float))
    azi = np.radians(np.asarray(azi_deg, dtype=float))
    n = len(md)
    tvd, north, east = np.zeros(n), np.zeros(n), np.zeros(n)
    dogleg, dls = np.zeros(n), np.zeros(n)
    tvd[0] = md[0] * np.cos(inc[0])   # first station assumed reached in a straight line
    for i in range(1, n):
        i1, i2, a1, a2 = inc[i - 1], inc[i], azi[i - 1], azi[i]
        dmd = md[i] - md[i - 1]
        cos_b = np.cos(i2 - i1) - np.sin(i1) * np.sin(i2) * (1 - np.cos(a2 - a1))
        beta = np.arccos(np.clip(cos_b, -1.0, 1.0))
        rf = 1.0 if beta < 1e-9 else 2.0 / beta * np.tan(beta / 2.0)
        north[i] = north[i - 1] + dmd / 2 * (np.sin(i1) * np.cos(a1) + np.sin(i2) * np.cos(a2)) * rf
        east[i] = east[i - 1] + dmd / 2 * (np.sin(i1) * np.sin(a1) + np.sin(i2) * np.sin(a2)) * rf
        tvd[i] = tvd[i - 1] + dmd / 2 * (np.cos(i1) + np.cos(i2)) * rf
        dogleg[i] = np.degrees(beta)
        dls[i] = dogleg[i] * 100.0 / dmd if dmd > 0 else 0.0
    return pd.DataFrame({"md_ft": md, "inc_deg": np.degrees(inc), "azi_deg": np.degrees(azi),
                         "tvd_ft": tvd, "north_ft": north, "east_ft": east,
                         "dogleg_deg": dogleg, "dls_deg100ft": dls,
                         "vsec_ft": np.hypot(north, east)})


def build_and_hold_survey(td_md=11500.0, kop=2500.0, build_rate=3.0, hold_inc=60.0,
                          azimuth=45.0, step=100.0) -> pd.DataFrame:
    """Synthetic J-type well: vertical to KOP, constant build, then tangent."""
    md = np.arange(0.0, td_md + step / 2, step)
    if md[-1] != td_md:
        md = np.append(md, td_md)
    end_build = kop + hold_inc / build_rate * 100.0
    inc = np.where(md <= kop, 0.0,
                   np.where(md <= end_build, (md - kop) * build_rate / 100.0, hold_inc))
    # add stations exactly at KOP and end of build so the arc is captured exactly
    extra = np.array([kop, end_build])
    md = np.unique(np.concatenate([md, extra[extra < td_md]]))
    inc = np.where(md <= kop, 0.0,
                   np.where(md <= end_build, (md - kop) * build_rate / 100.0, hold_inc))
    azi = np.where(inc > 0, azimuth, 0.0)
    return pd.DataFrame({"md_ft": md, "inc_deg": inc, "azi_deg": azi})


def resample(survey: pd.DataFrame, step=30.0, md_max=None) -> pd.DataFrame:
    """Interpolate inclination/azimuth onto a regular MD grid (up to md_max)."""
    md_max = survey.md_ft.max() if md_max is None else md_max
    grid = np.arange(0.0, md_max, step)
    grid = np.append(grid, md_max)
    inc = np.interp(grid, survey.md_ft, survey.inc_deg)
    # unwrap azimuth before interpolating so 359 -> 1 deg does not jump
    azi_unwrapped = np.degrees(np.unwrap(np.radians(survey.azi_deg)))
    azi = np.interp(grid, survey.md_ft, azi_unwrapped) % 360
    return pd.DataFrame({"md_ft": grid, "inc_deg": inc, "azi_deg": azi})
