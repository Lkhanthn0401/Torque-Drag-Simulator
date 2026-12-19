"""Physics benchmarks for the trajectory and torque & drag models.  Run:  python -m pytest -v"""

import numpy as np
import pandas as pd
import pytest

from src.torque_drag import (Component, Hole, buoyancy_factor, critical_buckling_loads,
                             run_td, surface_loads)
from src.trajectory import build_and_hold_survey, minimum_curvature


def single_pipe(weight=22.6):
    return [Component("Pipe", 1e9, weight, 5.0, 4.276, 6.625)]


def straight_survey(inc, md=10000.0):
    md_pts = np.arange(0, md + 1, 100.0)
    return pd.DataFrame({"md_ft": md_pts, "inc_deg": inc, "azi_deg": 0.0})


# ---- Trajectory -----------------------------------------------------------------
def test_vertical_well_tvd_equals_md():
    sv = straight_survey(0.0)
    t = minimum_curvature(sv.md_ft, sv.inc_deg, sv.azi_deg)
    assert np.allclose(t.tvd_ft, t.md_ft)
    assert np.allclose(t.vsec_ft, 0.0)


def test_circular_arc_is_exact():
    """Build 0 -> 90 deg at 3 deg/100 ft: a circular arc of radius R = 18000 / (pi * 3).
    Minimum curvature is exact for circular arcs, so TVD gain and departure both equal R."""
    sv = build_and_hold_survey(td_md=4000.0, kop=1000.0, build_rate=3.0, hold_inc=90.0)
    t = minimum_curvature(sv.md_ft, sv.inc_deg, sv.azi_deg)
    radius = 18000.0 / (np.pi * 3.0)
    end = t[t.md_ft == 4000.0].iloc[0]
    assert end.tvd_ft == pytest.approx(1000.0 + radius, abs=0.01)
    assert end.vsec_ft == pytest.approx(radius, abs=0.01)


def test_dogleg_severity_in_build_section():
    sv = build_and_hold_survey()
    t = minimum_curvature(sv.md_ft, sv.inc_deg, sv.azi_deg)
    build = t[(t.md_ft > 2500) & (t.md_ft <= 4500)]
    assert np.allclose(build.dls_deg100ft, 3.0, atol=1e-6)


# ---- Torque & drag ----------------------------------------------------------------
def test_buoyancy_factor():
    assert buoyancy_factor(10.0) == pytest.approx(1 - 10.0 / 65.5)


def test_vertical_well_hookload_equals_buoyed_weight():
    """Vertical, no doglegs: hookload = buoyed string weight + block, for any friction."""
    sv = straight_survey(0.0)
    df = run_td(sv, 10000.0, 12.0, 0.3, 0.3, string=single_pipe())
    loads = surface_loads(df, block_weight=50000.0)
    expected = 22.6 * 10000.0 * buoyancy_factor(12.0) + 50000.0
    for case in ("pickup", "slackoff", "rotating"):
        assert loads[f"hookload_{case}_lbf"] == pytest.approx(expected, rel=1e-9)


def test_zero_friction_gives_zero_torque_and_equal_hookloads():
    sv = build_and_hold_survey()
    df = run_td(sv, 11500.0, 10.5, 0.0, 0.0)
    loads = surface_loads(df)
    assert loads["torque_rotating_ftlbf"] == pytest.approx(0.0, abs=1e-6)
    assert loads["hookload_pickup_lbf"] == pytest.approx(loads["hookload_slackoff_lbf"])
    assert loads["hookload_pickup_lbf"] == pytest.approx(loads["hookload_rotating_lbf"])


def test_inclined_plane_analytical_solution():
    """Straight hole at constant inclination: T = w L (cos I +/- mu sin I) exactly."""
    inc, mu, mw, length = 45.0, 0.25, 10.0, 8000.0
    sv = straight_survey(inc, md=length)
    df = run_td(sv, length, mw, mu, mu, string=single_pipe())
    w = 22.6 * buoyancy_factor(mw)
    i = np.radians(inc)
    loads = surface_loads(df)
    assert loads["hookload_pickup_lbf"] == pytest.approx(w * length * (np.cos(i) + mu * np.sin(i)))
    assert loads["hookload_slackoff_lbf"] == pytest.approx(w * length * (np.cos(i) - mu * np.sin(i)))
    # rotating torque = mu * normal force * tool-joint radius
    r_ft = 6.625 / 2 / 12
    assert loads["torque_rotating_ftlbf"] == pytest.approx(mu * w * length * np.sin(i) * r_ft)


def test_pickup_above_rotating_above_slackoff_in_deviated_well():
    sv = build_and_hold_survey()
    loads = surface_loads(run_td(sv, 11500.0, 10.5, 0.2, 0.3))
    assert loads["hookload_pickup_lbf"] > loads["hookload_rotating_lbf"] > loads["hookload_slackoff_lbf"]


def test_more_friction_widens_the_broomstick():
    sv = build_and_hold_survey()
    low = surface_loads(run_td(sv, 11500.0, 10.5, 0.1, 0.1))
    high = surface_loads(run_td(sv, 11500.0, 10.5, 0.4, 0.4))
    assert high["hookload_pickup_lbf"] > low["hookload_pickup_lbf"]
    assert high["hookload_slackoff_lbf"] < low["hookload_slackoff_lbf"]


# ---- Buckling -------------------------------------------------------------------
def test_paslay_dawson_formula():
    c = single_pipe()[0]
    mw, inc, hole = 10.0, 60.0, 8.5
    f_sin, f_hel = critical_buckling_loads(c, inc, hole, mw)
    w = 22.6 * buoyancy_factor(mw) / 12
    rc = (hole - 5.0) / 2
    expected = 2 * np.sqrt(30e6 * c.moment_of_inertia * w * np.sin(np.radians(inc)) / rc)
    assert f_sin == pytest.approx(expected)
    assert f_hel == pytest.approx(2 * np.sqrt(2) * expected)


def test_buckling_limit_grows_with_inclination():
    c = single_pipe()[0]
    loads = [critical_buckling_loads(c, inc, 8.5, 10.0)[0] for inc in (10, 30, 60, 90)]
    assert all(a < b for a, b in zip(loads, loads[1:]))
