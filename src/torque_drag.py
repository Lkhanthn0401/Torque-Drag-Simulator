"""
Soft-string torque & drag model (Johancsik, Friesen & Dawson, SPE 11380, 1984)
with sinusoidal and helical buckling checks.

The string is split into short elements and integrated from the bit to surface.
For an element of buoyed weight W, average inclination I and changes dI, dA
(radians) over the element, with axial tension T at its lower end:

    Normal force   Fn = sqrt( (T dA sin I)^2 + (T dI + W sin I)^2 )
    Pick-up        dT = W cos I + mu Fn       (pulling out of hole)
    Slack-off      dT = W cos I - mu Fn       (running in hole)
    Rotating       dT = W cos I ;  dM = mu Fn r   (r = tool-joint radius)

Buckling (compression C = -T > 0):
    Inclined section, sinusoidal (Paslay & Dawson 1984):
        F_sin = 2 sqrt( E I w sin(inc) / r_c )
    Vertical section, critical load (Lubinski 1950):
        F_vert = 1.94 (E I w^2)^(1/3)
    Helical buckling (Chen & Cheatham 1990):  F_hel = 2 sqrt(2) F_sin
    with I = pipe-body moment of inertia, w = buoyed weight per inch,
    r_c = radial clearance between hole and pipe body.
    The larger of the inclined and vertical values is used, which keeps the
    limit finite near vertical. Curved-hole buckling is not modelled.
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np
import pandas as pd

from .trajectory import resample

E_STEEL = 30.0e6          # psi
STEEL_DENSITY_PPG = 65.5


@dataclass
class Component:
    name: str
    length: float        # ft (from the bit upwards; the top component fills to surface)
    weight: float        # lb/ft in air (adjusted for tool joints)
    od: float            # in, pipe body
    id: float            # in
    tj_od: float         # in, tool-joint OD (contact radius for torque)

    @property
    def moment_of_inertia(self):
        return np.pi / 64 * (self.od ** 4 - self.id ** 4)


def default_string():
    return [Component("Drill collars 6-1/2in", 300.0, 91.7, 6.5, 2.8125, 6.5),
            Component("HWDP 5in", 600.0, 49.3, 5.0, 3.0, 6.5),
            Component("Drill pipe 5in 19.5#", 1e9, 22.6, 5.0, 4.276, 6.625)]


@dataclass
class Hole:
    casing_shoe_md: float = 8000.0
    casing_id: float = 8.681        # in, 9-5/8 in casing
    open_hole: float = 8.5          # in


def buoyancy_factor(mw_ppg):
    return 1.0 - mw_ppg / STEEL_DENSITY_PPG


def _component_at(distance_from_bit, string):
    acc = 0.0
    for c in string:
        acc += c.length
        if distance_from_bit <= acc:
            return c
    return string[-1]


def critical_buckling_loads(comp: Component, inc_deg, hole_d, mw):
    """Return (sinusoidal, helical) critical compressive loads in lbf."""
    w = comp.weight * buoyancy_factor(mw) / 12.0           # lb/in
    ei = E_STEEL * comp.moment_of_inertia
    rc = max((hole_d - comp.od) / 2.0, 0.05)               # in
    f_incl = 2.0 * np.sqrt(ei * w * max(np.sin(np.radians(inc_deg)), 0.0) / rc)
    f_vert = 1.94 * (ei * w ** 2) ** (1.0 / 3.0)
    f_sin = max(f_incl, f_vert)
    return f_sin, 2.0 * np.sqrt(2.0) * f_sin


def run_td(survey: pd.DataFrame, bit_md: float, mw: float, mu_cased: float, mu_open: float,
           string=None, hole: Hole | None = None, wob: float = 0.0, bit_torque: float = 0.0,
           step: float = 30.0):
    """Soft-string run with the bit at bit_md.

    Returns a DataFrame (top-to-bottom) with tension for pick-up, slack-off,
    rotating off bottom and drilling (rotating on bottom with WOB), torque,
    and buckling limits along the string.
    """
    string = default_string() if string is None else string
    hole = Hole() if hole is None else hole
    bf = buoyancy_factor(mw)
    pts = resample(survey, step, md_max=bit_md)
    md = pts.md_ft.values
    inc = np.radians(pts.inc_deg.values)
    azi = np.radians(np.degrees(np.unwrap(np.radians(pts.azi_deg.values))))

    t_pu = t_so = t_rot = 0.0
    t_drl = -wob
    m_rot, m_drl = 0.0, bit_torque
    rows = [(md[-1], t_pu, t_so, t_rot, t_drl, m_rot, m_drl, np.nan, np.nan, "")]
    for i in range(len(md) - 1, 0, -1):
        top, bot = md[i - 1], md[i]
        length = bot - top
        mid = 0.5 * (top + bot)
        comp = _component_at(bit_md - mid, string)
        w_el = comp.weight * bf * length
        i_avg = 0.5 * (inc[i] + inc[i - 1])
        d_inc = inc[i] - inc[i - 1]
        d_azi = azi[i] - azi[i - 1]
        mu = mu_cased if mid <= hole.casing_shoe_md else mu_open
        r_ft = comp.tj_od / 2.0 / 12.0

        def normal(t):
            return np.sqrt((t * d_azi * np.sin(i_avg)) ** 2 + (t * d_inc + w_el * np.sin(i_avg)) ** 2)

        axial = w_el * np.cos(i_avg)
        t_pu += axial + mu * normal(t_pu)
        t_so += axial - mu * normal(t_so)
        fn_rot = normal(t_rot)
        t_rot += axial
        m_rot += mu * fn_rot * r_ft
        fn_drl = normal(t_drl)
        t_drl += axial
        m_drl += mu * fn_drl * r_ft

        hole_d = hole.casing_id if mid <= hole.casing_shoe_md else hole.open_hole
        f_sin, f_hel = critical_buckling_loads(comp, np.degrees(i_avg), hole_d, mw)
        rows.append((top, t_pu, t_so, t_rot, t_drl, m_rot, m_drl, f_sin, f_hel, comp.name))

    df = pd.DataFrame(rows, columns=["md_ft", "tension_pickup_lbf", "tension_slackoff_lbf",
                                     "tension_rotating_lbf", "tension_drilling_lbf",
                                     "torque_rotating_ftlbf", "torque_drilling_ftlbf",
                                     "f_sinusoidal_lbf", "f_helical_lbf", "component"])
    return df.iloc[::-1].reset_index(drop=True)


def surface_loads(df: pd.DataFrame, block_weight: float = 0.0):
    top = df.iloc[0]
    return {
        "hookload_pickup_lbf": top.tension_pickup_lbf + block_weight,
        "hookload_slackoff_lbf": top.tension_slackoff_lbf + block_weight,
        "hookload_rotating_lbf": top.tension_rotating_lbf + block_weight,
        "hookload_drilling_lbf": top.tension_drilling_lbf + block_weight,
        "torque_rotating_ftlbf": top.torque_rotating_ftlbf,
        "torque_drilling_ftlbf": top.torque_drilling_ftlbf,
    }


def buckling_status(df: pd.DataFrame, case="slackoff"):
    """Classify every element as none / sinusoidal / helical buckling."""
    comp = -df[f"tension_{case}_lbf"]
    status = np.where(comp > df.f_helical_lbf, "helical",
                      np.where(comp > df.f_sinusoidal_lbf, "sinusoidal", "none"))
    return pd.Series(status, index=df.index)


def broomstick(survey, mw, friction_factors, block_weight=0.0, string=None, hole=None,
               depths=None, step=60.0):
    """Hookload vs bit depth for several friction factors (the 'broomstick' chart).
    The same friction factor is applied in cased and open hole."""
    if depths is None:
        depths = np.arange(500.0, survey.md_ft.max() + 1, 250.0)
    rows = []
    for d in depths:
        for mu in friction_factors:
            df = run_td(survey, d, mw, mu, mu, string, hole, step=step)
            s = surface_loads(df, block_weight)
            rows.append({"bit_md_ft": d, "mu": mu, **s})
    return pd.DataFrame(rows)
