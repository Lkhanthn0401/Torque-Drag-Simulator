"""Generate the static figures used in README.md.  Run:  python make_figures.py"""

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from src.torque_drag import Hole, broomstick, buckling_status, run_td, surface_loads
from src.trajectory import minimum_curvature

MW, MU_C, MU_O, BLOCK = 10.5, 0.20, 0.30, 60000.0
survey = pd.read_csv("data/well_survey.csv")
traj = minimum_curvature(survey.md_ft, survey.inc_deg, survey.azi_deg)
hole = Hole(casing_shoe_md=8000.0)

# 1. Trajectory: 3D view and vertical section coloured by DLS
fig = plt.figure(figsize=(14, 5.5))
ax = fig.add_subplot(1, 2, 1, projection="3d")
sc = ax.scatter(traj.east_ft, traj.north_ft, traj.tvd_ft, c=traj.dls_deg100ft, cmap="turbo", s=12)
ax.plot(traj.east_ft, traj.north_ft, traj.tvd_ft, color="gray", lw=1)
ax.invert_zaxis()
ax.set_xlabel("East (ft)"); ax.set_ylabel("North (ft)"); ax.set_zlabel("TVD (ft)", labelpad=10)
ax.set_title("3D wellbore trajectory")
ax2 = fig.add_subplot(1, 2, 2)
ax2.scatter(traj.vsec_ft, traj.tvd_ft, c=traj.dls_deg100ft, cmap="turbo", s=14)
ax2.invert_yaxis()
ax2.set_xlabel("Horizontal departure (ft)"); ax2.set_ylabel("TVD (ft)")
ax2.set_title("Vertical section: KOP 2,500 ft, build 3°/100 ft to 60°")
ax2.grid(alpha=0.3)
fig.subplots_adjust(wspace=0.45)
fig.colorbar(sc, ax=[ax, ax2], shrink=0.8, label="DLS (°/100 ft)")
fig.savefig("figures/trajectory.png", dpi=150, bbox_inches="tight")

# 2. Broomstick chart
mus = [0.1, 0.2, 0.3, 0.4]
bs = broomstick(survey, MW, mus, BLOCK, hole=hole)
fig, ax = plt.subplots(figsize=(8, 8))
for mu, a in zip(mus, [0.35, 0.55, 0.75, 1.0]):
    d = bs[bs.mu == mu]
    ax.plot(d.hookload_pickup_lbf / 1000, d.bit_md_ft, color="firebrick", alpha=a,
            label=f"Pick-up μ = {mu}")
    ax.plot(d.hookload_slackoff_lbf / 1000, d.bit_md_ft, color="royalblue", alpha=a,
            label=f"Slack-off μ = {mu}")
d = bs[bs.mu == 0.1]
ax.plot(d.hookload_rotating_lbf / 1000, d.bit_md_ft, "k--", label="Rotating off bottom")
ax.invert_yaxis()
ax.set_xlabel("Hookload (klbf)"); ax.set_ylabel("Bit depth (ft MD)")
ax.set_title("Broomstick chart: expected hookload while tripping")
ax.grid(alpha=0.3); ax.legend(fontsize=8, ncol=2, loc="lower left")
fig.tight_layout()
fig.savefig("figures/broomstick.png", dpi=150)

# 3. Axial force and buckling limits while drilling
fig, axes = plt.subplots(1, 2, figsize=(12, 7), sharey=True)
for ax, wob in zip(axes, [25000.0, 90000.0]):
    df = run_td(survey, 11500.0, MW, MU_C, MU_O, hole=hole, wob=wob, bit_torque=3000.0)
    status = buckling_status(df, "drilling")
    ax.plot(df.tension_drilling_lbf / 1000, df.md_ft, lw=2.5, label="Axial force (drilling)")
    ax.plot(-df.f_sinusoidal_lbf / 1000, df.md_ft, "--", color="orange", label="Sinusoidal buckling limit")
    ax.plot(-df.f_helical_lbf / 1000, df.md_ft, "--", color="red", label="Helical buckling limit")
    buck = df[status != "none"]
    if not buck.empty:
        ax.scatter(buck.tension_drilling_lbf / 1000, buck.md_ft, color="red", s=8, zorder=3,
                   label="Buckled pipe")
    ax.axvline(0, color="gray", lw=0.8)
    ax.axhline(10600, color="k", lw=0.6, ls=":")
    ax.text(ax.get_xlim()[1] * 0.35, 10500, "top of BHA (HWDP + collars)", fontsize=8)
    ax.set_title(f"WOB = {wob / 1000:.0f} klbf")
    ax.set_xlabel("Axial force (klbf)   tension + / compression −")
    ax.set_xlim(-160, 250)
    ax.grid(alpha=0.3)
axes[0].invert_yaxis()
axes[0].set_ylabel("MD (ft)")
axes[0].legend(fontsize=8, loc="lower left")
fig.suptitle("Where the string goes into compression and buckles")
fig.tight_layout()
fig.savefig("figures/buckling.png", dpi=150)

loads = surface_loads(run_td(survey, 11500.0, MW, MU_C, MU_O, hole=hole, wob=25000, bit_torque=3000), BLOCK)
print({k: round(v) for k, v in loads.items()})
