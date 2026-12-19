"""
Torque & Drag Simulator — Streamlit dashboard.
Run:  streamlit run app.py
"""

import numpy as np
import pandas as pd
import plotly.graph_objects as go
import streamlit as st

from src.torque_drag import (Hole, broomstick, buckling_status, default_string, run_td,
                             surface_loads)
from src.trajectory import minimum_curvature

st.set_page_config(page_title="Torque & Drag Simulator", layout="wide")
st.title("Torque & Drag Simulator")
st.caption("Minimum Curvature trajectory · Johancsik soft-string model · "
           "Paslay-Dawson / Chen buckling · oilfield units")

# ---------------------------------------------------------------- sidebar
with st.sidebar:
    st.header("Well survey")
    up = st.file_uploader("Upload survey CSV (md_ft, inc_deg, azi_deg)", type="csv")
    survey = pd.read_csv(up) if up is not None else pd.read_csv("data/well_survey.csv")
    shoe = st.number_input("9-5/8 in casing shoe (ft MD)", 0, int(survey.md_ft.max()), 8000, 100)

    st.header("Operating parameters")
    mw = st.slider("Mud weight (ppg)", 8.5, 16.0, 10.5, 0.1)
    mu_c = st.slider("Friction factor, cased hole", 0.05, 0.50, 0.20, 0.01)
    mu_o = st.slider("Friction factor, open hole", 0.05, 0.60, 0.30, 0.01)
    wob = st.slider("Weight on bit (klbf)", 0, 120, 25) * 1000.0
    bit_tq = st.slider("Bit torque (ft·lbf)", 0, 10000, 3000, 250)
    block = st.number_input("Travelling block weight (klbf)", 0, 200, 60) * 1000.0

    st.header("Limits")
    rig_cap = st.number_input("Rig hookload capacity (klbf)", 100, 1500, 500, 25) * 1000.0
    tq_limit = st.number_input("Drill pipe make-up torque (ft·lbf)", 5000, 80000, 30000, 1000)

traj = minimum_curvature(survey.md_ft, survey.inc_deg, survey.azi_deg)
td = float(survey.md_ft.max())
hole = Hole(casing_shoe_md=shoe)
string = default_string()
df = run_td(survey, td, mw, mu_c, mu_o, string, hole, wob=wob, bit_torque=bit_tq)
loads = surface_loads(df, block)

c1, c2, c3, c4, c5 = st.columns(5)
c1.metric("Pick-up", f"{loads['hookload_pickup_lbf'] / 1000:,.0f} klbf",
          "OK" if loads["hookload_pickup_lbf"] < rig_cap else "Over rig capacity",
          delta_color="normal" if loads["hookload_pickup_lbf"] < rig_cap else "inverse")
c2.metric("Rotating off bottom", f"{loads['hookload_rotating_lbf'] / 1000:,.0f} klbf")
c3.metric("Slack-off", f"{loads['hookload_slackoff_lbf'] / 1000:,.0f} klbf")
c4.metric("Drilling torque", f"{loads['torque_drilling_ftlbf']:,.0f} ft·lbf",
          "OK" if loads["torque_drilling_ftlbf"] < tq_limit else "Over make-up torque",
          delta_color="normal" if loads["torque_drilling_ftlbf"] < tq_limit else "inverse")
c5.metric("Max DLS", f"{traj.dls_deg100ft.max():.1f}°/100 ft")

tab1, tab2, tab3, tab4 = st.tabs(["3D trajectory", "Broomstick chart",
                                  "Tension & buckling", "Torque"])

# ---------------------------------------------------------------- tab 1
with tab1:
    fig = go.Figure(go.Scatter3d(
        x=traj.east_ft, y=traj.north_ft, z=traj.tvd_ft, mode="lines+markers",
        marker=dict(size=3, color=traj.dls_deg100ft, colorscale="Turbo",
                    colorbar=dict(title="DLS °/100ft")),
        line=dict(color="gray", width=3),
        text=[f"MD {m:,.0f} ft · Inc {i:.1f}° · DLS {d:.2f}" for m, i, d in
              zip(traj.md_ft, traj.inc_deg, traj.dls_deg100ft)], hoverinfo="text"))
    fig.update_layout(height=650, scene=dict(xaxis_title="East (ft)", yaxis_title="North (ft)",
                                             zaxis=dict(title="TVD (ft)", autorange="reversed")))
    st.plotly_chart(fig, width="stretch")
    st.dataframe(traj.round(2), width="stretch", height=250)

# ---------------------------------------------------------------- tab 2
with tab2:
    mus = st.multiselect("Friction factors to plot", [0.1, 0.15, 0.2, 0.25, 0.3, 0.35, 0.4],
                         default=[0.1, 0.2, 0.3, 0.4])
    bs = broomstick(survey, mw, sorted(mus) or [0.2], block, string, hole)
    fig = go.Figure()
    for mu in sorted(mus):
        d = bs[bs.mu == mu]
        fig.add_trace(go.Scatter(x=d.hookload_pickup_lbf / 1000, y=d.bit_md_ft,
                                 name=f"Pick-up μ={mu}", line=dict(color="firebrick"),
                                 opacity=0.4 + mu))
        fig.add_trace(go.Scatter(x=d.hookload_slackoff_lbf / 1000, y=d.bit_md_ft,
                                 name=f"Slack-off μ={mu}", line=dict(color="royalblue"),
                                 opacity=0.4 + mu))
    d0 = bs[bs.mu == sorted(mus)[0]] if mus else bs
    fig.add_trace(go.Scatter(x=d0.hookload_rotating_lbf / 1000, y=d0.bit_md_ft,
                             name="Rotating off bottom", line=dict(color="black", dash="dash")))
    fig.add_vline(x=rig_cap / 1000, line_color="red", annotation_text="Rig capacity")
    fig.update_yaxes(autorange="reversed", title="Bit depth (ft MD)")
    fig.update_xaxes(title="Hookload (klbf)")
    fig.update_layout(height=650)
    st.plotly_chart(fig, width="stretch")
    st.markdown("While tripping, the driller compares the real hookload with these curves. "
                "Readings drifting outside the expected lines point to **tight hole, "
                "poor hole cleaning or differential sticking** before it becomes stuck pipe.")

# ---------------------------------------------------------------- tab 3
with tab3:
    case = st.radio("Load case", ["drilling", "slackoff", "pickup", "rotating"],
                    format_func=lambda c: {"drilling": "Drilling (rotating, WOB on bit)",
                                           "slackoff": "Slack-off (running in)",
                                           "pickup": "Pick-up (pulling out)",
                                           "rotating": "Rotating off bottom"}[c],
                    horizontal=True)
    fig = go.Figure()
    fig.add_trace(go.Scatter(x=df[f"tension_{case}_lbf"] / 1000, y=df.md_ft, name="Axial force",
                             line=dict(width=3)))
    fig.add_trace(go.Scatter(x=-df.f_sinusoidal_lbf / 1000, y=df.md_ft,
                             name="Sinusoidal buckling limit", line=dict(color="orange", dash="dash")))
    fig.add_trace(go.Scatter(x=-df.f_helical_lbf / 1000, y=df.md_ft,
                             name="Helical buckling limit", line=dict(color="red", dash="dash")))
    fig.add_vline(x=0, line_color="gray")
    fig.add_hline(y=shoe, line_dash="dot", annotation_text="Casing shoe")
    fig.update_yaxes(autorange="reversed", title="MD (ft)")
    fig.update_xaxes(title="Axial force (klbf, tension +, compression −)")
    fig.update_layout(height=600)
    st.plotly_chart(fig, width="stretch")
    if case in ("drilling", "slackoff"):
        status = buckling_status(df, case)
        n_sin = int((status == "sinusoidal").sum())
        n_hel = int((status == "helical").sum())
        if n_hel:
            st.error(f"Helical buckling over {n_hel} elements: risk of lock-up and pipe fatigue. "
                     "Reduce WOB or add HWDP/collars.")
        elif n_sin:
            st.warning(f"Sinusoidal buckling over {n_sin} elements.")
        else:
            st.success("No buckling: compression stays inside the sinusoidal limit everywhere.")
        neutral = df[df[f"tension_{case}_lbf"] >= 0].md_ft.max()
        st.caption(f"Neutral point (tension → compression) at about {neutral:,.0f} ft MD.")

# ---------------------------------------------------------------- tab 4
with tab4:
    depths = np.arange(1000.0, td + 1, 250.0)
    rows = []
    for d in depths:
        s = surface_loads(run_td(survey, d, mw, mu_c, mu_o, string, hole, wob=wob,
                                 bit_torque=bit_tq, step=60.0))
        rows.append({"bit_md_ft": d, **s})
    tq = pd.DataFrame(rows)
    fig = go.Figure()
    fig.add_trace(go.Scatter(x=tq.torque_drilling_ftlbf, y=tq.bit_md_ft, name="Drilling torque"))
    fig.add_trace(go.Scatter(x=tq.torque_rotating_ftlbf, y=tq.bit_md_ft,
                             name="Rotating off-bottom torque", line=dict(dash="dash")))
    fig.add_vline(x=tq_limit, line_color="red", annotation_text="Make-up torque")
    fig.update_yaxes(autorange="reversed", title="Bit depth (ft MD)")
    fig.update_xaxes(title="Surface torque (ft·lbf)")
    fig.update_layout(height=600)
    st.plotly_chart(fig, width="stretch")
