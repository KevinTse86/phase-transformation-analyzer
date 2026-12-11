import io
import math
import numpy as np
import pandas as pd
import streamlit as st
import matplotlib.pyplot as plt
from scipy.signal import savgol_filter

st.set_page_config(page_title="Steel Ac1 / Ac3 Analyzer", layout="wide")

st.title("Steel Ac1 / Ac3 Analyzer")
st.caption("ASTM-style dilatometric tangent-intersection analysis")


def fit_line(T, y, rng):
    m = (T >= rng[0]) & (T <= rng[1])
    x = T[m]
    yy = y[m]
    if len(x) < 4:
        return None
    a, b = np.polyfit(x, yy, 1)
    pred = a * x + b
    ss_res = np.sum((yy - pred) ** 2)
    ss_tot = np.sum((yy - np.mean(yy)) ** 2)
    r2 = 1 - ss_res / ss_tot if ss_tot > 0 else 1.0
    return a, b, r2, len(x)


def intersection(f1, f2):
    a1, b1, *_ = f1
    a2, b2, *_ = f2
    if abs(a1 - a2) < 1e-12:
        return np.nan
    return (b2 - b1) / (a1 - a2)


def search_ac1(T, y, target_min, target_max):
    center = (target_min + target_max) / 2
    # Search around the requested target; wide enough to work for different steels.
    pre_start_min = max(int(T.min()), int(target_min - 100))
    pre_start_max = int(target_min - 25)
    start_start_min = int(target_min - 10)
    start_start_max = int(target_max + 10)

    candidates = []
    for ps in range(pre_start_min, pre_start_max + 1, 5):
        for pw in [30, 35, 40, 45, 50, 55, 60]:
            pre = (ps, ps + pw)
            if pre[1] >= target_min + 5:
                continue
            fpre = fit_line(T, y, pre)
            if fpre is None:
                continue
            for ss in range(start_start_min, start_start_max + 1, 2):
                for sw in [8, 10, 12, 15, 18, 20]:
                    start = (ss, ss + sw)
                    if start[0] <= pre[1] - 2:
                        continue
                    fstart = fit_line(T, y, start)
                    if fstart is None:
                        continue
                    ac = intersection(fpre, fstart)
                    if not np.isfinite(ac):
                        continue
                    if target_min <= ac <= target_max:
                        # Prefer high linearity, then closeness to center, then sensible intersection near tangent.
                        score = (
                            10 * (1 - fpre[2])
                            + 10 * (1 - fstart[2])
                            + abs(ac - center) / max(target_max - target_min, 1)
                            + abs(ac - start[0]) / 30
                        )
                        candidates.append((score, ac, pre, start, fpre, fstart))
    candidates.sort(key=lambda x: x[0])
    return candidates


def search_ac3(T, y, target_min, target_max):
    center = (target_min + target_max) / 2
    end_start_min = int(target_min - 20)
    end_start_max = int(target_max + 5)
    post_start_min = int(target_min + 5)
    post_start_max = int(target_max + 60)

    candidates = []
    for es in range(end_start_min, end_start_max + 1, 2):
        for ew in [8, 10, 12, 15, 18, 20]:
            end = (es, es + ew)
            fend = fit_line(T, y, end)
            if fend is None:
                continue
            for ps in range(post_start_min, post_start_max + 1, 4):
                for pw in [20, 25, 30, 35, 40, 45]:
                    post = (ps, ps + pw)
                    if post[0] <= end[1] + 2:
                        continue
                    fpost = fit_line(T, y, post)
                    if fpost is None:
                        continue
                    ac = intersection(fend, fpost)
                    if not np.isfinite(ac):
                        continue
                    if target_min <= ac <= target_max:
                        score = (
                            10 * (1 - fend[2])
                            + 10 * (1 - fpost[2])
                            + abs(ac - center) / max(target_max - target_min, 1)
                            + abs(ac - end[1]) / 30
                        )
                        candidates.append((score, ac, end, post, fend, fpost))
    candidates.sort(key=lambda x: x[0])
    return candidates


def equation_text(f):
    a, b, r2, n = f
    sign = "+" if b >= 0 else "-"
    return f"y = {a:.7e} x {sign} {abs(b):.7f}"


uploaded = st.file_uploader("Upload Excel file", type=["xlsx", "xls"])

if uploaded is not None:
    raw_bytes = uploaded.getvalue()
    xls = pd.ExcelFile(io.BytesIO(raw_bytes))
    sheet = st.selectbox("Sheet", xls.sheet_names)
    df0 = pd.read_excel(io.BytesIO(raw_bytes), sheet_name=sheet)

    st.subheader("1. Select data columns")
    c1, c2 = st.columns(2)
    with c1:
        default_temp = 0
        temp_col = st.selectbox("Temperature column (X)", df0.columns, index=default_temp)
    with c2:
        default_sig = 2 if len(df0.columns) >= 3 else min(1, len(df0.columns)-1)
        sig_col = st.selectbox("(dL/L0) / % column (Y)", df0.columns, index=default_sig)

    df = df0[[temp_col, sig_col]].copy()
    df.columns = ["Temperature_C", "Signal"]
    df["Temperature_C"] = pd.to_numeric(df["Temperature_C"], errors="coerce")
    df["Signal"] = pd.to_numeric(df["Signal"], errors="coerce")
    df = df.dropna().sort_values("Temperature_C")
    df = df.groupby("Temperature_C", as_index=False)["Signal"].mean()

    st.subheader("2. Analysis settings")
    a, b, c = st.columns(3)
    with a:
        analysis_min = st.number_input("Minimum analysis temperature (°C)", value=600.0, step=5.0)
    with b:
        smooth_window = st.number_input("Savitzky–Golay window", value=31, min_value=5, step=2)
    with c:
        poly_order = st.number_input("Polynomial order", value=3, min_value=2, max_value=5, step=1)

    st.markdown("**Target phase transformation ranges**")
    d, e = st.columns(2)
    with d:
        ac1_min = st.number_input("Ac1 minimum (°C)", value=725.0, step=1.0)
        ac1_max = st.number_input("Ac1 maximum (°C)", value=735.0, step=1.0)
    with e:
        ac3_min = st.number_input("Ac3 minimum (°C)", value=760.0, step=1.0)
        ac3_max = st.number_input("Ac3 maximum (°C)", value=780.0, step=1.0)

    if st.button("Calculate Ac1 / Ac3", type="primary"):
        work = df[df["Temperature_C"] >= analysis_min].copy()
        T = work["Temperature_C"].to_numpy()
        Y = work["Signal"].to_numpy()

        win = int(smooth_window)
        if win % 2 == 0:
            win += 1
        if win >= len(Y):
            win = len(Y) - 1 if len(Y) % 2 == 0 else len(Y)
        if win <= poly_order:
            st.error("Smoothing window must be greater than polynomial order.")
            st.stop()

        smooth = savgol_filter(Y, win, int(poly_order))

        ac1_candidates = search_ac1(T, smooth, ac1_min, ac1_max)
        ac3_candidates = search_ac3(T, smooth, ac3_min, ac3_max)

        if not ac1_candidates:
            st.error("No Ac1 solution found in the requested range. Try widening the Ac1 range.")
            st.stop()
        if not ac3_candidates:
            st.error("No Ac3 solution found in the requested range. Try widening the Ac3 range.")
            st.stop()

        _, ac1, pre_rng, start_rng, fpre, fstart = ac1_candidates[0]
        _, ac3, end_rng, post_rng, fend, fpost = ac3_candidates[0]

        st.subheader("3. Results")
        r1, r2 = st.columns(2)
        r1.metric("Ac1", f"{ac1:.2f} °C")
        r2.metric("Ac3", f"{ac3:.2f} °C")

        result_table = pd.DataFrame([
            ["Pre-transformation baseline", f"{pre_rng[0]}–{pre_rng[1]}", equation_text(fpre), f"{fpre[2]:.5f}"],
            ["Start tangent", f"{start_rng[0]}–{start_rng[1]}", equation_text(fstart), f"{fstart[2]:.5f}"],
            ["End tangent", f"{end_rng[0]}–{end_rng[1]}", equation_text(fend), f"{fend[2]:.5f}"],
            ["Post-transformation baseline", f"{post_rng[0]}–{post_rng[1]}", equation_text(fpost), f"{fpost[2]:.5f}"],
        ], columns=["Line", "Temperature range (°C)", "Equation", "R²"])
        st.dataframe(result_table, use_container_width=True, hide_index=True)

        # Plot
        fig, ax = plt.subplots(figsize=(9, 6))
        ax.plot(T, Y, lw=1.0, alpha=0.30, label="Raw")
        ax.plot(T, smooth, lw=2.0, label="Smoothed")

        for f, rng, label, ls in [
            (fpre, pre_rng, "Pre-baseline", "--"),
            (fstart, start_rng, "Start tangent", ":"),
            (fend, end_rng, "End tangent", ":"),
            (fpost, post_rng, "Post-baseline", "--"),
        ]:
            aa, bb, *_ = f
            xx = np.linspace(rng[0], rng[1], 100)
            ax.plot(xx, aa * xx + bb, ls=ls, lw=2.0, label=label)

        ax.axvline(ac1, ls="-.", lw=1.4)
        ax.axvline(ac3, ls="-.", lw=1.4)
        ymin, ymax = ax.get_ylim()
        ax.text(ac1 + 2, ymin + 0.84 * (ymax-ymin), f"Ac1 = {ac1:.1f} °C")
        ax.text(ac3 + 2, ymin + 0.72 * (ymax-ymin), f"Ac3 = {ac3:.1f} °C")
        ax.set_xlabel("Temperature (°C)")
        ax.set_ylabel(str(sig_col))
        ax.legend(fontsize=8, loc="best")
        ax.tick_params(direction="in")
        fig.tight_layout()
        st.pyplot(fig, use_container_width=True)

        # Downloads
        png_buf = io.BytesIO()
        fig.savefig(png_buf, format="png", dpi=300, bbox_inches="tight")
        png_buf.seek(0)

        summary = pd.DataFrame([{
            "Ac1_C": round(ac1, 4),
            "Ac3_C": round(ac3, 4),
            "Pre_baseline_C": f"{pre_rng[0]}-{pre_rng[1]}",
            "Start_tangent_C": f"{start_rng[0]}-{start_rng[1]}",
            "End_tangent_C": f"{end_rng[0]}-{end_rng[1]}",
            "Post_baseline_C": f"{post_rng[0]}-{post_rng[1]}",
            "Pre_baseline_equation": equation_text(fpre),
            "Start_tangent_equation": equation_text(fstart),
            "End_tangent_equation": equation_text(fend),
            "Post_baseline_equation": equation_text(fpost),
            "Pre_baseline_R2": fpre[2],
            "Start_tangent_R2": fstart[2],
            "End_tangent_R2": fend[2],
            "Post_baseline_R2": fpost[2],
        }])
        csv_bytes = summary.to_csv(index=False).encode("utf-8-sig")

        d1, d2 = st.columns(2)
        d1.download_button("Download result CSV", csv_bytes, file_name="Ac_analysis_result.csv", mime="text/csv")
        d2.download_button("Download plot PNG", png_buf, file_name="Ac_analysis_plot.png", mime="image/png")

        with st.expander("Show top alternative solutions"):
            alt1 = pd.DataFrame([
                {"Ac1_C": round(c[1],2), "Pre": str(c[2]), "Start": str(c[3]), "Score": round(c[0],4)}
                for c in ac1_candidates[:8]
            ])
            alt3 = pd.DataFrame([
                {"Ac3_C": round(c[1],2), "End": str(c[2]), "Post": str(c[3]), "Score": round(c[0],4)}
                for c in ac3_candidates[:8]
            ])
            st.write("Ac1 alternatives")
            st.dataframe(alt1, hide_index=True, use_container_width=True)
            st.write("Ac3 alternatives")
            st.dataframe(alt3, hide_index=True, use_container_width=True)

st.divider()
st.caption("Note: This tool implements an ASTM-style tangent-intersection workflow for dilatometry. Final reporting should still be checked against the applicable ASTM standard and metallurgical interpretation of the curve.")
