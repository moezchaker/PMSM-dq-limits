"""Draw every figure of README.md and docs/derivations.md from pmsm.py.   Run: python make_figures.py"""
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pmsm as P
from pmsm import SALIENT as m

OUT = Path(__file__).resolve().parent / "figures"
INK, GREY, LIGHT = "#222222", "#6b6b6b", "#b9b9b9"
BLUE, AMBER, VIOLET, COPPER, GREEN = "#2a78d6", "#d08a1d", "#7a5fb5", "#a3552f", "#2e8b57"
AMBER_TEXT = "#96600c"                       # same amber, darker: easier to read as text
SOLID, LONG, SHORT = "-", (0, (7, 1.6)), (0, (2.2, 1.1))
ZONES = {"MTPA": (BLUE, SOLID), "FW": (AMBER, LONG), "MTPV": (VIOLET, SHORT)}
MARK = dict(marker="o", ms=7, mec="white", mew=1.2, zorder=6, ls="none")
HALO = dict(facecolor="white", edgecolor="none", pad=1.2)

plt.rcParams.update({
    "font.family": "DejaVu Sans", "font.size": 11, "axes.labelsize": 11, "axes.titlesize": 11,
    "xtick.labelsize": 10, "ytick.labelsize": 10, "axes.titlelocation": "left",
    "figure.facecolor": "white", "axes.facecolor": "white", "savefig.facecolor": "white",
    "axes.grid": True, "grid.color": "#e6e6e6", "grid.linewidth": 0.7, "axes.axisbelow": True,
    "axes.edgecolor": "#9a9a9a", "axes.linewidth": 0.8, "xtick.color": "#9a9a9a", "ytick.color": "#9a9a9a",
    "xtick.labelcolor": INK, "ytick.labelcolor": INK, "text.color": INK, "axes.labelcolor": INK,
    "axes.spines.top": False, "axes.spines.right": False, "lines.linewidth": 2.2,
    "svg.fonttype": "path", "svg.hashsalt": "pmsm-dq-limits", "figure.constrained_layout.use": True,
    "figure.constrained_layout.h_pad": 0.12, "figure.constrained_layout.w_pad": 0.12})

rad = lambda rpm: P.w_from_rpm(m, rpm)       # rpm -> electrical rad/s
W_BASE = P.base_speed(m, rs=False)
W_MTPV = P._bisect(lambda w: np.hypot(*P.mtpv(m, w, False)) - m.Imax, rad(8000), rad(15000))
W_END = rad(15000)
BASE, MTPV = P.rpm_from_w(m, W_BASE), P.rpm_from_w(m, W_MTPV)
rpm_text = lambda n: f"{n:,.0f} rpm" if n >= 1e4 else f"{n:.0f} rpm"


def save(fig, name):
    OUT.mkdir(exist_ok=True)
    fig.savefig(OUT / f"{name}.svg", metadata={"Date": None})
    plt.close(fig)
    print("figures/" + name + ".svg")


def arrow(ax, start, end, color, lw=2.6, ls="-"):
    ax.annotate("", end, start, zorder=5,
                arrowprops=dict(arrowstyle="-|>,head_width=.28,head_length=.6", color=color, lw=lw, ls=ls,
                                shrinkA=0, shrinkB=0))


def limit_curve(w_list, sign=1):
    """Highest torque at each speed, Rs = 0: arrays id, iq, T."""
    a = np.array([P.max_torque(m, w, False, sign)[:2] for w in w_list]).T
    return a[0], a[1], P.torque(m, *a)


# ------------------------------------------------------------------ the dq plane of graphs 3, 4, 5
def dq_plane():
    fig, ax = plt.subplots(figsize=(6, 6))
    ax.set(xlim=(-255, 85), ylim=(-178, 178), aspect="equal",
           xlabel="$i_d$ (A, peak)", ylabel="$i_q$ (A, peak)",
           xticks=range(-240, 81, 40), yticks=range(-160, 161, 40))
    ax.axhline(0, color="#9a9a9a", lw=0.9)
    ax.axvline(0, color="#9a9a9a", lw=0.9)
    a = np.linspace(0, 2 * np.pi, 400)
    ax.plot(m.Imax * np.cos(a), m.Imax * np.sin(a), color=GREY, ls=":", lw=1.8)
    return fig, ax


def ellipse(ax, w, ls=(0, (5, 3)), lw=1.4):
    ax.plot(*P.voltage_limit(m, w, rs=False, n=721), color=AMBER, ls=ls, lw=lw)


# ------------------------------------------------------------------ README
def fig1():
    d, q = P.mtpa(m, m.Imax)
    fd, fq = 1e3 * (m.psi + m.Ld * d), 1e3 * m.Lq * q                     # mWb
    fig, ax = plt.subplots(figsize=(6, 5.6))
    ax.fill([0, fd, fd + d, d], [0, fq, fq + q, q], color="#ececec", lw=0)
    ax.plot([fd, fd + d, d], [fq, fq + q, q], color=GREY, lw=1, ls=":")
    arrow(ax, (0, 0), (d, q), BLUE)
    arrow(ax, (0, 0), (fd, fq), INK, ls="-")
    ax.text(d - 8, q - 22, "current $i$\n160 A", color=BLUE, ha="right", va="center")
    ax.text(fd + 10, fq - 22, f"total flux\n{np.hypot(fd, fq):.0f} mWb", va="center")
    area = np.hypot(fd, fq) * m.Imax * np.sin(np.arctan2(q, d) - np.arctan2(fq, fd)) / 1e3
    ax.text((fd + d) / 2, (fq + q) / 2 + 5, f"area\n{area:.1f} Wb·A", ha="center", va="center")
    ax.text(28, 232, f"torque = 1.5 p × area\n= 4.5 × {area:.1f}\n= {4.5 * area:.1f} N·m", va="center")
    ax.set(xlim=(-172, 172), ylim=(-15, 285), aspect="equal",
           xlabel="d axis (magnet north): A for current, mWb for flux",
           ylabel="q axis: A for current, mWb for flux")
    save(fig, "1_flux_and_current")


def fig2():
    b = np.linspace(0, 90, 361)
    i_d, i_q = -m.Imax * np.sin(np.radians(b)), m.Imax * np.cos(np.radians(b))
    magnet, reluctance = 1.5 * m.p * m.psi * i_q, -1.5 * m.p * m.D * i_d * i_q
    d, q = P.mtpa(m, m.Imax)
    best = np.degrees(np.arctan2(-d, q))
    fig, ax = plt.subplots(figsize=(6, 4.3))
    ax.plot(b, magnet + reluctance, color=INK)
    ax.plot(b, magnet, color=GREY, ls=LONG)
    ax.plot(b, reluctance, color=COPPER, ls=SHORT)
    ax.plot(best, P.torque(m, d, q), color=BLUE, **MARK)
    ax.plot(0, magnet[0], color=INK, clip_on=False, **MARK)
    ax.text(best, 65.5, f"{P.torque(m, d, q):.1f} N·m at {best:.0f}°", color=BLUE, ha="center")
    ax.text(2.5, magnet[0] - 7.5, f"{magnet[0]:.1f} N·m\n($i_d$ = 0)", va="center")
    ax.text(57, 54, "sum")
    ax.text(35, 37, "magnet", color=GREY)
    ax.text(25, 18, "reluctance", color=COPPER)
    ax.set(xlim=(0, 90), ylim=(0, 72), xticks=range(0, 91, 15), xlabel="current angle, from the q axis towards −d (degrees)",
           ylabel="torque at 160 A (N·m)")
    save(fig, "2_two_torques")


def fig3():
    fig, ax = dq_plane()
    x = np.linspace(-255, 85, 300)
    top = P.torque(m, *P.mtpa(m, m.Imax))
    for T in (20, 40, top):
        for s in (1, -1):
            y = s * T / (1.5 * m.p * (m.psi - m.D * x))
            ax.plot(x, y, color=LIGHT, lw=1.3)
            ax.text(-250, y[4], f"{s * T:.3g} N·m".replace("-", "−"), color=GREY, va="center", bbox=HALO)
    I = np.linspace(0, m.Imax, 100)
    d, q = P.mtpa(m, I)
    ax.plot(d, q, color=BLUE, lw=3)
    ax.plot(d, -q, color=BLUE, lw=3)
    ax.plot([d[-1]] * 2, [q[-1], -q[-1]], color=BLUE, **MARK)
    ax.text(-98, 154, "the circle touches\nthe 62.5 N·m line", ha="right", va="center")
    ax.text(-33, 82, "MTPA", color=BLUE)
    ax.text(-26, 168, "160 A", color=GREY, ha="center", va="center")
    ax.text(80, 10, "driving", color=GREY, ha="right")
    ax.text(80, -10, "braking", color=GREY, ha="right", va="top")
    save(fig, "3_mtpa")


def fig4():
    fig, ax = dq_plane()
    centre = -m.psi / m.Ld
    for w, ls in ((W_BASE, (0, (8, 2))), (rad(9000), (0, (5, 2.5))), (W_END, (0, (2.5, 2)))):
        ellipse(ax, w, ls, 2)
        ax.text(centre, m.Vmax / w / m.Lq + 4, rpm_text(P.rpm_from_w(m, w)), color=AMBER_TEXT, ha="center",
                bbox=HALO)
    ax.plot(centre, 0, color=INK, **{**MARK, "marker": "P", "ms": 9})
    ax.text(centre, -9, "centre −120 A", ha="center", va="top", bbox=HALO)
    ax.text(-26, 168, "160 A", color=GREY, ha="center", va="center")
    save(fig, "4_voltage_limit")


def path(ax, sign):
    d, q = P.mtpa(m, np.linspace(0, m.Imax, 100))
    ax.plot(d, sign * q, color=BLUE, lw=3.4)
    for lo, hi, zone in ((W_BASE, W_MTPV, "FW"), (W_MTPV, W_END, "MTPV")):
        d, q, _ = limit_curve(np.linspace(lo, hi, 200), sign)
        ax.plot(d, q, color=ZONES[zone][0], ls=ZONES[zone][1], lw=3.4)
    d, q, _ = limit_curve([W_BASE, W_MTPV, W_END], sign)
    for x, y, c in zip(d, q, (BLUE, VIOLET, VIOLET)):
        ax.plot(x, y, color=c, **MARK)
    return d, q


def fig5():
    fig, ax = dq_plane()
    for w in (W_BASE, W_MTPV):
        ellipse(ax, w, lw=1.1)
    path(ax, -1)
    d, q = path(ax, 1)
    ax.text(d[0] - 2, q[0] + 9, rpm_text(BASE), ha="right", bbox=HALO)
    ax.text(d[1] - 7, q[1] + 5, rpm_text(MTPV), ha="right", bbox=HALO)
    ax.text(d[2] + 9, q[2] - 8, rpm_text(15000), va="center", bbox=HALO)
    ax.text(-33, 82, "MTPA", color=BLUE)
    ax.text(-137, 97, "flux weakening", color=AMBER_TEXT, ha="right", bbox=HALO)
    ax.text(-160, 27, "MTPV", color=VIOLET, ha="right", bbox=HALO)
    ax.text(80, 10, "driving", color=GREY, ha="right")
    ax.text(80, -10, "braking", color=GREY, ha="right", va="top")
    ax.text(-26, 168, "160 A", color=GREY, ha="center", va="center")
    save(fig, "5_whole_path")


def fig5b():
    """Part torque: the arrow leaves MTPA and stays inside the circle."""
    fig, ax = plt.subplots(figsize=(6, 4.1))
    a = np.linspace(0, np.pi, 300)
    ax.plot(m.Imax * np.cos(a), m.Imax * np.sin(a), color=GREY, ls=":", lw=1.8)
    d, q = P.mtpa(m, np.linspace(0, m.Imax, 100))
    fd, fq, _ = limit_curve(np.linspace(W_BASE, W_MTPV, 200))
    v = np.array([P.mtpv(m, w, False) for w in np.geomspace(W_MTPV, 100 * W_MTPV, 300)]).T
    ax.fill(np.r_[d, fd, v[0]], np.r_[q, fq, v[1]], color="#faf0dc", lw=0)
    ax.plot(d, q, color=BLUE, lw=3.4)
    ax.plot(fd, fq, color=AMBER, lw=3.4, ls=LONG)
    ax.plot(*v, color=VIOLET, lw=3.4, ls=SHORT)
    for T, x_arrow in ((30, -92), (12, -64)):
        r = np.array([P.reference(m, T, rad(n), False)[:2] for n in np.linspace(500, 40000, 1200)])
        r = r[np.abs(P.torque(m, *r.T) - T) < 0.05]
        ax.plot(*r.T, color=GREEN, lw=2.4)
        ax.plot(*r[0], color=GREEN, **MARK)
        k = np.argmin(np.abs(r[:, 0] - x_arrow))
        u = (r[k] - r[k - 3]) / np.hypot(*(r[k] - r[k - 3]))
        arrow(ax, r[k] - 4 * u, r[k] + 4 * u, GREEN)
    ax.text(-36, 112, "MTPA", color=BLUE)
    ax.text(-128, 128, "full torque:\non the circle", color=AMBER_TEXT, ha="right", va="center")
    ax.text(-89, 100, "flux\nweakening", color=AMBER_TEXT, ha="center", va="center")
    ax.text(-96, 74, "30 N·m", color="#1f6b41", ha="center")
    ax.text(-70, 17, "12 N·m", color="#1f6b41", ha="center")
    ax.text(-126, 12, "MTPV", color=VIOLET, ha="right", bbox=HALO)
    ax.text(48, 160, "160 A", color=GREY)
    ax.set(xlim=(-230, 85), ylim=(0, 172), aspect="equal", xlabel="$i_d$ (A, peak)", ylabel="$i_q$ (A, peak)",
           xticks=range(-200, 81, 40), yticks=range(0, 161, 40))
    save(fig, "5b_part_torque")


def zones(ax, y=None):
    for n in (BASE, MTPV):
        ax.axvline(n, color=LIGHT, lw=1)
    if y is not None:
        for x, text, c in ((BASE / 2, "MTPA", BLUE), ((BASE + MTPV) / 2, "flux weakening", AMBER_TEXT),
                           ((MTPV + 15000) / 2, "MTPV", VIOLET)):
            ax.text(x, y, text, color=c, ha="center", va="bottom")


def fig6():
    fig, (a, b) = plt.subplots(2, 1, figsize=(6, 6.4), sharex=True)
    for s in (1, -1):
        for lo, hi, zone in ((0, W_BASE, "MTPA"), (W_BASE, W_MTPV, "FW"), (W_MTPV, W_END, "MTPV")):
            w = np.linspace(lo, hi, 150) + 1e-6
            T, c = limit_curve(w, s)[2], ZONES[zone]
            n = P.rpm_from_w(m, w)
            a.plot(n, T, color=c[0], ls=c[1])
            b.plot(n, T * w / m.p / 1e3, color=c[0], ls=c[1])
    for ax in (a, b):
        ax.axhline(0, color="#9a9a9a", lw=0.9)
        ax.set_xlim(0, 15000)
    zones(a, 76)
    zones(b)
    T0 = P.torque(m, *P.mtpa(m, m.Imax))
    a.text(300, T0 - 6, f"{T0:.1f} N·m", va="top")
    a.text(300, 5, "driving", color=GREY)
    a.text(300, -6, "braking", color=GREY, va="top")
    b.text(9500, 32, "38 to 40 kW", ha="center", va="top")
    b.text(9500, -32, "−38 to −40 kW", ha="center")
    a.set(ylim=(-75, 75), ylabel="torque (N·m)", yticks=range(-60, 61, 20))
    b.set(ylim=(-48, 48), ylabel="power at the shaft (kW)", xlabel="speed (rpm)", yticks=range(-40, 41, 20),
          xticks=range(0, 15001, 3000))
    save(fig, "6_torque_and_power")


T_RELEASE, T_BRAKE, T_END = 1.45, 1.60, 2.50                              # s


def run():
    t = np.arange(round(T_END / 1e-4) + 1) * 1e-4
    return P.simulate(m, np.where(t < T_RELEASE, 1.0, 0.0), np.where(t >= T_BRAKE, 1.0, 0.0), t)


def fig7():
    r = run()
    t, k = r["t"], slice(None, None, 10)
    fig, ax = plt.subplots(4, 1, figsize=(6, 8), sharex=True)
    ax[0].plot(t[k], r["rpm"][k] / 1e3, color=INK)
    ax[1].plot(t[k], r["torque"][k], color=INK)
    ax[2].plot(t[k], r["iq"][k], color=INK)
    ax[2].plot(t[k], r["id"][k], color=COPPER, ls=LONG)
    kW = r["p_battery"] / 1e3
    ax[3].plot(t[k], kW[k], color=INK)
    ax[3].fill_between(t[k], kW[k], 0, where=kW[k] >= 0, color="#e4e4e4", lw=0)
    ax[3].fill_between(t[k], kW[k], 0, where=kW[k] <= 0, color="#cfe6d8", lw=0)
    given = np.trapezoid(np.maximum(kW, 0), t)
    back = -np.trapezoid(np.minimum(kW, 0), t)
    ax[3].text(0.72, 15, f"{given:.0f} kJ given", ha="center", va="center")
    ax[3].text(1.86, -15, f"{back:.0f} kJ\nback", ha="center", va="center", color="#1f6b41")
    ax[2].text(1.0, 88, "$i_q$", ha="center")
    ax[2].text(1.0, -118, "$i_d$", color=COPPER, ha="center")
    for a, name, top in zip(ax, ("speed (1000 rpm)", "torque (N·m)", "current (A)", "battery (kW)"),
                            ((0, 16), (-75, 75), (-180, 180), (-48, 48))):
        a.set(ylim=top, xlim=(0, T_END))
        a.set_ylabel(name)
        a.axhline(0, color="#9a9a9a", lw=0.9)
        for x in (T_RELEASE, T_BRAKE):
            a.axvline(x, color=LIGHT, lw=1)
    ax[0].set_yticks(range(0, 16, 5))
    for a, step in ((ax[1], 30), (ax[2], 80), (ax[3], 20)):
        a.set_yticks(range(-2 * step, 2 * step + 1, step))
    for x, s in ((T_RELEASE / 2, "full throttle"), ((T_RELEASE + T_BRAKE) / 2, "free"),
                 ((T_BRAKE + T_END) / 2, "full brake")):
        ax[0].text(x, 16.6, s, color=GREY, ha="center", va="bottom")
    ax[3].set_xlabel("time (s)")
    fig.align_ylabels(ax)
    save(fig, "7_accelerate_and_brake")


# ------------------------------------------------------------------ docs/derivations.md
def fig8():
    w = np.linspace(0, W_END, 600) + 1e-6
    d, q, _ = limit_curve(w)
    n = P.rpm_from_w(m, w)
    fig, ax = plt.subplots(figsize=(6, 4.3))
    ax.axhline(m.Vmax, color=GREY, ls=":", lw=1.8)
    ax.plot(n, np.hypot(*P.voltage(m, d, q, w, False)), color=INK)
    ax.plot(n, w * m.psi, color=COPPER, ls=LONG)
    diode = P.diode_threshold_speed(m)
    ax.plot(P.rpm_from_w(m, diode), diode * m.psi, color=COPPER, **MARK)
    ax.plot(BASE, m.Vmax, color=BLUE, **MARK)
    ax.text(14900, m.Vmax - 7, "$V_{max}$ = 202 V", color=GREY, ha="right", va="top")
    ax.text(BASE, m.Vmax + 9, rpm_text(BASE), color=BLUE, ha="center")
    ax.text(P.rpm_from_w(m, diode) - 150, m.Vmax + 22, rpm_text(P.rpm_from_w(m, diode)), color=COPPER, ha="right")
    ax.text(4500, 168, "voltage used\nat full torque", va="center")
    ax.text(7800, 105, "magnet voltage $\\omega\\psi$", color=COPPER)
    ax.set(xlim=(0, 15000), ylim=(0, 300), xticks=range(0, 15001, 3000), xlabel="speed (rpm)",
           ylabel="phase voltage (V, peak)")
    save(fig, "8_voltage_and_speed")


def fig9():
    w = rad(9000)
    top = -P.torque(m, *P.max_torque(m, w, True, -1)[:2])
    T = np.linspace(0, top, 200)
    a = np.array([P.reference(m, -x, w, True)[:2] for x in T]).T
    copper = 1.5 * m.Rs * (a[0]**2 + a[1]**2)
    shaft = T * w / m.p
    fig, (ax, bx) = plt.subplots(2, 1, figsize=(6, 5.6), sharex=True, height_ratios=(2.2, 1))
    ax.plot(T, shaft / 1e3, color=INK)
    ax.plot(T, -P.power_battery(m, *a, w) / 1e3, color=GREEN, ls=LONG)
    bx.plot(T, copper, color=COPPER, ls=SHORT)
    ax.text(26, 28, "from the shaft", ha="right")
    ax.text(29, 22, "to the battery", color="#1f6b41")
    bx.text(26, 330, "heat in the copper", color=COPPER, ha="right")
    ax.set(ylim=(0, 45), ylabel="power (kW)")
    bx.set(xlim=(0, 45), ylim=(0, 900), yticks=(0, 400, 800), ylabel="power (W)",
           xlabel="brake torque at 9000 rpm (N·m)")
    fig.align_ylabels((ax, bx))
    save(fig, "9_brake_powers")


if __name__ == "__main__":
    for figure in (fig1, fig2, fig3, fig4, fig5, fig5b, fig6, fig7, fig8, fig9):
        figure()
    print(f"base speed {BASE:.0f} rpm, MTPV from {MTPV:.0f} rpm (Rs = 0)")
