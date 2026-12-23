"""Steady-state model of an ammonia synthesis loop with recycle and purge."""
import numpy as np
import pandas as pd
from scipy.optimize import brentq

import style
from style import *

style.NOTE = "Model output"
R = 8.314
M = np.array([2.016, 28.014, 17.031, 39.948])      # H2, N2, NH3, Ar (inert), kg/kmol
STOICH = np.array([-1.5, -.5, 1.0, 0.0])           # per kmol NH3 formed
BASE = dict(pressure=200., temp_c=450., purge=.03, chill_c=-10., approach=25.)


def equilibrium_constant(t):
    """Ka for 0.5 N2 + 1.5 H2 = NH3, Gillespie-Beattie equation, t in kelvin."""
    return 10 ** (-2.691122 * np.log10(t) - 5.519265e-5 * t + 1.848863e-7 * t ** 2 + 2001.6 / t + 2.6899)


def fugacity(t, p):
    """Fugacity coefficients of H2, N2, NH3 (Dyson-Simon correlations), p in atm."""
    h2 = np.exp(np.exp(-3.8402 * t ** .125 + .541) * p - np.exp(-.1263 * t ** .5 - 15.98) * p ** 2
                + 300 * np.exp(-.011901 * t - 5.941) * (np.exp(-p / 300) - 1))
    n2 = .93431737 + .3101804e-3 * t + .295896e-3 * p - .2707279e-6 * t ** 2 + .4775207e-6 * p ** 2
    nh3 = .1438996 + .2028538e-2 * t - .4487672e-3 * p - .1142945e-5 * t ** 2 + .2761216e-6 * p ** 2
    return h2, n2, nh3


def reactor(feed, temp_c, bar, approach=0.):
    """Outlet flows. Reaction stops at equilibrium for a temperature `approach` degrees hotter."""
    t, p = temp_c + approach + 273.15, bar / 1.01325
    ka, (f_h, f_n, f_a) = equilibrium_constant(t), fugacity(t, p)

    def gap(x):
        y = (feed + STOICH * x); y = y / y.sum()
        return y[2] * f_a - ka * p * (y[0] * f_h) ** 1.5 * (y[1] * f_n) ** .5
    top = min(feed[0] / 1.5, feed[1] / .5) * (1 - 1e-9)
    low = -feed[2] * (1 - 1e-9)
    return feed + STOICH * brentq(gap, low, top, xtol=1e-10)


def separator(gas, bar, chill_c):
    """Condense ammonia. Vapour NH3 = 2 x Raoult's law (assumed high-pressure correction)."""
    t = chill_c + 273.15
    p_sat = 10 ** (4.86886 - 1113.928 / (t - 10.409))      # NIST Antoine fit, bar
    y = min(2 * p_sat / bar, .99)
    rest = gas[[0, 1, 3]].sum()
    vapour = gas.copy()
    vapour[2] = min(gas[2], rest * y / (1 - y))
    return vapour, gas - vapour


def compressor_kw(kmol_h, p_in, p_out, stages, t_in=308.15, efficiency=.75, gamma=1.4):
    """Ideal-gas compression with cooling between stages."""
    g = (gamma - 1) / gamma
    return kmol_h / 3600 * stages * R * t_in / g * ((p_out / p_in) ** (g / stages) - 1) / efficiency


def solve_loop(feed=1000., inert=.01, pressure=200., temp_c=450., purge=.03, chill_c=-10., approach=25., keep_history=False):
    """Repeat the loop until the recycle stream stops changing."""
    fresh = feed * np.array([.75 * (1 - inert), .25 * (1 - inert), 0, inert])
    recycle, history = np.zeros(4), []
    for i in range(3000):
        inlet = fresh + recycle
        outlet = reactor(inlet, temp_c, pressure, approach)
        vapour, liquid = separator(outlet, pressure, chill_c)
        new = vapour * (1 - purge)
        history.append((recycle.sum() / feed, 100 * inlet[3] / inlet.sum(), liquid[2] * M[2] * 24 / 1000))
        done = np.abs(new - recycle).max() < 1e-7 * feed
        recycle = new
        if done:
            break
    purge_gas = vapour * purge
    tpd = liquid[2] * M[2] * 24 / 1000
    kw = compressor_kw(feed, 25, pressure, 3) + compressor_kw(recycle.sum(), pressure * .94, pressure, 1)
    out = dict(tpd=tpd, per_pass=100 * (1 - outlet[1] / inlet[1]), overall=100 * (1 - purge_gas[1] / fresh[1]), recycle_ratio=recycle.sum() / feed,
               inert_inlet=100 * inlet[3] / inlet.sum(), nh3_outlet=100 * outlet[2] / outlet.sum(), nh3_recycle=100 * vapour[2] / vapour.sum(), kwh_per_t=kw * 24 / tpd,
               mass_error=abs((fresh * M).sum() - (purge_gas * M).sum() - (liquid * M).sum()) / (fresh * M).sum(), iterations=len(history))
    return (out, np.array(history)) if keep_history else out


def main():
    base, history = solve_loop(**BASE, keep_history=True)

    # 1. Check the equilibrium constant against a published table (Wikipedia, "Haber process")
    published = {300: 4.34e-3, 400: 1.64e-4, 450: 4.51e-5, 500: 1.45e-5, 550: 5.38e-6, 600: 2.25e-6}
    check = pd.DataFrame([(t, k, equilibrium_constant(t + 273.15) ** 2) for t, k in published.items()], columns=["temp_c", "published", "model"])
    check["error_pct"] = 100 * (check.model / check.published - 1)
    check.to_csv(RESULTS / "equilibrium_check.csv", index=False)
    fig, ax = plt.subplots(figsize=(7, 4))
    tt = np.linspace(290, 610, 100)
    ax.semilogy(tt, equilibrium_constant(tt + 273.15) ** 2, color=BLUE, label="This model"); ax.semilogy(check.temp_c, check.published, "o", color=ORANGE, ms=8, label="Published values")
    ax.set(title="Equilibrium constant agrees with published data", xlabel="Temperature (°C)", ylabel="K for N₂ + 3H₂ = 2NH₃"); ax.legend()
    save(fig, "1_equilibrium_check.png")

    # 2. Conversion map
    from matplotlib.colors import LinearSegmentedColormap
    temps, pressures = np.arange(380, 521, 20), np.arange(100, 251, 25)
    grid = pd.DataFrame([(p, t, *(lambda s: (s["per_pass"], s["recycle_ratio"], s["kwh_per_t"]))(solve_loop(**{**BASE, "pressure": float(p), "temp_c": float(t)}))) for p in pressures for t in temps],
                        columns=["pressure_bar", "temp_c", "per_pass_pct", "recycle_ratio", "kwh_per_t"])
    grid.round(2).to_csv(RESULTS / "pressure_temperature_study.csv", index=False)
    g = grid.pivot(index="pressure_bar", columns="temp_c", values="per_pass_pct")
    fig, ax = plt.subplots(figsize=(8.5, 4.4))
    im = ax.imshow(g, origin="lower", aspect="auto", cmap=LinearSegmentedColormap.from_list("b", ["#cce3fd", "#338ced", "#0e3d7e"]))
    middle = (g.values.min() + g.values.max()) / 2
    for (r, c), v in np.ndenumerate(g.values):
        ax.text(c, r, f"{v:.0f}", ha="center", va="center", color="white" if v > middle else INK)
    ax.set_xticks(range(len(temps)), temps); ax.set_yticks(range(len(pressures)), pressures); ax.grid(False)
    ax.set(title="Nitrogen converted per pass (%): cooler and higher pressure is better", xlabel="Converter outlet temperature (°C)", ylabel="Loop pressure (bar)"); fig.colorbar(im, ax=ax, label="Per-pass conversion (%)")
    save(fig, "2_conversion_map.png")

    # 3. Purge trade-off
    purges = np.array([.005, .01, .015, .02, .03, .04, .06, .08, .10])
    s = pd.DataFrame([solve_loop(**{**BASE, "purge": x}) for x in purges]).assign(purge_pct=100 * purges)
    s.round(3).to_csv(RESULTS / "purge_study.csv", index=False)
    fig, axes = plt.subplots(1, 3, figsize=(11, 3.7))
    for ax, col, title in zip(axes, ["tpd", "inert_inlet", "recycle_ratio"], ["Ammonia made (t/day)", "Inerts entering converter (%)", "Recycle flow / fresh feed"]):
        ax.plot(s.purge_pct, s[col], "o-", color=BLUE, ms=6); ax.set_title(title, fontsize=10.5); ax.set_xlabel("Purge (% of recycle gas)")
    save(fig, "3_purge_tradeoff.png")

    # Demo: loop filling up until it settles
    show = np.unique(np.geomspace(1, len(history), 40).astype(int))
    fig, axes = plt.subplots(1, 3, figsize=(10.5, 3.8))

    def frame(i):
        k = show[min(i, len(show) - 1)]
        for ax, c, title in zip(axes, range(3), ["Recycle flow / fresh feed", "Inerts entering converter (%)", "Ammonia made (t/day)"]):
            ax.clear(); ax.plot(np.arange(1, k + 1), history[:k, c], color=BLUE)
            ax.set(xlim=(0, len(history)), ylim=(0, history[:, c].max() * 1.1), xlabel="Pass through the loop"); ax.set_title(f"{title}: {history[k - 1, c]:.1f}", fontsize=10)
        if i == 0:
            fig.tight_layout()
    save_gif(fig, frame, len(show) + 8, fps=7)

    low_t, high_t = g.loc[200, 400], g.loc[200, 500]
    save_metrics({**{k: round(float(v), 1) for k, v in base.items() if k != "mass_error"}, "mass_error": float(f"{base['mass_error']:.1e}"),
                  "k_error_400_600_pct": round(check[check.temp_c >= 400].error_pct.abs().max(), 1), "k_error_300_pct": round(abs(check.error_pct.iloc[0]), 1), "cases": len(grid) + len(s),
                  "per_pass_400c": round(low_t, 1), "per_pass_500c": round(high_t, 1), "tpd_purge_1": round(s.tpd[1], 1), "tpd_purge_10": round(s.tpd.iloc[-1], 1),
                  "inert_purge_1": round(s.inert_inlet[1], 1), "inert_purge_10": round(s.inert_inlet.iloc[-1], 1)})


if __name__ == "__main__":
    main()
