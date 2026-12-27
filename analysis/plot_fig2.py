# Fig. 2 triangle plots. Run from models/ :  python plot_fig2.py
import numpy as np
import matplotlib
matplotlib.use("Agg")
from getdist import MCSamples, plots

pars   = ["h", "sigma", "e2", "om_im", "om_k"]
labels = ["h", r"\sigma", "e^2", r"\Omega_m", r"\Omega_\kappa"]

for g, colour in [("rh2s2", "red"), ("solv", "dodgerblue")]:
    f = f"{g}/{g}_chains/chain.1.txt"
    names = open(f).readline()[1:].split()
    d = np.loadtxt(f)
    w = d[:, names.index("weight")]
    keep = w > w.max() * 1e-12                      # drop samples with negligible weight
    ranges = {"e2": [0, 0.2], "om_im": [0.2, 0.5]}  # hard prior edges seen by the smoothing
    if g == "solv":
        ranges["om_k"] = [0, None]
    s = MCSamples(samples=d[keep][:, [names.index(p) for p in pars]], weights=w[keep],
                  names=pars, labels=labels, ranges=ranges, sampler="nested")
    p = plots.get_subplot_plotter(width_inch=8)
    p.triangle_plot([s], filled=True, contour_colors=[colour])
    p.export(f"{g}/{g}.png", dpi=300)
    print("saved", f"{g}/{g}.png")
