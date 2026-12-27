# Sky map of the preferred axes (Fig. 3), with numbered stars and a key.
# Run from figures/:  python ../analysis/sky.py   -> writes sky.png in the current folder.
# The 68% regions of our two fits are computed from the PolyChord chains in ../rh2s2 and ../solv.
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use('Agg')
matplotlib.rcParams['font.family'] = 'DejaVu Sans'   # comes with matplotlib, so the map looks the same everywhere
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches

def deg2rad(deg):
    return np.radians(deg)

def plot_ellipse(ax, l, b, l_err, b_err, color, label):
    l = (l + 180) % 360 - 180
    l = -l  # Flip left to right
    l_rad, b_rad = deg2rad(l), deg2rad(b)
    ax.scatter(l_rad, b_rad, color=color, s=28, edgecolors='black', zorder=5, label=label)
    ellipse = mpatches.Ellipse(
        (l_rad, b_rad), deg2rad(2 * l_err), deg2rad(2 * b_err),
        edgecolor=color, facecolor=color, alpha=0.3, lw=1, zorder=4
    )
    ax.add_patch(ellipse)

# Bianchi-I fits of Verma et al. 2024: mean and standard deviation
points = {
    'B-I_CS': {'coords': (290.3, 9), 'l_err': -14.15, 'b_err': 17, 'color': 'yellow'},
    'B-I_DW': {'coords': (214, -41.6), 'l_err': -6, 'b_err': 7.15, 'color': 'brown'},
    'B-I_LVMF': {'coords': (222, -46), 'l_err': -5, 'b_err': 6.6, 'color': 'pink'},
    'B-I_MF': {'coords': (289.9, 10), 'l_err': -12.9, 'b_err': -1, 'color': 'violet'}
}

# Stars: (label in the key, l, b in degrees, offset of the number in points, source)
R = (3.5, 0)   # default: number to the right of the star
stars = [
    ('CMB dipole',                 264.02,  48.25, (4, 0),    'Planck 2018 I'),
    ('CMB quadrupole',             238.50,  76.60, R,         'Zhao & Santos 2016 (b = 90 - theta)'),
    ('CMB octupole',               239.00,  64.30, (5, 0),    'Zhao & Santos 2016 (b = 90 - theta)'),
    ('CMB parity asymmetry',       279.73,  44.18, (-11, -2), 'Zhao & Santos 2016 (b = 90 - theta)'),
    ('SNIa (Union2)',              297.00,   3.00, (4, 0),    'Salehi & Setare 2017'),
    ('SNIa + quasars (HC)',        316.08,   4.53, R,         'Hu et al. 2020, hemisphere comparison'),
    ('SNIa + quasars (DF)',        327.55,  51.01, R,         'Hu et al. 2020, dipole fitting'),
    ('Solar motion (Pantheon)',    242.00,  59.00, R,         'Horstmann et al. 2022: RA 166, Dec 10'),
    ('Solar motion (JLA)',         252.00,  65.00, (-6, -7),  'Singal 2022: RA 173, Dec 10'),
    ('Radio galaxies (TGSS)',      243.00,  45.00, R,         'Bengaly et al. 2018'),
    ('Radio galaxies (NVSS)',      253.00,  27.00, R,         'Bengaly et al. 2018'),
    ('Spiral-galaxy handedness',   232.00, -68.50, R,         'Zhao & Santos 2016 (b = 90 - theta)'),
    ('Cosmic acceleration',        247.50,  66.60, (-4, 5),   'Zhao & Santos 2016 (b = 90 - theta)'),
    ('Fine-structure constant',    331.00, -14.00, R,         'Zhao & Santos 2016 (b = 90 - theta)'),
    ('SNIa (Pantheon)',            286.93,  27.02, R,         'Kazantzidis & Perivolaropoulos 2020, hemisphere comparison'),
    (r'SNIa (Pantheon+, $\Omega_m$)', 308.40, -18.20, (4, -4), 'Hu et al. 2024, 90 deg regions'),
    (r'SNIa (Pantheon+, $H_0$)',   313.40, -16.80, (-12, -4), 'Hu et al. 2024, 90 deg regions'),
    (r'Bulk flow (150 $h^{-1}$ Mpc)', 297.00, -4.00, (4, 0),  'Watkins et al. 2023'),
    (r'Bulk flow (200 $h^{-1}$ Mpc)', 298.00, -7.00, (-12, -4), 'Watkins et al. 2023'),
    ('Velocity flows',             282.00,   6.00, (4, 2),    'Zhao & Santos 2016 (b = 90 - theta)'),
    (r'Clusters ($L_X$–$T$)',      303.00, -27.00, R,         'Migkas et al. 2020'),
    (r'Clusters ($H_0$ variation)', 280.00, -15.00, R,        'Migkas et al. 2021'),
    ('GRBs (Amati relation)',       82.97, -15.09, R,         'Zhao & Xia 2022'),
    ('Quasars (X-ray and UV)',     288.92,   6.10, (3, -7),   'Zhao & Xia 2021'),
    ('Quasar counts (CatWISE)',    238.20,  28.80, R,         'Secrest et al. 2021'),
    ('Quasar flux slope',          201.50, -29.37, R,         'Panwar & Jain 2024'),
    ('Quasar polarisation',        267.00,  69.00, R,         'Hutsemekers et al. 2005'),
    (r'Clusters ($L_X$–$Y_{SZ}$)', 118.00,   7.00, R,         'Migkas et al. 2021, test for X-ray absorption'),
]

# Our fits: chain file and line style
ROOT = Path(__file__).resolve().parent.parent
fits = {
    r'$\mathbb{R}\times\mathbb{H}^2/S^2$': (ROOT / 'rh2s2/rh2s2_chains/chain.1.txt', 'red', '-'),
    'Nil / Solv': (ROOT / 'solv/solv_chains/chain.1.txt', 'blue', '--'),
}

def unit(l, b):
    l, b = np.radians(l), np.radians(b)
    return np.stack([np.cos(b) * np.cos(l), np.cos(b) * np.sin(l), np.sin(b)], axis=-1)

def axis_density(chain, smooth=12):
    """Posterior density of the axis on a 2-degree sky grid, and the level that encloses 68%.
    The axis and its opposite are the same axis, so |cos| of the angle is used."""
    names = open(chain).readline().lstrip('#').split()
    d = np.loadtxt(chain)
    la, ba, w = d[:, names.index('la')], d[:, names.index('ba')], d[:, 0] / d[:, 0].sum()
    h, le, be = np.histogram2d(la, ba, bins=[180, 90], range=[[0, 360], [-90, 90]], weights=w)
    L, B = np.meshgrid((le[1:] + le[:-1]) / 2, (be[1:] + be[:-1]) / 2, indexing='ij')
    keep = h > 0
    cells, weight = unit(L[keep], B[keep]), h[keep]
    x, y = np.meshgrid(np.linspace(-180, 180, 181), np.linspace(-90, 90, 91))   # x = -l
    pts, k = unit(-x.ravel(), y.ravel()), 1 / np.radians(smooth)**2
    dens = np.concatenate([np.exp(k * (np.abs(p @ cells.T) - 1)) @ weight for p in np.array_split(pts, 20)])
    area = np.cos(np.radians(y)).ravel() * (np.abs(x.ravel()) < 180)
    order = np.argsort(dens)[::-1]
    c = np.cumsum((dens * area)[order]); level = dens[order][np.searchsorted(c, 0.68 * c[-1])]
    return np.radians(x), np.radians(y), dens.reshape(x.shape), level

fig = plt.figure(figsize=(7, 4.9))
ax = fig.add_axes([0.03, 0.29, 0.94, 0.70], projection='mollweide')
ax.set_facecolor('#eef7fa')
ax.grid(True, color='black', ls='--', lw=0.5, alpha=0.35)

for label, (chain, color, ls) in fits.items():
    x, y, dens, level = axis_density(chain)
    if color == 'red':
        ax.contourf(x, y, dens, levels=[level, dens.max() * 1.01], colors=[color], alpha=0.22, zorder=2)
    ax.contour(x, y, dens, levels=[level], colors=color, linewidths=1.5, linestyles=ls, zorder=3)

for label, p in points.items():
    plot_ellipse(ax, *p['coords'], p['l_err'], p['b_err'], p['color'], label)

for n, (label, l, b, shift, source) in enumerate(stars, 1):
    l = -((l + 180) % 360 - 180)  # Flip left to right
    ax.scatter(deg2rad(l), deg2rad(b), color='black', s=16, marker='*', linewidths=0, zorder=6)
    ax.annotate(str(n), (deg2rad(l), deg2rad(b)), xytext=shift, textcoords='offset points',
                fontsize=7.5, ha='left', va='center', zorder=7)

xticks_deg = [150, 120, 90, 60, 30, 0, 330, 300, 270, 240, 210]
ax.set_xticks(deg2rad([-((x + 180) % 360 - 180) for x in xticks_deg]))
ax.set_xticklabels([])
for x in xticks_deg:   # longitudes along b = -52 deg, away from the data
    ax.text(deg2rad(-((x + 180) % 360 - 180)), deg2rad(-52), f"{x}°", fontsize=7, color='0.35', ha='center', va='center')
yticks_deg = np.arange(-75, 90, 15)
ax.set_yticks(deg2rad(yticks_deg))
ax.set_yticklabels([f"{t}°" for t in yticks_deg], fontsize=7)

names = {'B-I_CS': 'B-I (CS)', 'B-I_DW': 'B-I (DW)', 'B-I_LVMF': 'B-I (LVMF)', 'B-I_MF': 'B-I (MF)'}
handles = [plt.Line2D([0], [0], color=c, lw=1.5, ls=ls, label=k) for k, (_, c, ls) in fits.items()]
handles += [plt.Line2D([0], [0], marker='o', color='w', label=names.get(k, k), markerfacecolor=p['color'],
                      markersize=6, markeredgecolor='black') for k, p in points.items()]
fig.legend(handles=handles, loc='center', bbox_to_anchor=(0.5, 0.262), ncol=6, fontsize=7.5, frameon=False,
           handletextpad=0.4, columnspacing=1.4)

rows = 7
for n, (label, *_) in enumerate(stars, 1):
    col, row = divmod(n - 1, rows)
    y = 0.215 - 0.031 * row
    fig.text(0.030 + 0.248 * col, y, str(n), fontsize=7.2, va='baseline', ha='right')
    fig.text(0.038 + 0.248 * col, y, label, fontsize=7.2, va='baseline')

fig.savefig("sky.png", dpi=400)
print(f"Saved the sky map with the 68% axis regions ({len(stars)} stars) as sky.png")
