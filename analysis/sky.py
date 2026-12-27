# Sky map of the preferred axes (Fig. 3), with numbered stars and a key.
# Run:  python sky_numbered.py   -> writes sky.png in the current folder. Needs numpy and matplotlib only.
import numpy as np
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
    # draw the part that crosses l = 180 deg again on the other edge of the map
    if abs(l) + abs(l_err) > 180:
        shift = -2 * np.pi if l > 0 else 2 * np.pi
        ax.add_patch(mpatches.Ellipse(
            (l_rad + shift, b_rad), deg2rad(2 * l_err), deg2rad(2 * b_err),
            edgecolor=color, facecolor=color, alpha=0.3, lw=1, zorder=4))

points = {
    'R×H²/S²': {'coords': (170.111, -0.383), 'l_err': 99.796, 'b_err': 36.336, 'color': 'red'},
    'Nil / Solv': {'coords': (163.386, 0.047), 'l_err': 99.684, 'b_err': 36.067, 'color': 'blue'},
    'B-I_CS': {'coords': (290.3, 9), 'l_err': -14.15, 'b_err': 17, 'color': 'yellow'},
    'B-I_DW': {'coords': (214, -41.6), 'l_err': -6, 'b_err': 7.15, 'color': 'brown'},
    'B-I_LVMF': {'coords': (222, -46), 'l_err': -5, 'b_err': 6.6, 'color': 'pink'},
    'B-I_MF': {'coords': (289.9, 10), 'l_err': -12.9, 'b_err': -1, 'color': 'violet'}
}

# (l, b) in degrees. Entries marked # b = 90 - theta come from Zhao & Santos (arXiv:1604.05484),
# whose table lists the polar angle theta instead of the latitude b.
fundamental_points = {
    'CMB dipole': (264.02, 48.25),
    'CMB quadrupole': (238.50, 76.60),  # b = 90 - theta
    'CMB octupole': (239.00, 64.30),  # b = 90 - theta
    'CMB parity asymmetry': (279.73, 44.18),  # b = 90 - theta
    'SN1a dipole': (297, 3),
    'SN-Q (HC)': (316.08, 4.53),
    'SN-Q (DF)': (327.55, 51.01),
    'SNe (CMB frame)': (242.00, 59.00),
    'SNe (Heliocentric frame)': (252.00, 65.00),
    'TGSS radio galaxies': (243.00, 45.00),
    'NVSS radio galaxies': (253.00, 27.00),
    'Handedness of spiral galaxies': (232.00, -68.50),  # b = 90 - theta
    'Anisotropy of cosmic acceleration': (247.50, 66.60),  # b = 90 - theta
    'Distribution of fine structure constant': (331.00, -14.00),  # b = 90 - theta
    'Pantheon': (286.93, 27.02),
    'Pantheon+ (Ωₘ, 90°) (Local matter underdensity)': (308.40, -18.20),
    'Pantheon+ (H₀, 90°)': (313.40, -16.80),
    'Bulk flow-I': (297.00, -4.00),
    'Bulk flow-II': (298.00, -7.00),  
    'Large-scale velocity flows': (282.00, 6.00),  # b = 90 - theta
    'Galaxy cluster-I': (303.00, -27.00),
    'Galaxy cluster-II': (280.00, -15.00),  
    'GRB': (82.97, -15.09),
    'Quasar - I': (288.92, 6.10),
    'Quasar - II': (238.00, 28.00),
    'Quasar flux': (201.50, -29.37),
    'Polarization of QSOs': (267.00, 69.00),
    'Soft X-ray effects': (118.00, 7.00),
}


# Shorter names for the key (positions above are unchanged)
short = {
    'SN1a dipole': 'SNIa dipole',
    'Handedness of spiral galaxies': 'Spiral-galaxy handedness',
    'Anisotropy of cosmic acceleration': 'Cosmic acceleration',
    'Distribution of fine structure constant': 'Fine-structure constant',
    'Pantheon+ (Ωₘ, 90°) (Local matter underdensity)': r'Pantheon+ ($\Omega_m$, 90°)',
    'Pantheon+ (H₀, 90°)': r'Pantheon+ ($H_0$, 90°)',
}
# Number offsets in points, only where stars are close together (default: right of the star)
offset = {
    'Anisotropy of cosmic acceleration': (-4, 5), 'SNe (Heliocentric frame)': (-6, -7),
    'CMB octupole': (5, 0), 'Quasar - I': (3, -7), 'Large-scale velocity flows': (4, 2),
    'Pantheon+ (H₀, 90°)': (-9, -4), 'Pantheon+ (Ωₘ, 90°) (Local matter underdensity)': (4, -4),
    'Bulk flow-I': (4, 0), 'Bulk flow-II': (-10, -4), 'SN1a dipole': (4, 0),
    'CMB dipole': (4, 0), 'CMB parity asymmetry': (-11, -2),
}

fig = plt.figure(figsize=(7, 4.9))
ax = fig.add_axes([0.03, 0.29, 0.94, 0.70], projection='mollweide')
ax.set_facecolor('#eef7fa')
ax.grid(True, color='black', ls='--', lw=0.5, alpha=0.35)

for label, p in points.items():
    plot_ellipse(ax, *p['coords'], p['l_err'], p['b_err'], p['color'], label)

for n, (label, (l, b)) in enumerate(fundamental_points.items(), 1):
    l = -((l + 180) % 360 - 180)  # Flip left to right
    ax.scatter(deg2rad(l), deg2rad(b), color='black', s=16, marker='*', linewidths=0, zorder=6)
    ax.annotate(str(n), (deg2rad(l), deg2rad(b)), xytext=offset.get(label, (3.5, 0)), textcoords='offset points',
                fontsize=7.5, ha='left', va='center', zorder=7)

xticks_deg = [150, 120, 90, 60, 30, 0, 330, 300, 270, 240, 210]
ax.set_xticks(deg2rad([-((x + 180) % 360 - 180) for x in xticks_deg]))
ax.set_xticklabels([])
for x in xticks_deg:   # longitudes along b = -52 deg, away from the data
    ax.text(deg2rad(-((x + 180) % 360 - 180)), deg2rad(-52), f"{x}°", fontsize=7, color='0.35', ha='center', va='center')
yticks_deg = np.arange(-75, 90, 15)
ax.set_yticks(deg2rad(yticks_deg))
ax.set_yticklabels([f"{t}°" for t in yticks_deg], fontsize=7)

names = {'B-I_CS': 'B-I (CS)', 'B-I_DW': 'B-I (DW)', 'B-I_LVMF': 'B-I (LVMF)', 'B-I_MF': 'B-I (MF)',
         'R×H²/S²': r'$\mathbb{R}\times\mathbb{H}^2/S^2$'}
handles = [plt.Line2D([0], [0], marker='o', color='w', label=names.get(k, k), markerfacecolor=p['color'],
                      markersize=6, markeredgecolor='black') for k, p in points.items()]
fig.legend(handles=handles, loc='center', bbox_to_anchor=(0.5, 0.262), ncol=6, fontsize=7.5, frameon=False,
           handletextpad=0.1, columnspacing=1.4)

rows = 7
for n, label in enumerate(fundamental_points, 1):
    col, row = divmod(n - 1, rows)
    fig.text(0.035 + 0.245 * col, 0.215 - 0.031 * row, f"{n}  {short.get(label, label)}", fontsize=7.5, va='center')

fig.savefig("sky.png", dpi=400)
print("Saved the numbered sky map (28 stars) as sky.png")
