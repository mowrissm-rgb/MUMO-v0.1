"""Figures for the MUMO 1.0 manuscript. Counts are copied from validation/RESULTS.md and the run summaries
named in manuscript/DATA_SOURCES.md; nothing here is recomputed from raw runs except Wilson intervals."""
import math
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

OUT = Path(__file__).parent
INK, MUTED, GRID = '#222222', '#6b6b6b', '#e3e3e3'
BLUE, VERM = '#0072B2', '#D55E00'          # Okabe-Ito pair; identity is also carried by marker fill and text
plt.rcParams.update({'font.family': 'DejaVu Sans', 'font.size': 9, 'axes.edgecolor': MUTED, 'axes.labelcolor': INK,
                     'xtick.color': INK, 'ytick.color': INK, 'axes.spines.top': False, 'axes.spines.right': False})


def wilson(k, n, z=1.96):
    p = k / n
    d = 1 + z * z / n
    c = (p + z * z / (2 * n)) / d
    h = z * math.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / d
    return max(0, c - h), min(1, c + h)


# ---- Figure 1: held-out proportions against the floors fixed before each run -------------------------
rows = [  # label, k, n, floor, held_out
    ('Atlas: blind pocket within 4 Å (v1.4)', 13, 40, 0.50, True),
    ('Pharmacophore: top pocket within 4 Å (v2.0)', 6, 40, 0.50, True),
    ('Pose: native redock under 2 Å, fresh set (v1.7)', 1, 20, 0.50, True),
    ('Pose: right ligand chosen, fresh set (v1.7)', 9, 20, 0.80, True),
    ('Pose: right ligand chosen, after cofactor rule (v1.8)', 24, 30, 0.80, True),
    ('Pose: native redock under 2 Å, development set (v0.7)', 8, 11, None, False),
]
fig, ax = plt.subplots(figsize=(7.2, 3.6))
for i, (label, k, n, floor, held) in enumerate(rows):
    y = len(rows) - 1 - i
    lo, hi = wilson(k, n)
    ax.plot([lo, hi], [y, y], color=BLUE, lw=1.6, solid_capstyle='butt', zorder=2)
    ax.plot(k / n, y, 'o', ms=7, mfc=BLUE if held else 'white', mec=BLUE, mew=1.6, zorder=3)
    if floor is not None:
        ax.plot([floor, floor], [y - 0.28, y + 0.28], color=VERM, lw=1.6, ls=(0, (3, 2)), zorder=1)
        passed = lo >= floor or k / n >= floor
        verdict = 'met the floor' if k / n >= floor else 'below the floor'
    else:
        verdict = 'no floor shown'
    ax.text(1.02, y, f'{k}/{n}  {verdict}', va='center', fontsize=8, color=INK, transform=ax.get_yaxis_transform())
ax.set_yticks(range(len(rows)))
ax.set_yticklabels([r[0] for r in rows][::-1])
ax.set_xlim(0, 1)
ax.set_xlabel('Proportion of complexes (point = observed, bar = Wilson 95% interval)')
ax.xaxis.grid(True, color=GRID, lw=0.8)
ax.set_axisbelow(True)
ax.text(0.0, -0.30, 'Dashed vermillion tick: floor fixed in the protocol before the run. Filled marker: held-out set; hollow: development set.',
        transform=ax.transAxes, fontsize=7.5, color=MUTED)
fig.savefig(OUT / 'fig1_heldout_vs_floors.png', dpi=300, bbox_inches='tight')
fig.savefig(OUT / 'fig1_heldout_vs_floors.pdf', bbox_inches='tight')
plt.close(fig)

# ---- Figure 2: defects found by validation, before and after the fix (same items) ---------------------
fix = [  # label, before k, after k, n
    ('Orbit: xTB output decoding on Windows', 0, 20, 20),
    ('Anchor: receptor preparation (chain ends, gaps)', 1, 7, 8),
    ('Fate: Ghose atom count', 14, 20, 20),
    ('Helix: hit ordering by bit score', 6, 10, 10),
    ('Pose: ligand exclusion list (1CX2, 2RH1)', 6, 8, 11),
    ('Routing: out-of-scope cues inside words', 10, 12, 12),
    ('Registry: router action had no owner', 6, 7, 7),
    ('Pose interactions: export check on stereo', 8, 10, 11),
    ('Flux: empty SMILES not an error', 2, 3, 3),
    ('Helix: empty query returned HTTP 400', 3, 4, 4),
    ('Quill: missing values printed as None/nan', 20, 21, 21),
    ('Routing: second workflow lost', 47, 48, 48),
]
fig, ax = plt.subplots(figsize=(7.2, 4.4))
for i, (label, b, a, n) in enumerate(fix):
    y = len(fix) - 1 - i
    ax.plot([b / n, a / n], [y, y], color=MUTED, lw=1.4, zorder=1)
    ax.plot(b / n, y, 'o', ms=7, mfc='white', mec=VERM, mew=1.6, zorder=2)
    ax.plot(a / n, y, 'o', ms=7, mfc=BLUE, mec=BLUE, zorder=3)
    ax.text(1.04, y, f'{b}/{n} → {a}/{n}', va='center', fontsize=8, color=INK, transform=ax.get_yaxis_transform())
ax.set_yticks(range(len(fix)))
ax.set_yticklabels([f[0] for f in fix][::-1])
ax.set_xlim(-0.02, 1.02)
ax.set_xlabel('Items passing (hollow: before the fix; filled: after)')
ax.xaxis.grid(True, color=GRID, lw=0.8)
ax.set_axisbelow(True)
ax.text(0.0, -0.20, 'Re-checked on the items on which each defect was found, so these are repairs, not independent accuracy.',
        transform=ax.transAxes, fontsize=7.5, color=MUTED)
fig.savefig(OUT / 'fig2_defects_before_after.png', dpi=300, bbox_inches='tight')
fig.savefig(OUT / 'fig2_defects_before_after.pdf', bbox_inches='tight')
plt.close(fig)
print('ok')
