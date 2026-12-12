"""Figures 1 and 2 of the MUMO tool paper: the overview (manual workflow against MUMO) and the
architecture / workflow tree. Drawn from the workflow table in README.md and src/ (no data are plotted)."""
from pathlib import Path

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch

OUT = Path(__file__).parent
INK, MUTED, LINE = '#1a1a1a', '#6b6b6b', '#9a9a9a'
BLUE, DEEP, VERM, SAND, GREEN = '#0072B2', '#044a73', '#D55E00', '#E8C66B', '#117733'
FILL_T, FILL_M = '#f2f2f2', '#e8f1f8'
plt.rcParams.update({'font.family': 'DejaVu Sans', 'font.size': 9})


def box(ax, x, y, w, h, text, fc='white', ec=BLUE, fs=8.5, bold=False, tc=INK, lw=1.1, pad=0.005, va='center'):
    ax.add_patch(FancyBboxPatch((x, y), w, h, boxstyle=f'round,pad={pad},rounding_size=0.012',
                                linewidth=lw, edgecolor=ec, facecolor=fc, zorder=2))
    ax.text(x + w / 2, y + h / 2, text, ha='center', va=va, fontsize=fs, color=tc,
            fontweight='bold' if bold else 'normal', zorder=3, linespacing=1.35)


def arrow(ax, p0, p1, color=LINE, lw=1.1, style='-|>', ls='-'):
    ax.add_patch(FancyArrowPatch(p0, p1, arrowstyle=style, mutation_scale=11, linewidth=lw,
                                 color=color, linestyle=ls, shrinkA=1, shrinkB=1, zorder=1))


def elbow(ax, x0, y0, x1, y1, color=LINE, lw=1.0):
    xm = x0 + (x1 - x0) * 0.42
    ax.plot([x0, xm, xm, x1 - 0.012], [y0, y0, y1, y1], color=color, lw=lw, solid_joinstyle='round', zorder=1)
    ax.add_patch(FancyArrowPatch((x1 - 0.02, y1), (x1, y1), arrowstyle='-|>', mutation_scale=10,
                                 linewidth=lw, color=color, zorder=1))


# ===================== Figure 1: the manual route against one MUMO conversation =====================
fig, (axA, axB) = plt.subplots(2, 1, figsize=(7.4, 5.0), gridspec_kw={'height_ratios': [1, 1.05]})
for ax in (axA, axB):
    ax.set_xlim(0, 1); ax.set_ylim(0, 1); ax.axis('off')

steps = ['Disease to\ntarget\n(Open Targets)', 'Known\nligands\n(ChEMBL)', 'Structure\n(PDB,\nAlphaFold)',
         'Docking\n(AutoDock\nVina)', 'Contacts\n(PLIP,\nProLIF)', 'ADMET\n(ADMET-AI)', 'Report\n(by hand)']
axA.text(0.0, 0.93, 'A   One tool at a time', fontsize=11, fontweight='bold', color=INK)
w, gap = 0.118, 0.019
x = 0.005
for i, s in enumerate(steps):
    box(axA, x, 0.33, w, 0.40, s, fc=FILL_T, ec=MUTED, fs=7.4)
    if i < len(steps) - 1:
        arrow(axA, (x + w + 0.002, 0.53), (x + w + gap - 0.002, 0.53))
    x += w + gap
axA.text(0.5, 0.17, 'A separate interface for every step. The user converts the file formats, carries the\n'
                    'numbers across by hand, and keeps the record of what was run.',
         ha='center', va='center', fontsize=8, color=MUTED, linespacing=1.5)

axB.text(0.0, 0.95, 'B   MUMO: one conversation', fontsize=11, fontweight='bold', color=INK)
box(axB, 0.005, 0.46, 0.275, 0.26,
    '"Find targets for Parkinson disease,\ndock the best known ligand and\ngive me ADMET and a report."',
    fc='white', ec=BLUE, fs=7.2)
axB.text(0.142, 0.775, 'User, in plain language', ha='center', fontsize=7.6, color=MUTED)
box(axB, 0.315, 0.48, 0.105, 0.22, 'MUMO\nrouter', fc=BLUE, ec=BLUE, fs=8.5, bold=True, tc='white')
arrow(axB, (0.284, 0.59), (0.312, 0.59), color=BLUE, lw=1.3)
inner = ['Compass', 'Scout', 'Atlas', 'Pose', 'Fate', 'Quill']
x = 0.505
for i, name in enumerate(inner):
    box(axB, x, 0.50, 0.066, 0.16, name, fc=FILL_M, ec=BLUE, fs=6.8)
    if i < len(inner) - 1:
        arrow(axB, (x + 0.069, 0.58), (x + 0.079, 0.58), color=BLUE, lw=0.9)
    x += 0.080
arrow(axB, (0.424, 0.59), (0.468, 0.585), color=BLUE, lw=1.3)
axB.add_patch(FancyBboxPatch((0.487, 0.475), 0.502, 0.215, boxstyle='round,pad=0.006,rounding_size=0.01',
                             linewidth=1.0, edgecolor=BLUE, facecolor='none', linestyle=(0, (4, 3)), zorder=1))
axB.text(0.738, 0.735, 'the workflows MUMO chose, run in order', ha='center', fontsize=7.6, color=MUTED)
box(axB, 0.315, 0.10, 0.285, 0.20, 'Result panel\n(structures, poses, tables)', fc='white', ec=GREEN, fs=7.8)
box(axB, 0.650, 0.10, 0.285, 0.20, 'Run-evidence JSON\nand .docx / PDF report', fc='white', ec=GREEN, fs=7.8)
arrow(axB, (0.60, 0.470), (0.50, 0.305), color=GREEN)
arrow(axB, (0.82, 0.470), (0.80, 0.305), color=GREEN)
fig.savefig(OUT / 'fig1_overview.png', dpi=300, bbox_inches='tight')
fig.savefig(OUT / 'fig1_overview.pdf', bbox_inches='tight')
plt.close(fig)

# ===================== Figure 2: architecture and workflow tree =====================
groups = [
    ('Target and\nevidence', [('Compass', 'Open Targets'), ('Scout', 'ChEMBL'),
                              ('Nexus', 'STRING'), ('Helix', 'BLAST+ / Swiss-Prot')]),
    ('Structure', [('Atlas', 'AlphaFold, UniProt, RCSB PDB,\nTop8000 / MolProbity contours')]),
    ('Simulation', [('Pose', 'AutoDock Vina 1.2.5, Meeko,\nProLIF'), ('Anchor', 'OpenMM, OpenFF'),
                    ('Orbit', 'GFN2-xTB')]),
    ('Properties', [('Fate', 'ADMET-AI (TDC / Chemprop), RDKit'), ('Flux', 'SMARTS transformation rules')]),
    ('Reporting', [('Quill', 'python-docx, Playwright, matplotlib')]),
]
n_agents = sum(len(a) for _, a in groups)
row_h, row_gap, grp_gap = 0.048, 0.030, 0.040
total = n_agents * row_h + (n_agents - len(groups)) * row_gap + (len(groups) - 1) * grp_gap

fig, ax = plt.subplots(figsize=(7.4, 6.4))
ax.set_xlim(0, 1); ax.set_ylim(0, 1); ax.axis('off')
top = 0.925
x_user, x_front, x_grp, x_agent, x_tool = 0.005, 0.155, 0.350, 0.490, 0.680

box(ax, x_user, 0.515, 0.115, 0.115, 'User\nrequest\n(chat)', fc='white', ec=INK, fs=8.2, bold=True)
box(ax, x_front, 0.555, 0.185, 0.115, '1  Front door\nintent parsing,\nrequest router', fc=BLUE, ec=BLUE, fs=8, tc='white')
box(ax, x_front, 0.405, 0.185, 0.115, '2  Registry and\nresilience layer\n(circuit breaker)', fc=DEEP, ec=DEEP, fs=8, tc='white')
arrow(ax, (x_user + 0.122, 0.573), (x_front - 0.004, 0.595), color=INK, lw=1.3)
arrow(ax, (x_front + 0.0925, 0.552), (x_front + 0.0925, 0.523), color=DEEP, lw=1.2)
ax.text(x_front + 0.100, 0.370, 'the chat survives a crash\nin a heavy workflow',
        ha='center', va='top', fontsize=7.2, color=MUTED, linespacing=1.4)

y = top
for gi, (gname, agents) in enumerate(groups):
    g_h = len(agents) * row_h + (len(agents) - 1) * row_gap
    ax.add_patch(FancyBboxPatch((x_grp, y - g_h), 0.110, g_h, boxstyle='round,pad=0.004,rounding_size=0.01',
                                linewidth=1.0, edgecolor=MUTED, facecolor=FILL_T, zorder=2))
    ax.text(x_grp + 0.055, y - g_h / 2, gname, ha='center', va='center', fontsize=7.2, color=INK, linespacing=1.3)
    elbow(ax, x_front + 0.187, 0.613, x_grp - 0.004, y - g_h / 2, color=BLUE)
    ay = y
    for aname, tools in agents:
        box(ax, x_agent, ay - row_h, 0.150, row_h, aname, fc=FILL_M, ec=BLUE, fs=8.4, bold=True)
        elbow(ax, x_grp + 0.112, y - g_h / 2, x_agent - 0.004, ay - row_h / 2, color=LINE)
        ax.plot([x_agent + 0.153, x_tool - 0.006], [ay - row_h / 2, ay - row_h / 2], color=LINE, lw=0.8, zorder=1)
        ax.text(x_tool, ay - row_h / 2, tools, ha='left', va='center', fontsize=7.4, color=MUTED, linespacing=1.3)
        ay -= row_h + row_gap
    y -= g_h + grp_gap

ax.text(x_agent + 0.075, 0.955, '3  Workflows', ha='center', fontsize=8.5, color=INK, fontweight='bold')
ax.text(x_tool - 0.01, 0.955, '4  Tools and databases behind them', ha='left', fontsize=8.5, color=INK, fontweight='bold')
box(ax, x_user, 0.100, 0.325, 0.090, '5  Result panel and run-evidence JSON\n(every call, version and hash recorded)',
    fc='white', ec=GREEN, fs=6.9)
arrow(ax, (x_front + 0.014, 0.402), (0.115, 0.197), color=GREEN)
fig.savefig(OUT / 'fig2_architecture.png', dpi=300, bbox_inches='tight')
fig.savefig(OUT / 'fig2_architecture.pdf', bbox_inches='tight')
plt.close(fig)
print('ok')
