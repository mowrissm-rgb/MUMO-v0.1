"""Convert MUMO_tool_paper_draft.md to a Word file.

Differs from build_docx.py in two ways that matter: the tool-paper draft is hard-wrapped, so
consecutive text lines are joined into one paragraph rather than becoming one paragraph each; and
figures are placed at named headings, including the interface screenshots.
"""
import re
from pathlib import Path

from docx import Document
from docx.enum.text import WD_ALIGN_PARAGRAPH
from docx.oxml import OxmlElement
from docx.oxml.ns import qn
from docx.shared import Cm, Inches, Pt

HERE = Path(__file__).parent
FIGDIR = HERE / 'figures'
SRC = HERE / 'MUMO_tool_paper_draft.md'
OUT = HERE / 'MUMO_tool_paper_draft.docx'

# figure blocks, keyed by the heading they are placed BEFORE
FIGURES = {
    '2. MUMO: overview and architecture': [
        ('fig1_overview.png', '**Figure 1.** (A) The usual route: each stage in its own interface, with a '
         'file conversion at every handover. (B) MUMO: one conversation, the workflows chosen and run for '
         'the user, with the result and a run-evidence record returned together.'),
        ('fig2_architecture.png', '**Figure 2.** Architecture. A request enters the chat front door, is '
         'mapped by the router, and is served by one or more of eleven workflows grouped by stage. Each '
         'workflow owns its tools and databases. Every run returns a result panel and a run-evidence file.'),
    ],
    '3.2 The chat': [
        ('screens/app_landing_hero.jpg', '**Figure 3.** The front door. (A) The landing page names what the '
         'platform does and the engines behind it.'),
        ('screens/app_landing_pipeline.jpg', '(B) The five stages as the service presents them: Describe, '
         'Resolve, Dock, Analyse, Explain and export.'),
    ],
    '3.5 What the interface refuses to do': [
        ('screens/app_chat_entry.jpg', '**Figure 4.** The chat, a run and its result. (A) The entry screen: '
         'one message box, shortcut buttons for the commonest workflows, and a sidebar of earlier sessions.'),
        ('screens/app_run_progress.jpg', '(B) A docking run in progress, reporting which ligand is being '
         'docked, how many receptor atoms fall inside the search box, and that the worker is independent of '
         'the browser tab.'),
        ('screens/app_dock_results.jpg', '(C) The result panel. Affinity, estimated Ki, ligand efficiency, '
         'rescoring, consensus and pose consistency are reported beside MUMO\'s own confidence and '
         'reliability verdicts, with the method and the exports below.'),
        ('screens/app_pose_3d_site.jpg', '**Figure 5.** The pose. (A) The 3D viewer at the binding site, '
         'with the docked ligand in sticks and each detected contact drawn to its labelled residue.'),
        ('screens/app_interactions_2d.jpg', '(B) The matching 2D interaction map. Both views come from one '
         'analysis, so the residues and counts cannot disagree with the results table.'),
    ],
    '6. Discussion': [
        ('fig1_heldout_vs_floors.png', '**Figure 6.** Held-out proportions against the floor fixed in each '
         'protocol before the run. Point: observed proportion; bar: Wilson 95% interval; dashed tick: '
         'floor. Filled marker: held-out set; hollow marker: development set.'),
        ('fig2_defects_before_after.png', '**Figure 7.** Defects found by validation, before (hollow) and '
         'after (filled) each fix. Items are those on which each defect was found, so these show repairs, '
         'not independent accuracy.'),
    ],
}

doc = Document()
sec = doc.sections[0]
sec.left_margin = sec.right_margin = Cm(2.2)
sec.top_margin = sec.bottom_margin = Cm(2.2)
st = doc.styles['Normal']
st.font.name = 'Calibri'
st.font.size = Pt(11)
st.element.rPr.rFonts.set(qn('w:eastAsia'), 'Calibri')

TOKEN = re.compile(r'(\*\*[^*]+\*\*|`[^`]+`|\*[^*\s][^*]*\*)')


def add_runs(par, text, size=None):
    for part in TOKEN.split(text):
        if not part:
            continue
        if part.startswith('**') and part.endswith('**'):
            r = par.add_run(part[2:-2])
            r.bold = True
        elif part.startswith('`') and part.endswith('`'):
            r = par.add_run(part[1:-1])
            r.font.name = 'Consolas'
            r.font.size = Pt((size or 11) - 1)
            continue
        elif part.startswith('*') and part.endswith('*') and len(part) > 2:
            r = par.add_run(part[1:-1])
            r.italic = True
        else:
            r = par.add_run(part)
        if size:
            r.font.size = Pt(size)


def shade(cell, color):
    tcPr = cell._tc.get_or_add_tcPr()
    sh = OxmlElement('w:shd')
    sh.set(qn('w:val'), 'clear')
    sh.set(qn('w:color'), 'auto')
    sh.set(qn('w:fill'), color)
    tcPr.append(sh)


def add_table(rows):
    header = [c.strip() for c in rows[0].strip('|').split('|')]
    body = [[c.strip() for c in r.strip('|').split('|')] for r in rows[2:]]
    t = doc.add_table(rows=1, cols=len(header))
    t.style = 'Table Grid'
    for i, h in enumerate(header):
        c = t.rows[0].cells[i]
        c.text = ''
        add_runs(c.paragraphs[0], '**' + h + '**', 9)
        shade(c, 'E7EEF5')
    for r in body:
        cells = t.add_row().cells
        for i, v in enumerate(r[:len(header)]):
            cells[i].text = ''
            add_runs(cells[i].paragraphs[0], v, 9)
    doc.add_paragraph()


def add_figure(rel, caption):
    path = FIGDIR / rel
    if not path.exists():
        print('  MISSING FIGURE:', rel)
        return False
    p = doc.add_paragraph()
    p.alignment = WD_ALIGN_PARAGRAPH.CENTER
    p.add_run().add_picture(str(path), width=Inches(6.0))
    c = doc.add_paragraph()
    add_runs(c, caption, 9.5)
    return True


lines = SRC.read_text(encoding='utf-8').splitlines()
placed = set()
i = 0
n_par = n_tab = n_fig = n_head = 0

while i < len(lines):
    ln = lines[i]

    if ln.startswith('|'):
        j = i
        while j < len(lines) and lines[j].startswith('|'):
            j += 1
        add_table(lines[i:j])
        n_tab += 1
        i = j
        continue

    if ln.strip() == '---' or not ln.strip():
        i += 1
        continue

    m = re.match(r'^(#{1,3}) (.*)', ln)
    if m:
        title = m.group(2)
        for anchor, figs in FIGURES.items():
            if title.startswith(anchor) and anchor not in placed:
                for rel, cap in figs:
                    if add_figure(rel, cap):
                        n_fig += 1
                placed.add(anchor)
        level = len(m.group(1))
        if level == 1:
            p = doc.add_paragraph()
            r = p.add_run(title)
            r.bold = True
            r.font.size = Pt(18)
        else:
            doc.add_heading(title, level=level - 1)
        n_head += 1
        i += 1
        continue

    if ln.startswith('- ') or re.match(r'^\d+\. ', ln):
        style = 'List Bullet' if ln.startswith('- ') else 'List Number'
        text = ln[2:] if ln.startswith('- ') else re.sub(r'^\d+\. ', '', ln)
        j = i + 1                       # continuation lines of one list item are indented
        while j < len(lines) and lines[j].startswith('   ') and lines[j].strip():
            text += ' ' + lines[j].strip()
            j += 1
        p = doc.add_paragraph(style=style)
        add_runs(p, text)
        n_par += 1
        i = j
        continue

    # a hard-wrapped paragraph: join until a blank line or something structural
    text = ln.strip()
    j = i + 1
    while (j < len(lines) and lines[j].strip() and not lines[j].startswith(('|', '#', '- ', '---'))
           and not re.match(r'^\d+\. ', lines[j])):
        text += ' ' + lines[j].strip()
        j += 1
    p = doc.add_paragraph()
    add_runs(p, text)
    n_par += 1
    i = j

doc.save(OUT)
print(f'saved {OUT.name}: {n_head} headings, {n_par} paragraphs, {n_tab} tables, {n_fig} figures')
missing = [a for a in FIGURES if a not in placed]
if missing:
    print('ANCHORS NOT FOUND:', missing)
