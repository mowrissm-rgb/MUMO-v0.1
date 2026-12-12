"""Convert MUMO_1.0_draft.md to a Word file (headings, paragraphs, bold/italic/code, bullets, tables, figures)."""
import re
from pathlib import Path
from docx import Document
from docx.enum.text import WD_ALIGN_PARAGRAPH
from docx.shared import Pt, Inches, Cm
from docx.oxml.ns import qn
from docx.oxml import OxmlElement

HERE = Path(__file__).parent
lines = (HERE / 'MUMO_1.0_draft.md').read_text(encoding='utf-8').splitlines()
doc = Document()
sec = doc.sections[0]
sec.left_margin = sec.right_margin = Cm(2.2)
sec.top_margin = sec.bottom_margin = Cm(2.2)
st = doc.styles['Normal']; st.font.name = 'Calibri'; st.font.size = Pt(11)
st.element.rPr.rFonts.set(qn('w:eastAsia'), 'Calibri')

TOKEN = re.compile(r'(\*\*[^*]+\*\*|`[^`]+`|\*[^*\s][^*]*\*)')

def add_runs(par, text, size=None):
    for part in TOKEN.split(text):
        if not part:
            continue
        if part.startswith('**') and part.endswith('**'):
            r = par.add_run(part[2:-2]); r.bold = True
        elif part.startswith('`') and part.endswith('`'):
            r = par.add_run(part[1:-1]); r.font.name = 'Consolas'; r.font.size = Pt((size or 11) - 1)
            continue
        elif part.startswith('*') and part.endswith('*') and len(part) > 2:
            r = par.add_run(part[1:-1]); r.italic = True
        else:
            r = par.add_run(part)
        if size: r.font.size = Pt(size)

def shade(cell, color):
    tcPr = cell._tc.get_or_add_tcPr(); sh = OxmlElement('w:shd')
    sh.set(qn('w:val'), 'clear'); sh.set(qn('w:color'), 'auto'); sh.set(qn('w:fill'), color); tcPr.append(sh)

def add_table(rows):
    header = [c.strip() for c in rows[0].strip('|').split('|')]
    body = [[c.strip() for c in r.strip('|').split('|')] for r in rows[2:]]
    t = doc.add_table(rows=1, cols=len(header)); t.style = 'Table Grid'
    for i, h in enumerate(header):
        c = t.rows[0].cells[i]; c.text = ''; add_runs(c.paragraphs[0], '**' + h + '**', 9); shade(c, 'E7EEF5')
    for r in body:
        cells = t.add_row().cells
        for i, v in enumerate(r[:len(header)]):
            cells[i].text = ''; add_runs(cells[i].paragraphs[0], v, 9)
    doc.add_paragraph()

def add_figure(png, caption):
    p = doc.add_paragraph(); p.alignment = WD_ALIGN_PARAGRAPH.CENTER
    p.add_run().add_picture(str(HERE / 'figures' / png), width=Inches(6.3))
    c = doc.add_paragraph(); add_runs(c, caption, 9.5)

FIG = {'3.': None}
i = 0
fig1_done = fig2_done = False
while i < len(lines):
    ln = lines[i]
    if ln.startswith('|'):
        j = i
        while j < len(lines) and lines[j].startswith('|'):
            j += 1
        add_table(lines[i:j]); i = j; continue
    if ln.strip() == '---' or not ln.strip():
        i += 1; continue
    m = re.match(r'^(#{1,3}) (.*)', ln)
    if m:
        level = len(m.group(1))
        if m.group(2) == 'Figures':
            break  # the figures are placed inline before the Discussion
        if m.group(2).startswith('4. Discussion'):
            add_figure('fig1_heldout_vs_floors.png', '**Figure 1.** Held-out proportions against the floor fixed in each protocol before the run. Point: observed proportion; bar: Wilson 95% interval; dashed tick: floor. Filled marker: held-out set; hollow marker: development set.')
            add_figure('fig2_defects_before_after.png', '**Figure 2.** Defects found by validation, before (hollow) and after (filled) each fix. Items are those on which each defect was found, so these show repairs, not independent accuracy.')
        if level == 1:
            p = doc.add_paragraph(); r = p.add_run(m.group(2)); r.bold = True; r.font.size = Pt(18)
        else:
            doc.add_heading(m.group(2), level=level - 1)
        if m.group(2).startswith('3.2 Open failures') and not fig1_done:
            pass
        i += 1; continue
    if ln.startswith('- '):
        p = doc.add_paragraph(style='List Bullet'); add_runs(p, ln[2:]); i += 1; continue
    if re.match(r'^\d+\. ', ln):
        p = doc.add_paragraph(style='List Number'); add_runs(p, re.sub(r'^\d+\. ', '', ln)); i += 1; continue
    p = doc.add_paragraph(); add_runs(p, ln.rstrip('  ').rstrip()); i += 1
    # insert figures after the paragraphs that introduce them
    if ln.startswith('An overview of every test is in Table 2') and not fig1_done:
        pass

# Figures at the end of the Results section: place them before Discussion by rebuilding order
doc.save(HERE / 'MUMO_1.0_draft.docx')
print('saved')
