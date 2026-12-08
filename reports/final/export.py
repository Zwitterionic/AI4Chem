"""Export the Chinese final report. Requires Pandoc, python-docx, WeasyPrint and a CJK font."""

import io
import re
import subprocess
from pathlib import Path
from tempfile import TemporaryDirectory
from urllib.parse import quote

from docx import Document
from docx.enum.text import WD_ALIGN_PARAGRAPH
from docx.oxml import OxmlElement
from docx.oxml.ns import qn
from docx.shared import Cm, Pt, RGBColor
from weasyprint import HTML


HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
TITLE = '人工智能体辅助酰胺偶联产率预测与条件推荐'
BREAK = '<!-- newpage -->'
REMOTE = 'https://github.com/Zwitterionic/AI4Chem/blob/study/amide-closed-loop/'
CSS = '''
@page { size: A4; margin: 18mm 20mm 19mm;
  @top-left { content: 'AI4Chem  /  化学智能体研究'; color: #53656a; font-size: 8pt; }
  @bottom-right { content: '结题报告     ' counter(page) ' / ' counter(pages); color: #53656a; font-size: 8pt; }
}
html { font: 11.5pt/1.6 'Noto Sans CJK SC', sans-serif; color: #192d34; }
body { margin: 0; } section + section { break-before: page; }
h1, h2 { color: #124d51; line-height: 1.34; break-after: avoid; }
h1 { font-size: 23pt; margin: 0 0 4mm; letter-spacing: -.2pt; }
h2 { font-size: 15pt; margin: 5mm 0 2.2mm; } section h2:first-child { margin-top: 0; }
p { margin: 0 0 2.8mm; orphans: 2; widows: 2; } strong { font-weight: 700; }
ol { padding-left: 6mm; margin: 2mm 0; } li { padding-left: 1mm; margin: 1.2mm 0; }
table { border-collapse: collapse; width: 100%; margin: 3mm 0; font-size: 10.2pt; line-height: 1.46; }
th, td { padding: 1.5mm 2mm; vertical-align: top; border-bottom: .5pt solid #d2dfe0; }
thead th { background: #e1efee; color: #164e51; } tr { break-inside: avoid; }
section:last-child table { table-layout: fixed; } section:last-child col:first-child { width: 24% !important; }
section:last-child col:nth-child(2) { width: 76% !important; } section:last-child td:first-child { width: 24%; font-weight: bold; }
figure { margin: 2mm 0; } figcaption { color: #435e64; font-size: 9pt; }
img { display: block; width: 96%; margin: 2mm auto; }
a { color: #176266; text-decoration: none; }
'''


def remote_link(match):
    label, target = match.groups()
    if '://' in target or target.startswith('#'):
        return match.group(0)
    path, _, anchor = target.partition('#')
    relative = (HERE / path).resolve().relative_to(ROOT).as_posix()
    return f'[{label}]({REMOTE}{quote(relative)}' + ('#' + anchor if anchor else '') + ')'


def convert(text, kind, *options):
    return subprocess.run(['pandoc', '--from=markdown+pipe_tables+raw_attribute', '--to=' + kind, *options],
                          input=text.encode(), capture_output=True, cwd=HERE, check=True).stdout


def set_font(style, size, color=None):
    style.font.name = 'Aptos'
    style.font.size = Pt(size)
    style.element.get_or_add_rPr().rFonts.set(qn('w:eastAsia'), 'Microsoft YaHei')
    if color:
        style.font.color.rgb = RGBColor.from_string(color)


def reference_docx(path):
    raw = subprocess.check_output(['pandoc', '--print-default-data-file', 'reference.docx'])
    doc = Document(io.BytesIO(raw))
    section = doc.sections[0]
    section.page_width, section.page_height = Cm(21), Cm(29.7)
    section.left_margin = section.right_margin = Cm(1.9)
    section.top_margin = section.bottom_margin = Cm(1.8)
    for name in ('Normal', 'Body Text', 'First Paragraph', 'Compact'):
        style = doc.styles[name]
        set_font(style, 10.5)
        style.paragraph_format.line_spacing = 1.27
        style.paragraph_format.space_after = Pt(5)
    by_id = {style.style_id: style for style in doc.styles}
    for level, size in [(1, 22), (2, 15)]:
        style = by_id[f'Heading{level}']
        set_font(style, size, '124D51')
        style.paragraph_format.space_before = Pt(9)
        style.paragraph_format.space_after = Pt(5)
    doc.save(path)


def export_word(text):
    with TemporaryDirectory() as temp:
        ref = Path(temp) / 'reference.docx'
        reference_docx(ref)
        manual_break = '```{=openxml}\n<w:p><w:r><w:br w:type="page"/></w:r></w:p>\n```'
        raw = convert(text.replace(BREAK, manual_break), 'docx', '--reference-doc=' + str(ref),
                      '-M', 'lang=zh-CN', '--resource-path=' + str(HERE), '--dpi=175')
    doc = Document(io.BytesIO(raw))
    doc.core_properties.title = TITLE
    doc.core_properties.author = 'AI4Chem 小组'
    doc.core_properties.subject = '人工智能体在化学研究中的应用 · 结题报告'
    for table in doc.tables:
        widths = {2: [3.8, 13.2], 4: [4.3, 3.3, 3.0, 6.4], 5: [4.5, 2.7, 2.7, 2.7, 4.4]}[len(table.columns)]
        table.autofit = False
        for column, width in zip(table.columns, widths):
            column.width = Cm(width)
            for cell in column.cells:
                cell.width = Cm(width)
        for cell in table.rows[0].cells:
            shade = OxmlElement('w:shd')
            shade.set(qn('w:fill'), 'E1EFEE')
            cell._tc.get_or_add_tcPr().append(shade)
    footer = doc.sections[0].footer.paragraphs[0]
    footer.alignment = WD_ALIGN_PARAGRAPH.RIGHT
    footer.add_run('AI4Chem  ·  结题报告     ')
    field = OxmlElement('w:fldSimple')
    field.set(qn('w:instr'), 'PAGE')
    footer._p.append(field)
    doc.save(HERE / 'AI4Chem-final.docx')


def main():
    text = (HERE / 'README.md').read_text(encoding='utf-8')
    text = re.sub(r'(?<!!)\[([^\]]+)\]\(([^)]+)\)', remote_link, text)
    export_word(text)
    sections = ''.join('<section>' + convert(p, 'html5').decode() + '</section>' for p in text.split(BREAK))
    html = f'<html lang="zh-CN"><head><meta charset="utf-8"><title>{TITLE}</title><style>{CSS}</style></head><body>{sections}</body></html>'
    HTML(string=html, base_url=str(HERE) + '/').write_pdf(HERE / 'AI4Chem-final.pdf')


if __name__ == '__main__':
    main()
