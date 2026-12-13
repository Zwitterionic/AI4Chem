"""Build the Chinese journal manuscript from README.md with Pandoc, python-docx and LibreOffice."""

import io
import json
import re
import subprocess
import uuid
from pathlib import Path
from tempfile import TemporaryDirectory
from urllib.parse import quote

from docx import Document
from docx.opc.constants import RELATIONSHIP_TYPE as RT
from docx.opc.part import Part
from docx.opc.packuri import PackURI
from docx.enum.style import WD_STYLE_TYPE
from docx.enum.table import WD_TABLE_ALIGNMENT, WD_CELL_VERTICAL_ALIGNMENT
from docx.enum.text import WD_ALIGN_PARAGRAPH
from docx.oxml import OxmlElement, parse_xml
from docx.oxml.ns import qn
from docx.shared import Cm, Pt, RGBColor
from lxml import etree


if __package__:
    from .typography import BODY_PT, SANS, SERIF, WESTERN, WIDTH_CM, print_font
else:
    from typography import BODY_PT, SANS, SERIF, WESTERN, WIDTH_CM, print_font


HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
BASENAME = 'AI4Chem-final'
REMOTE = 'https://github.com/Zwitterionic/AI4Chem/blob/study/amide-closed-loop/'


def repo_link(match):
    label, target = match.groups()
    if '://' in target or target.startswith('#'):
        return match.group(0)
    path, _, anchor = target.partition('#')
    relative = (HERE / path).resolve().relative_to(ROOT).as_posix()
    return f'[{label}]({REMOTE}{quote(relative)}' + ('#' + anchor if anchor else '') + ')'


def word_element(tag, **attributes):
    element = OxmlElement('w:' + tag)
    for key, value in attributes.items():
        element.set(qn('w:' + key), str(value))
    return element


def font(style, east_asian, points, bold=False):
    style.font.name = WESTERN
    style.font.size = Pt(points)
    style.font.color.rgb = RGBColor.from_string('000000')
    style.font.bold = bold
    props = style.element.get_or_add_rPr()
    faces = props.rFonts
    for key in list(faces.attrib):
        if 'theme' in key.lower():
            del faces.attrib[key]
    faces.set(qn('w:eastAsia'), east_asian)
    color = props.find(qn('w:color'))
    color.attrib.pop(qn('w:themeColor'), None)
    lang = props.find(qn('w:lang'))
    if lang is None:
        lang = word_element('lang')
        props.append(lang)
    lang.set(qn('w:eastAsia'), 'zh-CN')


def journal_styles(doc):
    styles = doc.styles
    by_id = {style.style_id: style for style in styles}
    normal = styles['Normal']
    font(normal, SERIF, BODY_PT)
    normal.paragraph_format.alignment = WD_ALIGN_PARAGRAPH.LEFT
    normal.paragraph_format.first_line_indent = Pt(21)
    normal.paragraph_format.space_before = Pt(0)
    normal.paragraph_format.space_after = Pt(0)
    normal.paragraph_format.line_spacing = Pt(16)
    normal.paragraph_format.widow_control = True

    def paragraph_style(name, east_asian, size, *, bold=False, before=0, after=0,
                        align=WD_ALIGN_PARAGRAPH.LEFT, keep=False, spacing=None):
        style = by_id.get(name) or styles.add_style(name, WD_STYLE_TYPE.PARAGRAPH)
        style.base_style = normal
        font(style, east_asian, size, bold)
        p = style.paragraph_format
        p.alignment = align
        p.line_spacing = Pt(spacing if spacing else size + 4)
        p.first_line_indent = Pt(0)
        p.space_before, p.space_after = Pt(before), Pt(after)
        p.keep_with_next = keep
        p.keep_together = True
        return style

    center = WD_ALIGN_PARAGRAPH.CENTER
    paragraph_style('Paper Title', SANS, 18, bold=True, after=6, keep=True)
    paragraph_style('Paper Author', SANS, 12, after=12, keep=True)
    paragraph_style('Paper Abstract', SERIF, 9, after=3, align=WD_ALIGN_PARAGRAPH.LEFT, spacing=14)
    paragraph_style('Paper Keywords', SERIF, 9, after=12)
    paragraph_style('Heading1', SANS, 12, bold=True, before=10, after=3, keep=True)
    paragraph_style('Heading2', SANS, 10.5, bold=True, before=6, after=2, keep=True)
    paragraph_style('Table Caption CN', SANS, 9, bold=True, before=6, after=3, align=center, keep=True)
    paragraph_style('Figure Caption CN', SANS, 9, bold=True, after=6, align=center)
    figure_style = paragraph_style('Paper Figure', SERIF, 9, before=6, after=2, align=center, keep=True)
    figure_style.paragraph_format.line_spacing = 1.0
    paragraph_style('Paper Table Text', SERIF, 9, spacing=13)
    paragraph_style('Paper Table Note', SERIF, 8, before=2, after=3)
    paragraph_style('Paper Resources', SERIF, 9, before=6, after=2)
    refs = paragraph_style('Paper Reference', SERIF, 9, after=2)
    refs.paragraph_format.left_indent = Pt(20)
    refs.paragraph_format.first_line_indent = Pt(-20)
    refs.paragraph_format.tab_stops.add_tab_stop(Pt(20))

    link = styles['Hyperlink']
    link.font.color.rgb = RGBColor.from_string('000000')
    link.element.rPr.find(qn('w:color')).attrib.pop(qn('w:themeColor'), None)
    link.font.underline = True
    return by_id


def format_paragraphs(doc):
    builtins = journal_styles(doc)
    paragraphs = doc.paragraphs
    for index, p in enumerate(paragraphs):
        text = p.text.strip()
        heading = p.style.style_id
        if index == 0:
            p.style = 'Paper Title'
        elif index == 1:
            p.style = 'Paper Author'
        elif text.startswith('摘要：'):
            p.style = 'Paper Abstract'
        elif text.startswith('关键词：'):
            p.style = 'Paper Keywords'
        elif heading == 'Heading2':
            p.style = builtins['Heading1']
        elif heading == 'Heading3':
            p.style = builtins['Heading2']
        elif re.match(r'表\d+\s', text):
            p.style = 'Table Caption CN'
        elif re.match(r'图\d+\s', text):
            p.style = 'Figure Caption CN'
        elif p._p.xpath('.//w:drawing'):
            p.style = 'Paper Figure'
        elif text.startswith('注：'):
            p.style = 'Paper Table Note'
            previous = paragraphs[index - 1]
            if previous.style.name == 'Figure Caption CN':
                previous.paragraph_format.keep_with_next = True
        elif text.startswith('数据与代码'):
            p.style = 'Paper Resources'
        elif re.match(r'^\[\d+\]', text):
            p.style = 'Paper Reference'
            run = p.runs[0]
            run.text = re.sub(r'^(\[\d+\]) +', r'\1\t', run.text)
        else:
            p.style = 'Normal'


def format_table(table, fractions, width, text_columns):
    table.style = None
    table.autofit = False
    table.alignment = WD_TABLE_ALIGNMENT.CENTER
    props = table._tbl.tblPr
    borders = word_element('tblBorders')
    for edge in ('top', 'left', 'bottom', 'right', 'insideH', 'insideV'):
        val = 'single' if edge in ('top', 'bottom') else 'nil'
        borders.append(word_element(edge, val=val, sz=8, color='000000'))
    props.append(borders)
    margins = word_element('tblCellMar')
    for edge, size in [('top', 30), ('bottom', 30), ('left', 54), ('right', 54)]:
        margins.append(word_element(edge, w=size, type='dxa'))
    props.append(margins)
    for col, share in zip(table.columns, fractions, strict=True):
        col.width = int(width * share)
        for cell in col.cells:
            cell.width = col.width
    for index, row in enumerate(table.rows):
        row_props = row._tr.get_or_add_trPr()
        row_props.append(word_element('cantSplit'))
        if index == 0 and row_props.find(qn('w:tblHeader')) is None:
            row_props.append(word_element('tblHeader', val='true'))
        for j, cell in enumerate(row.cells):
            cell.vertical_alignment = WD_CELL_VERTICAL_ALIGNMENT.CENTER
            if index == 0:
                rule = word_element('tcBorders')
                rule.append(word_element('bottom', val='single', sz=4, color='000000'))
                cell._tc.get_or_add_tcPr().append(rule)
            for p in cell.paragraphs:
                p.style = 'Paper Table Text'
                p.alignment = WD_ALIGN_PARAGRAPH.LEFT if j in text_columns else WD_ALIGN_PARAGRAPH.CENTER
                p.paragraph_format.keep_with_next = index < len(table.rows) - 1
                for run in p.runs:
                    run.bold = index == 0


def mixed_script_spacing(doc):
    """Keep authored spaces only, including in readers that disregard inherited flags."""
    normal = doc.styles['Normal'].element.get_or_add_pPr()
    paragraphs = doc.element.body.xpath('.//w:p')
    for props in [normal, *(p.get_or_add_pPr() for p in paragraphs)]:
        for name in ('autoSpaceDE', 'autoSpaceDN', 'adjustRightInd', 'snapToGrid'):
            props.insert_element_before(word_element(name, val=0), 'w:spacing', 'w:ind', 'w:jc',
                                        'w:outlineLvl', 'w:rPr', 'w:sectPr')
    # Pandoc sets theme fonts in docDefaults. Give importers explicit defaults as well.
    defaults = doc.styles.element.xpath('./w:docDefaults/w:rPrDefault/w:rPr')[0]
    defaults.rFonts.attrib.clear()
    for key, face in [('ascii', WESTERN), ('hAnsi', WESTERN), ('eastAsia', SERIF)]:
        defaults.rFonts.set(qn('w:' + key), face)
    defaults.sz.val = Pt(BODY_PT)
    defaults.find(qn('w:szCs')).set(qn('w:val'), str(int(2 * BODY_PT)))
    defaults.find(qn('w:lang')).set(qn('w:eastAsia'), 'zh-CN')


def embed_fonts(doc):
    """Embed document subsets as OOXML obfuscated TrueType parts (ECMA-376)."""
    text = ''.join(doc.element.body.xpath('.//w:t/text()'))
    table = doc.part.part_related_by(RT.FONT_TABLE)
    fonts = parse_xml(table.blob)
    settings = doc.settings.element
    settings.insert_element_before(word_element('embedTrueTypeFonts'), 'w:embedSystemFonts')
    settings.insert_element_before(word_element('saveSubsetFonts'), 'w:proofState')
    settings.insert_element_before(word_element('doNotAutoCompressPictures'), 'w:decimalSymbol')
    for family, fallback, faces in [(SERIF, 'SimSun', ('Regular', 'Bold')),
                                    (SANS, 'SimHei', ('Bold',)),
                                    (WESTERN, 'Times New Roman', ('Regular', 'Bold', 'Italic'))]:
        font_entry = word_element('font', name=family)
        fonts.append(font_entry)
        font_entry.append(word_element('altName', val=fallback))
        font_entry.append(word_element('family', val='swiss' if family == SANS else 'roman'))
        for face in faces:
            data = bytearray(print_font(family, face, text))
            key = uuid.uuid4()
            for index, byte in enumerate(key.bytes[::-1] * 2):
                data[index] ^= byte
            path = PackURI('/word/fonts/' + family.replace(' ', '') + '-' + face + '.odttf')
            part = Part(path, 'application/vnd.openxmlformats-officedocument.obfuscatedFont',
                        bytes(data), doc.part.package)
            embed = word_element('embed' + face, fontKey='{' + str(key).upper() + '}', subsetted='true')
            embed.set(qn('r:id'), table.relate_to(part, RT.FONT))
            font_entry.append(embed)
    table._blob = etree.tostring(fonts, encoding='UTF-8', xml_declaration=True, standalone=True)


def main():
    source = (HERE / 'README.md').read_text(encoding='utf-8')
    source = re.sub(r'(?<!!)\[([^\]]+)\]\(([^)]+)\)', repo_link, source)
    # A nonprinting word joiner keeps the citation with its preceding text after reflow.
    source = re.sub(r'<sup>(\[[0-9,–-]+\])</sup>', '\u2060' + r'^\1^', source)
    raw = subprocess.run(['pandoc', '--from=markdown-implicit_figures', '--to=docx',
                          '-M', 'lang=zh-Hans', '--resource-path=' + str(HERE)],
                         input=source.encode(), stdout=subprocess.PIPE, cwd=HERE, check=True).stdout
    doc = Document(io.BytesIO(raw))
    doc.core_properties.title = doc.paragraphs[0].text
    doc.core_properties.author = doc.paragraphs[1].text
    doc.core_properties.subject = doc.core_properties.title
    section = doc.sections[0]
    section.page_width, section.page_height = Cm(21), Cm(29.7)
    section.top_margin, section.bottom_margin = Cm(2.54), Cm(2.54)
    section.left_margin = section.right_margin = Cm((21 - WIDTH_CM) / 2)
    section.footer_distance = Cm(1.25)
    width = section.page_width - section.left_margin - section.right_margin
    format_paragraphs(doc)
    layouts = [((.36, .16, .16, .16, .16), {0}), ((.29, .17, .17, .37), {0}), ((.29, .71), {0, 1})]
    for table, (fractions, text_columns) in zip(doc.tables, layouts, strict=True):
        format_table(table, fractions, width, text_columns)
    for shape in doc.inline_shapes:
        ratio = shape.height / shape.width
        shape.width = width
        shape.height = int(shape.width * ratio)
    footer = section.footer.paragraphs[0]
    footer.style = 'Paper Table Note'
    footer.alignment = WD_ALIGN_PARAGRAPH.CENTER
    footer._p.append(word_element('fldSimple', instr='PAGE'))
    mixed_script_spacing(doc)
    embed_fonts(doc)
    with TemporaryDirectory() as temp:
        work = Path(temp)
        word = work / f'{BASENAME}.docx'
        doc.save(word)
        options = {name: {'type': 'boolean', 'value': value} for name, value in
                   [('UseLosslessCompression', 'true'), ('ReduceImageResolution', 'false')]}
        subprocess.run(['soffice', '-env:UserInstallation=' + (work / 'profile').as_uri(),
                        '--headless', '--convert-to', 'pdf:writer_pdf_Export:' + json.dumps(options), '--outdir',
                        str(work), str(word)], check=True)
        pdf = word.with_suffix('.pdf')
        if not pdf.is_file():
            raise RuntimeError('LibreOffice did not produce the PDF')
        for path in (word, pdf):
            (HERE / path.name).write_bytes(path.read_bytes())


if __name__ == '__main__':
    main()
