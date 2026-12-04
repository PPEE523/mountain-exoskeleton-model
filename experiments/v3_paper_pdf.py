"""Render the English draft and put the AI usage statement on a separate page."""
from pathlib import Path
import re
from xml.sax.saxutils import escape

from PIL import Image as RasterImage
from reportlab.lib import colors
from reportlab.lib.enums import TA_LEFT
from reportlab.lib.pagesizes import letter
from reportlab.lib.styles import ParagraphStyle
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.platypus import Image, PageBreak, Paragraph, SimpleDocTemplate, Spacer, KeepTogether
from pypdf import PdfReader


def main():
    root = Path(__file__).resolve().parents[1]
    source = root/'docs/final/FINAL_PAPER_DRAFT.md'
    target = root/'output/pdf/FINAL_PAPER_DRAFT.pdf'
    target.parent.mkdir(parents=True, exist_ok=True)
    regular, bold = 'Helvetica', 'Helvetica-Bold'
    fonts = Path('C:/Windows/Fonts')
    if (fonts/'arial.ttf').exists() and (fonts/'arialbd.ttf').exists():
        pdfmetrics.registerFont(TTFont('DraftSans', str(fonts/'arial.ttf')))
        pdfmetrics.registerFont(TTFont('DraftSansBold', str(fonts/'arialbd.ttf')))
        pdfmetrics.registerFontFamily('DraftSans', normal='DraftSans', bold='DraftSansBold')
        regular, bold = 'DraftSans', 'DraftSansBold'
    styles = {
        'title': ParagraphStyle('Title', fontName=bold, fontSize=26, leading=30, spaceAfter=14),
        'heading': ParagraphStyle('Heading', fontName=bold, fontSize=17, leading=21, spaceBefore=13,
                                  spaceAfter=6, textColor=colors.HexColor('#184967'), keepWithNext=True),
        'subheading': ParagraphStyle('Subheading', fontName=bold, fontSize=12, leading=15,
                                     spaceBefore=8, spaceAfter=5, keepWithNext=True),
        'text': ParagraphStyle('Text', fontName=regular, fontSize=10.5, leading=14.5, spaceAfter=8, alignment=TA_LEFT),
        'caption': ParagraphStyle('Caption', fontName=regular, fontSize=9.5, leading=13, spaceAfter=13,
                                  textColor=colors.HexColor('#354957')),
    }
    flow = []
    images = 0
    for block in source.read_text(encoding='utf-8').split('\n\n'):
        block = block.strip()
        if not block:
            continue
        if block.startswith('!['):
            caption, filename = re.fullmatch(r'!\[(.+)\]\((.+)\)', block).groups()
            file = source.parent/filename
            with RasterImage.open(file) as raster:
                w, h = raster.size
            images += 1
            flow.append(KeepTogether([Image(str(file), width=475, height=475*h/w),
                                      Paragraph(f'<b>Figure {images}.</b> {escape(caption)}', styles['caption'])]))
        elif block.startswith('# AI Tool Usage Statement'):
            flow.extend([PageBreak(), Paragraph('AI Tool Usage Statement', styles['heading'])])
        elif block.startswith('# '):
            level = 'title' if not flow else 'heading'
            flow.append(Paragraph(escape(block[2:]), styles[level]))
        elif block.startswith('## '):
            flow.append(Paragraph(escape(block[3:]), styles['subheading']))
        else:
            for line in block.splitlines():
                line = re.sub(r'\[([^\]]+)\]\(([^)]+)\)', r'\1', line)
                line = line.replace('²', '^2').replace('–', '-').replace('·', '*').replace('×', '*')
                content = escape(line.replace('27美赛校选题目.pdf', 'campus selection problem PDF'))
                flow.append(Paragraph(content, styles['text']))

    def footer(canvas, doc):
        canvas.setStrokeColor(colors.HexColor('#a2bccd'))
        canvas.line(60, 729, 552, 729)
        canvas.setFont(regular, 8.5)
        canvas.setFillColor(colors.HexColor('#354957'))
        canvas.drawString(60, 738, 'MOUNTAIN EXOSKELETON MODEL  /  ENGLISH WORKING DRAFT')
        canvas.drawRightString(552, 38, str(doc.page))

    document = SimpleDocTemplate(str(target), pagesize=letter, topMargin=70, bottomMargin=60,
                                 leftMargin=60, rightMargin=60)
    document.build(flow, onFirstPage=footer, onLaterPages=footer)
    pages = PdfReader(target).pages
    statement = [i for i, page in enumerate(pages) if 'AI Tool Usage Statement' in page.extract_text()]
    if statement != [len(pages)-1] or statement[0] > 25:
        raise ValueError('report page limit or statement boundary failed')
    print(f'Counted report pages: {statement[0]}; AI usage pages: 1; total: {len(pages)}')


if __name__ == '__main__':
    main()
