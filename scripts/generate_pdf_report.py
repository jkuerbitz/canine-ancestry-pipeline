#!/usr/bin/env python3
"""
generate_pdf_report.py — Consumer-friendly PDF breed ancestry report for Bub.

Generates a multi-page PDF report summarizing canine breed ancestry analysis.
Pages 1-13 covering breed composition, methods, chromosome painting, multi-method
comparison, genetic neighborhood, ADMIXTURE, family tree, ancestry depth, coat color,
body size & health, wolf heritage, and summary concordance.

Usage:
    conda run -n canine_analysis python scripts/generate_pdf_report.py
"""

import os
import sys

from reportlab.lib.pagesizes import letter
from reportlab.lib.colors import HexColor, black, white
from reportlab.lib.units import inch
from reportlab.lib.styles import ParagraphStyle
from reportlab.lib.enums import TA_LEFT, TA_CENTER
from reportlab.pdfgen import canvas
from reportlab.platypus import Paragraph, Table, TableStyle
from reportlab.lib.utils import ImageReader
from PIL import Image

# ---------------------------------------------------------------------------
# Paths
# ---------------------------------------------------------------------------
BASE_DIR = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
OUTPUT_PDF = os.path.join(BASE_DIR, 'results', 'summary',
                          'bub_breed_ancestry_report.pdf')

# ---------------------------------------------------------------------------
# Style Constants
# ---------------------------------------------------------------------------
PAGE_W, PAGE_H = letter  # 612 x 792 points
MARGIN_L = 54
MARGIN_R = 54
MARGIN_T = 54
MARGIN_B = 54
CONTENT_W = PAGE_W - MARGIN_L - MARGIN_R  # 504 pt

NAVY = HexColor('#1a2332')
ACCENT = HexColor('#2c5f8a')
BREED_COLORS = {
    'GSD':   HexColor('#4682B4'),
    'Bully': HexColor('#FF7F50'),
    'GOLD':  HexColor('#DAA520'),
    'CHOW':  HexColor('#9370DB'),
}

# Paragraph styles
STYLE_BODY = ParagraphStyle(
    'body',
    fontName='Helvetica',
    fontSize=10,
    leading=14,
    textColor=black,
    alignment=TA_LEFT,
)

STYLE_BODY_CENTER = ParagraphStyle(
    'body_center',
    fontName='Helvetica',
    fontSize=10,
    leading=14,
    textColor=black,
    alignment=TA_CENTER,
)

# ---------------------------------------------------------------------------
# Helper Functions
# ---------------------------------------------------------------------------

def draw_header_bar(c, title):
    """Draw a full-width NAVY bar at page top with white title text.

    Returns the y position just below the bar (ready for next content).
    """
    bar_h = 44
    bar_y = PAGE_H - MARGIN_T - bar_h
    c.setFillColor(NAVY)
    c.rect(MARGIN_L, bar_y, CONTENT_W, bar_h, fill=1, stroke=0)
    c.setFillColor(white)
    c.setFont('Helvetica-Bold', 18)
    c.drawString(MARGIN_L + 14, bar_y + 14, title)
    return bar_y - 16  # 16pt spacing below bar


def draw_body_text(c, text, x, y, max_width, font='Helvetica', size=10,
                   leading=14, color=black):
    """Render word-wrapped text using Paragraph. Returns y after text."""
    style = ParagraphStyle(
        'tmp',
        fontName=font,
        fontSize=size,
        leading=leading,
        textColor=color,
        alignment=TA_LEFT,
    )
    para = Paragraph(text, style)
    pw, ph = para.wrap(max_width, 9999)
    # y is the top of where we want text; drawOn takes bottom-left
    draw_y = y - ph
    if draw_y < MARGIN_B:
        return draw_y  # caller should check for overflow
    para.drawOn(c, x, draw_y)
    return draw_y


def draw_image_centered(c, img_path, y, max_w, max_h):
    """Center an image horizontally, scale proportionally. Returns y below image.

    Handles missing files gracefully by printing a warning and returning y unchanged.
    """
    if not os.path.exists(img_path):
        print(f"  WARNING: image not found, skipping: {img_path}")
        return y

    img = Image.open(img_path)
    iw, ih = img.size
    aspect = iw / ih

    # Scale to fit within max_w x max_h
    draw_w = max_w
    draw_h = draw_w / aspect
    if draw_h > max_h:
        draw_h = max_h
        draw_w = draw_h * aspect

    x = MARGIN_L + (CONTENT_W - draw_w) / 2
    draw_y = y - draw_h
    c.drawImage(img_path, x, draw_y, width=draw_w, height=draw_h,
                preserveAspectRatio=True, anchor='c')
    return draw_y - 10  # 10pt gap below image


def draw_footer(c, page_num):
    """Draw centered page number at bottom."""
    c.setFont('Helvetica', 9)
    c.setFillColor(HexColor('#666666'))
    c.drawCentredString(PAGE_W / 2, MARGIN_B - 20,
                        str(page_num))
    c.setFillColor(black)


def new_page(c, pn):
    """Finish current page (with footer), start a new one. Increments page counter."""
    draw_footer(c, pn[0])
    c.showPage()
    pn[0] += 1


# ---------------------------------------------------------------------------
# Page Functions
# ---------------------------------------------------------------------------

def page_cover(c, pn):
    """Page 1: Cover page."""
    # Navy block — top ~40%
    navy_h = PAGE_H * 0.40
    navy_y = PAGE_H - navy_h
    c.setFillColor(NAVY)
    c.rect(0, navy_y, PAGE_W, navy_h, fill=1, stroke=0)

    # Title text inside navy block
    center_x = PAGE_W / 2
    title_y = navy_y + navy_h * 0.55
    c.setFillColor(white)
    c.setFont('Helvetica-Bold', 24)
    c.drawCentredString(center_x, title_y, 'CANINE BREED ANCESTRY REPORT')

    c.setFont('Helvetica', 14)
    c.drawCentredString(center_x, title_y - 30, 'Independent Genetic Analysis')

    # Below navy block — white area
    y = navy_y - 60

    # Dog name
    c.setFillColor(NAVY)
    c.setFont('Helvetica-Bold', 22)
    c.drawCentredString(center_x, y, 'Gracchus Babeuf')
    y -= 28
    c.setFont('Helvetica', 16)
    c.setFillColor(ACCENT)
    c.drawCentredString(center_x, y, '(Bub)')

    # Separator line
    y -= 24
    c.setStrokeColor(HexColor('#cccccc'))
    c.setLineWidth(1)
    c.line(PAGE_W * 0.3, y, PAGE_W * 0.7, y)

    # Details
    y -= 30
    c.setFillColor(black)
    c.setFont('Helvetica', 11)
    details = [
        'Report Date: March 1, 2026',
        '',
        'Reference Panel: Parker et al. (2017)',
        '1,355 dogs \u2022 177 breeds',
        '',
        'Genomic Markers: 143,122 SNPs',
    ]
    for line in details:
        c.drawCentredString(center_x, y, line)
        y -= 18

    # No page number on cover; just show the page
    c.showPage()
    pn[0] += 1


def page_breed_composition(c, pn):
    """Page 2: Breed Composition — pie chart + summary table."""
    y = draw_header_bar(c, 'Breed Composition')

    # Pie chart
    img = os.path.join(BASE_DIR, 'results', 'local_ancestry',
                       'breed_proportions_pie.png')
    y = draw_image_centered(c, img, y, 5 * inch, 4 * inch)

    # Body text
    text = (
        'Bub is a four-breed mix. His genome is composed of approximately '
        '45% German Shepherd Dog, 37% American Pit Bull Terrier, '
        '10% Golden Retriever, and 8% Chow Chow. These proportions were '
        'determined by RFMix2 haplotype-based local ancestry inference \u2014 '
        'the same class of algorithm used by commercial testing services.'
    )
    y = draw_body_text(c, text, MARGIN_L, y, CONTENT_W)
    y -= 14

    # Breed table with colored dots
    breed_data = [
        ('German Shepherd Dog',       '45.5%', BREED_COLORS['GSD']),
        ('American Pit Bull Terrier', '36.9%', BREED_COLORS['Bully']),
        ('Golden Retriever',          '9.5%',  BREED_COLORS['GOLD']),
        ('Chow Chow',                '8.2%',  BREED_COLORS['CHOW']),
    ]

    # Build table rows — we use a colored bullet character for the dot
    header = ['', 'Breed', 'Proportion']
    rows = [header]
    for breed, pct, color in breed_data:
        dot_style = ParagraphStyle('dot', fontName='Helvetica-Bold',
                                   fontSize=14, textColor=color, leading=14)
        dot = Paragraph('\u25cf', dot_style)
        breed_style = ParagraphStyle('br', fontName='Helvetica', fontSize=10,
                                     leading=14)
        breed_p = Paragraph(breed, breed_style)
        pct_style = ParagraphStyle('pct', fontName='Helvetica-Bold',
                                   fontSize=10, leading=14, alignment=TA_CENTER)
        pct_p = Paragraph(pct, pct_style)
        rows.append([dot, breed_p, pct_p])

    col_widths = [24, 260, 80]
    tbl = Table(rows, colWidths=col_widths)
    tbl.setStyle(TableStyle([
        ('FONTNAME', (0, 0), (-1, 0), 'Helvetica-Bold'),
        ('FONTSIZE', (0, 0), (-1, 0), 9),
        ('TEXTCOLOR', (0, 0), (-1, 0), HexColor('#666666')),
        ('BOTTOMPADDING', (0, 0), (-1, 0), 6),
        ('TOPPADDING', (0, 1), (-1, -1), 3),
        ('BOTTOMPADDING', (0, 1), (-1, -1), 3),
        ('LINEBELOW', (0, 0), (-1, 0), 0.5, HexColor('#cccccc')),
        ('VALIGN', (0, 0), (-1, -1), 'MIDDLE'),
    ]))

    tw, th = tbl.wrap(CONTENT_W, 9999)
    tbl_x = MARGIN_L + (CONTENT_W - sum(col_widths)) / 2
    tbl_y = y - th
    tbl.drawOn(c, tbl_x, tbl_y)

    new_page(c, pn)


def page_how_it_works(c, pn):
    """Page 3: How It Works — methodology overview."""
    y = draw_header_bar(c, 'How It Works')

    paragraphs = [
        'This report was generated by analyzing Bub\u2019s DNA against a reference '
        'panel of 1,355 dogs from 177 breeds (Parker et al., 2017). Over 143,000 '
        'genetic markers (SNPs) were compared using four independent analytical '
        'methods:',

        '<b>Principal Component Analysis (PCA)</b> projects Bub\u2019s genetic '
        'profile into the landscape of known breeds to see where he falls '
        'relative to purebred clusters.',

        '<b>ADMIXTURE</b> is a statistical model that estimates the proportion '
        'of Bub\u2019s genome derived from each ancestral population, tested at '
        'multiple levels of complexity (K=2 through K=30).',

        '<b>RFMix2</b> is a haplotype-based algorithm that traces ancestry along '
        'each chromosome, identifying which breed contributed each DNA segment. '
        'This is the same class of method used by Embark Veterinary.',

        '<b>IBS Ranking</b> provides a direct genome-wide similarity comparison '
        'to every breed in the reference panel, measuring identical-by-state '
        'allele sharing.',

        'All four methods independently converge on the same four-breed '
        'composition, providing high confidence in the results.',
    ]

    for text in paragraphs:
        y = draw_body_text(c, text, MARGIN_L, y, CONTENT_W)
        y -= 10

    new_page(c, pn)


def page_chromosome_painting(c, pn):
    """Page 4: Chromosome Painting — RFMix2 karyogram."""
    y = draw_header_bar(c, 'Chromosome Painting')

    img = os.path.join(BASE_DIR, 'results', 'rfmix', 'rfmix_karyogram.png')
    y = draw_image_centered(c, img, y, 6.5 * inch, 7.5 * inch)

    text = (
        'Each of Bub\u2019s 38 chromosome pairs is painted by breed ancestry '
        'using RFMix2. Some chromosomes are nearly entirely from one breed '
        '\u2014 for example, chromosome 22 is 89% German Shepherd, while '
        'chromosome 35 is 91% Pit Bull. Others are a mosaic of all four '
        'breeds. Longer continuous segments of a single breed color indicate '
        'more recent ancestry from that breed.'
    )
    y = draw_body_text(c, text, MARGIN_L, y, CONTENT_W)

    new_page(c, pn)


def page_multi_method(c, pn):
    """Page 5: Multi-Method Comparison."""
    y = draw_header_bar(c, 'Multi-Method Comparison')

    img = os.path.join(BASE_DIR, 'results', 'rfmix',
                       'all_methods_stacked.png')
    y = draw_image_centered(c, img, y, 6 * inch, 4.5 * inch)

    text = (
        'Six independent analytical methods were applied to Bub\u2019s genome. '
        'While exact percentages vary by method \u2014 each has different '
        'strengths and statistical assumptions \u2014 all converge on the same '
        'four-breed model: German Shepherd, Pit Bull, Golden Retriever, and '
        'Chow Chow. RFMix2, which analyzes haplotype patterns like commercial '
        'labs, shows the closest agreement with Embark\u2019s results.'
    )
    y = draw_body_text(c, text, MARGIN_L, y, CONTENT_W)

    new_page(c, pn)


def page_genetic_neighborhood(c, pn):
    """Page 6 (& possibly 7): PCA + IBS plots.

    Tries to fit both images and text on one page. If they don't fit,
    splits PCA onto page 6 and IBS onto page 7.
    """
    y = draw_header_bar(c, 'Genetic Neighborhood')

    pca_img = os.path.join(BASE_DIR, 'results', 'pca',
                           'pca_zoomed_neighborhood.png')
    ibs_img = os.path.join(BASE_DIR, 'results', 'summary',
                           'ibs_breed_ranking.png')

    caption = (
        'In PCA space (top), Bub falls between the German Shepherd and Pit '
        'Bull breed clusters \u2014 exactly where a roughly 50/50 mix of these '
        'two breeds should appear. By direct genome-wide similarity (bottom), '
        'German Shepherds are Bub\u2019s closest breed match by a wide margin: '
        'all 10 GSD reference dogs rank as his 10 most genetically similar '
        'individuals out of 1,355 dogs.'
    )

    # Measure how much space we need
    # PCA image: wide aspect (~2.1), so at 6" wide -> ~2.86" tall
    pca_max_w = 6 * inch
    pca_max_h = 3.5 * inch
    pca_im = Image.open(pca_img)
    pca_aspect = pca_im.size[0] / pca_im.size[1]
    pca_draw_h = min(pca_max_h, pca_max_w / pca_aspect)

    # IBS image: aspect ~1.2, so at 6" wide -> 5" tall; cap at 3.5"
    ibs_max_w = 6 * inch
    ibs_max_h = 3.5 * inch
    ibs_im = Image.open(ibs_img)
    ibs_aspect = ibs_im.size[0] / ibs_im.size[1]
    ibs_draw_h = min(ibs_max_h, ibs_max_w / ibs_aspect)

    # Caption height estimate
    cap_style = ParagraphStyle('tmp', fontName='Helvetica', fontSize=10,
                               leading=14)
    cap_para = Paragraph(caption, cap_style)
    _, cap_h = cap_para.wrap(CONTENT_W, 9999)

    total_needed = pca_draw_h + 10 + ibs_draw_h + 10 + cap_h + 10
    available = y - MARGIN_B

    if total_needed <= available:
        # Both fit on one page
        y = draw_image_centered(c, pca_img, y, pca_max_w, pca_max_h)
        y = draw_image_centered(c, ibs_img, y, ibs_max_w, ibs_max_h)
        y = draw_body_text(c, caption, MARGIN_L, y, CONTENT_W)
        new_page(c, pn)
    else:
        # Split across two pages
        # Page 6: PCA
        y = draw_image_centered(c, pca_img, y, pca_max_w, pca_max_h)
        pca_caption = (
            'In PCA space, Bub falls between the German Shepherd and Pit '
            'Bull breed clusters \u2014 exactly where a roughly 50/50 mix of '
            'these two breeds should appear.'
        )
        y = draw_body_text(c, pca_caption, MARGIN_L, y, CONTENT_W)
        new_page(c, pn)

        # Page 7: IBS
        y = draw_header_bar(c, 'Breed Similarity Ranking')
        y = draw_image_centered(c, ibs_img, y, ibs_max_w, ibs_max_h)
        ibs_caption = (
            'By direct genome-wide similarity, German Shepherds are Bub\u2019s '
            'closest breed match by a wide margin: all 10 GSD reference dogs '
            'rank as his 10 most genetically similar individuals out of '
            '1,355 dogs.'
        )
        y = draw_body_text(c, ibs_caption, MARGIN_L, y, CONTENT_W)
        new_page(c, pn)


def page_admixture(c, pn):
    """Page 7 (or 8): ADMIXTURE population structure."""
    y = draw_header_bar(c, 'Population Structure')

    img = os.path.join(BASE_DIR, 'results', 'admixture',
                       'bub_ancestry_annotated.png')
    y = draw_image_centered(c, img, y, 6 * inch, 5.5 * inch)

    text = (
        'ADMIXTURE models Bub\u2019s genome as a mixture of K ancestral '
        'populations. As K increases, more breed-specific clusters emerge. '
        'At K=15, a cluster dominated by German Shepherds captures 40% of '
        'Bub\u2019s ancestry. At K=30, GSD (36%), Bully breeds (11%), and '
        'Chow Chow (7%) each resolve into their own pure clusters. The '
        'annotated bars above show how Bub\u2019s ancestry composition '
        'resolves as model complexity increases.'
    )
    y = draw_body_text(c, text, MARGIN_L, y, CONTENT_W)

    new_page(c, pn)


def page_family_tree(c, pn):
    """Page 8: Inferred Family Tree — parsimonious pedigree."""
    y = draw_header_bar(c, 'Inferred Family Tree')

    img = os.path.join(BASE_DIR, 'results', 'rfmix',
                       'parsimonious_pedigree.png')
    y = draw_image_centered(c, img, y, 5.5 * inch, 5 * inch)

    text1 = (
        'RFMix2 resolves ancestry on each of Bub\u2019s two haplotypes '
        '(one from each parent), allowing reconstruction of the likely '
        'pedigree. The simplest model that fits the data uses 11 purebred '
        'ancestors, with a total error of just 3.7 percentage points.'
    )
    y = draw_body_text(c, text1, MARGIN_L, y, CONTENT_W)
    y -= 10

    text2 = (
        'Parent B had a purebred German Shepherd grandparent, explaining '
        'the very large GSD haplotype blocks on that side. Chow Chow and '
        'Golden Retriever entered the family line 3+ generations back on '
        'both sides, likely as a Chow \u00d7 Golden cross. Both parents were '
        'complex multi-breed mixes with remarkably similar compositions '
        '\u2014 suggesting they came from the same mixed-breed community.'
    )
    y = draw_body_text(c, text2, MARGIN_L, y, CONTENT_W)

    new_page(c, pn)


def page_ancestry_depth(c, pn):
    """Page 9: Ancestry Depth — segment length distributions."""
    y = draw_header_bar(c, 'Ancestry Depth')

    img = os.path.join(BASE_DIR, 'results', 'rfmix',
                       'segment_length_distributions.png')
    y = draw_image_centered(c, img, y, 5.5 * inch, 5 * inch)

    text = (
        'The length of ancestry segments reveals how recently each breed '
        'entered Bub\u2019s lineage. Longer segments indicate more recent '
        'ancestry. German Shepherd and Pit Bull segments are large '
        '(median 10\u201312 Mb, max ~89 Mb), consistent with grandparents or '
        'great-grandparents. Chow Chow and Golden Retriever segments are '
        'shorter (median ~5 Mb, max ~33 Mb), placing these breeds 3+ '
        'generations back in the pedigree.'
    )
    y = draw_body_text(c, text, MARGIN_L, y, CONTENT_W)

    new_page(c, pn)


def page_coat_color(c, pn):
    """Page 10: Coat Color Genetics."""
    y = draw_header_bar(c, 'Coat Color Genetics')

    img = os.path.join(BASE_DIR, 'results', 'traits',
                       'coat_color_pathway.png')
    y = draw_image_centered(c, img, y, 5.5 * inch, 4.5 * inch)

    text = (
        'Bub\u2019s coat color is determined by 7 genetic loci working in a '
        'hierarchical epistasis pathway. His E<sup>m</sup>/E<sup>m</sup> '
        'genotype produces the distinctive black face mask (inherited from '
        'his GSD ancestry), while A<sup>y</sup>/a<sup>t</sup> creates the '
        'fawn/sable body color. He carries one copy of the dilute allele '
        '(D/d, likely from his Pit Bull ancestry). Predicted appearance: '
        'fawn/sable with black mask. Actual appearance: confirmed match.'
    )
    y = draw_body_text(c, text, MARGIN_L, y, CONTENT_W)

    new_page(c, pn)


def page_health(c, pn):
    """Page 11: Body Size & Health."""
    y = draw_header_bar(c, 'Body Size & Health')

    # Sub-section: Body Size
    y = draw_body_text(c, '<b>Body Size</b>', MARGIN_L, y, CONTENT_W,
                       size=12, leading=16)
    y -= 6

    text_size = (
        'All five major body size loci are homozygous for the large allele '
        '(10/10 large alleles). Embark predicted weight: 65.65 lbs. '
        'Actual weight: ~70 lbs.'
    )
    y = draw_body_text(c, text_size, MARGIN_L, y, CONTENT_W)
    y -= 6

    img = os.path.join(BASE_DIR, 'results', 'traits',
                       'body_size_alleles.png')
    y = draw_image_centered(c, img, y, 5 * inch, 3 * inch)

    # Sub-section: Health Screening
    y = draw_body_text(c, '<b>Health Screening</b>', MARGIN_L, y, CONTENT_W,
                       size=12, leading=16)
    y -= 6

    text_health = (
        '254 of 255 genetic health variants are clear. The single at-risk '
        'result (ALT/GPT) causes a benign elevation of a liver enzyme in '
        'blood tests \u2014 it is not a disease and is common across many '
        'breeds. All critical breed-specific conditions are clear:'
    )
    y = draw_body_text(c, text_health, MARGIN_L, y, CONTENT_W)
    y -= 10

    # Health tests table
    GREEN = HexColor('#2d8a4e')
    header_style = ParagraphStyle('hdr', fontName='Helvetica-Bold',
                                  fontSize=9, textColor=white, leading=12,
                                  alignment=TA_LEFT)
    test_style = ParagraphStyle('tst', fontName='Helvetica', fontSize=9,
                                leading=12, alignment=TA_LEFT)
    clear_style = ParagraphStyle('clr', fontName='Helvetica-Bold',
                                 fontSize=9, textColor=GREEN, leading=12,
                                 alignment=TA_CENTER)

    health_tests = [
        'MDR1 Drug Sensitivity',
        'Degenerative Myelopathy (DM)',
        'Von Willebrand Disease III',
        'Exercise-Induced Collapse',
        'Dilated Cardiomyopathy',
    ]

    rows = [[Paragraph('Test', header_style),
             Paragraph('Status', header_style)]]
    for test in health_tests:
        rows.append([Paragraph(test, test_style),
                     Paragraph('CLEAR', clear_style)])

    col_widths = [300, 100]
    tbl = Table(rows, colWidths=col_widths)
    tbl.setStyle(TableStyle([
        ('BACKGROUND', (0, 0), (-1, 0), NAVY),
        ('TEXTCOLOR', (0, 0), (-1, 0), white),
        ('TOPPADDING', (0, 0), (-1, -1), 4),
        ('BOTTOMPADDING', (0, 0), (-1, -1), 4),
        ('LEFTPADDING', (0, 0), (-1, -1), 8),
        ('RIGHTPADDING', (0, 0), (-1, -1), 8),
        ('LINEBELOW', (0, 0), (-1, -2), 0.5, HexColor('#cccccc')),
        ('VALIGN', (0, 0), (-1, -1), 'MIDDLE'),
        ('BACKGROUND', (0, 1), (-1, 1), HexColor('#f5f5f5')),
        ('BACKGROUND', (0, 3), (-1, 3), HexColor('#f5f5f5')),
        ('BACKGROUND', (0, 5), (-1, 5), HexColor('#f5f5f5')),
    ]))

    tw, th = tbl.wrap(CONTENT_W, 9999)
    tbl_x = MARGIN_L + (CONTENT_W - sum(col_widths)) / 2
    tbl_y = y - th
    tbl.drawOn(c, tbl_x, tbl_y)

    new_page(c, pn)


def page_wolf_heritage(c, pn):
    """Page 12: Wolf Heritage."""
    y = draw_header_bar(c, 'Wolf Heritage')

    img = os.path.join(BASE_DIR, 'results', 'popgen',
                       'wolf_ibs_by_breed.png')
    y = draw_image_centered(c, img, y, 5.5 * inch, 5 * inch)

    text = (
        'Bub\u2019s genome-wide similarity to wolves (IBS = 0.646) places him '
        'at the 100th percentile among German Shepherds \u2014 more wolf-proximal '
        'than the average GSD. This is driven by his Chow Chow ancestry: '
        'Chow Chows are one of the most ancient, wolf-proximal breeds '
        '(ranked 2nd of 170 breeds for wolf similarity). Embark\u2019s wolfiness '
        'score of 0.6% (low) reflects a different metric \u2014 recent wolf DNA '
        'introgression, which Bub does not have. His elevated wolf-IBS is '
        'ancient breed heritage, not recent wolf ancestry.'
    )
    y = draw_body_text(c, text, MARGIN_L, y, CONTENT_W)

    new_page(c, pn)


def page_summary(c, pn):
    """Page 13: Summary & Concordance."""
    y = draw_header_bar(c, 'Summary')

    # Comparison table
    LIGHT_BLUE = HexColor('#e8f0fe')
    ALT_GRAY = HexColor('#f5f5f5')

    hdr_style = ParagraphStyle('hdr', fontName='Helvetica-Bold', fontSize=9,
                               textColor=white, leading=12,
                               alignment=TA_CENTER)
    hdr_left = ParagraphStyle('hdrl', fontName='Helvetica-Bold', fontSize=9,
                              textColor=white, leading=12,
                              alignment=TA_LEFT)
    cell_style = ParagraphStyle('cell', fontName='Helvetica', fontSize=9,
                                leading=12, alignment=TA_CENTER)
    cell_left = ParagraphStyle('celll', fontName='Helvetica', fontSize=9,
                               leading=12, alignment=TA_LEFT)
    cell_bold = ParagraphStyle('cellb', fontName='Helvetica-Bold', fontSize=9,
                               leading=12, alignment=TA_LEFT)

    rows = [
        [Paragraph('Method', hdr_left),
         Paragraph('GSD', hdr_style),
         Paragraph('Bully', hdr_style),
         Paragraph('Chow', hdr_style),
         Paragraph('Golden', hdr_style)],
        [Paragraph('Embark', cell_bold),
         Paragraph('53.3%', cell_style),
         Paragraph('40.7%', cell_style),
         Paragraph('~3.6%', cell_style),
         Paragraph('~2.4%', cell_style)],
        [Paragraph('RFMix2', cell_left),
         Paragraph('45.5%', cell_style),
         Paragraph('36.9%', cell_style),
         Paragraph('8.2%', cell_style),
         Paragraph('9.5%', cell_style)],
        [Paragraph('Supervised ADMIXTURE', cell_left),
         Paragraph('33\u201343%', cell_style),
         Paragraph('18\u201337%', cell_style),
         Paragraph('9\u201316%', cell_style),
         Paragraph('21\u201323%', cell_style)],
        [Paragraph('Local Ancestry', cell_left),
         Paragraph('48.9%', cell_style),
         Paragraph('28.8%', cell_style),
         Paragraph('9.2%', cell_style),
         Paragraph('13.0%', cell_style)],
        [Paragraph('IBS Ranking', cell_left),
         Paragraph('#1', cell_style),
         Paragraph('#16', cell_style),
         Paragraph('#162', cell_style),
         Paragraph('#36', cell_style)],
    ]

    col_widths = [140, 80, 80, 80, 80]
    tbl = Table(rows, colWidths=col_widths)
    tbl.setStyle(TableStyle([
        ('BACKGROUND', (0, 0), (-1, 0), NAVY),
        ('TEXTCOLOR', (0, 0), (-1, 0), white),
        ('BACKGROUND', (0, 1), (-1, 1), LIGHT_BLUE),
        ('BACKGROUND', (0, 3), (-1, 3), ALT_GRAY),
        ('BACKGROUND', (0, 5), (-1, 5), ALT_GRAY),
        ('TOPPADDING', (0, 0), (-1, -1), 5),
        ('BOTTOMPADDING', (0, 0), (-1, -1), 5),
        ('LEFTPADDING', (0, 0), (-1, -1), 8),
        ('RIGHTPADDING', (0, 0), (-1, -1), 8),
        ('LINEBELOW', (0, 0), (-1, -2), 0.5, HexColor('#cccccc')),
        ('LINEBELOW', (0, -1), (-1, -1), 0.5, HexColor('#cccccc')),
        ('VALIGN', (0, 0), (-1, -1), 'MIDDLE'),
    ]))

    tw, th = tbl.wrap(CONTENT_W, 9999)
    tbl_x = MARGIN_L + (CONTENT_W - sum(col_widths)) / 2
    tbl_y = y - th
    tbl.drawOn(c, tbl_x, tbl_y)
    y = tbl_y - 16

    # Key Findings
    y = draw_body_text(c, '<b>Key Findings</b>', MARGIN_L, y, CONTENT_W,
                       size=12, leading=16)
    y -= 6

    findings = [
        '1. All four of Embark\u2019s breed calls are independently confirmed '
        'by multiple analytical methods.',
        '2. German Shepherd (~45%) and Pit Bull (~37%) are high-confidence '
        'primary breeds.',
        '3. Embark\u2019s 6% Supermutt is resolved: ~8% Chow Chow and ~10% '
        'Golden Retriever \u2014 real breed components, not just statistical '
        'traces.',
        '4. Health profile is excellent: 254/255 tests clear, including '
        'MDR1 and DM.',
        '5. F<sub>ROH</sub> = 0.047 (2.3rd percentile) \u2014 Bub\u2019s '
        'parents were not closely related.',
    ]

    for finding in findings:
        y = draw_body_text(c, finding, MARGIN_L, y, CONTENT_W)
        y -= 6

    # Footer note
    y -= 10
    note = (
        'Analysis: PLINK 1.9, ADMIXTURE 1.3.0, RFMix2 v2.03, Beagle 5.5. '
        'Reference: Parker et al. (2017) Cell Reports. '
        'Report generated March 1, 2026.'
    )
    y = draw_body_text(c, note, MARGIN_L, y, CONTENT_W,
                       size=8, leading=10, color=HexColor('#888888'))

    new_page(c, pn)


# ---------------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------------

def main():
    os.makedirs(os.path.dirname(OUTPUT_PDF), exist_ok=True)

    c = canvas.Canvas(OUTPUT_PDF, pagesize=letter)
    c.setTitle('Canine Breed Ancestry Report — Gracchus Babeuf')
    c.setAuthor('Bub DNA Analysis Pipeline')

    pn = [1]  # mutable page counter

    # Pages 1-7 (may expand if PCA/IBS splits)
    page_cover(c, pn)
    page_breed_composition(c, pn)
    page_how_it_works(c, pn)
    page_chromosome_painting(c, pn)
    page_multi_method(c, pn)
    page_genetic_neighborhood(c, pn)
    page_admixture(c, pn)

    # Pages 8-13
    page_family_tree(c, pn)
    page_ancestry_depth(c, pn)
    page_coat_color(c, pn)
    page_health(c, pn)
    page_wolf_heritage(c, pn)
    page_summary(c, pn)

    c.save()
    total_pages = pn[0] - 1  # pn was incremented after last showPage
    print(f'Report saved to {OUTPUT_PDF} ({total_pages} pages)')


if __name__ == '__main__':
    main()
