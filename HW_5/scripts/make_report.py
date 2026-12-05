"""Build the short PDF report from the saved metrics and figures."""
import json
import os
from pathlib import Path
import time

from reportlab.lib import colors
from reportlab.lib.enums import TA_LEFT
from reportlab.lib.pagesizes import A4
from reportlab.lib.styles import ParagraphStyle
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.platypus import SimpleDocTemplate, Paragraph, Spacer, Table, TableStyle, Image, PageBreak

ROOT = Path(__file__).resolve().parents[1]
# ReportLab then writes an unambiguous UTC timestamp in the PDF metadata.
os.environ['SOURCE_DATE_EPOCH'] = str(int(time.time()))
m = json.loads((ROOT / 'alignment/metrics.json').read_text())
pdfmetrics.registerFont(TTFont('DejaVu', '/usr/share/fonts/truetype/dejavu/DejaVuSans.ttf'))
pdfmetrics.registerFont(TTFont('DejaVuBold', '/usr/share/fonts/truetype/dejavu/DejaVuSans-Bold.ttf'))
pdfmetrics.registerFont(TTFont('DejaVuMono', '/usr/share/fonts/truetype/dejavu/DejaVuSansMono.ttf'))
body = ParagraphStyle('body', fontName='DejaVu', fontSize=9.5, leading=13, spaceAfter=7)
heading = ParagraphStyle('heading', parent=body, fontName='DejaVuBold', fontSize=11, leading=15, spaceBefore=7, spaceAfter=7)
title = ParagraphStyle('title', parent=heading, fontSize=16, leading=21, spaceBefore=0)
small = ParagraphStyle('small', parent=body, fontSize=8, leading=11)
mono = ParagraphStyle('mono', parent=body, fontName='DejaVuMono', fontSize=7.5, leading=11)
story = []

def p(text, style=body):
    story.append(Paragraph(text, style))

def table(rows, widths):
    cells = [[Paragraph(str(c), small) for c in row] for row in rows]
    t = Table(cells, colWidths=widths, hAlign='LEFT')
    t.setStyle(TableStyle([
        ('BACKGROUND', (0, 0), (-1, 0), colors.HexColor('#eeeeee')),
        ('VALIGN', (0, 0), (-1, -1), 'TOP'),
        ('LINEBELOW', (0, 0), (-1, 0), 0.6, colors.HexColor('#777777')),
        ('LINEBELOW', (0, 1), (-1, -1), 0.25, colors.HexColor('#cccccc')),
        ('LEFTPADDING', (0, 0), (-1, -1), 6),
        ('RIGHTPADDING', (0, 0), (-1, -1), 6),
        ('TOPPADDING', (0, 0), (-1, -1), 4),
        ('BOTTOMPADDING', (0, 0), (-1, -1), 4),
    ]))
    story.extend([t, Spacer(1, 7)])

p('Домашнее задание 5', title)
p('Шелестов Кирилл, группа 23213. 05.12.2026.', small)
p('Сравнение моделей RoseTTAFold2 и AlphaFold2 методом jCE. Совпадение частичное: '
  'RMSD 3,11 Å для 88 из 100 аминокислотных остатков, TM-score 0,63.')
p('Последовательность и получение моделей', heading)
seq = ''.join((ROOT / 'data/sequence.fasta').read_text().splitlines()[1:])
p(seq[:60] + '<br/>' + seq[60:], mono)
p('Оба расчета выполнены в Google Colab на GPU по указанным в задании ноутбукам. '
  'Ноутбуки с выводами, архивы и полные каталоги результатов сохранены. '
  'Каждая модель содержит одну цепь A длиной 100 остатков.')
table([
    ['Параметр', 'RoseTTAFold2', 'AlphaFold2'],
    ['Веса / выбранная модель', 'RF2_apr23, seed0_00', 'alphafold2_ptm, model_4'],
    ['Модели / seed / рециклы', '1 / 0 / 6', '5 / 0 / 3'],
    ['Основная MSA', 'max_msa = 256', 'max_seq = 512'],
    ['Шаблоны', 'Нет', 'Нет'],
    ['Средний pLDDT выбранной модели', f"{m['rosettafold2_mean_plddt']:.2f}", f"{m['alphafold2_mean_plddt']:.2f}"],
], [205, 150, 150])
p('MSA получены через MMseqs2. В AlphaFold2 выбрана rank_001 по pLDDT, без Amber. '
  'RoseTTAFold2 запущен на Tesla T4 в runtime 2026.07: Python 3.12.13, '
  'PyTorch 2.4.0+cu124, DGL 2.4.0+cu124. Исправлена установка зависимостей и '
  'последовательная загрузка официальных весов с проверкой SHA256; '
  'параметры предсказания сохранены.', small)
p('Парное выравнивание', heading)
p('Оба PDB загружены в веб-интерфейс RCSB PDB. Выбран jCE и Chain A для каждой '
  'структуры. Модели мономерные, соответствуют Assembly 1; отдельного поля Assembly '
  'для загруженных файлов в текущем интерфейсе нет.')
table([
    ['Показатель RCSB', 'Результат'],
    ['RMSD / TM-score', '3,11 Å / 0,63'],
    ['Выровненные пары / покрытие', '88 / 88% каждой модели'],
    ['Идентичность в выравнивании', '91%'],
], [285, 220])
p('Пары участков RoseTTAFold2 / AlphaFold2: 3-16 / 3-16, 19-26 / 17-24, '
  '27-92 / 27-92. jCE сопоставляет структуру и допускает сдвиги и пропуски, '
  'поэтому при одинаковых исходных последовательностях его идентичность равна 91%. '
  'Независимая подгонка тех же пар дает 3,106 Å, матрица RCSB дает 3,110 Å. '
  'В PDB и PyMOL сохранена матрица сервиса без повторного совмещения.', small)
p('Выводы', heading)
p('Обе модели имеют три основных альфа-спиральных участка. Первые два совпадают '
  'по границам: 2-18 и 29-52. Третий начинается с позиции 57 и заканчивается '
  'на 86 в RoseTTAFold2 и на 90 в AlphaFold2. Лучше совмещаются позиции 61-80: '
  'среднее расстояние Cα равно 0,89 Å. Для позиций 41-60 оно равно 1,56 Å. '
  'Сильнее различаются концы белка: для позиций 81-100 среднее расстояние '
  '6,31 Å, максимальное 14,85 Å.')
p('Общая спиральная организация похожа, но положение концевых участков различается. '
  'У AlphaFold2 выше средний pLDDT. Без экспериментальной структуры '
  'нельзя определить, какое предсказание точнее.')

story.append(PageBreak())
p('Визуализация выравнивания', title)
story.append(Image(str(ROOT / 'visualization/jce_overlay_front.png'), width=448, height=336))
p('Рис. 1. Наложение в PyMOL. RoseTTAFold2: оранжевый, цепь A. AlphaFold2: синий, '
  'цепь B. Цепь AlphaFold2 переименована только в общей визуализации. '
  'Сессия: visualization/jce_alignment.pse.', small)
story.append(Image(str(ROOT / 'visualization/confidence_and_distance.png'), width=448, height=291.2))
p('Рис. 2. pLDDT и расстояния Cα между одинаковыми позициями всех 100 остатков '
  'после применения матрицы jCE. Этот график включает и концевые остатки, '
  'не вошедшие в 88 пар выравнивания.', small)
p('Программы: '
  '<link href="https://colab.research.google.com/github/sokrypton/ColabFold/blob/main/RoseTTAFold2.ipynb">RoseTTAFold2</link>, '
  '<link href="https://colab.research.google.com/github/sokrypton/ColabFold/blob/main/AlphaFold2.ipynb">AlphaFold2</link>, '
  '<link href="https://www.rcsb.org/alignment">RCSB PDB jCE</link>, PyMOL 2.5.0.', small)

def footer(canvas, doc):
    canvas.setFont('DejaVu', 8)
    canvas.drawRightString(A4[0] - 45, 23, str(doc.page))

doc = SimpleDocTemplate(str(ROOT / 'report.pdf'), pagesize=A4,
                        rightMargin=45, leftMargin=45, topMargin=32, bottomMargin=32,
                        title='Домашнее задание 5. Сравнение моделей белка', author='Шелестов Кирилл')
doc.build(story, onFirstPage=footer, onLaterPages=footer)
print('Saved', ROOT / 'report.pdf')
