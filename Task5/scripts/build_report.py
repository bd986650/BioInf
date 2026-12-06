#!/usr/bin/env python3
"""Build the Russian report from the saved, actual result files."""
import csv
import json
from pathlib import Path
from reportlab.lib import colors
from reportlab.lib.enums import TA_CENTER
from reportlab.lib.styles import getSampleStyleSheet, ParagraphStyle
from reportlab.lib.pagesizes import A4
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.platypus import (SimpleDocTemplate, Paragraph, Spacer, Table,
                               TableStyle, Image, PageBreak, KeepTogether)
from reportlab.graphics.shapes import Drawing, Line, String, PolyLine, Rect
from reportlab.graphics import renderPDF

ROOT = Path(__file__).resolve().parents[1]
BLUE = colors.HexColor('#008AA5')
MAGENTA = colors.HexColor('#BA259B')
INK = colors.HexColor('#18263B')


def fonts():
    candidates = [Path('/System/Library/Fonts/Supplemental'),
                  Path('/usr/share/fonts/truetype/dejavu')]
    for base in candidates:
        regular, bold = (('Arial.ttf', 'Arial Bold.ttf') if 'System' in str(base)
                         else ('DejaVuSans.ttf', 'DejaVuSans-Bold.ttf'))
        if (base/regular).exists():
            pdfmetrics.registerFont(TTFont('Body', str(base/regular)))
            pdfmetrics.registerFont(TTFont('BodyBold', str(base/bold)))
            pdfmetrics.registerFontFamily('Body', normal='Body', bold='BodyBold',
                                          italic='Body', boldItalic='BodyBold')
            return
    raise RuntimeError('Install Arial or DejaVu Sans for Cyrillic report text')


def confidence_plot():
    rows = list(csv.DictReader((ROOT/'alignment/confidence_comparison.csv').open()))
    d = Drawing(495, 208)
    left, bottom, width, height = 39, 38, 438, 143
    for y in range(0, 101, 20):
        yy = bottom+height*y/100
        d.add(Line(left, yy, left+width, yy, strokeColor=colors.HexColor('#DFE5EB'), strokeWidth=.5))
        d.add(String(left-7, yy-3, str(y), fontName='Body', fontSize=8, textAnchor='end'))
    for x in [1, 20, 40, 60, 80, 100]:
        xx = left+width*(x-1)/99
        d.add(String(xx, bottom-15, str(x), fontName='Body', fontSize=8, textAnchor='middle'))
    for key, color in [('ESMFold_pLDDT_0_100', BLUE), ('RoseTTAFold2_pLDDT_0_100', MAGENTA)]:
        points = []
        for r in rows:
            points.extend([left+width*(int(r['residue'])-1)/99,
                           bottom+height*float(r[key])/100])
        d.add(PolyLine(points, strokeColor=color, strokeWidth=1.5))
    d.add(Line(left, bottom, left, bottom+height, strokeColor=INK, strokeWidth=.6))
    d.add(Line(left, bottom, left+width, bottom, strokeColor=INK, strokeWidth=.6))
    d.add(String(left, 196, 'pLDDT (0–100), Cα', fontName='BodyBold', fontSize=9, fillColor=INK))
    d.add(String(left+width/2, 6, 'Номер аминокислотного остатка',
                 fontName='Body', fontSize=9, textAnchor='middle'))
    for x, label, color in [(225, 'ESMFold', BLUE), (337, 'RoseTTAFold2', MAGENTA)]:
        d.add(Line(x, 199, x+16, 199, strokeColor=color, strokeWidth=2))
        d.add(String(x+21, 196, label, fontName='Body', fontSize=9, fillColor=INK))
    return d


def main():
    fonts()
    styles = getSampleStyleSheet()
    styles.add(ParagraphStyle('TitleRU', fontName='BodyBold', fontSize=21, leading=25,
                              textColor=INK, spaceAfter=12))
    styles.add(ParagraphStyle('H', fontName='BodyBold', fontSize=12, leading=16,
                              textColor=INK, spaceBefore=11, spaceAfter=6))
    styles.add(ParagraphStyle('P', fontName='Body', fontSize=10, leading=14,
                              textColor=INK, spaceAfter=7))
    styles.add(ParagraphStyle('SmallRU', parent=styles['P'], fontSize=8.5, leading=11))
    styles.add(ParagraphStyle('CaptionRU', parent=styles['P'], fontSize=9, leading=12))
    def p(text, style='P'):
        return Paragraph(text, styles[style])
    def table(rows, widths):
        t = Table([[p(str(c), 'SmallRU') for c in row] for row in rows], colWidths=widths, hAlign='LEFT')
        t.setStyle(TableStyle([
            ('BACKGROUND', (0,0), (-1,0), colors.HexColor('#EAF0F5')),
            ('VALIGN', (0,0), (-1,-1), 'TOP'),
            ('LEFTPADDING', (0,0), (-1,-1), 8), ('RIGHTPADDING', (0,0), (-1,-1), 8),
            ('TOPPADDING', (0,0), (-1,-1), 6), ('BOTTOMPADDING', (0,0), (-1,-1), 3),
            ('LINEBELOW', (0,0), (-1,0), .7, colors.HexColor('#B8C6D4')),
            ('LINEBELOW', (0,1), (-1,-1), .3, colors.HexColor('#E1E7EE'))]))
        return t
    seq = ''.join(l.strip() for l in (ROOT/'input/sequence.fasta').read_text().splitlines() if not l.startswith('>'))
    data = json.loads((ROOT/'alignment/summary.json').read_text())
    confidence = json.loads((ROOT/'alignment/confidence_summary.json').read_text())
    supplement = json.loads((ROOT/'alignment/supplementary_metrics.json').read_text())
    story = [p('Задание 5<br/>Сравнение структур белка', 'TitleRU'),
             p('<b>Белов Данил Валерьевич</b> · 6 декабря 2026 года'),
             p('Исходные данные', 'H'),
             p('Последовательность: 100 аминокислот. Назначены ESMFold и RoseTTAFold2; программа структурного выравнивания — MMLigner.'),
             p(seq[:50]+'<br/>'+seq[50:], 'SmallRU'),
             p('В обоих PDB проверены цепь A, 100 Cα и полное совпадение последовательности с заданием.'),
             p('Основные результаты', 'H'),
             table([['Показатель', 'Результат'],
                    ['MMLigner: сопоставленные пары / покрытие', '50 пар / 50% каждой модели'],
                    ['MMLigner: RMSD по Cα этих 50 пар', f"{data['mmligner_reported_rmsd_A']:.5f} Å"],
                    ['MMLigner: Compression', '+53,1744 бит'],
                    ['Проверка RMSD по выданным координатам', f"{data['ca_rmsd_A']:.5f} Å"],
                    ['Отдельный Kabsch-fit всех 100 Cα', f"{supplement['all_100_residue_identity_fit_rmsd_A']:.5f} Å"],
                    ['Средний pLDDT по Cα: ESMFold / RF2', '52,82 / 61,58']], [306, 189]),
             Spacer(1,7),
             p('MMLigner сопоставил остатки <b>47–65 и 70–100</b>; номера внутри всех 50 пар совпадают. Покрытие 50% — доля структурно сопоставленных остатков, а не идентичность последовательностей. Обе последовательности идентичны исходной.'),
             p('Вывод', 'H'),
             p('C-концевые спиральные участки предсказаны сходным образом, однако их расположение и N-концевые области заметно различаются. RMSD 6,43 Å при покрытии 50% означает ограниченное структурное согласие. Утверждать совпадение общей укладки оснований нет.'),
             p('Независимый Kabsch-fit по всем позициям 1–100, без исключения выбросов, даёт RMSD 21,27 Å и подтверждает сильное расхождение глобальной геометрии. Это дополнительный расчёт, не результат MMLigner.'),
             p('Экспериментальной структуры для оценки точности здесь нет. Более высокий средний pLDDT RoseTTAFold2 сам по себе не доказывает, что его структура точнее.'),
             PageBreak(),
             p('Визуализация наложения', 'TitleRU'),
             p('<font color="#008AA5"><b>Голубой — ESMFold, цепь A.</b></font> '
               '<font color="#BA259B"><b>Пурпурный — RoseTTAFold2, цепь B.</b></font>'),
             p('Показаны все 100 остатков обеих моделей. Применено преобразование MMLigner, повторное совмещение в PyMOL не выполнялось. Цепь RF2 переименована в B только в сравнительном файле.'),
             Image(str(ROOT/'visualization/overlay.png'), width=450, height=350),
             p('Рис. 1. Основной ракурс: совпадение части C-концевых спиралей и расхождение протяжённых N-концевых участков.', 'CaptionRU'),
             Image(str(ROOT/'visualization/overlay_rotated.png'), width=300, height=233.33),
             p('Рис. 2. Второй ракурс, поворот на 90°. Сессия: visualization/comparison.pse; программа: PyMOL 3.2.0a.', 'CaptionRU'),
             PageBreak(),
             p('Уверенность и условия расчёта', 'TitleRU')]
    plot = confidence_plot()
    renderPDF.drawToFile(plot, str(ROOT/'visualization/confidence_profile.pdf'))
    story.extend([plot,
        p('Рис. 3. В ответе ESM Atlas B-factor задан в шкале 0–1: для графика и средних значений он умножен на 100. У RF2 исходная шкала 0–100. Оригинальные PDB не изменены.', 'CaptionRU'),
        p('Остатки 1–46 имеют низкую среднюю уверенность: 43,59 / 43,34. Для 80–100 средние выше: 79,71 / 81,22 (ESMFold / RF2). Это поддерживает более устойчивое предсказание C-конца, но не доказывает неупорядоченность N-конца. Калибровка уверенности у методов может различаться.'),
        p('Предсказания в Google Colab', 'H'),
        p('<b>ESMFold v1:</b> официальный ESM Atlas API из копии назначенного ноутбука; запрос 06.12.2026 14:24:25 UTC, HTTP 200. API рекомендован исходным ноутбуком для коротких мономеров. Серверные параметры по умолчанию; число рециклов API не раскрывает.', 'SmallRU'),
        p('<b>RoseTTAFold2:</b> RF2_apr23, X1, MMseqs2 (MSA: 1897 × 100), seed 0, одна модель, num_recycles=6 (проходы 0–6), max_msa=256, без dropout/MLM. Выбрана лучшая модель по pLDDT. Запуск 14:29:36 UTC, код завершения 0, время 421 с.', 'SmallRU'),
        p('Устранена несовместимость DGL 0.1.3 с Python 3.13: отдельное окружение Python 3.11.18, PyTorch 2.4.0+cu124, DGL 1.1.3, e3nn 0.5.5, NumPy 1.26.4. Репозиторий CUDA-колёс DGL был недоступен, поэтому RF2 рассчитан на CPU в float32. В predict.py заменены half() на float() и отключён CUDA autocast; архитектура и веса сохранены. Журналы ошибок и патч приложены.', 'SmallRU'),
        p('Доступность MMLigner Web', 'H'),
        p('Ссылка Try online на сайте разработчика вернула HTTP 404 (06.12.2026 14:15:40 UTC). Использован <b>локальный официальный MMLigner 1.0.2</b>, цепь A каждого PDB, первый и единственный модельный набор. Ответ 404 и полный вывод CLI сохранены. Требование веб-интерфейса не выполнено буквально: замену следует согласовать с преподавателем.', 'SmallRU'),
        p('Материалы и источники', 'H'),
        p('В комплекте: выполненные .ipynb, два PDB, MSA/NPZ, stdout/stderr и .stats/.afasta MMLigner, трансформированный PDB, .pse, изображения, исходники/метаданные и SHA256SUMS. Навигация и команды повторения — README.md.', 'SmallRU'),
        p('<link href="https://colab.research.google.com/github/sokrypton/ColabFold/blob/main/ESMFold.ipynb" color="#008AA5">Colab ESMFold</link> · '
          '<link href="https://colab.research.google.com/github/sokrypton/ColabFold/blob/main/RoseTTAFold2.ipynb" color="#008AA5">Colab RoseTTAFold2</link> · '
          '<link href="https://lcb.infotech.monash.edu.au/mmligner/" color="#008AA5">MMLigner</link> · '
          '<link href="https://doi.org/10.1093/bioinformatics/btw757" color="#008AA5">Collier et al., 2017</link>', 'SmallRU')])
    def footer(canvas, doc):
        canvas.setStrokeColor(colors.HexColor('#CDD7E1'))
        canvas.line(50, 37, A4[0]-50, 37)
        canvas.setFont('Body', 8)
        canvas.setFillColor(INK)
        canvas.drawString(50, 24, 'Белов Д. В. · Задание 5 · 06.12.2026')
        canvas.drawRightString(A4[0]-50, 24, str(doc.page))
    report = ROOT/'Task5_Belov_report.pdf'
    doc = SimpleDocTemplate(str(report), pagesize=A4, rightMargin=50, leftMargin=50,
                            topMargin=40, bottomMargin=48,
                            title='Задание 5 — Белов Данил Валерьевич', author='Белов Данил Валерьевич')
    doc.build(story, onFirstPage=footer, onLaterPages=footer)
    print(report)


if __name__ == '__main__':
    main()
