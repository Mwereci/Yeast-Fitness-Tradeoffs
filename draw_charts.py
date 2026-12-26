"""Generate the report figures from the saved computation results."""
from pathlib import Path

import numpy as np
import pandas as pd
from PIL import Image, ImageDraw, ImageFont


ROOT = Path(__file__).parent
RESULTS = ROOT / 'results_python'
BLUE, RED, BLACK, GRAY = '#205D81', '#AE493D', '#182125', '#66747E'


def font(size, bold=False):
    for name in (('timesbd.ttf' if bold else 'times.ttf'), ('DejaVuSerif-Bold.ttf' if bold else 'DejaVuSerif.ttf')):
        try:
            return ImageFont.truetype(name,size)
        except OSError:
            continue
    return ImageFont.load_default(size=size)


def label(draw, xy, text, size=34, color=BLACK, anchor='la', bold=False):
    draw.text(xy, text, fill=color, font=font(size, bold), anchor=anchor)


def gradient(value):
    target = (32, 93, 129) if value >= 0 else (174, 73, 61)
    return tuple(round(255 + abs(value) * (c - 255)) for c in target)


