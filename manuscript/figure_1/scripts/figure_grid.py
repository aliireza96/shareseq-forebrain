"""Page coordinates in millimetres, measured from the top left."""
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
WIDTH = 183
MARGIN = 2
GUTTER = 4
ROWS = {
    "Figure_1": [(45, [("1A", 120), ("1B", 55)]),
                 (85, [("1C", 85), ("1D", 90)])],
    "Figure_S1": [(46, [("S1A", 68), ("S1B", 46), ("S1C", 57)]),
                  (58, [("S1D", 179)]), (43, [("S1E", 179)])],
}


def grid(name):
    slots = []
    y = MARGIN
    for height, row in ROWS[name]:
        x = MARGIN
        for panel, width in row:
            slots.append((panel, x, y, width, height))
            x += width + GUTTER
        assert x - GUTTER == WIDTH - MARGIN
        y += height + GUTTER
    return y - GUTTER + MARGIN, slots


def size_inches(panel):
    for name in ROWS:
        for key, _, _, w, h in grid(name)[1]:
            if key == panel:
                return (w / 25.4, h / 25.4)
    raise KeyError(panel)
