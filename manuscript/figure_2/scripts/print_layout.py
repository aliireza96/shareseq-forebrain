"""Place editable Matplotlib panels at final size, in millimetres from the top left."""
from pathlib import Path

import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.transforms import Bbox

MM = 25.4
PAGE_WIDTH = 183


def print_style():
    mpl.rcParams.update({
        "font.family": "Arial", "font.size": 6.5, "axes.labelsize": 6.5,
        "axes.titlesize": 7, "xtick.labelsize": 6, "ytick.labelsize": 6,
        "axes.linewidth": .65, "pdf.fonttype": 42, "svg.fonttype": "none",
        "legend.fontsize": 6.5, "axes.unicode_minus": True,
    })


class Panel:
    def __init__(self, figure, x, y, width, height):
        self.figure = figure
        self.page_height = figure.get_figheight() * MM
        self.x, self.y = x, y
        self.width, self.height = width, height

    def point(self, x, y):
        return ((self.x + x) / PAGE_WIDTH, 1 - (self.y + y) / self.page_height)

    def axes(self, x, y, width, height, **kwargs):
        left, bottom = self.point(x, y + height)
        return self.figure.add_axes(
            [left, bottom, width / PAGE_WIDTH, height / self.page_height], **kwargs
        )

    def text(self, x, y, label, **kwargs):
        return self.figure.text(*self.point(x, y), label, **kwargs)

    def legend(self, x, y, **kwargs):
        return self.figure.legend(bbox_to_anchor=self.point(x, y), loc="center",
                                  frameon=False, borderaxespad=0, **kwargs)


def render(folder, name, height, panels, extensions, panels_only=False):
    """Draw each panel once. Export its visible artists and then the full page."""
    (Path(folder) / "panels").mkdir(exist_ok=True, parents=True)
    print_style()
    fig = plt.figure(figsize=(PAGE_WIDTH / MM, height / MM))
    groups = []
    for letter, filename, rect, draw in panels:
        before = set(fig.get_children())
        panel = Panel(fig, *rect)
        draw(panel)
        panel.text(0, 0, letter, ha="left", va="top", weight="bold",
                   fontsize=9, color="#191919")
        groups.append((filename, panel, set(fig.get_children()) - before))
    if not panels_only:
        for ext in extensions:
            fig.savefig(folder / f"{name}.{ext}", dpi=300, facecolor="white")
    for filename, box, selected in groups:
        for _, _, artists in groups:
            for artist in artists:
                artist.set_visible(artist in selected)
        crop = Bbox.from_bounds(box.x / MM, (height - box.y - box.height) / MM,
                                box.width / MM, box.height / MM)
        for ext in ("pdf", "svg"):
            fig.savefig(Path(folder) / "panels" / f"{filename}.{ext}",
                        bbox_inches=crop, pad_inches=0, facecolor="white")
    plt.close(fig)
