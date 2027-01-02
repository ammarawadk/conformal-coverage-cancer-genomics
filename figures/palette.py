"""Shared visual system for every figure in the manuscript.

One palette, bound to entities once and reused in every figure, so a colour never
means two things across the deck. Models are carried by marker shape, never colour.
Blue against orange is the safest opposition under deuteranopia; teal separates from both.
"""
import matplotlib as mpl
import matplotlib.pyplot as plt

# --- regimes: the semantic axis is valid (blue) against leaked (orange) -------------
REGIME = {
    "A":  dict(color="#A8461A", marker="s", label="as released"),
    "Am": dict(color="#D98C4A", marker="^", label="leaked, size-matched"),
    "D":  dict(color="#8A7A6D", marker="D", label="leaked, duplication"),
    "B":  dict(color="#1F6FB4", marker="o", label="corrected"),
    "C":  dict(color="#2E7D6F", marker="P", label="real, class-balanced"),
}
# --- tasks: ordinal by base-model discrimination, one hue, dark = hardest -----------
TASK = {
    "stage": dict(color="#0D3B66", label="Pathologic stage",  auc="0.53-0.65"),
    "tp53":  dict(color="#2E79B5", label="TP53 status",       auc="0.62-0.94"),
    "tnorm": dict(color="#8FC0E3", label="Tumour vs normal",  auc="0.999-1.000"),
}
MODEL = {"LR": "o", "RF": "s", "XGB": "^"}        # shape only

INK, META, GRID, RULE = "#2B2B2B", "#5E5E5E", "#E8E8E8", "#4A4A4A"
FOCAL, ALARM = "#1F6FB4", "#A8461A"

def style(sizes=(9, 8, 7)):
    """Journal defaults: open frame, outward ticks, embeddable fonts, no tight bbox."""
    base, mid, small = sizes
    mpl.rc_file_defaults()
    mpl.rcParams.update({
        "font.size": base, "axes.labelsize": base, "axes.titlesize": base,
        "legend.fontsize": mid, "xtick.labelsize": small, "ytick.labelsize": small,
        "axes.spines.top": False, "axes.spines.right": False,
        "axes.edgecolor": INK, "axes.labelcolor": INK, "text.color": INK,
        "xtick.color": INK, "ytick.color": INK,
        "xtick.direction": "out", "ytick.direction": "out",
        "legend.frameon": False, "axes.titlelocation": "left",
        "savefig.bbox": None, "pdf.fonttype": 42, "ps.fonttype": 42,
        "figure.dpi": 300, "savefig.dpi": 300,
    })

def panel(px, letter=None):
    """A figure sized to fill its grid slot exactly, with the panel letter stamped."""
    w, h = px
    fig = plt.figure(figsize=(w / 300 + 1 / 600, h / 300 + 1 / 600), dpi=300)
    if letter:
        fig.text(10.0 / w, 1.0 - 30.0 / h, letter, fontsize=10, fontweight="bold",
                 ha="left", va="top", color="black")
    return fig

def finish(fig, path, px):
    from PIL import Image
    fig.savefig(path, dpi=300, transparent=False)
    plt.close(fig)
    got = Image.open(path).size
    assert got == tuple(px), (path, got, px)
    return path

def tile(panels, layout, row_px, out, width_px=2161, gutter=47):
    """Tile rendered panels onto a white canvas on a 12-column grid."""
    from PIL import Image
    H = sum(row_px) + gutter * (len(row_px) - 1)
    canvas = Image.new("RGB", (width_px, H), "white")
    colw = (width_px - gutter * 11) / 12.0
    for letter, (row, col, span) in layout.items():
        x = int(round(col * (colw + gutter)))
        y = sum(row_px[:row]) + gutter * row
        canvas.paste(Image.open(panels[letter]), (x, y))
    canvas.save(out, dpi=(300, 300))
    return out, canvas.size

def slot_px(layout, row_px, width_px=2161, gutter=47):
    """Pixel size of every slot in the layout."""
    colw = (width_px - gutter * 11) / 12.0
    return {L: (int(round(span * colw + (span - 1) * gutter)), row_px[row])
            for L, (row, col, span) in layout.items()}
