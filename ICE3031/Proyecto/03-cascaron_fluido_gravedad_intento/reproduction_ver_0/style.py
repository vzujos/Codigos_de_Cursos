"""Shared plot style. Use a locally installed Helvetica Neue when available."""
import os
from pathlib import Path

import matplotlib.pyplot as plt
from matplotlib import font_manager as fm


def set_plot_style():
    candidates=(
        Path(os.environ.get("CASCARONES_FONT","/nonexistent-font")),
        Path("/mnt/c/Windows/Fonts/HelveticaNeueMedium.otf"),
        Path("C:/Windows/Fonts/HelveticaNeueMedium.otf"),
    )
    font=next((path for path in candidates if path.is_file()),None)
    if font:
        fm.fontManager.addfont(str(font))
        family=fm.FontProperties(fname=font).get_name()
    else:
        family="DejaVu Sans"
    plt.rcParams.update({"font.family":family,"mathtext.fontset":"custom","mathtext.rm":family,
                         "mathtext.it":family,"mathtext.bf":family,"mathtext.sf":family,
                         "pdf.fonttype":42,"axes.edgecolor":"#77838a","axes.labelcolor":"#263039",
                         "xtick.color":"#48525b","ytick.color":"#48525b","text.color":"#263039",
                         "axes.grid":False,"axes.labelsize":9,"axes.titlesize":10,
                         "xtick.labelsize":8,"ytick.labelsize":8,"legend.fontsize":8})
