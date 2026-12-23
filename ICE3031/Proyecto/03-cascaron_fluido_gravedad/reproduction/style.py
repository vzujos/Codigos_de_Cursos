"""Shared plot style. Use a locally installed Helvetica Neue when available."""

import matplotlib.pyplot as plt


def set_plot_style():
    plt.rcParams.update({
        "pdf.fonttype": 42, 
        "axes.edgecolor": "#77838a", 
        "axes.labelcolor": "#263039",
        "xtick.color": "#48525b",
        "ytick.color": "#48525b",
        "text.color": "#263039",
        #"axes.grid": False,
        "axes.labelsize": 9,
        "axes.titlesize": 10,
        "xtick.labelsize": 8,
        "ytick.labelsize": 8,
        "legend.fontsize": 8
        })
