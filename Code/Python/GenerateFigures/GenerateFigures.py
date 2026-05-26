#-----------------------------------------------------------------------------------------#
#------------------------------ Plotting Script Phys. Rev. E -----------------------------#
#-----------------------------------------------------------------------------------------#

#------------------------------------- Load Packages -------------------------------------#
import numpy as np
from numpy import linalg as LA
import matplotlib.pyplot as plt
from matplotlib import cm, colors
from matplotlib.patches import FancyArrowPatch
import matplotlib.image as mpimg
import colorcet as cc
from pathlib import Path

#------------------------------------ Local Functions ------------------------------------#
def plot_sketch():
    arrowcolor = 'black'
    fontsize = 10
    lw1 = 1
    lw2 = 0.75

    # Use LaTeX-style fonts
    plt.rcParams.update({
        'font.family': 'serif',
        'font.size': fontsize,
        'text.usetex': False,
        'mathtext.fontset': 'cm',
    })

    fig = plt.figure(figsize=(7.1, 2.9))
    
    # Define grid: 3 rows x 3 columns
    gs = fig.add_gridspec(3, 3, width_ratios=[4, 1, 4], height_ratios=[1, 1, 1],
                          hspace=0.35, wspace=0.15,
                          left=0.02, right=0.98, top=0.92, bottom=0.02)

    # Color definitions
    red_color = (0.8, 0.0, 0.0)
    yellow_color = (1.0, 0.8, 0.0)
    blue_color = (0.0, 0.5, 1.0)
    
    x_range = np.linspace(-np.pi, np.pi, 500)
    x_range_pos = np.linspace(0, np.pi, 250)
    x_range_neg = np.linspace(-np.pi, 0, 250)

    # Axis 1 (row 0, col 0) - Reflected wave
    ax1 = fig.add_subplot(gs[0, 0])
    ax1.set_xlim(-np.pi - 0.3, 4.2)
    ax1.set_ylim(-1.8, 2.2)
    ax1.axis('off')
    ax1.set_aspect('auto')
    ax1.annotate('', xy=(3.7, 0), xytext=(-np.pi, 0),
                 arrowprops=dict(arrowstyle='->', color=arrowcolor, lw=lw2))
    ax1.annotate('', xy=(0, 1.7), xytext=(0, -1),
                 arrowprops=dict(arrowstyle='->', color=arrowcolor, lw=lw2))
    ax1.plot(x_range_neg, np.sin(20*x_range_neg), color=red_color, linewidth=lw2)
    ax1.plot(x_range_pos, np.exp(-2*x_range_pos)*np.sin(20*x_range_pos), color=red_color, linewidth=lw2)
    ax1.plot(x_range_neg, np.ones_like(x_range_neg), color=red_color, linewidth=lw1)
    ax1.plot(x_range_pos, np.exp(-2*x_range_pos), color=red_color, linewidth=lw1)
    ax1.plot(x_range_neg, -np.ones_like(x_range_neg), color=red_color, linewidth=lw1)
    ax1.plot(x_range_pos, -np.exp(-2*x_range_pos), color=red_color, linewidth=lw1)
    ax1.fill_between(x_range_neg, -1, 1, color=red_color, alpha=0.2)
    ax1.fill_between(x_range_pos, -np.exp(-2*x_range_pos), np.exp(-2*x_range_pos), color=red_color, alpha=0.2)
    ax1.text(0.42, 1.05, 'reflected', transform=ax1.transAxes, ha='right', va='top', color=red_color, fontsize=fontsize)
    ax1.text(0.44, 1.05, 'wave', transform=ax1.transAxes, ha='left', va='top', color=red_color, fontsize=fontsize)
    ax1.text(0.95, 0.35, 'time', transform=ax1.transAxes, ha='right', va='top', color='black', fontsize=fontsize)

    # Axis 2 (row 1, col 0) - Flow on/off state
    ax2 = fig.add_subplot(gs[1, 0])
    ax2.set_xlim(-np.pi - 0.3, 4.2)
    ax2.set_ylim(-1.8, 2.2)
    ax2.axis('off')
    ax2.set_aspect('auto')
    ax2.annotate('', xy=(3.7, 0), xytext=(-np.pi, 0),
                 arrowprops=dict(arrowstyle='->', color=arrowcolor, lw=lw2))
    ax2.annotate('', xy=(0, 1.7), xytext=(0, -1),
                 arrowprops=dict(arrowstyle='->', color=arrowcolor, lw=lw2))
    ax2.plot(x_range_pos, np.ones_like(x_range_pos), color=yellow_color, linewidth=lw1)
    ax2.fill_between(x_range_pos, 0, 1, color=yellow_color, alpha=0.2)
    ax2.text(0.44, 1.05, 'flow', transform=ax2.transAxes, ha='left', va='top', color=yellow_color, fontsize=fontsize)
    ax2.text(0.32, 0.62, 'off state', transform=ax2.transAxes, ha='right', va='top', color='black', fontsize=fontsize)
    ax2.text(0.78, 0.62, 'on state', transform=ax2.transAxes, ha='right', va='top', color='black', fontsize=fontsize)
    ax2.text(0.95, 0.35, 'time', transform=ax2.transAxes, ha='right', va='top', color='black', fontsize=fontsize)

    # Axis 3 (row 2, col 0) - Incident wave
    ax3 = fig.add_subplot(gs[2, 0])
    ax3.set_xlim(-np.pi - 0.3, 4.2)
    ax3.set_ylim(-1.8, 2.2)
    ax3.axis('off')
    ax3.set_aspect('auto')
    ax3.annotate('', xy=(3.7, 0), xytext=(-np.pi, 0),
                 arrowprops=dict(arrowstyle='->', color=arrowcolor, lw=lw2))
    ax3.annotate('', xy=(0, 1.7), xytext=(0, -1),
                 arrowprops=dict(arrowstyle='->', color=arrowcolor, lw=lw2))
    ax3.plot(x_range, np.sin(20*x_range), color='black', linewidth=lw2)
    ax3.plot(x_range, np.ones_like(x_range), color='black', linewidth=lw1)
    ax3.plot(x_range, -np.ones_like(x_range), color='black', linewidth=lw1)
    ax3.fill_between(x_range, -1, 1, color='black', alpha=0.2)
    ax3.text(0.42, 1.08, 'incident', transform=ax3.transAxes, ha='right', va='top', color='black', fontsize=fontsize)
    ax3.text(0.44, 1.08, 'wave', transform=ax3.transAxes, ha='left', va='top', color='black', fontsize=fontsize)

    # Axis 4, 5, 6 (col 1) - Images
    ax4 = fig.add_subplot(gs[0, 1])
    ax4.axis('off')
    try:
        img = mpimg.imread(ROOT_PROJECT / 'Figures/Support/Receiver.png')
        ax4.imshow(img, aspect='equal')
    except FileNotFoundError:
        ax4.text(0.5, 0.5, '[Receiver]', ha='center', va='center', transform=ax4.transAxes, fontsize=6)

    ax5 = fig.add_subplot(gs[1, 1])
    ax5.axis('off')
    try:
        img = mpimg.imread(ROOT_PROJECT / 'Figures/Support/Transistor.png')
        ax5.imshow(img, aspect='equal')
    except FileNotFoundError:
        ax5.text(0.5, 0.5, '[Transistor]', ha='center', va='center', transform=ax5.transAxes, fontsize=6)

    ax6 = fig.add_subplot(gs[2, 1])
    ax6.axis('off')
    try:
        img = mpimg.imread(ROOT_PROJECT / 'Figures/Support/Loudspeaker.png')
        ax6.imshow(img, aspect='equal')
    except FileNotFoundError:
        ax6.text(0.5, 0.5, '[Loudspeaker]', ha='center', va='center', transform=ax6.transAxes, fontsize=6)

    # Axis 7 (row 0, col 2) - Transmitted wave
    ax7 = fig.add_subplot(gs[0, 2])
    ax7.set_xlim(-np.pi - 0.3, 4.2)
    ax7.set_ylim(-1.8, 2.2)
    ax7.axis('off')
    ax7.set_aspect('auto')
    ax7.annotate('', xy=(3.7, 0), xytext=(-np.pi, 0),
                 arrowprops=dict(arrowstyle='->', color=arrowcolor, lw=lw2))
    ax7.annotate('', xy=(0, 1.7), xytext=(0, -1),
                 arrowprops=dict(arrowstyle='->', color=arrowcolor, lw=lw2))
    sigmoid = 1 / (1 + np.exp(-8*(x_range - 0.5)))
    ax7.plot(x_range, sigmoid * np.sin(20*x_range), color=blue_color, linewidth=lw2)
    ax7.plot(x_range, sigmoid, color=blue_color, linewidth=lw1)
    ax7.plot(x_range, -sigmoid, color=blue_color, linewidth=lw1)
    ax7.fill_between(x_range, -sigmoid, sigmoid, color=blue_color, alpha=0.2)
    ax7.text(0.40, 1.05, 'transmitt.', transform=ax7.transAxes, ha='right', va='top', color=blue_color, fontsize=fontsize)
    ax7.text(0.42, 1.05, 'wave', transform=ax7.transAxes, ha='left', va='top', color=blue_color, fontsize=fontsize)

    # Axis 8 (row 1, col 2) - Cavity pressure
    ax8 = fig.add_subplot(gs[1, 2])
    ax8.set_xlim(-np.pi - 0.3, 4.2)
    ax8.set_ylim(-1.8, 2.2)
    ax8.axis('off')
    ax8.set_aspect('auto')
    ax8.annotate('', xy=(3.7, 0), xytext=(-np.pi, 0),
                 arrowprops=dict(arrowstyle='->', color=arrowcolor, lw=lw2))
    ax8.annotate('', xy=(0, 1.7), xytext=(0, -1),
                 arrowprops=dict(arrowstyle='->', color=arrowcolor, lw=lw2))
    ax8.plot(x_range, sigmoid * np.sin(20*x_range), color=yellow_color, linewidth=lw2)
    ax8.plot(x_range, sigmoid, color=yellow_color, linewidth=lw1)
    ax8.plot(x_range, -sigmoid, color=yellow_color, linewidth=lw1)
    ax8.fill_between(x_range, -sigmoid, sigmoid, color=yellow_color, alpha=0.2)
    ax8.text(0.40, 1.05, 'cavity', transform=ax8.transAxes, ha='right', va='top', color=yellow_color, fontsize=fontsize)
    ax8.text(0.42, 1.05, 'pressure', transform=ax8.transAxes, ha='left', va='top', color=yellow_color, fontsize=fontsize)

    return fig


def plot_scattering(f_vec, R_noflow_thy, T_noflow_thy, R_noflow_exp, T_noflow_exp,
                    R_low_s_thy, T_low_s_thy, R_high_s_thy, T_high_s_thy,
                    R_low_s_exp, T_low_s_exp, R_high_s_exp, T_high_s_exp,
                    R_low_fl_thy, T_low_fl_thy, R_high_fl_thy, T_high_fl_thy,
                    R_low_fl_exp, T_low_fl_exp, R_high_fl_exp, T_high_fl_exp,
                    R_noflow_thy_i, T_noflow_thy_i, R_noflow_exp_i, T_noflow_exp_i,
                    R_low_s_thy_i, T_low_s_thy_i, R_high_s_thy_i, T_high_s_thy_i,
                    R_low_s_exp_i, T_low_s_exp_i, R_high_s_exp_i, T_high_s_exp_i,
                    R_low_fl_thy_i, T_low_fl_thy_i, R_high_fl_thy_i, T_high_fl_thy_i,
                    R_low_fl_exp_i, T_low_fl_exp_i, R_high_fl_exp_i, T_high_fl_exp_i):
    
    # Use LaTeX-style fonts
    plt.rcParams.update({
        'font.family': 'serif',
        'font.size': 10,
        'text.usetex': False,
        'mathtext.fontset': 'cm',
    })
    
    # Define common plot parameters
    low_colors = ((0.5, 0.0, 0.0), (0.0, 0.0, 0.8))
    high_colors = ((0.8, 0.0, 0.0), (0.0, 0.5, 1.0))
    linewidths = (1, 2)
    linestyles = ('dotted', 'solid')
    markers = ('o', 's')
    markersizes = (3, 4)
    strokewidths = (0.5, 0.5)
    strokecolors = ('black', 'black')

    fig = plt.figure(figsize=(7.1, 5.8))
    
    # Create grid for main plots (2 rows x 3 cols) plus insets
    gs_main = fig.add_gridspec(2, 3, hspace=0.52, wspace=0.08, 
                               left=0.07, right=0.99, top=0.87, bottom=0.07)
    
    axes = []
    for i in range(2):
        row_axes = []
        for j in range(3):
            ax = fig.add_subplot(gs_main[i, j])
            row_axes.append(ax)
        axes.append(row_axes)
    
    ax1, ax2, ax3 = axes[0]
    ax4, ax5, ax6 = axes[1]
    
    # Common axis settings
    xlim = (f_vec[0] + 5, f_vec[-1] - 5)
    ylim = (0.0, 2.0)
    
    for ax in [ax1, ax2, ax3, ax4, ax5, ax6]:
        ax.set_xlim(xlim)
        ax.set_ylim(ylim)
        ax.set_yticks([0.0, 0.5, 1.0, 1.5, 2.0])
        ax.set_yticklabels(['0', ' ', '1', ' ', '2'])
        ax.tick_params(axis='both', which='major', length=0)
        ax.grid(True, which='major', alpha=0.3)
        ax.minorticks_on()
        ax.grid(True, which='minor', alpha=0.15)
        ax.set_box_aspect(1)
    
    # Set labels
    ax1.set_ylabel('transmission, reflection (−)')
    ax4.set_ylabel('transmission, reflection (−)')
    ax5.set_xlabel(r'incident frequency, $f$ (Hz)')
    
    # Hide redundant labels
    for ax in [ax2, ax3, ax5, ax6]:
        ax.set_yticklabels([])
    for ax in [ax1, ax2, ax3]:
        ax.set_xticklabels([])

    # First subplot (No Flow)
    ax1.fill_between(f_vec, 0, 1, color='black', alpha=0.4, zorder=1)
    ax1.scatter(f_vec, R_noflow_exp, marker=markers[0], s=markersizes[0]**2,
                color=high_colors[0], edgecolors=strokecolors[0], linewidths=strokewidths[0], zorder=3)
    ax1.scatter(f_vec[::2], T_noflow_exp[::2], marker=markers[1], s=markersizes[1]**2,
                color=high_colors[1], edgecolors=strokecolors[1], linewidths=strokewidths[1], zorder=3)
    ax1.plot(f_vec, R_noflow_thy, color=high_colors[0], linewidth=linewidths[0], linestyle=linestyles[0], zorder=2)
    ax1.plot(f_vec, T_noflow_thy, color=high_colors[1], linewidth=linewidths[1], linestyle=linestyles[1], zorder=2)

    # Second subplot (Low/High Amplitude)
    ax2.fill_between(f_vec, 0, 1, color='black', alpha=0.4, zorder=1)
    idx_low = list(range(0, 20)) + list(range(21, 38, 2)) + list(range(38, 61))
    idx_high = list(range(0, 18)) + list(range(19, 40, 2)) + list(range(40, 61))
    ax2.scatter(f_vec, R_low_s_exp, marker=markers[0], s=markersizes[0]**2,
                color=low_colors[0], edgecolors=strokecolors[0], linewidths=strokewidths[0], zorder=3)
    ax2.scatter(f_vec, R_high_s_exp, marker=markers[0], s=markersizes[0]**2,
                color=high_colors[0], edgecolors=strokecolors[0], linewidths=strokewidths[0], zorder=3)
    ax2.scatter(f_vec[idx_low], T_low_s_exp[idx_low], marker=markers[1], s=markersizes[1]**2,
                color=low_colors[1], edgecolors=strokecolors[1], linewidths=strokewidths[1], zorder=3)
    ax2.scatter(f_vec[idx_high], T_high_s_exp[idx_high], marker=markers[1], s=markersizes[1]**2,
                color=high_colors[1], edgecolors=strokecolors[1], linewidths=strokewidths[1], zorder=3)
    ax2.plot(f_vec, R_low_s_thy, color=low_colors[0], linewidth=linewidths[0], linestyle=linestyles[0], zorder=2)
    ax2.plot(f_vec, R_high_s_thy, color=high_colors[0], linewidth=linewidths[0], linestyle=linestyles[0], zorder=2)
    ax2.plot(f_vec, T_low_s_thy, color=low_colors[1], linewidth=linewidths[1], linestyle=linestyles[1], zorder=2)
    ax2.plot(f_vec, T_high_s_thy, color=high_colors[1], linewidth=linewidths[1], linestyle=linestyles[1], zorder=2)

    # Third subplot (Low/High Flow)
    ax3.fill_between(f_vec, 0, 1, color='black', alpha=0.4, zorder=1)
    idx_low_fl = list(range(0, 16)) + list(range(17, 38, 2)) + list(range(38, 61))
    idx_high_fl = list(range(0, 20)) + list(range(21, 42, 2)) + list(range(42, 61))
    ax3.scatter(f_vec, R_low_fl_exp, marker=markers[0], s=markersizes[0]**2,
                color=low_colors[0], edgecolors=strokecolors[0], linewidths=strokewidths[0], zorder=3)
    ax3.scatter(f_vec, R_high_fl_exp, marker=markers[0], s=markersizes[0]**2,
                color=high_colors[0], edgecolors=strokecolors[0], linewidths=strokewidths[0], zorder=3)
    ax3.scatter(f_vec[idx_low_fl], T_low_fl_exp[idx_low_fl], marker=markers[1], s=markersizes[1]**2,
                color=low_colors[1], edgecolors=strokecolors[1], linewidths=strokewidths[1], zorder=3)
    ax3.scatter(f_vec[idx_high_fl], T_high_fl_exp[idx_high_fl], marker=markers[1], s=markersizes[1]**2,
                color=high_colors[1], edgecolors=strokecolors[1], linewidths=strokewidths[1], zorder=3)
    ax3.plot(f_vec, R_low_fl_thy, color=low_colors[0], linewidth=linewidths[0], linestyle=linestyles[0], zorder=2)
    ax3.plot(f_vec, R_high_fl_thy, color=high_colors[0], linewidth=linewidths[0], linestyle=linestyles[0], zorder=2)
    ax3.plot(f_vec, T_low_fl_thy, color=low_colors[1], linewidth=linewidths[1], linestyle=linestyles[1], zorder=2)
    ax3.plot(f_vec, T_high_fl_thy, color=high_colors[1], linewidth=linewidths[1], linestyle=linestyles[1], zorder=2)

    # Fourth subplot (No Flow inverse)
    ax4.fill_between(f_vec, 0, 1, color='black', alpha=0.4, zorder=1)
    ax4.scatter(f_vec, R_noflow_exp_i, marker=markers[0], s=markersizes[0]**2,
                color=high_colors[0], edgecolors=strokecolors[0], linewidths=strokewidths[0], zorder=3)
    ax4.scatter(f_vec[::2], T_noflow_exp_i[::2], marker=markers[1], s=markersizes[1]**2,
                color=high_colors[1], edgecolors=strokecolors[1], linewidths=strokewidths[1], zorder=3)
    ax4.plot(f_vec, R_noflow_thy_i, color=high_colors[0], linewidth=linewidths[0], linestyle=linestyles[0], zorder=2)
    ax4.plot(f_vec, T_noflow_thy_i, color=high_colors[1], linewidth=linewidths[1], linestyle=linestyles[1], zorder=2)

    # Fifth subplot (Low/High Amplitude inverse)
    ax5.fill_between(f_vec, 0, 1, color='black', alpha=0.4, zorder=1)
    ax5.scatter(f_vec, R_low_s_exp_i, marker=markers[0], s=markersizes[0]**2,
                color=low_colors[0], edgecolors=strokecolors[0], linewidths=strokewidths[0], zorder=3)
    ax5.scatter(f_vec, R_high_s_exp_i, marker=markers[0], s=markersizes[0]**2,
                color=high_colors[0], edgecolors=strokecolors[0], linewidths=strokewidths[0], zorder=3)
    ax5.scatter(f_vec, T_low_s_exp_i, marker=markers[1], s=markersizes[1]**2,
                color=low_colors[1], edgecolors=strokecolors[1], linewidths=strokewidths[1], zorder=3)
    ax5.scatter(f_vec, T_high_s_exp_i, marker=markers[1], s=markersizes[1]**2,
                color=high_colors[1], edgecolors=strokecolors[1], linewidths=strokewidths[1], zorder=3)
    ax5.plot(f_vec, R_low_s_thy_i, color=low_colors[0], linewidth=linewidths[0], linestyle=linestyles[0], zorder=2)
    ax5.plot(f_vec, R_high_s_thy_i, color=high_colors[0], linewidth=linewidths[0], linestyle=linestyles[0], zorder=2)
    ax5.plot(f_vec, T_low_s_thy_i, color=low_colors[1], linewidth=linewidths[1], linestyle=linestyles[1], zorder=2)
    ax5.plot(f_vec, T_high_s_thy_i, color=high_colors[1], linewidth=linewidths[1], linestyle=linestyles[1], zorder=2)

    # Sixth subplot (Low/High Flow inverse)
    ax6.fill_between(f_vec, 0, 1, color='black', alpha=0.4, zorder=1)
    ax6.scatter(f_vec, R_low_fl_exp_i, marker=markers[0], s=markersizes[0]**2,
                color=low_colors[0], edgecolors=strokecolors[0], linewidths=strokewidths[0], zorder=3)
    ax6.scatter(f_vec, R_high_fl_exp_i, marker=markers[0], s=markersizes[0]**2,
                color=high_colors[0], edgecolors=strokecolors[0], linewidths=strokewidths[0], zorder=3)
    ax6.scatter(f_vec, T_low_fl_exp_i, marker=markers[1], s=markersizes[1]**2,
                color=low_colors[1], edgecolors=strokecolors[1], linewidths=strokewidths[1], zorder=3)
    ax6.scatter(f_vec, T_high_fl_exp_i, marker=markers[1], s=markersizes[1]**2,
                color=high_colors[1], edgecolors=strokecolors[1], linewidths=strokewidths[1], zorder=3)
    ax6.plot(f_vec, R_low_fl_thy_i, color=low_colors[0], linewidth=linewidths[0], linestyle=linestyles[0], zorder=2)
    ax6.plot(f_vec, R_high_fl_thy_i, color=high_colors[0], linewidth=linewidths[0], linestyle=linestyles[0], zorder=2)
    ax6.plot(f_vec, T_low_fl_thy_i, color=low_colors[1], linewidth=linewidths[1], linestyle=linestyles[1], zorder=2)
    ax6.plot(f_vec, T_high_fl_thy_i, color=high_colors[1], linewidth=linewidths[1], linestyle=linestyles[1], zorder=2)

    # Panel labels
    for ax, label in zip([ax1, ax2, ax3, ax4, ax5, ax6], ['(a)', '(b)', '(c)', '(d)', '(e)', '(f)']):
        ax.text(0.02, 0.98, label, transform=ax.transAxes, ha='left', va='top', fontsize=10)

    # Legend on ax1
    legend_elements = [
        plt.Line2D([0], [0], color=high_colors[1], linewidth=linewidths[1], linestyle=linestyles[1], label='transmission theory'),
        plt.Line2D([0], [0], marker=markers[1], color='w', markerfacecolor=high_colors[1], 
                   markersize=markersizes[1], markeredgecolor=strokecolors[1], markeredgewidth=strokewidths[1], label='transmission exp.'),
        plt.Line2D([0], [0], color=high_colors[0], linewidth=linewidths[0], linestyle=linestyles[0], label='reflection theory'),
        plt.Line2D([0], [0], marker=markers[0], color='w', markerfacecolor=high_colors[0],
                   markersize=markersizes[0], markeredgecolor=strokecolors[0], markeredgewidth=strokewidths[0], label='reflection exp.'),
    ]
    ax1.legend(handles=legend_elements, loc='upper right', fontsize=7, framealpha=1.0, edgecolor='black')

    # Excitation amplitude arrow on ax2
    ax2.annotate('', xy=(1135, 0.65), xytext=(1135, 1.5),
                 arrowprops=dict(arrowstyle='->', color='black', lw=1))
    ax2.text(1137, 1.5, r'$||s_p^{+}\rangle|$', ha='left', va='top', fontsize=10)

    # Synchronization region on ax3
    idx_max_R = np.argmax(R_high_fl_exp)
    idx_max_T = np.argmax(T_high_fl_exp) + 1
    max_R = np.max(R_high_fl_exp)
    ax3.plot([f_vec[idx_max_R], f_vec[idx_max_R]], [max_R, 1.1*max_R], 'k--', linewidth=0.5)
    ax3.plot([f_vec[idx_max_T], f_vec[idx_max_T]], [np.max(T_high_fl_exp), 1.1*max_R], 'k--', linewidth=0.5)
    ax3.annotate('', xy=(f_vec[idx_max_R], 1.05*max_R), xytext=(f_vec[idx_max_T], 1.05*max_R),
                 arrowprops=dict(arrowstyle='<->', color='black', lw=1))
    ax3.text((f_vec[idx_max_R] + f_vec[idx_max_T])/2, 1.08*max_R, 'synchronization', 
             ha='center', va='bottom', fontsize=9)

    # Flowrate arrow on ax3
    ax3.annotate('', xy=(1126, 1.2), xytext=(1132.5, 1.2),
                 arrowprops=dict(arrowstyle='->', color='black', lw=1))
    ax3.text(1133, 1.2, 'flow rate', ha='left', va='center', fontsize=9)

    # Add insets (images) above each column - preserve aspect ratio
    inset_files = [
        [ROOT_PROJECT / 'Figures/Support/Inset_1_1.png', ROOT_PROJECT / 'Figures/Support/Inset_1_2.png', ROOT_PROJECT / 'Figures/Support/Inset_1_3.png'],
        [ROOT_PROJECT / 'Figures/Support/Inset_2_1.png', ROOT_PROJECT / 'Figures/Support/Inset_2_2.png', ROOT_PROJECT / 'Figures/Support/Inset_2_3.png']
    ]
    
    for row_idx, (row_axes, row_files) in enumerate(zip([[ax1, ax2, ax3], [ax4, ax5, ax6]], inset_files)):
        for ax, img_file in zip(row_axes, row_files):
            pos = ax.get_position()
            inset_width = pos.width
            inset_height = inset_width * (45 / 79.95)  # Maintain aspect ratio from Julia
            inset_ax = fig.add_axes([pos.x0, pos.y1 + 0.005, inset_width, inset_height])
            inset_ax.axis('off')
            try:
                img = mpimg.imread(img_file)
                inset_ax.imshow(img, aspect='equal')
                inset_ax.set_xlim(0, img.shape[1])
                inset_ax.set_ylim(img.shape[0], 0)
            except FileNotFoundError:
                inset_ax.text(0.5, 0.5, f'[Image]', ha='center', va='center', transform=inset_ax.transAxes, fontsize=6)

    return fig


def plot_scattering_amplitude_sweep(f_vec, s_smap_exp, T_smap_exp, R_smap_exp,
                                    s_smap_exp_i, T_smap_exp_i, R_smap_exp_i):
    # Data extraction
    f = np.outer(f_vec[10:51], np.ones(65))
    s = s_smap_exp[10:51, 0:65]
    T = T_smap_exp[10:51, 0:65]
    R = R_smap_exp[10:51, 0:65]
    f_i = np.outer(f_vec[10:51], np.ones(53))
    s_i = s_smap_exp_i[10:51, 0:53]
    T_i = T_smap_exp_i[10:51, 0:53]
    R_i = R_smap_exp_i[10:51, 0:53]

    x_min, x_max = np.min(f), np.max(f)
    y_min, y_max = np.max(s[:, 0]), np.min(s[:, -1])
    z_min, z_max = -1, 2

    fontsize = 10

    plt.rcParams.update({
        'font.family': 'serif',
        'font.size': fontsize,
        'text.usetex': False,
        'mathtext.fontset': 'cm',
    })

    cmap_blue = cc.cm.linear_blue_5_95_c73
    cmap_red = cc.cm.linear_ternary_red_0_50_c52

    fig = plt.figure(figsize=(7.1, 5.7))
    
    # Create 2x2 grid of 3D axes with space for colorbars
    gs = fig.add_gridspec(2, 5, width_ratios=[1, 0.06, 0.25, 1, 0.06], 
                          height_ratios=[1, 1], hspace=0.15, wspace=0.08,
                          left=0.025, right=0.925, top=0.95, bottom=0.07)

    def setup_3d_axis(ax, zlabel, y_min_local, y_max_local):
        ax.set_xlabel(r'frequency, $f$ (Hz)', fontsize=fontsize, labelpad=2)
        ax.set_ylabel(r'incident amplitude,' + '\n' + r'$||s_p^{+}\rangle|$ (Pa)', fontsize=fontsize, labelpad=2)
        ax.set_zlabel(zlabel, fontsize=fontsize, labelpad=-6)
        ax.set_xlim(x_min, x_max)
        ax.set_ylim(y_min_local, y_max_local)
        ax.set_zlim(z_min, z_max)
        ax.set_zticks([-1, 0, 1, 2])
        ax.set_zticklabels(['', '0', '1', '2'])
        ax.view_init(elev=31, azim=-130)
        ax.tick_params(axis='both', which='major', labelsize=fontsize, pad=0)
        ax.xaxis.pane.fill = False
        ax.yaxis.pane.fill = False
        ax.zaxis.pane.fill = False

    # Top-left: Transmission
    ax_tl = fig.add_subplot(gs[0, 0], projection='3d')
    setup_3d_axis(ax_tl, r'transmission, $T$ (−)', y_min, y_max)
    ax_tl.plot_surface(f, s, T, cmap=cmap_blue, vmin=0, vmax=z_max, 
                       linewidth=0, antialiased=True, shade=False)
    for idx in [14, 34, 54]:
        ax_tl.plot(f[:, idx], s[:, idx], T[:, idx], color='white', linewidth=1, zorder=10)
    ax_tl.contourf(f, s, T, levels=np.arange(0, z_max + 0.5, 0.5), cmap=cmap_blue, 
                   offset=z_min, zdir='z', vmin=0, vmax=z_max)
    ax_tl.contour(f, s, T, levels=np.arange(0, z_max + 0.5, 0.5), colors='white', 
                  linewidths=1, offset=z_min, zdir='z')
    ax_tl.text2D(0.05, 0.95, '(a)', transform=ax_tl.transAxes, fontsize=fontsize)

    # Bottom-left: Transmission inverse
    ax_bl = fig.add_subplot(gs[1, 0], projection='3d')
    y_min_i, y_max_i = np.max(s_i[:, 0]), np.min(s_i[:, -1])
    setup_3d_axis(ax_bl, r'transmission, $T$ (−)', y_min_i, y_max_i)
    ax_bl.plot_surface(f_i, s_i, T_i, cmap=cmap_blue, vmin=0, vmax=z_max,
                       linewidth=0, antialiased=True, shade=False)
    for idx in [9, 24, 39]:
        ax_bl.plot(f_i[:, idx], s_i[:, idx], T_i[:, idx], color='white', linewidth=1, zorder=10)
    ax_bl.contourf(f_i, s_i, T_i, levels=np.arange(0, z_max + 0.5, 0.5), cmap=cmap_blue,
                   offset=z_min, zdir='z', vmin=0, vmax=z_max)
    ax_bl.contour(f_i, s_i, T_i, levels=np.arange(0, z_max + 0.5, 0.5), colors='white',
                  linewidths=1, offset=z_min, zdir='z')
    ax_bl.text2D(0.05, 0.95, '(c)', transform=ax_bl.transAxes, fontsize=fontsize)

    # Colorbar for left column
    cax_l = fig.add_subplot(gs[:, 1])
    cbar_l = fig.colorbar(cm.ScalarMappable(norm=colors.Normalize(0, z_max), cmap=cmap_blue),
                          cax=cax_l, orientation='vertical')
    cbar_l.set_label(r'transmission, $T$ (−)', fontsize=fontsize)
    cbar_l.set_ticks(np.arange(0, z_max + 0.5, 0.5))

    # Top-right: Reflection
    ax_tr = fig.add_subplot(gs[0, 3], projection='3d')
    setup_3d_axis(ax_tr, r'reflection, $R$ (−)', y_min, y_max)
    ax_tr.plot_surface(f, s, R, cmap=cmap_red, vmin=0, vmax=z_max,
                       linewidth=0, antialiased=True, shade=False)
    for idx in [14, 34, 54]:
        ax_tr.plot(f[:, idx], s[:, idx], R[:, idx], color='white', linewidth=1, zorder=10)
    ax_tr.contourf(f, s, R, levels=np.arange(0, z_max + 0.5, 0.5), cmap=cmap_red,
                   offset=z_min, zdir='z', vmin=0, vmax=z_max)
    ax_tr.contour(f, s, R, levels=np.arange(0, z_max + 0.5, 0.5), colors='white',
                  linewidths=1, offset=z_min, zdir='z')
    ax_tr.text2D(0.05, 0.95, '(b)', transform=ax_tr.transAxes, fontsize=fontsize)

    # Bottom-right: Reflection inverse
    ax_br = fig.add_subplot(gs[1, 3], projection='3d')
    setup_3d_axis(ax_br, r'reflection, $R$ (−)', y_min_i, y_max_i)
    ax_br.plot_surface(f_i, s_i, R_i, cmap=cmap_red, vmin=0, vmax=z_max,
                       linewidth=0, antialiased=True, shade=False)
    for idx in [9, 24, 39]:
        ax_br.plot(f_i[:, idx], s_i[:, idx], R_i[:, idx], color='white', linewidth=1, zorder=10)
    ax_br.contourf(f_i, s_i, R_i, levels=np.arange(0, z_max + 0.5, 0.5), cmap=cmap_red,
                   offset=z_min, zdir='z', vmin=0, vmax=z_max)
    ax_br.contour(f_i, s_i, R_i, levels=np.arange(0, z_max + 0.5, 0.5), colors='white',
                  linewidths=1, offset=z_min, zdir='z')
    ax_br.text2D(0.05, 0.95, '(d)', transform=ax_br.transAxes, fontsize=fontsize)

    # Colorbar for right column
    cax_r = fig.add_subplot(gs[:, 4])
    cbar_r = fig.colorbar(cm.ScalarMappable(norm=colors.Normalize(0, z_max), cmap=cmap_red),
                          cax=cax_r, orientation='vertical')
    cbar_r.set_label(r'reflection, $R$ (−)', fontsize=fontsize)
    cbar_r.set_ticks(np.arange(0, z_max + 0.5, 0.5))

    return fig


def plot_scattering_flow_sweep(f_vec, fl_vec, T_flmap_exp, R_flmap_exp,
                               fl_vec_i, T_flmap_exp_i, R_flmap_exp_i):
    # Data extraction
    f = np.outer(f_vec[10:51], np.ones(51))
    s = np.outer(np.ones(41), fl_vec)
    T = T_flmap_exp[10:51, :]
    R = R_flmap_exp[10:51, :]
    f_i = f
    s_i = np.outer(np.ones(41), fl_vec_i)
    T_i = T_flmap_exp_i[10:51, :]
    R_i = R_flmap_exp_i[10:51, :]

    x_min, x_max = np.min(f), np.max(f)
    y_min, y_max = np.min(s), np.max(s)
    z_min, z_max = -1, 2

    fontsize = 10

    plt.rcParams.update({
        'font.family': 'serif',
        'font.size': fontsize,
        'text.usetex': False,
        'mathtext.fontset': 'cm',
    })

    cmap_blue = cc.cm.linear_blue_5_95_c73
    cmap_red = cc.cm.linear_ternary_red_0_50_c52

    fig = plt.figure(figsize=(7.1, 5.7))
    
    gs = fig.add_gridspec(2, 5, width_ratios=[1, 0.06, 0.25, 1, 0.06], 
                          height_ratios=[1, 1], hspace=0.15, wspace=0.08,
                          left=0.025, right=0.925, top=0.95, bottom=0.07)

    def setup_3d_axis(ax, zlabel, y_min_local, y_max_local, yticks, yticklabels):
        ax.set_xlabel(r'frequency, $f$ (Hz)', fontsize=fontsize, labelpad=2)
        ax.set_ylabel(r'flow rate,' + '\n' + r'$\dot{Q}$ (l/min)', fontsize=fontsize, labelpad=2)
        ax.set_zlabel(zlabel, fontsize=fontsize, labelpad=-6)
        ax.set_xlim(x_min, x_max)
        ax.set_ylim(y_min_local, y_max_local)
        ax.set_zlim(z_min, z_max)
        ax.set_yticks(yticks)
        ax.set_yticklabels(yticklabels)
        ax.set_zticks([-1, 0, 1, 2])
        ax.set_zticklabels(['', '0', '1', '2'])
        ax.view_init(elev=31, azim=-130)
        ax.tick_params(axis='both', which='major', labelsize=fontsize, pad=0)
        ax.xaxis.pane.fill = False
        ax.yaxis.pane.fill = False
        ax.zaxis.pane.fill = False

    yticks_top = [8.5, 8.75, 9.0, 9.25, 9.5]
    yticklabels_top = ['8.5', '', '9.0', '', '9.5']
    yticks_bot = [9.5, 9.75, 10.0, 10.25, 10.5]
    yticklabels_bot = ['9.5', '', '10.0', '', '10.5']

    # Top-left: Transmission
    ax_tl = fig.add_subplot(gs[0, 0], projection='3d')
    setup_3d_axis(ax_tl, r'transmission, $T$ (−)', y_min, y_max, yticks_top, yticklabels_top)
    ax_tl.plot_surface(f, s, T, cmap=cmap_blue, vmin=0, vmax=z_max,
                       linewidth=0, antialiased=True, shade=False)
    for idx in [4, 25, 45]:
        ax_tl.plot(f[:, idx], s[:, idx], T[:, idx], color='white', linewidth=1, zorder=10)
    ax_tl.contourf(f, s, T, levels=np.arange(0, z_max + 0.5, 0.5), cmap=cmap_blue,
                   offset=z_min, zdir='z', vmin=0, vmax=z_max)
    ax_tl.contour(f, s, T, levels=np.arange(0, z_max + 0.5, 0.5), colors='white',
                  linewidths=1, offset=z_min, zdir='z')
    ax_tl.text2D(0.05, 0.95, '(a)', transform=ax_tl.transAxes, fontsize=fontsize)

    # Bottom-left: Transmission inverse
    ax_bl = fig.add_subplot(gs[1, 0], projection='3d')
    y_min_i, y_max_i = np.max(s_i[:, 0]), np.min(s_i[:, -1])
    setup_3d_axis(ax_bl, r'transmission, $T$ (−)', y_min_i, y_max_i, yticks_bot, yticklabels_bot)
    ax_bl.plot_surface(f_i, s_i, T_i, cmap=cmap_blue, vmin=0, vmax=z_max,
                       linewidth=0, antialiased=True, shade=False)
    for idx in [4, 25, 45]:
        ax_bl.plot(f_i[:, idx], s_i[:, idx], T_i[:, idx], color='white', linewidth=1, zorder=10)
    ax_bl.contourf(f_i, s_i, T_i, levels=np.arange(0, z_max + 0.5, 0.5), cmap=cmap_blue,
                   offset=z_min, zdir='z', vmin=0, vmax=z_max)
    ax_bl.contour(f_i, s_i, T_i, levels=np.arange(0, z_max + 0.5, 0.5), colors='white',
                  linewidths=1, offset=z_min, zdir='z')
    ax_bl.text2D(0.05, 0.95, '(c)', transform=ax_bl.transAxes, fontsize=fontsize)

    # Colorbar for left column
    cax_l = fig.add_subplot(gs[:, 1])
    cbar_l = fig.colorbar(cm.ScalarMappable(norm=colors.Normalize(0, z_max), cmap=cmap_blue),
                          cax=cax_l, orientation='vertical')
    cbar_l.set_label(r'transmission, $T$ (−)', fontsize=fontsize)
    cbar_l.set_ticks(np.arange(0, z_max + 0.5, 0.5))

    # Top-right: Reflection
    ax_tr = fig.add_subplot(gs[0, 3], projection='3d')
    setup_3d_axis(ax_tr, r'reflection, $R$ (−)', y_min, y_max, yticks_top, yticklabels_top)
    ax_tr.plot_surface(f, s, R, cmap=cmap_red, vmin=0, vmax=z_max,
                       linewidth=0, antialiased=True, shade=False)
    for idx in [4, 25, 45]:
        ax_tr.plot(f[:, idx], s[:, idx], R[:, idx], color='white', linewidth=1, zorder=10)
    ax_tr.contourf(f, s, R, levels=np.arange(0, z_max + 0.5, 0.5), cmap=cmap_red,
                   offset=z_min, zdir='z', vmin=0, vmax=z_max)
    ax_tr.contour(f, s, R, levels=np.arange(0, z_max + 0.5, 0.5), colors='white',
                  linewidths=1, offset=z_min, zdir='z')
    ax_tr.text2D(0.05, 0.95, '(b)', transform=ax_tr.transAxes, fontsize=fontsize)

    # Bottom-right: Reflection inverse
    ax_br = fig.add_subplot(gs[1, 3], projection='3d')
    setup_3d_axis(ax_br, r'reflection, $R$ (−)', y_min_i, y_max_i, yticks_bot, yticklabels_bot)
    ax_br.plot_surface(f_i, s_i, R_i, cmap=cmap_red, vmin=0, vmax=z_max,
                       linewidth=0, antialiased=True, shade=False)
    for idx in [4, 25, 45]:
        ax_br.plot(f_i[:, idx], s_i[:, idx], R_i[:, idx], color='white', linewidth=1, zorder=10)
    ax_br.contourf(f_i, s_i, R_i, levels=np.arange(0, z_max + 0.5, 0.5), cmap=cmap_red,
                   offset=z_min, zdir='z', vmin=0, vmax=z_max)
    ax_br.contour(f_i, s_i, R_i, levels=np.arange(0, z_max + 0.5, 0.5), colors='white',
                  linewidths=1, offset=z_min, zdir='z')
    ax_br.text2D(0.05, 0.95, '(d)', transform=ax_br.transAxes, fontsize=fontsize)

    # Colorbar for right column
    cax_r = fig.add_subplot(gs[:, 4])
    cbar_r = fig.colorbar(cm.ScalarMappable(norm=colors.Normalize(0, z_max), cmap=cmap_red),
                          cax=cax_r, orientation='vertical')
    cbar_r.set_label(r'reflection, $R$ (−)', fontsize=fontsize)
    cbar_r.set_ticks(np.arange(0, z_max + 0.5, 0.5))

    return fig


def plot_analytical_solutions():
    cmap_blue = cc.cm.linear_blue_5_95_c73
    fontsize = 14
    lw0 = 3
    lw1 = 2.5
    lw2 = 1.5
    x_min, x_max = -0.8, 0.8
    y_min, y_max = 0.0, 0.58
    z_min, z_max = 0.0, 1.5

    def F_SN_1(delta):
        """Analytic expression for the lower saddle-node branch"""
        val = -11/3 - delta**2 + 4/3 * np.sqrt(31 + 27*delta**2) * np.cos(
            1/3 * np.arccos(-(27*(-64 + 27*(67/27 + delta**2)**2)) / 
            (16*(31 + 27*delta**2)**(3/2))) - 2/3*np.pi)
        return np.sqrt(np.maximum(val, 0))

    def F_SN_2(delta):
        """Analytic expression for the upper saddle-node branch"""
        val = -11/3 - delta**2 + 4/3 * np.sqrt(31 + 27*delta**2) * np.cos(
            1/3 * np.arccos(-(27*(-64 + 27*(67/27 + delta**2)**2)) /
            (16*(31 + 27*delta**2)**(3/2))))
        return np.sqrt(np.maximum(val, 0))

    def F_NS(delta):
        """Analytic expression for the Andronov-Hopf branch"""
        return np.sqrt((np.sqrt(2) - 1) * (delta**2 + (np.sqrt(2) - 1)**2))

    def F_func(delta, A):
        """Relation between F, delta and A"""
        return np.sqrt(((1 - A**2)/(1 + A**2))**2 + delta**2) * A

    N_d, N_A = 500, 500
    delta_v = np.linspace(x_min, x_max, N_d)
    A_v = np.linspace(z_min + 1e-3, z_max, N_A)
    delta_m, A_m = np.meshgrid(delta_v, A_v, indexing='ij')
    F_m = F_func(delta_m, A_m)
    
    # Compute phase angle
    C_m_v = np.arctan2((1 - A_m**2)/(1 + A_m**2) * A_m / np.maximum(F_m, 1e-10), 
                       delta_m * A_m / np.maximum(F_m, 1e-10))
    
    # Compute stability
    C_m_s = np.zeros_like(delta_m)
    for i, delta in enumerate(delta_v):
        for j, A in enumerate(A_v):
            if F_m[i, j] > 1e-10 and A > 1e-10:
                mat = np.array([
                    [(1 - A**2)/(1 + A**2) - (2*A/(1 + A**2))**2, -np.abs(delta)*A],
                    [np.abs(delta)/A, (1 - A**2)/(1 + A**2)]
                ])
                eigvals = LA.eigvals(mat)
                C_m_s[i, j] = 1.0 if np.all(np.real(eigvals) < 0) else -1.0

    plt.rcParams.update({
        'font.family': 'serif',
        'font.size': fontsize,
        'text.usetex': False,
        'mathtext.fontset': 'cm',
    })

    fig = plt.figure(figsize=(7.1, 5.7))
    gs = fig.add_gridspec(1, 2, width_ratios=[1, 0.03], wspace=0.02,
                          left=0.08, right=0.88, top=0.95, bottom=0.08)
    
    ax = fig.add_subplot(gs[0, 0], projection='3d')
    
    # Create facecolors based on phase (stable) or gray (unstable)
    norm = colors.Normalize(vmin=-np.pi, vmax=np.pi)
    facecolors_stable = cmap_blue(norm(C_m_v))
    facecolors_unstable = plt.cm.gray(norm(-C_m_v))
    
    # Combine: use stable colors where stable, gray where unstable
    facecolors = np.where(C_m_s[:, :, np.newaxis] > 0, 
                          facecolors_stable, 
                          facecolors_unstable)
    
    # Plot surface - (delta, F, A)
    ax.plot_surface(delta_m, F_m, A_m, facecolors=facecolors,
                    linewidth=0, antialiased=True, shade=False)

    # Axis labels and limits
    ax.set_xlabel(r'$\delta$', fontsize=fontsize, labelpad=10)
    ax.set_ylabel(r'$\mathcal{S}$', fontsize=fontsize, labelpad=10)
    ax.set_zlabel(r'$|a|$', fontsize=fontsize, labelpad=10)
    ax.set_xlim(x_min, x_max)
    ax.set_ylim(y_min, y_max)
    ax.set_zlim(z_min, z_max)
    ax.view_init(elev=22, azim=-150)
    ax.xaxis.pane.fill = False
    ax.yaxis.pane.fill = False
    ax.zaxis.pane.fill = False

    # Transmission line (blue)
    A_transmission = np.linspace(1.0305, 1.5, 100)
    F_transmission = np.abs((1 - A_transmission**2)/(1 + A_transmission**2)) * A_transmission
    delta_transmission = x_max * np.ones_like(A_transmission)
    kappa, chi, mu = 0.389, 0.027, 0.233
    Transmission = (chi * A_transmission) / (F_transmission * mu / kappa)
    ax.plot(delta_transmission, F_transmission, Transmission, color=(0.0, 0.5, 1.0), linewidth=lw0, zorder=100)

    # Saddle-node branches
    delta_tp1 = np.linspace(-np.sqrt(5/27) + 1e-5, np.sqrt(5/27) - 1e-5, 500)
    F_tp1 = F_SN_1(delta_tp1)
    A_tp1 = np.sqrt(np.maximum(
        (1 - F_tp1**4 - delta_tp1**4 - 2*F_tp1**2*(3 + delta_tp1**2)) /
        (1 + F_tp1**4 - 14*delta_tp1**2 + delta_tp1**4 + 2*F_tp1**2*(5 + delta_tp1**2)), 0))

    # 3D white lines (on surface)
    ax.plot(delta_tp1[255:500], F_tp1[255:500], A_tp1[255:500], color='white', linewidth=lw0, zorder=100)
    ax.plot(delta_tp1[0:246], F_tp1[0:246], A_tp1[0:246], color='black', linewidth=lw0, zorder=100)
    # Bottom projection (black)
    ax.plot(delta_tp1, F_tp1, np.zeros_like(delta_tp1), color='black', linewidth=lw1, zorder=100)

    delta_tp2 = np.linspace(-np.sqrt(5/27) + 1e-5, np.sqrt(5/27) - 1e-5, 100)
    F_tp2 = F_SN_2(delta_tp2)
    A_tp2 = np.sqrt(np.maximum(
        (1 - F_tp2**4 - delta_tp2**4 - 2*F_tp2**2*(3 + delta_tp2**2)) /
        (1 + F_tp2**4 - 14*delta_tp2**2 + delta_tp2**4 + 2*F_tp2**2*(5 + delta_tp2**2)), 0))

    ax.plot(delta_tp2[0:75], F_tp2[0:75], A_tp2[0:75], color='black', linewidth=lw0, zorder=100)
    ax.plot(delta_tp2[75:100], F_tp2[75:100], A_tp2[75:100], color='white', linewidth=lw0, zorder=100)
    ax.plot(delta_tp2, F_tp2, np.zeros_like(delta_tp2), color='black', linewidth=lw1, zorder=100)

    # Andronov-Hopf branches
    delta_tp3 = np.linspace(np.sqrt(2) - 1, 0.8, 100)
    F_tp3 = F_NS(delta_tp3)
    A_tp3 = np.sqrt(np.sqrt(2) - 1) * np.ones_like(delta_tp3)

    # 3D white/black dashed lines
    ax.plot(delta_tp3, F_tp3, A_tp3, color='white', linestyle='--', linewidth=lw0, zorder=100)
    ax.plot(delta_tp3, F_tp3, np.zeros_like(delta_tp3), color='black', linestyle='--', linewidth=lw1, zorder=100)
    ax.plot(-delta_tp3, F_tp3, A_tp3, color='black', linestyle='--', linewidth=lw0, zorder=100)
    ax.plot(-delta_tp3, F_tp3, np.zeros_like(delta_tp3), color='black', linestyle='--', linewidth=lw1, zorder=100)

    # Vertical dashed line at delta=0
    ax.plot([0, 0], [0, 0], [0, 1.0], color='black', linestyle='--', linewidth=lw2, zorder=100)
    
    # Red dotted lines at A=1
    delta_line = np.linspace(-y_max, y_max, 100)
    ax.plot(-delta_line, np.abs(delta_line), np.ones_like(delta_line), color='red', linestyle=':', linewidth=lw1, zorder=100)
    ax.plot(np.zeros(100), np.linspace(y_min, y_max, 100), np.linspace(1.0, 1.5, 100), color='red', linestyle=':', linewidth=lw1, zorder=100)

    # Region of experiment (gray transparent plane)
    exp_x = np.array([[(1 - 1.005**2)/(mu*1.005), (1 - 1.005**2)/(mu*1.005)],
                      [x_max, x_max]])
    exp_y = chi * kappa / mu * np.ones((2, 2))
    exp_z = np.array([[0, 1], [0, 1]])
    ax.plot_surface(exp_x, exp_y, exp_z, color='gray', alpha=0.3, zorder=50)
    
    # Dashed lines for experiment region boundary
    ax.plot([(1 - 1.005**2)/(mu*1.005), (1 - 1.005**2)/(mu*1.005)], 
            [chi*kappa/mu, chi*kappa/mu], [0.0, 1.0], color='black', linestyle='--', linewidth=lw2, zorder=100)
    ax.plot([x_max, x_max], [chi*kappa/mu, chi*kappa/mu], [0.0, 1.0], 
            color='black', linestyle='--', linewidth=lw2, zorder=100)
    ax.plot([(1 - 1.005**2)/(mu*1.005), x_max], [chi*kappa/mu, chi*kappa/mu], [1.0, 1.0],
            color='black', linestyle='--', linewidth=lw2, zorder=100)
    ax.plot([(1 - 1.005**2)/(mu*1.005), x_max], [chi*kappa/mu, chi*kappa/mu], [0.0, 0.0],
            color='black', linestyle='--', linewidth=lw2, zorder=100)

    # Vertical dashed lines for bifurcation points
    bt_delta = np.sqrt(2) - 1
    bt_F = np.sqrt(2*(np.sqrt(2) - 1)**3)
    bt_A = np.sqrt(np.sqrt(2) - 1)
    ax.plot([bt_delta, bt_delta], [bt_F, bt_F], [0, bt_A], color='black', linestyle='--', linewidth=lw2, zorder=100)
    ax.plot([-bt_delta, -bt_delta], [bt_F, bt_F], [0, bt_A], color='black', linestyle='--', linewidth=lw2, zorder=100)
    
    cu_delta = np.sqrt(5/27)
    cu_F = np.sqrt(4/27)
    cu_A = np.sqrt(2)/2
    ax.plot([cu_delta, cu_delta], [cu_F, cu_F], [0, cu_A], color='black', linestyle='--', linewidth=lw2, zorder=100)
    ax.plot([-cu_delta, -cu_delta], [cu_F, cu_F], [0, cu_A], color='black', linestyle='--', linewidth=lw2, zorder=100)

    # Bifurcation point markers (3D)
    ax.scatter([bt_delta, -bt_delta], [bt_F, bt_F], [bt_A, bt_A], 
               color=(0.8, 0.8, 0.8), s=100, marker='o', edgecolors='black', zorder=150, depthshade=False)
    ax.scatter([cu_delta, -cu_delta], [cu_F, cu_F], [cu_A, cu_A],
               color=(0.5, 0.5, 0.5), s=100, marker='s', edgecolors='black', zorder=150, depthshade=False)
    
    # Projections on bottom plane
    ax.scatter([bt_delta, -bt_delta], [bt_F, bt_F], [0, 0], 
               color=(0.8, 0.8, 0.8), s=60, marker='o', edgecolors='black', zorder=150, depthshade=False)
    ax.scatter([cu_delta, -cu_delta], [cu_F, cu_F], [0, 0],
               color=(0.5, 0.5, 0.5), s=60, marker='s', edgecolors='black', zorder=150, depthshade=False)

    # Annotations
    ax.text2D(0.82, 0.78, 'transmission', transform=ax.transAxes, 
              color=(0.0, 0.5, 1.0), fontsize=fontsize-2, rotation=-10)
    ax.text2D(0.75, 0.57, 'exp.', transform=ax.transAxes,
              color='black', fontsize=fontsize-2, rotation=15)

    # Colorbar
    cax = fig.add_subplot(gs[0, 1])
    sm = cm.ScalarMappable(norm=colors.Normalize(-np.pi, np.pi), cmap=cmap_blue)
    cbar = fig.colorbar(sm, cax=cax, orientation='vertical')
    cbar.set_label(r'$\varphi$', fontsize=fontsize)
    cbar.set_ticks([-np.pi, 0, np.pi])
    cbar.set_ticklabels([r'$-\pi$', r'$0$', r'$\pi$'])

    return fig


def plot_spectrum(f_vec, f_sp_exp, sp_frmap_exp):
    # Data extraction (0-based indexing)
    f = f_vec[0:58]
    f_min_idx = int(np.min(f) * 8)
    f_max_idx = int(np.max(f) * 8)
    a = f_sp_exp[f_min_idx:f_max_idx]
    z = sp_frmap_exp[f_min_idx:f_max_idx, 0:58].T

    plt.rcParams.update({
        'font.family': 'serif',
        'font.size': 10,
        'text.usetex': False,
        'mathtext.fontset': 'cm',
    })

    fig = plt.figure(figsize=(3.6, 5.5))
    gs = fig.add_gridspec(2, 1, height_ratios=[1, 1], hspace=0.25,
                          left=0.19, right=0.83, top=0.96, bottom=0.09)
    
    # Top panel - heatmap
    gs_top = gs[0].subgridspec(1, 2, width_ratios=[1, 0.06], wspace=0.08)
    ax_top = fig.add_subplot(gs_top[0, 0])
    
    # Use standard grayscale (dark=low, light=high)
    cmap_gray = plt.cm.gray
    
    # x-axis is incident frequency (f), y-axis is spectral frequency (a)
    im = ax_top.imshow(z.T, aspect='auto', origin='lower', 
                       extent=[f[0], f[-1], a[0], a[-1]],
                       cmap=cmap_gray, vmin=0, vmax=200)
    ax_top.set_xlabel(r'incident frequency, $f$ (Hz)', fontsize=10)
    ax_top.set_ylabel(r'spectral frequency, $f_f$ (Hz)', fontsize=10)
    
    # Add horizontal dashed lines (at spectral frequencies)
    yellow_color = (1.0, 0.8, 0.0)
    ax_top.axhline(y=1133, color=yellow_color, linestyle='-.', linewidth=1)
    
    # Add vertical dashed lines (at incident frequencies)
    for freq in [1120, 1130, 1140]:
        ax_top.axvline(x=freq, color=yellow_color, linestyle=':', linewidth=1)
    
    # Synchronization annotation
    ax_top.annotate('', xy=(f_vec[17], 1120), xytext=(f_vec[40], 1120),
                    arrowprops=dict(arrowstyle='<->', color='white', lw=1))
    ax_top.text((f_vec[17] + f_vec[40])/2, 1122, 'synchronization', ha='center', va='bottom', 
                color='white', fontsize=9)
    
    # Colorbar
    cax_top = fig.add_subplot(gs_top[0, 1])
    cbar = fig.colorbar(im, cax=cax_top, orientation='vertical')
    cbar.set_label(r'spectral amplitude,' + '\n' + r'$\mathcal{F}\{|a_p|\}$ (Pa)', fontsize=10)
    cbar.set_ticks([0, 100, 200])
    cbar.set_ticklabels(['0', '1', '2'])
    
    # Scale annotation for colorbar - positioned relative to colorbar
    cax_top.text(0.0, 1.02, r'$\times 10^2$', fontsize=9, ha='left', va='bottom', 
                 transform=cax_top.transAxes)
    
    # Labels on heatmap
    ax_top.text(0.1, 0.98, '(b)', transform=ax_top.transAxes, ha='left', va='top', 
                color='white', fontsize=10)
    ax_top.text(0.50, 0.98, '(c)', transform=ax_top.transAxes, ha='center', va='top',
                color='white', fontsize=10)
    ax_top.text(0.9, 0.98, '(d)', transform=ax_top.transAxes, ha='right', va='top',
                color='white', fontsize=10)
    
    # Bottom panel - three line plots
    gs_bot = gs[1].subgridspec(1, 3, wspace=0.12)
    
    ax_b1 = fig.add_subplot(gs_bot[0, 0])
    ax_b2 = fig.add_subplot(gs_bot[0, 1])
    ax_b3 = fig.add_subplot(gs_bot[0, 2])
    
    for ax, idx, label in zip([ax_b1, ax_b2, ax_b3], [4, 24, 44], ['(b)', '(c)', '(d)']):
        ax.plot(z[idx, :], a, color='black', linewidth=2)
        ax.set_xlim(-7, 200)
        ax.set_ylim(a[0], a[-1])
        ax.set_xticks([0, 50, 100, 150, 200])
        ax.set_xticklabels(['0', '', '1', '', '2'])
        ax.grid(True, which='major', alpha=0.3, axis='both')
        ax.text(0.5, 0.98, label, transform=ax.transAxes, ha='center', va='top', fontsize=10)
    
    ax_b1.set_ylabel(r'spectral frequency, $f_f$ (Hz)', fontsize=10)
    ax_b2.set_xlabel(r'spectral amplitude, $\mathcal{F}\{|a_p|\}$ (Pa)', fontsize=10)
    ax_b2.set_yticklabels([])
    ax_b3.set_yticklabels([])
    
    # Scale annotation for bottom panels
    fig.text(0.85, 0.09, r'$\times 10^2$', fontsize=9, ha='left')
    
    # Panel (a) label - black, outside plot, upper left corner
    fig.text(0.0025, 0.995, '(a)', fontsize=10, ha='left', va='top', color='black')

    return fig


def plot_harmonics(f_sp_exp, sp_frmap_exp):
    # Data extraction
    x = f_sp_exp[int(800*8):int(3800*8)]
    y = sp_frmap_exp[int(800*8):int(3800*8), 24]  # 0-based index

    plt.rcParams.update({
        'font.family': 'serif',
        'font.size': 10,
        'text.usetex': False,
        'mathtext.fontset': 'cm',
    })

    fig, ax = plt.subplots(figsize=(7.1, 2.3))
    
    ax.semilogy(x, y, color='black', linewidth=2)
    ax.set_xlabel(r'spectral frequency, $f_f$ (Hz)', fontsize=10)
    ax.set_ylabel(r'spectral amplitude,' + '\n' + r'$\mathcal{F}\{|a_p|\}$ (Pa)', fontsize=10)
    ax.set_xlim(x[0], x[-1])
    ax.set_ylim(1e-4, 300)
    ax.set_xticks([1130, 2260, 3390])
    ax.set_xticklabels([r'$f$', r'$2f$', r'$3f$'])
    ax.set_yticks([1e-4, 1e-3, 1e-2, 1e-1, 1e0, 1e1, 1e2])
    ax.set_yticklabels([r'$10^{-4}$', '', r'$10^{-2}$', '', r'$10^{0}$', '', r'$10^{2}$'])
    ax.grid(True, which='major', alpha=0.3)
    ax.grid(True, which='minor', alpha=0.15)
    ax.tick_params(axis='both', which='major', length=0)
    
    fig.subplots_adjust(left=0.11, right=0.99, top=0.95, bottom=0.18)
    
    return fig


#-----------------------------------------------------------------------------------------#
#------------------------------------ Generate Figures -----------------------------------#
#-----------------------------------------------------------------------------------------#
ROOT_PROJECT = Path(__file__).resolve().parent.parent.parent.parent
if 'direct_configuration_run' not in dir():
    exec(open(ROOT_PROJECT / "Code/Python/DirectConfiguration/DirectConfiguration.py").read(),
         globals().__setitem__("__file__", ROOT_PROJECT / "Code/Python/DirectConfiguration/DirectConfiguration.py") or globals())

if 'side_branch_configuration_run' not in dir():
    exec(open(ROOT_PROJECT / "Code/Python/SideBranchConfiguration/SideBranchConfiguration.py").read(),
         globals().__setitem__("__file__", ROOT_PROJECT / "Code/Python/SideBranchConfiguration/SideBranchConfiguration.py") or globals())

#---------------------------------- Introduction Sketch ----------------------------------#
Figure_1 = plot_sketch()
plt.show()
# Figure_1.savefig(ROOT_PROJECT / 'Figures/Figure_1.pdf', dpi=300, bbox_inches='tight')

#------------------------------ Experimental Data vs. Model ------------------------------#
Figure_3 = plot_scattering(f_vec,
    np.abs(R_noflow_thy), np.abs(T_noflow_thy), np.abs(R_noflow_exp), np.abs(T_noflow_exp),
    np.abs(R_low_s_thy), np.abs(T_low_s_thy), np.abs(R_high_s_thy), np.abs(T_high_s_thy),
    np.abs(R_low_s_exp), np.abs(T_low_s_exp), np.abs(R_high_s_exp), np.abs(T_high_s_exp),
    np.abs(R_low_fl_thy), np.abs(T_low_fl_thy), np.abs(R_high_fl_thy), np.abs(T_high_fl_thy),
    np.abs(R_low_fl_exp), np.abs(T_low_fl_exp), np.abs(R_high_fl_exp), np.abs(T_high_fl_exp),
    np.abs(R_noflow_thy_i), np.abs(T_noflow_thy_i), np.abs(R_noflow_exp_i), np.abs(T_noflow_exp_i),
    np.abs(R_low_s_thy_i), np.abs(T_low_s_thy_i), np.abs(R_high_s_thy_i), np.abs(T_high_s_thy_i),
    np.abs(R_low_s_exp_i), np.abs(T_low_s_exp_i), np.abs(R_high_s_exp_i), np.abs(T_high_s_exp_i),
    np.abs(R_low_fl_thy_i), np.abs(T_low_fl_thy_i), np.abs(R_high_fl_thy_i), np.abs(T_high_fl_thy_i),
    np.abs(R_low_fl_exp_i), np.abs(T_low_fl_exp_i), np.abs(R_high_fl_exp_i), np.abs(T_high_fl_exp_i)
)
plt.show()
# Figure_3.savefig(ROOT_PROJECT / 'Figures/Figure_3.pdf', dpi=300, bbox_inches='tight')

#-------------------------- Experimental Data - Amplitude Sweep --------------------------#
Figure_4 = plot_scattering_amplitude_sweep(f_vec,
    np.abs(s_smap_exp), np.abs(T_smap_exp), np.abs(R_smap_exp),
    np.abs(s_smap_exp_i), np.abs(T_smap_exp_i), np.abs(R_smap_exp_i)
)
plt.show()
# Figure_4.savefig(ROOT_PROJECT / 'Figures/Figure_4.png', dpi=300, bbox_inches='tight')

#----------------------------- Experimental Data - Flow Sweep ----------------------------#
Figure_5 = plot_scattering_flow_sweep(f_vec,
    fl_vec, np.abs(T_flmap_exp), np.abs(R_flmap_exp),
    fl_vec_i, np.abs(T_flmap_exp_i), np.abs(R_flmap_exp_i)
)
plt.show()
# Figure_5.savefig(ROOT_PROJECT / 'Figures/Figure_5.png', dpi=300, bbox_inches='tight')

#------------------------ Theoretical Model - Analytical Solutions -----------------------#
Figure_6 = plot_analytical_solutions()
plt.show()
# Figure_6.savefig(ROOT_PROJECT / 'Figures/Figure_6.png', dpi=300, bbox_inches='tight')

#-------------------------------- Synchronization Spectrum -------------------------------#
Figure_A = plot_spectrum(f_vec, f_sp_exp, np.abs(sp_frmap_exp))
plt.show()
# Figure_A.savefig(ROOT_PROJECT / 'Figures/Figure_A.pdf', dpi=300, bbox_inches='tight')

#----------------------------- Spectrum with Higher Harmonics ----------------------------#
Figure_B = plot_harmonics(f_sp_exp, np.abs(sp_frmap_exp))
plt.show()
# Figure_B.savefig(ROOT_PROJECT / 'Figures/Figure_B.pdf', dpi=300, bbox_inches='tight')
