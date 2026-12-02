"""Pair pressure, flow and PV samples in time without shifting, rescaling or smoothing.

Plot source pressure including applicable external load; node pressure remains in CSV.
A single-beat PV trace may remain open during breathing; do not close it artificially.
"""
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import ConnectionPatch


def plot_pressure_flow_and_pv(dest, t, y, o):
    """Plot six paired pressure/flow panels and four-chamber PV traces for this model only.
    t is absolute time[s], y the 64 states, o the 65 observations; dashed guides link times.
    """
    plt.rcParams.update({'font.sans-serif': ['Microsoft YaHei', 'SimHei', 'DejaVu Sans'],
        'axes.unicode_minus': False})
    dest = Path(dest)
    time = t - t[0]
    # Each tuple=(site, source-pressure, inflow, outflow); PuVe inflow=pc+shunt.
    sections = [('右心房', 0, 4, 8),
        ('左心房', 1, 5, 9),
        ('右心室', 3, 8, 7),
        ('左心室', 2, 9, 6),
        ('主动脉', 24, 6, 35),
        ('肺静脉', 61, None, 5)]
    fig, axes = plt.subplots(6, 2, figsize=(12, 17))
    # Uniform time guides are not valve-event markers.
    guides = np.linspace(0, time[-1], 5)
    for index, (title, pi, qi, qo) in enumerate(sections):
        row = 2 * (index // 2)
        column = index % 2
        upper = axes[row, column]
        lower = axes[row + 1, column]
        upper.plot(time, o[:, pi], color='#254a63')
        upper.set_title(title)
        upper.set_ylabel('压力（mmHg）')
        qin = o[:, 46] + o[:, 47] if qi is None else o[:, qi]
        lower.plot(time, qin, label='流入')
        lower.plot(time, o[:, qo], label='流出')
        lower.set_ylabel('流量（mL/s）')
        lower.set_xlabel('本次运行时间（s）')
        lower.axhline(0, color='#9da6ad', lw=0.6)
        for ax in (upper, lower):
            ax.set_xlim(0, time[-1])
            ax.set_xticks(guides)
            ax.grid(axis='y', alpha=0.2)
            for x in guides:
                ax.axvline(x, color='#7d8791', lw=0.7, ls='--', alpha=0.7)
        lower.legend(fontsize=8)
        upper.tick_params(labelbottom=False)
    fig.suptitle('新心肺模型｜压力在上、流量在下（同一时刻配对）')
    fig.tight_layout()
    for index in range(6):
        upper = axes[2 * (index // 2), index % 2]
        lower = axes[2 * (index // 2) + 1, index % 2]
        for x in guides:
            fig.add_artist(ConnectionPatch(xyA=(x, 0),
                xyB=(x, 1),
                coordsA=upper.get_xaxis_transform(),
                coordsB=lower.get_xaxis_transform(),
                color='#7d8791',
                lw=0.7,
                ls='--',
                alpha=0.7))
    fig.savefig(dest / '压力与流量.png', dpi=150)
    plt.close(fig)
    fig, axes = plt.subplots(2, 2, figsize=(10, 8))
    # Pair cavity volume/source pressure at identical samples; preserve trace endpoints.
    for ax, (title, index) in zip(axes.flat, [('右心房', 0), ('左心房', 1), ('右心室', 3), ('左心室', 2)]):
        ax.plot(y[:, index] * 1000000.0, o[:, index])
        ax.set(title=title, xlabel='容积（mL）', ylabel='压力（mmHg）')
        ax.grid(alpha=0.2)
    fig.suptitle('四腔PV轨迹（压力取机械源压＋生理外压）')
    fig.tight_layout()
    fig.savefig(dest / '四腔PV环.png', dpi=150)
    plt.close(fig)
# Compatibility aliases; active code uses the descriptive names above.
plot_results = plot_pressure_flow_and_pv
