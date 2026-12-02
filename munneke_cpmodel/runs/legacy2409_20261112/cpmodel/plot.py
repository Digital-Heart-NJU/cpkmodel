"""独立心肺结果的中文科学图。"""
from pathlib import Path


def plot_results(folder):
    import numpy as np
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    plt.rcParams['font.sans-serif'] = ['Microsoft YaHei', 'SimHei', 'DejaVu Sans']
    plt.rcParams['axes.unicode_minus'] = False
    rows = []
    for i, path in enumerate(sorted(Path(folder).glob('beat_*.npz'))):
        with np.load(path, allow_pickle=False) as data:
            rows.append({key: data[key][int(i > 0):].copy() for key in
                         ('time', 'cardiac_pressure', 'cardiac_volume', 'flow', 'ppl', 'gas')})
    data = {key: np.concatenate([row[key] for row in rows]) for key in rows[0]}
    time = data['time']-data['time'][0]
    fig, ax = plt.subplots(4, 1, figsize=(10, 11), sharex=True, constrained_layout=True)
    for i, name in enumerate(('右房', '左房', '左室', '右室')):
        ax[0].plot(time, data['cardiac_pressure'][:, i], label=name)
        ax[1].plot(time, data['cardiac_volume'][:, i], label=name)
    for i, name in enumerate(('体静脉入右房', '肺静脉入左房', '左室射血', '右室射血')):
        ax[2].plot(time, data['flow'][:, i], label=name)
    ax[3].plot(time, data['ppl'], color='tab:purple', label='胸膜压')
    second = ax[3].twinx()
    second.plot(time, data['gas'][:, 3], color='tab:green', label='肺泡气室容积')
    second.set_ylabel('肺泡气室容积（L）')
    for axis, label in zip(ax, ('压力（mmHg）', '容积（mL）', '流量（mL/s）', '胸膜压（mmHg）')):
        axis.set_ylabel(label)
        axis.grid(alpha=.25)
        axis.legend(loc='upper right', ncols=4, fontsize=8)
    ax[-1].set_xlabel('从本次起点起的时间（s）')
    fig.suptitle('原生CircAdapt心脏—血管—自主呼吸：独立心肺提取模型')
    fig.savefig(Path(folder)/'心肺波形.png', dpi=160)
    plt.close(fig)
