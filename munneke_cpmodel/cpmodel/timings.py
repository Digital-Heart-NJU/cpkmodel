"""Ordered assignment rules from the original TimingInit/depolarization pathways.

Times are seconds; preserve write order without shortest-path substitution/smoothing.
"""
import numpy as np


def compute_original_activation_timings(period,
    reference_period,
    tau_av,
    time_fac,
    patch_to_wall,
    patch_delay):
    """Return 20-Patch durations/delays [s], preserving original Pathway assignment order.
    patch_to_wall contains wall indices 0..4; patch_delay contains original Patch dT[s].
    """
    mapping = np.asarray(patch_to_wall, dtype=int)
    dtime = np.asarray(patch_delay, dtype=float)
    if mapping.shape != (20,) or dtime.shape != (20,):
        raise ValueError('原20Patch时序需要20个壁索引和分区时延')
    if not np.isfinite([period, reference_period, tau_av, time_fac]).all() or min(period,
        reference_period,
        time_fac) <= 0 or (not np.isfinite(dtime).all()):
        raise ValueError('原时序输入须有限且周期/时间尺度为正')
    duration = np.where(mapping < 2,
        0.15 * (period / 0.85) * time_fac,
        (0.1 * reference_period + 0.4 * period) * time_fac)
    # Indices Ra1=1, La1=0, Lv1=2, Sv1=14, Rv1=19; preserve order.
    paths = [(1, 1, period),
        (1, 0, 0.02 * (reference_period / 0.85) * time_fac),
        (1, 19, tau_av),
        (1, 2, tau_av),
        (19, 14, 0.0),
        (14, 2, 0.0)]
    for wall in range(5):
        indices = np.flatnonzero(mapping == wall)
        paths.extend(((int(a), int(b), 0.0) for a, b in zip(indices[:-1], indices[1:])))
        paths.extend(((int(b), int(a), 0.0) for a, b in zip(indices[:-1], indices[1:])))
    activation = np.zeros(20)
    for prox, dist, delay in paths:
        activation[dist] = activation[prox] + delay + dtime[dist] - dtime[prox]
        activation[1] = 0.0
    return (duration, activation)
# Compatibility aliases; active code uses the descriptive names above.
original_timings = compute_original_activation_timings
