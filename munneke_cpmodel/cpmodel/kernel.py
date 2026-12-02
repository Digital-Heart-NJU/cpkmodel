"""Deterministic 64-state coupled kernel; convert heart SI units at circulation ports.

State layout (Python zero-based, end excluded):
  0:4  RA, LA, LV, RV blood volumes [m3]
  4:6  TriSeg volume [m3], junction radius [m]
  6:26  20 Patch activation variables C [dimensionless]
  26:46  contractile element lengths [um]
  46:50  AV, PV, TV, MV flows [m3/s]
  50:57  7 systemic pools [mL]
  57  systemic arterial connection flow [mL/s]
  58:62  pa, pal, pc, PuVe [mL]
  62:64  pulmonary arterial and PuVeLa flows [mL/s]

Frozen effective vascular parameter vector:
  0:2  peripheral compliance [mL/mmHg], unstressed volume [mL]
  2:6  four venous compliances [mL/mmHg]
  6:10  four venous unstressed volumes [mL]
  10:14  four peripheral resistances [mmHg*s/mL]
  14:18  four venous resistances [mmHg*s/mL]
Bed order: splanchnic, extrasplanchnic, muscle, brain.

Heart parameter pack (12 entries):
  p, patch_to_wall, AmDead, VWall, activation_delay, period, rho, p0,
  bag[VRef,k,pAdapt], valve[AOpen,ALeak,Len], port_area, native_PuVe.
Heart pressure is Pa; circulation pressure is mmHg; 1m3=1e6mL. See OBS_NAMES.

Pleural pressure loads the heart, thoracic vein and pa/pal/PuVe; pc uses alveolar pressure.

Local symbols:
  ppl/pa/va: pleural pressure/alveolar pressure/volume.
  psa/pper/ptv: systemic/peripheral arterial, thoracic venous pressure.
  ppa/ppal/ppc/ppv: pulmonary pa/pal/pc/PuVe-node pressure.
  src/node/z: cardiac source/node pressure/impedance (SI).
  h/dh: 52-state heart vector and derivative.
  y/dy/obs: coupled state/derivative/observations.
  qt/qm/qao/qrv/qvc/qpv: tricuspid/mitral/aortic/pulmonary/caval/PuVeLa flows [mL/s].

This is not the old systemic ArtVen/Tube network; breathing is archived 5-s replay.
"""
import numpy as np
from numba import njit
from .heart_fast import evaluate_heart_dynamics
from .heart import MMHG_PA, PROX, DIST
# Only blood-pool columns enter positivity/inventory checks.
VOLUME_COLUMNS = np.r_[0:4, 50:57, 58:62]
PRESSURE_COLUMNS = np.r_[0:4, 10:15, 24:35, 61]
# Keep snapshot shape; only first three entries are active; native PuVe is nonlinear.
LUNG_C = np.array([0.76, 1.93, 3.87, 25.37])
LUNG_VU = np.array([0.0, 43.3, 64.94, 105.6])


@njit(cache=True)
def evaluate_thoracic_vein(volume):
    """Return thoracic venous transmural pressure and return resistance; mL -> mmHg, mmHg*s/mL.
    The caller adds pleural pressure once; preserve the original branch at volume=130.
    """
    tm = 0.3855 + 0.15 * (volume - 130.0) if volume >= 130.0 else -5.0 + 0.4 * np.exp(volume / 50.0)
    tm -= 2.0 / np.expm1(volume / 8.0)
    return (tm, 0.025 + 0.001 * (350.0 / volume) ** 2)


@njit(cache=True)
def expand_coupled_heart_state(state):
    """Expand the first 50 coupled states to 52 heart states with two venous-flow slots.
    Slots 46/47 start at zero for port solving; four valve flows move to 48:52.
    """
    h = np.empty(52)
    h[:46] = state[:46]
    h[46:48] = 0.0
    h[48:] = state[46:]
    return h


@njit(cache=True)
def evaluate_pulmonary_vein_mechanics(volume_ml, parameters, rho):
    """Native Munneke PuVe nonlinear area-pressure/impedance law; no K2021 Cpv used.
    Input volume_ml[mL]; parameters=(length[m], reference pressure[Pa], area[m2], stiffness).
    Return [transmural Pa, characteristic impedance Pa*s/m3, area m2, local C mL/mmHg].
    """
    length, p0, a0, stiff = parameters
    area = max(1e-10, volume_ml * 1e-06 / length)
    norm = area / a0
    exponent = 1 + (stiff / 3 - 2) / 1.02
    pos, neg = (1.02 * norm ** exponent, -0.02 / norm)
    pressure = (pos + neg) * p0
    speed = np.sqrt(0.25 + (pos * exponent - neg) * p0 / rho)
    return np.array([pressure,
        rho * speed / area,
        area,
        volume_ml * MMHG_PA / (p0 * (pos * exponent - neg))])


@njit(cache=True)
def sample_respiratory_boundary(t, drive, drive_dt, fixed, mode):
    """Sample the respiratory boundary at absolute time; return [Ppl_mmHg, PA_mmHg, VA_L].
    Modes: 0 zero pressures/fixed 2.25L; 1 mean Ppl; 2 dynamic Ppl only; 3 full replay.
    Production uses mode=3, linearly interpolating 5-s archived input, without live reflexes.
    """
    if mode == 0:
        return np.array([0.0, 0.0, 2.25])
    if mode == 1:
        return np.array([fixed[0], 0.0, 2.25])
    position = t % 5.0 / drive_dt
    index = min(int(position), len(drive) - 2)
    fraction = position - index
    value = drive[index] * (1 - fraction) + drive[index + 1] * fraction
    if mode == 2:
        return np.array([value[0], 0.0, 2.25])
    return value


@njit(cache=True)
def compute_blood_volume_totals(y):
    """Return actual heart/systemic/pulmonary blood inventories [mL], excluding wall tissue.
    Convert cardiac m3 to mL; TriSeg geometry is not an additional blood pool.
    """
    return np.array([y[:4].sum() * 1000000.0, y[50:57].sum(), y[58:62].sum()])


@njit(cache=True)
def evaluate_cardiopulmonary_derivatives(t, y, dt, pack, par, delay, drive, drive_dt, fixed, mode):
    """Evaluate 64 state derivatives and 65 observations with no hidden fitting/clipping.

    Arguments:
      t[s], y[64]: absolute time and state (module layout above).
      dt[s]: discrete relaxation scale used by the heart.
      pack: frozen heart and PuVe parameter tuple.
      par[18]: effective systemic vascular parameter vector.
      delay[s]: heart phase offset.
      drive[:,3], drive_dt[s]: respiratory samples and sampling interval.
      fixed, mode: fixed boundary means and sampling mode.

    Order: external load -> vessel laws -> PuVe node -> myocardium -> returns/valves -> balances.
    Source pressure includes external load; node adds Z*net inflow. Valves use nodes, plots sources.
    """
    if not np.isfinite(y).all() or np.any(y[VOLUME_COLUMNS] <= 0.0):
        raise ValueError('血量非正/非有限，不裁剪')
    ppl, pa, va = sample_respiratory_boundary(t, drive, drive_dt, fixed, mode)
    if va <= 0:
        raise ValueError('肺泡气量必须为正')
    # Systemic storage laws and piecewise thoracic venous law.
    v = y[50:]
    psa, pper = (v[0] / 0.28, (v[1] - par[1]) / par[0])
    pven = (v[2:6] - par[6:10]) / par[2:6]
    ptv, rtv = evaluate_thoracic_vein(v[6])
    ptv += ppl
    # Pulmonary pa/pal use Ppl, pc uses PA; keep source/node distinct.
    lung = np.empty(4)
    lung[:3] = (v[8:11] - LUNG_VU[:3]) / LUNG_C[:3] + np.array([ppl, ppl, pa])
    ppa, ppal, ppc = lung[:3]
    nativepv = pack[-1]
    rho = pack[6]
    pv_tm, pv_z_si, pv_area, pv_compliance = evaluate_pulmonary_vein_mechanics(y[61], nativepv, rho)
    # PuVe source=transmural+Ppl; convert impedance to clinical units.
    pv_source = pv_tm / MMHG_PA + ppl
    zpv = pv_z_si / (MMHG_PA * 1000000.0)
    rpc = 0.0894 / (2 * (1 - 0.017))
    rpal = rpc * (va / 2.25) ** 2
    qpal = (ppal - ppc) / rpal
    qps = 0.017 / (1 - 0.017) * qpal
    qpv = y[63]
    # Solve pc outflow and PuVe impedance together; do not add old K2021 Rpv.
    qpc = (ppc - pv_source - zpv * (qps - qpv)) / (rpc + zpv)
    ppv = pv_source + zpv * (qpc + qps - qpv)
    lung[3] = ppv
    p, pw, dead, vwall, timing, period, rho, p0, bag, valve, area, nativepv = pack
    h = expand_coupled_heart_state(y[:50])
    h[47] = y[63] * 1e-06
    # Evaluate myocardium/pericardium/geometry, then update nodes/valves using actual returns.
    c = evaluate_heart_dynamics((t + delay) % period,
        h,
        np.array([ptv, ppv, psa, ppa]),
        ppl,
        dt,
        p,
        pw,
        dead,
        vwall,
        timing,
        period,
        rho,
        p0,
        bag,
        valve,
        area)
    node_area = c[8].copy()
    node_area[5] = pv_area + max(valve[0, 1], valve[1, 1])
    src, z = (c[1], c[9])
    zr, zl = (z[0] / (MMHG_PA * 1000000.0), z[1] / (MMHG_PA * 1000000.0))
    qt, qm = (h[50] * 1000000.0, h[51] * 1000000.0)
    # Solve venous return with thoracic resistance and RA impedance.
    qvc = (ptv - src[0] / MMHG_PA + zr * qt) / (rtv + zr)
    h[46], h[47] = (qvc * 1e-06, qpv * 1e-06)
    inflow = np.array([h[46] - h[50], h[47] - h[51], h[51] - h[48], h[50] - h[49]])
    node = np.empty(8)
    node[:4] = src + z * inflow
    node[4:] = np.array([ptv, ppv, psa, ppa]) * MMHG_PA
    dh = c[0].copy()
    dh[:4] = inflow
    # Keep reverse-gradient closure and inertia; j=0 VcRa is algebraic above.
    for j in range(1, 6):
        q = h[46 + j]
        drop = node[PROX[j]] - node[DIST[j]]
        amax = max(valve[0, j], valve[1, j])
        ap, ad = (node_area[PROX[j]] - amax, node_area[DIST[j]] - amax)
        bwq, bwp = (1.0 if q < 0 else 0.0, 1.0 if drop < 0 else 0.0)
        a = valve[1, j] + (1 - bwq * bwp) * (valve[0, j] - valve[1, j])
        resistance = 1 + rho * abs(q) * abs(a ** (-2) - 1 / ((1 - bwq) * ap ** 2 + bwq * ad ** 2))
        inertia = 1.5 * rho * (valve[2, j] / a + 0.5 * (1 / np.sqrt(ap) + 1 / np.sqrt(ad)))
        tau = inertia / resistance
        dh[46 + j] = (1 - 1 / (1 + dt / tau)) * (drop - 0.5 * q * resistance) / (dt * resistance)
    qao, qrv = (h[48] * 1000000.0, h[49] * 1000000.0)
    # Preserve nonnegative bed-flow laws; no new one-way rule on heart valves/PuVeLa.
    qp = np.maximum(pper - pven, 0.0) / par[10:14]
    qv = np.maximum(pven - ptv, 0.0) / par[14:18]
    # Each pool obeys inflow-outflow; cardiac m3/s, vascular mL/s.
    dy = np.empty(64)
    dy[:46], dy[46:50] = (dh[:46], dh[48:])
    dy[63] = dh[47] * 1000000.0
    dy[50], dy[51] = (qao - v[7], v[7] - qp.sum())
    dy[52:56] = qp - qv
    dy[56], dy[57] = (qv.sum() - qvc, (psa - pper - 0.06 * v[7]) / 0.00022)
    dy[58:63] = np.array([qrv - v[12],
        v[12] - qpal - qps,
        qpal - qpc,
        qpc + qps - qpv,
        (ppa - ppal - 0.023 * v[12]) / 0.00018])
    # 65 observations: source 0:4, flows 4:10, cardiac nodes 10:14; see OBS_NAMES.
    volumes = compute_blood_volume_totals(y)
    obs = np.empty(65)
    obs[:4] = src / MMHG_PA
    obs[4:10] = np.array([qvc, qpv, qao, qrv, qt, qm])
    obs[10:14] = node[:4] / MMHG_PA
    obs[14], obs[15] = (c[7] / MMHG_PA, y[:4].sum() * 1000000.0)
    obs[16:24] = node_area
    obs[24:27] = np.array([psa, pper, ptv])
    obs[27:31] = lung
    obs[31:35] = pven
    obs[35:37] = np.array([v[7], v[12]])
    obs[37:41], obs[41:45] = (qp, qv)
    obs[45:48] = np.array([qpal, qpc, qps])
    obs[48:51] = volumes
    obs[51] = volumes.sum()
    # Independent mass/port residuals; do not mask failures by parameter changes.
    obs[52] = dy[:4].sum() * 1000000.0 - (qvc + qpv - qao - qrv)
    obs[53] = dy[50:57].sum() - (qao - qvc)
    obs[54] = dy[58:62].sum() - (qrv - qpv)
    obs[55] = ptv - node[0] / MMHG_PA - rtv * qvc
    obs[56] = ppv - pv_source - zpv * (qpc + qps - qpv)
    # Count external load once; record pericardial+Ppl separately; PuVe source is 61.
    obs[57:61] = np.array([ppl, pa, va, c[7] / MMHG_PA + ppl])
    obs[61:65] = np.array([pv_source, dy[63], zpv, pv_compliance])
    return (dy, obs)


@njit(cache=True)
def compute_partition_net_flows(o):
    """Partition net inflows [mL/s], ordered heart/systemic/pulmonary.
    Integrate boundary flows independently to check inventory changes and conservation.
    """
    return np.array([o[4] + o[5] - o[6] - o[7], o[6] - o[4], o[7] - o[5]])


@njit(cache=True)
def integrate_cardiopulmonary_rk4(y,
    t0,
    dt,
    count,
    save_every,
    pack,
    p,
    delay,
    drive,
    drive_dt,
    fixed,
    mode):
    """Fixed-step classical RK4; the original heart relaxation law always receives the same dt.
    Return final_state, rows, checks; rows has 130 columns: time, 64 states, 65 observations.
    Checks: total drift mL, partition integration error mL, instant residual mL/s, port residual mmHg.
    """
    rows = np.empty((count // save_every + 1, 130))
    position = 0
    v0 = compute_blood_volume_totals(y)
    integrated = np.zeros(3)
    checks = np.zeros(4)
    # Check each step and RK4 stages; output sampling does not replace internal checks.
    for i in range(count + 1):
        t = t0 + i * dt
        k1, o1 = evaluate_cardiopulmonary_derivatives(t,
            y,
            dt,
            pack,
            p,
            delay,
            drive,
            drive_dt,
            fixed,
            mode)
        if i % save_every == 0:
            rows[position, 0] = t
            rows[position, 1:65] = y
            rows[position, 65:] = o1
            position += 1
        v = compute_blood_volume_totals(y)
        checks[0] = max(checks[0], abs(v.sum() - v0.sum()))
        checks[1] = max(checks[1], np.max(np.abs(v - v0 - integrated)))
        checks[2] = max(checks[2], np.max(np.abs(o1[52:55])))
        checks[3] = max(checks[3], np.max(np.abs(o1[55:57])))
        if i == count:
            break
        k2, o2 = evaluate_cardiopulmonary_derivatives(t + dt / 2,
            y + dt * k1 / 2,
            dt,
            pack,
            p,
            delay,
            drive,
            drive_dt,
            fixed,
            mode)
        k3, o3 = evaluate_cardiopulmonary_derivatives(t + dt / 2,
            y + dt * k2 / 2,
            dt,
            pack,
            p,
            delay,
            drive,
            drive_dt,
            fixed,
            mode)
        k4, o4 = evaluate_cardiopulmonary_derivatives(t + dt,
            y + dt * k3,
            dt,
            pack,
            p,
            delay,
            drive,
            drive_dt,
            fixed,
            mode)
        for obs in (o2, o3, o4):
            checks[2] = max(checks[2], np.max(np.abs(obs[52:55])))
            checks[3] = max(checks[3], np.max(np.abs(obs[55:57])))
        # Integrate partition boundary flows independently with the same RK4 weights.
        integrated += (
            dt
            * (compute_partition_net_flows(o1) + 2 * compute_partition_net_flows(o2) + 2 * compute_partition_net_flows(o3) + compute_partition_net_flows(o4))
            / 6
        )
        y = y + dt * (k1 + 2 * k2 + 2 * k3 + k4) / 6
    return (y, rows, checks)
# Compatibility aliases; active code uses the descriptive names above.
thoracic_vein = evaluate_thoracic_vein
full_heart_state = expand_coupled_heart_state
pv_mechanics = evaluate_pulmonary_vein_mechanics
boundary_at = sample_respiratory_boundary
blood_volumes = compute_blood_volume_totals
rhs = evaluate_cardiopulmonary_derivatives
_nets = compute_partition_net_flows
advance = integrate_cardiopulmonary_rk4
