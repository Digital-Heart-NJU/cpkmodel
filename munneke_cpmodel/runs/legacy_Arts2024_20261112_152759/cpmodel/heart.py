"""Arts2024 心肌—五壁心脏方程的直接数值实现。

逐式移植 CircAdaptXC07（d8bebc1c）的 SarcSf、WallLinearA2T、
ChamberV2p、TriSegV2p、Wall2SarcDot/SarcDot、pBag、pNodeVDot、
ValveqDot。仅固定正常传导；外围四端口为给定压力边界。内部采用 SI，
Lsi/Ls 沿用源码的微米单位。这里不加载 DLL，也不调用 MATLAB。
"""
from pathlib import Path
import json

import numpy as np
from .settings import PA

MMHG_PA = PA
PATCH_NAMES = ('La', 'Ra', 'Lv', 'Sv', 'Rv')
CHAMBER_NAMES = ('Ra', 'La', 'Lv', 'Rv')
FLOW_NAMES = ('SyVenRa', 'PuVenLa', 'LvSyArt', 'RvPuArt', 'RaRv', 'LaLv')
# Nodes: Ra La Lv Rv | TV PV SA PA. Valve order follows FLOW_NAMES.
PROX = np.array([4, 5, 2, 3, 0, 1])
DIST = np.array([0, 1, 6, 7, 3, 2])
INCIDENCE = np.zeros((8, 6))
INCIDENCE[PROX, np.arange(6)] = -1.
INCIDENCE[DIST, np.arange(6)] = 1.


def cap_height(volume_over_pi_radius_cubed):
    """VdPi2X 的稳定等价式；避免负体积时 Q-1/Q 的消减误差。"""
    return 2*np.sinh(np.arcsinh(3*np.asarray(volume_over_pi_radius_cubed))/3)


def sarc_sf(patch, xb, lsi):
    hi = lsi/2
    efi = np.log(hi)
    defse = patch['hSe']/hi
    exb = xb*hi**2*patch['SfA']/patch['hSe']
    sfecm_iso = np.exp(patch['kP']*(efi+defse))*patch['SfP']
    eecm = sfecm_iso*patch['kP']
    sfecm = sfecm_iso-eecm*defse
    return sfecm, exb+eecm


def wall_linear(patch, ap_dead, xb, lsi):
    sf, stiffness = sarc_sf(patch, xb, lsi)
    hi = lsi/2
    ap = hi**2*patch['ApRef']
    ap0 = ap*np.exp(-2*sf/stiffness)
    sf_iso = sf+(patch['hSe']/hi)*stiffness
    dadt = 4*ap**2/((stiffness-2*sf_iso)*patch['VWall'])
    return {'Sf0': sf, 'DSfDEf': stiffness, 'Ap0': ap0,
            'DADT': dadt, 'Aw0': ap_dead+ap0}


def chamber_geometry(volume, vwall, aw0, dadt, rho, p0):
    volume = np.maximum(0, volume)
    vm = volume+.5*vwall
    cm = (4*np.pi/(3*vm))**(1/3)
    aw = 4*np.pi/cm**2
    # Only the chamber's local compliance receives buckling correction.
    compliance = dadt*np.exp(100*np.maximum(0, 1-aw/aw0))
    tension = (aw-aw0)/compliance
    pressure = 2*cm*tension-.1*p0*np.maximum(0, .5/np.maximum(volume/vwall, .1)-1)**2
    area = vm/(2*vm**(1/3))
    impedance = .5*np.sqrt(rho/(np.abs(area)**1.5*compliance))
    return {'Aw': aw, 'Cm': cm, 'T': tension, 'pTrans': pressure,
            'A': area, 'Z': impedance, 'DADT_buckled': compliance}


def triseg_geometry(vl_cavity, vr_cavity, vs0, ys0, vwall, aw0, dadt, rho, p0, dt):
    """源码单次 DvDp 牛顿修正、限幅及 Tau=dt；不改成收敛求解器。"""
    vwl = .5*(vwall[0]+vwall[1])
    vwr = .5*(vwall[1]+vwall[2])
    vl, vr = vl_cavity+vwl, vr_cavity+vwr
    a_ref = np.pi*ys0**2
    v = np.array([vs0-vl, vs0, vs0+vr])/(a_ref*ys0)
    a0 = aw0/a_ref
    dtda = a_ref/dadt
    x = cap_height(v)
    xx = x*x
    rr = 1+xx
    rr2 = rr*rr
    tension = np.maximum(0, (rr-a0)*dtda)
    av = 4*x/rr
    ap = (1-xx)/rr
    avv = 8*ap/rr2
    avp = -2*av/rr2
    app = 3*v*av/rr2
    fv = np.sum(tension*av)
    fp = np.sum(tension*ap)
    fvv = np.sum(dtda*av**2+tension*avv)
    fvp = np.sum(dtda*av*ap+tension*avp)
    fpp = np.sum(dtda*ap**2+tension*app)
    det = fvv*fpp-fvp*fvp
    dv = -(fv*fpp-fp*fvp)/det
    dp = -(-fv*fvp+fp*fvv)/det
    vs = vs0+np.pi*ys0**3*dv
    ys = ys0+.5*ys0*dp
    al, ass, ar = aw0
    f1 = 1.08
    ylo = np.sqrt(ass/(1+ass/min(al, ar))/np.pi)/f1
    yhi = f1*np.sqrt(ass/(1+ass/(max(al, ar)*f1*f1))/np.pi)
    vlo = -f1**3*(2*np.pi/3)*(al/(2*np.pi))**1.5+vl
    vhi = f1**3*(2*np.pi/3)*(ar/(2*np.pi))**1.5-vr
    ys = max(ylo, min(yhi, ys))
    vs = max(vlo, min(vhi, vs))
    a_ref = np.pi*ys**2
    v = np.array([vs-vl, vs, vs+vr])/(a_ref*ys)
    x = cap_height(v)
    rr = x*x+1
    tension = np.maximum(0, (rr-aw0/a_ref)/(dadt/a_ref))
    aw = a_ref*rr
    cm = (2*x/rr)/ys
    ptrans_wall = 2*cm*tension
    # Source uses VL+VWL here although VL already contains VWL. Preserve it.
    vm = np.array([vl+vwl, vr+vwr])
    area = vm/(2*vm**(1/3))
    impedance = np.sqrt(rho/(4*dadt[[0, 2]]*np.abs(area)**1.5))
    vnlo = np.maximum(.1, np.array([vl, vr])/np.array([vwl, vwr])-1)
    dp_lo = .2*p0*np.maximum(0, .3/vnlo-1)**2
    pressure = np.array([-ptrans_wall[0], ptrans_wall[2]])-dp_lo
    return {'Aw': aw, 'Cm': cm, 'T': tension, 'A': area, 'Z': impedance,
            'pTrans': pressure, 'wall_pTrans': ptrans_wall-np.mean(ptrans_wall),
            'VS': vs, 'YS': ys, 'VDot': (vs-vs0)/dt, 'YDot': (ys-ys0)/dt}


def _s2x(z):
    p = np.exp(-z)
    q = 1+p+np.sqrt(p*(p+2))
    return -q-np.log(p*q), q


def _x2s(x):
    a = 7.
    zlo = np.log(4/a)+np.arcsinh(x/a+1)
    weight = (np.tanh(.83*(x+1))+1)/2
    zhi = x+1+np.exp(-x)
    z = np.sqrt((zhi-zlo)**2+2)*weight+zlo
    for _ in range(5):
        xz, dxdz = _s2x(z)
        z = z+(x-xz)/dxdz
    return z


@np.errstate(over='ignore', invalid='ignore', divide='ignore', under='ignore')
def _s2ca(patch, xb, hs, length):
    lxb = length*xb
    st = .5*(lxb+np.sqrt(lxb*lxb+.25))
    hbeff = np.maximum(patch['hBare'], hs-patch['hAct'])
    hd = (patch['hMyo']-patch['hBare'])*patch['fD']
    hov = patch['hMyo']-np.maximum(hbeff, hs-patch['hAct'])
    hc = np.maximum(.1, hov-hd)
    gtit = length*hs**patch['gTit']/patch['hRef']
    hd, hc = hd*gtit, hc*gtit
    st = np.minimum(st, hc+hd-1)
    s1 = st
    s4 = _x2s(_s2x(_x2s(_s2x(s1)[0]-hc)-patch['LnbC'])[0]-hd)
    err0 = st-s1+s4+patch['LnbC']
    s10 = s1
    s1 = st+s4
    for _ in range(2):
        # Preserve sequential s2/s3/s4 evaluation and use final s4, as MATLAB.
        s2 = _x2s(_s2x(s1)[0]-hc)
        s3 = s2-patch['LnbC']
        s4 = _x2s(_s2x(s3)[0]-hd)
        err = st-s1+s4+patch['LnbC']
        de = err0-err
        n = de*de+2e-5
        w0 = (1e-5+err0*de)/n
        w1 = (1e-5-err*de)/n
        s1a = w0*s1+w1*s10
        s10, err0, s1 = s1, err, s1a
    # MATLAB max omits NaN. Original X2S can overflow and yield NaN even for
    # PNew states; its max(1e-6,-s4) then returns 1e-6. Stabilizing X2S itself
    # changes the fixed-iteration algorithm's Ca and is NOT equivalent.
    u = np.fmax(1e-6, -s4)
    lnca = -(u+np.log(2-np.exp(-u)))/1.65
    return np.exp(np.minimum(1., np.maximum(-3., lnca)))


def sarc_dot(patch, material, tension, xb, lsi, t, tdep, period, period_ref, dt):
    # Patch.DADT, not the locally buckled chamber compliance.
    ap = material['Ap0']+tension*material['DADT']
    ef = .5*np.log(ap/patch['ApRef'])
    tc_scale = 2*period/period_ref
    vmx = patch['vMx']*tc_scale**patch['avMx']
    tauca = patch['TauCa']*tc_scale**patch['aTauCa']
    cas = patch['CaS']*tc_scale**patch['aCaS']
    cad = patch['CaD']*tc_scale**patch['aCaD']
    ycas = patch['YCaS']*tc_scale**patch['aYCaS']
    ycad = patch['YCaD']*tc_scale**patch['aYCaD']
    t1, t2 = tdep
    tc = t-t1+(t > t2)*(t1-t2)
    hi = lsi/2
    efi = np.log(hi)
    efmin = efi-material['Sf0']/material['DSfDEf']
    efs = np.maximum(ef, efmin)
    hs = np.exp(efs)
    sf = material['Sf0']+(efs-efi)*material['DSfDEf']
    length = .2*np.logaddexp(0., ((hs-hi)/patch['hSe'])/.2)
    ca = _s2ca(patch, xb, hs, length)
    pulse_t = np.maximum(0., tc/tauca)
    fu = (t > 0)*np.exp(-np.logaddexp(0., -10*(1-pulse_t)))
    qca = ((cad-ca)*ycad+(cas-ca)*ycas*fu)
    qca = qca/(np.exp(-.5*xb)+20*np.exp(-20*xb)+1)
    y1 = .5*qca
    y2 = -.3*xb/dt
    xbdot = y1+y2+np.sqrt((y1-y2)**2+.01)
    return {'XbDot': xbdot, 'LsiDot': 2*(length-1)*vmx, 'Ca': ca,
            'Ls': 2*hs, 'Sf': sf, 'Ap': ap, 'Ef': ef, 'L': length}


def valve_derivative(q, node_pressure, node_area, aopen, aleak, length, rho, dt):
    drop = node_pressure[PROX]-node_pressure[DIST]
    amax = np.maximum(aopen, aleak)
    aprox = node_area[PROX]-amax
    adist = node_area[DIST]-amax
    limit = np.maximum(aprox, adist)
    aopen, aleak = np.minimum(aopen, limit), np.minimum(aleak, limit)
    signq = np.sign(q)
    avd2 = .5*(aopen-aleak)
    asd2 = .5*(aopen+aleak)
    velocity = .5*q/(signq*avd2+asd2)
    z = np.maximum(0., drop*velocity/(1e-3*rho))*signq+2*avd2/asd2
    area = avd2*np.tanh(z)+asd2
    ads = np.maximum(area, .5*((adist+aprox)-signq*(adist-aprox)))
    aux = .78*(1/area-1/ads)**2
    resistance = rho*np.abs(q)*aux
    len1 = np.sqrt(length**2+area+(dt*q/area)**2)
    inertia = 1.33*rho*len1/area
    return (drop-q*resistance)/inertia


class ArtsHeart:
    """单Patch五壁、四腔22态；每次evaluate只依赖显式输入。"""

    def __init__(self, parameters_path=None):
        path = Path(parameters_path) if parameters_path else Path(__file__).resolve().parents[1]/'data/arts2024_parameters.json'
        self.parameters = json.loads(path.read_text(encoding='utf-8-sig'))
        self.patch = {k: np.asarray(v, dtype=float) for k, v in self.parameters['patch'].items()
                      if isinstance(v, (int, float, list))}
        self.ap_dead = np.asarray(self.parameters['wall']['ApDead'], dtype=float)
        self.valve = {k: np.asarray(self.parameters['valve'][k], dtype=float)
                      for k in ('AOpen', 'ALeak', 'Len')}
        self.port_area = np.asarray(self.parameters['port_area_m2'], dtype=float)
        general = self.parameters['general']
        self.period_s = float(general['period_s'])
        self.period_ref_s = float(general['reference_period_s'])
        self.rho = float(general['rho_b'])
        self.p0 = float(general['p0'])
        self.tdep = np.asarray(self.parameters['timings']['tDep'], dtype=float)

    def initial_state(self, chamber_volumes_ml=None):
        initial = self.parameters['initial']
        volume = np.asarray(initial['chamber_volume_m3'], dtype=float)
        if chamber_volumes_ml is not None:
            volume = np.asarray(chamber_volumes_ml, dtype=float)*1e-6
        state = np.r_[volume, initial['triseg_volume_m3'], initial['junction_radius_m'],
                      initial['Xb'], initial['Lsi'], initial['flow_m3_s']].astype(float)
        self._validate_state(state)
        return state

    @staticmethod
    def _validate_state(state):
        if state.shape != (22,) or not np.isfinite(state).all():
            raise ValueError('Arts心脏需要22维有限物理状态')
        if np.any(state[:4] <= 0) or state[5] <= 0 or np.any(state[6:11] < 0) or np.any(state[11:16] <= 0):
            raise ValueError('心腔容积、交界半径和Lsi须正，Xb须非负')

    def evaluate(self, t, state, port_pressure_mmhg, pleural_mmhg, dt):
        state = np.asarray(state, dtype=float)
        self._validate_state(state)
        port_pressure = np.asarray(port_pressure_mmhg, dtype=float)*MMHG_PA
        if port_pressure.shape != (4,) or not np.isfinite(port_pressure).all():
            raise ValueError('四端口压力须为有限的TV/PV/SA/PA数组')
        if not np.isfinite([t, pleural_mmhg, dt]).all() or dt <= 0:
            raise ValueError('时间、胸膜压和正步长须有限')
        volume, xb, lsi, q = state[:4], state[6:11], state[11:16], state[16:22]
        material = wall_linear(self.patch, self.ap_dead, xb, lsi)
        atria = chamber_geometry(volume[[1, 0]], self.patch['VWall'][:2],
                                 material['Aw0'][:2], material['DADT'][:2], self.rho, self.p0)
        tri = triseg_geometry(volume[2], volume[3], state[4], state[5], self.patch['VWall'][2:],
                               material['Aw0'][2:], material['DADT'][2:], self.rho, self.p0, dt)
        tension = np.r_[atria['T'], tri['T']]
        sarc = sarc_dot(self.patch, material, tension, xb, lsi, t, self.tdep,
                        self.period_s, self.period_ref_s, dt)
        bag = self.parameters['bag']
        pericardial = ((volume.sum()+self.patch['VWall'].sum())/bag['VRef'])**bag['k']*bag['pAdapt']
        external = pericardial+pleural_mmhg*MMHG_PA
        source = np.r_[atria['pTrans'][[1, 0]], tri['pTrans']]+external
        impedance = np.r_[atria['Z'][[1, 0]], tri['Z']]
        cavity_area = np.r_[atria['A'][[1, 0]], tri['A']]
        net_inflow = INCIDENCE[:4]@q
        # pNodeVDot elimination: one chamber source per heart node; ideal
        # external pressure clamps replace the complete source ArtVen/Tube network.
        pressure = source+impedance*net_inflow
        node_pressure = np.r_[pressure, port_pressure]
        opening_area = np.maximum(self.valve['AOpen'], self.valve['ALeak'])
        node_area = np.r_[cavity_area, self.port_area]+np.abs(INCIDENCE)@opening_area
        qdot = valve_derivative(q, node_pressure, node_area, self.valve['AOpen'],
                                self.valve['ALeak'], self.valve['Len'], self.rho, dt)
        derivative = np.r_[net_inflow, tri['VDot'], tri['YDot'], sarc['XbDot'], sarc['LsiDot'], qdot]
        if not np.isfinite(derivative).all():
            raise FloatingPointError('Arts2024方程产生非有限导数；未裁剪或调参')
        return {'derivative': derivative, 'pressure_mmhg': pressure/MMHG_PA,
                'source_pressure_mmhg': source/MMHG_PA, 'volume_ml': volume*1e6,
                'flow_ml_s': q*1e6, 'Xb': xb.copy(), 'Lsi': lsi.copy(), 'Ca': sarc['Ca'],
                'sarcomere_length': sarc['Ls'], 'wall_tension_N_m': tension,
                'wall_area_m2': np.r_[atria['Aw'], tri['Aw']],
                'pericardial_pressure_mmhg': pericardial/MMHG_PA,
                'node_area_m2': node_area, 'source_impedance_pa_s_m3': impedance,
                'patch_area_m2': sarc['Ap'], 'patch_stress_pa': sarc['Sf']}
