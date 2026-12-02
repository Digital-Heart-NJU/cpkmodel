"""原P2SVar/SVar2P/P2SVarDot的逐元素变换；对项目70个CV态排列。

只改变积分坐标，不裁剪、投影或归一化血量。C/Lsi仍按原物理值推进。
"""
import numpy as np
from numba import njit


@njit(cache=True)
def encode(state, qref, period):
    out = state.copy()
    out[:22] = np.log(state[:22])
    out[22] = np.arcsinh(state[22]/(qref*period))
    out[23] = np.log(state[23])
    out[64:70] = np.arcsinh(state[64:70]/qref)
    return out


@njit(cache=True)
def decode(state, qref, period):
    out = state.copy()
    out[:22] = np.exp(state[:22])
    out[22] = qref*period*np.sinh(state[22])
    out[23] = np.exp(state[23])
    out[64:70] = qref*np.sinh(state[64:70])
    return out


@njit(cache=True)
def derivative(state, physical_derivative, qref, period):
    out = physical_derivative.copy()
    out[:22] = physical_derivative[:22]/state[:22]
    vref = qref*period
    out[22] = (physical_derivative[22]/vref)/np.sqrt(1+(state[22]/vref)**2)
    out[23] = physical_derivative[23]/state[23]
    out[64:70] = (physical_derivative[64:70]/qref)/np.sqrt(1+(state[64:70]/qref)**2)
    return out
