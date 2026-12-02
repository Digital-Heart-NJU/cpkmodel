"""独立参数与初态；仅从本项目读取，不访问原心肺肾工程。"""
import json
from pathlib import Path

from .circulation.parameters import load_reference_parameters

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT/'data'
SEED = DATA/'native_seed.json'
PA = 133.322368
PERIOD = .85
DT = 50e-6
CLOCK_TOL_S = 1e-9
PORTS = ('SyVen', 'PuVen', 'SyArt', 'PuArt')
CONNECTORS = ('SyVenRa', 'PuVenLa', 'LvSyArt', 'RvPuArt', 'RaRv', 'LaLv')
CHAMBERS = ('Ra', 'La', 'TriSeg.cLv', 'TriSeg.cRv')
WALLS = ('Ra.wRa', 'La.wLa', 'TriSeg.wLv', 'TriSeg.wSv', 'TriSeg.wRv')
PATCHES = ('pRa0', 'pLa0', 'pLv0', 'pSv0', 'pRv0')
HEART = 'Thorax.Peri'


def read_json(path):
    return json.loads(Path(path).read_text(encoding='utf-8'))


def load_parameters():
    return read_json(DATA/'config.json')


def load_initial():
    return read_json(DATA/'initial_state.json')


def vascular_parameters():
    return load_reference_parameters()
