"""整搏离线参考会重新计算Python轨迹，不只读取先前通过标记。"""
from pathlib import Path
import runpy


def test_independent_matlab_whole_beat(tmp_path,monkeypatch):
    monkeypatch.setenv('CPMODEL_VERIFICATION_OUT',str(tmp_path))
    script=Path(__file__).resolve().parents[1]/'verification/original_consistency/verify_trajectory.py'
    result=runpy.run_path(str(script))
    assert result['report']['passed'] is True
