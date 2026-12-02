"""固定2409原生库加载；不安装、不替换已有环境中的软件。"""
import hashlib
from pathlib import Path
import platform
import sys

from .settings import ROOT

DLL_SHA = 'b69aecca91eb284167020393cf568c933d192de682c989ba9a01b389b84d9298'


class NativeLibrary:
    def __init__(self):
        if platform.system() != 'Windows' or sys.maxsize <= 2**32:
            raise RuntimeError('该固定 CircAdapt DLL 需要64位 Windows Python')
        vendor = ROOT/'third_party/native2409'
        dll = vendor/'circadapt/CircAdapt.dll'
        if hashlib.sha256(dll.read_bytes()).hexdigest() != DLL_SHA:
            raise ValueError('原生 DLL 身份不符')
        if 'circadapt' in sys.modules:
            if Path(sys.modules['circadapt'].__file__).resolve().parent != dll.parent.resolve():
                raise ValueError('当前进程已加载另一份 CircAdapt，请使用独立 Python 进程运行')
        elif str(vendor) not in sys.path:
            sys.path.insert(0, str(vendor))
        import circadapt
        if circadapt.__version__ != '2409':
            raise ValueError('原生包装器版本不符')
        self.lib = circadapt
        self.identity = dict(version='2409', dll_sha256=DLL_SHA, dll_path=str(dll),
                             wrapper_path=str(Path(circadapt.__file__).resolve()))
