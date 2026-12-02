"""独立心肺研究项目命令行入口。"""
from .runtime import configure

ROOT = configure()

import argparse
from datetime import datetime
import hashlib
import json
from pathlib import Path


def main():
    parser = argparse.ArgumentParser(description='原生CircAdapt心脏、16血管池与自主呼吸；无肾脏和慢体液反馈')
    parser.add_argument('--beats', type=int, default=2, help='本次新增心搏数，默认2')
    parser.add_argument('--dt-us', type=int, choices=(25, 50), default=50, help='原生时间步长，微秒')
    parser.add_argument('--out', type=Path, help='输出到本项目runs下的新目录')
    parser.add_argument('--resume', action='store_true', help='从--out已有检查点续算')
    parser.add_argument('--check', action='store_true', help='检查文件身份与原生库加载')
    args = parser.parse_args()
    if args.check:
        from .native import NativeLibrary
        manifest_path = ROOT/'manifest.json'
        if manifest_path.is_file():
            expected = json.loads(manifest_path.read_text(encoding='utf-8'))
            for relative, digest in expected.items():
                path = (ROOT/relative).resolve()
                if not path.is_relative_to(ROOT.resolve()) or hashlib.sha256(path.read_bytes()).hexdigest() != digest:
                    raise ValueError('交付文件身份不符：'+relative)
        library = NativeLibrary()
        print(json.dumps(dict(status='通过', identity=library.identity), ensure_ascii=False, indent=2))
        return
    out = args.out or ROOT/'runs'/datetime.now().strftime('run_%Y%m%d_%H%M%S_%f')
    if not out.is_absolute():
        out = ROOT/out
    if not out.resolve().is_relative_to((ROOT/'runs').resolve()):
        parser.error('输出须在本项目runs目录下')
    if args.resume and args.out is None:
        parser.error('续算需要--out指定已有结果目录')
    from .model import simulate
    result = simulate(out, beats=args.beats, dt_us=args.dt_us, resume=args.resume)
    from .plot import plot_results
    plot_results(out)
    print(json.dumps(result, ensure_ascii=False, indent=2))
    print('结果目录：'+str(out))


if __name__ == '__main__':
    main()
