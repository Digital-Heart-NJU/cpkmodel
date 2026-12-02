"""CLI entry point: configure on-drive caches, load the model, then simulate."""
from .runtime import configure_runtime_directories
# Configure caches before scientific imports; preserve this order.
configure_runtime_directories()
import argparse
import json
from .model import run_simulation


def main():
    """Parse CLI arguments, call the standalone model entry point and print JSON results."""
    parser = argparse.ArgumentParser(description='运行当前64状态Munneke/K2021心肺血流动力学模型')
    parser.add_argument('--duration', type=float, default=0.85)
    parser.add_argument('--dt-us', type=float, default=31.25)
    parser.add_argument('--out')
    parser.add_argument('--checkpoint')
    parser.add_argument('--no-plot', action='store_true')
    args = parser.parse_args()
    result = run_simulation(args.duration, args.dt_us, args.out, args.checkpoint, args.no_plot)
    print(json.dumps(result, ensure_ascii=False, indent=2))
if __name__ == '__main__':
    main()
