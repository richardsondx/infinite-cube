"""Rebuild Surface Lab offline or print one instrument's calculation."""
import argparse
import json
from pathlib import Path

from .seam import binary
from .spectrum import su2
from .twins import twins


def render():
    root = Path(__file__).parent
    data = dict(binary=[binary(i) for i in range(16)],
                group=[su2(i) for i in range(1, 7)], twin_bins=twins())
    return (root / 'template.html').read_text(encoding='utf8').replace(
        'DATA_HERE', json.dumps(data, separators=(',', ':')))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('action', choices=['seam', 'spectrum', 'twins', 'build'])
    parser.add_argument('--mask', type=int, choices=range(16), default=15)
    parser.add_argument('--beta', type=int, choices=range(1, 7), default=2)
    args = parser.parse_args()
    if args.action == 'build':
        Path(__file__).with_name('index.html').write_text(render(), encoding='utf8')
        return
    if args.action == 'seam':
        result = dict(side_mask=args.mask, binary_residuals=binary(args.mask),
                      cube_interval_1e_minus_15=su2(args.beta)['interval']
                      if args.mask == 15 else [0, 0])
    elif args.action == 'spectrum':
        result = su2(args.beta)
    else:
        result = dict(verified_bins=twins(), covariance=['1/2', '-1/2'])
    print(json.dumps(result, indent=2))


if __name__ == '__main__':
    main()
