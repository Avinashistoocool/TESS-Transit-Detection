"""Command-line interface."""
import argparse
from dataclasses import fields
import json
from pathlib import Path
from .data import download_tess, read_csv
from .pipeline import Config, detect_output, run, synthetic


def config_from(path):
    if not path:
        return Config()
    with Path(path).open(encoding='utf-8') as stream:
        data = json.load(stream)
    valid = {f.name for f in fields(Config)}
    unknown = set(data)-valid
    if unknown:
        raise ValueError(f'unknown config fields: {sorted(unknown)}')
    return Config(**data)


def load_curves(args, config):
    if args.command == 'demo':
        return [synthetic(config)]
    if args.csv:
        return [read_csv(args.csv)]
    if args.target:
        return download_tess(args.target, args.sectors, args.author, args.exptime, args.cache)
    raise ValueError('provide --target or --csv (demo does not require either)')


def build_parser():
    parser = argparse.ArgumentParser(description='TESS transit detection and injection–recovery')
    sub = parser.add_subparsers(dest='command', required=True)
    for name in ('detect', 'inject', 'demo'):
        p = sub.add_parser(name, help={'detect':'detect transits','inject':'run injection–recovery','demo':'offline synthetic injection–recovery'}[name])
        p.add_argument('--config', help='JSON configuration (values can be overridden by flags)')
        p.add_argument('--output', default='output', help='output directory')
        p.add_argument('--seed', type=int)
        p.add_argument('--min-period', type=float)
        p.add_argument('--max-period', type=float)
        p.add_argument('--durations', type=float, nargs='+')
        p.add_argument('--snr', type=float)
        p.add_argument('--min-transits', type=int)
        p.add_argument('--min-observed', type=int)
        p.add_argument('--stitch', action='store_true', help='explicitly permit adjacent compatible sectors to be searched jointly')
        p.add_argument('--max-stitch-gap', type=float)
        p.add_argument('--radii', type=float, nargs='+')
        p.add_argument('--periods', type=float, nargs='+')
        p.add_argument('--trials', type=int)
        p.add_argument('--null-trials', type=int)
        p.add_argument('--star-radius', type=float)
        p.add_argument('--star-mass', type=float)
        p.add_argument('--duration', type=float)
        p.add_argument('--exposure', type=float)
        p.add_argument('--integration-samples', type=int)
        p.add_argument('--shape', choices=['box', 'trapezoid'])
        p.add_argument('--frequency-step', type=float)
        p.add_argument('--max-periods', type=int)
        p.add_argument('--bins', type=int)
        p.add_argument('--flatten-window', type=float)
        p.add_argument('--period-tolerance', type=float)
        p.add_argument('--epoch-tolerance', type=float)
        p.add_argument('--odd-even-max', type=float)
        p.add_argument('--no-plots', action='store_true')
        if name != 'demo':
            p.add_argument('--target', help='TIC ID, target name, or coordinates accepted by MAST/lightkurve')
            p.add_argument('--sectors', type=int, nargs='+')
            p.add_argument('--author', default='SPOC')
            p.add_argument('--exptime', type=int, default=120)
            p.add_argument('--cache', help='lightkurve download directory')
            p.add_argument('--csv', help='offline CSV: time,flux,error[,quality,sector,cadence]')
        if name == 'detect':
            p.add_argument('--known', help='JSON known-planet comparison, separate from detection')
    return parser


def main(argv=None):
    parser = build_parser()
    args = parser.parse_args(argv)
    try:
        config = config_from(args.config)
        for field in fields(Config):
            if hasattr(args, field.name) and getattr(args, field.name) is not None:
                setattr(config, field.name, getattr(args, field.name))
        if args.command == 'detect':
            known = None
            if args.known:
                known = json.loads(Path(args.known).read_text(encoding='utf-8'))
            result = detect_output(load_curves(args, config), config, args.stitch, args.output, known)
            for row in result:
                print(f"group {row['group']} sectors={row['sectors']} accepted={row['accepted']} candidate={row['candidate']}")
        else:
            result = run(load_curves(args, config), config, args.stitch, args.output, not args.no_plots)
            print(f"injections={len(result['trials'])} nulls={result['null']['trials']} false_positives={result['null']['false_positives']}")
            for row in result['grid']:
                print(f"R={row['radius']:g} P={row['period']:g}: recovered={row['recovered']}/{row['trials']} observable={row['recovered_observable']}/{row['observable']}")
        print(f'outputs: {Path(args.output).resolve()}')
        return 0
    except (ValueError, RuntimeError, OSError) as exc:
        parser.exit(2, f'error: {exc}\n')


if __name__ == '__main__':
    raise SystemExit(main())
