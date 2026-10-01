"""python -m NACraft.filter --help (no design/model imports)."""
import argparse
import json
from .pipeline import evaluate, predict


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    sub = parser.add_subparsers(dest='action', required=True)
    pre = sub.add_parser('predict', help='All predictors; output AF3-ready SS-pass manifest')
    pre.add_argument('--input', required=True)
    pre.add_argument('--config', required=True)
    pre.add_argument('--output', required=True)
    pre.add_argument('--polymer-type', choices=['rna', 'dna'], required=True)
    pre.add_argument('--target', default='')
    post = sub.add_parser('evaluate', help='Complex contacts first, then AF3 confidence and ranking')
    post.add_argument('--predictions', required=True)
    post.add_argument('--metrics', required=True)
    post.add_argument('--output', required=True)
    post.add_argument('--structure-root')
    post.add_argument('--structure-column', default='model_relpath')
    post.add_argument('--iptm-column', default='max_pair_iptm')
    post.add_argument('--plddt-column', default='rna_plddt')
    post.add_argument('--plddt-scale', type=float, choices=[1.0, 100.0], default=1.0)
    post.add_argument('--min-iptm', type=float, default=0.0)
    post.add_argument('--min-plddt', type=float, default=0.5)
    post.add_argument('--required-seeds', type=int, default=5)
    post.add_argument('--max-target-rmsd', type=float,
                      help='Strict RMSD upper bound in angstrom; OGA defaults to 5')
    post.add_argument('--na-chain')
    post.add_argument('--protein-chains', nargs='+')
    args = vars(parser.parse_args())
    action = args.pop('action')
    if action == 'predict':
        args['input_path'] = args.pop('input')
        args['config_path'] = args.pop('config')
        record = predict(**args)
        print(json.dumps({'all_predictions_complete': record['all_predictions_complete'],
                          'candidates': len(record['candidates']), 'predictors': record['predictors']}, indent=2))
        return 0 if record['all_predictions_complete'] else 2
    args['predictions_path'] = args.pop('predictions')
    args['metrics_path'] = args.pop('metrics')
    summary = evaluate(**args)
    print(json.dumps(summary, indent=2))
    return 2 if any(summary['status_counts'].get(s, 0)
                    for s in ('error', 'prediction_incomplete')) else 0


if __name__ == '__main__':
    raise SystemExit(main())
