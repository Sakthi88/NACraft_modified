"""Opt-in manifest interface: secondary prediction -> contacts -> AF3 gates."""
import csv
import json
import math
from pathlib import Path

from .contacts import structure_contacts
from .predictors import predict_batch, sha256
from .rules import Rules, analyze_pairs, evaluate_contacts, normalize


def write_csv(path, rows, fields=None):
    fields = fields or list(dict.fromkeys(k for row in rows for k in row))
    with Path(path).open('w', newline='') as handle:
        writer = csv.DictWriter(handle, fieldnames=fields)
        writer.writeheader()
        writer.writerows(rows)


def read_candidates(path, polymer_type, target=''):
    path = Path(path)
    if path.suffix.lower() in ('.fa', '.fasta', '.fna'):
        rows = []
        for line in path.read_text().splitlines():
            if line.startswith('>'):
                rows.append({'candidate_id': line[1:].split()[0], 'sequence': ''})
            elif line.strip():
                if not rows:
                    raise ValueError('FASTA sequence before header')
                rows[-1]['sequence'] += line.strip()
    else:
        with path.open() as handle:
            rows = list(csv.DictReader(handle))
    seen = set()
    for row in rows:
        key = row.get('candidate_id', '')
        if not key or key in seen or any(c.isspace() for c in key) or '>' in key:
            raise ValueError('candidate_id must be unique and FASTA-safe (no whitespace or >)')
        seen.add(key)
        row['sequence'] = normalize(row['sequence'], polymer_type, target)
    if not rows:
        raise ValueError('Empty candidate input')
    return rows


def predict(input_path, config_path, output, polymer_type='rna', target=''):
    polymer_type = str(polymer_type).lower()
    config = json.loads(Path(config_path).read_text())
    rules = Rules(**config.get('rules', {}))
    candidates = read_candidates(input_path, polymer_type, target)
    output = Path(output).resolve()
    output.mkdir(parents=True, exist_ok=False)
    # Identical sequences are predicted once, retaining every candidate identity.
    unique = dict.fromkeys(row['sequence'] for row in candidates)
    seq_to_id = {seq: f'na{i:06d}' for i, seq in enumerate(unique)}
    sequences = {key: seq for seq, key in seq_to_id.items()}
    results = predict_batch(sequences, config, output / 'raw', polymer_type)
    complete = all(r['status'] == 'ok' for r in results.values())
    entries = []
    accepted = []
    for row in candidates:
        analyses = {}
        for method, result in results.items():
            if result['status'] == 'ok':
                analyses[method] = analyze_pairs(row['sequence'],
                    result['pairs'][seq_to_id[row['sequence']]], polymer_type, rules)
        secondary_pass = any(a['secondary_pass'] for a in analyses.values())
        status = 'incomplete' if not complete else (
            'secondary_pass_contact_pending' if secondary_pass else 'secondary_fail')
        entries.append({'candidate': row, 'status': status,
                        'predictor_input_id': seq_to_id[row['sequence']],
                        'secondary_pass': secondary_pass, 'analyses': analyses})
        if complete and secondary_pass:
            accepted.append(row)
    record = {'schema_version': 1, 'polymer_type': polymer_type, 'target': target,
              'rules': rules.to_dict(), 'config': config,
              'input_sha256': sha256(input_path), 'config_sha256': sha256(config_path),
              'all_predictions_complete': complete,
              'predictors': {k: {x: y for x, y in v.items() if x != 'pairs'}
                             for k, v in results.items()}, 'candidates': entries}
    record['filter_source_sha256'] = {p.name: sha256(p) for p in
                                      sorted(Path(__file__).parent.glob('*.py'))}
    if polymer_type == 'dna' and complete:
        record['dna_parameter_sha256'] = sha256(config['rnafold_dna']['dna_parameter_file'])
    if config.get('installation_manifest'):
        manifest = Path(config['installation_manifest'])
        record['installation'] = json.loads(manifest.read_text())
        record['installation_sha256'] = sha256(manifest)
    (output / 'predictions.json').write_text(json.dumps(record, indent=2)+'\n')
    fields = list(candidates[0])
    write_csv(output / 'af3_input_candidates.csv', accepted, fields)
    (output / 'af3_input_candidates.fasta').write_text(''.join(
        f">{row['candidate_id']}\n{row['sequence']}\n" for row in accepted))
    write_csv(output / 'secondary_summary.csv', [
        {'candidate_id': e['candidate']['candidate_id'], 'sequence': e['candidate']['sequence'],
         'status': e['status'], 'secondary_pass': e['secondary_pass'],
         'passing_predictors': ';'.join(k for k, a in e['analyses'].items() if a['secondary_pass'])}
        for e in entries])
    summary = {'candidates': len(candidates), 'unique_sequences': len(sequences),
               'all_predictions_complete': complete, 'af3_input_candidates': len(accepted),
               'predictor_pass_counts': {method: sum(
                   e['analyses'].get(method, {}).get('secondary_pass', False) for e in entries)
                   for method in results},
               'status_counts': {status: sum(e['status'] == status for e in entries)
                                 for status in sorted({e['status'] for e in entries})}}
    (output / 'summary.json').write_text(json.dumps(summary, indent=2)+'\n')
    return record


def evaluate(predictions_path, metrics_path, output, structure_root=None,
             structure_column='model_relpath', iptm_column='max_pair_iptm',
             plddt_column='rna_plddt', min_iptm=0.0, min_plddt=0.5,
             plddt_scale=1.0, na_chain=None, protein_chains=None,
             required_seeds=5, max_target_rmsd=None):
    """Strict > confidence gates; select highest ipTM among fully passing seeds.

    A sequence-level winner keeps all measurements from that same model. Missing
    structures/predictors/independent seeds cannot turn into final passes.
    """
    if not (0 <= min_iptm <= 1 and 0 <= min_plddt <= 1):
        raise ValueError('Confidence thresholds must be fractions in [0,1]')
    if plddt_scale not in (1.0, 100.0) or required_seeds < 1:
        raise ValueError('plddt_scale must be 1 or 100; required_seeds must be positive')
    record = json.loads(Path(predictions_path).read_text())
    if record.get('target', '').strip().upper() == 'OGA' and max_target_rmsd is None:
        max_target_rmsd = 5.0
    if max_target_rmsd is not None and (not math.isfinite(max_target_rmsd) or max_target_rmsd <= 0):
        raise ValueError('max_target_rmsd must be positive and finite')
    entries = {e['candidate']['candidate_id']: e for e in record['candidates']}
    rules = Rules(**record['rules'])
    output = Path(output).resolve()
    output.mkdir(parents=True, exist_ok=False)
    root = Path(structure_root or Path(metrics_path).resolve().parent)
    with Path(metrics_path).open() as handle:
        metrics = list(csv.DictReader(handle))
    rows, details, seen, observed = [], [], set(), {}
    for original in metrics:
        key = original['candidate_id']
        if key not in entries:
            raise ValueError(f'Metrics candidate absent from predictions: {key}')
        try:
            seed = str(int(original['seed']))
        except (KeyError, ValueError, TypeError):
            raise ValueError('AF3 seed must be a nonnegative integer') from None
        if int(seed) < 0 or (key, seed) in seen:
            raise ValueError('Need one unambiguous model row per candidate and independent seed')
        seen.add((key, seed))
        observed.setdefault(key, set()).add(seed)
        entry = entries[key]
        seq = entry['candidate']['sequence']
        row = dict(original, filter_status='', filter_pass=False)
        row['seed'] = seed
        row['sequence'] = seq
        detail = {'candidate_id': key, 'seed': seed}
        try:
            if original.get('sequence') and normalize(original['sequence'], record['polymer_type']) != seq:
                raise ValueError('Metrics sequence differs from predicted sequence')
            if not record['all_predictions_complete']:
                row['filter_status'] = 'prediction_incomplete'
            elif not entry['secondary_pass']:
                row['filter_status'] = 'secondary_fail'
            elif not original.get(structure_column):
                row['filter_status'] = 'contact_pending'
            else:
                path = Path(original[structure_column])
                path = path if path.is_absolute() else root / path
                if not path.is_file():
                    raise FileNotFoundError(path)
                digest = sha256(path)
                if original.get('model_sha256') and digest != original['model_sha256']:
                    raise ValueError('Model digest does not match metrics provenance')
                contact = structure_contacts(path, seq, record['polymer_type'],
                          rules.contact_distance_angstrom, na_chain, protein_chains)
                detail.update(structure_path=str(path), model_sha256=digest, contacts=contact)
                assessed = {method: evaluate_contacts(a, contact['contacting_positions'], rules)
                            for method, a in entry['analyses'].items()}
                detail['predictors'] = assessed
                passing = [m for m, a in assessed.items() if a['filter_pass']]
                row['structure_filter_predictors'] = ';'.join(passing)
                row['contacting_nt'] = len(contact['contacting_positions'])
                if not passing:
                    row['filter_status'] = 'structure_filter_fail'
                else:
                    iptm = float(original[iptm_column])
                    plddt = float(original[plddt_column]) / plddt_scale
                    if not all(math.isfinite(v) and 0 <= v <= 1 for v in (iptm, plddt)):
                        raise ValueError('Invalid confidence value/scale')
                    row.update(filter_iptm=iptm, filter_plddt=plddt)
                    row['filter_pass'] = iptm > min_iptm and plddt > min_plddt
                    row['filter_status'] = 'pass' if row['filter_pass'] else 'af3_confidence_fail'
                    if max_target_rmsd is not None:
                        rmsd = float(original['target_RMSD'])
                        if not math.isfinite(rmsd) or rmsd < 0:
                            raise ValueError('Invalid target_RMSD')
                        if rmsd >= max_target_rmsd:
                            row.update(filter_pass=False, filter_status='target_rmsd_fail')
        except Exception as exc:
            row.update(filter_pass=False, filter_status='error', filter_error=f'{type(exc).__name__}: {exc}')
        rows.append(row)
        details.append(detail)
    # Report candidates not evaluated at all (do not silently disappear).
    for key in entries.keys() - observed.keys():
        rows.append({'candidate_id': key, 'sequence': entries[key]['candidate']['sequence'],
                     'filter_status': 'af3_pending', 'filter_pass': False})
    winners = {}
    for row in rows:
        key = row['candidate_id']
        row['observed_seeds'] = len(observed.get(key, set()))
        if row['filter_pass'] and row['observed_seeds'] != required_seeds:
            row.update(filter_status='seed_count_incomplete', filter_pass=False)
        if row['filter_pass']:
            old = winners.get(key)
            if old is None or float(row['filter_iptm']) > float(old['filter_iptm']):
                winners[key] = row
    ranked = sorted(winners.values(), key=lambda r: (-float(r['filter_iptm']), r['candidate_id']))
    write_csv(output / 'all_seed_decisions.csv', rows)
    fields = list(dict.fromkeys(k for row in rows for k in row))
    write_csv(output / 'ranked_candidates.csv', ranked, fields)
    (output / 'contact_details.json').write_text(json.dumps(details, indent=2)+'\n')
    summary = {'candidates': len(entries), 'metric_rows': len(metrics), 'passed': len(ranked),
               'iptm_column': iptm_column, 'plddt_column': plddt_column,
               'min_iptm_exclusive': min_iptm, 'min_plddt_exclusive': min_plddt,
               'plddt_scale': plddt_scale, 'required_seeds': required_seeds,
               'max_target_rmsd_exclusive': max_target_rmsd,
               'predictions_sha256': sha256(predictions_path), 'metrics_sha256': sha256(metrics_path),
               'status_counts': {s: sum(r['filter_status'] == s for r in rows)
                                 for s in sorted({r['filter_status'] for r in rows})}}
    (output / 'summary.json').write_text(json.dumps(summary, indent=2)+'\n')
    return summary
