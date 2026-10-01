"""Post-implementation regression checks; run under Slurm, not design hosts."""
import argparse
import csv
import json
import os
from pathlib import Path
import tempfile
import unittest

from .pipeline import evaluate, predict, read_candidates, write_csv
from .contacts import structure_contacts
from .predictors import _dot_records
from .rules import Rules, analyze_pairs, evaluate_contacts, normalize, parse_bpseq, parse_ct, parse_dotbracket


class RulesChecks(unittest.TestCase):
    def analysis(self, number=2, flank=2, pairs=3, wobble=False):
        unit = 'G'*pairs + 'AAA' + ('U' if wobble else 'C')*pairs
        seq = 'A'*flank + unit*number + 'A'*flank
        dot = '.'*flank + ('('*pairs + '...' + ')'*pairs)*number + '.'*flank
        return analyze_pairs(seq, parse_dotbracket(dot))

    def test_helix_limits(self):
        for count in range(1, 6):
            self.assertEqual(self.analysis(count)['secondary_pass'], 2 <= count <= 4)
        self.assertEqual(self.analysis(pairs=2)['helix_count'], 0)

    def test_tail_limits(self):
        self.assertTrue(self.analysis(flank=8)['secondary_pass'])
        self.assertFalse(self.analysis(flank=9)['secondary_pass'])

    def test_wobble(self):
        a = self.analysis(wobble=True)
        self.assertTrue(a['secondary_pass'])
        self.assertFalse(analyze_pairs(a['sequence'], a['pairs'], rules=Rules(allow_rna_wobble=False))['secondary_pass'])

    def test_fraction_boundary(self):
        a = self.analysis()
        self.assertFalse(evaluate_contacts(a, [1, 3])['filter_pass'])
        self.assertTrue(evaluate_contacts(a, [1, 3, 4])['filter_pass'])
        self.assertFalse(evaluate_contacts(a, [])['filter_pass'])
        self.assertEqual(evaluate_contacts(a, [1, 1, 3])['contacting_nt'], 2)

    def test_validation(self):
        for sequence, polymer, target in [('A'*79, 'rna', 'OGA'), ('A'*81, 'rna', 'OGA'),
                                         ('ACT', 'rna', ''), ('ACU', 'dna', '')]:
            with self.assertRaises(ValueError):
                normalize(sequence, polymer, target)
        self.assertEqual(len(normalize('A'*80, 'rna', 'OGA')), 80)
        with self.assertRaises(ValueError):
            parse_dotbracket('(()')
        with self.assertRaises(ValueError):
            parse_bpseq('1 G 2\n2 C 0', 'GC')
        with self.assertRaises(ValueError):
            parse_ct('2 title\n1 G 0 2 2 1\n2 U 1 0 1 2', 'GC')
        with self.assertRaises(ValueError):
            Rules(max_helices=1)

    def test_parsers(self):
        self.assertEqual(parse_dotbracket('([)]'), [3, 4, 1, 2])
        self.assertEqual(parse_bpseq('1 G 2\n2 C 1', 'GC'), [2, 1])
        self.assertEqual(parse_ct('2 title\n1 G 0 2 2 1\n2 C 1 0 1 2', 'GC'), [2, 1])
        self.assertEqual(_dot_records('>x\nGGGAAACCC\n(((...))) (-1.2)', {'x': 'GGGAAACCC'})['x'],
                         parse_dotbracket('(((...)))'))

    def test_case_and_dna(self):
        a = self.analysis(wobble=True)
        self.assertTrue(analyze_pairs(a['sequence'], a['pairs'], 'RNA')['secondary_pass'])
        self.assertFalse(analyze_pairs(a['sequence'].replace('U', 'T'), a['pairs'], 'dna')['secondary_pass'])

    def test_missing_structure_and_same_predictor(self):
        a = self.analysis()
        # One predictor passes SS but fails contacts; the other fails SS but has
        # no terminal contact. Combining criteria across methods must not pass.
        b = self.analysis(number=1, flank=0)
        self.assertFalse(any(evaluate_contacts(x, [1])['filter_pass'] for x in (a, b)))
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            record = {'rules': Rules().to_dict(), 'polymer_type': 'rna',
                      'all_predictions_complete': True,
                      'candidates': [{'candidate': {'candidate_id': 'test', 'sequence': a['sequence']},
                                      'secondary_pass': True, 'analyses': {'method': a}}]}
            pred = root/'pred.json'
            pred.write_text(json.dumps(record))
            metrics = root/'metrics.csv'
            write_csv(metrics, [{'candidate_id': 'test', 'seed': i, 'max_pair_iptm': 0.9,
                                 'rna_plddt': 0.8, 'model_relpath': ''} for i in range(5)])
            result = evaluate(pred, metrics, root/'out')
            self.assertEqual(result['passed'], 0)
            self.assertEqual(result['status_counts'], {'contact_pending': 5})

    def test_actual_atom_geometry_and_seed_selection(self):
        import gemmi
        a = self.analysis()
        structure = gemmi.Structure()
        model = gemmi.Model('1')
        rna = gemmi.Chain('A')
        for i, base in enumerate(a['sequence'], 1):
            residue = gemmi.Residue()
            residue.name = base
            residue.seqid = gemmi.SeqId(i, ' ')
            atom = gemmi.Atom()
            atom.name, atom.element = 'P', gemmi.Element('P')
            atom.pos, atom.occ = gemmi.Position(20*i, 0, 0), 1
            residue.add_atom(atom)
            rna.add_residue(residue)
        model.add_chain(rna)
        protein = gemmi.Chain('B')
        for i in (1, 2, 3, 4):
            residue = gemmi.Residue()
            residue.name, residue.seqid = 'ALA', gemmi.SeqId(i, ' ')
            atom = gemmi.Atom()
            atom.name, atom.element = 'CA', gemmi.Element('C')
            atom.pos, atom.occ = gemmi.Position(20*i+5, 0, 0), (0 if i == 2 else 1)
            residue.add_atom(atom)
            protein.add_residue(residue)
        model.add_chain(protein)
        structure.add_model(model)
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            path = root/'complex.pdb'
            structure.write_pdb(str(path))
            contacts = structure_contacts(path, a['sequence'], 'rna', 5, 'A', ['B'])
            self.assertEqual(contacts['contacting_positions'], [1, 3, 4])
            self.assertEqual(structure_contacts(path, a['sequence'], 'rna', 4.99)['contacting_positions'], [])
            with self.assertRaises(ValueError):
                structure_contacts(path, a['sequence']+'A', 'rna')
            record = {'rules': Rules().to_dict(), 'polymer_type': 'rna',
                      'all_predictions_complete': True,
                      'candidates': [{'candidate': {'candidate_id': 'test', 'sequence': a['sequence']},
                                      'secondary_pass': True, 'analyses': {'method': a}}]}
            pred = root/'pred.json'
            pred.write_text(json.dumps(record))
            metrics = root/'metrics.csv'
            # Highest ipTM seed fails pLDDT: the next passing model must win.
            rows = [{'candidate_id': 'test', 'seed': i, 'max_pair_iptm': 0.9-i/10,
                     'rna_plddt': 0.4 if i == 0 else 0.8, 'model_relpath': str(path)} for i in range(5)]
            write_csv(metrics, rows)
            self.assertEqual(evaluate(pred, metrics, root/'out')['passed'], 1)
            with (root/'out/ranked_candidates.csv').open() as handle:
                winner = list(csv.DictReader(handle))[0]
            self.assertEqual(winner['seed'], '1')
            write_csv(metrics, rows[:4])
            self.assertEqual(evaluate(pred, metrics, root/'partial')['passed'], 0)
            for row in rows:
                row['target_RMSD'] = 5
            write_csv(metrics, rows)
            self.assertEqual(evaluate(pred, metrics, root/'rmsd', max_target_rmsd=5)['passed'], 0)
            for row in rows:
                row['target_RMSD'] = 'invalid'
            write_csv(metrics, rows)
            invalid = evaluate(pred, metrics, root/'invalid_rmsd', max_target_rmsd=5)
            self.assertEqual(invalid['passed'], 0)
            self.assertEqual(invalid['status_counts']['error'], 5)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--config')
    parser.add_argument('--candidates')
    parser.add_argument('--output')
    args = parser.parse_args()
    if not os.environ.get('SLURM_JOB_ID'):
        raise SystemExit('Run verification on a Slurm compute node')
    result = unittest.TextTestRunner(verbosity=2).run(unittest.defaultTestLoader.loadTestsFromTestCase(RulesChecks))
    if not result.wasSuccessful():
        return 1
    if args.config:
        root = Path(args.output).resolve()
        root.mkdir(parents=True, exist_ok=False)
        candidates = read_candidates(args.candidates, 'rna', 'OGA')
        chosen = []
        groups = set()
        for row in candidates:
            group = row.get('group', '')
            if group not in groups:
                chosen.append(row)
                groups.add(group)
        write_csv(root/'rna.csv', chosen)
        record = predict(root/'rna.csv', args.config, root/'rna', 'rna', 'OGA')
        if not record['all_predictions_complete']:
            print(json.dumps(record['predictors'], indent=2))
            return 2
        write_csv(root/'dna.csv', [{'candidate_id': 'dna_control', 'sequence': 'AAGGGAAACCCGGGAAACCCTT'}])
        record = predict(root/'dna.csv', args.config, root/'dna', 'dna')
        if not record['all_predictions_complete']:
            print(json.dumps(record['predictors'], indent=2))
            return 2
        print('Real RNA predictions and DNA-parameter folding completed; results retained in', root)
    return 0


if __name__ == '__main__':
    raise SystemExit(main())
