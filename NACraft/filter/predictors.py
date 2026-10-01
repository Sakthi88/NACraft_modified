"""Batch adapters. Upstream programs/weights are never edited or substituted."""
import hashlib
import json
import os
from pathlib import Path
import re
import signal
import subprocess
import time
import uuid

from .rules import parse_bpseq, parse_dotbracket


def sha256(path):
    digest = hashlib.sha256()
    with open(path, 'rb') as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b''):
            digest.update(block)
    return digest.hexdigest()


def _run(argv, directory, label, threads, timeout, stdin=None, cwd=None):
    if not isinstance(argv, list) or not argv or any(not isinstance(s, str) for s in argv):
        raise ValueError('Commands must be nonempty JSON argv arrays (never shell strings)')
    env = os.environ.copy()
    env.update({k: str(threads) for k in ('OMP_NUM_THREADS', 'MKL_NUM_THREADS',
               'OPENBLAS_NUM_THREADS', 'TF_NUM_INTRAOP_THREADS')})
    env.update(CUDA_VISIBLE_DEVICES='', TF_NUM_INTEROP_THREADS='1')
    start = time.time()
    record = {'argv': argv, 'cwd': str(cwd or directory), 'threads': threads}
    out = directory / f'{label}.stdout'
    err = directory / f'{label}.stderr'
    with out.open('w') as stdout, err.open('w') as stderr:
        proc = subprocess.Popen(argv, cwd=cwd or directory, env=env, stdin=(
            subprocess.PIPE if stdin is not None else subprocess.DEVNULL),
            stdout=stdout, stderr=stderr, text=True, start_new_session=True)
        try:
            proc.communicate(input=stdin, timeout=timeout)
        except subprocess.TimeoutExpired:
            os.killpg(proc.pid, signal.SIGKILL)
            proc.wait()
            record['timeout'] = True
        record.update(returncode=proc.returncode, elapsed_seconds=time.time()-start)
    record.update(stdout_sha256=sha256(out), stderr_sha256=sha256(err))
    (directory / f'{label}.execution.json').write_text(json.dumps(record, indent=2)+'\n')
    if record.get('timeout') or proc.returncode:
        raise RuntimeError(f'{label} failed; inspect {err} and execution.json')
    return out.read_text()


def _dot_records(text, sequences):
    records = {}
    current = None
    observed = None
    for line in text.splitlines():
        line = line.strip()
        if line.startswith('>'):
            current = line[1:].split()[0]
            observed = None
        elif current in sequences:
            token = line.split()[0] if line else ''
            if token == sequences[current]:
                observed = token
            elif observed and re.fullmatch(r'[.()\[\]{}<>A-Za-z]+', token):
                if len(token) == len(observed) and any(c in token for c in '.()[]{}<>'):
                    if current in records:
                        raise ValueError(f'Multiple structures for {current}')
                    records[current] = parse_dotbracket(token, len(observed))
    if set(records) != set(sequences):
        raise ValueError('Predictor omitted sequence-matched structures: '
                         + ', '.join(sorted(set(sequences)-set(records))))
    return records


def predict_batch(sequences, config, directory, polymer_type='rna'):
    """Run every applicable method once for the batch; retain errors explicitly.

    `sequences` maps safe synthetic FASTA IDs to normalized unique sequences.
    No implicit cache: every invocation has fresh, auditable raw outputs.
    """
    directory = Path(directory).resolve()
    directory.mkdir(parents=True, exist_ok=False)
    fasta = ''.join(f'>{key}\n{seq}\n' for key, seq in sequences.items())
    input_path = directory / f'nacraft_{uuid.uuid4().hex}.fasta'
    input_path.write_text(fasta)
    threads = int(config.get('threads', 8))
    if not 1 <= threads <= 64:
        raise ValueError('threads must be between 1 and 64')
    allocation = os.environ.get('SLURM_CPUS_PER_TASK')
    if allocation and threads > int(allocation):
        raise ValueError('Configured threads exceed the Slurm CPU allocation')
    timeout = int(config.get('timeout_seconds', 86400))
    if timeout <= 0:
        raise ValueError('timeout_seconds must be positive')
    methods = ['spotrna', 'mxfold2', 'rnafold'] if polymer_type == 'rna' else ['rnafold_dna']
    results = {}
    for method in methods:
        try:
            spec = config[method]
            argv = list(spec['command'])
            if method == 'spotrna':
                output = directory / 'spotrna'
                output.mkdir()
                _run(argv + ['--inputs', str(input_path), '--outputs', str(output),
                     '--cpu', str(threads)], directory, method, threads, timeout,
                     cwd=spec.get('cwd'))
                pairs = {}
                for key, seq in sequences.items():
                    files = list(output.rglob(f'{key}.bpseq'))
                    if len(files) != 1:
                        raise ValueError(f'Expected one SPOT-RNA BPSEQ for {key}')
                    pairs[key] = parse_bpseq(files[0].read_text(), seq)
            elif method == 'mxfold2':
                raw = _run(argv + ['predict', str(input_path)], directory, method,
                           threads, timeout, cwd=spec.get('cwd'))
                pairs = _dot_records(raw, sequences)
            else:
                if method == 'rnafold_dna' and not spec.get('dna_parameter_file'):
                    raise ValueError('DNA requires explicit DNA energy parameter file')
                extra = ['--noPS', '--temp', str(config.get('temperature_celsius', 37.0))]
                if method == 'rnafold_dna':
                    extra += ['--noconv', '--paramFile', spec['dna_parameter_file']]
                raw = _run(argv + extra, directory, method, threads, timeout, stdin=fasta)
                pairs = _dot_records(raw, sequences)
            results[method] = {'status': 'ok', 'pairs': pairs}
        except Exception as exc:
            results[method] = {'status': 'error', 'error': f'{type(exc).__name__}: {exc}'}
    return results
