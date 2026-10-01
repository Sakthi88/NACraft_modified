"""Reproducible isolated CPU installations. Run on a Slurm compute node.

Download upstream archives first; this installer never changes design environments.
"""
import argparse
import hashlib
import json
import os
from pathlib import Path
import shutil
import subprocess

SPOT_COMMIT = 'dfd027727b3890d2a80aee189b2a48ca27063163'
MXFOLD_COMMIT = '51b213676708bebd664f0c40873a46e09353e1ee'


def run(argv, **kwargs):
    print('+', ' '.join(map(str, argv)), flush=True)
    subprocess.run(list(map(str, argv)), check=True, **kwargs)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--prefix', required=True)
    p.add_argument('--archives', required=True)
    p.add_argument('--uv', default='uv')
    p.add_argument('--python', default='/usr/bin/python3.10')
    p.add_argument('--micromamba', default='micromamba')
    p.add_argument('--wheelhouse', help='Optional offline directory of all required Python wheels')
    p.add_argument('--component', choices=['all', 'spotrna', 'mxfold2', 'vienna', 'config'], default='all')
    args = p.parse_args()
    if not os.environ.get('SLURM_JOB_ID'):
        raise SystemExit('Run installation with sbatch/srun on a compute node')
    root, archives = Path(args.prefix).resolve(), Path(args.archives).resolve()
    root.mkdir(parents=True, exist_ok=True)
    threads = min(int(os.environ.get('SLURM_CPUS_PER_TASK', '8')), 64)
    os.environ.update(MAX_JOBS=str(threads), CMAKE_BUILD_PARALLEL_LEVEL=str(threads),
                      UV_HTTP_TIMEOUT='300')
    manifest_path = root / 'installation.json'
    manifest = json.loads(manifest_path.read_text()) if manifest_path.exists() else {}

    def unpack(filename, destination, strip=1):
        archive = archives / filename
        h = hashlib.sha256()
        with archive.open('rb') as f:
            for block in iter(lambda: f.read(1024*1024), b''):
                h.update(block)
        manifest[filename] = {'sha256': h.hexdigest()}
        destination.mkdir(parents=True, exist_ok=True)
        run(['tar', '-xf', archive, '-C', destination, f'--strip-components={strip}'])

    def venv(name):
        path = root / name
        if not (path / 'bin/python').exists():
            run([args.uv, 'venv', '--python', args.python, path])
        return path / 'bin/python'

    def pip(python, packages, extra=()):
        extra = list(extra)
        if args.wheelhouse:
            if '--index-url' in extra:
                i = extra.index('--index-url')
                del extra[i:i+2]
            extra += ['--no-index', '--find-links', str(Path(args.wheelhouse).resolve())]
        run([args.uv, 'pip', 'install', '--python', python, *extra, *packages])

    if args.component in ('all', 'spotrna'):
        source = root / 'sources/SPOT-RNA'
        unpack('spot-source.tar.gz', source)
        unpack('SPOT-RNA-models.tar.gz', source, strip=0)
        for i in range(5):
            if not (source / f'SPOT-RNA-models/model{i}.meta').is_file():
                raise RuntimeError('Incomplete SPOT-RNA weight archive')
        py = venv('spotrna')
        pip(py, ['tensorflow-cpu==2.15.1', 'numpy==1.26.4', 'pandas==2.2.3',
                 'tqdm==4.67.1', 'six==1.17.0'])
        manifest['spotrna'] = {'upstream_commit': SPOT_COMMIT}
    if args.component in ('all', 'mxfold2'):
        source = root / 'sources/MXfold2'
        unpack('mxfold-source.tar.gz', source)
        py = venv('mxfold2')
        pip(py, ['torch==1.13.1+cpu', 'torchvision==0.14.1+cpu'],
            ['--index-url', 'https://download.pytorch.org/whl/cpu'])
        pip(py, ['numpy==1.26.4', 'pybind11==2.13.6', 'tqdm==4.67.1',
                 'wheel==0.38.4', 'setuptools==75.8.0', 'poetry-core==1.9.1'])
        official_wheel = archives/'mxfold2-0.1.2-cp310-cp310-manylinux_2_17_x86_64.whl'
        if official_wheel.exists():
            pip(py, [str(official_wheel)], ['--no-deps'])
            manifest['mxfold2'] = {'version': '0.1.2', 'method': 'official_release_wheel',
                'wheel_sha256': hashlib.sha256(official_wheel.read_bytes()).hexdigest(),
                'source_archive_commit_for_reference': MXFOLD_COMMIT}
        else:
            pip(py, [str(source)], ['--no-build-isolation', '--no-deps'])
            manifest['mxfold2'] = {'upstream_commit': MXFOLD_COMMIT, 'method': 'source_build'}
    if args.component in ('all', 'vienna'):
        # RNAfold is the actual command-line executable, not a Python substitute.
        binary = root/'vienna/bin/RNAfold'
        source = root/'sources/ViennaRNA'

        def install_vienna_runtime():
            # Do not install unrelated Python helper scripts: upstream 2.7.0
            # --without-python leaves their destination as /RNA.
            run(['make', '-C', 'src/ViennaRNA', 'install-libLTLIBRARIES'], cwd=source)
            run(['make', '-C', 'src/bin', 'install-binPROGRAMS', 'bin_PROGRAMS=RNAfold'], cwd=source)
            parameters = root/'vienna/share/ViennaRNA'
            parameters.mkdir(parents=True, exist_ok=True)
            for parameter in (source/'misc').glob('*.par'):
                shutil.copy2(parameter, parameters/parameter.name)
            manifest['ViennaRNA-2.7.0.tar.gz'] = {'sha256': hashlib.sha256(
                (archives/'ViennaRNA-2.7.0.tar.gz').read_bytes()).hexdigest()}
            manifest['vienna'] = {'version': '2.7.0', 'method': 'official_source_build',
                                 'installed_components': 'RNAlib, RNAfold, energy_parameters'}

        if binary.exists():
            version = subprocess.check_output([str(binary), '--version'], text=True).strip()
            if version != 'RNAfold 2.7.0':
                raise RuntimeError(f'Existing RNAfold has unexpected version: {version}')
            if (archives/'ViennaRNA-2.7.0.tar.gz').exists() and (source/'Makefile').exists():
                install_vienna_runtime()
        elif (archives/'ViennaRNA-2.7.0.tar.gz').exists():
            unpack('ViennaRNA-2.7.0.tar.gz', source)
            # The upstream 2.7.0 --without-svm target omits its local include
            # flags. Supply the public build flag; do not patch upstream files.
            build_env = os.environ.copy()
            build_env['CPPFLAGS'] = build_env.get('CPPFLAGS', '') + f' -I{source / "src"}'
            run(['./configure', f'--prefix={root / "vienna"}', '--without-perl',
                 '--without-python', '--without-swig', '--without-doc', '--without-cla',
                 '--without-check', '--without-kinfold', '--without-forester',
                 '--without-rnalocmin', '--without-rnaxplorer', '--without-svm',
                 '--without-gsl'], cwd=source, env=build_env)
            run(['make', f'-j{threads}'], cwd=source)
            install_vienna_runtime()
        else:
            run([args.micromamba, 'create', '-y', '-p', root/'vienna', '-c', 'conda-forge',
                 '-c', 'bioconda', '--strict-channel-priority', 'viennarna=2.7.0'])
            manifest['vienna'] = {'package': 'viennarna=2.7.0', 'method': 'conda'}
    if args.component in ('all', 'config'):
        py = venv('runner')
        pip(py, ['gemmi==0.6.5', 'numpy==1.26.4', 'scipy==1.11.4'])
        parameters = list((root/'vienna').rglob('dna_mathews2004.par'))
        if len(parameters) != 1:
            raise RuntimeError('Need exactly one installed dna_mathews2004.par')
        config = {
            'threads': threads, 'temperature_celsius': 37.0, 'timeout_seconds': 86400,
            'installation_manifest': str(manifest_path),
            'spotrna': {'command': [str(root/'spotrna/bin/python'),
                        str(root/'sources/SPOT-RNA/SPOT-RNA.py')],
                        'cwd': str(root/'sources/SPOT-RNA')},
            'mxfold2': {'command': [str(root/'mxfold2/bin/mxfold2')]},
            'rnafold': {'command': [str(root/'vienna/bin/RNAfold')]},
            'rnafold_dna': {'command': [str(root/'vienna/bin/RNAfold')],
                           'dna_parameter_file': str(parameters[0])},
            'rules': {'min_helices': 2, 'max_helices': 4, 'min_helix_pairs': 3,
                      'max_tail_5': 8, 'max_tail_3': 8, 'allow_rna_wobble': True,
                      'contact_distance_angstrom': 5.0, 'max_terminal_contact_fraction': 0.5}}
        (root/'predictors.json').write_text(json.dumps(config, indent=2)+'\n')
    manifest['slurm_job_id'] = os.environ['SLURM_JOB_ID']
    manifest_path.write_text(json.dumps(manifest, indent=2)+'\n')
    for name in ('spotrna', 'mxfold2', 'runner'):
        py = root/name/'bin/python'
        if py.exists():
            with (root/f'{name}.freeze.txt').open('w') as out:
                run([args.uv, 'pip', 'freeze', '--python', py], stdout=out)


if __name__ == '__main__':
    main()
