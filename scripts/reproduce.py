"""One offline entry point; writes only ignored build products."""
import argparse
import importlib.metadata
import subprocess
import sys
from common import *
from tables import main as tables


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--tables-only', action='store_true')
    args = parser.parse_args()
    verified = verify_manifest()
    count = tables()
    if args.tables_only:
        print(json.dumps(dict(status='PASS_TABLES', tables=count, verified_files=verified)))
        return
    env = dict(os.environ, MPLCONFIGDIR=str(BUILD / 'mpl_cache'), PYTHONDONTWRITEBYTECODE='1',
               OMP_NUM_THREADS='1', OPENBLAS_NUM_THREADS='1', MKL_NUM_THREADS='1')
    for script in ['plot_core.py', 'plot_chemistry.py', 'plot_explanatory.py', 'plot_profiles.py', 'plot_decomposition.py', 'artwork.py', 'graphical.py']:
        subprocess.run([sys.executable, '-B', str(ROOT / 'scripts' / script)], cwd=ROOT, env=env, check=True)
    for old, new in [('fig1_energies','Figure_1_energies'),('fig2_structure','Figure_2_structure'),('fig3_clusters','Figure_3_clusters'),('fig4_pca','Figure_4_joint_PCA'),('fig5_chemical_space','Figure_5_chemical_space')]:
        for suffix in ['png','pdf']:
            (FIG / (old + '.' + suffix)).replace(FIG / (new + '.' + suffix))
    # SVG masters for the two composed figures and graphical abstract retain exact geometry.
    # PDF/PNG byte identity is not asserted across rendering stacks or metadata dates.
    import numpy as np
    from PIL import Image
    results = []
    for item in json.loads((ROOT / 'parameters/figure_map.json').read_text()):
        stem = item['artifact']
        suffix = '.svg' if stem in ['Figure_9_protein_site', 'Figure_S2_ligands_2D', 'Graphical_Abstract_v3'] else '.png'
        path = FIG / (stem + suffix)
        assert path.is_file() and path.stat().st_size > 1000, stem
        if suffix == '.png':
            pixels = np.asarray(Image.open(path).convert('RGB'))
            assert pixels.shape[1] >= 1000 and (pixels.min(axis=2) < 180).mean() > .01, stem
        results.append(dict(label=item['label'],file=path.relative_to(ROOT).as_posix(),sha256=hashlib.sha256(path.read_bytes()).hexdigest()))
    assert len(results) == 18
    verify_manifest()
    record = dict(status='PASS_R22_OFFLINE_REPRODUCTION', tables=count, figures=results,
                  verified_source_files=verified, trajectory_inputs_used=False,
                  environment={name: importlib.metadata.version(name) for name in ['numpy','matplotlib','Pillow']})
    (BUILD / 'REPRODUCTION.json').write_text(json.dumps(record, indent=2) + '\n')
    print(json.dumps(record, indent=2))


if __name__ == '__main__':
    main()
