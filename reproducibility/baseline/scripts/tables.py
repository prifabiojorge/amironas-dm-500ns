"""Regenerate numerical Markdown tables against frozen manuscript/SI fixtures."""
from common import *


def main():
    core = {r['system']: r for r in read_csv(DATA / 'core/integrated.csv')}
    chem = {r['system']: r for r in read_csv(DATA / 'chemistry/Table_S7_chemical_descriptors.csv')}
    summary = json.loads((DATA / 'explanatory/SUMMARY.json').read_text(encoding='utf-8'))
    summary = {r['system']: r for r in summary['systems']}
    profile = {r['system']: r for r in read_csv(DATA / 'structural/structural_summary.csv')}
    pocket = {(r['system'], r['model'], int(r['simulation_resid'])): float(r['MM_plus_polar'])
              for r in read_csv(DATA / 'decomposition/pocket_decomposition.csv.gz')}
    mainrows = [[] for _ in range(6)]
    sirows = [[] for _ in range(9)]
    for mol in MOLECULES:
        system = mol['system']
        label = mol['publication_label'].replace(' (modeled)', '')
        r, c, s, p = core[system], chem[system], summary[system], profile[system]
        identity = [label, mol['formula'], mol['inchikey']]
        descriptor = [label] + [c[k] for k in ['molecular_weight', 'clogp', 'tpsa_A2', 'hbd', 'hba', 'rotatable_bonds']] + [f"{float(c['fraction_csp3']):.4f}"]
        geometry = [label] + [f"{float(s['geometry'][k]['mean']):.3f}" for k in ['ligand_heavy_after_CA_fit_nm', 'ligand_heavy_after_self_fit_nm', 'ligand_COM_displacement_after_CA_fit_nm']] + [f"{100*float(s['hb']['occupancy']):.2f}"]
        mainrows[0].append(identity)
        mainrows[1].append(descriptor)
        mainrows[2].append([label] + [f'{float(r[k]):.3f}' for k in ['protein_rmsd_mean_nm', 'ligand_rmsd_fit_ca_mean_nm', 'protein_rg_mean_nm', 'ligand_buried_sasa_nm2']] + [f"{100*float(r['occupancy_0.35']):.2f}"])
        mainrows[3].append(geometry)
        energy = [label]
        for model in ['gb', 'pb']:
            signed = f"{float(r[model+'_mean_kcal_mol']):+.2f}".replace('-', '−')
            energy.append(signed + ' ± ' + f"{float(r[model+'_sd_kcal_mol']):.2f}")
        energy += [f"{float(r[m+'_block_mean_range_kcal_mol']):.2f}" for m in ['gb', 'pb']]
        mainrows[4].append(energy)
        mainrows[5].append([label] + [f"{float(s['energy'][m][term]):.2f}" for m, term in [('gb','GGAS'),('gb','EGB'),('gb','ESURF'),('pb','EPB'),('pb','ENPOLAR'),('pb','EDISPER')]])
        sirows[0].append(identity)
        sirows[2].append([label] + [f'{float(r[k]):.4f}' for k in ['protein_rmsd_mean_nm', 'ligand_rmsd_fit_ca_mean_nm', 'protein_rg_mean_nm', 'rmsf_ca_mean_nm', 'ligand_buried_sasa_nm2', 'occupancy_0.35', 'occupancy_0.40']])
        for model in ['gb', 'pb']:
            sirows[3].append([label, model] + [f'{float(r[model+"_"+k]):.3f}' for k in ['mean_kcal_mol', 'sd_kcal_mol', 'block_mean_range_kcal_mol', 'last200_mean_kcal_mol', 'last100_mean_kcal_mol']])
        sirows[4].append([label] + [f'{float(c[k]):.4f}' for k in ['molecular_weight', 'clogp', 'tpsa_A2']] + [c[k] for k in ['hbd', 'hba', 'rotatable_bonds', 'rings']] + [f"{float(c['fraction_csp3']):.4f}"])
        sirows[5].append(geometry)
        sirows[6].append([label] + [f'{float(p[k]):.4f}' for k in ['pocket_rmsf_mean_nm', 'protein_rg_mean_nm', 'ligand_exposed_sasa_mean_nm2', 'ligand_buried_sasa_mean_nm2']])
        for i, model in [(7, 'gb'), (8, 'pb')]:
            sirows[i].append([label] + [f'{pocket[system,model,n]:.2f}' for n in [68,108,109,110,129,130,133,134,137]])
    # The protocol is a documentary table, not a regenerated simulation input.
    protocol = (ROOT / 'parameters/reported_protocol.md').read_text(encoding='utf-8').split('\n\n')[0]
    sirows[1] = [[v.strip() for v in line.strip('|').split('|')] for line in protocol.splitlines()[2:]]
    out = BUILD / 'tables'
    out.mkdir(exist_ok=True)
    for prefix, tables in [('main', mainrows), ('supplement', sirows)]:
        for number, rows in enumerate(tables, 1):
            name = f'{prefix}_{number:02}.md'
            expected = (ROOT / 'expected_tables' / name).read_text(encoding='utf-8')
            text = '\n'.join(expected.splitlines()[:2]) + '\n'
            text += ''.join('| ' + ' | '.join(row) + ' |\n' for row in rows)
            assert text == expected, 'Table mismatch: ' + name
            (out / name).write_bytes(text.encode('utf-8'))
    return 15


if __name__ == '__main__':
    print('TABLES_MATCH', main())
