"""Map a complete nucleic-acid chain to sequence positions and count contacts."""
from pathlib import Path


def structure_contacts(path, sequence, polymer_type, distance=5.0,
                       na_chain=None, protein_chains=None,
                       protein_binding_residues=None):
    # Lazy optional dependencies: predicting secondary structure needs neither.
    import gemmi
    import numpy as np
    from scipy.spatial import cKDTree

    structure = gemmi.read_structure(str(Path(path)))
    if len(structure) != 1:
        raise ValueError('Provide one selected structural model, not a multi-model file')
    names = {'A': 'A', 'C': 'C', 'G': 'G', 'U': 'U'} if polymer_type == 'rna' else {
        'DA': 'A', 'DC': 'C', 'DG': 'G', 'DT': 'T'}
    candidates = []
    for chain in structure[0]:
        if na_chain is not None and chain.name != na_chain:
            continue
        residues = [r for r in chain if r.name in names]
        if ''.join(names[r.name] for r in residues) == sequence:
            candidates.append((chain, residues))
    if len(candidates) != 1:
        raise ValueError('Need exactly one complete, sequence-identical NA chain; '
                         'specify na_chain to resolve duplicates (missing residues are not skipped)')
    chain, residues = candidates[0]

    def heavy(residue):
        return [[a.pos.x, a.pos.y, a.pos.z] for a in residue
                if a.element.atomic_number > 1 and a.occ > 0]

    protein = []
    used_chains = []
    for other in structure[0]:
        if other.name == chain.name:
            continue
        if protein_chains is not None and other.name not in protein_chains:
            continue
        for r in other:
            if not gemmi.find_tabulated_residue(r.name).is_amino_acid():
                continue
            if protein_binding_residues is not None and int(r.seqid) not in protein_binding_residues:
                continue  # skip protein residues not in the manual binding site
            atoms = [xyz for xyz in heavy(r)]
            if atoms:
                protein.extend(atoms)
                used_chains.append(other.name)
    if protein_chains is not None and set(protein_chains) != set(used_chains):
        raise ValueError('Some requested protein chains are missing or have no heavy atoms')
    if not protein:
        raise ValueError('No protein heavy atoms found')
    tree = cKDTree(np.asarray(protein))
    contacts = []
    for i, residue in enumerate(residues, 1):
        atoms = heavy(residue)
        if not atoms:
            raise ValueError(f'NA residue {i} has no occupied heavy atoms')
        if float(tree.query(np.asarray(atoms), k=1)[0].min()) <= distance:
            contacts.append(i)
    return {'contacting_positions': contacts, 'na_chain': chain.name,
            'protein_chains': used_chains, 'distance_angstrom': distance,
            'residue_ids': [str(r.seqid) for r in residues]}
