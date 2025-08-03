import MDAnalysis as mda
import numpy as np

u = mda.Universe(r"C:\Users\DJ_co\Chromatin Project\200mMtest.pdb")

protein = u.select_atoms("protein")
dna = u.select_atoms("nucleic")

print("Protein atoms:", protein.n_atoms)
print("DNA atoms:", dna.n_atoms)

protein_residues = protein.residues
protein_centers = np.array([res.atoms.positions.mean(axis=0) for res in protein_residues])

# DNA residue centers
dna_residues = dna.residues
dna_centers = np.array([res.atoms.positions.mean(axis=0) for res in dna_residues])

amino_radii = {
    "ALA": 3.5, "ARG": 4.0, "ASN": 3.8, "ASP": 3.8,
    "CYS": 3.5, "GLU": 3.8, "GLN": 3.8, "GLY": 3.0,
    "HIS": 3.8, "ILE": 3.8, "LEU": 3.8, "LYS": 4.0,
    "MET": 3.8, "PHE": 4.0, "PRO": 3.5, "SER": 3.5,
    "THR": 3.5, "TRP": 4.0, "TYR": 4.0, "VAL": 3.5
}

# DNA nucleotide radii (Å)
nuc_radii = {"DA": 3.5, "DT": 3.5, "DG": 3.5, "DC": 3.5}

# Map radii to residues
protein_radii = np.array([amino_radii.get(res.resname, 3.5) for res in protein_residues])
dna_radii = np.array([nuc_radii.get(res.resname, 3.5) for res in dna_residues])

COLLISION_MARGIN = 0.0      # no overlap allowed
TRANSCRIPTION_MARGIN = 2.0  # extra space allowed for binding

contacts = np.zeros(len(dna_centers), dtype=int)  # 0 = not contacted

for i, p_center in enumerate(protein_centers):
    p_radius = protein_radii[i]
    
    # Distances to all DNA residues
    distances = np.linalg.norm(dna_centers - p_center, axis=1)
    
    # Check contact: distance <= (protein radius + dna radius + margin)
    contact_mask = (distances <= (p_radius + dna_radii + TRANSCRIPTION_MARGIN)) & \
                   (distances > (p_radius + dna_radii + COLLISION_MARGIN))
    
    # Mark contacted DNA residues as 1
    contacts[contact_mask] = 1

# Compute percentage accessibility
accessibility_percent = contacts.sum() / len(contacts) * 100
print(f"Accessibility: {accessibility_percent:.2f}%")