import MDAnalysis as mda


def combine_protein_and_membrane(
    protein_pdb: str, original_memb_pdb: str, output_pdb: str
) -> None:
    """
    Combines a glycosylated protein structure with an existing membrane matrix.

    Loads the newly glycosylated protein coordinate file and extracts the
    membrane segment from the original complex file. Merges both atom
    groups into a single universe and writes the combined structure to a
    new PDB file.
    """
    # Loads the newly glycosylated spike trimer structure
    u_protein = mda.Universe(protein_pdb)

    # Loads the original Amaro Lab file containing the embedded membrane
    u_original = mda.Universe(original_memb_pdb)

    # Selects the membrane atoms from the original structure using the segment ID
    membrane = u_original.select_atoms("segid MEMB*")

    # Combines the protein-glycan atoms and the membrane atoms.
    # The Merge utility creates a new Universe containing both selections.
    combined_system = mda.Merge(u_protein.atoms, membrane)

    # Writes the final merged structure to the designated output file
    combined_system.atoms.write(output_pdb)


# Executes the combination function to reassemble the system
combine_protein_and_membrane(
    "./PDB_files/spike_trimer_withM9glycans_alone.pdb",
    "./PDB_files/spike_closed_prot_glyc_memb_amarolab.pdb",
    "./PDB_files/spike_combined_with_membrane_afterM9glycosilation.pdb",
)