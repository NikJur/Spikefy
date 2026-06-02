import MDAnalysis as mda


def deglycosylate_system(input_pdb: str, output_pdb: str) -> None:
    """
    Removes glycan chains from a complex PDB structure.

    Reads the input coordinate file and constructs an atom group containing
    the protein, membrane, and any surrounding solvent or ions. Excludes
    atoms corresponding to glycan residues based on their segment
    identifiers or residue names. Writes the retained atoms to a new PDB file.
    """
    # Loads the structural data into an MDAnalysis Universe
    u = mda.Universe(input_pdb)

    # Defines the selection criteria to exclude the glycans.
    # The negative selection drops any segment starting with 'G' (e.g., G60)
    # and drops specific carbohydrate residue names (e.g., AMANG).
    # Adapts the string to include other glycan names if they are present.
    clean_system = u.select_atoms("not (segid G* or resname AMANG)")

    # Writes the filtered atom group to the designated output file
    clean_system.write(output_pdb)


def isolate_protein(input_pdb: str, output_pdb: str) -> None:
    """
    Removes the membrane matrix and glycans to isolate the protein structure.

    Reads the coordinate file and filters the system to retain only the
    spike protein trimers based on their specific segment identifiers.
    Writes the isolated protein structure to a new PDB file.
    """
    # Loads the structural data into an MDAnalysis Universe
    u = mda.Universe(input_pdb)

    # Selects only the spike protein trimer segments (AS1, BS1, CS1).
    # This action discards the MEMB segment and any remaining glycans.
    protein_only = u.select_atoms("segid AS1 BS1 CS1")

    # Writes the isolated protein atoms to the designated output file
    protein_only.write(output_pdb)


# Executes the function on the target file
deglycosylate_system("./PDB_files/spike_closed_prot_glyc_memb_amarolab.pdb", "./PDB_files/spike_closed_prot_Deglyc_memb.pdb")

# Executes the deglycosylation function to keep protein and membrane
deglycosylate_system(
    "./PDB_files/spike_closed_prot_glyc_memb_amarolab.pdb",
    "./PDB_files/spike_closed_prot_Deglyc_memb.pdb"
)

# Executes the isolation function to extract only the protein
isolate_protein(
    "./PDB_files/spike_closed_prot_glyc_memb_amarolab.pdb",
    "./PDB_files/spike_protein_only.pdb"
)