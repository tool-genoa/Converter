"""
    Convert a mechanism to GENOA v3 and SSH-aerosol v2.0 format.
"""

import os

from parameters import (
    reaction_type,
    reaction_file,
    chem_id,
    output_dir,
    tag_fake,
    soap_file,
)
from data_stream import read_chem_sets, to_ssh_sets


if __name__ == "__main__":

    print("Start conversion...")
    # Read the mechanism
    if reaction_type == "GECKO":
        print("Reading GECKO mechanism from folder:", reaction_file)
        reactions, species = read_chem_sets(reaction_file, reaction_type=reaction_type, aero_vfile=soap_file)
    elif reaction_type in ("FACSMILE", "MCM", "SSH", "GENOA"):
        from parameters import species_file, species_type

        print(f"Reading {reaction_type} mechanism from files:", reaction_file, species_file)
        reactions, species = read_chem_sets(reaction_file, species_file, reaction_type, species_type, aero_vfile=soap_file)
    else:
        raise ValueError("Unknown reaction type:", reaction_type)

    # Modification of the mechanism is done here if needed
    # ...

    print(f"Output mechanism {chem_id} to folder:", os.path.join(output_dir, chem_id))
    to_ssh_sets(output_dir, chem_id, reactions, species, tag_fake=tag_fake)
    print("Conversion is done!")
