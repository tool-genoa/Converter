import os
import re
from collections import OrderedDict
from copy import copy

import module as md
from utils import isfloat
from parameters import species_list_aer_init, basicsps_dict, BaseSpecies
from kinetic_rate_to_ssh import (
    mcm_split_rates,
    mcm_to_ssh_kinetic_rate,
    gecko_to_ssh_kinetic_rate,
    is_supported_ssh_kinetic,
    normalize_ssh_kinetic,
)


def get_species_from_reactions(reactions):
    """Return a list of species name that appear in the reactions"""
    slist = set()
    for rcn in reactions:
        if rcn.status:
            slist.update(rcn.get_species())
    return slist


def set_basic_species(reactions, species):
    """Mark products formed entirely from basic reactants as basic."""
    basic = {s.name for s in species if s.status == 2}
    n = -1
    while len(basic) != n:
        n = len(basic)
        for rcn in reactions:
            if rcn.status and rcn.reactants.keys() <= basic:
                basic.update(rcn.products)
    for s in species:
        if s.name in basic:
            s.status = 2


def read_chem_sets(
    reaction_file,
    species_file=None,
    reaction_type="SSH",
    species_type="SSH",
    aero_vfile=None,
):
    """Reads and processes chemical mechanisms from given reaction and species files."""

    # Process reaction list
    ro2_pool = None
    if reaction_type in ("SSH", "GENOA"):
        reactions = process_ssh_reactions(reaction_file)
    elif reaction_type == "GECKO":
        reactions, species = process_gecko_reactions_and_species(reaction_file)
    elif reaction_type in ("FACSMILE", "MCM"):
        reactions = process_facsmile_reactions(reaction_file)
        with open(reaction_file) as file:
            for line in file:
                name, equals, expression = line.partition("=")
                if equals and name.strip() == "RO2":
                    while ";" not in expression:
                        line = next(file, None)
                        if line is None:
                            raise ValueError(f"Unterminated RO2 declaration in {reaction_file}")
                        expression += line
                    members = expression.partition(";")[0].strip()
                    ro2_pool = {s.strip() for s in members.split("+")} if members not in ("", "0") else set()
                    break
    else:
        raise ValueError(f"Unknown reaction type {reaction_type}.")

    # Process species list
    if reaction_type != "GECKO":
        rcn_list = get_species_from_reactions(reactions)
        if ro2_pool is not None:
            rcn_list.update(ro2_pool)
        if species_type == "MCM":
            species = process_mcm_species(species_file, check_exist=rcn_list, ro2_pool=ro2_pool)
            set_basic_species(reactions, species)
        elif species_type in ("SSH", "GENOA"):
            species = process_ssh_species(species_file, check_exist=rcn_list)
            if ro2_pool is not None:
                for sp in species:
                    sp.set_mcm_ro2(sp.name in ro2_pool)
        else:
            raise ValueError(f"Unknown species type {species_type}.")

    ## SOAPStructure - currently read SOAP structure
    if aero_vfile:
        if not os.path.exists(aero_vfile):
            raise FileNotFoundError(f"Error: Not found aero_vfile: {aero_vfile}. Please check.")
        update_SOAPStructure_from_file(species, aero_vfile)

    return reactions, species


def checked_ssh_rate(rate, source):
    if is_supported_ssh_kinetic(rate):
        return normalize_ssh_kinetic(rate)
    print(f"!!! Unrecognized kinetic in {source}. Writing KINETIC !!!")
    return "KINETIC !!!"


def process_ssh_reactions(reaction_file):
    """Processes a reaction list in the SSH-aerosol format."""

    reactions = []
    block = []
    with open(reaction_file, "r") as file:
        for lineno, line in enumerate(file, 1):
            line = line.strip()
            if not line or line.startswith(("#", "!")):
                continue
            if line.startswith("%"):
                if block and not line.startswith("%==="):
                    block.append(line)
            elif line == "END":
                break
            elif "->" in line and not block:
                block.append(line)
            elif line.split()[0] == "KINETIC" and block:
                rate = checked_ssh_rate(" ".join(line.split()), f"{reaction_file}:{lineno}: {block[0]} | {line}")
                if rate == "KINETIC !!!" and line != rate:
                    block.append("%" + line)
                rcn = md.Reaction()
                rcn.from_ssh_rcn("\n".join([*block, rate]))
                if not rcn.reactants or rcn.rt_fnc:
                    raise ValueError(f"{reaction_file}:{lineno}: expected reactants and constant yields in {block[0]}")
                reactions.append(rcn)
                block.clear()
            else:
                raise ValueError(f"{reaction_file}:{lineno}: unexpected line {line} after {block}")
    if block:
        raise ValueError(f"{reaction_file}:{lineno}: missing KINETIC for {block[0]}")
    if not reactions:
        raise ValueError(f"No SSH reactions in {reaction_file}")
    return reactions


def process_gecko_reactions_and_species(geckopath, pvapfile="pvap.nan.dat", remove_empty_pero=False):
    """Processes reaction and species lists from a GECKO-A path."""

    ## Read dictionary to build the species list
    species, sps_info = [], {}  # Save species objects and name for index
    ifile = os.path.join(geckopath, "dictionary.out")
    print(f"\nReading species list from {ifile} ...")

    with open(ifile, "r") as f:
        lines = f.read().splitlines()
    # Basic species have 12 columns. Structure code and generation are optional.
    # Example:
    # 1N3009   CH2(OH)CH(O.)CH2(ONO2) 1.NO 3  136.1  1  3  6  1  5  0  0  0  0
    for line in lines:
        info = [i for i in line.split(" ") if i != ""]
        if len(info) in (12, 13, 14):
            # [index]: Meaning
            # [0]: sname; [1]: GECKO completed structure; [2]: GECKO-A simplified structure
            # [3]: No.gen; [4]: mass; [5]: if 1: radical;
            # [6]-[13]: atoms in dicts: C's, H's, N's, O's, S's, F's, Cl's, Br's, and .'s

            sname = info[0]  # Species name
            if sname in sps_info:  # Check if name is repeated
                raise NameError(f"Repeat species {sname} found in GECKO input file: {geckopath}/dictionary.out")

            # Build new species
            sps_info[sname] = len(species)
            species.append(md.Species(name=sname, strin=info[1]))

            # Update Species Properties
            isp = species[-1]
            isp.mass = float(info[-10])  # molar mass
            if len(info) == 12 or isp.mass <= 0.0:
                isp.status = 2
                if isp.mass <= 0.0:
                    isp.mass = basicsps_dict[sname]
                    continue
            if len(info) >= 13:
                isp.note = info[2]
                # GECKO generation is source metadata. GENOA computes its own generation.
                if len(info) == 14:
                    isp.note += f"_{info[3]}"

            # Only for organics
            isp.organic = True

            # Check if radical
            if "O." in isp.string:
                isp.Radical = True
            if info[-9] == "1" and not isp.Radical:
                raise ValueError("Check RO2 species", line)

            # SMILES
            if isp.string == "CO2":
                isp.SMILES = "O=C=O"
            elif isp.string == "CO" and sname == "CO":
                isp.SMILES = "[C-]#[O+]"
            elif isp.Radical:
                isp.gecko_str_to_smiles(tag_canonical=False)
            else:
                isp.gecko_str_to_smiles()

            # Structure
            tmp = {}
            for i, j in enumerate(["C", "H", "N", "O"]):
                tmp[j] = int(info[-8 + i])

            isp.formula = "C{:d}H{:d}N{:d}O{:d}".format(tmp["C"], tmp["H"], tmp["N"], tmp["O"])
            isp.ratios = {
                "OM/OC": round(isp.mass / (tmp["C"] * 12.0), 3),
                "H/C": round(tmp["H"] * 1.0 / tmp["C"], 3),
                "O/C": round(tmp["O"] * 1.0 / tmp["C"], 3),
                "N/C": round(tmp["N"] * 1.0 / tmp["C"], 3),
            }
            isp.DU = int(0.5 * (2 + 2 * tmp["C"] - tmp["H"] + tmp["N"]))
            isp.functionalGroups = tmp

    # Print to check
    print(f"Read # {len(species)} species from # {len(lines)} lines.")

    ## RO2 info from pero[i].dat files

    npero = 9  # Number of RO2 pool
    pero_empty = []  # Count for empty pero files
    print("Reading RO2 species lists ...")
    for i in range(npero):
        pero_file = f"pero{i+1}.dat"
        with open(os.path.join(geckopath, pero_file), "r") as f:
            lines = f.read().splitlines()
        icount = 0  # count for RO2 species
        for line in lines:
            line = line.strip()
            if line and line.startswith("G"):  # Find species
                sname = line[1:]  # Extract species name without "G"
                # Check if exists
                if sname not in sps_info:
                    raise NameError(f"RO2 species {sname} from {pero_file} not found in dictionary.out")
                # Update RO2 index
                isp = species[sps_info[sname]]
                if not isp.Radical:
                    raise ValueError(f"RO2 species {sname} is not recognized as RO2 in dictionary.out.")
                isp.RO2 = i + 1
                icount += 1
        # Print to check
        if icount > 0:
            print(f"Read # {icount} RO2s from {pero_file}.")
        else:
            pero_empty.append(f"PERO{i+1}")

    # PERO6 -> MEPERO - Update index for CH3O2
    if "CH3O2" in sps_info:
        species[sps_info["CH3O2"]].RO2 = 6
    else:
        print("CH3O2 not found in species list.")
        if "PERO6" not in pero_empty:
            raise ValueError("CH3O2 not found in species list but PERO6 is not empty.")

    ## Read Psat
    ifile = os.path.join(geckopath, pvapfile)
    print(f"\nReading aerosol properties from {ifile} ...")
    with open(ifile, "r") as f:
        lines = f.read().splitlines()
    icount = 0  # count for SVOCs
    for line in lines:
        info = [i for i in line.split(" ") if i != ""]
        if len(info) == 3:  # In format species name, Past, evap
            sname = info[0][1:]  # Remove "G": GO03001   1.073E-01    38.2
            if sname not in sps_info:
                raise NameError(f"Condensable species {sname} from {pvapfile} is not found in dictionary.out.")
            # Get speices
            isp = species[sps_info[sname]]
            # Update aero info
            isp.condensable = True
            isp.psat_atm = float(info[1])
            isp.dHvap_KJ = float(info[2])
            isp.psat_torr = isp.psat_atm * 760.0
            isp.update_condensable()
            icount += 1
    # Print to check
    print(f"Read # {icount} SVOCs.")

    for filename, attr in [("Tg.dat", "tg"), ("vdiffusion.dat", "dvol")]:
        filename = os.path.join(geckopath, filename)
        if os.path.exists(filename):
            with open(filename) as f:
                for line in f:
                    parts = line.split()
                    if len(parts) == 2 and parts[0].startswith("G"):
                        setattr(species[sps_info[parts[0][1:]]], attr, float(parts[1]))

    ## Add inorganics
    for s in BaseSpecies:
        if s in sps_info:
            continue
        sps_info[s] = len(species)
        species.append(md.Species(name=s, mass=basicsps_dict[s]))

    ## Read reaction list
    reactions, npero = [], 0
    ifile = os.path.join(geckopath, "reactions.dum")
    print(f"\nReading reactions from {ifile} ...")

    with open(ifile, "r") as f:
        lines = f.read().splitlines()
    rows = enumerate(lines)
    for row, line in rows:
        line = line.strip()
        while line.endswith("+"):
            row, continuation = next(rows)
            line += continuation.strip()
        if "WIN " in line:
            species[sps_info[line.split("+", 1)[0].strip()[1:]]].wall_loss = True
        # No process for certain conditions
        if (
            line == ""
            or line[0] != "G"
            or any([f"{i} " in line for i in ["AIN", "AOU", "WIN", "WOU"]])
            or "=>" not in line
        ):
            continue  # Not find gas-phase reaction
        if remove_empty_pero and any([f"{i} " in line for i in pero_empty]):
            npero += 1
            continue

        info = line.replace("=>", " => ")  # In case no space -> to have '=>' in the list
        info = [i for i in info.split(" ") if (i != "" and i != "+")]  # Pre-treat line

        # Get treatable elements
        parts = []
        for i in info:
            if "+" in i and not isfloat(i):  # Find 'GNO2+GNO3', not '4.670E+14' !
                for j in i.split("+"):
                    if j != "":
                        parts.append(j)
            else:
                parts.append(i)

        ind = parts.index("=>")  # Index to separate reactants and products

        # Build new reaction
        reactions.append(md.Reaction())
        rcn = reactions[-1]

        # Reactants
        rtype = []
        for i in parts[:ind]:
            if i[0] == "G":  # Find species name
                s = i[1:]  # Species name
                if s in sps_info:
                    rcn.reactants[s] += 1  # Add reactants
                else:
                    raise ValueError(f"Find species {s} in {line} but not in dictionary.")
            else:  # Add for further analysis
                rtype.append(i)

        # Products
        rt = 1.0  # default ratio
        # Rate parameters follow the final product, even when a coefficient is missing.
        rate_start = ind + 1
        for pos in range(ind + 1, len(parts)):
            if parts[pos].startswith("G") or parts[pos] == "NOTHING":
                rate_start = pos + 1
        for i in parts[ind + 1 : rate_start]:
            if i == "NOTHING":
                continue  # No products
            elif isfloat(i):
                rt = float(i)  # Get number
            elif i[0] == "G":  # Get species name
                s = i[1:]
                if s in sps_info:
                    rcn.products[s] += rt
                    rt = 1.0  # Reset ratio
                else:
                    raise ValueError(f"Find species {s} in {line} but not in dictionary.")
            else:
                raise ValueError(f"Find unknown product {i} started not with G in {line}.")

        ## Kinetic rate
        # Prepare string
        rate_str = " ".join(parts[rate_start:])
        # Read more paramters to the string if need
        if rtype != []:
            itype = "+".join(rtype)
            rate_str += f" T:{itype} "
            if row + 1 < len(lines):
                label, slash, params = lines[row + 1].partition("/")
                if slash and label.strip() == itype:
                    rate_str += params.strip().rstrip("/").strip()

        # Process string
        rate_ssh = gecko_to_ssh_kinetic_rate(rate_str)
        # Update
        rcn.rate.str = rate_str
        rcn.rate.ssh = checked_ssh_rate(rate_ssh, f"{ifile}:{row + 1}: {line} | {rate_str}")
        rcn.rate.update_flags_from_ssh()
        if rcn.rate.ssh != "KINETIC !!!":
            rcn.update_info()

    # Print to check
    print(f"Read # {len(reactions)} reactions. Removed # {npero} reactions with empty pero files: {pero_empty}.")

    set_basic_species(reactions, species)
    species.sort(key=lambda s: s.name)

    return reactions, species


def process_facsmile_reactions(reaction_file):
    """Processes a reaction list in the FACSMILE format."""

    with open(reaction_file, "r") as f:
        lines = f.read().splitlines()  # mcm_export.fac

    reactions = []  # Save reactions
    for line in lines:
        line = line.strip()
        if line.startswith("%") and (":" in line or "=" in line):  # e.g., % 3.31D-11 : C722OOH + OH = C722O2 ;
            parts = [i.strip() for i in line.replace("%", "").replace(";", "").split(":")]
            if len(parts) != 2 or parts[1].count("=") != 1:
                raise ValueError(f"{reaction_file}: invalid FACSMILE reaction: {line}")

            # Check if need to update notation
            if "D" in parts[0]:
                # Replace D+ with E+, D- with E-
                parts[0] = parts[0].replace("D+", "E+").replace("D-", "E-")
                # Convert unsigned exponents such as 1.0D3 while preserving KDEC.
                if "D" in parts[0]:
                    parts[0] = re.sub(r"D(?=[0-9])", "E+", parts[0])
            # Record kinetic
            rates = mcm_split_rates.get(parts[0].replace(" ", "")) or [mcm_to_ssh_kinetic_rate(parts[0])]
            for rate in rates:
                rcn = md.Reaction()
                rcn.from_line_wo_kinetic(parts[1], separator="=")
                if not rcn.reactants or rcn.rt_fnc:
                    raise ValueError(f"{reaction_file}: expected reactants and constant yields in {line}")
                rcn.rate.str = parts[0]
                rcn.rate.ssh = checked_ssh_rate(rate, f"{reaction_file}: {line}")
                rcn.rate.update_flags_from_ssh()
                reactions.append(rcn)

    # Print to check
    print(f"Read # {len(reactions)} reactions from the FACSMILE reaction list {reaction_file}.")

    return reactions


def process_ssh_species(species_file, check_exist=None):
    """Processes MCM species from a species file and returns a list of Species instances."""

    species = []

    with open(species_file, "r") as f:
        lines = f.read().splitlines()
    inds = OrderedDict()
    for i, line in enumerate(lines):
        if 'name\t"' in line:  # Find s species
            # For last species
            end_idx = i
            if len(inds) != 0:
                inds[sname].append(end_idx)
            # For new species
            start_idx = i
            sname = line.split('"', 1)[1].replace('"', "").strip()
            if sname in inds:
                raise ValueError(f"Find repeat species {sname} in {species_file}")
            else:
                inds[sname] = [start_idx]
    # Add last index
    if inds:
        inds[sname].append(len(lines))
    else:
        raise ValueError(f"Can not read species info from {species_file}.")

    # Check if contains all species need
    if check_exist is not None:
        sps_list = set(inds.keys())
        sps_diff = check_exist - sps_list - BaseSpecies
        if sps_diff:
            raise NameError(f"DS: species {sps_diff} not found in the list {species_file}")

    # Process species
    for sp in inds:  # Find in species list
        # Get ranges for inpput properties
        irange = inds[sp]
        # Add new species
        isp = md.Species(name=sp)
        isp.update_from_text(lines[irange[0] : irange[1]])
        species.append(isp)
    # Add BaseSpecies
    for sp in sorted(BaseSpecies):
        if sp not in inds:
            species.append(md.Species(name=sp, mass=basicsps_dict[sp]))

    return species


def process_mcm_species(species_file, check_exist=None, ro2_pool=None):
    """
    Processes MCM species from a species .tsv file and returns a list of Species instances.
    Current format: \t is the separator, with 9 columns
    Name	Smiles	Inchi	InchiKey	Formula	Mass	Excited	PeroxyRadical	Synonyms

    """

    print(f"\nReading species list from {species_file} ...")
    species = []  # md.Species() instances

    # Process species properties
    spLists = OrderedDict()  # Species name & properties
    ncol = 0  # No.columns
    with open(species_file, "r") as f:
        lines = f.read().splitlines()
    for line in lines:
        line = line.strip()
        if line == "" or line[0] == "*":
            continue  # No line or with comments
        if line.startswith("Name"):  # Find the header
            if ncol == 0:
                ncol = len(line.split("\t"))
            else:
                raise ValueError(f"DS: Find multiple headers in {species_file}.")
            if ncol != 9:
                raise ValueError(f"DS: Find {ncol} columns in {line}. Default is 9, please check {species_file}.")
        else:  # Read species info
            parts = [i.strip() for i in line.split("\t")]
            if len(parts) < 6:
                print(f"!!! Not read line with {len(parts)} columns < {ncol}: {line}")
                continue

            # Add new species, read SMILES, InChI, InChIKey (no), formula, mass, excited, peroxyRadical, synonyms (no)
            read_info = [parts[1], parts[4], float(parts[5])]  # smiles, formula, mass
            spLists[parts[0]] = read_info

    # Remove unused species if needed
    if check_exist is not None:
        sps_list = set(spLists.keys())
        # Check if species list contains all species need
        sps_diff = check_exist - sps_list - BaseSpecies
        if sps_diff:
            raise NameError(f"DS: species {sps_diff} not found in the list {species_file}")
        # Remove unused species
        sps_diff = sps_list - check_exist - BaseSpecies
        for sp in sps_diff:
            del spLists[sp]

    # Record in species
    for sp in spLists:
        # Add new species
        species.append(md.Species(name=sp, mass=spLists[sp][2]))
        isp = species[-1]
        if "C" not in spLists[sp][1].replace("Cl", ""):
            isp.status = 2
            print(f"Read inorganic: {sp}")
            continue  # inorganic

        isp.organic = True
        isp.SMILES = spLists[sp][0]
        isp.note = "MCM"
        isp.formula = spLists[sp][1]  # - will be updated later based on SMILES
        isp.mass = spLists[sp][2]  # - will be updated later based on SMILES
        if "Cl" not in isp.SMILES:
            print(isp.SMILES)
            isp.update_based_on_smiles()

        if ro2_pool is not None:
            isp.set_mcm_ro2(sp in ro2_pool)
        if isp.status == 1:
            suffixes = ("OO", "O2", "O3") if isp.Radical else ("PAN", "OOH", "CO3H", "CO2H")
            for suffix in suffixes:
                if sp.endswith(suffix):
                    isp.functionalGroups[suffix] = 1
            if "=C" in isp.SMILES:
                isp.functionalGroups["w="] = 1
            if "N" in isp.SMILES:
                isp.functionalGroups["wN"] = 1
            isp.update_type(mode="group")
    print(f"Read # {len(species)} species.")

    # Add BaseSpecies if needed
    for sp in sorted(BaseSpecies):
        if sp not in spLists:
            species.append(md.Species(name=sp, mass=basicsps_dict[sp]))

    return species


def update_SOAPStructure_from_file(species, filename):
    """Read functional group counts from SSH-aerosol SOAP output."""

    if not (filename and os.path.exists(filename)):
        raise ValueError(f"Can not read SOAPStructure from {filename}")

    # Get species name as a list
    sps_info = {s.name: i for i, s in enumerate(species) if s.status}

    # Record No. species found
    find_sp = []

    print(f"\nReading SOAPStructure from {filename} ...")
    with open(filename, "r") as f:
        lines = f.read().splitlines()

    init = -1  # init
    identifier = "is constructed from smiles:"
    for i, line in enumerate(lines):  # Read from the next line
        if identifier in line:
            init = i
            break
    if init == -1:
        raise ValueError(f"Could not find identifier '{identifier}' in file {filename}")

    strucs = {}  # species: SOAPStructure
    # Read SOAP structure
    for line in lines[init:]:
        if identifier in line:  # Find new species name
            sp = line.split(identifier)[0].strip()
            if sp in strucs:
                raise ValueError(f"Repeat species {sp} found in {filename}")
            else:
                strucs[sp] = {}
        else:  # Read SOAP structure
            parts = [i.strip() for i in line.split(" ") if i != ""]
            if len(parts) >= 4 and parts[0].isdigit():
                ind, inum = parts[0], int(parts[-3])
                if ind in strucs[sp]:
                    raise ValueError(f"Repeat group {ind} found in {filename}")
                else:
                    strucs[sp][ind] = inum

    # Update SOAP structure
    for sp in strucs:
        if sp not in sps_info:
            continue
        # print(f'Update SOAPStructure for species {sp}: {strucs[sp]}')
        species[sps_info[sp]].SOAPStructure = strucs[sp]
        find_sp.append(sp)

    # Prepare for checking
    n_find_sp = len(find_sp)
    # No.condensables not found with SOAPStructure
    miss_sp = [s.name for s in species if s.condensable and s.name not in find_sp]

    # Print to check
    print(f"Updated # {n_find_sp} species with SOAP structure.")
    if miss_sp != []:
        print(f"Find # {len(miss_sp)} condensables with no SOAP structure recorded in {filename}: {miss_sp}")

    return species


def to_ssh_sets(path, chem, reactions, species, tag_folder=True, tag_fake=False):
    """Return mechanism files in the SSH format"""

    # Check species list and reaction list
    species = [s for s in species if s.status]
    sps_info = {s.name: i for i, s in enumerate(species)}
    nsps = len(sps_info)  # Count No. species

    ## Update reduction list - Add fake radicals in reaction list
    if tag_fake:  # symbol = 'FA'
        fake_species = {}
        reactions = [copy(rcn) for rcn in reactions]
        for rcn in reactions:
            if not rcn.status:
                continue
            rcn.products = rcn.products.copy()
            for s in list(rcn.products.keys()):  # Allow change dict in loop
                if species[sps_info[s]].Radical:  # Add Fake species
                    sname = "FA" + s
                    if sname in sps_info:
                        raise ValueError(f"Fake species {sname} already exists.")
                    rt = rcn.products[s]
                    rcn.products[sname] += rt
                    if sname not in fake_species:
                        fake_species[sname] = species[sps_info[s]].mass
        nsps += len(fake_species)

    # Create output folder
    if tag_folder:
        ipath = os.path.join(path, chem)
    else:
        ipath = path
    os.makedirs(ipath, exist_ok=True)

    # Save reaction list for all mode
    RO2s_used = set()
    with open(os.path.join(ipath, f"{chem}.reactions"), "w") as f:
        nrcn = 0
        separator = "=" * 10
        for rcn in reactions:
            if not rcn.status:
                continue
            nrcn += 1  # Count
            if "RO2 " in rcn.rate.ssh:
                RO2s_used.update(rcn.reactants)
            f.write(f"%{separator}{nrcn}{separator}\n{rcn.to_SSH_rcn()}\n")
        f.write("END\n")

    ## Save species files based on mode
    RO2s = set()
    # Write species files
    with open(os.path.join(ipath, f"{chem}.mol"), "w") as fmol, open(
        os.path.join(ipath, f"{chem}.species"), "w"
    ) as fsps, open(os.path.join(ipath, f"{chem}.aer.vec"), "w") as faero:
        # Write headers for fsps and faero
        fsps.write(f"# species list of {chem}: {nsps} gas-phase species\n")
        with open(species_list_aer_init, "r") as f:
            faer0 = f.readlines()
        faero.write("".join(faer0[:10]))

        with open(os.path.join(ipath, f"{chem}.aer.1st"), "w") as faero_1st, open(
            os.path.join(ipath, f"{chem}.aer"), "w"
        ) as faero_sml:
            faero_1st.write("".join(faer0[:10]))
            faero_sml.write("".join(faer0[:10]))
            for isp in species:
                fsps.write(f"{isp.name}    {isp.mass:.2f}\n")
                fmol.write("\n" + isp.write_to_text() + "\n")
                if isp.condensable:
                    faero.write(isp.to_ssh_aerosol_list(mode="vectors"))
                    faero_1st.write(isp.to_ssh_aerosol_list(mode="smiles", firstRun=True))
                    faero_sml.write(isp.to_ssh_aerosol_list(mode="smiles"))
                if isp.RO2:
                    RO2s.add(isp.name)
            # Add water
            faero.write(faer0[-1])
            faero_1st.write(faer0[-1])
            faero_sml.write(faer0[-1])

        # Add fake species if need
        if tag_fake and fake_species:
            for s, mass in fake_species.items():
                isp = md.Species(name=s, mass=mass)
                isp.status = 2
                fmol.write("\n" + isp.write_to_text() + "\n")
                fsps.write(f"{s}    {mass:.2f}\n")
        # The v3.0 reader uses a blank line to terminate the final species record.
        fmol.write("\n")

    # Check and write RO2 species
    nRO2_used = len(RO2s & RO2s_used)
    with open(os.path.join(ipath, f"{chem}.RO2"), "w") as f:
        f.write(f"# {nRO2_used} out of {len(RO2s)} RO2 species with RO2 reactions.\n")
        # Content
        for s in sorted(RO2s):
            f.write(f"{s}    {species[sps_info[s]].RO2:d}\n")

    n = len(reactions)
    if nrcn != n:
        print(f"Write # {nrcn} out of # {n} reactions. Find # {n-nrcn} invalid reactions in the list.")

    return None
