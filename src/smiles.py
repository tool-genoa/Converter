"""Convert GECKO-A structures to SMILES and calculate molecular properties."""

import os
import sys
import math
import re
from functools import lru_cache

from parameters import path_to_umansysprop

# OpenBabel (to be installed)
from openbabel import pybel
from openbabel.openbabel import OBConversion, OBMol


@lru_cache(maxsize=1)
def _load_umansysprop():
    """Load the UManSysProp models on the first vapor-pressure calculation."""
    path = os.path.abspath(os.environ.get("UMANSYSPROP_PATH") or path_to_umansysprop)
    if not os.path.isfile(os.path.join(path, "umansysprop", "__init__.py")):
        raise FileNotFoundError(
            "Set UMANSYSPROP_PATH or path_to_umansysprop in src/parameters.py "
            "to the directory containing the umansysprop package."
        )
    if path not in sys.path:
        sys.path.insert(0, path)
    from umansysprop import boiling_points, vapour_pressures

    return boiling_points, vapour_pressures


mthVP = ["nannoolal", "myrdal_and_yalkowsky"]
mthBP = ["nannoolal", "stein_and_brown", "joback_and_reid"]

# Basic SMART structures
keyels = {
    "C": "[#6]",  # carbon
    "H": "[H]",  # hydrogen
    "O": "[O]",  # oxygen 6
    "N": "[N]",  # nitrogen 7
    #'S':'[S]'
}
key_pybel = {}
for key, val in keyels.items():
    key_pybel[key] = pybel.Smarts(val)


def get_pybelmol(mol):
    """get a molecule to pybel format"""
    if isinstance(mol, pybel.Molecule):
        return mol
    # if input a SMILES string
    elif isinstance(mol, str):
        try:
            mol = pybel.readstring("smi", mol)
            return mol
        except IOError:
            raise ValueError("get_pybelmol: not a smi string: ", mol)
    else:
        print(mol)
        raise ValueError("get_pybelmol: not recognize data type, not mol and not string.", mol)


def get_functional_groups(smiles):
    """return a dictionary of the key functional groups read by pybel
    the key functional group can be modified in Parameter.py"""

    pymol = get_pybelmol(smiles)

    functionalGroups = {}
    # for key,val in smarts_pybel.items():
    for key, val in key_pybel.items():
        tmp = val.findall(pymol)
        if tmp != []:
            functionalGroups[key] = len(tmp) * 1.0
        else:
            functionalGroups[key] = 0.0
    rings = {"R": 0, "Rc": 0, "RC": 0, "RN": 0}
    for ring in pymol.OBMol.GetSSSR():
        # Match the atom indexing of the published GENOA v3.0.0 ring descriptors.
        atoms = [pymol.OBMol.GetAtom(i + 1) for i in ring._path]
        elements = [atom.GetAtomicNum() for atom in atoms if atom]
        rings["R"] += 1
        rings["Rc"] += all(atom.IsAromatic() for atom in atoms if atom)
        rings["RC"] += all(number == 6 for number in elements)
        rings["RN"] += any(number not in (1, 6) for number in elements)
    functionalGroups.update((key, n) for key, n in rings.items() if n)
    return functionalGroups


def get_organic_ratios_and_du(smiles):
    """Get the number of key chemical elements in the given molecule,
    return OM/OC mass ratio, H/C, O/C, N/C atomic ratios and the degree of unsaturation
    """
    # For a compound with formula CaHbNcOdXe where X is F, Cl, Br or I, the degree of unsaturation is given by:
    # degree of unsaturation = 1/2 (2 + 2C + N - H - X)
    pymol = get_pybelmol(smiles)
    tmp = {}
    for key, val in key_pybel.items():
        tmp[key] = float(len(val.findall(pymol)))
    return {
        "OM/OC": round(pymol.molwt / (tmp["C"] * 12.0), 3),
        "H/C": round(tmp["H"] * 1.0 / tmp["C"], 3),
        "O/C": round(tmp["O"] * 1.0 / tmp["C"], 3),
        "N/C": round(tmp["N"] * 1.0 / tmp["C"], 3),
    }, int(0.5 * (2 + 2 * tmp["C"] - tmp["H"] + tmp["N"]))


def get_saturation_vapor_pressure(mol, Type="evap", temperature=298):
    """return (Psat,T) Psat at the certain temperature T in unit: atm, K"""

    boiling_points, vapour_pressures = _load_umansysprop()
    pymol = get_pybelmol(mol)

    # Boiling points [(K)] bp
    # Vapour pressures [log10 (atm) at a specific temperature] vp

    if Type == "evap":
        vp = vapour_pressures.evaporation(pymol, temperature)
    elif Type == "evap2":
        vp = vapour_pressures.evaporation2(pymol, temperature)
    elif Type == "simpol":
        vp = vapour_pressures.simpol(pymol, temperature)
    elif "VP" in Type and "BP" in Type:
        # example VP0BP0
        bp = eval("boiling_points." + mthBP[int(Type[5])] + "(pymol)")
        vp = eval("vapour_pressures." + mthVP[int(Type[2])] + "(pymol, temperature, bp)")
    else:
        vp = []
        # obtain vp
        for i in ["evaporation", "evaporation2", "simpol"]:
            # print mol, i, eval('vapour_pressures.'+i+'(pymol, temperature)')
            vp.append(eval("vapour_pressures." + i + "(pymol, temperature)"))

        for i in mthBP:
            bp = eval("boiling_points." + i + "(pymol)")
            for j in mthVP:
                # print(i,j,eval('vapour_pressures.'+j+'(pymol, temperature, bp)'))
                vp.append(eval("vapour_pressures." + j + "(pymol, temperature, bp)"))

        # compute
        if Type == "ave":
            num = 0
            for i in vp:
                num += 10**i
            return num / (len(vp) * 1.0)

        elif Type == "ave_log10":
            return 10 ** (sum(vp) / (len(vp) * 1.0))

        elif Type == "ave_log10_3":
            vp.sort()
            return 10 ** (sum(vp[0:3]) / 3.0)

        elif Type == "ave_log10_3_2":
            vp.sort()
            return 10 ** (sum(vp[0:3]) / 3.0) / 2.0

        elif Type == "min" or Type == "max":
            return 10 ** eval(Type + "(vp)")

        else:
            sys.exit("MP: not recognize saturation vapor pressure type")

    return 10**vp


def get_enthalpy_vaporization(mol, Type="evap", temp1=298.0, temp2=308.0):
    """return Hvap in unit J.mol-1"""
    if temp1 != temp2:
        psat1 = get_saturation_vapor_pressure(mol, temperature=temp1, Type=Type)
        psat2 = get_saturation_vapor_pressure(mol, temperature=temp2, Type=Type)

        #  Clausius-Clapeyron equation
        # print(psat1,temp1,psat2,temp2,1/temp1-1/temp2)
        return abs(math.log(psat2 / psat1) * 8.31446 / (1.0 / temp1 - 1.0 / temp2))

    else:
        sys.exit("Hvap: temp1 = temp2, " + str(temp1))


def string_to_smiles(string, to_canonical=False):
    """Convert input SMILES to its canonical SMILES format"""

    # initialize Open Babel objects
    obConversion = OBConversion()
    obConversion.SetInAndOutFormats("smi", "can")

    mol = OBMol()
    is_valid = obConversion.ReadString(mol, string)

    # check if input SMILES is valid
    if not is_valid:
        print(f"Error: Invalid SMILES string: {string}")
        return False

    if to_canonical:  # convert to canonical SMILES
        smiles = obConversion.WriteString(mol).strip()
    else:
        smiles = string

    return smiles


def gecko_to_smiles(gecko, tag_canonical=True):
    """Convert input GECKO-A format to its canonical (optional) SMILES structure"""

    functional_groups = {
        # C
        "Cd": "C",
        "c": "c",
        # H
        "H4": "",
        "H3": "",
        "H2": "",
        "H": "",
        # C=O
        "CHO": "C(=O)",
        "CO": "C(=O)",  #'CO' may overlap with COO!!!
        "C1O": "C1(=O)",
        "C2O": "C2(=O)",
        # NO2
        # "NO2": "[N+](=O)[O-]",
        "NO2": "N(=O)=O",
        # O
        "OH": "O",
        "O.": "[O]",
        # Criegee oxygen atoms. The source string retains the E/Z label.
        "EOO.": "O[O]",
        "ZOO.": "O[O]",
        # handwritten
        "#": "",
        "#mm": "",
        "-": "",
    }

    # rank gecko groups from the longest to shortest
    gecko_group = sorted(functional_groups.keys(), key=len, reverse=True)

    # initial check
    if "#" in gecko:
        print("Found handwritten compound: ", gecko)

    # Bracket carbon radical centers before removing implicit H from the other atoms.
    parts = re.split(r"(CH[23]?|C)\.", gecko)
    for i, part in enumerate(parts):
        if i % 2:
            parts[i] = f"[{part}]"
        else:
            for group in gecko_group:
                part = part.replace(group, functional_groups[group])
            parts[i] = part
    return string_to_smiles("".join(parts), tag_canonical)
