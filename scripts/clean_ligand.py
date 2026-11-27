import sys
from rdkit import Chem #package commonly used for cleaning structural files

#set variables for inputs and outputs from snakemake
mol2 = snakemake.input.mol2
sdf = snakemake.input.sdf
out = snakemake.output.fixed

#read in .mol2 ligand file
#sanitize checks valences, hybridization, and aromaticity
#keep explicit hydrogens
mol = Chem.MolFromMol2File(mol2, sanitize=True, removeHs=False)

#if .mol2 sanitation fails, use backup .sdf file
if mol is None:
    mol = next(iter(Chem.SDMolSupplier(sdf, sanitize=True, removeHs=False)), None)

#if both fail, abort with error message
if mol is None:
    sys.exit(f"Could not sanitize ligand from {mol2} or {sdf}")

#check if any hydrogens are in the file
for atom in mol.GetAtoms():
    #if the file doesn't have any hydrogens
    if not any(atom.GetAtomicNum() == 1):
        #add them to the file along with coordinates
        mol = Chem.AddHs(mol, addCoords=True)

#split ions and water molecules into separate object
frags = Chem.GetMolFrags(mol, asMols=True)
#only want to keep the fragment with the most non-hydrogens - this would be the ligand - and discard the rest
mol = max(frags, key=lambda m: m.GetNumHeavyAtoms())

#open .sdf output file
w = Chem.SDWriter(out)

#write aromatics in kekule representation - alternating single and double bonds
w.SetKekulize(True)

#write mol to output file and close
w.write(mol)
w.close()
