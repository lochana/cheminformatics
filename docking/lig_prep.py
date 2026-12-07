import os, sys
from rdkit import Chem
from rdkit.Chem import AllChem
from meeko import MoleculePreparation, PDBQTWriterLegacy


def convert(pdb, sdf):
    out = os.path.splitext(pdb)[0] + ".pdbqt"
    tmpl = Chem.RemoveHs(next(iter(Chem.SDMolSupplier(sdf, removeHs=True))))
    frags = Chem.GetMolFrags(Chem.MolFromPDBFile(pdb, removeHs=True), asMols=True)
    mol = None
    for f in frags:
        if f.GetNumAtoms() == tmpl.GetNumAtoms():
            try:
                mol = AllChem.AssignBondOrdersFromTemplate(tmpl, f)
                Chem.SanitizeMol(mol)
                break
            except ValueError:
                mol = None
    if mol is None:
        raise ValueError("No PDB fragment matches the template")

    mol = Chem.AddHs(mol, addCoords=True)
    used = {a.GetPDBResidueInfo().GetName().strip() for a in mol.GetAtoms() if a.GetPDBResidueInfo()}
    for a in mol.GetAtoms():
        if a.GetAtomicNum() != 1 or a.GetPDBResidueInfo():
            continue
        p = a.GetNeighbors()[0].GetPDBResidueInfo()
        name, n = ("H" + p.GetName().strip())[:4], 1
        while name in used:
            n += 1
            name = ("H" + p.GetName().strip())[:4 - len(str(n))] + str(n)
        used.add(name)
        info = Chem.AtomPDBResidueInfo()
        info.SetName(name.ljust(4))
        info.SetResidueName(p.GetResidueName())
        info.SetResidueNumber(p.GetResidueNumber())
        info.SetChainId(p.GetChainId())
        info.SetInsertionCode(p.GetInsertionCode())
        info.SetIsHeteroAtom(True)
        a.SetMonomerInfo(info)

    setup = MoleculePreparation().prepare(mol)[0]
    text, ok, err = PDBQTWriterLegacy.write_string(setup)
    if not ok:
        raise RuntimeError(err)
    with open(out, "w") as fh:
        fh.write(text)
    print("Wrote", out)


try:
    convert(os.path.abspath(sys.argv[1]), os.path.abspath(sys.argv[2]))
except Exception as e:
    print("ERROR:", e)
