# © 2026 Dr. Lochana C. Menikarachchi <lochanac@gmail.com>
import os, sys
from chimerax.core.commands import run
from meeko import Polymer, MoleculePreparation, ResidueChemTemplates, PDBQTWriterLegacy

pdb = os.path.abspath(sys.argv[1])
base = os.path.splitext(pdb)[0]
prepared, out = base + "_prepared.pdb", base + ".pdbqt"

if not os.path.isfile(pdb):
    raise FileNotFoundError(pdb)

model = run(session, f'open "{pdb}"')[0]
mid = model.id_string
run(session, f"dockprep #{mid}")
run(session, f'save "{prepared}" format pdb models #{mid}')

with open(prepared) as f:
    polymer = Polymer.from_pdb_string(
        f.read(),
        chem_templates=ResidueChemTemplates.create_from_defaults(),
        mk_prep=MoleculePreparation(),
    )

rigid, flexible = PDBQTWriterLegacy.write_string_from_polymer(polymer)
with open(out, "w") as f:
    f.write(rigid)

print("Prepared PDB:", prepared)
print("Wrote", out)
