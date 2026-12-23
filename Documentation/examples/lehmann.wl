space = FockSpace[{1, 2}];
g = LehmannGreen[dimer, space, {c[1, "↑"]}, "ChemicalPotential" -> 0];
{g["GroundEnergy"], g["Degeneracy"], g["Poles"], Total[g["Residues"]]}