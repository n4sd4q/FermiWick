gT = LehmannGreen[dimer, space, {c[1, "↑"]}, "Temperature" -> 1/2, "ChemicalPotential" -> 0];
{gT["GrandPotential"], Length[gT["Poles"]], Total[gT["Residues"]]}