free = -Sum[PlusHC[cDag[i, s] ** c[Mod[i, 6] + 1, s]], {i, 6}, {s, $Spins}];
half = FockSector[FockSpace[Range[6]], "N" -> 6, "Sz" -> 0];
gk = LehmannGreen[free, half, {Sum[E^(-I Pi/3 j) c[j, "↑"], {j, 6}]/Sqrt[6]}];
N[Round[10^4 {gk["Poles"], Flatten[gk["Residues"]]}]/10^4]