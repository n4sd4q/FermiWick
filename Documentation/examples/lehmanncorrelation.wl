staggered = LehmannCorrelation[chain, zero, {Sum[(-1)^j SzOp[j], {j, 6}]/Sqrt[6]}];
{Min[staggered["Poles"]], Total[Flatten[staggered["Residues"]]]}