site[i_] := {c[i, SpinUp], c[i, SpinDown]};
doublets = FockSector[FockSpace[{1, 2, q[1, 1], q[1, 2], q[2, 1], q[2, 2]}], "N" -> 2,
   "Counts" -> {{site[1], 1}, {site[2], 1}}];
Heff = Limit[SchriefferWolff[{H0, V}, doublets, 3], λ -> 0];
{xx, zz, pp} = Coefficient[Heff, {SpOp[1] ** SmOp[2], SzOp[1] ** SzOp[2], SpOp[1] ** SpOp[2]}];
Collect[{2 xx, zz - 2 xx, 2 I pp}, JH, Factor]