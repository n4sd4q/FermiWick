{Lx, Ly, U, μ} = {16, 4, 4, -1.15};
at[x_, y_] := r[Mod[x, Lx, 1], Mod[y, Ly, 1]];
hubbard = Sum[U/2 (nTotOp[at[x, y]] - 1)^2 - μ nTotOp[at[x, y]] -
     Sum[PlusHC[cDag[at[x, y], s] ** (c[at[x + 1, y], s] + c[at[x, y + 1], s])], {s, $Spins}],
    {x, Lx}, {y, Ly}];
start = Sum[(-1)^(x + y) Cos[Pi (x - 1/2)/8] SzOp[at[x, y]], {x, Lx}, {y, Ly}];
stripes = SelfConsistentState[hubbard, start];
Table[WickVEV[#, stripes] & /@ {1 - nTotOp[at[x, 1]], (-1)^(x + 1) SzOp[at[x, 1]]},
  {x, Lx}]