up[i_] := {c[i, SpinUp], c[q[i, 1], SpinUp], c[q[i, 2], SpinUp]};
dn[i_] := {c[i, SpinDown], c[q[i, 1], SpinDown], c[q[i, 2], SpinDown]};
yz = {1/Sqrt[3], 1/Sqrt[2], 1/Sqrt[6]}; xz = I {1/Sqrt[3], -1/Sqrt[2], 1/Sqrt[6]}; xy = {1/Sqrt[3], 0, -2/Sqrt[6]};
d[i_, 1, SpinUp] := -yz . dn[i]; d[i_, 1, SpinDown] := yz . up[i];
d[i_, 2, SpinUp] := xz . dn[i];  d[i_, 2, SpinDown] := xz . up[i];
d[i_, 3, SpinUp] := xy . up[i];  d[i_, 3, SpinDown] := xy . dn[i];
hop[i_, a_, j_, b_] := Sum[Dagger[d[i, a, s]] ** d[j, b, s], {s, $Spins}];
flip[i_, a_, b_] := Sum[Dagger[d[i, a, s]] ** d[i, a, r] ** Dagger[d[i, b, r]] ** d[i, b, s],
   {s, $Spins}, {r, $Spins}];
pairs[i_, a_, b_] := Dagger[d[i, a, SpinUp]] ** Dagger[d[i, a, SpinDown]] **
   d[i, b, SpinDown] ** d[i, b, SpinUp];
hund[i_] := Sum[-2 hop[i, a, i, a] ** hop[i, b, i, b] - flip[i, a, b] + PlusHC[pairs[i, a, b]],
   {a, 3}, {b, a + 1, 3}];
quartet[i_] := nTotOp[q[i, 1]] + nTotOp[q[i, 2]]; holes[i_] := nTotOp[i] + quartet[i];
H0 = Sum[U/2 holes[i] ** (holes[i] - 1) + λ quartet[i], {i, 2}];
V = NormalOrder[PlusHC[t1 (hop[1, 1, 2, 1] + hop[1, 2, 2, 2]) +
      t2 (hop[1, 1, 2, 2] + hop[1, 2, 2, 1]) + t3 hop[1, 3, 2, 3]] + JH (hund[1] + hund[2])];