(* The problems at the beginning of the showcase, run by Development/run_examples.wl. Each begins in a new session ("new"), so that its input is complete after Needs["FermiWick`"].
   "data": the numbers of a figure, which Showcase/make_figures.py draws; "shown": an input that is not run here (hours): its numbers come with the figure. *)

(* ::Example:: spectral shown *)
sites = Tuples[Range[0, 3], 2]; steps = {{1, 0}, {0, 1}, {1, 1}, {1, -1}};
t[d_] := If[Norm[d] == 1, 1, -0.3]; U = 8;
H[\[Theta]_] := U/2 Sum[(nTotOp[r] - 1)^2, {r, sites}] -
   Sum[t[d] PlusHC[E^(-I \[Theta] . d) cDag[Mod[r + d, 4], s] ** c[r, s]],
     {r, sites}, {d, steps}, {s, $Spins}];
translations = {(Mod[# + {1, 0}, 4] &) -> 1, (Mod[# + {0, 1}, 4] &) -> 1};
half = FockSector[FockSpace[sites], "N" -> 16, "Sz" -> 0, "Symmetries" -> translations];
spectrum[k_, \[Omega]_] := With[{\[Theta] = Mod[k, Pi/2, -Pi/4]},
   SpectralFunction[LehmannGreen[H[N[\[Theta]]], half,
      {Sum[E^(-I (k - \[Theta]) . r) c[r, SpinUp], {r, sites}]/4}], \[Omega], 0.15]];

(* ::Example:: plaquette new *)
square = U/2 Sum[(nTotOp[i] - 1)^2, {i, 4}] -
   t Sum[PlusHC[cDag[i, s] ** c[Mod[i, 4] + 1, s]], {i, 4}, {s, $Spins}];
SchriefferWolff[square, U, 4]

(* ::Example:: chain *)
chain[L_] := U/2 Sum[(nTotOp[i] - 1)^2, {i, L}] -
   t Sum[PlusHC[cDag[i, s] ** c[i + 1, s]], {i, L - 1}, {s, $Spins}];
Heff[L_] := SchriefferWolff[chain[L], U, 6];
bulk = Expand[Heff[4] - Heff[3]];
Total[Coefficient[bulk, #]] & /@ {{SdotS[1, 2], SdotS[2, 3], SdotS[3, 4]},
   {SdotS[1, 3], SdotS[2, 4]}, {SdotS[1, 4]}, {SdotS[1, 4] ** SdotS[2, 3]},
   {SdotS[1, 3] ** SdotS[2, 4]}}

(* ::Example:: kitaevmodel new *)
up[i_] := {c[i, SpinUp], c[q[i, 1], SpinUp], c[q[i, 2], SpinUp]};
dn[i_] := {c[i, SpinDown], c[q[i, 1], SpinDown], c[q[i, 2], SpinDown]};
yz = {1/Sqrt[3], 1/Sqrt[2], 1/Sqrt[6]}; xz = I {1/Sqrt[3], -1/Sqrt[2], 1/Sqrt[6]};
xy = {1/Sqrt[3], 0, -2/Sqrt[6]};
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
H0 = Sum[U/2 holes[i] ** (holes[i] - 1) + \[Lambda] quartet[i], {i, 2}];
V = NormalOrder[PlusHC[t1 (hop[1, 1, 2, 1] + hop[1, 2, 2, 2]) +
      t2 (hop[1, 1, 2, 2] + hop[1, 2, 2, 1]) + t3 hop[1, 3, 2, 3]] + JH (hund[1] + hund[2])];

(* ::Example:: kitaev *)
site[i_] := {c[i, SpinUp], c[i, SpinDown]};
doublets = FockSector[FockSpace[{1, 2, q[1, 1], q[1, 2], q[2, 1], q[2, 2]}], "N" -> 2,
   "Counts" -> {{site[1], 1}, {site[2], 1}}];
Heff = Limit[SchriefferWolff[{H0, V}, doublets, 3], \[Lambda] -> 0];
{xx, zz, pp} = Coefficient[Heff, {SpOp[1] ** SmOp[2], SzOp[1] ** SzOp[2], SpOp[1] ** SpOp[2]}];
Collect[{2 xx, zz - 2 xx, 2 I pp}, JH, Factor]

(* ::Example:: stripes data new *)
{Lx, Ly, U, \[Mu]} = {16, 4, 4, -1.15};
at[x_, y_] := r[Mod[x, Lx, 1], Mod[y, Ly, 1]];
hubbard = Sum[U/2 (nTotOp[at[x, y]] - 1)^2 - \[Mu] nTotOp[at[x, y]] -
     Sum[PlusHC[cDag[at[x, y], s] ** (c[at[x + 1, y], s] + c[at[x, y + 1], s])], {s, $Spins}],
    {x, Lx}, {y, Ly}];
start = Sum[(-1)^(x + y) Cos[Pi (x - 1/2)/8] SzOp[at[x, y]], {x, Lx}, {y, Ly}];
stripes = SelfConsistentState[hubbard, start];
Table[WickVEV[#, stripes] & /@ {1 - nTotOp[at[x, 1]], (-1)^(x + 1) SzOp[at[x, 1]]},
  {x, Lx}]

(* ::Example:: heat data new *)
ring[L_, U_] := U/2 Sum[(nTotOp[i] - 1)^2, {i, L}] -
   Sum[PlusHC[cDag[Mod[i, L] + 1, s] ** c[i, s]], {i, L}, {s, $Spins}];
temperatures = 10^Range[-1.5, 1., 0.05];
Table[Lookup[Thermodynamics[ring[6, U], FockSpace[Range[6]], temperatures],
    {"HeatCapacity", "Entropy"}]/6, {U, {8, 12, 16}}]

(* ::Example:: light data new *)
ring[\[CurlyPhi]_] := 4 Sum[(nTotOp[i] - 1)^2, {i, 10}] -
   Sum[PlusHC[E^(-I \[CurlyPhi]) cDag[Mod[i, 10] + 1, s] ** c[i, s]], {i, 10}, {s, $Spins}];
sector[n_] := FockSector[FockSpace[Range[10]], "N" -> n, "Sz" -> 0];
insulator = Conductivity[ring[0], sector[10], Identity, "Period" -> 10];
doped = Conductivity[ring[Pi/10], sector[8], Identity, "Period" -> 10];
Pi SpectralFunction[#, Range[0, 12, 0.05], 0.15] & /@ {insulator, doped}

(* ::Example:: zeros new *)
hopping = -t Sum[PlusHC[cDag[1, s] ** c[2, s]], {s, $Spins}];
orbitals = {c[1, SpinUp] + c[2, SpinUp], c[1, SpinUp] - c[2, SpinUp]}/Sqrt[2];
g = LehmannGreen[hopping + U/2 Sum[(nTotOp[i] - 1)^2, {i, 2}], FockSpace[{1, 2}], orbitals,
   "Assumptions" -> t > 0 && U > 0];
Diagonal[LehmannSelfEnergy[g, hopping, z]]

(* ::Example:: count text *)
Table[{\[Mu], 2 Count[Eigenvalues[GreenMatrix[g /. {t -> 1., U -> 10.}, \[Mu]]], _?Positive]},
  {\[Mu], {-4, -2, 0, 2, 4}}]

(* ::Example:: nagaoka new *)
plaquette = U Sum[DOp[i], {i, 4}] -
   t Sum[PlusHC[cDag[i, s] ** c[Mod[i, 4] + 1, s]], {i, 4}, {s, $Spins}];
three = FockSector[FockSpace[Range[4]], "N" -> 3, "Sz" -> 1/2];
levels = Simplify[Union[Eigenvalues[Normal[FockMatrix[plaquette, three]]]],
   t > 0 && U > 0];
lowest[u_] := First[MinimalBy[levels, N[# /. {t -> 1, U -> u}] &]];
{lowest[8], lowest[40],
 U /. First[Simplify[Solve[lowest[8] == lowest[40] && t > 0 && U > 0, U], t > 0]]}

(* ::Example:: pairs text *)
energy[n_, u_?NumericQ] := With[
   {sector = FockSector[FockSpace[Range[4]], "N" -> n, "Sz" -> Mod[n, 2]/2]},
   LowestStates[plaquette /. {t -> 1., U -> u}, sector, 1][[1, 1]]];
FindRoot[energy[4, u] + energy[2, u] == 2 energy[3, u], {u, 4, 5}]
