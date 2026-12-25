(* Tests of FermiWick`Fock`: the operators of FermiWick as matrices, sectors, exact diagonalisation.
   Run with  math -script Tests/RunTests.wls  (or TestReport["Tests/Fock.wlt"]). *)

testDir = DirectoryName[$TestFileName]; root = ParentDirectory[testDir];
PacletDirectoryLoad[FileNameJoin[{root, "FermiWick"}]];
Needs["FermiWick`Fock`"]; Needs["FermiWick`Gutzwiller`"];
VerificationTest[MemberQ[$Packages, "FermiWick`Fock`"], True, TestID -> "load Fock"]
(* the engine below FockMatrix: strings of mode indices, +alpha for c^dagger_alpha and -alpha for c_alpha *)
ladder = FermiWick`Fock`Private`ladder; fockOperator = FermiWick`Fock`Private`fockOperator;

up = SpinUp; dn = SpinDown;
hubbard[sites_, bonds_, t_, u_] := -t Sum[cDag[i, s] ** c[j, s] + cDag[j, s] ** c[i, s], {b, bonds}, {i, {b[[1]]}}, {j, {b[[2]]}}, {s, $Spins}] +
   u Sum[DOp[i], {i, sites}];
ring[l_] := Table[{i, Mod[i, l] + 1}, {i, l}];

(* ---------------------------------------------------------------- the matrices of the ladder operators *)
(* the convention, written out once with Kronecker products: mode 1 is the most significant bit, c_m = Z (x) ... (x) Z (x) sigma^- (x) 1 ... *)
VerificationTest[Module[{sp = FockSpace[{1, 2, 3}], jw},
   jw = Table[KroneckerProduct @@ Join[ConstantArray[{{1, 0}, {0, -1}}, m - 1], {{{0, 1}, {0, 0}}}, ConstantArray[IdentityMatrix[2], 6 - m]], {m, 6}];
   And @@ Table[Normal[FockMatrix[sp["Modes"][[m]], sp]] == jw[[m]] && Normal[FockMatrix[cDag @@ sp["Modes"][[m]], sp]] == Transpose[jw[[m]]], {m, 6}]],
  True, TestID -> "c and cDag are the Jordan-Wigner matrices"]
VerificationTest[Module[{sp = FockSpace[{1, 2, 3}], id = IdentityMatrix[64], ops, M},
   ops = sp["Modes"]; M[x_] := Normal[FockMatrix[x, sp]];
   {Max@Table[Max@Abs[M[a] . M[cDag @@ b] + M[cDag @@ b] . M[a] - If[a === b, id, 0 id]], {a, ops}, {b, ops}],
    Max@Table[Max@Abs[M[a] . M[b] + M[b] . M[a]], {a, ops}, {b, ops}], Max@Abs[Normal[FockMatrix[Sum[nTotOp[i], {i, 3}], sp]] - Total[M /@ (nOp @@@ ops)]]}],
  {0, 0, 0}, TestID -> "canonical anticommutators, N"]
VerificationTest[With[{sp = FockSpace[{1, 2}, "Orbitals" -> {"a", "b"}]}, {sp["Count"], sp["Modes"][[{1, 2, 3, 8}]], ModeIndex[sp, c[2, "a", dn]],
    ModeIndex[sp, 2, "b", up], Quiet[ModeIndex[sp, c[2, dn]]]}],
  {8, {c[1, "a", up], c[1, "a", dn], c[1, "b", up], c[2, "b", dn]}, 6, 7, $Failed}, TestID -> "modes: site, orbital, spin fastest"]
VerificationTest[With[{sp = FockSpace[{"x", "y"}, "Spins" -> None]}, {sp["Modes"], Normal[FockMatrix[cDag["x"] ** c["y"], sp]]}],
  {{c["x"], c["y"]}, {{0, 0, 0, 0}, {0, 0, 0, 0}, {0, 1, 0, 0}, {0, 0, 0, 0}}}, TestID -> "spinless modes"]

(* ---------------------------------------------------------------- FockMatrix reads FermiWick *)
sp2 = FockSpace[{1, 2}]; M2[x_] := Normal[FockMatrix[x, sp2]];
ops2 = Join[sp2["Modes"], cDag @@@ sp2["Modes"]];
VerificationTest[SeedRandom[1]; And @@ Table[With[{x = Total[RandomInteger[{-2, 2}, 3] (NonCommutativeMultiply @@ RandomChoice[ops2, #] & /@ {2, 3, 4})]},
    M2[x] === M2[NormalOrder[x]] && M2[x] === M2[ToSpinChargeBasis[x]] && M2[x] === M2[GroupLocalOperators[x]]], {40}],
  True, TestID -> "the matrix of an expression = the matrix of its normal order, of its spin-charge form"]
VerificationTest[ToSpinChargeBasis[c[2, up] ** c[1, dn] - 2 cDag[1, dn] ** c[2, up] ** c[2, up] ** cDag[1, dn]], -c[1, dn] ** c[2, up],
  TestID -> "a product with a vanishing local factor vanishes (ToSpinChargeBasis)"]
VerificationTest[{M2[SpOp[1] ** cDag[2, up] ** c[1, dn]] == M2[SpOp[1]] . M2[cDag[2, up]] . M2[c[1, dn]],
   M2[Dagger[3 I cDag[1, up] ** c[2, dn] ** Bdag[2]]] == ConjugateTranspose[M2[3 I cDag[1, up] ** c[2, dn] ** Bdag[2]]],
   M2[OperatorCommutator[SpOp[1], SmOp[1]]] == 2 M2[SzOp[1]]},
  {True, True, True}, TestID -> "products, Dagger and commutators as matrices"]
VerificationTest[{M2[SzOp[1]] == (M2[nOp[1, up]] - M2[nOp[1, dn]])/2, M2[nTotOp[2]] == M2[nOp[2]],
   M2[SdotS[1, 2]] == Sum[M2[SpinOperator[1, a]] . M2[SpinOperator[2, a]], {a, 3}], M2[DOp[1, 2]] == M2[nOp[1, up] ** nOp[1, dn]] . M2[DOp[2]],
   M2[EmptyProjector[1]] == M2[(1 - nOp[1, up]) ** (1 - nOp[1, dn])], M2[B[1]] == ConjugateTranspose[M2[Bdag[1]]],
   M2[SingleOccupationProjector[2]] == M2[nOp[2] - 2 DOp[2]]},
  ConstantArray[True, 7], TestID -> "composite and defined operators"]
VerificationTest[Simplify[M2[GutzwillerProjector[1] ** GutzwillerProjector[1]] - M2[2 (Cos[\[Theta]]^2 SingleOccupationProjector[1] +
       Sin[\[Theta]]^2 (EmptyProjector[1] + DOp[1]))]] === ConstantArray[0, {16, 16}],
  True, TestID -> "Gutzwiller projector, symbolic angle"]
VerificationTest[Module[{sp = FockSpace[Range[3]], x},
   x = SdotScrossS[1, 2, 3];
   {Max@Abs[Normal[FockMatrix[x, sp] - ConjugateTranspose[FockMatrix[x, sp]]]], Max@Abs[Normal[FockMatrix[OperatorCommutator[x, Sum[SzOp[i], {i, 3}]], sp]]]}],
  {0, 0}, TestID -> "chirality: Hermitian, commutes with S^z"]
VerificationTest[Module[{sp = FockSpace[{1, 2}], s1, s2},
   s1 = FockSector[sp, "N" -> 1, "Sz" -> 1/2]; s2 = FockSector[sp, "N" -> 2, "Sz" -> 0];
   {Dimensions[FockMatrix[cDag[1, dn], s1]], Dimensions[FockMatrix[cDag[2, dn] ** c[1, up], {s1, FockSector[sp, "N" -> 1, "Sz" -> -1/2]}]],
    With[{s0 = FockSector[sp, "N" -> 0]}, Normal[FockMatrix[Bdag[1], {s0, s2}]] == Normal[FockMatrix[Bdag[1], sp]][[s2["Indices"] + 1, s0["Indices"] + 1]]],
    Normal[FockMatrix[5, s2]] == 5 IdentityMatrix[4], Normal[FockMatrix[0 cDag[1, up], s2]] == ConstantArray[0, {4, 4}]}],
  {{4, 2}, {2, 2}, True, True, True}, TestID -> "FockMatrix between sectors, constants"]
VerificationTest[Module[{sp = FockSpace[{1, 2}]}, Simplify[Normal[FockMatrix[hubbard[{1, 2}, {{1, 2}}, tt, uu] - mu Sum[nOp[i], {i, 2}], sp]] -
     Normal[fockOperator[sp, Join[Flatten[Table[{{-tt, {ModeIndex[sp, i, s], -ModeIndex[sp, 3 - i, s]}}}, {i, 2}, {s, $Spins}], 2],
        Table[{uu, {ModeIndex[sp, i, up], ModeIndex[sp, i, dn], -ModeIndex[sp, i, dn], -ModeIndex[sp, i, up]}}, {i, 2}],
        Flatten[Table[{-mu, {ModeIndex[sp, i, s], -ModeIndex[sp, i, s]}}, {i, 2}, {s, $Spins}], 1]]]]] === ConstantArray[0, {16, 16}]],
  True, TestID -> "symbolic coefficients: FockMatrix = FockOperator of the strings"]
VerificationTest[Quiet[{FockMatrix[c[3, up], sp2], FockMatrix[nOp[1, s], sp2], FockSpace[{}], FockSpace[{1}, "Spins" -> {}],
    FockExpectation[SzOp[1], {1, 0}, sp2]}],
  ConstantArray[$Failed, 5], TestID -> "FockMatrix: modes outside the space, symbolic spins"]
VerificationTest[M2[c[1, up] ** foo[2]] == foo[2] M2[c[1, up]], True, TestID -> "FockMatrix: other heads are coefficients, as in FermiWick"]

(* ---------------------------------------------------------------- Wick's theorem, exactly *)
(* (the Gibbs states of quadratic Hamiltonians with pairing are in FermiWick.wlt) the contractions of a free ground state make a
   Gaussian state, whose WickVEV must give the exact expectation values *)
VerificationTest[Module[{l = 6, sp, sec, h, e, v, rules, gs},
   sp = FockSpace[Range[l]]; sec = FockSector[sp, "N" -> 6, "Sz" -> 0];                     (* half filling: a closed shell, unique ground state *)
   h = FockMatrix[hubbard[Range[l], ring[l], 1, 0], sec];
   {e, v} = LowestStates[h, 1];
   rules = Flatten[Table[{cDag[i, s], c[j, t]} -> FockExpectation[cDag[i, s] ** c[j, t], First[v], sec], {i, l}, {j, l}, {s, $Spins}, {t, $Spins}], 3];
   gs = GaussianState[rules];                                              (* <c c> = 0, <c cDag> from the anticommutator *)
   Max[Abs[(WickVEV[#, gs] - FockExpectation[#, First[v], sec]) & /@ {SdotS[1, 2], DOp[1], SdotS[1, 4], nTotOp[1] ** nTotOp[3]}]] < 10^-10],
  True, TestID -> "free ground state: Wick's theorem with the exact contractions"]

(* ---------------------------------------------------------------- sectors *)
VerificationTest[FermiWick`Fock`Private`combinations[10, 4], Select[Range[0, 2^10 - 1], DigitCount[#, 2, 1] == 4 &], TestID -> "enumeration"]
VerificationTest[
  With[{sp = FockSpace[Range[4]]},
   And @@ Table[With[{s = FockSector[sp, Sequence @@ cs]}, FermiWick`Fock`Private`positionsIn[s, s["Indices"]] === Range[s["Dimension"]]],
     {cs, {{"N" -> 3}, {"N" -> 4, "Sz" -> 0}, {"Sz" -> 1}, {"Counts" -> {{{1, 2, 3}, 2}}}, {"N" -> 5, "Sz" -> 1/2, "Counts" -> {{{1, 2}, 1}}}}}]],
  True, TestID -> "positions"]
VerificationTest[
  With[{sp = FockSpace[Range[3], "Orbitals" -> {"a", "b"}], ops = {{2, -5}, {1, 3, -6, -2}, {7, -7}, {4, -9}, {}, {3, -3, 1, -1}, {2, 5, -2, -5}}},
   And @@ Flatten@Table[With[{s = FockSector[sp, Sequence @@ cs]},
       Table[Max[Abs[SectorBlock[ladder[sp, o], s] - ladder[{s, s}, o]]] == 0, {o, ops}]],
     {cs, {{"N" -> 4}, {"N" -> 5, "Sz" -> 1/2}, {"Counts" -> {{{1, 2, 3, 4}, 2}}}, {"N" -> 6, "Sz" -> 0, "Counts" -> {{{1, 2}, 1}}}}}]],
  True, TestID -> "sector operators are blocks (diagonal strings too)"]
VerificationTest[
  With[{sp = FockSpace[Range[3]]}, With[{from = FockSector[sp, "N" -> 2, "Sz" -> 0], to = FockSector[sp, "N" -> 4, "Sz" -> 1]},
    Max[Abs[ladder[sp, {1, 3}][[to["Indices"] + 1, from["Indices"] + 1]] - ladder[{from, to}, {1, 3}]]] == 0 &&
     Dimensions[ladder[from, {1, 3}]] == {to["Dimension"], from["Dimension"]}]],
  True, TestID -> "between sectors"]
VerificationTest[
  With[{sp = FockSpace[Range[3]]}, With[{terms = {{0.3, {1, -3}}, {0.3, {3, -1}}, {-1.2 I, {2, -4}}, {1.2 I, {4, -2}}, {2., {1, -1, 2, -2}}, {0.5, {}}}},
    Max[Abs[fockOperator[sp, terms] - Total[#[[1]] ladder[sp, #[[2]]] & /@ terms]]] < 10^-14]],
  True, TestID -> "FockOperator"]
VerificationTest[With[{sp = FockSpace[{1, 2}]}, {FockSector[sp, "Counts" -> {{{c[1, up], c[1, dn]}, 2}}]["Dimension"],
    FockSector[sp, "Counts" -> {{{c[1, up], c[1, dn]}, 2}}] === FockSector[sp, "Counts" -> {{{1, 2}, 2}}], Quiet[FockSector[sp, "Counts" -> {{{c[3, up]}, 1}}]]}],
  {4, True, $Failed}, TestID -> "Counts given by ladder operators"]

(* ---------------------------------------------------------------- physics *)
(* Hubbard dimer, t = 1, U = 3, interaction (U/2) sum (n_i - 1)^2 *)
dimerSpace = FockSpace[{1, 2}];
dimer = FockMatrix[hubbard[{1, 2}, {{1, 2}}, 1, 0] + 3/2 Sum[(nTotOp[i] - 1) ** (nTotOp[i] - 1), {i, 2}], dimerSpace];
VerificationTest[Min[Eigenvalues[N@Normal@dimer]], -1., SameTest -> (Abs[#1 - #2] < 10^-12 &), TestID -> "dimer ground state"]
VerificationTest[Sort[Eigenvalues[N@Normal@SpinSquared[FockSector[dimerSpace, "N" -> 2]]]], {0., 0., 0., 2., 2., 2.},
  SameTest -> (Max[Abs[#1 - #2]] < 10^-12 &), TestID -> "dimer S^2"]
VerificationTest[With[{sec = FockSector[dimerSpace, "N" -> 2]},
   Max[Abs[Normal[SpinSquared[sec] - FockMatrix[Sum[SdotS[i, j], {i, 2}, {j, 2}], sec]]]]], 0, TestID -> "SpinSquared = FockMatrix of S.S"]
VerificationTest[With[{g = LehmannGreen[dimer, dimerSpace, dimerSpace["Modes"]]},
   {g["GroundEnergy"], g["GroundSectors"], g["Degeneracy"], Sort@DeleteDuplicates[Round[g["Poles"], 10^-9]], Max[Abs[Total[g["Residues"]] - IdentityMatrix[4]]] < 10^-12}],
  {-1., {{2, 0}}, 1, {-7/2, -3/2, 3/2, 7/2}, True}, SameTest -> (Abs[#1[[1]] - #2[[1]]] < 10^-12 && #1[[2 ;;]] == #2[[2 ;;]] &), TestID -> "dimer Green's function"]
VerificationTest[With[{g = LehmannGreen[dimer, dimerSpace, {c[1, up], c[2, up]}]}, {g["Modes"], Chop[GreenMatrix[g, 0.3 I] - GreenMatrix[LehmannGreen[dimer, dimerSpace, {1, 3}], 0.3 I]]}],
  {{c[1, up], c[2, up]}, {{0, 0}, {0, 0}}}, TestID -> "LehmannGreen with ladder operators"]

(* ---------------------------------------------------------------- finite temperature, symbols, the partition function *)
(* the brute-force Lehmann sum and trace on the whole Fock space, sixteen states *)
hs = -t Sum[PlusHC[cDag[1, s] ** c[2, s]], {s, $Spins}] + U (DOp[1] + DOp[2]);
bruteGreen[h_, modes_, temp_, z_] := Module[{ev, vv, cm = Normal[FockMatrix[#, dimerSpace]] & /@ modes, w},
   {ev, vv} = Eigensystem[N[Normal[(h + ConjugateTranspose[h])/2]]]; w = Exp[-(ev - Min[ev])/temp]; w = w/Total[w];
   Table[Sum[(w[[n]] + w[[k]]) (Conjugate[vv[[n]]] . cm[[a]] . vv[[k]]) Conjugate[Conjugate[vv[[n]]] . cm[[b]] . vv[[k]]]/(z - (ev[[k]] - ev[[n]])),
     {n, 16}, {k, 16}], {a, Length[modes]}, {b, Length[modes]}]];
VerificationTest[With[{g = LehmannGreen[dimer, dimerSpace, {c[1, up], c[2, dn], c[2, up]}, "Temperature" -> 0.7]},
   {Max[Abs[GreenMatrix[g, 0.3 + 0.4 I] - bruteGreen[dimer, {c[1, up], c[2, dn], c[2, up]}, 0.7, 0.3 + 0.4 I]]] < 10^-12,
    Max[Abs[Total[g["Residues"]] - IdentityMatrix[3]]] < 10^-12, g["Temperature"], Sort[Keys[g]]}],
  {True, True, 0.7, Sort[{"Temperature", "GroundEnergy", "GroundSectors", "Degeneracy", "GrandPotential", "Modes", "Poles", "Residues"}]},
  TestID -> "thermal Green's function = the Lehmann sum over the whole Fock space; sum rule"]
VerificationTest[{Max[Abs[GreenMatrix[LehmannGreen[dimer, dimerSpace, {1, 3}, "Temperature" -> 0.01], 0.3 I] - GreenMatrix[LehmannGreen[dimer, dimerSpace, {1, 3}], 0.3 I]]] < 10^-9,
   Max[Abs[GreenMatrix[LehmannGreen[dimer, dimerSpace, {1}, "Temperature" -> 0.7, "N" -> 2], 0.3 I] -
      GreenMatrix[LehmannGreen[SectorBlock[dimer, #] &, dimerSpace, {1}, "Temperature" -> 0.7, "N" -> 2, "UseSz" -> False], 0.3 I]]] < 10^-12,
   Quiet[LehmannGreen[dimer, dimerSpace, {1}, "Temperature" -> -1]]},
  {True, True, $Failed}, TestID -> "thermal Green's function: low temperature, canonical ensemble without Sz sectors, negative temperature refused"]
gSym = LehmannGreen[hs - U/2 (nTotOp[1] + nTotOp[2]), dimerSpace, {c[1, up], c[2, up]}];
VerificationTest[{Simplify[GreenMatrix[gSym, z][[1, 1]] + 4 z (36 t^2 + U^2 - 4 z^2)/((12 t^2 + U^2)^2 - 8 z^2 (20 t^2 + U^2) + 16 z^4)],
   Simplify[Total[gSym["Residues"]]], gSym["GroundSectors"], gSym["Degeneracy"], FreeQ[gSym, _Real]},
  {0, IdentityMatrix[2], {{2, 0}}, 1, True}, TestID -> "Hamiltonian with symbols at T = 0: the Green's function of the Hubbard dimer in closed form"]
VerificationTest[With[{g = LehmannGreen[hs, dimerSpace, {c[1, up]}, "Temperature" -> T, "ChemicalPotential" -> U/2], num = {t -> 1, U -> 3, T -> 7/10}},
   {Simplify[Total[g["Residues"]]], Length[g["Poles"]],
    Abs[(GreenMatrix[g, 3/10 + 2 I/5][[1, 1]] /. num) - bruteGreen[FockMatrix[(hs - U/2 (nTotOp[1] + nTotOp[2])) /. num, dimerSpace], {c[1, up]}, 0.7, 0.3 + 0.4 I][[1, 1]]] < 10^-12,
    Simplify[g["GrandPotential"] + T Log[PartitionFunction[hs, dimerSpace, T, U/2]]]}],
  {{{1}}, 8, True, 0}, TestID -> "Hamiltonian with symbols at a symbolic temperature: eight poles, sum rule, numbers, grand potential"]
VerificationTest[{Simplify[GreenMatrix[LehmannGreen[U (DOp[1] + DOp[2]) - U/2 (nTotOp[1] + nTotOp[2]), dimerSpace, {c[1, up]}, "Temperature" -> T], z][[1, 1]] -
     (1/2)/(z - U/2) - (1/2)/(z + U/2)],
   Max[Abs[GreenMatrix[LehmannGreen[hs /. {t -> 1, U -> 3}, dimerSpace, {1}, "ChemicalPotential" -> 3/2], 0.3 I] -
      GreenMatrix[LehmannGreen[FockMatrix[(hs - 3/2 (nTotOp[1] + nTotOp[2])) /. {t -> 1, U -> 3}, dimerSpace], dimerSpace, {1}], 0.3 I]]] < 10^-12,
   Quiet[LehmannGreen[hs, dimerSpace, {1}, "ChemicalPotential" -> \[Mu]]],
   Head[LehmannGreen[hs, dimerSpace, {1}, "ChemicalPotential" -> \[Mu], "Assumptions" -> t > 0 && U > 0 && \[Mu] == U/2]]},
  {0, True, $Failed, Association}, TestID -> "degenerate levels (atomic limit), the chemical potential, and a ground state that needs assumptions"]
VerificationTest[With[{z = PartitionFunction[hs, dimerSpace, T, \[Mu]], num = {t -> 1, U -> 3, T -> 7/10, \[Mu] -> 13/10},
    ev = Eigenvalues[N[Normal[FockMatrix[(hs - 13/10 (nTotOp[1] + nTotOp[2])) /. {t -> 1, U -> 3}, dimerSpace]]]]},
   {Abs[(z /. num) - Total[Exp[-ev/0.7]]] < 10^-9, Abs[PartitionFunction[hs /. {t -> 1, U -> 3}, dimerSpace, 0.7, 1.3] - Total[Exp[-ev/0.7]]] < 10^-9,
    Abs[GrandPotential[hs /. {t -> 1, U -> 3}, dimerSpace, 0.7, 1.3] + 0.7 Log[Total[Exp[-ev/0.7]]]] < 10^-12,
    Simplify[(T D[Log[z], \[Mu]]) /. \[Mu] -> U/2], Simplify[GrandPotential[hs, dimerSpace, T, \[Mu]] + T Log[z]],
    Simplify[PartitionFunction[hs, dimerSpace, T, "N" -> 2] - (3 + Exp[-U/T] + Exp[(-U - Sqrt[16 t^2 + U^2])/(2 T)] + Exp[(-U + Sqrt[16 t^2 + U^2])/(2 T)])],
    Abs[GrandPotential[dimer, dimerSpace, 0] + 1.] < 10^-12, Abs[GrandPotential[dimer, dimerSpace, 0.001] + 1.] < 10^-6, Quiet[PartitionFunction[dimer, dimerSpace, 0]]}],
  {True, True, True, 2, 0, 0, True, True, $Failed},
  TestID -> "PartitionFunction and GrandPotential: symbols and numbers, half filling at \[Mu] = U/2, canonical ensemble, low temperature"]

(* magnetic plaquette, t = 1, t0 = 0.5, phi = pi/3, U = 5, N = 4 (value checked against an independent code) *)
VerificationTest[Module[{sp = FockSpace[Range[4]], nb, phi = Pi/3, t0 = 0.5, u = 5., h},
   nb[j_] := Mod[j - 1, 4] + 1;
   h = Sum[-Exp[I phi/4] cDag[nb[j], s] ** c[nb[j + 1], s] - Exp[-I phi/4] cDag[nb[j + 1], s] ** c[nb[j], s] - t0 cDag[nb[j], s] ** c[nb[j + 2], s], {j, 4}, {s, $Spins}] +
     u/2 Sum[(nTotOp[j] - 1) ** (nTotOp[j] - 1), {j, 4}];
   Min@Eigenvalues@Normal@FockMatrix[h, FockSector[sp, "N" -> 4, "Sz" -> 0]]],
  -1.974705592851098, SameTest -> (Abs[Re[#1] - #2] < 10^-10 &), TestID -> "magnetic plaquette"]

(* six-site Hubbard ring, U = 4, half filling: dense and Lanczos agree *)
ring6 = FockMatrix[hubbard[Range[6], ring[6], 1, 4], FockSector[FockSpace[Range[6]], "N" -> 6, "Sz" -> 0]];
VerificationTest[{First@First@LowestStates[ring6, 1], Block[{$FockDenseLimit = 10}, First@First@LowestStates[ring6, 1]]},
  {-3.6687061788729345, -3.6687061788729345}, SameTest -> (Max[Abs[#1 - #2]] < 10^-9 &), TestID -> "Hubbard ring, dense and Lanczos"]
(* above $FockDenseLimit: energy, residual and norm of the ground state, for a real matrix and, with a flux through the ring, for a complex one *)
VerificationTest[Table[Module[{h, e, v},
    h = FockMatrix[-Sum[PlusHC[Exp[I phi/6] cDag[i, s] ** c[Mod[i, 6] + 1, s]], {i, 6}, {s, $Spins}] + 4. Sum[DOp[i], {i, 6}], FockSector[FockSpace[Range[6]], "N" -> 6, "Sz" -> 0]];
    {{e}, {v}} = Block[{$FockDenseLimit = 10}, LowestStates[h, 1]];
    {Abs[e - Min[Eigenvalues[Normal[h]]]] < 10^-10, Norm[h . v - e v] < 10^-8, Abs[Norm[v] - 1] < 10^-12}], {phi, {0, 0.7}}],
  {{True, True, True}, {True, True, True}}, TestID -> "Lanczos ground state, real and complex"]
(* the matrix elements are summed in batches: any size of the batch gives the same matrix *)
VerificationTest[Module[{h = -t Sum[PlusHC[cDag[i, s] ** c[Mod[i, 3] + 1, s]], {i, 3}, {s, $Spins}] + U/2 Sum[(nTotOp[i] - 1)^2, {i, 3}], sec = FockSector[FockSpace[Range[3]], "N" -> 3, "Sz" -> 1/2]},
   Table[Expand[Normal[FockMatrix[h, sec]] - Block[{FermiWick`Fock`Private`$batchEntries = size}, Normal[FockMatrix[h, sec]]]] === ConstantArray[0, {9, 9}], {size, {0, 5, 20}}]],
  {True, True, True}, TestID -> "FockMatrix in batches"]
VerificationTest[Module[{h = FockMatrix[hubbard[Range[6], ring[6], 1, 4], FockSector[FockSpace[Range[6]], "N" -> 6]]},
   Max[Abs[First[LowestStates[h, 6]] - Block[{$FockDenseLimit = 10}, First[LowestStates[h, 6]]]]] < 10^-8],
  True, TestID -> "Arnoldi finds degenerate multiplets"]
VerificationTest[Module[{h = FockMatrix[hubbard[Range[7], ring[7], 1, 4], FockSector[FockSpace[Range[7]], "N" -> 7]], ex},
   ex = Take[Sort@Eigenvalues[N@Normal@h], 8];                                      (* dimension 3432: Arnoldi; four-fold ground state *)
   {Max[Abs[First[LowestStates[h, 4]] - ex[[;; 4]]]] < 10^-8, Max[Abs[First[LowestStates[h, 8]] - ex]] < 10^-8}],
  {True, True}, TestID -> "Arnoldi, four-fold degenerate levels"]

(* ---------------------------------------------------------------- the Green's function on a sector, and modes that are linear combinations *)
twisted[l_, u_, phase_] := N[-Sum[PlusHC[E^(I phase) cDag[i, s] ** c[Mod[i, l] + 1, s]], {i, l}, {s, $Spins}] + u/2 Sum[(nTotOp[i] - 1)^2, {i, l}]];
points = {0.3 + 0.2 I, -1.7 + 0.4 I, 2.5 + 0.1 I};
distance[g1_, g2_] := Max[Abs[(GreenMatrix[g1, #] - GreenMatrix[g2, #]) & /@ points]];
VerificationTest[Module[{sp = FockSpace[Range[4]], modes = {c[1, up], c[2, up], c[3, dn], c[1, dn]}, whole, sector},
   whole = LehmannGreen[twisted[4, 5, 0.3], sp, modes, "N" -> 4]; sector = LehmannGreen[twisted[4, 5, 0.3], FockSector[sp, "N" -> 4, "Sz" -> 0], modes];
   {distance[whole, sector] < 10^-10, Abs[whole["GroundEnergy"] - sector["GroundEnergy"]] < 10^-10, Max[Abs[Total[sector["Residues"]] - IdentityMatrix[4]]] < 10^-9}],
  {True, True, True}, TestID -> "LehmannGreen on a sector (Lanczos) = on the whole space, a matrix of modes with complex hopping"]
VerificationTest[Module[{sp = FockSpace[Range[4]], k, modes, sites, U, a, b},
   k[q_] := Sum[E^(-I q i) c[i, up], {i, 4}]/2; modes = {k[Pi/2], k[Pi]}; U = Table[E^(-I q i)/2, {q, {Pi/2, Pi}}, {i, 4}];
   a = LehmannGreen[twisted[4, 5, 0], sp, modes, "N" -> 4]; b = LehmannGreen[twisted[4, 5, 0], FockSector[sp, "N" -> 4, "Sz" -> 0], modes];
   sites = LehmannGreen[twisted[4, 5, 0], sp, Table[c[i, up], {i, 4}], "N" -> 4];
   {distance[a, b] < 10^-10, Max[Abs[(GreenMatrix[a, #] - U . GreenMatrix[sites, #] . ConjugateTranspose[U]) & /@ points]] < 10^-12, Max[Abs[GreenMatrix[a, #][[1, 2]]] & /@ points] < 10^-12}],
  {True, True, True}, TestID -> "LehmannGreen with modes of given momentum"]
VerificationTest[Module[{h = -t Sum[PlusHC[cDag[1, s] ** c[2, s]], {s, $Spins}] + U/2 Sum[(nTotOp[i] - 1)^2, {i, 2}], g},
   g = LehmannGreen[h, FockSpace[{1, 2}], {(c[1, up] + c[2, up])/Sqrt[2]}, "Assumptions" -> t > 0 && U > 0];
   Simplify[GreenMatrix[g, z][[1, 1]] - 1/(z + t - U^2/(4 (z - 3 t))), t > 0 && U > 0]],
  0, TestID -> "the bonding orbital of the Hubbard dimer, in closed form"]
VerificationTest[Module[{g = LehmannGreen[twisted[6, 0, 0], FockSector[FockSpace[Range[6]], "N" -> 6, "Sz" -> 0], {Sum[E^(-I Pi/3 i) c[i, up], {i, 6}]/Sqrt[6]}]},
   {g["Poles"], Flatten[g["Residues"]]}], {{-1.}, {1.}}, SameTest -> (Max[Abs[Flatten[#1 - #2]]] < 10^-10 &), TestID -> "free electrons: one pole at -2 Cos[k]"]
VerificationTest[Module[{sp = FockSpace[Range[3]], modes = {c[1, up], c[2, up]}, a, b},
   a = LehmannGreen[twisted[3, 4, 0], FockSector[sp, "N" -> 3], modes, "ChemicalPotential" -> 0.4]; b = LehmannGreen[twisted[3, 4, 0], sp, modes, "N" -> 3, "ChemicalPotential" -> 0.4];
   {a["Degeneracy"], distance[a, b] < 10^-10, Abs[a["GroundEnergy"] - b["GroundEnergy"]] < 10^-10}],
  {4, True, True}, TestID -> "LehmannGreen on a sector: degenerate ground state, chemical potential"]
VerificationTest[Module[{g = LehmannGreen[twisted[4, 5, 0], FockSpace[Range[4]], {c[1, up], c[2, up]}], w = {-1., 0.5, 3.}},
   Max[Abs[Append[SpectralFunction[g, w, 0.1], SpectralFunction[g, 0.5, 0.1]] + Append[Im[Tr[GreenMatrix[g, # + 0.1 I]]]/Pi & /@ w, Im[Tr[GreenMatrix[g, 0.5 + 0.1 I]]]/Pi]]] < 10^-12],
  True, TestID -> "SpectralFunction = -Im Tr G/Pi, for one frequency and for a list"]
VerificationTest[With[{s = FockSector[FockSpace[Range[4]], "N" -> 4, "Sz" -> 0], h = twisted[4, 5, 0]},
   Quiet[{LehmannGreen[h, s, {c[1, up] + c[1, dn]}], LehmannGreen[h, s, {nOp[1, up]}], LehmannGreen[h, s, {c[9, up]}], LehmannGreen[h, s, {c[1, up]}, "Temperature" -> 1]}]],
  ConstantArray[$Failed, 4], TestID -> "LehmannGreen on a sector checks its modes"]

(* ---------------------------------------------------------------- sectors with the symmetries of a lattice *)
translation[l_] := Mod[#, l] + 1 &; mirror[l_] := l + 1 - # &;                                              (* the sites of a ring are 1 ... l *)
momentum[l_, n_, sz_, k_] := FockSector[FockSpace[Range[l]], "N" -> n, "Sz" -> sz, "Symmetries" -> {translation[l] -> E^(-2 Pi I k/l)}];
spectrum[h_, s_] := Sort[Eigenvalues[N[Normal[FockMatrix[h, s]]]]];
spectraAgree[{l_, n_, sz_}] := Module[{h = twisted[l, 5, 0.3], parts = momentum[l, n, sz, #] & /@ Range[0, l - 1], whole},
   whole = spectrum[h, FockSector[FockSpace[Range[l]], "N" -> n, "Sz" -> sz]];
   Total[#["Dimension"] & /@ parts] == Length[whole] && Max[Abs[whole - Sort[Join @@ (spectrum[h, #] & /@ parts)]]] < 10^-10];
VerificationTest[spectraAgree /@ {{4, 4, 0}, {5, 4, 0}, {5, 5, 1/2}, {6, 3, 1/2}, {6, 6, 2}}, ConstantArray[True, 5], TestID -> "the sectors of given momentum have together the whole spectrum"]
VerificationTest[Module[{h = -t Sum[PlusHC[cDag[i, s] ** c[Mod[i, 4] + 1, s]], {i, 4}, {s, $Spins}] + U/2 Sum[(nTotOp[i] - 1)^2, {i, 4}], sp = FockSpace[Range[4]], sectors, m},
   sectors = FockSector[sp, "N" -> 2, "Sz" -> 0, "Symmetries" -> {# -> 1, mirror[4] -> 1}] & /@ {translation[4], {2, 3, 4, 1}, {1 -> 2, 2 -> 3, 3 -> 4, 4 -> 1}};
   m = Normal[FockMatrix[h, First[sectors]]];
   {SameQ @@ (FockMatrix[h, #] & /@ sectors), FreeQ[m, _Real], Expand[CharacteristicPolynomial[m, x]] == Expand[(2 U - x) (U - x)^2 - 8 t^2 (3 U - 2 x)]}],
  {True, True, True}, TestID -> "a symmetry as a function, a list or rules; exact matrices with symbols"]
VerificationTest[Module[{h = twisted[6, 4, 0], whole = FockSector[FockSpace[Range[6]], "N" -> 6, "Sz" -> 0], part = momentum[6, 6, 0, 0], e, v, ep, vp},
   {{e}, {v}} = LowestStates[h, whole, 1]; {{ep}, {vp}} = LowestStates[h, part, 1];
   {Abs[e - ep] < 10^-10, Abs[FockExpectation[SdotS[1, 3], v, whole] - FockExpectation[SdotS[1, 3], vp, part]] < 10^-9, Abs[EntanglementEntropy[v, whole, {1, 2}] - EntanglementEntropy[vp, part, {1, 2}]] < 10^-8,
    Abs[Conjugate[vp] . SpinSquared[part] . vp] < 10^-8, Abs[FockExpectation[h, vp, part] - e] < 10^-9}],
  ConstantArray[True, 5], TestID -> "expectation values and entropy in a state of given momentum"]
VerificationTest[Module[{s = FockSector[FockSpace[{1, 2}], "N" -> 2, "Sz" -> 0, "Symmetries" -> {{2, 1} -> 1}], states},
   states = Table[StateToKet[s, UnitVector[s["Dimension"], j]], {j, s["Dimension"]}];
   (* c^dagger_1up c^dagger_2dn |0> goes into minus c^dagger_1dn c^dagger_2up |0>: the even state is the singlet *)
   {s["Dimension"], Table[BasisState[s, o] . BasisState[s, o], {o, OccupationBasis[s]}], Normal[BasisState[s, {0, 1, 1, 0}] + BasisState[s, {1, 0, 0, 1}]], Length[Union[states]],
    Normal[SpinSquared[s]]}],
  {2, {1, 1}, {0, 0}, 2, {{0, 0}, {0, 0}}}, TestID -> "the states of a sector with a symmetry"]
VerificationTest[Module[{s = momentum[4, 4, 0, 0], up1 = FockSector[FockSpace[Range[4]], "N" -> 5, "Sz" -> 1/2], v, w},
   v = N[Normalize[Range[s["Dimension"]]]]; w = FockMatrix[cDag[1, up], s];
   {Dimensions[w] == {up1["Dimension"], s["Dimension"]}, Abs[Norm[w . v]^2 - FockExpectation[c[1, up] ** cDag[1, up], v, s]] < 10^-12, Dimensions[FockMatrix[nOp[1, up], s]] == {s["Dimension"], s["Dimension"]}}],
  {True, True, True}, TestID -> "a matrix from a sector with symmetries to another number of electrons"]
VerificationTest[With[{sp = FockSpace[Range[4]]}, Quiet[{FockSector[sp, "Symmetries" -> {{1, 2, 3} -> 1}], FockSector[sp, "Symmetries" -> {translation[4] -> E^(I/3)}], FockSector[sp, "Symmetries" -> translation[4]],
     FockSector[sp, "N" -> 4, "Counts" -> {{{1, 2}, 1}}, "Symmetries" -> {translation[4] -> 1}], LowestStates[hubbard[Range[4], {{1, 2}, {2, 3}}, 1, 4], momentum[4, 4, 0, 0], 1],
     LehmannGreen[N[hubbard[Range[4], {{1, 2}}, 1, 4]], momentum[4, 4, 0, 0], {c[1, up]}]}]],
  ConstantArray[$Failed, 6], TestID -> "symmetries: permutations that are not, eigenvalues that exclude each other, a Hamiltonian without the symmetry"]

(* ---------------------------------------------------------------- the ground state without the matrix of the Hamiltonian *)
(* in three ways: from the matrix, without it but with the list of the states, without either *)
SetAttributes[inWay, HoldRest];
inWay[way_, x_] := Block[{$FockMatrixLimit = way[[1]], $FockDenseLimit = way[[2]]}, ClearFockCache[]; With[{r = x}, ClearFockCache[]; r]];
ways = {{10^6, 3000}, {10^6, 1}, {1, 3000}};
cluster[tp_, {x_, y_}, extra_] := N[Sum[PlusHC[-E^(I x) cDag[Mod[i + {1, 0}, {3, 2}], s] ** c[i, s] - E^(I y) cDag[Mod[i + {0, 1}, {3, 2}], s] ** c[i, s] - tp E^(I (x + y)) cDag[Mod[i + {1, 1}, {3, 2}], s] ** c[i, s]],
      {i, Tuples[{{0, 1, 2}, {0, 1}}]}, {s, $Spins}] + 3 Sum[(nTotOp[i] - 1)^2 + extra[i, Mod[i + {1, 0}, {3, 2}]], {i, Tuples[{{0, 1, 2}, {0, 1}}]}]];
compared[h_, n_, sz_, sym_, modes_] := Module[{sites = Tuples[{{0, 1, 2}, {0, 1}}], r},
   r = Table[inWay[way, Module[{s = FockSector[FockSpace[sites], "N" -> n, "Sz" -> sz, "Symmetries" -> sym], e, v}, {{e}, {v}} = LowestStates[h, s, 1];
       {Head[v], {e, If[ListQ[v], FockExpectation[SdotS[{0, 0}, {1, 0}], v, s], FockExpectation[SdotS[{0, 0}, {1, 0}], v]]}, SpectralFunction[LehmannGreen[h, s, {#}], {-3., -1., 0.5, 4.}, 0.4] & /@ modes}]], {way, ways}];
   {r[[All, 1]], Max[Abs[Table[r[[1, 2]] - r[[j, 2]], {j, {2, 3}}]]] < 10^-8, Max[Abs[Table[r[[1, 3]] - r[[j, 3]], {j, {2, 3}}]]] < 10^-7}];
steps = {(Mod[# + {1, 0}, {3, 2}] &), (Mod[# + {0, 1}, {3, 2}] &)};
VerificationTest[{compared[cluster[-0.3, {0.2, 0.5}, 0 &], 6, 0, {}, {c[{0, 0}, up], c[{1, 1}, dn]}],
   compared[cluster[-0.3, {0.2, 0.5}, 0.2 nTotOp[#1] ** nTotOp[#2] &], 6, 0, Thread[steps -> 1], {c[{0, 0}, up], Sum[E^(2 Pi I i[[1]]/3) c[i, dn], {i, Tuples[{{0, 1, 2}, {0, 1}}]}]/Sqrt[6.]}],
   compared[cluster[0, {0.1, 0}, 0.3 SdotS[#1, #2] &], 5, 1/2, Thread[steps -> {E^(2 Pi I/3), -1}], {c[{0, 0}, dn]}]},
  ConstantArray[{{List, List, FockState}, True, True}, 3], TestID -> "the ground state and its Green's function without the matrix of H: t', a twist, densities, an exchange, momenta"]
VerificationTest[inWay[{1, 3000}, Module[{s = momentum[10, 10, 0, 0], free = twisted[10, 0, 0], g}, g = LehmannGreen[free, s, {Sum[E^(-2 Pi I i 2/10) c[i, up], {i, 10}]/Sqrt[10.]}];
     {s["Dimension"], Abs[g["GroundEnergy"] + 4 (1 + 2 Cos[Pi/5] + 2 Cos[2 Pi/5])] < 10^-8, Abs[SpectralFunction[g, -2 Cos[2 Pi/5], 0.1] - 1/(0.1 Pi)] < 10^-7}]],
  {6352, True, True}, TestID -> "a large sector: free electrons on ten sites"]
(* the dynamical correlations: the three ways, the sum rule, the rotations of the spin (S^+ has twice the weight of S^z), a matrix of two operators *)
VerificationTest[Module[{h = twisted[6, 4, 0], a, r, w = {0.5, 2., 6.}, whole = FockSector[FockSpace[Range[6]], "N" -> 6, "Sz" -> 0], v, two},
   a[f_, n_] := Sum[E^(-2 Pi I n i/6) f[i], {i, 6}]/Sqrt[6.];
   r = Table[inWay[way, Table[LehmannCorrelation[h, momentum[6, 6, 0, 0], {x}], {x, {a[SzOp, 3], a[SzOp, 1], a[SpOp, 3], a[nTotOp, 2], a[B, 0], SzOp[2]}}]], {way, ways}];
   v = LowestStates[h, whole, 1][[2, 1]]; two = LehmannCorrelation[h, whole, {SzOp[1], SzOp[2]}];
   {Max[Abs[Table[SpectralFunction[r[[1, j]], w, 0.3] - SpectralFunction[r[[i, j]], w, 0.3], {i, {2, 3}}, {j, 6}]]] < 10^-8,
    Abs[Total[r[[1, 1]]["Residues"]][[1, 1]] - FockExpectation[Dagger[a[SzOp, 3]] ** a[SzOp, 3], v, whole]] < 10^-8,
    Max[Abs[SpectralFunction[r[[1, 3]], w, 0.3] - 2 SpectralFunction[r[[1, 1]], w, 0.3]]] < 10^-8,
    Abs[Total[two["Residues"]][[1, 2]] - FockExpectation[SzOp[1] ** SzOp[2], v, whole]] < 10^-8, Quiet[LehmannCorrelation[h, whole, {c[1, up] + SzOp[1]}]]}],
  {True, True, True, True, $Failed}, TestID -> "LehmannCorrelation: spin, density, pairs"]
(* every level once, with its whole residue, also after many more steps than there are levels: the lowest excitation at q = Pi, from the matrix *)
VerificationTest[Module[{h = twisted[6, 4, 0], pi = momentum[6, 6, 0, 3], a = Sum[(-1)^i SzOp[i], {i, 6}]/Sqrt[6.], e0, v0, e, v, g},
   {{e0}, {v0}} = LowestStates[h, momentum[6, 6, 0, 0], 1]; {{e}, {v}} = LowestStates[h, pi, 1]; g = LehmannCorrelation[h, momentum[6, 6, 0, 0], {a}, "Steps" -> 400];
   {Abs[First[g["Poles"]] - (e - e0)] < 10^-8, Abs[g["Residues"][[1, 1, 1]] - Abs[Conjugate[v] . FockMatrix[a, {momentum[6, 6, 0, 0], pi}] . v0]^2] < 10^-8, Min[Differences[g["Poles"]]] > 10^-6}],
  {True, True, True}, TestID -> "every level of the recursion once"]
VerificationTest[inWay[{1, 3000}, With[{s = FockSector[FockSpace[Range[4]], "N" -> 4, "Sz" -> 0], h = twisted[4, 5, 0]},
    Quiet[{LowestStates[h, s, 2], LowestStates[h + SpOp[1] + SmOp[1], s, 1], LehmannGreen[h, s, {c[1, up], c[2, up]}], LehmannGreen[h, s, {c[1, up], c[1, dn]}]}]]],
  ConstantArray[$Failed, 4], TestID -> "a large sector says what it cannot do"]

(* ---------------------------------------------------------------- effective Hamiltonians *)
hubbardU[bonds_, l_] := -t Sum[PlusHC[cDag[b[[1]], s] ** c[b[[2]], s]], {b, bonds}, {s, $Spins}] + U/2 Sum[(nTotOp[i] - 1)^2, {i, l}];
fluxTriangle = -t Sum[PlusHC[E^(I \[CapitalPhi]/3) cDag[i, s] ** c[Mod[i, 3] + 1, s]], {i, 3}, {s, $Spins}] + U/2 Sum[(nTotOp[i] - 1)^2, {i, 3}];
VerificationTest[Expand[SchriefferWolff[hubbardU[{{1, 2}}, 2], U, 8] - (Normal[Series[(Sqrt[1 + 16 x^2] - 1)/2, {x, 0, 8}]] U /. x -> t/U) (SdotS[1, 2] - 1/4)],
  0, TestID -> "SchriefferWolff: the Hubbard dimer to order 8, J = (Sqrt[U^2 + 16 t^2] - U)/2"]
VerificationTest[Expand[SchriefferWolff[hubbardU[ring[4], 4], U, 4] - ((4 t^2/U - 20 t^4/U^3) (SdotS[1, 2] + SdotS[2, 3] + SdotS[3, 4] + SdotS[1, 4]) + 4 t^4/U^3 (SdotS[1, 3] + SdotS[2, 4]) +
      80 t^4/U^3 (SdotS[1, 2] ** SdotS[3, 4] + SdotS[1, 4] ** SdotS[2, 3] - SdotS[1, 3] ** SdotS[2, 4]) - 4 t^2/U + 13 t^4/U^3)],
  0, TestID -> "SchriefferWolff: four sites on a square to order 4, with the ring exchange 80 t^4/U^3"]
VerificationTest[{Simplify[SchriefferWolff[fluxTriangle, U, {3}] - 24 t^3 Sin[\[CapitalPhi]]/U^2 SdotScrossS[1, 2, 3]], SchriefferWolff[hubbardU[ring[4], 4], U, {3}]},
  {0, 0}, TestID -> "SchriefferWolff: the chirality of a triangle with a flux; odd orders vanish without it"]
(* the exact canonical transformation, from the exact states at low energy: X the matrix of their components on the unperturbed ones,
   H_eff = (X X^+)^(-1/2) X E X^+ (X X^+)^(-1/2) *)
VerificationTest[Module[{values = {t -> 1/50, U -> 1, \[CapitalPhi] -> 1}, sector = FockSector[FockSpace[Range[3]], "N" -> 3, "Sz" -> 1/2], low, e, v, o, x, root, exact},
   low = Flatten[Position[OccupationBasis[sector], n_List /; Total[Partition[n, 2], {2}] == {1, 1, 1}, {1}]];
   {e, v} = Eigensystem[N[Normal[FockMatrix[fluxTriangle /. values, sector]], 40]]; o = Ordering[Re[e], 3]; x = Transpose[v[[o]][[All, low]]];
   root = Inverse[MatrixPower[x . ConjugateTranspose[x], 1/2]]; exact = root . x . DiagonalMatrix[e[[o]]] . ConjugateTranspose[x] . root;
   Table[Max[Abs[N[First[SchriefferWolff[fluxTriangle, U, n, "Matrix" -> True]] /. values, 40] - exact]] < 10 (4/50)^(n + 1), {n, {2, 3, 4, 5}}]],
  {True, True, True, True}, TestID -> "SchriefferWolff converges to the exact canonical transformation, order by order"]
VerificationTest[Module[{h = -Sum[PlusHC[If[s === up, tu, td] cDag[b[[1]], s] ** c[b[[2]], s]], {b, ring[3]}, {s, $Spins}] + U/2 Sum[(nTotOp[i] - 1)^2, {i, 3}] - b Sum[SzOp[i] + SpinOperator[i, 1], {i, 3}],
    sector = FockSector[FockSpace[Range[3]], "N" -> 3], low},
   low = Flatten[Position[OccupationBasis[sector], n_List /; Total[Partition[n, 2], {2}] == {1, 1, 1}, {1}]];
   Union[Flatten[Simplify[Normal[FockMatrix[SchriefferWolff[h, U, 3], {sector, sector}]][[low, low]] - First[SchriefferWolff[h, U, 3, "Matrix" -> True]]]]]],
  {0}, TestID -> "SchriefferWolff without the symmetry under spin rotations: the operators give back the matrix"]
VerificationTest[{First[SchriefferWolff[hubbardU[{{1, 2}}, 2], U, 3, "N" -> 1, "Matrix" -> True]], Last[SchriefferWolff[hubbardU[{{1, 2}, {2, 3}}, 3], U, 2, "N" -> 2, "Matrix" -> True]]},
  {{{U/2, -t}, {-t, U/2}}, {{0, 0, 0, 1, 1, 0}, {0, 0, 1, 0, 0, 1}, {0, 1, 0, 0, 1, 0}, {0, 1, 1, 0, 0, 0}, {1, 0, 0, 0, 0, 1}, {1, 0, 0, 1, 0, 0}}},
  TestID -> "SchriefferWolff away from one electron per site: the matrix and its states"]
(* every name of a module is declared in the main one, which loads the module when the name is used *)
VerificationTest[With[{kernel = Import[FileNameJoin[{DirectoryName[FindFile["FermiWick`"]], "FermiWick.wl"}], "Text"]},
   Select[Join[Names["FermiWick`Fock`*"], Names["FermiWick`Gutzwiller`*"]], StringFreeQ[kernel, "\"" <> # <> "\""] &]],
  {"\[Theta]"}, TestID -> "The modules load by themselves: every name is declared"]
(* an expression as the name of a site: the orbitals of an atom, with Hund's coupling *)
VerificationTest[With[{h = U Sum[DOp[d[m]], {m, 3}] + Sum[(U - 5 J/2) nTotOp[d[m]] ** nTotOp[d[l]] - 2 J SdotS[d[m], d[l]] + J PlusHC[Bdag[d[m]] ** B[d[l]]], {m, 3}, {l, m + 1, 3}]},
   Sort[Tally[Simplify[Eigenvalues[Normal[FockMatrix[h, FockSector[FockSpace[{d[1], d[2], d[3]}], "N" -> 2]]]]]]]],
  Sort[{{U - 3 J, 9}, {U - J, 5}, {U + 2 J, 1}}], TestID -> "Orbitals as sites: the multiplets of the Kanamori interaction"]
(* the general form: a large part, a perturbation, a projector on the states at low energy *)
VerificationTest[With[{heff = Expand[SchriefferWolff[{ud (DOp[1] + DOp[2]) + e nTotOp["p"] + uo DOp["p"], w Sum[PlusHC[cDag[i, s] ** c["p", s]], {i, 2}, {s, $Spins}]},
      SingleOccupationProjector[1] ** SingleOccupationProjector[2] ** EmptyProjector["p"], 4]]},
   {Simplify[Coefficient[heff, SdotS[1, 2]] - 4 w^4/e^2 (1/ud + 2/(2 e + uo))], Union[Cases[heff, _SdotS, Infinity]]}],
  {0, {SdotS[1, 2]}}, TestID -> "SchriefferWolff: the superexchange through an oxygen, with states of other numbers of electrons at the same energy"]
anderson = {\[Epsilon] nTotOp["d"] + U DOp["d"], w Sum[PlusHC[cDag["d", s] ** c[0, s]], {s, $Spins}]};
VerificationTest[Simplify[SchriefferWolff[anderson, SingleOccupationProjector["d"], 2] - (\[Epsilon] + w^2/\[Epsilon] + 2 w^2 (1/(U + \[Epsilon]) - 1/\[Epsilon]) SdotS[0, "d"] - w^2/2 (1/\[Epsilon] + 1/(U + \[Epsilon])) nTotOp[0])],
  0, TestID -> "SchriefferWolff: from the Anderson to the Kondo model"]
tJ[l_] := {U Sum[DOp[i], {i, l}], -t Sum[PlusHC[cDag[i, s] ** c[i + 1, s]], {i, l - 1}, {s, $Spins}]}; notDouble[l_] := NonCommutativeMultiply @@ Table[1 - DOp[i], {i, l}];
VerificationTest[Expand[SchriefferWolff[tJ[2], notDouble[2], 2] - (tJ[2][[2]] + 4 t^2/U SdotS[1, 2] - t^2/U nTotOp[1] ** nTotOp[2])],
  0, TestID -> "SchriefferWolff: the t-J model"]
VerificationTest[Table[Module[{h0 = x[[1, 1]], v = x[[1, 2]], p = x[[2]], n = x[[3]], e, m, states, sector, low},
    e = SchriefferWolff[{h0, v}, p, n]; {m, states} = SchriefferWolff[{h0, v}, p, n, "Matrix" -> True];
    sector = FockSector[FockSpace[Union[Cases[ToLadderBasis[h0 + v + p], (c | cDag)[i_, _] :> i, Infinity]]]];
    low = Flatten[Position[OccupationBasis[sector], #] & /@ states];
    Union[Flatten[Simplify[Normal[FockMatrix[e, {sector, sector}]][[low, low]] - m]]]],
   {x, {{anderson + {0, -t Sum[PlusHC[cDag[0, s] ** c[1, s]], {s, $Spins}]}, SingleOccupationProjector["d"], 3}, {tJ[3], notDouble[3], 3},
      {{-U Sum[DOp[i] - nTotOp[i]/2, {i, 2}], tJ[2][[2]]}, NonCommutativeMultiply @@ Table[1 - nTotOp[i] + 2 DOp[i], {i, 2}], 4}}}],
  {{0}, {0}, {0}}, TestID -> "SchriefferWolff, general form: the operators give back the matrix (Kondo with a bath, t-J with three sites, pairs)"]
VerificationTest[Quiet[{SchriefferWolff[anderson, nTotOp["d"], 2], SchriefferWolff[anderson + {\[Epsilon] nTotOp[0], 0}, SingleOccupationProjector["d"], 2], SchriefferWolff[anderson, SpOp["d"], 2]}],
  ConstantArray[$Failed, 3], TestID -> "SchriefferWolff, general form: checks"]
VerificationTest[With[{h = hubbardU[{{1, 2}}, 2]}, Quiet[{SchriefferWolff[N[h], U, 2], SchriefferWolff[h, V, 2], SchriefferWolff[h, U, 2, "N" -> 1], SchriefferWolff[h, U, 2, "N" -> 9], SchriefferWolff[h + c[1, up], U, 2],
     SchriefferWolff[h + U (cDag[1, up] ** c[2, up] + cDag[2, up] ** c[1, up]), U, 2], SchriefferWolff[c["a"] ** cDag["a"] U, U, 2]}]],
  ConstantArray[$Failed, 7], TestID -> "SchriefferWolff checks the Hamiltonian"]

(* ---------------------------------------------------------------- symmetries *)
VerificationTest[Module[{sp = FockSpace[{1, 2}, "Orbitals" -> {"s", "p"}], ph},
   ph = ParticleHoleOperator[sp];
   Max@Table[Max@Abs[ph . FockMatrix[a, sp] . Transpose[ph] - FockMatrix[cDag @@ a, sp]], {a, sp["Modes"]}]],
  0, TestID -> "particle-hole: P c P^-1 = cDag"]
VerificationTest[Module[{sp = FockSpace[{1, 2}], tr, v},
   tr = TimeReversal[sp]; SeedRandom[3]; v = RandomComplex[{-1 - I, 1 + I}, 16];
   Max@Table[Max[Abs[tr["Apply"][FockMatrix[c[i, $Spins[[p]]], sp] . tr["Inverse"][v]] -
        Sum[MatrixExp[I Pi/2 PauliMatrix[2]][[p, q]] FockMatrix[c[i, $Spins[[q]]], sp], {q, 2}] . v]], {i, 2}, {p, 2}]],
  0., SameTest -> (Abs[#1 - #2] < 10^-10 &), TestID -> "time reversal"]
VerificationTest[With[{sp = FockSpace[{1}]}, {Normal[ParticleHoleOperator[sp, 3, 2]] == IdentityMatrix[4],
    Normal[ParticleHoleOperator[sp, 0, 2]] == Normal[ParticleHoleOperator[sp, 1, 2]], Quiet[TimeReversal[FockSpace[{1}, "Spins" -> None]]]}],
  {True, True, $Failed}, TestID -> "symmetries: ranges, spinless spaces"]

(* ---------------------------------------------------------------- input checks *)
sp4 = FockSpace[{1, 2}]; s4 = FockSector[sp4, "N" -> 2];
VerificationTest[TimeConstrained[{Quiet[ladder[s4, {5}]], Quiet[ladder[sp4, {0}]], Quiet[fockOperator[sp4, {{1, {7, -1}}}]], Quiet[ladder[{s4, FockSector[FockSpace[{1, 2, 3}], "N" -> 2]}, {1}]]}, 10],
  ConstantArray[$Failed, 4], TestID -> "invalid mode indices"]
VerificationTest[Module[{s = FockSector[sp4, "N" -> 2, "Counts" -> {{{1, 2}, 1}}], h, terms},
   terms = {{1, {1, -2}}, {1, {2, -1}}, {1, {3, -4}}, {1, {4, -3}}, {2, {1, -1, 3, -3}}};
   h = fockOperator[s, terms];
   {Dimensions[h] == {s["Dimension"], s["Dimension"]}, Dimensions[ladder[s, {1, -3}]] == {FockSector[sp4, "N" -> 2, "Counts" -> {{{1, 2}, 2}}]["Dimension"], s["Dimension"]},
    Max[Abs[h - SectorBlock[fockOperator[sp4, terms], s]]] == 0}],
  {True, True, True}, TestID -> "Counts sectors"]
VerificationTest[{Block[{$FockFullLimit = 2}, Quiet[FockSector[FockSpace[{"p", "q"}]]]], FockSectorQ[FockSector[FockSpace[{"p", "q"}]]]},
  {$Failed, True}, TestID -> "failed sectors are not cached"]
VerificationTest[Module[{hx, g1, g2, g3},
   hx = dimer + 0.7 FockMatrix[SpOp[1] + SmOp[1], dimerSpace];          (* a transverse field on site 1: conserves N, not Sz *)
   g1 = LehmannGreen[hx, dimerSpace, Range[4]]; g2 = LehmannGreen[hx, dimerSpace, Range[4], "UseSz" -> False];
   g3 = LehmannGreen[SectorBlock[hx, #] &, dimerSpace, Range[4], "UseSz" -> False];
   {Max[Abs[Sort[g1["Poles"]] - Sort[g2["Poles"]]]] < 10^-10, Max[Abs[Total[g1["Residues"]] - IdentityMatrix[4]]] < 10^-10,
    Max[Abs[Sort[g3["Poles"]] - Sort[g2["Poles"]]]] < 10^-10}],
  {True, True, True}, TestID -> "LehmannGreen without Sz conservation, H as a function"]
VerificationTest[Module[{a = FockSector[sp4, "N" -> 1], b = FockSector[sp4, "N" -> 2]},
   {Dimensions[fockOperator[{a, b}, {{1, {1}}, {2, {3}}}]], Dimensions[fockOperator[a, {}]], Dimensions[FockMatrix[Sum[nOp @@ m, {m, sp4["Modes"]}], {a, a}]],
    Length[ladder[FockSector[sp4, "N" -> 1, "Sz" -> 1], {}]], Quiet[ladder[{a, FockSector[FockSpace[{1, 2, 3}], "N" -> 2]}, {1}]]}],
  {{6, 4}, {4, 4}, {4, 4}, 0, $Failed}, TestID -> "explicit pairs, empty terms, empty sectors"]
VerificationTest[{Quiet[SpinSquared[FockSpace[{1, 2}, "Spins" -> None]]], Quiet[BasisState[sp4, {1, 0}]], Quiet[StateToKet[s4, {1, 0}]],
   FockSector[sp4, "Counts" -> {{{1, 1}, 1}}]["Dimension"] == FockSector[sp4, "Counts" -> {{{1}, 1}}]["Dimension"],
   Quiet[FockSector[sp4, "Counts" -> {{{9}, 1}}]], Quiet[OccupationBasis[3]], Quiet[FockSpace[{1, 2}, {1}]],
   Block[{$FockFullLimit = 2}, Quiet[{StateToKet[FockSpace[{"u", "v"}], {1}], FockMatrix[nOp["u", up], FockSpace[{"u", "v"}]]}]]},
  {$Failed, $Failed, $Failed, True, $Failed, $Failed, $Failed, {$Failed, $Failed}}, TestID -> "input checks"]
VerificationTest[{Quiet[LehmannGreen[IdentityMatrix[3], dimerSpace, Range[4]]], Quiet[LehmannGreen[dimer, FockSpace[{1, 2}, "Spins" -> None], {1}, "UseSz" -> True]],
   Quiet[LehmannGreen[fockOperator[#, {{1, {1, 2}}}] &, dimerSpace, Range[4]]], Quiet[LehmannGreen[dimer, dimerSpace, {c[3, up]}]]},
  {$Failed, $Failed, $Failed, $Failed}, TestID -> "LehmannGreen checks its Hamiltonian and modes"]
VerificationTest[With[{sec = FockSector[dimerSpace, "N" -> 2, "Sz" -> 0]}, StateToKet[sec, {0, 1, -1, 0}/Sqrt[2]]],
  Ket[{{"\[DownArrow]"}, {"\[UpArrow]"}}]/Sqrt[2] - Ket[{{"\[UpArrow]"}, {"\[DownArrow]"}}]/Sqrt[2], TestID -> "StateToKet"]

(* ---------------------------------------------------------------- Jordan-Wigner strings *)
pauliMatrixOf[s_] := Total[KeyValueMap[#2 KroneckerProduct @@ (Characters[#1] /. {"I" -> IdentityMatrix[2], "X" -> PauliMatrix[1], "Y" -> PauliMatrix[2], "Z" -> PauliMatrix[3]}) &, s]];
VerificationTest[With[{h = -t PlusHC[cDag[1, up] ** c[2, up]] + U DOp[1], sp = FockSpace[{1, 2}]}, ToPauliStrings[h, sp]],
  <|"IIII" -> U/4, "IZII" -> -U/4, "XZXI" -> -t/2, "YZYI" -> -t/2, "ZIII" -> -U/4, "ZZII" -> U/4|>, TestID -> "Pauli strings of a hopping and of an interaction"]
VerificationTest[With[{sp = FockSpace[{1, 2}], x = 3 c[2, up] + I cDag[1, up] ** c[2, dn] ** c[1, dn] + q SdotS[1, 2] ** cDag[2, dn]},
   {Union[Flatten[Expand[pauliMatrixOf[ToPauliStrings[x, sp]] - Normal[FockMatrix[x, sp]]]]], NormalOrder[FromPauliStrings[ToPauliStrings[x, sp], sp] - x]}], {{0}, 0}, TestID -> "Pauli strings against the matrix, and back"]
VerificationTest[With[{sp = FockSpace[Range[3], "Spins" -> None]}, AllTrue[StringJoin /@ Tuples[{"I", "X", "Y", "Z"}, 3], Normal[FockMatrix[FromPauliStrings[<|# -> 1|>, sp], sp]] == pauliMatrixOf[<|# -> 1|>] &]],
  True, TestID -> "every Pauli string of three modes as fermions"]
VerificationTest[FromPauliStrings[<|"XQ" -> 1|>, FockSpace[{1}]], $Failed, {ToPauliStrings::string}, TestID -> "a wrong Pauli string"]

(* ---------------------------------------------------------------- reduced density matrices *)
VerificationTest[Module[{sp = FockSpace[{1, 2, 3}], v, modes, x},
   SeedRandom[4]; v = Normalize[RandomComplex[{-1 - I, 1 + I}, 64]];
   (* random strings of operators on the sites chosen, given in any order *)
   Max[Abs[Table[modes = Flatten[Table[{c[i, s], cDag[i, s]}, {i, sites}, {s, $Spins}]]; x = NonCommutativeMultiply @@ RandomChoice[modes, 4];
      Tr[ReducedDensityMatrix[v, sp, sites] . FockMatrix[x, {FockSector[FockSpace[sites]], FockSector[FockSpace[sites]]}]] - FockExpectation[x, v, sp], {sites, {{1}, {2}, {1, 3}, {3, 1}, {2, 3}, {3, 2, 1}}}, {6}]]] < 10^-12],
  True, TestID -> "reduced density matrix: the expectation values on some sites"]
VerificationTest[With[{two = FockSector[FockSpace[{1, 2}], "N" -> 2, "Sz" -> 0]}, EntanglementEntropy[(BasisState[two, {1, 0, 0, 1}] - BasisState[two, {0, 1, 1, 0}])/Sqrt[2], two, {1}]], Log[2], TestID -> "entropy of a singlet"]
(* free fermions: the entropy from the eigenvalues of the correlation matrix (Peschel, J. Phys. A 36, L205 (2003)) *)
VerificationTest[Module[{sp = FockSpace[Range[6], "Spins" -> None], sector, v, g, s},
   sector = FockSector[sp, "N" -> 3]; v = LowestStates[FockMatrix[-Sum[PlusHC[cDag[i] ** c[Mod[i, 6] + 1]], {i, 6}] + 0.3 cDag[2] ** c[2], sector], 1][[2, 1]];
   g = Table[FockExpectation[cDag[i] ** c[j], v, sector], {i, 6}, {j, 6}];
   s[sites_] := Total[If[0 < # < 1, -# Log[#] - (1 - #) Log[1 - #], 0] & /@ Chop[Eigenvalues[g[[sites, sites]]]]];
   Max[Abs[Table[EntanglementEntropy[v, sector, sites] - s[sites], {sites, {{1}, {1, 2}, {1, 3}, {2, 4, 5}}}]]] < 10^-8], True, TestID -> "entropy of free fermions"]

(* ---------------------------------------------------------------- effective Hamiltonians with any modes *)
VerificationTest[Module[{n, h}, n[i_, f_] := cDag[i, f] ** c[i, f];
   h = -t Sum[PlusHC[cDag[1, f] ** c[2, f]], {f, {"r", "g", "b"}}] + U Sum[n[i, "r"] ** n[i, "g"] + n[i, "r"] ** n[i, "b"] + n[i, "g"] ** n[i, "b"], {i, 2}];
   {Tally[Eigenvalues[First[SchriefferWolff[h, U, 2, "Matrix" -> True]]]],
    NormalOrder[SchriefferWolff[h, U, 2] - 2 t^2/U Sum[If[f === g, 0, cDag[1, f] ** c[1, g] ** cDag[2, g] ** c[2, f] - n[1, f] ** n[2, g]], {f, {"r", "g", "b"}}, {g, {"r", "g", "b"}}]]}],
  {{{-4 t^2/U, 3}, {0, 6}}, 0}, SameTest -> (Sort[First[#1]] === Sort[First[#2]] && Last[#1] === Last[#2] &), TestID -> "SU(3) exchange of two atoms"]
VerificationTest[NormalOrder[SchriefferWolff[{e cDag["m"] ** c["m"], PlusHC[t1 cDag[1] ** c["m"] + t2 cDag["m"] ** c[2]]}, 1 - cDag["m"] ** c["m"], 2] +
    (t1^2 cDag[1] ** c[1] + t2^2 cDag[2] ** c[2] + t1 t2 PlusHC[cDag[1] ** c[2]])/e], 0, TestID -> "spinless dots coupled through an empty one"]
VerificationTest[Module[{h = -t Sum[PlusHC[cDag[1, s] ** c[2, s]], {s, $Spins}]},
   NormalOrder[SchriefferWolff[{-U/2 Sum[(nTotOp[i] - 1)^2, {i, 2}], h}, (1 - SingleOccupationProjector[1]) ** (1 - SingleOccupationProjector[2]), 2] -
     (-U - 2 t^2/U PlusHC[Bdag[1] ** B[2]] + t^2/U (nTotOp[1] ** nTotOp[2] - nTotOp[1] - nTotOp[2]))]], 0, TestID -> "pairs of the attractive Hubbard model"]
(* two orbitals with the SU(4) interaction, one electron on each site; the states given as a sector *)
VerificationTest[Module[{space = FockSpace[{1, 2}, "Orbitals" -> {"x", "y"}], n, one},
   n[i_] := Sum[cDag[i, o, s] ** c[i, o, s], {o, {"x", "y"}}, {s, $Spins}]; one = FockSector[space, "Counts" -> Table[{Flatten[Table[c[i, o, s], {o, {"x", "y"}}, {s, $Spins}]], 1}, {i, 2}]];
   Sort[Tally[Eigenvalues[First[SchriefferWolff[{U/2 Sum[n[i] ** (n[i] - 1), {i, 2}], -t Sum[PlusHC[cDag[1, o, s] ** c[2, o, s]], {o, {"x", "y"}}, {s, $Spins}]}, one, 2, "Matrix" -> True]]]]]],
  Sort[{{-4 t^2/U, 6}, {0, 10}}], TestID -> "SU(4) exchange, with a sector in place of the projector"]
(* the coupling of two superconductors through a dot changes sign with a spin on the dot: Spivak and Kivelson, Phys. Rev. B 43, 3740 (1991) *)
VerificationTest[Module[{s, v, leads},
   s[i_, SpinUp] := (c[i, SpinUp] + cDag[i, SpinDown])/Sqrt[2]; s[i_, SpinDown] := (c[i, SpinDown] - cDag[i, SpinUp])/Sqrt[2];
   v = w Sum[PlusHC[E^(I If[i == 1, 1, -1] f/4) cDag["d", r] ** s[i, r]], {i, 2}, {r, $Spins}]; leads = g (nTotOp[1] + nTotOp[2]);
   Simplify[Coefficient[Expand[TrigReduce[ExpToTrig[SchriefferWolff[{leads + #1, v}, #2 ** EmptyProjector[1, 2], {4}]]]], Cos[f]] - #3] & @@@
    {{-U/2 nTotOp["d"] + U DOp["d"], SingleOccupationProjector["d"], 6 w^4/(g (2 g + U)^2)}, {e nTotOp["d"] + U DOp["d"], EmptyProjector["d"], -(2 e + 4 g + U) w^4/(2 g (e + g)^2 (2 e + U))}}],
  {0, 0}, TestID -> "Josephson coupling through a dot, 0 and pi"]
VerificationTest[LowestStates[nTotOp[1], FockSpace[{1}], "none"], $Failed, {LowestStates::args}, TestID -> "a call that matches no form"]
