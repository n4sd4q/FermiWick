(* FermiWick test suite. Run with  math -script Tests/RunTests.wls  (or TestReport["Tests/FermiWick.wlt"]). *)

testDir = DirectoryName[$TestFileName]; root = ParentDirectory[testDir];
PacletDirectoryLoad[FileNameJoin[{root, "FermiWick"}]];
Needs["FermiWick`"]; Needs["FermiWick`Gutzwiller`"]; Needs["FermiWick`Fock`"];
VerificationTest[MemberQ[$Packages, "FermiWick`"] && MemberQ[$Packages, "FermiWick`Gutzwiller`"], True, TestID -> "load"]

up = "\[UpArrow]"; dn = "\[DownArrow]";
zeroQ[x_] := AllTrue[Values[OperatorCoefficients[x]], Simplify[#] === 0 &];
conj[e_] := e /. {Complex[a_, b_] :> Complex[a, -b], Conjugate[x_] :> x, (h : \[Chi] | \[CapitalDelta])[a__] :> Conjugate[h[a]]};
hop[i_, j_] := cDag[i, up] ** c[j, up] + cDag[i, dn] ** c[j, dn];
pairDag[i_, j_] := cDag[i, up] ** cDag[j, dn] - cDag[i, dn] ** cDag[j, up];
pair[i_, j_] := c[j, dn] ** c[i, up] - c[j, up] ** c[i, dn];
bond[i_, j_, t_, d_] := t hop[i, j] + conj[t] hop[j, i] + d pairDag[i, j] + conj[d] pair[i, j];
x[a_, b_] := If[OrderedQ[{a, b}], \[Chi][a, b], Conjugate[\[Chi][b, a]]]; d[a_, b_] := \[CapitalDelta] @@ Sort[{a, b}]; ds[a_, b_] := Conjugate[d[a, b]];
sing = SpinSingletState[]; pairing = SpinSingletState["Pairing" -> \[CapitalDelta]];

(* ---------------------------------------------------------------- algebra *)
VerificationTest[NormalOrder[c[1, up] ** cDag[1, up]], 1 - cDag[1, up] ** c[1, up], TestID -> "CAR"]
VerificationTest[NormalOrder[c[1, up] ** c[1, up]], 0, TestID -> "Pauli"]
VerificationTest[NormalOrder[(2 c[1, up]) ** (a cDag[2, dn] + b c[3, up])], -2 a cDag[2, dn] ** c[1, up] + 2 b c[1, up] ** c[3, up],
  TestID -> "linearity of **"]
VerificationTest[ToSpinChargeBasis[SdotScrossS[j, i, k]], -SdotScrossS[i, j, k], TestID -> "recognition of the chirality"]
VerificationTest[NormalOrder[SpinOperator[i, 1]\[CenterDot]SpinOperator[j, 1] + SpinOperator[i, 2]\[CenterDot]SpinOperator[j, 2] +
   SpinOperator[i, 3]\[CenterDot]SpinOperator[j, 3] - SdotS[i, j]], 0, TestID -> "S.S from the components"]
VerificationTest[NormalOrder[OperatorCommutator[SzOp[1], c[1, up]]], -c[1, up]/2, TestID -> "commutator"]

(* ---------------------------------------------------------------- mean field of the spin operators and of the Hubbard interaction *)
VerificationTest[Simplify[WickVEV[SdotS[1, 2], pairing] + 3/2 (x[1, 2] x[2, 1] + d[1, 2] ds[1, 2])], 0, TestID -> "<S.S> with pairing"]
z = x[1, 2] x[2, 3] x[3, 1] + x[1, 2] ds[2, 3] d[3, 1] + x[2, 3] ds[3, 1] d[1, 2] + x[3, 1] ds[1, 2] d[2, 3];
chir = WickVEV[SdotScrossS[1, 2, 3], pairing];
VerificationTest[Simplify[chir - 3/(2 I) (z - conj[z])], 0, TestID -> "<S.(SxS)> with pairing"]
VerificationTest[zeroQ[MeanField[SdotS[1, 2], pairing] -
   (bond[1, 2, -3/4 x[2, 1], 3/4 d[1, 2]] + 3/2 (x[1, 2] x[2, 1] + d[1, 2] ds[1, 2]))], True, TestID -> "MeanField[S.S]"]
dt[a_, b_, k_] := 3 I/4 (x[b, k] x[k, a] + ds[b, k] d[k, a]);
dD[a_, b_, k_] := 3 I/4 (x[k, b] d[k, a] - x[k, a] d[b, k]);
VerificationTest[zeroQ[MeanField[-SdotScrossS[1, 2, 3], pairing] -
   (Total[bond[#1, #2, dt[#1, #2, #3], dD[#1, #2, #3]] & @@@ {{1, 2, 3}, {2, 3, 1}, {3, 1, 2}}] + 2 chir)], True,
  TestID -> "MeanField[-S.(SxS)]"]
VerificationTest[zeroQ[MeanField[DOp[1], SpinSingletState["Filling" -> \[Nu], "Pairing" -> \[CapitalDelta], "OnSitePairing" -> \[Eta]]] -
   (\[Nu] nTotOp[1] - \[Eta] cDag[1, up] ** cDag[1, dn] - Conjugate[\[Eta]] c[1, dn] ** c[1, up] - \[Nu]^2 - \[Eta] Conjugate[\[Eta]])], True,
  TestID -> "MeanField of Hubbard U: Hartree + BCS"]
VerificationTest[With[{st = SpinSingletState["Filling" -> \[Nu], "Pairing" -> \[CapitalDelta], "OnSitePairing" -> \[Eta]]},
   AllTrue[{SdotS[1, 2], SdotScrossS[1, 2, 3], DOp[1], nTotOp[1] ** nTotOp[2], SdotS[1, 2] ** SzOp[3]},
    Simplify[WickVEV[MeanField[#, st], st] - WickVEV[#, st]] === 0 &]], True, TestID -> "<MeanField[X]> = <X>"]

(* ---------------------------------------------------------------- states *)
rulesState = GaussianState[{{cDag[i_, s_], c[j_, t_]} :> KroneckerDelta[s, t] If[i === j, 1/2, x[i, j]]}];
VerificationTest[Simplify[WickVEV[SdotScrossS[1, 2, 3], rulesState] - WickVEV[SdotScrossS[1, 2, 3], sing]], 0,
  TestID -> "state from rules = SpinSingletState (<c cDag> from the anticommutator)"]
VerificationTest[Simplify[WickVEV[SdotS[1, 2], StateSelect[pairing, ! AnomalousPairQ[##] &]] - WickVEV[SdotS[1, 2], sing]], 0,
  TestID -> "StateSelect without anomalous contractions"]
VerificationTest[WickVEV[SdotS[1, 2], StateSelect[sing, LocalPairQ]], 0, TestID -> "StateSelect local only: S.S has no local part"]
VerificationTest[With[{g = WickVEV[SdotS[1, 2], GaussianState["Charge"]] /. \[Chi][a_, b_, s_, t_] :> KroneckerDelta[s, t] If[a === b, 1/2, x[a, b]]},
   Simplify[g + 3/2 x[1, 2] x[2, 1]]], 0, TestID -> "the general state with a spin-independent hopping reduces to the singlet one"]
VerificationTest[GutzwillerVEV[GutzwillerProjector[i]\[CenterDot]GutzwillerProjector[i]], 1, TestID -> "<P_G^2> = 1 at half filling"]

(* ---------------------------------------------------------------- numbers: exact Fock space of 3 sites (FockMatrix) *)
modes = Tuples[{{1, 2, 3}, {up, dn}}]; nm = Length[modes]; sp3 = FockSpace[{1, 2, 3}];
jw = Normal[FockMatrix[c @@ #, sp3]] & /@ modes;              (* the matrices of c on the modes, in this order (FermiWick`Fock`) *)
SeedRandom[7];
hA = RandomComplex[{-1 - I, 1 + I}, {nm, nm}]; hA = hA + ConjugateTranspose[hA];
hB = RandomComplex[{-1 - I, 1 + I}, {nm, nm}]; hB = hB - Transpose[hB];
hFock = Sum[hA[[a, b]] ConjugateTranspose[jw[[a]]] . jw[[b]] + hB[[a, b]] ConjugateTranspose[jw[[a]]] . ConjugateTranspose[jw[[b]]] +
     Conjugate[hB[[a, b]]] jw[[b]] . jw[[a]], {a, nm}, {b, nm}];
omega = With[{e = MatrixExp[-1.3 hFock]}, e/Tr[e]];
mat[op_] := Normal[FockMatrix[op, sp3]];
toMatrix[expr_] := Normal[FockMatrix[expr, sp3]];
numbers = {\[Chi][a_, b_, s_, t_] :> Tr[omega . mat[cDag[a, s]] . mat[c[b, t]]], \[CapitalDelta][a_, b_, s_, t_] :> Tr[omega . mat[c[a, s]] . mat[c[b, t]]]};
gen = GaussianState[];
tests = {SdotS[1, 2], SdotScrossS[1, 2, 3], DOp[1] ** DOp[2], nTotOp[1] ** SzOp[2] ** SpOp[3], Bdag[1] ** B[3] ** nTotOp[2]};
VerificationTest[Max[Abs[(WickVEV[#, gen] /. numbers) - Tr[omega . toMatrix[#]] & /@ tests]] < 10^-10, True,
  TestID -> "WickVEV = exact Fock-space value (general state with pairing)"]
VerificationTest[Max[Abs[(WickVEV[MeanField[#, gen], gen] /. numbers) - Tr[omega . toMatrix[#]] & /@ tests]] < 10^-10, True,
  TestID -> "<MeanField[X]> = exact <X>"]

(* ---------------------------------------------------------------- conveniences *)
VerificationTest[{c[1, SpinUp], $Spins}, {c[1, "\[UpArrow]"], {"\[UpArrow]", "\[DownArrow]"}}, TestID -> "SpinUp, SpinDown, $Spins"]
VerificationTest[With[{h = Sum[cDag[1, s] ** c[2, s], {s, $Spins}]},
   {OperatorCoefficients[3 h, cDag[1, SpinUp] ** c[2, SpinUp]], OperatorCoefficients[3 h, c[2, SpinUp] ** cDag[1, SpinUp]]}], {3, -3},
  TestID -> "OperatorCoefficients of a monomial in any order"]

(* ---------------------------------------------------------------- LaTeX and Wick written out *)
VerificationTest[With[{x = c[1, SpinUp] ** cDag[2, SpinUp] ** c[2, SpinUp] ** cDag[1, SpinUp] ** cDag[3, SpinDown] ** c[3, SpinDown]},
   Simplify[Total[#["Sign"] #["Value"] & /@ WickPairings[x, pairing]] - WickVEV[x, pairing, "NormalOrder" -> False]]], 0,
  TestID -> "WickPairings sum to WickVEV"]
VerificationTest[StringContainsQ[WickTeX[cDag[1, SpinUp] ** c[2, SpinUp] ** cDag[2, SpinUp] ** c[1, SpinUp]], "\\wick{\\c2 c^\\dagger_{1\\uparrow} \\c1 c_{2\\uparrow}"],
  True,
  TestID -> "WickTeX"]
VerificationTest[ToTeX[SdotS[1, 2] + cDag[1, SpinUp] ** c[2, SpinDown] + SzOp[3]], "c^\\dagger_{1\\uparrow}c_{2\\downarrow}+\\mathbf S_{1}\\cdot\\mathbf S_{2}+S^z_{3}",
  TestID -> "ToTeX"]
VerificationTest[ToTeX /@ {SdotS[atom[i, a], atom[i, b]] + nTotOp[atom[i, a]]/4, cDag[atom[1, a], SpinUp] ** c[atom[2, b], SpinUp], \[Chi][atom[i, a], atom[j, b]], nTotOp[{1, 2}], c[i + 1, s]},
  {"\\mathbf S_{ia}\\cdot\\mathbf S_{ib}+\\frac{n_{ia}}{4}", "c^\\dagger_{1a\\uparrow}c_{2b\\uparrow}", "\\chi_{ia,jb}", "n_{(1,2)}", "c_{i+1s}"},
  TestID -> "ToTeX of a site that holds an orbital, or its coordinates"]
VerificationTest[ToTeX[cDag[cu[i, a], SpinUp] ** c[ox[j, x], SpinUp]], "c^\\dagger_{\\text{cu}_{ia}\\uparrow}c_{\\text{ox}_{jx}\\uparrow}",
  TestID -> "ToTeX of orbitals of two kinds keeps their names"]
VerificationTest[WickTeX[cDag[atom[1, a], SpinUp] ** c[atom[2, b], SpinUp]],
  "\\langle c^\\dagger_{1a\\uparrow} c_{2b\\uparrow}\\rangle = \\wick{\\c1 c^\\dagger_{1a\\uparrow} \\c1 c_{2b\\uparrow}} = \\chi_{1a,2b}",
  TestID -> "WickTeX of a site that holds an orbital"]

(* ---------------------------------------------------------------- states from symmetries *)
VerificationTest[Simplify[WickVEV[SdotScrossS[1, 2, 3], GaussianState[{"SpinRotation", "Charge"}, "Filling" -> 1/2]] -
   WickVEV[SdotScrossS[1, 2, 3], sing]], 0, TestID -> "GaussianState[{SpinRotation, Charge}] = SpinSingletState"]
VerificationTest[ContractionTable[GaussianState[{"SpinRotation", "TimeReversal"}], {1, 2}, "Normal"],
  {{\[Chi][1, 1], 0, \[Chi][1, 2], 0}, {0, \[Chi][1, 1], 0, \[Chi][1, 2]}, {\[Chi][1, 2], 0, \[Chi][2, 2], 0}, {0, \[Chi][1, 2], 0, \[Chi][2, 2]}},
  TestID -> "SU(2) and time reversal: real symmetric hopping"]
VerificationTest[ContractionTable[GaussianState["SpinRotationZ"], {1, 2}, "Anomalous"][[{1, 2}, {3, 4}]], {{0, \[CapitalDelta][1, 2, up, dn]}, {\[CapitalDelta][1, 2, dn, up], 0}},
  TestID -> "rotations about z: the pairing joins opposite spins"]
VerificationTest[{ContractionTable[GaussianState[], {1}, "Normal"], ContractionTable[GaussianState["Charge"], {1, 2}, "Anomalous"]},
  {{{\[Chi][1, 1, up, up], \[Chi][1, 1, up, dn]}, {Conjugate[\[Chi][1, 1, up, dn]], \[Chi][1, 1, dn, dn]}}, ConstantArray[0, {4, 4}]},
  TestID -> "the general state has every contraction; charge conservation removes the pairing"]
VerificationTest[GaussianState["Foo"], $Failed, {GaussianState::sym}, TestID -> "unknown symmetry"]

(* the amplitudes of Gibbs states of quadratic Hamiltonians with a given symmetry: the components that the symmetry removes vanish *)
pauli = {{{0, 1}, {1, 0}}, {{0, -I}, {I, 0}}, {{1, 0}, {0, -1}}}; eps = {{0, 1}, {-1, 0}};
gibbs[hA_, hB_] := With[{h = Sum[hA[[a, b]] ConjugateTranspose[jw[[a]]] . jw[[b]] + hB[[a, b]] ConjugateTranspose[jw[[a]]] . ConjugateTranspose[jw[[b]]] +
       Conjugate[hB[[a, b]]] jw[[b]] . jw[[a]], {a, nm}, {b, nm}]}, With[{e = MatrixExp[-1.1 h]}, e/Tr[e]]];
hopOf[w_, i_, j_, s_, t_] := Tr[w . mat[cDag[i, s]] . mat[c[j, t]]];
pairOf[w_, i_, j_, s_, t_] := Tr[w . mat[c[i, s]] . mat[c[j, t]]];
spinMat[m_] := ArrayFlatten[Table[m[i, j], {i, 3}, {j, 3}]];  (* 6 x 6 with modes (site, spin) *)
SeedRandom[11];
rs := RandomReal[{-1, 1}, {3, 3}];
symm[m_] := m + Transpose[m]; anti[m_] := m - Transpose[m];
VerificationTest[Module[{w = gibbs[hA, hB], num},
   num = {\[Chi][i_, j_, s_, t_] :> hopOf[w, i, j, s, t], \[CapitalDelta][i_, j_, s_, t_] :> pairOf[w, i, j, s, t]};
   Max[Abs[(WickVEV[#, GaussianState[]] /. num) - Tr[w . toMatrix[#]] & /@ tests]] < 10^-10], True,
  TestID -> "general state = exact Fock-space values"]
VerificationTest[Module[{a = symm[rs], b = symm[rs], w, num},
   w = gibbs[spinMat[a[[#1, #2]] IdentityMatrix[2] &], spinMat[b[[#1, #2]] eps &]/2];
   num = {\[Chi][i_, j_] :> hopOf[w, i, j, up, up], \[CapitalDelta][i_, j_] :> pairOf[w, i, j, up, dn]};
   {Max[Abs[(WickVEV[#, GaussianState["SpinRotation"]] /. num) - Tr[w . toMatrix[#]] & /@ tests]] < 10^-10,
    Max[Abs[Flatten[Table[{hopOf[w, i, j, up, up] - hopOf[w, i, j, dn, dn], hopOf[w, i, j, up, dn], pairOf[w, i, j, up, dn] + pairOf[w, i, j, dn, up], pairOf[w, i, j, up, up]},
        {i, 3}, {j, 3}]]]] < 10^-10}], {True, True}, TestID -> "SU(2) Hamiltonian: one hopping and the singlet pairing"]
VerificationTest[Module[{a = symm[rs], az = symm[rs], b = rs, w, num},
   w = gibbs[spinMat[a[[#1, #2]] IdentityMatrix[2] + az[[#1, #2]] pauli[[3]] &], spinMat[b[[#1, #2]] {{0, 1}, {0, 0}} &]];
   num = {\[Chi][i_, j_, s_] :> hopOf[w, i, j, s, s], \[CapitalDelta][i_, j_, s_, t_] :> pairOf[w, i, j, s, t]};
   {Max[Abs[(WickVEV[#, GaussianState["SpinRotationZ"]] /. num) - Tr[w . toMatrix[#]] & /@ tests]] < 10^-10,
    Max[Abs[Flatten[Table[{hopOf[w, i, j, up, dn], pairOf[w, i, j, up, up], pairOf[w, i, j, dn, dn]}, {i, 3}, {j, 3}]]]] < 10^-10}], {True, True},
  TestID -> "Sz-conserving Hamiltonian: the hopping keeps the spin, the pairing joins opposite spins"]
VerificationTest[Module[{a = symm[rs], bs = Table[anti[rs], 3], p = symm[rs], w, num},
   w = gibbs[spinMat[a[[#1, #2]] IdentityMatrix[2] + I Sum[bs[[k, #1, #2]] pauli[[k]], {k, 3}] &], spinMat[p[[#1, #2]] eps &]/2];
   num = {\[Chi][i_, j_, s_, t_] :> hopOf[w, i, j, s, t], \[CapitalDelta][i_, j_, s_, t_] :> pairOf[w, i, j, s, t]};
   {Max[Abs[(WickVEV[#, GaussianState["TimeReversal"]] /. num) - Tr[w . toMatrix[#]] & /@ tests]] < 10^-10,
    Max[Abs[Flatten[Table[{hopOf[w, i, j, dn, dn] - Conjugate[hopOf[w, i, j, up, up]], hopOf[w, i, j, dn, up] + Conjugate[hopOf[w, i, j, up, dn]],
         pairOf[w, i, j, dn, up] + Conjugate[pairOf[w, i, j, up, dn]], pairOf[w, i, j, dn, dn] - Conjugate[pairOf[w, i, j, up, up]]}, {i, 3}, {j, 3}]]]] < 10^-10}],
  {True, True}, TestID -> "time-reversal invariant Hamiltonian: the components of opposite spins are conjugates"]

(* ---------------------------------------------------------------- Hermitian conjugate *)
VerificationTest[Dagger[2 I J cDag[1, up] ** c[2, dn] + \[Chi][1, 2] SpOp[1] ** Bdag[2]],
  -2 I J cDag[2, dn] ** c[1, up] + Conjugate[\[Chi][1, 2]] B[2] ** SmOp[1], TestID -> "Dagger: order, operators, coefficients"]
VerificationTest[{Dagger[SdotS[1, 2]], Dagger[SdotScrossS[1, 2, 3]], Dagger[t Exp[I \[CurlyPhi]] c[1, up]], Dagger[g c[1, up], "Complex" -> {g}]},
  {SdotS[1, 2], SdotScrossS[1, 2, 3], t Exp[-I \[CurlyPhi]] cDag[1, up], Conjugate[g] cDag[1, up]}, TestID -> "Dagger: Hermitian operators, real and complex symbols"]
VerificationTest[With[{a = x[1, 2] cDag[1, up] ** c[2, dn] + 3 SzOp[1], b = SpOp[2] ** c[3, up] + I DOp[1]},
   AllTrue[Values[OperatorCoefficients[Dagger[a ** b] - Dagger[b] ** Dagger[a]]], Simplify[#] === 0 &]], True, TestID -> "(AB)^dagger = B^dagger A^dagger"]
VerificationTest[{HermitianOperatorQ[MeanField[SdotS[1, 2], pairing]], HermitianOperatorQ[MeanField[-Jc SdotScrossS[1, 2, 3], pairing]],
   HermitianOperatorQ[cDag[1, up] ** c[2, up]], HermitianOperatorQ[PlusHC[t cDag[1, up] ** c[2, up]]]}, {True, True, False, True},
  TestID -> "mean-field Hamiltonians are Hermitian; PlusHC"]
VerificationTest[DefineOperator[HopT, 2, (cDag[#1, up] ** c[#2, up] + cDag[#1, dn] ** c[#2, dn]) &, Subscript["T", Row[{#1, #2}]] &];
  {ToSpinChargeBasis[cDag[2, up] ** c[1, up] + cDag[2, dn] ** c[1, dn]], ToSpinChargeBasis[Dagger[HopT[1, 2]]]}, {HopT[2, 1], HopT[2, 1]},
  TestID -> "recognition with sites out of order keeps the fermion sign"]

(* ---------------------------------------------------------------- modes with any labels *)
VerificationTest[{NormalOrder[c[1] ** cDag[1]], NormalOrder[c[i] ** cDag[j]]}, {1 - cDag[1] ** c[1], -cDag[j] ** c[i]},
  TestID -> "spinless fermions c[i]"]
VerificationTest[DeclareModeLabels[{"Momentum"}];
  {NormalOrder[c[k] ** cDag[q]],
   Simplify[WickVEV[cDag[k] ** c[k] ** cDag[q] ** c[q], GaussianState[{{cDag[k1_], c[k2_]} :> KroneckerDelta[k1, k2] nk[k1]}]] -
     (nk[k] nk[q] + KroneckerDelta[k, q] nk[k] (1 - nk[k]))]},
  {KroneckerDelta[k, q] - cDag[q] ** c[k], 0}, TestID -> "momentum labels: symbolic deltas are kept"]
VerificationTest[DeclareModeLabels[{"Site"}]; NormalOrder[c[k] ** cDag[q]], -cDag[q] ** c[k], TestID -> "back to site labels"]
VerificationTest[DeclareModeLabels[{"Site", "Orbital", "Spin"}]; NormalOrder[c[1, a, up] ** cDag[1, b, up]],
  KroneckerDelta[a, b] - cDag[1, b, up] ** c[1, a, up], TestID -> "orbital labels: symbolic delta"]
modes8 = Tuples[{{1, 2}, {1, 2}, {up, dn}}]; sp8 = FockSpace[{1, 2}, "Orbitals" -> {1, 2}];
jw8 = Normal[FockMatrix[c @@ #, sp8]] & /@ modes8;
mat8[op_] := Normal[FockMatrix[op, sp8]];
toMatrix8[expr_] := Normal[FockMatrix[expr, sp8]];
VerificationTest[Module[{a8, b8, h8, w8, num, ops},
   SeedRandom[5]; a8 = RandomComplex[{-1 - I, 1 + I}, {8, 8}]; a8 = a8 + ConjugateTranspose[a8]; b8 = RandomComplex[{-1 - I, 1 + I}, {8, 8}]; b8 = b8 - Transpose[b8];
   h8 = Sum[a8[[p, q]] ConjugateTranspose[jw8[[p]]] . jw8[[q]] + b8[[p, q]] ConjugateTranspose[jw8[[p]]] . ConjugateTranspose[jw8[[q]]] +
       Conjugate[b8[[p, q]]] jw8[[q]] . jw8[[p]], {p, 8}, {q, 8}];
   w8 = With[{e = MatrixExp[-0.9 h8]}, e/Tr[e]];
   num = {\[Chi][i_, j_, o_, q_, s_, t_] :> Tr[w8 . mat8[cDag[i, o, s]] . mat8[c[j, q, t]]], \[CapitalDelta][i_, j_, o_, q_, s_, t_] :> Tr[w8 . mat8[c[i, o, s]] . mat8[c[j, q, t]]]};
   ops = {cDag[1, 1, up] ** c[2, 2, dn] ** cDag[2, 1, dn] ** c[1, 2, up], cDag[1, 2, up] ** cDag[2, 1, dn] ** c[1, 1, dn] ** c[2, 2, up],
     Sum[cDag[1, o, s] ** c[2, o, s], {o, 2}, {s, {up, dn}}] ** Sum[cDag[2, o, s] ** c[1, o, s], {o, 2}, {s, {up, dn}}]};
   Max[Abs[(WickVEV[#, GaussianState[]] /. num) - Tr[w8 . toMatrix8[#]] & /@ ops]] < 10^-10], True,
  TestID -> "two orbitals with spin: Wick = exact Fock-space values"]

(* ---------------------------------------------------------------- the banner and the update check, without the network *)
(* the answer of GitHub read from a saved one (LatestRelease.json, the release 0.2.0, trimmed; its text is UTF-8); the line
   of a newer release (the next patch of the version loaded); the once-a-day rule in a temporary directory; loading in a
   script, which never checks; the setting typed before the package is loaded *)
VerificationTest[FermiWick`Private`newerVersionQ @@@ {{"0.10.0", "0.9.0"}, {"0.9.0", "0.10.0"}, {"v0.2.0", "0.2.0"}, {"1.0.0", "0.99.99"},
    {"0.2.1", "0.2.0"}, {"v0.3.0-rc1", "0.2.0"}, {"0.3", "0.2.0"}, {"version 0.3.0", "0.2.0"}},
  {True, False, False, True, True, False, False, False}, TestID -> "update check: versions compared number by number"]
latestAnswer = FromCharacterCode[BinaryReadList[FileNameJoin[{testDir, "LatestRelease.json"}]], "UTF-8"];
latestRelease = <|"Version" -> "0.2.0", "Paclet" -> "https://github.com/n4sd4q/FermiWick/releases/download/v0.2.0/FermiWick-0.2.0.paclet",
   "Page" -> "https://github.com/n4sd4q/FermiWick/releases/tag/v0.2.0"|>;
VerificationTest[{Max[ToCharacterCode[latestAnswer]] > 127, FermiWick`Private`latestReleaseOf[latestAnswer]},
  {True, latestRelease}, TestID -> "update check: the latest release read from an answer of GitHub (text beyond ASCII)"]
VerificationTest[FermiWick`Private`latestReleaseOf /@ {
    StringReplace[latestAnswer, "\"draft\": false" -> "\"draft\": true"],
    StringReplace[latestAnswer, "\"prerelease\": false" -> "\"prerelease\": true"],
    StringReplace[latestAnswer, "\"tag_name\": \"v0.2.0\"" -> "\"tag_name\": \"v0.3.0-rc1\""],
    StringReplace[latestAnswer, "github.com/n4sd4q/FermiWick/releases/download" -> "example.com/releases/download"],
    StringReplace[latestAnswer, "/FermiWick-0.2.0.paclet\"" -> "/a\\\"]; Quit[]; (\\\".paclet\""],
    "{\"message\": \"API rate limit exceeded\", \"documentation_url\": \"https://docs.github.com/rest\"}", "<html>offline</html>", $Failed},
  ConstantArray[$Failed, 8], TestID -> "update check: no release for a draft, a pre-release, a malformed tag, a paclet elsewhere or with a quote, an error"]
nextVersion = StringRiffle[ToString /@ (FermiWick`Private`versionNumbers[$FermiWickVersion] + {0, 0, 1}), "."];
newerRelease = FermiWick`Private`latestReleaseOf[StringReplace[latestAnswer, "0.2.0" -> nextVersion]];
VerificationTest[With[{paclet = "https://github.com/n4sd4q/FermiWick/releases/download/v" <> nextVersion <> "/FermiWick-" <> nextVersion <> ".paclet"},
   {FermiWick`Private`newerVersionQ[newerRelease["Version"], $FermiWickVersion],
    FermiWick`Private`newerVersionQ[latestRelease["Version"], $FermiWickVersion],
    Cases[FermiWick`Private`loadBanner[], Column[lines_List, ___] :> Length[lines], Infinity],
    Cases[FermiWick`Private`loadBanner[newerRelease], Column[lines_List, ___] :> Length[lines], Infinity],
    Cases[FermiWick`Private`updateNotice[newerRelease], Hyperlink[_, url_] :> url, Infinity] === {"https://github.com/n4sd4q/FermiWick/releases/tag/v" <> nextVersion},
    Cases[FermiWick`Private`updateNotice[newerRelease], Defer[e_] :> HoldForm[e], Infinity] === {HoldForm[PacletInstall[paclet]]},
    FermiWick`Private`updateNoticeText[newerRelease] === "FermiWick " <> nextVersion <> " is available (" <> $FermiWickVersion <>
      " is loaded): PacletInstall[\"" <> paclet <> "\"]"}],
  {True, False, {2}, {3}, True, True, True}, TestID -> "update check: the line of a newer release under the banner, and as text"]
VerificationTest[Module[{dir = CreateDirectory[], r},
   r = {FermiWick`Private`updateCheckDueQ[FileNameJoin[{dir, "a"}], "2026-11-10"], FermiWick`Private`updateCheckDueQ[FileNameJoin[{dir, "a"}], "2026-11-10"],
     FermiWick`Private`updateCheckDueQ[FileNameJoin[{dir, "a"}], "2026-11-11"], StringTrim[ReadString[FileNameJoin[{dir, "a", "LastUpdateCheck.txt"}]]],
     Quiet[FermiWick`Private`updateCheckDueQ[FileNameJoin[{dir, "a", "LastUpdateCheck.txt", "b"}], "2026-11-10"]]};
   DeleteDirectory[dir, DeleteContents -> True]; r],
  {True, False, True, "2026-11-11", True}, TestID -> "update check: at most once a day; a date that cannot be kept means a check"]
(* in fresh kernels (scripts): loading prints nothing and asks nothing; $FermiWickUpdateCheck = False typed before loading is the
   package's setting and the symbol typed is removed; loading again keeps the setting *)
freshKernel[code_String] := Module[{file = FileNameJoin[{$TemporaryDirectory, "fw_check_" <> ToString[RandomInteger[10^9]] <> ".wl"}], out},
   Export[file, "PacletDirectoryLoad[" <> ToString[FileNameJoin[{root, "FermiWick"}], InputForm] <> "];\n" <> code, "Text"];
   out = RunProcess[{First[$CommandLine], "-script", file}, "StandardOutput"]; DeleteFile[file]; StringTrim[out]];
VerificationTest[{freshKernel["Needs[\"FermiWick`\"];"],
   freshKernel["$FermiWickUpdateCheck = False;\nNeeds[\"FermiWick`\"];\nPrint[ToString[{FermiWick`$FermiWickUpdateCheck, Names[\"Global`$FermiWickUpdateCheck\"]}, InputForm]];"],
   freshKernel["Needs[\"FermiWick`\"];\n$FermiWickUpdateCheck = False;\nGet[\"FermiWick`\"];\nPrint[ToString[$FermiWickUpdateCheck, InputForm]];"]},
  {"", "{False, {}}", "False"}, TestID -> "update check: a script loads the package printing nothing; the setting typed before loading is kept"]
VerificationTest[{freshKernel["Needs[\"FermiWick`\"];\nPrint[FockSpace[{1, 2}][\"Dimension\"]];"],
   freshKernel["Needs[\"FermiWick`\"];\nPrint[ToString[{GutzwillerProjector[i] /. \\[Theta] -> 0, $MessageList}, InputForm]];"]},
  {"16", "{" <> ToString[GutzwillerProjector[i] /. \[Theta] -> 0, InputForm] <> ", {}}"}, TestID -> "the modules load by themselves when a function of theirs is used"]

(* ---------------------------------------------------------------- values in place of operators *)
VerificationTest[{ToSpinChargeBasis[4 SdotS[1, 2] - nTotOp[1] ** nTotOp[2] + 2 DOp[1] ** nTotOp[2] /. {nTotOp[_] -> 1, DOp[_] -> 0}],
   NormalOrder[a nTotOp[1] ** nTotOp[2] ** cDag[3, up] /. nTotOp[_] -> x], WickVEV[t nTotOp[1] ** nTotOp[2]/U /. nTotOp[_] -> 1, SpinSingletState[]]},
  {4 SdotS[1, 2] - 1, a x^2 cDag[3, up], t/U}, TestID -> "a product of numbers left by a replacement is their ordinary product"]

(* ---------------------------------------------------------------- adjoints of defined operators *)
VerificationTest[DefineOperator[PairD, 2, (c[#1, up] ** c[#2, dn] - c[#1, dn] ** c[#2, up])/2 &, Subscript["P", Row[{#1, #2}]] &];
  {Dagger[HopT[1, 2]], Dagger[SdotS[1, 2]], Dagger[PairD[1, 2]], Dagger[Dagger[PairD[1, 2]]],
   NormalOrder[Dagger[PairD[1, 2]]] === NormalOrder[(cDag[1, dn] ** cDag[2, up] - cDag[1, up] ** cDag[2, dn])/2]},
  {HopT[2, 1], SdotS[1, 2], AdjointOperator[PairD][1, 2], PairD[1, 2], True}, TestID -> "Dagger of defined operators stays compact"]
VerificationTest[With[{r = ToSpinChargeBasis[MeanField[SdotS[1, 2], pairing]]},
   {FreeQ[r, _c | _cDag], Coefficient[r, AdjointOperator[PairD][1, 2]] =!= 0, WickVEV[Dagger[PairD[1, 2]], pairing] === Conjugate[WickVEV[PairD[1, 2], pairing]]}],
  {True, True, True}, TestID -> "the adjoint pair is recognized in a mean-field Hamiltonian"]
VerificationTest[StringContainsQ[ToTeX[Dagger[PairD[1, 2]]], "\\dagger"], True, TestID -> "ToTeX of an adjoint"]
$DefinedOperators = KeyDrop[$DefinedOperators, {PairD, AdjointOperator[PairD]}];
VerificationTest[{N[Pi cDag[1, SpinUp] ** c[2, SpinUp]] === N[Pi] cDag[1, SpinUp] ** c[2, SpinUp], N[SdotS[1, 2]/3] === N[1/3] SdotS[1, 2], N[\[Chi][1, 2]] === \[Chi][1, 2]},
  {True, True, True}, TestID -> "N acts on the coefficients, not on the labels"]

(* ---------------------------------------------------------------- equations of motion and steady states *)
VerificationTest[LindbladVEV[nOp[1, SpinUp], \[CurlyEpsilon] nOp[1, SpinUp], {{gin, cDag[1, SpinUp]}, {gout, c[1, SpinUp]}}] - gin/(gin + gout) // Simplify, 0,
  TestID -> "Lindblad: the occupation of a level between two reservoirs"]
(* the current through a double quantum dot in the Coulomb blockade: Stoof and Nazarov, Phys. Rev. B 53, 1050 (1996) *)
VerificationTest[Module[{n, H, jumps},
   n[i_] := cDag[i] ** c[i]; H = \[Delta]/2 (n[1] - n[2]) + t PlusHC[cDag[1] ** c[2]]; jumps = {{gl, (1 - n[2]) ** cDag[1]}, {gr, c[2]}};
   Simplify[LindbladVEV[gr n[2], H, jumps] - t^2 gr/(t^2 (2 + gr/gl) + gr^2/4 + \[Delta]^2)]], 0, TestID -> "Lindblad: the current through a double quantum dot"]
(* a chain with dephasing on every site: the resistance grows linearly with the length *)
VerificationTest[Module[{n, chain, bath}, n[i_] := cDag[i] ** c[i]; chain[l_] := -Sum[PlusHC[cDag[i] ** c[i + 1]], {i, l - 1}];
   bath[l_] := Join[{{1, cDag[1]}, {1, c[l]}}, Table[{g, n[i]}, {i, l}]];
   Table[Simplify[LindbladVEV[I (cDag[2] ** c[1] - cDag[1] ** c[2]), chain[l], bath[l]] - 2/(5 + (l - 1) g)], {l, 2, 4}]], {0, 0, 0}, TestID -> "Lindblad: a chain with dephasing"]
VerificationTest[LindbladVEV[cDag[1] ** c[1], cDag[1] ** c[1], {{1, cDag[1] ** c[1]}}], $Failed, {LindbladVEV::unique}, TestID -> "Lindblad: a conserved density"]
VerificationTest[With[{e = EquationsOfMotion[t PlusHC[cDag[1] ** c[2]], cDag[1] ** c[1]]}, {e["Closed"], Normal[e["Matrix"] . (e["Operators"] /. NonCommutativeMultiply -> ncm)]}],
  {True, {-I t (ncm[cDag[1], c[2]] - ncm[cDag[2], c[1]]), I t (ncm[cDag[2], c[2]] - ncm[cDag[1], c[1]]), I t (ncm[cDag[1], c[1]] - ncm[cDag[2], c[2]]), I t (ncm[cDag[1], c[2]] - ncm[cDag[2], c[1]])}},
  SameTest -> (First[#1] === First[#2] && AllTrue[Flatten[Last[#1] - Last[#2]], Expand[#] === 0 &] &), TestID -> "equations of motion of a hopping"]
VerificationTest[EquationsOfMotion[-Sum[PlusHC[cDag[i] ** c[i + 1]], {i, 6}], cDag[1] ** c[1], "MaxOperators" -> 5]["Closed"], False, {EquationsOfMotion::open}, TestID -> "equations of motion that are not closed"]

(* ---------------------------------------------------------------- the state of a quadratic Hamiltonian *)
VerificationTest[BdGMatrix[\[CurlyEpsilon] (cDag[1] ** c[1] + cDag[2] ** c[2]) + PlusHC[t cDag[1] ** c[2] + d cDag[1] ** cDag[2]]],
  {{\[CurlyEpsilon], t, 0, d}, {t, \[CurlyEpsilon], -d, 0}, {0, -d, -\[CurlyEpsilon], -t}, {d, 0, -t, -\[CurlyEpsilon]}}, TestID -> "BdG matrix of two dots"]
VerificationTest[BdGMatrix[DOp[1]], $Failed, {BdGMatrix::quadratic}, TestID -> "BdG matrix of an interaction"]
quadratic = Block[{modes = Flatten[Table[c[i, s], {i, 3}, {s, $Spins}]]}, SeedRandom[5];
   PlusHC[Sum[RandomComplex[{-1 - I, 1 + I}] (cDag @@ a) ** b, {a, modes}, {b, modes}] + Sum[RandomComplex[{-1 - I, 1 + I}] (cDag @@ modes[[a]]) ** (cDag @@ modes[[b]]), {a, 6}, {b, a + 1, 6}]]];
VerificationTest[Module[{space = FockSpace[{1, 2, 3}], state = GaussianState[quadratic], e, v},
   {e, v} = LowestStates[FockMatrix[quadratic, space], 1];
   Max[Abs[Append[Table[WickVEV[x, state] - FockExpectation[x, First[v], space], {x, {SdotS[1, 2], SdotScrossS[1, 2, 3], c[1, SpinUp] ** c[2, SpinDown], cDag[2, SpinUp] ** cDag[3, SpinUp] ** c[1, SpinDown] ** c[1, SpinUp]}}],
      WickVEV[quadratic, state] - First[e]]]] < 10^-10], True, TestID -> "ground state of a quadratic Hamiltonian, against the exact one"]
VerificationTest[Module[{space = FockSpace[{1, 2, 3}], state = GaussianState[quadratic, "Temperature" -> 0.7], \[Rho]},
   \[Rho] = MatrixExp[-Normal[FockMatrix[quadratic, space]]/0.7]; \[Rho] = \[Rho]/Tr[\[Rho]];
   Max[Abs[Table[WickVEV[x, state] - Tr[\[Rho] . FockMatrix[x, space]], {x, {SdotS[1, 2], nTotOp[3], cDag[1, SpinUp] ** cDag[2, SpinUp]}}]]] < 10^-10], True, TestID -> "thermal state of a quadratic Hamiltonian"]
(* the mean field of the Hubbard dimer: at half filling the staggered magnetisation is Sqrt[1/4 - (t/U)^2], and the energy -2 t^2/U *)
VerificationTest[Module[{dimer = -Sum[PlusHC[cDag[1, s] ** c[2, s]], {s, $Spins}] + 4/2 Sum[(nTotOp[i] - 1)^2, {i, 2}], state},
   state = SelfConsistentState[dimer, SzOp[2] - SzOp[1]];
   Max[Abs[{WickVEV[SzOp[1], state] - Sqrt[1/4 - 1/16], WickVEV[dimer, state] + 1/2, WickVEV[nTotOp[1], state] - 1}]] < 10^-6], True, TestID -> "self-consistent state of the Hubbard dimer"]
VerificationTest[GaussianState[t PlusHC[cDag[1] ** c[2]]], $Failed, {GaussianState::numeric}, TestID -> "the state of a Hamiltonian with symbols"]
VerificationTest[DefineOperator[majorana, 1, Function[j, c[j] + cDag[j]]]; NormalOrder[majorana[1] ** majorana[1]], 1, TestID -> "a defined operator without a display"]
VerificationTest[FreeQ[ToSpinChargeBasis[ToLadderBasis[0.362574 SdotS[1, 2]]], SpOp | SzOp], True, TestID -> "recognition with approximate coefficients"]
VerificationTest[StringLength[ToString[cDag[1, SpinUp] ** c[2, SpinUp]]] < 100 && FreeQ[ToBoxes[cDag[1, SpinUp] ** c[2, SpinUp]], "**"], True, TestID -> "a product in the text of a message, and typeset"]
VerificationTest[{HermitianOperatorQ[0.8 PlusHC[cDag[1, up] ** c[2, up]]], HermitianOperatorQ[N[0.3 PlusHC[E^(0.7 I) cDag[1, up] ** c[2, up]]]], HermitianOperatorQ[0.8 cDag[1, up] ** c[2, up]]}, {True, True, False}, TestID -> "HermitianOperatorQ with decimal numbers"]
