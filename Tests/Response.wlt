(* Tests of the thermodynamics and of the linear response (FermiWick`Fock`), and of CurrentOperator. Every one compares with an independent result: derivatives of the grand potential,
   free electrons, a formula of the literature. *)
root = ParentDirectory[DirectoryName[$TestFileName]];
PacletDirectoryLoad[FileNameJoin[{root, "FermiWick"}]];
Needs["FermiWick`"]; Needs["FermiWick`Fock`"];

bond[i_, j_] := Sum[PlusHC[cDag[j, s] ** c[i, s]], {s, $Spins}];
onsite[l_] := U/2 Sum[(nTotOp[i] - 1)^2, {i, l}];
dimer = -t bond[1, 2] + onsite[2]; two = FockSpace[{1, 2}]; values = {t -> 1., U -> 3.3, h -> 0.17, T -> 0.61, m -> 0.72};
positive = t > 0 && U > 0;

(* ---------- thermodynamics ---------- *)
VerificationTest[Module[{omega = GrandPotential[dimer - h Sum[SzOp[i], {i, 2}], two, T, m], n, s, r},
   n = -D[omega, m]; s = -D[omega, T]; r = Thermodynamics[(dimer /. {t -> 1., U -> 3.3}) - 0.17 Sum[SzOp[i], {i, 2}], two, 0.61, 0.72];
   {Keys[r], Max[Abs[Values[r] - ({omega, n, omega + T s + m n, s, T (D[s, T] - D[s, m] D[n, T]/D[n, m]), D[n, m], -D[omega, {h, 2}]} /. values)]] < 10^-12}],
  {{"GrandPotential", "ParticleNumber", "Energy", "Entropy", "HeatCapacity", "Compressibility", "SpinSusceptibility"}, True}, TestID -> "Thermodynamics: the derivatives of the grand potential"]
VerificationTest[Module[{r = Thermodynamics[dimer, two, T], number = Thermodynamics[dimer /. values, two, {0.4, 0.61}, "N" -> 2], omega = GrandPotential[dimer, two, T, "N" -> 2]},
   {Simplify[r["ParticleNumber"]], Limit[r["Entropy"], T -> Infinity, Assumptions -> positive], number["Compressibility"] === {Missing["NotAvailable"], Missing["NotAvailable"]}, Abs[number["HeatCapacity"][[2]] - (-T D[omega, {T, 2}] /. values)] < 10^-12, Max[Abs[Flatten[{Lookup[number, "HeatCapacity"]}] -
       (Thermodynamics[dimer /. values, two, #, "N" -> 2]["HeatCapacity"] & /@ {0.4, 0.61})]] < 10^-14}],
  {2, Log[16], True, True, True}, TestID -> "Thermodynamics: symbols, canonical ensemble, list of temperatures"]
(* free electrons: Fermi functions, and the heat capacity at a constant number *)
VerificationTest[Module[{e = -2 Cos[2. Pi Range[5]/5], f, r, x, g, mean}, r = Thermodynamics[-Sum[PlusHC[cDag[Mod[i, 5] + 1] ** c[i]], {i, 5}] // N, FockSpace[Range[5], "Spins" -> None], 0.4, 0.3];
   x = (e - 0.3)/0.4; f = 1/(Exp[x] + 1); g = f (1 - f); mean = (g . x)/Total[g];
   Max[Abs[Lookup[r, {"ParticleNumber", "Energy", "Entropy", "HeatCapacity", "Compressibility"}] - {Total[f], f . e, -Total[f Log[f] + (1 - f) Log[1 - f]], g . (x - mean)^2, Total[g]/0.4}]] < 10^-12],
  True, TestID -> "Thermodynamics: free electrons"]
VerificationTest[Module[{omega = GrandPotential[dimer, two, T, m]},
   {Abs[(ThermalExpectation[DOp[1] + DOp[2] - (nTotOp[1] + nTotOp[2])/2 + 1, dimer /. values, two, 0.61, 0.72] - D[omega, U]) /. values] < 10^-12,
    Simplify[ThermalExpectation[DOp[1], dimer, two, 0, "Assumptions" -> positive] - (1 - U/Sqrt[16 t^2 + U^2])/4, positive], Dimensions[ThermalExpectation[{DOp[1], nTotOp[1]}, dimer /. values, two, {0, 1, 2}]]}],
  {True, 0, {3, 2}}, TestID -> "ThermalExpectation: derivative with respect to U, symbols, lists"]
VerificationTest[Thermodynamics[dimer /. values, two, 0], $Failed, {Thermodynamics::temp}, TestID -> "Thermodynamics at zero temperature"]

(* ---------- linear response ---------- *)
VerificationTest[Module[{h0 = dimer /. values, total = {nTotOp[1] + nTotOp[2], SzOp[1] + SzOp[2]}, r, th, f},
   r = LehmannResponse[h0, two, total, "Temperature" -> 0.61, "ChemicalPotential" -> 0.72]; th = Thermodynamics[h0, two, 0.61, 0.72];
   f[e_] := ThermalExpectation[nTotOp[1], h0 + e nTotOp[1], two, 0.61, 0.72];
   {r["Poles"], Max[Abs[r["Static"] + DiagonalMatrix[Lookup[th, {"Compressibility", "SpinSusceptibility"}]]]] < 10^-12,
    Abs[LehmannResponse[h0, two, {nTotOp[1]}, "Temperature" -> 0.61, "ChemicalPotential" -> 0.72]["Static"][[1, 1]] - (f[10.^-3] - f[-10.^-3])/(2 10.^-3)] < 10^-6}],
  {{}, True, True}, TestID -> "LehmannResponse: a constant field, conserved quantities"]
VerificationTest[Module[{q = 2 Pi/5., chi, f, k = 2 Pi Range[5]/5., lindhard}, f[x_] := 1/(E^((-2 Cos[x] - 0.2)/0.3) + 1);
   chi = LehmannResponse[-Sum[PlusHC[cDag[Mod[i, 5] + 1] ** c[i]], {i, 5}] // N, FockSpace[Range[5], "Spins" -> None], {Sum[E^(-I q i) cDag[i] ** c[i], {i, 5}]/Sqrt[5]}, "Temperature" -> 0.3, "ChemicalPotential" -> 0.2];
   lindhard[z_] := Mean[(f[k] - f[k + q])/(z - 2 Cos[k] + 2 Cos[k + q])]; Max[Abs[(GreenMatrix[chi, #][[1, 1]] - lindhard[#]) & /@ {0.3 + 0.2 I, 2. I}]] < 10^-12],
  True, TestID -> "LehmannResponse: the Lindhard function"]
VerificationTest[Module[{h0 = N[-Sum[bond[i, Mod[i, 4] + 1], {i, 4}] + (onsite[4] /. U -> 6)], four = FockSpace[Range[4]], ops = {Sum[(-1)^i SzOp[i], {i, 4}]/2, Sum[(-1)^i SpOp[i], {i, 4}]/2}, w, s},
   w = LehmannResponse[h0, four, ops]; s = LehmannResponse[h0, FockSector[four, "N" -> 4, "Sz" -> 0], ops];
   {Max[Abs[GreenMatrix[w, .5 + .2 I] - GreenMatrix[s, .5 + .2 I]]] < 10^-10, Abs[w["Static"][[2, 2]] - 2 w["Static"][[1, 1]]] < 10^-10, Abs[LehmannResponse[h0, four, ops[[;; 1]], "Temperature" -> 0.01]["Static"][[1, 1]] - w["Static"][[1, 1]]] < 10^-8}],
  {True, True, True}, TestID -> "LehmannResponse: the space and a sector, spin rotations, T to 0"]
VerificationTest[Module[{r = LehmannResponse[dimer, two, {(SzOp[1] - SzOp[2])/Sqrt[2]}, "Assumptions" -> positive], x = LehmannResponse[dimer, two, {SzOp[1]}, "Temperature" -> T, "Assumptions" -> positive && T > 0], y},
   y = LehmannResponse[dimer /. values, two, {SzOp[1]}, "Temperature" -> 0.61];
   {FullSimplify[Max[r["Poles"]] - (Sqrt[U^2 + 16 t^2] - U)/2, positive], Max[Abs[(GreenMatrix[x, 0.3 + 0.1 I] /. values) - GreenMatrix[y, 0.3 + 0.1 I]], Abs[(x["Static"] /. values) - y["Static"]]] < 10^-12}],
  {0, True}, TestID -> "LehmannResponse: symbols"]
VerificationTest[LehmannResponse[dimer /. values, two, {c[1, SpinUp] + SzOp[1]}], $Failed, {LehmannResponse::mixed}, TestID -> "LehmannResponse of an operator that leads to two sectors"]

(* a ring of three sites with a twist and different levels, against a separate program (numpy, 25 December 2026): pairs of electrons in the canonical ensemble, with a chemical potential, at zero temperature *)
VerificationTest[Module[{h2, three = FockSpace[Range[3]], z = {0.3 + 0.2 I, -1.1 + 0.05 I}, pair, near, at}, pair[i_] := c[i, SpinDown] ** c[i, SpinUp]; near[x_, y_] := Max[Abs[x - y]] < 10^-5; at[r_, i_, j_] := GreenMatrix[r, z][[All, i, j]];
   h2 = -Sum[PlusHC[E^(0.4 I) cDag[Mod[i, 3] + 1, s] ** c[i, s]], {i, 3}, {s, $Spins}] + 4. Sum[DOp[i], {i, 3}] + 0.2 nTotOp[1] - 0.1 nTotOp[2];
   With[{r = LehmannResponse[h2, three, {pair[1], pair[2]}, "Temperature" -> 0.4, "ChemicalPotential" -> 1.3, "N" -> 3], two = FockSector[three, "N" -> 2, "Sz" -> 0]},
    {near[at[r, 1, 2], {-0.004694 - 0.020394 I, -0.009060 - 0.015295 I}], near[at[r, 1, 1], {-0.04263 - 0.00193 I, -0.03674 - 0.00003 I}],
     near[at[LehmannResponse[h2, two, {pair[1]}], 1, 1], {-0.078845 + 0.000907 I, -0.092885 + 0.000783 I}], near[at[LehmannResponse[h2, three, {pair[1]}, "N" -> 2], 1, 1], {-0.078845 + 0.000907 I, -0.092885 + 0.000783 I}],
     near[at[LehmannResponse[h2, two, {pair[1]}, "ChemicalPotential" -> 1.3], 1, 1], {-0.120591 + 0.006866 I, -0.230790 + 0.009513 I}]}]],
  {True, True, True, True, True}, TestID -> "LehmannResponse: operators that change the number of electrons"]
VerificationTest[Module[{h2 = -Sum[PlusHC[E^(0.4 I) cDag[Mod[i, 3] + 1, s] ** c[i, s]], {i, 3}, {s, $Spins}] + 4. Sum[DOp[i], {i, 3}] + 0.2 nTotOp[1] - 0.1 nTotOp[2], z = {0.3 + 0.2 I, -1.1 + 0.05 I}, r, g},
   r = LehmannResponse[h2, FockSector[FockSpace[Range[3]], "N" -> 3, "Sz" -> 1/2], {Sum[SmOp[i], {i, 3}], SmOp[1]}]; g = GreenMatrix[r, z];
   {Max[Abs[g[[All, 1, 1]] - 1/z]] < 10^-10, Max[Abs[g[[All, 2, 2]] - {-0.74329 - 0.64686 I, -0.86275 + 0.04854 I}]] < 10^-5, r["Static"][[1, 1]]}], {True, True, -Infinity}, {LehmannResponse::curie}, TestID -> "LehmannResponse: a doublet, whose pole is at zero"]
VerificationTest[{LehmannResponse[2 (nTotOp[1] - 1)^2, FockSpace[{1}], {SzOp[1], nTotOp[1]}]["Static"], LehmannResponse[2 (nTotOp[1] - 1)^2, FockSpace[{1}], {SzOp[1]}, "Temperature" -> {0.01, 0.02}][[All, Key["Static"], 1, 1]]},
  {{{-Infinity, 0}, {0, 0}}, {-25., -12.5}}, {LehmannResponse::curie}, SameTest -> (Chop[(#1 /. -Infinity -> -1) - (#2 /. -Infinity -> -1), 10^-6] === {{{0, 0}, {0, 0}}, {0, 0}} &), TestID -> "LehmannResponse: a free spin, at zero temperature and at a list of temperatures"]
VerificationTest[Module[{r = LehmannResponse[dimer /. values, two, {nTotOp[1], SzOp[1]}], z = {0.3 + 0.2 I, -1.1 + 0.05 I}, h4 = N[-Sum[bond[i, Mod[i, 4] + 1], {i, 4}] + (onsite[4] /. U -> 8)], four = FockSpace[Range[4]], three},
   three = FockSector[four, "N" -> 3];
   {GreenMatrix[r, z] === (GreenMatrix[r, #] & /@ z), Abs[Thermodynamics[h4, three, 0.3]["Energy"] - Thermodynamics[h4, four, 0.3, "N" -> 3]["Energy"]] < 10^-10, Dimensions[Thermodynamics[h4, four, {0.3, 1}, {0, 1, 2}]["Entropy"]],
    Abs[StructureFactor[nTotOp, h4, four, 0.3, 1., Pi] - StructureFactor[nTotOp, h4, four, 0.3, Pi, "ChemicalPotential" -> 1.]] < 10^-10, Abs[StructureFactor[nTotOp, h4, three, 0.3, Pi] - StructureFactor[nTotOp, h4, four, 0.3, Pi, "N" -> 3]] < 10^-10}],
  {True, True, {2, 3}, True, True}, TestID -> "lists of frequencies and of chemical potentials, a sector at a temperature"]

(* two states of opposite chirality, degenerate in a sector, joined by a density of momentum 2 Pi/3 *)
VerificationTest[Module[{h3 = N[-Sum[bond[i, Mod[i, 3] + 1], {i, 3}] + 2 Sum[(nTotOp[i] - 1)^2, {i, 3}]], a = Sum[E^(-2. Pi I r/3) nTotOp[r], {r, 3}]/Sqrt[3], r, z = {1. I, 2. I, 3. I, 4. I}, g}, r = LehmannResponse[h3, FockSector[FockSpace[Range[3]], "N" -> 3, "Sz" -> 1/2], {a}];
   g = LehmannGreen[h3, FockSpace[Range[3]], {c[1, SpinUp], c[2, SpinUp], c[3, SpinUp]}, "Temperature" -> 0.4];
   {r["Degeneracy"], r["Static"], Dimensions[LehmannSelfEnergy[g, -Sum[bond[i, Mod[i, 3] + 1], {i, 3}], z]], Dimensions[ThermalExpectation[{DOp[1], nTotOp[1]}, h3, FockSpace[Range[3]], {0.5, 1}, {0, 1, 2}]]}],
  {2, {{-Infinity}}, {4, 3, 3}, {2, 3, 2}}, {LehmannResponse::curie}, TestID -> "a degenerate sector, a list of frequencies, a list of chemical potentials"]

(* ---------- static structure factor ---------- *)
VerificationTest[Module[{h0 = N[-Sum[bond[i, Mod[i, 6] + 1], {i, 6}] + (onsite[6] /. U -> 8)], six = FockSpace[Range[6]], half, v, free, w, q = 2 Pi Range[0, 3]/6, a}, half = FockSector[six, "N" -> 6, "Sz" -> 0];
   v = LowestStates[h0, half, 1][[2, 1]]; free = N[-Sum[bond[i, Mod[i, 6] + 1], {i, 6}]]; w = LowestStates[free, half, 1][[2, 1]]; a[o_, k_] := N[Sum[E^(-I k r) o[r], {r, 6}]/Sqrt[6]];
   {Max[Abs[StructureFactor[SzOp, v, half, q] - Table[FockExpectation[Dagger[a[SzOp, k]] ** a[SzOp, k], v, half], {k, q}]]] < 10^-10, Abs[StructureFactor[B, v, half, Pi/3] - FockExpectation[Dagger[a[B, Pi/3]] ** a[B, Pi/3], v, half]] < 10^-10,
    (* free electrons at half filling, in a vector and in a Gaussian state: 2 |q|/2 Pi *)
    Max[Abs[StructureFactor[nTotOp, w, half, q, "Connected" -> True] - q/Pi]] < 10^-10, Max[Abs[StructureFactor[nTotOp, GaussianState[free], Range[6], q, "Connected" -> True] - q/Pi]] < 10^-10}],
  {True, True, True, True}, TestID -> "StructureFactor: spin, pairs, charge; free electrons"]
VerificationTest[Module[{h0 = N[-Sum[bond[i, Mod[i, 4] + 1], {i, 4}] + (onsite[4] /. U -> 8)], four = FockSpace[Range[4]], s, plane = Tuples[{0, 1}, 2], hop, square, half, odd},
   s = StructureFactor[SzOp, h0, four, {0.3, 1}, {0, Pi}]; hop[d_] := Sum[PlusHC[cDag[Mod[r + d, 2], x] ** c[r, x]], {r, plane}, {x, $Spins}]/2; square = N[-hop[{1, 0}] - hop[{0, 1}] + 4 Sum[(nTotOp[r] - 1)^2, {r, plane}]];
   half = FockSector[FockSpace[plane], "N" -> 4, "Sz" -> 0]; odd = FockSector[FockSpace[plane], "N" -> 4, "Sz" -> 0, "Symmetries" -> {Reverse -> -1}];
   (* T chi = S(0); the plaquette as a ring and in the plane, also with a symmetry *)
   {Max[Abs[s[[All, 1]] - {0.3, 1} (Thermodynamics[h0, four, #]["SpinSusceptibility"] & /@ {0.3, 1})/4]] < 10^-10,
    Max[Abs[Differences[{StructureFactor[SzOp, h0, four, 0, Pi], StructureFactor[SzOp, LowestStates[square, half, 1][[2, 1]], half, {Pi, Pi}], StructureFactor[SzOp, LowestStates[square, odd, 1][[2, 1]], odd, {{Pi, Pi}}][[1]]}]]] < 10^-9}],
  {True, True}, TestID -> "StructureFactor: temperature, sites in the plane, a symmetry"]

VerificationTest[Module[{h3 = N[-Sum[bond[i, Mod[i, 3] + 1], {i, 3}] + 4 Sum[DOp[i], {i, 3}]], three = FockSpace[Range[3]], up, sector, v}, sector = FockSector[three, "N" -> 1, "Sz" -> 1/2]; up = LowestStates[h3, sector, 1][[2, 1]];
   (* operators that lead to another sector of the same dimension have no average; those that annihilate the state give zero *)
   {StructureFactor[c[#, SpinDown] &, up, sector, 0], StructureFactor[SpOp, up, sector, 0], Abs[StructureFactor[SmOp, up, sector, 0, "Connected" -> True] - StructureFactor[SmOp, up, sector, 0]] < 10^-12}],
  {0, 0, True}, SameTest -> (Chop[#1[[;; 2]]] === #2[[;; 2]] && #1[[3]] &), TestID -> "StructureFactor: operators that lead to another sector, or annihilate the state"]
VerificationTest[Module[{h3 = N[-Sum[bond[i, Mod[i, 3] + 1], {i, 3}] + 4 Sum[(nTotOp[i] - 1)^2, {i, 3}]], three = FockSpace[Range[3]], a, b}, a = Conductivity[h3, three, Identity, "Period" -> 3, "Temperature" -> T, "ChemicalPotential" -> m]; b = Conductivity[h3, three, Identity, "Period" -> 3, "Temperature" -> 0.5, "ChemicalPotential" -> 0.3];
   Abs[(a["DrudeWeight"] /. {T -> 0.5, m -> 0.3}) - b["DrudeWeight"]] < 10^-8], True, TestID -> "Conductivity: numbers in H, a temperature with a symbol"]
VerificationTest[Module[{h4 = N[-Sum[bond[i, Mod[i, 4] + 1], {i, 4}] + 8 Sum[DOp[i], {i, 4}]], four = FockSpace[Range[4]], half}, half = FockSector[four, "N" -> 4, "Sz" -> 0];
   {LowestStates[h4 + 1.5 Sum[(-1)^i (SpOp[i] + SmOp[i])/2, {i, 4}], half, 1], LehmannResponse[h4 + 0.3 Sum[PlusHC[B[i]], {i, 4}], half, {nTotOp[1]}]}], {$Failed, $Failed}, {FockSector::leaves, FockSector::leaves}, TestID -> "a Hamiltonian that leads out of the sector"]
VerificationTest[{LowestStates[-cDag[1] ** c[2], FockSector[FockSpace[{1, 2}, "Spins" -> None], "N" -> 1], 1], Thermodynamics[PlusHC[c[1] ** c[2]], FockSpace[{1, 2}, "Spins" -> None], 1]}, {$Failed, $Failed}, {FockSector::hermitian, FockSpace::number}, TestID -> "a Hamiltonian that is not Hermitian, or does not conserve the number"]
(* eta pairs, B[1] - B[2], commute with a dimer whose sites are alike: their response is (N - 2)/z, a pole at zero *)
VerificationTest[Module[{h0 = N[-2 bond[1, 2] + 2 Sum[(nTotOp[i] - 1)^2, {i, 2}]], z = 0.4 + 0.3 I, r}, r[on_, opts___] := Quiet[z GreenMatrix[LehmannResponse[h0, on, {B[1] - B[2]}, opts], z][[1, 1]], LehmannResponse::curie];
   Max[Abs[{r[two, "N" -> 1, "Temperature" -> 0.5], r[two, "N" -> 1], r[FockSector[two, "N" -> 1, "Sz" -> 1/2]], r[two, "N" -> 3, "Temperature" -> 0.5]} - {-1, -1, -1, 1}]] < 10^-10], True, TestID -> "LehmannResponse: a pole at zero in the canonical ensemble"]
VerificationTest[Module[{h3 = N[-Sum[bond[i, Mod[i, 3] + 1], {i, 3}] + 2 Sum[(nTotOp[i] - 1)^2, {i, 3}] + 0.3 nTotOp[1]], three = FockSpace[Range[3]], d}, d[s_] := {Conductivity[s h3, FockSector[three, "N" -> 3, "Sz" -> 1/2], Identity, "Period" -> 3]["DrudeWeight"], Conductivity[s h3, three, Identity, "Period" -> 3, "Temperature" -> 0.3 s]["DrudeWeight"]}/s;
   Max[Abs[Table[d[s] - d[1], {s, {10.^-9, 10.^6}}]]] < 10^-7], True, TestID -> "Conductivity: the unit of the energies does not matter"]
VerificationTest[Table[Round[ThermalExpectation[SdotS[1, 2], -2 bond[1, 2] + u/2 Sum[(nTotOp[i] - 1)^2, {i, 2}] // N, two, 0, "N" -> 2], 10.^-6], {u, 10^{4, 5, 6}}], {-0.75, -0.75, -0.75}, SameTest -> (Max[Abs[#1 - #2]] < 10^-5 &), TestID -> "a small exchange beside a large repulsion"]
VerificationTest[{Chop[N[(PartitionFunction[-t cDag[1] ** c[2] - Conjugate[t] cDag[2] ** c[1], FockSpace[{1, 2}, "Spins" -> None], T] - 2 - 2 Cosh[Sqrt[t Conjugate[t]]/T]) /. {t -> 0.3 + 0.4 I, T -> 0.7}]], SelfConsistentState[cDag[1] ** c[2] + 0.3 PlusHC[cDag[1] ** c[2]], cDag[1] ** c[1]]}, {0, $Failed}, {GaussianState::hermitian}, TestID -> "complex amplitudes, and a mean field that is not Hermitian"]
VerificationTest[Module[{h4 = -Sum[bond[i, Mod[i, 4] + 1], {i, 4}] + 8. Sum[DOp[i], {i, 4}], four = FockSpace[Range[4]], g}, g[t_, on_] := t GreenMatrix[LehmannGreen[t h4, on, {c[1, SpinUp]}, "ChemicalPotential" -> 4. t], 0.7 I t][[1, 1]];
   Max[Abs[Table[g[t, on] - g[1, on], {t, {10.^6, 10.^-6}}, {on, {four, FockSector[four, "N" -> 4, "Sz" -> 0]}}]]] < 10^-10], True, TestID -> "the unit of the energies does not matter"]

(* ---------- current and conductivity ---------- *)
VerificationTest[Module[{h0 = -t bond[1, 2] - w PlusHC[E^(I f) cDag[3, SpinUp] ** c[2, SpinUp]] + U Sum[DOp[i], {i, 3}] + V nTotOp[1] ** nTotOp[2] + k PlusHC[cDag[1, SpinUp] ** cDag[1, SpinDown] ** c[3, SpinDown] ** c[3, SpinUp]], x = Sum[i nTotOp[i], {i, 3}], j},
   j = CurrentOperator[h0, Identity]; {NormalOrder[I OperatorCommutator[h0, x] - j], NormalOrder[CurrentOperator[h0, {Identity, Identity}] - I OperatorCommutator[j, x]], HermitianOperatorQ[j]}],
  {0, 0, True}, TestID -> "CurrentOperator: the commutator with the position"]
VerificationTest[Module[{a = cDag[2, SpinUp] ** c[1, SpinUp] ** cDag[4, SpinDown] ** c[3, SpinDown], b = cDag[2, SpinUp] ** cDag[4, SpinDown] ** c[3, SpinDown] ** c[1, SpinUp], d = cDag[2, SpinUp] ** c[1, SpinUp] ** cDag[3, SpinDown] ** c[2, SpinDown]},
   Table[NormalOrder[CurrentOperator[x, Identity, "Period" -> l] + 2 I x], {x, {a, b, d}}, {l, {4, 5, 6}}]], ConstantArray[0, {3, 3}], TestID -> "CurrentOperator: two electrons, in any order of the operators"]
VerificationTest[CurrentOperator[bond[1, 2], Identity, "Period" -> 2], $Failed, {CurrentOperator::half}, TestID -> "CurrentOperator: a hopping by half of the period"]
VerificationTest[CurrentOperator[-Sum[PlusHC[cDag[Mod[i, 4] + 1] ** c[i]], {i, 4}], Identity] === CurrentOperator[-Sum[PlusHC[cDag[Mod[i, 4] + 1] ** c[i]], {i, 4}], Identity, "Period" -> None], True, {CurrentOperator::ends}, TestID -> "CurrentOperator: a ring without its period"]
VerificationTest[CurrentOperator[-Sum[PlusHC[cDag[i + 1] ** c[i]], {i, 3}], Identity] =!= 0, True, TestID -> "CurrentOperator: an open chain"]
VerificationTest[CurrentOperator[PlusHC[c[1, SpinUp] ** c[2, SpinDown]], Identity], $Failed, {CurrentOperator::charge}, TestID -> "CurrentOperator: pairing"]
(* W. Kohn, Phys. Rev. 133, A171 (1964): the Drude weight is the second derivative of the ground-state energy with respect to a twist; the integral of the conductivity is the average of dJ/dA *)
VerificationTest[Module[{h0, sectors, e, d = 0.01, s, v, momentum}, h0[f_] := N[-Sum[PlusHC[E^(-I f) cDag[Mod[i, 6] + 1, s] ** c[i, s]], {i, 6}, {s, $Spins}] + 2 Sum[(nTotOp[i] - 1)^2, {i, 6}] - 0.4 Sum[nTotOp[i] ** nTotOp[Mod[i, 6] + 1], {i, 6}]];
   sectors = FockSector[FockSpace[Range[6]], "N" -> 6, "Sz" -> 0]; e[f_] := LowestStates[h0[f], sectors, 1][[1, 1]]; s = Conductivity[h0[0.1], sectors, Identity, "Period" -> 6]; v = LowestStates[h0[0.1], sectors, 1][[2, 1]];
   momentum = Conductivity[h0[0.1], FockSector[FockSpace[Range[6]], "N" -> 6, "Sz" -> 0, "Symmetries" -> {(Mod[#, 6] + 1 &) -> 1}], Identity, "Period" -> 6];
   {Abs[s["DrudeWeight"] - (-e[0.1 + 2 d] + 16 e[0.1 + d] - 30 e[0.1] + 16 e[0.1 - d] - e[0.1 - 2 d])/(12 d^2)/6] < 10^-6, Abs[Total[s["Residues"]][[1, 1]] - FockExpectation[CurrentOperator[h0[0.1], {Identity, Identity}, "Period" -> 6], v, sectors]/6] < 10^-10,
    Abs[s["DrudeWeight"] - momentum["DrudeWeight"]] < 10^-10}], {True, True, True}, TestID -> "Conductivity: Kohn's formula, the sum rule, a sector with a momentum"]
(* electrons in the bands of a Chern insulator, 3 x 3 cells, against the Kubo formula of the bands *)
VerificationTest[Module[{o = {"A", "B"}, sites = Tuples[{Range[0, 2], Range[0, 2]}], hop, h0, bands, r, p = PauliMatrix, twist = {0.1, 0.2}},
   DeclareModeLabels[{"Site", "Orbital"}]; hop[a_, x_, y_] := Sum[a[[i, j]] cDag[x, o[[i]]] ** c[y, o[[j]]], {i, 2}, {j, 2}];
   h0 = N[Sum[PlusHC[E^(-I twist[[1]]) hop[(p[3] + I p[1])/2, Mod[x + {1, 0}, 3], x] + E^(-I twist[[2]]) hop[(p[3] + I p[2])/2, Mod[x + {0, 1}, 3], x]] - hop[p[3], x, x], {x, sites}]];
   (* three electrons, in the three lowest states of the lower band *)
   bands = 2 Pi/9 Total[Last /@ TakeSmallestBy[Flatten[Table[Module[{k = 2 Pi {a, b}/3 + twist, e, v, x, y}, {e, v} = Eigensystem[N[Sin[k[[1]]] p[1] + Sin[k[[2]]] p[2] + (Cos[k[[1]]] + Cos[k[[2]]] - 1) p[3]]]; v = v[[Ordering[Re[e]]]]; e = Sort[Re[e]];
       {x, y} = Conjugate[v] . # . Transpose[v] & /@ {Cos[k[[1]]] p[1] - Sin[k[[1]]] p[3], Cos[k[[2]]] p[2] - Sin[k[[2]]] p[3]}; {e[[1]], Re[-I (x[[1, 2]] y[[2, 1]] - y[[1, 2]] x[[2, 1]])]/(e[[1]] - e[[2]])^2}], {a, 0, 2}, {b, 0, 2}], 1], First, 3]];
   r = Conductivity[h0, FockSector[FockSpace[sites, "Orbitals" -> o, "Spins" -> None], "N" -> 3], {First, Last}, "Period" -> 3]["HallConductivity"]; DeclareModeLabels[{"Site", "Spin"}];
   Abs[bands] > 0.1 && Abs[r - bands] < 10^-8], True, TestID -> "Conductivity: the Hall conductivity of a Chern insulator"]

(* ---------- the self-energy ---------- *)
VerificationTest[Module[{modes = {c[1, SpinUp] + c[2, SpinUp], c[1, SpinUp] - c[2, SpinUp]}/Sqrt[2], g}, g = LehmannGreen[dimer, two, modes, "Assumptions" -> positive];
   {Simplify[LehmannSelfEnergy[g, -t bond[1, 2], z] - DiagonalMatrix[U^2/4/{z - 3 t, z + 3 t}]], LehmannSelfEnergy[LehmannGreen[dimer /. values, two, {1}], -t bond[1, 2], z]}],
  {{{0, 0}, {0, 0}}, $Failed}, {LehmannSelfEnergy::modes}, TestID -> "LehmannSelfEnergy of the Hubbard dimer"]
VerificationTest[Module[{h0 = w PlusHC[cDag[0, SpinUp] ** c[1, SpinUp]] + w PlusHC[cDag[0, SpinDown] ** c[1, SpinDown]], g}, g = LehmannGreen[h0 /. w -> 0.5, FockSpace[{0, 1}], {c[0, SpinUp]}];
   Chop[LehmannSelfEnergy[g, h0 /. w -> 0.5, {1. I, 2. I}][[All, 1, 1]] - 0.25/{1. I, 2. I}, 10^-10]], {0, 0}, {LehmannSelfEnergy::coupled}, TestID -> "LehmannSelfEnergy without the modes of the bath: the hybridisation"]
VerificationTest[Module[{h0 = -Sum[PlusHC[cDag[1, s] ** c[2, s]], {s, $Spins}], modes = {c[1, SpinUp], c[2, SpinUp]}, g, g0, z = 0.5 I + 0.2}, g = LehmannGreen[h0 + 2. Sum[(nTotOp[i] - 1)^2, {i, 2}], two, modes, "ChemicalPotential" -> 0.3]; g0 = LehmannGreen[1. h0, two, modes, "ChemicalPotential" -> 0.3];
   {Max[Abs[LehmannSelfEnergy[g, h0, z] - {{1, 1}, {1, -1}} . DiagonalMatrix[2/{z + 0.3 - 3, z + 0.3 + 3}] . {{1, 1}, {1, -1}}]] < 10^-10, Max[Abs[LehmannSelfEnergy[g, h0, z] - LehmannSelfEnergy[g, g0, z]]] < 10^-10, LehmannSelfEnergy[LehmannGreen[1. h0, two, {c[1, SpinUp] + c[2, SpinUp]}], h0, z]}],
  {True, True, $Failed}, {LehmannSelfEnergy::norm}, TestID -> "LehmannSelfEnergy: a chemical potential, Dyson's equation, modes that are not orthonormal"]
