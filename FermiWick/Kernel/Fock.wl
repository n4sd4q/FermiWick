(* ::Package:: *)

(* FermiWick`Fock`: the operators of FermiWick as matrices on a fermionic Fock space, symmetry sectors, exact
   diagonalisation and Lehmann Green's functions.

   Conventions
   -----------
   The modes of a space are the ladder operators c[l1, l2, ...] of FermiWick: FockSpace[sites] has the modes c[i, s]
   (s = SpinUp, SpinDown), FockSpace[sites, "Orbitals" -> orbs] the modes c[i, o, s], and with "Spins" -> None the modes
   c[i] or c[i, o]. They are numbered site by site, then orbital by orbital, spin fastest:
       alpha = (site - 1) no nsp + (orbital - 1) nsp + spin ,
   the order of Tuples[{sites, orbitals, spins}] (and of ContractionTable).
   A basis state is a string of occupations (n_1, ..., n_M); its index in the full space is
       k = sum_alpha n_alpha 2^(M - alpha)          (0-based; mode 1 is the most significant bit)
   which is the order of Tuples[{0, 1}, M] and of KroneckerProduct of 2x2 blocks in the basis {|0>, |1>}.
   Jordan-Wigner sign: c_alpha |n> = (-1)^(sum_{beta < alpha} n_beta) |n - e_alpha>.

   FockMatrix reads an expression of FermiWick term by term: its composite and defined operators are written with c and
   cDag (ToLadderBasis), and every product, in the order written (no normal ordering), is a string of ladder operators
   applied to the basis states. All operators are SparseArray objects. A FockSector (fixed particle number, fixed S^z,
   or any set of occupation constraints) carries the list of its basis states, in increasing order of k, and every
   operator is built directly between two sectors, without ever forming the 2^M x 2^M matrix. Sectors with fixed N are
   enumerated bit by bit and indexed through the combinatorial number system, so that time and memory scale with the
   dimension of the sector, not with 2^M. All bit manipulations are vectorised (shifts, masks and table look-ups on
   packed arrays). *)

BeginPackage["FermiWick`Fock`", {"FermiWick`"}];

(* --------------------------------------------------- Fock spaces and sectors *)
FockSpace::usage = "FockSpace[sites] is the Fock space of spin-1/2 fermions on the sites, with the modes c[i, s]; \
FockSpace[sites, \"Orbitals\" -> {o1, ...}] has the modes c[i, o, s], and \"Spins\" -> None gives spinless modes c[i] (or \
c[i, o]); \"Spins\" -> {s1, s2} names the two spins (s1 is up). The modes are numbered site by site, then orbital, spin \
fastest. space[\"Modes\"] is the list of the modes, space[\"Dimension\"] the dimension 2^M.";
FockSpaceQ::usage = "FockSpaceQ[expr] is True for a FockSpace object.";
FockSector::usage = "FockSector[space, \"N\" -> n, \"Sz\" -> sz, \"Counts\" -> {{modes, n}, ...}] is the subspace of the basis states that \
satisfy all the given constraints: the particle number, the z component of the spin, the number of particles in a set of modes \
(given as ladder operators c[...] or as mode indices). FockSector[space] is the whole space. sector[\"Dimension\"] is its dimension.";
FockSectorQ::usage = "FockSectorQ[expr] is True for a FockSector object.";
ModeIndex::usage = "ModeIndex[space, c[l1, l2, ...]] is the index of a mode of the space (cDag[...] gives the same index); \
ModeIndex[space, l1, l2, ...] is the same with the labels. It gives $Failed with a message for a mode that is not in the space.";
OccupationBasis::usage = "OccupationBasis[space or sector] gives the occupation vectors of the basis states, in order.";
BasisState::usage = "BasisState[space or sector, occupations] gives the basis vector with the given occupation vector.";
StateToKet::usage = "StateToKet[space or sector, vector] writes a state as a combination of kets labelled by the local occupations \
(0, \[UpArrow], \[DownArrow], \[UpArrow]\[DownArrow] for spin 1/2).";

(* ----------------------------------------------------- operators as matrices *)
FockMatrix::usage = "FockMatrix[expr, target] is the matrix of an operator of FermiWick: ladder operators c, cDag, composite operators \
(nOp, SzOp, SpOp, DOp, Bdag, ...), operators defined with DefineOperator, products with ** in the order written, and commuting \
coefficients (numbers or symbols). target is a space, a sector (the image sector is found from the change of N, Sz and of every \
\"Counts\" constraint) or a pair {fromSector, toSector}. The labels of every operator must be those of modes of the space.";
FockExpectation::usage = "FockExpectation[expr, v, sector] is the expectation value <v| expr |v> of an operator of FermiWick in the \
normalised state v of the sector (or space).";
ReducedDensityMatrix::usage = "ReducedDensityMatrix[v, target, sites] is the reduced density matrix \[Rho] of some sites in the normalised state v of a space or a sector, on the Fock space of those \
sites in the order given: Tr[\[Rho].FockMatrix[O, FockSpace[sites]]] is the expectation value of every operator O on them. The third argument can also be a list of modes c[...]. The sign that comes \
from the fermions of the other sites is taken into account.";
EntanglementEntropy::usage = "EntanglementEntropy[v, target, sites] is the von Neumann entropy -Tr[\[Rho] Log[\[Rho]]] of the ReducedDensityMatrix of some sites (or modes c[...]).";
ToPauliStrings::usage = "ToPauliStrings[expr, space] writes an operator with the Pauli matrices of the Jordan\[Dash]Wigner transformation, one for each mode of the space, in the order of \
space[\"Modes\"]: the association string -> coefficient, where \"XZYI\" has X on the first mode, Z on the second and Y on the third. The state of a mode is |0> when it is empty and |1> when it is occupied, so that \
c_a = Z_1 ... Z_(a-1) (X_a + I Y_a)/2. The coefficients can be symbols.";
FromPauliStrings::usage = "FromPauliStrings[<|\"XXI\" -> J, ...|>, space] writes a sum of Pauli strings, such as the Hamiltonian of a spin chain, with the fermions of the space by the Jordan\[Dash]Wigner \
transformation, in normal order. It is the inverse of ToPauliStrings.";
ToPauliStrings::string = "`1` is not a string of `2` characters among I, X, Y and Z.";
SpinSquared::usage = "SpinSquared[target] is S^2 (on the full space or on a sector with fixed N and/or Sz; two spins).";
ParticleHoleOperator::usage = "ParticleHoleOperator[space, first, last] is the unitary P of the particle-hole transformation of the modes \
first..last (all by default): P c_alpha P^-1 = c^dagger_alpha for those modes, with P = (sigma^x on each of them) times \
exp(-I Pi Sum_alpha (alpha - 1) n_alpha) on the image.";
TimeReversal::usage = "TimeReversal[space] gives <|\"U\" -> U, \"Apply\" -> f, \"Inverse\" -> finv|>: the antiunitary T = U K for spin-1/2 \
fermions, with f[v] = U.Conjugate[v].";
(* ----------------------------- spectra, thermodynamics and Green's functions *)
SectorBlock::usage = "SectorBlock[H, sector] extracts from a full-space matrix H the block of the sector.";
LowestStates::usage = "LowestStates[H, k] gives {energies, vectors} of the k lowest eigenstates of the Hermitian matrix H (dense below \
$FockDenseLimit; above, the ground state alone, k = 1, by the Lanczos recursion, and more states by Arnoldi, run from several \
starting vectors, with H diagonalised in their span, so that degenerate multiplets are complete).";
LehmannGreen::usage = "LehmannGreen[H, space, modes] computes the single-particle Green's function of the number-conserving Hamiltonian H on the whole \
Fock space, in the Lehmann representation: G_ab(z) = Sum_{n, m} (w_n + w_m) <n|c_a|m> <m|c_b^dagger|n> / (z - (E_m - E_n)), for the modes a, b in modes \
(ladder operators c[...], linear combinations of them, or mode indices). H is an expression of FermiWick, a matrix on the whole space or a function sector -> matrix, with numbers or \
with symbols (small clusters: every sector is diagonalised exactly). \"Temperature\" -> T weights the states with e^(-(E - \[Mu] N)/T)/Z, T a number or a \
symbol; at T = 0 (the default) G_ab(z) = <c_a (z - H + E0)^-1 c_b^dagger> + <c_b^dagger (z + H - E0)^-1 c_a>, averaged over the degenerate ground \
multiplet (with symbols, the lowest level for every value allowed by \"Assumptions\"). \"ChemicalPotential\" -> \[Mu] uses H - \[Mu] N. The result is an \
association with \"Temperature\", \"Poles\", \"Residues\", \"Modes\" and, when they are defined, \"GroundEnergy\", \"GroundSectors\", \"Degeneracy\" and \
\"GrandPotential\" (-T Log[Z]). Other options: \"N\" (the particle numbers that carry weight, default All), \"UseSz\" (work in (N, Sz) sectors; Automatic \
checks that H conserves Sz), \"Tolerance\" (energies closer than this are one level, 10^-9), \"ResidueCutoff\" (smaller residues are dropped, 10^-12). \
LehmannGreen[H, sector, modes] is the Green's function at zero temperature in the ground state of a sector: by the \
Lanczos recursion, with matrices on the sector and on its neighbours only, so that it reaches much larger clusters; \"Steps\" (200) is the number of steps, more of \
them for a smaller broadening.";
SpectralFunction::usage = "SpectralFunction[g, \[Omega], \[Eta]] = -Im Tr G(\[Omega] + I \[Eta])/Pi, the spectral function of the Green's function g given by LehmannGreen, summed over its \
modes, with the broadening \[Eta]; \[Omega] is a number or a list of numbers.";
PartitionFunction::usage = "PartitionFunction[H, space, T, \[Mu]] is the grand-canonical partition function Z = Tr e^(-(H - \[Mu] N)/T) of the \
number-conserving Hamiltonian H (an expression of FermiWick, a matrix on the whole space or a function sector -> matrix) on the whole Fock space of \
space; PartitionFunction[H, space, T] has \[Mu] = 0. With symbols in H, T or \[Mu] the result is exact, a sum of exponentials over the levels, to be \
differentiated: the grand potential \[CapitalOmega] = -T Log[Z], the entropy -D[\[CapitalOmega], T], the particle number -D[\[CapitalOmega], \[Mu]]. Options: \"N\" (the \
particle numbers kept, default All: one number gives the canonical ensemble), \"UseSz\", \"Assumptions\", \"Tolerance\".";
GrandPotential::usage = "GrandPotential[H, space, T, \[Mu]] is \[CapitalOmega] = -T Log[Z], with Z = PartitionFunction[H, space, T, \[Mu]]; with numbers it is \
computed from the lowest level, without overflow at low temperature, and at T = 0 it is the lowest value of H - \[Mu] N. Options as PartitionFunction.";
GreenMatrix::usage = "GreenMatrix[g, z] evaluates the Green's function g returned by LehmannGreen at the complex frequency z.";
(* --------------------------------------------------- effective Hamiltonians *)
SchriefferWolff::usage = "SchriefferWolff[H, U, n] is the effective Hamiltonian of H at large U, with one electron per site, to order n in the terms of H \
that do not contain U: H_eff = P e^S H e^-S P, where P projects on the lowest level of the terms proportional to U. For the Hubbard model it is a spin \
Hamiltonian with all the couplings up to t^n/U^(n-1), written with SdotS (and SdotScrossS, when time reversal is broken); without the symmetry under spin \
rotations it is written with SzOp, SpOp and SmOp. SchriefferWolff[H, U, {n}] is the term of order n alone. SchriefferWolff[{H0, V}, P, n] is the general case: a large part H0, a perturbation V, and the \
projector P on the states at low energy, which have the same energy in H0 (P can also be a FockSector, the one that contains them); with P = SingleOccupationProjector on an impurity it gives the Kondo coupling from \
the Anderson model. The modes can be c[i, s], c[i] without spin, c[i, f] with any \
number of flavours, c[i, o, s] with orbitals. H is an expression of FermiWick on a finite cluster, of first degree in U, with exact coefficients (numbers or real symbols); its terms proportional to U (or H0) must be diagonal in the occupations of the \
modes. Options: \"N\" (the number of electrons, by default one per site) and \"Matrix\" (True: {matrix, occupations}, the matrix between the states of the \
lowest level and their occupations, also when these are not one electron per site).";
(* -------------------------------------------------- the cache and the limits *)
ClearFockCache::usage = "ClearFockCache[] forgets the sectors built so far (they are cached by space and constraints).";
$FockFullLimit::usage = "$FockFullLimit is the largest number of modes for which sectors without a fixed particle number, which need the \
whole space, are built (default 24).";
$FockDenseLimit::usage = "$FockDenseLimit is the largest dimension of the matrices that LowestStates diagonalises densely (default 3000).";

Begin["`Private`"];
$FockDenseLimit = 3000;

(* ================================================================= spaces ================================================================= *)
Options[FockSpace] = {"Orbitals" -> None, "Spins" -> {"\[UpArrow]", "\[DownArrow]"}};
FockSpace[sites_List, opts : OptionsPattern[]] := Module[{orbs = OptionValue["Orbitals"], spins = OptionValue["Spins"], lists, m},
   If[! (orbs === None || ListQ[orbs] && orbs =!= {}) || ! (spins === None || ListQ[spins] && spins =!= {}) || sites === {},
    Message[FockSpace::args, {sites, opts}]; Return[$Failed]];
   lists = DeleteCases[{sites, orbs, spins}, None];
   m = Times @@ Length /@ lists;
   FockSpace[<|"Sites" -> sites, "Orbitals" -> orbs, "Spins" -> spins,
     "Shape" -> {Length[sites], If[orbs === None, 1, Length[orbs]], If[spins === None, 1, Length[spins]]}, "Count" -> m,
     "Dimension" -> 2^m, "Labels" -> Tuples[lists], "Modes" -> Apply[c, Tuples[lists], {1}], "Weights" -> 2^(m - Range[m]),
     "Index" -> AssociationThread[Tuples[lists], Range[m]]|>]];
FockSpace[a_Association][key_String] := a[key];
FockSpaceQ[FockSpace[_Association]] = True; FockSpaceQ[_] = False;
FockSpace /: MakeBoxes[s : FockSpace[a_Association], fmt_] :=
  BoxForm`ArrangeSummaryBox[FockSpace, s, None, {BoxForm`SummaryItem[{"Modes: ", a["Count"]}], BoxForm`SummaryItem[{"Dimension: ", a["Dimension"]}]},
   {BoxForm`SummaryItem[{"Sites: ", a["Sites"]}], BoxForm`SummaryItem[{"Orbitals: ", a["Orbitals"]}], BoxForm`SummaryItem[{"Spins: ", a["Spins"]}]}, fmt];
FockSpace::args = "FockSpace[sites, \"Orbitals\" -> orbitals, \"Spins\" -> spins] with a non-empty list of sites, and None or a non-empty \
list for the orbitals and the spins; got `1`.";

(* the labels of a mode are those of c in FermiWick, matched literally *)
modeOf[a_Association, labels_List] := Lookup[a["Index"], Key[labels], Missing[]];
ModeIndex[FockSpace[a_Association], (c | cDag)[labels___]] := ModeIndex[FockSpace[a], labels];
ModeIndex[FockSpace[a_Association], labels___] := With[{p = modeOf[a, {labels}]},
   If[MissingQ[p], Message[ModeIndex::label, c[labels]]; $Failed, p]];
ModeIndex::label = "`1` is not a mode of the space.";
(* mode indices or ladder operators -> indices; a failure throws *)
modeIndices[sp_, l_List] := Map[If[IntegerQ[#], #, With[{p = ModeIndex[sp, #]}, If[p === $Failed, Throw[$Failed, fwFail], p]]] &, l];

(* ================================================================= checks ================================================================= *)
modesOK[m_, ops_List] := VectorQ[ops, IntegerQ[#] && # != 0 && Abs[#] <= m &];
checkOps[head_, m_, ops_] := If[modesOK[m, ops], True, Message[head::mode, ops, m]; False];
FockMatrix::mode = "The operator string `1` must contain nonzero integers with absolute value at most the number of modes, `2`.";
LehmannGreen::mode = "Mode indices `1` must be integers between 1 and `2`.";
posModesOK[head_, m_, al_List] := If[VectorQ[al, IntegerQ[#] && 1 <= # <= m &], True, Message[head::mode, al, m]; False];
spinCheck[head_, t_] := If[spaceOf[t]["Shape"][[3]] == 2, True, Message[head::spin]; False];
SpinSquared::spin = "Spin operators need exactly two spins (the first is up).";

(* ================================================================= bits =================================================================== *)
(* BitGet and DigitCount are not vectorised; shifts, masks and table look-ups on packed arrays are. *)
pop16 = Module[{p = {0}}, Do[p = Join[p, p + 1], {16}]; Developer`ToPackedArray[p]];
popCount[k_] := Module[{n = pop16[[BitAnd[k, 65535] + 1]], r = BitShiftRight[k, 16]},
   While[Max[r] > 0, n += pop16[[BitAnd[r, 65535] + 1]]; r = BitShiftRight[r, 16]]; n];
bitsOf[m_, k_, al_] := BitAnd[BitShiftRight[k, m - al], 1];          (* occupation of mode al in the states k *)
maskOf[m_, modes_List] := Total[2^(m - Union[modes])];
countIn[m_, k_, modes_List] := If[modes === {}, 0 k, popCount[BitAnd[k, maskOf[m, modes]]]];

(* all m-bit integers with n bits set, in increasing order, built bit by bit (never enumerates 2^m states) *)
combinations[m_, n_] := Module[{A = <|0 -> {0}|>},
   If[n < 0 || n > m, Return[Developer`ToPackedArray[{}, Integer]]];
   Do[A = Association@Table[q -> Join[Lookup[A, q, {}], Lookup[A, q - 1, {}] + 2^(mp - 1)], {q, Max[0, n - (m - mp)], Min[n, mp]}], {mp, m}];
   Developer`ToPackedArray[A[n]]];
(* rank of k among the m-bit integers with the same number of bits set, in increasing order (combinatorial number system):
   r = Sum_i Binomial[p_i, i] over the set bits p_1 < p_2 < ... It is read 12 bits at a time: the bits of a chunk with j set bits
   below it give Sum_i Binomial[p_i, j + i], tabulated for every value of the chunk and every j (rankTables). *)
rankTables[m_] := rankTables[m] = Table[Module[{w = Min[12, m - 12 c], v, bits, cum},
     v = Range[0, 2^w - 1]; bits = Table[BitAnd[BitShiftRight[v, q], 1], {q, 0, w - 1}]; cum = Accumulate[bits];
     Developer`ToPackedArray[Flatten[Transpose[Table[Total[Table[bits[[q + 1]] Binomial[12 c + q, j + cum[[q + 1]]], {q, 0, w - 1}]], {j, 0, m}]]]]],
    {c, 0, Ceiling[m/12] - 1}];
combRank[m_, k_] := Module[{cnt = 0 k, r = 0 k, v, tabs = rankTables[m]},
   Do[v = BitAnd[BitShiftRight[k, 12 (ch - 1)], 4095]; r += tabs[[ch]][[v (m + 1) + cnt + 1]]; cnt += pop16[[v + 1]], {ch, Length[tabs]}]; r];

(* ================================================================= sectors ================================================================ *)
$FockFullLimit = 24;
Options[FockSector] = {"N" -> All, "Sz" -> All, "Counts" -> {}};
FockSector[sp : FockSpace[a_Association], opts : OptionsPattern[]] := Catch[
   With[{key = {sp, OptionValue["N"], OptionValue["Sz"], countsOf[sp, OptionValue["Counts"]]}},
    If[KeyExistsQ[$sectorCache, key], $sectorCache[key],
     With[{r = makeSector @@ key}, If[FockSectorQ[r], $sectorCache[key] = r]; r]]], fwFail];     (* failures are not cached *)
(* "Counts": the modes as ladder operators or indices *)
countsOf[sp_, cnt_] := If[MatchQ[cnt, {{_List, _Integer} ...}], {modeIndices[sp, #[[1]]], #[[2]]} & /@ cnt, cnt];
$sectorCache = <||>;
ClearFockCache[] := ($sectorCache = <||>;);
makeSector[sp : FockSpace[a_Association], n_, sz_, cnt_] := Module[{m = a["Count"], idx, keep, lookup},
   If[! (n === All || IntegerQ[n]), Message[FockSector::opt, "N", n]; Return[$Failed]];
   If[! (sz === All || IntegerQ[2 sz]), Message[FockSector::opt, "Sz", sz]; Return[$Failed]];
   If[! MatchQ[cnt, {{{___Integer}, _Integer} ...}] || ! AllTrue[Flatten[cnt[[All, 1]]], 1 <= # <= m &],
    Message[FockSector::counts, cnt, m]; Return[$Failed]];
   If[sz =!= All && a["Shape"][[3]] =!= 2, Message[FockSector::spin]; Return[$Failed]];
   If[n === All && m > $FockFullLimit, Message[FockSector::big, m, $FockFullLimit]; Return[$Failed]];
   idx = If[n === All, Developer`ToPackedArray[Range[0, 2^m - 1]], combinations[m, n]];
   keep = ConstantArray[1, Length[idx]];
   If[sz =!= All, keep *= 1 - Unitize[countIn[m, idx, Range[1, m, 2]] - countIn[m, idx, Range[2, m, 2]] - 2 sz]];
   Do[keep *= 1 - Unitize[countIn[m, idx, cc[[1]]] - cc[[2]]], {cc, cnt}];
   If[Min[keep] == 0, idx = Pick[idx, keep, 1]];
   (* position look-up: through the rank in the fixed-N sector (array of size Binomial[m, n]) or, without N, an array of size 2^m *)
   lookup = Which[
     n =!= All && Length[idx] == Binomial[m, n], None,
     n =!= All, Module[{map = ConstantArray[0, Binomial[m, n]]}, map[[combRank[m, idx] + 1]] = Range[Length[idx]]; Developer`ToPackedArray[map]],
     True, Module[{map = ConstantArray[0, 2^m]}, map[[idx + 1]] = Range[Length[idx]]; Developer`ToPackedArray[map]]];
   FockSector[<|"Space" -> sp, "Indices" -> Developer`ToPackedArray[idx], "Lookup" -> lookup, "Dimension" -> Length[idx],
     "Constraints" -> <|"N" -> n, "Sz" -> sz, "Counts" -> cnt|>|>]];
FockSector::spin = "\"Sz\" needs exactly two spins.";
FockSector::opt = "Invalid value of \"`1`\": `2`.";
FockSector::counts = "\"Counts\" must be a list {{modes, n}, ...} with modes of the space (`2` modes); got `1`.";
FockSector::big = "A sector without fixed \"N\" on `1` modes needs the whole space; this is allowed up to $FockFullLimit = `2` modes.";
FockSector[a_Association][key_String] := a[key];
FockSectorQ[FockSector[_Association]] = True; FockSectorQ[_] = False;
FockSector /: MakeBoxes[s : FockSector[a_Association], fmt_] :=
  BoxForm`ArrangeSummaryBox[FockSector, s, None, {BoxForm`SummaryItem[{"Dimension: ", a["Dimension"]}],
    BoxForm`SummaryItem[{"Constraints: ", Select[a["Constraints"], # =!= All && # =!= {} &]}]}, {}, fmt];

(* 1-based positions of the states k in the sector, 0 for the states that are not in it *)
positionsIn[s_FockSector, k_] := Module[{m = s["Space"]["Count"], n = s["Constraints"]["N"], lk = s["Lookup"], ok, r},
   If[n === All, lk[[k + 1]],
    ok = 1 - Unitize[popCount[k] - n];
    r = Clip[combRank[m, k], {0, Binomial[m, n] - 1}];
    ok If[lk === None, r + 1, lk[[r + 1]]]]];

toSector[s_FockSector] := s;
toSector[sp_FockSpace] := With[{r = FockSector[sp]}, If[FockSectorQ[r], r, Throw[$Failed, fwFail]]];   (* caught by the public functions *)
spaceOf[s_FockSector] := s["Space"];
spaceOf[sp_FockSpace] := sp;
spaceOf[{s_, _}] := spaceOf[s];

(* sector reached from s by an operator that changes N by dn and Sz by dsz; "Counts" constraints are dropped *)
shiftSector[s_FockSector, dn_, dsz_] := Module[{cs = s["Constraints"]},
   If[(cs["N"] === All || dn == 0) && (cs["Sz"] === All || dsz == 0) && cs["Counts"] === {}, s,
    FockSector[s["Space"], "N" -> If[cs["N"] === All, All, cs["N"] + dn], "Sz" -> If[cs["Sz"] === All, All, cs["Sz"] + dsz]]]];
(* sector reached from s by the string ops: N, Sz and every count are shifted by the exact change the string produces *)
targetSector[s_FockSector, ops_List] := Module[{cs = s["Constraints"], dn = opDeltaN[ops], dsz = opDeltaSz[s["Space"], ops], dc},
   dc = Table[Total[Sign[Select[ops, MemberQ[cc[[1]], Abs[#]] &]]], {cc, cs["Counts"]}];
   If[(cs["N"] === All || dn == 0) && (cs["Sz"] === All || dsz == 0) && AllTrue[dc, # == 0 &], s,
    FockSector[s["Space"], "N" -> If[cs["N"] === All, All, cs["N"] + dn], "Sz" -> If[cs["Sz"] === All, All, cs["Sz"] + dsz],
     "Counts" -> MapThread[{#1[[1]], #1[[2]] + #2} &, {cs["Counts"], dc}]]]];

OccupationBasis[t : (_FockSpace | _FockSector)] := With[{s = toSector[t]}, IntegerDigits[s["Indices"], 2, s["Space"]["Count"]]];
BasisState[t : (_FockSpace | _FockSector), occ_List] := With[{s = toSector[t]},
   If[! (VectorQ[occ, MatchQ[#, 0 | 1] &] && Length[occ] == s["Space"]["Count"]), Message[BasisState::occ, occ, s["Space"]["Count"]]; Return[$Failed]];
   With[{p = positionsIn[s, {FromDigits[occ, 2]}][[1]]}, If[p == 0, Message[BasisState::out]; $Failed, SparseArray[{p} -> 1, {s["Dimension"]}]]]];
BasisState::occ = "`1` is not a list of `2` occupations 0 or 1.";
BasisState::out = "The state is not in the sector.";

(* ================================================================= ladder strings ========================================================= *)
(* apply the operator string ops (right to left) to the states cur0; pos0 is carried along (the source positions).
   Returns {pos kept, image states, sign}. *)
applyString[m_, ops_List, cur0_, pos0_] := Module[{pos = pos0, cur = cur0, sg = ConstantArray[1, Length[cur0]], b, sel, a, par},
   Do[
    a = Abs[o];
    b = BitAnd[BitShiftRight[cur, m - a], 1];
    sel = If[o > 0, 1 - b, b];                                       (* creation needs an empty mode, annihilation an occupied one *)
    If[Min[sel] == 0, {pos, cur, sg} = Pick[#, sel, 1] & /@ {pos, cur, sg}];
    par = BitAnd[popCount[BitShiftRight[cur, m - a + 1]], 1];       (* Jordan-Wigner: modes beta < alpha are the higher bits *)
    sg = sg (1 - 2 par);
    cur = If[o > 0, cur + 2^(m - a), cur - 2^(m - a)],
    {o, Reverse[ops]}];
   {pos, cur, sg}];

opDeltaN[ops_] := Total[Sign[ops]];
opDeltaSz[sp_, ops_] := If[sp["Shape"][[3]] == 2, Total[Sign[#] If[OddQ[Abs[#]], 1/2, -1/2] & /@ ops], 0];
(* a string that creates and annihilates every mode equally often maps each basis state on itself *)
diagonalStringQ[ops_List] := AllTrue[Values[GroupBy[ops, Abs, Total[Sign[#]] &]], # == 0 &];

(* matrix elements of the string ops from the sector "from" to the sector "to": {{row, column} pairs, values} *)
ladderRules[{from_FockSector, to_FockSector}, ops_List] := Module[{m = from["Space"]["Count"], src, img, sg, rows, keep},
   If[from["Dimension"] == 0 || to["Dimension"] == 0, Return[{{}, {}}]];
   {src, img, sg} = applyString[m, ops, from["Indices"], Range[from["Dimension"]]];
   If[src === {}, Return[{{}, {}}]];
   If[from === to && diagonalStringQ[ops], Return[{Transpose[{src, src}], sg}]];          (* no look-up of the images *)
   rows = positionsIn[to, img];
   keep = Unitize[rows];
   If[Total[keep] == 0, {{}, {}}, {Transpose[{Pick[rows, keep, 1], Pick[src, keep, 1]}], Pick[sg, keep, 1]}]];
(* SparseArray that adds repeated entries instead of keeping the first one *)
summedSparse[pos_, vals_, dims_] := If[pos === {}, SparseArray[{}, dims],
   Module[{old = "TreatRepeatedEntries" /. ("SparseArrayOptions" /. SystemOptions["SparseArrayOptions"])},
    Internal`WithLocalSettings[SetSystemOptions["SparseArrayOptions" -> {"TreatRepeatedEntries" -> 1}],
     SparseArray[pos -> vals, dims], SetSystemOptions["SparseArrayOptions" -> {"TreatRepeatedEntries" -> old}]]]];
ladderMatrix[{from_FockSector, to_FockSector}, ops_List] := With[{r = ladderRules[{from, to}, ops]},
   If[r[[1]] === {}, SparseArray[{}, {to["Dimension"], from["Dimension"]}], SparseArray[r[[1]] -> r[[2]], {to["Dimension"], from["Dimension"]}]]];
pairQ[{from : (_FockSpace | _FockSector), to : (_FockSpace | _FockSector)}] := If[spaceOf[from] === spaceOf[to], True,
   Message[FockMatrix::space]; False];
pairQ[_] = False;
FockMatrix::space = "The two sectors belong to different spaces.";
ladder[{from : (_FockSpace | _FockSector), to : (_FockSpace | _FockSector)}, ops_List] :=
  If[pairQ[{from, to}] && checkOps[FockMatrix, spaceOf[from]["Count"], ops], ladderMatrix[{toSector[from], toSector[to]}, ops], $Failed];
ladder[t : (_FockSpace | _FockSector), ops_List] := If[! checkOps[FockMatrix, spaceOf[t]["Count"], ops], $Failed,
   With[{s = toSector[t]}, ladderMatrix[{s, targetSector[s, ops]}, ops]]];

(* fockOperator[target, {{coefficient, string}, ...}]: a sum of strings in one pass, all matrix elements collected and summed in a
   single SparseArray (ladder[target, string] is one string).
   The target is the sector reached by the strings; when they reach different sectors only through "Counts" constraints, the
   target is the (N, Sz) sector without them. *)
termsOK[m_, terms_] := If[MatchQ[terms, {{_, _List} ...}] && AllTrue[terms[[All, 2]], modesOK[m, #] &], True,
   Message[FockMatrix::terms]; False];
FockMatrix::terms = "Terms must be {coefficient, operator string} with nonzero mode indices up to the number of modes.";
fockOperator[{from : (_FockSpace | _FockSector), to : (_FockSpace | _FockSector)}, terms_List] :=
  If[pairQ[{from, to}] && termsOK[spaceOf[from]["Count"], terms], sumOfStrings[toSector[from], toSector[to], terms], $Failed];
fockOperator[t : (_FockSpace | _FockSector), terms_List] := Module[{s, targets, dn, dsz},
   If[! termsOK[spaceOf[t]["Count"], terms], Return[$Failed]];
   s = toSector[t];
   If[terms === {}, Return[SparseArray[{}, {s["Dimension"], s["Dimension"]}]]];
   targets = DeleteDuplicates[targetSector[s, #[[2]]] & /@ terms];
   If[Length[targets] > 1,
    {dn, dsz} = {DeleteDuplicates[opDeltaN /@ terms[[All, 2]]], DeleteDuplicates[opDeltaSz[s["Space"], #] & /@ terms[[All, 2]]]};
    If[Length[dn] > 1 || (s["Constraints"]["Sz"] =!= All && Length[dsz] > 1), Message[FockMatrix::mixed]; Return[$Failed]];
    targets = {shiftSector[s, First[dn], First[dsz]]}];
   sumOfStrings[s, First[targets], terms]];
(* The matrix elements are summed in batches of about $batchEntries: the memory is that of the result and of one batch, not that of
   all the matrix elements of all the strings together. The strings that map each state on itself (densities, interactions) are
   summed in one vector, the diagonal. *)
$batchEntries = 4 10^6;
sumOfStrings[s_FockSector, to_FockSector, terms_] :=
  Module[{d = s["Dimension"], dims = {to["Dimension"], s["Dimension"]}, total, diagonal = 0, positions, values, count = 0, size = 0, addBatch, r, v},
   total = SparseArray[{}, dims];
   addBatch[] := If[count > 0,
     total = total + summedSparse[Join @@ Array[positions, count], Join @@ Array[values, count], dims];
     Clear[positions, values]; count = size = 0];
   Do[
    If[s === to && d > 0 && diagonalStringQ[tm[[2]]],
     r = applyString[s["Space"]["Count"], tm[[2]], s["Indices"], Range[d]];                 (* {states kept, their images, signs} *)
     v = ConstantArray[0, d]; v[[r[[1]]]] = r[[3]]; diagonal = diagonal + tm[[1]] v,
     r = ladderRules[{s, to}, tm[[2]]];
     If[r[[1]] =!= {},
      count++; positions[count] = r[[1]]; values[count] = tm[[1]] r[[2]]; size += Length[r[[2]]];
      If[size > $batchEntries, addBatch[]]]],
    {tm, terms}];
   addBatch[];
   If[diagonal === 0, total, total + diagonalSparse[diagonal]]];
diagonalSparse[v_] := With[{p = Flatten[SparseArray[v]["NonzeroPositions"]]},       (* numbers or symbols *)
   If[p === {}, SparseArray[{}, {Length[v], Length[v]}], SparseArray[Transpose[{p, p}] -> v[[p]], {Length[v], Length[v]}]]];
FockMatrix::mixed = "All the terms must change N (and Sz, on a sector with fixed Sz) by the same amount: give the target {fromSector, toSector}.";

diag[s_FockSector, v_] := With[{d = s["Dimension"], nz = Unitize[v]},       (* Band[] with a long list of values is slow *)
   If[Total[nz] == 0, SparseArray[{}, {d, d}], With[{r = Pick[Range[d], nz, 1]}, SparseArray[Transpose[{r, r}] -> Pick[v, nz, 1], {d, d}]]]];
spinZ[t : (_FockSpace | _FockSector)] := If[! spinCheck[SpinSquared, t], $Failed,
   With[{s = toSector[t], m = spaceOf[t]["Count"]}, diag[s, (countIn[m, s["Indices"], Range[1, m, 2]] - countIn[m, s["Indices"], Range[2, m, 2]])/2]]];
spinPlus[s_FockSector] := fockOperator[{s, shiftSector[s, 0, 1]}, Table[{1, {a, -(a + 1)}}, {a, 1, s["Space"]["Count"], 2}]];
SpinSquared[t : (_FockSpace | _FockSector)] := If[! spinCheck[SpinSquared, t], $Failed,
   With[{s = toSector[t]}, With[{sp = spinPlus[s], sz = spinZ[s]}, ConjugateTranspose[sp] . sp + sz . sz + sz]]];

(* ================================================================= operators of FermiWick ================================================= *)
(* expr -> list of {coefficient, string}: ToLadderBasis writes the composite and defined operators with c and cDag, and iTermList
   gives every product in the order written *)
stringOf[sp_, op_] := Which[
   MatchQ[op, _cDag], {modeIndices[sp, {op}][[1]]},
   MatchQ[op, _c], {-modeIndices[sp, {op}][[1]]},
   True, Message[FockMatrix::op, op]; Throw[$Failed, fwFail]];
fockTerms[sp_, expr_] := Select[{#[[1]], Join @@ (stringOf[sp, #] & /@ #[[2]])} & /@ FermiWick`Private`iTermList[ToLadderBasis[expr]],
   #[[1]] =!= 0 &];
FockMatrix::op = "`1` is not a ladder operator of FermiWick, and ToLadderBasis does not write it with c and cDag.";
FockMatrix[expr_, t : (_FockSpace | _FockSector | {_FockSpace | _FockSector, _FockSpace | _FockSector})] :=
  With[{terms = fockTerms[spaceOf[t], expr]},
   If[terms === {}, With[{s = toSector[If[ListQ[t], First[t], t]]}, SparseArray[{}, {s["Dimension"], s["Dimension"]}]], fockOperator[t, terms]]];
FockExpectation[expr_, v_?VectorQ, t : (_FockSpace | _FockSector)] := With[{s = toSector[t]},
   If[Length[v] != s["Dimension"], Message[FockExpectation::dim, Length[v], s["Dimension"]]; $Failed,
    Conjugate[v] . FockMatrix[expr, {s, s}] . v]];
FockExpectation::dim = "The vector has length `1`, the space or sector dimension `2`.";

(* ================================================================= symmetries ============================================================= *)
ParticleHoleOperator[sp : FockSpace[a_Association], first0_Integer : 1, last_ : Automatic] := Module[{m = a["Count"], first = Max[first0, 1], l, idx, flip, sgn, img},
   l = If[last === Automatic, m, Min[last, m]];
   If[first > l, Return[IdentityMatrix[2^m, SparseArray]]];               (* empty range *)
   idx = Developer`ToPackedArray[Range[0, 2^m - 1]];
   flip = Total[a["Weights"][[first ;; l]]];
   (* exp(-i pi sum_alpha (alpha - 1) n_alpha) on the image, times sigma_x on each mode *)
   img = BitXor[idx, flip];
   sgn = 1 - 2 BitAnd[Total[Table[(al - 1) bitsOf[m, img, al], {al, first, l}]], 1];
   SparseArray[Transpose[{img + 1, idx + 1}] -> sgn, {2^m, 2^m}]];

TimeReversal[sp : FockSpace[a_Association]] := Module[{npair, cup, cdn, g, uloc, U},
   If[a["Shape"][[3]] =!= 2, Message[TimeReversal::spin]; Return[$Failed]];
   npair = a["Shape"][[1]] a["Shape"][[2]];
   cup = KroneckerProduct[{{0, 1}, {0, 0}}, IdentityMatrix[2]];
   cdn = KroneckerProduct[{{1, 0}, {0, -1}}, {{0, 1}, {0, 0}}];
   g = Sum[ConjugateTranspose[{cup, cdn}[[s1]]] . {cup, cdn}[[s2]] PauliMatrix[2][[s1, s2]], {s1, 2}, {s2, 2}];
   uloc = MatrixExp[-I Pi/2 g];
   U = If[npair == 1, SparseArray[uloc], SparseArray[KroneckerProduct @@ ConstantArray[SparseArray[uloc], npair]]];
   <|"U" -> U, "Apply" -> (U . Conjugate[#] &), "Inverse" -> (Conjugate[ConjugateTranspose[U] . #] &)|>];
TimeReversal::spin = "Time reversal needs exactly two spins.";

(* ================================================================= states and kets ======================================================= *)
localSymbols = {"0", "\[DownArrow]", "\[UpArrow]", "\[UpArrow]\[DownArrow]"};
StateToKet[t : (_FockSpace | _FockSector), v_?VectorQ] := Module[{s = toSector[t], sp = spaceOf[t], sh, nz, label},
   If[Length[v] != s["Dimension"], Message[StateToKet::dim, Length[v], s["Dimension"]]; Return[$Failed]];
   sh = sp["Shape"]; nz = Most[ArrayRules[SparseArray[v]]];
   label[k_] := Module[{o = IntegerDigits[s["Indices"][[k]], 2, sp["Count"]]},
     If[sh[[3]] == 2, Partition[localSymbols[[FromDigits[#, 2] + 1]] & /@ Partition[o, 2], sh[[2]]], Partition[o, sh[[2]] sh[[3]]]]];
   Total[(#[[2]] Ket[label[#[[1, 1]]]]) & /@ nz]];
StateToKet::dim = FockExpectation::dim;

(* The reduced density matrix. The modes chosen are brought in front of the others, in the order given: a state takes a minus sign for every pair of occupied modes
   that change their order. Then v is a matrix, the states of the chosen modes by those of the others, and rho = V V^+. *)
schmidtMatrix[v_, s_FockSector, chosen_List] :=
  Module[{m = s["Space"]["Count"], occupied = Transpose[OccupationBasis[s]], none, others, crossings, sign, number, rows, columns},    (* occupied: a list of 0 and 1 for each mode *)
   none = 0 First[occupied]; others = Complement[Range[m], chosen];
   crossings = Select[Subsets[Join[chosen, others], {2}], #[[1]] > #[[2]] &];
   sign = 1 - 2 Mod[none + Total[occupied[[#1]] occupied[[#2]] & @@@ crossings], 2];
   number[list_] := Fold[2 #1 + #2 &, none, list];                                          (* the state of some modes as an integer *)
   {rows, columns} = {1 + number[occupied[[chosen]]], number[occupied[[others]]]};
   columns = Lookup[AssociationThread[Union[columns], Range[Length[Union[columns]]]], columns];
   SparseArray[Transpose[{rows, columns}] -> sign Normal[v], {2^Length[chosen], Max[columns]}]];
chosenModes[sp_, l_List] := If[MatchQ[l, {(_c | _cDag) ..}], modeIndices[sp, l],
   With[{positions = Join @@ (Function[site, Flatten[Position[sp["Modes"], c[site, ___], {1}, Heads -> False]]] /@ l)},
    If[positions === {} || ! SubsetQ[sp["Sites"], l], Message[ReducedDensityMatrix::sites, l]; Throw[$Failed, fwFail], positions]]];
ReducedDensityMatrix[v_?VectorQ, t : (_FockSpace | _FockSector), l_List] := With[{s = toSector[t]},
   If[Length[v] != s["Dimension"], Message[FockExpectation::dim, Length[v], s["Dimension"]]; $Failed,
    With[{m = schmidtMatrix[v, s, chosenModes[spaceOf[t], l]]}, m . ConjugateTranspose[m]]]];
ReducedDensityMatrix::sites = "`1` is not a list of sites, or of modes c[...], of the space.";
EntanglementEntropy[v_?VectorQ, t : (_FockSpace | _FockSector), l_List] := With[{s = toSector[t]},
   If[Length[v] != s["Dimension"], Message[FockExpectation::dim, Length[v], s["Dimension"]]; $Failed,
    With[{m = Normal[schmidtMatrix[v, s, chosenModes[spaceOf[t], l]]]},
     With[{p = If[MatrixQ[m, NumericQ] && ! FreeQ[m, _Real], Select[SingularValueList[m]^2, # > 10^-16 &], DeleteCases[Eigenvalues[m . ConjugateTranspose[m]], 0]]},
      If[VectorQ[p, NumberQ], -Total[p Log[p]], Simplify[-Total[p Log[p]]]]]]]];

(* The Jordan-Wigner transformation. A Pauli string is X^x Z^z, with x and z integers whose bits are the modes: c_a = Z_1 ... Z_(a-1) X_a (1 - Z_a)/2 and
   cDag_a = Z_1 ... Z_(a-1) X_a (1 + Z_a)/2, and (X^x Z^z) (X^u Z^w) = (-1)^|z & u| X^(x xor u) Z^(z xor w). At the end X Z = -I Y. *)
ToPauliStrings[expr_, sp_FockSpace] := Module[{m = sp["Count"], below, bit, factors, multiply, terms, string},
   bit[a_] := 2^(m - a); below[a_] := 2^m - 2^(m - a + 1);
   factors[a_] := With[{b = Abs[a]}, {{1/2, bit[b], below[b]}, {Sign[a]/2, bit[b], below[b] + bit[b]}}];
   multiply[l_, r_] := Join @@ Outer[{#1[[1]] #2[[1]] (-1)^DigitCount[BitAnd[#1[[3]], #2[[2]]], 2, 1], BitXor[#1[[2]], #2[[2]]], BitXor[#1[[3]], #2[[3]]]} &, l, r, 1];
   terms = Join @@ (Function[{coefficient, ops}, {coefficient #1, #2, #3} & @@@ Fold[multiply, {{1, 0, 0}}, factors /@ ops]] @@@ fockTerms[sp, expr]);
   string[x_, z_] := StringJoin[Switch[#, {0, 0}, "I", {1, 0}, "X", {0, 1}, "Z", {1, 1}, "Y"] & /@ Transpose[IntegerDigits[{x, z}, 2, m]]];
   KeySort[DeleteCases[KeyMap[string @@ # &, Association[KeyValueMap[#1 -> Expand[Total[#2] (-I)^DigitCount[BitAnd @@ #1, 2, 1]] &, GroupBy[terms, Rest -> First]]]], _?PossibleZeroQ]]];

(* X_a = Z_1 ... Z_(a-1) (cDag_a + c_a), Y_a = I Z_1 ... Z_(a-1) (cDag_a - c_a), Z_a = 1 - 2 n_a. In a string, read from the first mode, every X or Y after the mode b leaves a Z_b there,
   which only changes the sign of c_b in (cDag_b +- c_b) *)
FromPauliStrings[strings_Association, sp_FockSpace] := Module[{m = sp["Count"], modes = sp["Modes"]},
   Scan[If[! StringMatchQ[#, RegularExpression["[IXYZ]{" <> ToString[m] <> "}"]], Message[ToPauliStrings::string, #, m]; Throw[$Failed, fwFail]] &, Keys[strings]];
   NormalOrder[Total[KeyValueMap[Function[{string, coefficient}, Module[{letters = Characters[string], after, factor},
         after = Reverse[Prepend[Most[Accumulate[Reverse[Boole[MemberQ[{"X", "Y"}, #]] & /@ letters]]], 0]];           (* the number of X and Y after each mode *)
         factor[a_] := With[{e = (-1)^after[[a]], x = modes[[a]], y = cDag @@ modes[[a]]},
           Switch[letters[[a]], "X", y + e x, "Y", I (y - e x), "Z", If[e == 1, 1 - 2 y ** x, 1], "I", If[e == 1, 1, 1 - 2 y ** x]]];
         coefficient If[Length[#] == 0, 1, If[Length[#] == 1, First[#], NonCommutativeMultiply @@ #]] &[DeleteCases[Array[factor, m], 1]]]], strings]]]];

(* ================================================================= diagonalisation and Green's functions =================================== *)
SectorBlock[H_, s_FockSector] := H[[s["Indices"] + 1, s["Indices"] + 1]];

LowestStates[H_, k_Integer] := Module[{n = Length[H], vals, vecs, ord},
   If[n == 0, Return[{{}, {}}]];
   If[n <= $FockDenseLimit || k >= n - 1,
    {vals, vecs} = Eigensystem[N@Normal[(H + ConjugateTranspose[H])/2]]; ord = Ordering[Re@vals, Min[k, n]];
    {Re@vals[[ord]], vecs[[ord]]},
    If[k == 1, lanczosGround[N[H]], lowestComplete[H, k]]]];
(* The ground state by the Lanczos recursion. The first pass builds the tridiagonal matrix {a, b} until its lowest eigenvector has converged:
   the residual |H v - E v| is the last off-diagonal element times the last component of that eigenvector. The second pass repeats the
   recursion from the same vector and sums the state, so that only a few vectors are kept in memory. Without convergence, Arnoldi. *)
lanczosGround[H_] := Module[{start, q, old, w, a = {}, b = {}, beta = 0., steps = 0, check = 20, energy, ritz, converged = False, state},
   start = BlockRandom[SeedRandom[1]; Normalize[RandomReal[{-1, 1}, Length[H]]]];       (* always the same vector, without touching the random state of the session *)
   q = start; old = 0. start;
   While[! converged && steps < 2000,
    steps++;
    w = H . q - beta old; AppendTo[a, Re[Conjugate[q] . w]]; w = w - Last[a] q; beta = Norm[w]; AppendTo[b, beta];
    If[steps == check || beta < 10.^-12,
     {energy, ritz} = lowestTridiagonal[a, Most[b]];
     converged = beta Abs[Last[ritz]] < 10.^-11 (Max[Abs[a]] + 2 Max[b]);
     check = Ceiling[1.15 check]];
    If[! converged, old = q; q = w/beta]];
   If[! converged, Return[arnoldi[H, 1, Automatic]]];
   q = start; old = 0. start; state = First[ritz] q; beta = 0.;
   Do[w = H . q - beta old; w = w - a[[j]] q; beta = b[[j]]; old = q; q = w/beta; state = state + ritz[[j + 1]] q, {j, steps - 1}];
   {{energy}, {Normalize[state]}}];
(* the lowest eigenvalue, with its vector, of the symmetric tridiagonal matrix with diagonal a and off-diagonal b *)
lowestTridiagonal[a_, b_] := Module[{vals, vecs, i},
   {vals, vecs} = Eigensystem[If[b === {}, {a}, DiagonalMatrix[a] + DiagonalMatrix[b, 1] + DiagonalMatrix[b, -1]]];
   i = First[Ordering[vals, 1]]; {vals[[i]], vecs[[i]]}];
(* Arnoldi from a given (or the default) starting vector: the kk lowest Ritz pairs *)
arnoldi[H_, kk_, v0_] := Module[{vals, vecs, ord},
   {vals, vecs} = Eigensystem[-N[H], kk, Method -> Join[{"Arnoldi", "Criteria" -> "RealPart"}, If[v0 === Automatic, {}, {"StartingVector" -> v0}]]];
   ord = Ordering[-Re@vals]; {-Re@vals[[ord]], vecs[[ord]]}];
(* A Krylov space built from one vector contains a single copy of each exactly degenerate eigenvalue, so Arnoldi finds the other
   copies only by accident. For k > 1: run Arnoldi from several random starting vectors, collect the vectors found, and diagonalise H
   in their span (Rayleigh-Ritz), until the k lowest values stop changing. *)
lowestComplete[H_, k_] := Module[{n = Length[H], kk, basis = {}, new, hs, e, v, prev = None, runs = 0, stable = 0, Hn = N[H]},
   kk = Min[k + 5, n - 2];
   While[stable < 2 && runs < 12,
    runs++;
    new = arnoldi[Hn, kk, If[runs == 1, Automatic, RandomReal[{-1, 1}, n]]][[2]];
    basis = Select[Orthogonalize[Join[basis, new]], Norm[#] > 0.5 &];
    hs = Conjugate[basis] . (Hn . Transpose[basis]);
    {e, v} = Eigensystem[(hs + ConjugateTranspose[hs])/2];
    e = Re[e]; With[{o = Ordering[e]}, e = e[[o]]; v = v[[o]]];
    If[prev =!= None && Max[Abs[e[[;; k]] - prev]] < 10^-9 Max[1, Abs[e[[1]]]], stable++, stable = 0];
    prev = e[[;; k]]];
   {e[[;; k]], v[[;; k]] . basis}];

Options[LehmannGreen] = {"Temperature" -> 0, "ChemicalPotential" -> 0, "Assumptions" :> $Assumptions, "Tolerance" -> 10^-9, "ResidueCutoff" -> 10^-12, "N" -> All,
   "UseSz" -> Automatic, "Steps" -> 200};
(* H: a matrix on the whole space, a function sector -> matrix, or an expression of FermiWick (its matrix is built sector by sector) *)
LehmannGreen[H_, sp_FockSpace, modes0_List, opts : OptionsPattern[]] := With[{h = matrixFunction[H]},
   If[AllTrue[modes0, MatchQ[#, _Integer | _c | _cDag] &], lehmannGreen[h, sp, modes0, opts],
    (* linear combinations m_a = Sum_x U_ax c_x: G_ab = Sum_xy U_ax G_xy U_by^* *)
    Module[{combinations = modeTerms[LehmannGreen, sp, #] & /@ modes0, modes, U, g},
     modes = Union[Flatten[combinations[[All, All, 2]]]];
     U = Table[Total[Cases[m, {x_, mode} :> x]], {m, combinations}, {mode, modes}];
     g = lehmannGreen[h, sp, modes, opts];
     If[g === $Failed, $Failed, <|g, "Modes" -> modes0, "Residues" -> (U . # . Transpose[lehmannConj[U]] & /@ g["Residues"])|>]]]];
matrixFunction[H_] := If[MatrixQ[H] || MatchQ[H, _Function | _Symbol], H, With[{e = H}, FockMatrix[e, #] &]];
(* a mode, or a linear combination of modes, as a list {coefficient, mode index} *)
modeTerms[head_, sp_, k_Integer] := If[1 <= k <= sp["Count"], {{1, k}}, Message[head::mode, k, sp["Count"]]; Throw[$Failed, fwFail]];
modeTerms[head_, sp_, cDag[l__]] := modeTerms[head, sp, c[l]];
modeTerms[head_, sp_, m_] := With[{terms = fockTerms[sp, m]},
   If[MatchQ[terms, {{_, {_Integer?Negative}} ..}], {#1, -First[#2]} & @@@ terms, Message[head::combination, m]; Throw[$Failed, fwFail]]];
LehmannGreen::combination = "`1` is not a linear combination of the operators c[...].";

(* The ground state of a sector, and G_ab(z) = <m_a (z - H + E0)^-1 m_b^+> + <m_b^+ (z + H - E0)^-1 m_a> from the Krylov spaces of the vectors m_b^+|0> and m_a|0>.
   When the sector is small its lowest level is complete, and the result is the mean over it; in a large one the ground state is taken as not degenerate. *)
LehmannGreen[H_, sector_FockSector, modes0_List, opts : OptionsPattern[]] := Module[{sp = sector["Space"], h, block, modes, mu = OptionValue["ChemicalPotential"], energies, states, e0,
    keep, poles = {}, residues = {}},
   If[! PossibleZeroQ[OptionValue["Temperature"]], Message[LehmannGreen::sector]; Return[$Failed]];
   If[sector["Dimension"] == 0, Message[LehmannGreen::empty]; Return[$Failed]];
   modes = modeTerms[LehmannGreen, sp, #] & /@ modes0;
   h = matrixFunction[H];
   block[s_] := block[s] = With[{b = If[MatrixQ[h], SectorBlock[h, s], h[s]]},
      If[MatrixQ[b, NumericQ] && Dimensions[b] == {s["Dimension"], s["Dimension"]}, N[b], Message[LehmannGreen::block, s["Constraints"]]; Throw[$Failed, fwFail]]];
   {energies, states} = LowestStates[block[sector], If[sector["Dimension"] <= $FockDenseLimit, sector["Dimension"], 1]];
   e0 = First[energies]; states = Pick[states, UnitStep[energies - e0 - OptionValue["Tolerance"]], 0];
   Do[Module[{strings = Map[{If[sign == 1, lehmannConj[#[[1]]], #[[1]]], {sign #[[2]]}} &, modes, {2}], targets},
     (* a mode leads to one sector, and the modes that lead to the same one have elements of G between them *)
     targets = Union[targetSector[sector, #[[2]]] & /@ #] & /@ strings;
     Do[If[Length[targets[[a]]] > 1, Message[LehmannGreen::mixed, modes0[[a]]]; Throw[$Failed, fwFail]], {a, Length[targets]}];
     targets = First /@ targets;
     Do[If[to["Dimension"] > 0,
       Module[{members = Flatten[Position[targets, to, {1}, Heads -> False]], operators},
        operators = N[fockOperator[{sector, to}, strings[[#]]]] & /@ members;
        Do[Module[{values, amplitudes, full},
          {values, amplitudes} = krylovLevels[block[to], # . v & /@ operators, OptionValue["Steps"]];
          If[values =!= {},
           (* amplitudes[[level, a]] = <level| m_a^+ |0> or <level| m_a |0> *)
           full = ConstantArray[0., {Length[values], Length[modes]}]; full[[All, members]] = amplitudes;
           poles = Join[poles, sign (values - e0) - mu];
           residues = Join[residues, If[sign == 1, KroneckerProduct[Conjugate[#], #], KroneckerProduct[#, Conjugate[#]]]/Length[states] & /@ full]]], {v, states}]]],
      {to, DeleteDuplicates[targets]}]], {sign, {1, -1}}];
   keep = Flatten[Position[Max[Abs[#]] & /@ residues, x_ /; x > OptionValue["ResidueCutoff"], {1}, Heads -> False]];
   <|"Temperature" -> 0, "GroundEnergy" -> e0 - mu Replace[sector["Constraints"]["N"], All -> 0], "GroundSectors" -> {sector["Constraints"]}, "Degeneracy" -> Length[states],
    "Modes" -> modes0, "Poles" -> poles[[keep]], "Residues" -> residues[[keep]]|>];

(* The levels of the Hermitian matrix h in the Krylov space of some vectors, and the components <level|vector>, by a block Lanczos recursion:
   h q_n = q_(n-1) B_(n-1)^+ + q_n A_n + q_(n+1) B_n, with a block of orthonormal vectors q_n (here the rows) at every step; only two blocks are kept. *)
krylovLevels[h_, {vector_}, steps_] := Module[{norm = Norm[vector], q, old, w, a, b = 0., diagonal = {}, below = {}, scale, values, states},     (* one vector: numbers in place of blocks *)
   If[norm < 10.^-10, Return[{{}, {}}]];
   scale = Max[Abs[h["NonzeroValues"]], 1.]; q = vector/norm; old = 0. q;
   Do[w = h . q - b old; a = Re[Conjugate[q] . w]; AppendTo[diagonal, a]; w = w - a q; b = Norm[w];
    If[n == steps || b < 10.^-9 scale, Break[]];
    AppendTo[below, b]; old = q; q = w/b, {n, steps}];
   {values, states} = Eigensystem[If[below === {}, {diagonal}, DiagonalMatrix[diagonal] + DiagonalMatrix[below, 1] + DiagonalMatrix[below, -1]]];
   {values, norm states[[All, {1}]]}];
krylovLevels[h_, vectors_, steps_] := Module[{q, r, first, old, next, w, a, b = None, diagonal = {}, below = {}, sizes, starts, matrix, values, states, scale},
   {q, first} = orthonormalRows[vectors, 10.^-10];
   If[q === {}, Return[{{}, {}}]];
   scale = Max[Abs[h["NonzeroValues"]], 1.]; old = 0. q;
   Do[w = Transpose[h . Transpose[q]];
    If[b =!= None, w = w - Conjugate[b] . old];
    a = Conjugate[q] . Transpose[w]; a = (a + ConjugateTranspose[a])/2; AppendTo[diagonal, a];
    If[n == steps, Break[]];
    {next, r} = orthonormalRows[w - Transpose[a] . q, 10.^-9 scale];
    If[next === {}, Break[]];                                          (* the space is complete: the levels are exact *)
    b = Transpose[r]; AppendTo[below, b]; old = q; q = next, {n, steps}];
   sizes = Length /@ diagonal; starts = Prepend[Accumulate[sizes], 0];
   matrix = ConstantArray[0., {Last[starts], Last[starts]}];
   Do[matrix[[starts[[n]] + 1 ;; starts[[n + 1]], starts[[n]] + 1 ;; starts[[n + 1]]]] = diagonal[[n]], {n, Length[diagonal]}];
   Do[matrix[[starts[[n + 1]] + 1 ;; starts[[n + 2]], starts[[n]] + 1 ;; starts[[n + 1]]]] = below[[n]];
    matrix[[starts[[n]] + 1 ;; starts[[n + 1]], starts[[n + 1]] + 1 ;; starts[[n + 2]]]] = ConjugateTranspose[below[[n]]], {n, Min[Length[below], Length[diagonal] - 1]}];
   {values, states} = Eigensystem[matrix];
   {Re[values], Conjugate[states[[All, ;; First[sizes]]]] . Transpose[first]}];
(* {q, r} with vectors = r . q and the rows of q orthonormal; the directions that are shorter than the tolerance are left out *)
orthonormalRows[vectors_, tolerance_] := Module[{q = {}, r, v, norm, columns = {}, c1},
   If[Length[vectors] == 1, norm = Norm[First[vectors]]; Return[If[norm < tolerance, {{}, {{}}}, {{First[vectors]/norm}, {{norm}}}], Module]];
   Do[v = x; Do[Do[v = v - (Conjugate[y] . v) y, {y, q}], {2}];           (* twice, for the rounding *)
    norm = Norm[v]; If[norm > tolerance, AppendTo[q, v/norm]], {x, vectors}];
   {q, If[q === {}, {}, vectors . ConjugateTranspose[q]]}];
LehmannGreen::sector = "The Green's function on a sector is that of its ground state: for a temperature give the whole space.";
LehmannGreen::empty = "The sector has no states.";
LehmannGreen::mixed = "The mode `1` leads to several sectors: take a sector without the constraint (\"Sz\" for a mode that mixes the spins).";
SpectralFunction[g_Association, omega_, eta_] := With[{weights = Tr /@ g["Residues"], poles = g["Poles"]},
   If[VectorQ[omega, NumericQ] && VectorQ[poles, NumericQ] && NumericQ[eta],
    (* many frequencies at once: one Lorentzian for each pole *)
    With[{w = N[Re[weights]] N[eta]/Pi, p = N[Re[poles]], e2 = N[eta]^2}, (Total[w/((# - p)^2 + e2)] &) /@ N[omega]],
    Total[Re[weights] (eta/Pi)/((omega - poles)^2 + eta^2)]]];
zeroMatrixQ[x_] := With[{f = Flatten[Normal[x]]}, If[VectorQ[f, NumericQ], Max[Abs[f], 0] < 10^-12, AllTrue[f, PossibleZeroQ]]];
lehmannGreen[H_, sp_FockSpace, modes0_List, opts : OptionsPattern[LehmannGreen]] := Module[{m = sp["Count"], tol = OptionValue[LehmannGreen, {opts}, "Tolerance"], useSz, keys,
    sec, block, eig, E0, gs, deg, spinOf, poles = {}, res = {}, modes = modeIndices[sp, modes0], isMatrix = MatrixQ[H], temp, mu, symbolic},
   If[! posModesOK[LehmannGreen, m, modes], Return[$Failed]];
   (* Sz sectors are used only if H conserves Sz (checked when H is a full-space matrix; a function H must conserve it,
      or be called with "UseSz" -> False) *)
   If[isMatrix && Dimensions[H] =!= {2^m, 2^m}, Message[LehmannGreen::dims, Dimensions[H], 2^m]; Return[$Failed]];
   If[TrueQ[OptionValue[LehmannGreen, {opts}, "UseSz"]] && sp["Shape"][[3]] =!= 2, Message[LehmannGreen::spin]; Return[$Failed]];
   useSz = Which[OptionValue[LehmannGreen, {opts}, "UseSz"] =!= Automatic, TrueQ[OptionValue[LehmannGreen, {opts}, "UseSz"]], sp["Shape"][[3]] =!= 2, False,
     isMatrix, With[{sz = spinZ[sp]}, zeroMatrixQ[H . sz - sz . H]],
     (* a function H: test the sector with N = M/2 and any Sz *)
     True, With[{s = FockSector[sp, "N" -> Floor[m/2]]}, With[{b = H[s]}, MatrixQ[b] && Dimensions[b] == {s["Dimension"], s["Dimension"]} &&
        With[{sz = spinZ[s]}, zeroMatrixQ[b . sz - sz . b]]]]];
   If[useSz && isMatrix && OptionValue[LehmannGreen, {opts}, "UseSz"] === True && With[{sz = spinZ[sp]}, ! zeroMatrixQ[H . sz - sz . H]],
    Message[LehmannGreen::sz]];
   (* a temperature, or a Hamiltonian with symbols: the general sum over the levels of every sector *)
   temp = OptionValue[LehmannGreen, {opts}, "Temperature"];
   If[NumericQ[temp] && ! TrueQ[temp >= 0], Message[LehmannGreen::temp, temp]; Return[$Failed]];
   symbolic = If[isMatrix, ! MatrixQ[H, NumericQ],
     AnyTrue[{FockSector[sp, "N" -> Floor[m/2]], FockSector[sp, "N" -> 1]}, With[{b = H[#]}, MatrixQ[b] && ! MatrixQ[b, NumericQ]] &]];
   mu = OptionValue[LehmannGreen, {opts}, "ChemicalPotential"];
   If[symbolic || ! PossibleZeroQ[temp] || ! NumericQ[mu],
    Return[lehmannLevels[H, isMatrix, sp, modes0, modes, useSz, temp, mu, OptionValue[LehmannGreen, {opts}, "Assumptions"], tol,
      OptionValue[LehmannGreen, {opts}, "ResidueCutoff"], OptionValue[LehmannGreen, {opts}, "N"]]]];
   spinOf[a_] := If[useSz, If[OddQ[a], 1/2, -1/2], 0];
   keys = Flatten[Table[If[useSz, Table[{n, sz}, {sz, -Min[n, m - n]/2, Min[n, m - n]/2}], {{n, All}}],
      {n, If[OptionValue[LehmannGreen, {opts}, "N"] === All, Range[0, m], Flatten[{OptionValue[LehmannGreen, {opts}, "N"]}]]}], 1];
   sec[k_] := sec[k] = FockSector[sp, "N" -> k[[1]], "Sz" -> k[[2]]];
   block[k_] := With[{s = sec[k]}, With[{b = If[isMatrix, SectorBlock[H, s], H[s]]},
      If[MatrixQ[b, NumericQ] && Dimensions[b] == {s["Dimension"], s["Dimension"]}, b,
       Message[LehmannGreen::block, s["Constraints"]]; Throw[$Failed, fwFail]]]];
   eig[k_] := eig[k] = If[sec[k]["Dimension"] == 0, {{}, {}},
      Module[{b = block[k], vals, vecs}, {vals, vecs} = Eigensystem[N@Normal[(b + ConjugateTranspose[b])/2]]; {Re@vals - mu k[[1]], vecs}]];
   E0 = Min[Flatten[eig[#][[1]] & /@ keys]];
   gs = Flatten[Table[{k, i}, {k, keys}, {i, Flatten@Position[eig[k][[1]], e_ /; e < E0 + tol]}], 1];
   deg = Length[gs];
   Do[Module[{k = g[[1]], v = eig[g[[1]]][[2, g[[2]]]], targets},
      (* particle (+1) and hole (-1) excitations, grouped by target sector *)
      Do[With[{n = k[[1]] + pm},
         If[0 <= n <= m,
          targets = GatherBy[modes, If[useSz, k[[2]] + pm spinOf[#], All] &];
          Do[Module[{tk = {n, If[useSz, k[[2]] + pm spinOf[First[grp]], All]}, e1, w1, amp},
             If[sec[tk]["Dimension"] > 0,
              {e1, w1} = eig[tk];
              amp = Conjugate[w1] . Transpose[Table[If[MemberQ[grp, a], ladder[{sec[k], sec[tk]}, {pm a}] . v,
                   ConstantArray[0, sec[tk]["Dimension"]]], {a, modes}]];
              poles = Join[poles, pm (e1 - E0)];
              res = Join[res, Table[If[pm == 1, Outer[Times, Conjugate[amp[[q]]], amp[[q]]], Outer[Times, amp[[q]], Conjugate[amp[[q]]]]]/deg,
                 {q, Length[e1]}]]]], {grp, targets}]]], {pm, {1, -1}}]], {g, gs}];
   With[{keep = Flatten@Position[Max[Abs[#]] & /@ res, x_ /; x > OptionValue[LehmannGreen, {opts}, "ResidueCutoff"]]},
    <|"Temperature" -> 0, "GroundEnergy" -> E0, "GroundSectors" -> Union[gs[[All, 1]]], "Degeneracy" -> deg, "Modes" -> modes0,
      "Poles" -> poles[[keep]], "Residues" -> res[[keep]]|>]];

(* The general Lehmann sum, at any temperature and for matrices with symbols:
     G_ab(z) = Sum_{n, m} (w_n + w_m) <n|c_a|m> <m|c_b^dagger|n> / (z - (E_m - E_n)),
   n in a sector and m in the sector with one particle more, w the weight of a state: e^(-E/T)/Z over the whole Fock space
   (or over the particle numbers of "N"), and at T = 0 the average over the ground multiplet. The states are grouped in
   levels: a pole for each difference of two levels, its residue (w_L + w_L') Tr[P_L c_a P_L' c_b^dagger], P the projectors
   on the levels, so that degenerate eigenvectors need no orthogonalisation and the residues of a symbolic matrix are
   rational in its eigenvalues. Symbols are real (as for Dagger); a matrix of numbers goes through its eigenvectors. *)
lehmannConj[x_] := x /. Complex[u_, v_] :> Complex[u, -v];
lehmannZeroQ[x_] := If[NumericQ[x], Abs[x] < 10^-9, PossibleZeroQ[x]];
lehmannDecompose[b_, exact_, shift_, assum_, tol_] :=
  If[! exact,
   Module[{vals, vecs, o, groups},
    {vals, vecs} = Eigensystem[N[Normal[(b + ConjugateTranspose[b])/2]]]; vals = Re[vals]; o = Ordering[vals]; vals = vals[[o]]; vecs = vecs[[o]];
    groups = Split[Range[Length[vals]], Abs[vals[[#1]] - vals[[#2]]] <= tol &];
    <|"Numeric" -> True, "Energies" -> (Mean[vals[[#]]] + shift & /@ groups), "Mult" -> (Length /@ groups), "Vectors" -> vecs, "Groups" -> groups|>],
   Module[{vals, vecs, groups = {}, q},
    {vals, vecs} = Eigensystem[Normal[b]]; vals = Simplify[vals, assum];
    Do[q = FirstPosition[groups, g_List /; lehmannZeroQ[Simplify[vals[[First[g]]] - vals[[i]], assum]], None, {1}, Heads -> False];
     If[q === None, AppendTo[groups, {i}], groups[[First[q]]] = Append[groups[[First[q]]], i]], {i, Length[vals]}];
    <|"Numeric" -> False, "Energies" -> (Simplify[vals[[First[#]]] + shift, assum] & /@ groups), "Mult" -> (Length /@ groups),
      "Projectors" -> (With[{v = vecs[[#]]}, Simplify[Transpose[v] . Inverse[lehmannConj[v] . Transpose[v]] . lehmannConj[v], assum]] & /@ groups)|>]];
lehmannProjector[d_, i_] := If[d["Numeric"], With[{v = d["Vectors"][[d["Groups"][[i]]]]}, Transpose[v] . Conjugate[v]], d["Projectors"][[i]]];
(* a <= b for every value of the symbols allowed by the assumptions *)
lehmannLessEqual[a_, b_, assum_] :=
  With[{d = Simplify[b - a, assum]},
   Which[NumericQ[d], d >= -10^-9,
    TrueQ[Simplify[d >= 0, assum]], True,
    True, With[{vars = Union[Cases[{d, assum}, x_Symbol /; ! NumericQ[x] && Context[x] =!= "System`", {0, Infinity}]]},
      TrueQ[Quiet[Resolve[ForAll[vars, assum, d >= 0], Reals]]]]]];
lehmannLevels[H_, isMatrix_, sp_, modes0_, modes_, useSz_, temp_, mu_, assum_, tol_, cutoff_, nOpt_] :=
  Module[{m = sp["Count"], zeroT = PossibleZeroQ[temp], keysOf, weighted, sec, block, dec, spinOf, all, energies, E0 = Missing["NotAvailable"],
    groundKeys = {}, deg = Missing["NotAvailable"], ref = 0, Z = 1, weight, entries = {}, numericPoles, free = Missing["NotAvailable"], exact},
   spinOf[a_] := If[useSz, If[OddQ[a], 1/2, -1/2], 0];
   keysOf[n_] := If[useSz, Table[{n, sz}, {sz, -Min[n, m - n]/2, Min[n, m - n]/2}], {{n, All}}];
   sec[k_] := sec[k] = FockSector[sp, "N" -> k[[1]], "Sz" -> k[[2]]];
   block[k_] := block[k] = With[{s = sec[k]}, With[{b = If[isMatrix, SectorBlock[H, s], H[s]]},
      If[MatrixQ[b] && Dimensions[b] == {s["Dimension"], s["Dimension"]}, b, Message[LehmannGreen::block, s["Constraints"]]; Throw[$Failed, fwFail]]]];
   (* with symbols anywhere, every block is diagonalised exactly (a block of numbers too: no machine numbers in the result) *)
   exact = ! AllTrue[Select[Flatten[keysOf /@ Range[0, m], 1], sec[#]["Dimension"] > 0 &], MatrixQ[block[#], NumericQ] &];
   dec[k_] := dec[k] = lehmannDecompose[block[k], exact, -mu k[[1]], assum, tol];
   (* the sectors that carry weight, and the energies of their levels *)
   weighted = Select[Flatten[keysOf /@ If[nOpt === All, Range[0, m], Flatten[{nOpt}]], 1], sec[#]["Dimension"] > 0 &];
   all = Flatten[Table[{k, i}, {k, weighted}, {i, Length[dec[k]["Energies"]]}], 1];
   energies = dec[#[[1]]]["Energies"][[#[[2]]]] & /@ all;
   If[zeroT || VectorQ[energies, NumericQ],
    (* the ground level: the lowest energy, for every value of the symbols that the assumptions allow *)
    E0 = If[VectorQ[energies, NumericQ], Min[energies],
      SelectFirst[DeleteDuplicates[energies, lehmannZeroQ[Simplify[#1 - #2, assum]] &],
       Function[e, AllTrue[energies, lehmannLessEqual[e, #, assum] &]], None]];
    If[E0 === None, Message[LehmannGreen::ground]; Throw[$Failed, fwFail]];
    groundKeys = Pick[all, lehmannZeroQ[Simplify[# - E0, assum]] & /@ energies];
    deg = Total[dec[#[[1]]]["Mult"][[#[[2]]]] & /@ groundKeys]];
   If[zeroT,
    weight[k_, i_] := If[MemberQ[groundKeys, {k, i}], 1/deg, 0],
    If[VectorQ[energies, NumericQ] && NumericQ[temp], ref = E0];
    Z = Quiet[Total[MapThread[#2 Exp[-(#1 - ref)/temp] &, {energies, dec[#[[1]]]["Mult"][[#[[2]]]] & /@ all}]], General::munfl];
    free = ref - temp Log[Z];
    weight[k_, i_] := If[MemberQ[weighted, k], Quiet[Exp[-(dec[k]["Energies"][[i]] - ref)/temp], General::munfl]/Z, 0]];
   (* every sector and the one with a particle more, created by the modes of one spin *)
   Do[If[sec[k]["Dimension"] > 0 && k[[1]] < m,
     Do[Module[{tk = {k[[1]] + 1, If[useSz, k[[2]] + spinOf[First[grp]], All]}, d0, d1, cd, amp, w, r},
        If[sec[tk]["Dimension"] > 0 && (MemberQ[weighted, k] || MemberQ[weighted, tk]),
         d0 = dec[k]; d1 = dec[tk];
         cd = Table[If[MemberQ[grp, a], ladder[{sec[k], sec[tk]}, {a}], None], {a, modes}];
         If[d0["Numeric"] && d1["Numeric"],
          amp = Table[If[x === None, None, Conjugate[d1["Vectors"]] . (x . Transpose[d0["Vectors"]])], {x, cd}],
          cd = Replace[cd, x : Except[None] :> Normal[x], {1}]];
         Do[w = weight[k, i] + weight[tk, j];
          If[! (NumericQ[w] && Abs[w] <= cutoff),
           r = If[d0["Numeric"] && d1["Numeric"],
             With[{gi = d0["Groups"][[i]], gj = d1["Groups"][[j]]},
              Table[If[amp[[p]] === None || amp[[q]] === None, 0, Total[Conjugate[amp[[p]][[gj, gi]]] amp[[q]][[gj, gi]], 2]],
               {p, Length[modes]}, {q, Length[modes]}]],
             With[{p0 = lehmannProjector[d0, i], p1 = lehmannProjector[d1, j]},
              Table[If[cd[[p]] === None || cd[[q]] === None, 0, Tr[p0 . Transpose[cd[[p]]] . p1 . cd[[q]]]], {p, Length[modes]}, {q, Length[modes]}]]];
           AppendTo[entries, {d1["Energies"][[j]] - d0["Energies"][[i]], w r}]],
          {i, Length[d0["Energies"]]}, {j, Length[d1["Energies"]]}]]], {grp, GatherBy[modes, spinOf]}]],
    {k, Flatten[keysOf /@ Range[0, m - 1], 1]}];
   (* one pole for each energy difference; the residues that vanish are dropped *)
   numericPoles = VectorQ[entries[[All, 1]], NumericQ];
   entries = If[numericPoles,
     {Mean[#[[All, 1]]], Total[#[[All, 2]]]} & /@ Split[SortBy[entries, First], Abs[#1[[1]] - #2[[1]]] <= tol &],
     {Simplify[#[[1, 1]], assum], Total[#[[All, 2]]]} & /@ Gather[entries, lehmannZeroQ[Simplify[#1[[1]] - #2[[1]], assum]] &]];
   entries = Map[{#[[1]], If[MatrixQ[#[[2]], NumericQ], #[[2]], Simplify[#[[2]], assum]]} &, entries];
   entries = Select[entries, If[MatrixQ[#[[2]], NumericQ], Max[Abs[#[[2]]]] > cutoff, ! AllTrue[Flatten[#[[2]]], PossibleZeroQ]] &];
   DeleteMissing[<|"Temperature" -> temp, "GroundEnergy" -> E0, "GroundSectors" -> If[groundKeys === {}, Missing[], Union[groundKeys[[All, 1]]]],
     "Degeneracy" -> deg, "GrandPotential" -> free, "Modes" -> modes0, "Poles" -> entries[[All, 1]], "Residues" -> entries[[All, 2]]|>]];

(* The levels of H on the whole Fock space, sector by sector: {N, energy, multiplicity}; then
   Z = Tr e^(-(H - mu N)/T) = Sum g e^(-(E - mu N)/T), the particle number being fixed in each sector *)
levelEnergies[b_, exact_, assum_, tol_] :=
  If[! exact,
   With[{v = Sort[Re[Eigenvalues[N[Normal[(b + ConjugateTranspose[b])/2]]]]]}, {Mean[#], Length[#]} & /@ Split[v, Abs[#1 - #2] <= tol &]],
   With[{v = Simplify[Eigenvalues[Normal[b]], assum]}, {First[#], Length[#]} & /@ Gather[v, lehmannZeroQ[Simplify[#1 - #2, assum]] &]]];
thermalLevels[head_, H0_, sp_, opts_List] :=
  Module[{H = If[MatrixQ[H0] || MatchQ[H0, _Function | _Symbol], H0, With[{e = H0}, FockMatrix[e, #] &]], m = sp["Count"], isMatrix, useSz, keysOf, keys,
    sec, block, exact, assum = OptionValue[head, opts, "Assumptions"], tol = OptionValue[head, opts, "Tolerance"], nOpt = OptionValue[head, opts, "N"]},
   isMatrix = MatrixQ[H];
   If[isMatrix && Dimensions[H] =!= {2^m, 2^m}, Message[LehmannGreen::dims, Dimensions[H], 2^m]; Throw[$Failed, fwFail]];
   useSz = With[{o = OptionValue[head, opts, "UseSz"]},
     Which[sp["Shape"][[3]] =!= 2, False, o =!= Automatic, TrueQ[o],
      isMatrix, With[{sz = spinZ[sp]}, zeroMatrixQ[H . sz - sz . H]],
      True, With[{s = FockSector[sp, "N" -> Floor[m/2]]}, With[{b = H[s], sz = spinZ[s]}, MatrixQ[b] && zeroMatrixQ[b . sz - sz . b]]]]];
   keysOf[n_] := If[useSz, Table[{n, sz}, {sz, -Min[n, m - n]/2, Min[n, m - n]/2}], {{n, All}}];
   sec[k_] := sec[k] = FockSector[sp, "N" -> k[[1]], "Sz" -> k[[2]]];
   keys = Select[Flatten[keysOf /@ If[nOpt === All, Range[0, m], Flatten[{nOpt}]], 1], sec[#]["Dimension"] > 0 &];
   block[k_] := block[k] = With[{s = sec[k]}, With[{b = If[isMatrix, SectorBlock[H, s], H[s]]},
      If[MatrixQ[b] && Dimensions[b] == {s["Dimension"], s["Dimension"]}, b, Message[LehmannGreen::block, s["Constraints"]]; Throw[$Failed, fwFail]]]];
   exact = ! AllTrue[keys, MatrixQ[block[#], NumericQ] &];
   Flatten[Table[Prepend[#, k[[1]]] & /@ levelEnergies[block[k], exact, assum, tol], {k, keys}], 1]];
Options[PartitionFunction] = {"Assumptions" :> $Assumptions, "Tolerance" -> 10^-9, "N" -> All, "UseSz" -> Automatic};
Options[GrandPotential] = Options[PartitionFunction];
PartitionFunction[H_, sp_FockSpace, temp_, opts : OptionsPattern[]] := PartitionFunction[H, sp, temp, 0, opts];
PartitionFunction[H_, sp_FockSpace, temp_, mu : Except[_Rule | _RuleDelayed], opts : OptionsPattern[]] :=
  If[PossibleZeroQ[temp], Message[PartitionFunction::temp]; $Failed,
   Total[#[[3]] Exp[-(#[[2]] - mu #[[1]])/temp] & /@ thermalLevels[PartitionFunction, H, sp, {opts}]]];
GrandPotential[H_, sp_FockSpace, temp_, opts : OptionsPattern[]] := GrandPotential[H, sp, temp, 0, opts];
GrandPotential[H_, sp_FockSpace, temp_, mu : Except[_Rule | _RuleDelayed], opts : OptionsPattern[]] :=
  Module[{lv = thermalLevels[GrandPotential, H, sp, {opts}], x},
   x = #[[2]] - mu #[[1]] & /@ lv;
   Which[
    (* numbers: the lowest level taken out of the sum, so that a low temperature does not overflow *)
    VectorQ[x, NumericQ] && NumericQ[temp],
    With[{ref = Min[x]}, If[PossibleZeroQ[temp], ref, ref - temp Log[Quiet[Total[lv[[All, 3]] Exp[-(x - ref)/temp]], General::munfl]]]],
    PossibleZeroQ[temp], Message[PartitionFunction::temp]; $Failed,
    True, -temp Log[Total[lv[[All, 3]] Exp[-x/temp]]]]];
PartitionFunction::temp = "At zero temperature the partition function is not defined; with numbers, GrandPotential gives the ground-state value of H - \[Mu] N.";
LehmannGreen::ground = "The ground state of a Hamiltonian with symbols depends on their values: give \"Assumptions\" that rank its levels (as t > 0 && U > 0), or a temperature.";
LehmannGreen::temp = "The temperature `1` is neither zero, nor a positive number, nor a symbol.";
LehmannGreen::dims = "H has dimensions `1`; the space has dimension `2`.";
LehmannGreen::spin = "\"UseSz\" -> True needs exactly two spins.";
LehmannGreen::block = "H does not give a numerical square matrix on the sector `1`.";
LehmannGreen::sz = "\"UseSz\" -> True, but H does not conserve Sz: the result is wrong.";
GreenMatrix[g_Association, z_] := Total[MapThread[#2/(z - #1) &, {g["Poles"], g["Residues"]}]];

(* ================================================================= effective Hamiltonians ================================================ *)
(* H = U h + V, with h diagonal in the occupations. P: the states of the lowest level e0 of h, among those with the given number of electrons; Q: the others.
   The wave operator Omega = P + w, with w from P to Q, solves the equation of Bloch, [Omega, U h] = V Omega - Omega P V Omega, order by order in V:
       w_k = -(U (h - e0))^-1 (V_QP delta_k1 + V_QQ w_(k-1) - Sum_(j<k) w_j v_(k-j)),   v_1 = V_PP,  v_m = V_PQ w_(m-1).
   P H Omega is not Hermitian; with M = Omega^+ Omega = 1 + w^+ w, the Hermitian form M^(1/2) (P H Omega) M^(-1/2) (des Cloizeaux) is that of the
   canonical transformation e^S with S between P and Q only. Everything is exact. U counts the orders: the term of order k has 1/U^(k-1). *)
Options[SchriefferWolff] = {"N" -> Automatic, "Matrix" -> False};
SchriefferWolff[H : Except[_List], U_ /; ! NumericQ[U] && ! ListQ[U], order : (_Integer?Positive | {_Integer?Positive}), opts : OptionsPattern[]] :=
  Module[{space = clusterOf[{H}], terms, large, small, electrons, n = First[Flatten[{order}]], spinRotations, sector, h, low, high, scale, blocks, orders, total},
   terms = fockTerms[space, H];
   If[AnyTrue[terms, opDeltaN[#[[2]]] =!= 0 &], Message[SchriefferWolff::number]; Return[$Failed]];
   If[! FreeQ[terms[[All, 1]], _Real], Message[SchriefferWolff::exact]; Return[$Failed]];
   large = DeleteCases[{Coefficient[#1, U, 1], #2} & @@@ terms, {0, _}];
   small = DeleteCases[{#1 /. U -> 0, #2} & @@@ terms, {0, _}];
   If[large === {} || small === {} || ! VectorQ[large[[All, 1]], NumericQ] || ! AllTrue[terms, PossibleZeroQ[Expand[#[[1]] - (#[[1]] /. U -> 0) - U Coefficient[#[[1]], U, 1]]] &],
    Message[SchriefferWolff::large, U]; Return[$Failed]];
   electrons = Replace[OptionValue["N"], Automatic -> space["Shape"][[1]]];
   (* with the symmetry under spin rotations, the states with the smallest S^z are enough: every multiplet has one *)
   spinRotations = space["Shape"][[2 ;;]] === {1, 2} && spinRotationsQ[space, electrons, small] && spinRotationsQ[space, electrons, large];
   sector = If[spinRotations, FockSector[space, "N" -> electrons, "Sz" -> Mod[electrons, 2]/2], FockSector[space, "N" -> electrons]];
   If[! FockSectorQ[sector] || sector["Dimension"] == 0, Message[SchriefferWolff::electrons, electrons, space["Count"]]; Return[$Failed]];
   h = fockOperator[{sector, sector}, large];
   If[! AllTrue[h["NonzeroPositions"], #[[1]] == #[[2]] &], Message[SchriefferWolff::diagonal, U]; Return[$Failed]];
   h = Normal[Diagonal[h]]; low = Flatten[Position[h, Min[h]]]; high = Complement[Range[Length[h]], low];
   (* a single symbol in front of all the hopping is taken out: the matrices are then of numbers *)
   scale = commonFactor[small[[All, 1]]];
   blocks = fockOperator[{sector, sector}, {#1/scale, #2} & @@@ small];
   orders = blochOrders[Normal[blocks[[low, low]]], blocks[[high, high]], Normal[blocks[[high, low]]], Normal[blocks[[low, high]]], 1/(h[[high]] - Min[h]), n];
   orders = MapIndexed[scale^First[#2]/U^(First[#2] - 1) #1 &, orders];
   If[ListQ[order], orders = {Last[orders]}, orders[[1]] = orders[[1]] + U Min[h] IdentityMatrix[Length[low]]];
   total = Total[orders];
   Which[
    TrueQ[OptionValue["Matrix"]], {Map[effectiveCoefficient, total, {2}], OccupationBasis[sector][[low]]},
    ! AllTrue[OccupationBasis[sector][[low]], AllTrue[Total[Partition[#, space["Count"]/space["Shape"][[1]]], {2}], # == 1 &] &], Message[SchriefferWolff::spins, U]; $Failed,
    spinRotations, spinInvariants[total, sector, low, space["Sites"], 1 + n (Max[Length[Union[Ceiling[Abs[#[[2]]]/2]]] & /@ small] - 1)],
    True, localStrings[total, OccupationBasis[sector][[low]], space]]];

(* The general case: a large part H0 diagonal in the occupations, a perturbation V, and the states at low energy, those on which the projector is 1, all with
   the same energy of H0. The whole Fock space of the cluster is used, so that the result holds for every number of electrons that the projector allows; the
   other states count only if V, applied any number of times, reaches them from those chosen. *)
SchriefferWolff[{H0_, V_}, projector_, order : (_Integer?Positive | {_Integer?Positive}), opts : OptionsPattern[]] :=
  Module[{space = If[FockSectorQ[projector], projector["Space"], clusterOf[{H0, V, projector}]], sector, h, p, low, high, e0, gaps, v, orders, total, states, n = First[Flatten[{order}]]},
   sector = FockSector[space]; If[! FockSectorQ[sector], Return[$Failed]];
   {h, p} = fockOperator[{sector, sector}, fockTerms[space, #]] & /@ {H0, If[FockSectorQ[projector], 0, projector]};
   If[! AllTrue[Join[h["NonzeroPositions"], p["NonzeroPositions"]], #[[1]] == #[[2]] &], Message[SchriefferWolff::diagonal, "{H0, projector}"]; Return[$Failed]];
   {h, p} = Normal[Diagonal[#]] & /@ {h, p}; low = If[FockSectorQ[projector], projector["Indices"] + 1, Flatten[Position[p, 1]]];
   If[low === {} || ! SubsetQ[{0, 1}, Union[p]], Message[SchriefferWolff::projector]; Return[$Failed]];
   v = fockOperator[{sector, sector}, fockTerms[space, V]];
   high = Complement[reachedStates[v, low], low];
   e0 = h[[First[low]]];
   If[! AllTrue[h[[low]] - e0, PossibleZeroQ], Message[SchriefferWolff::level]; Return[$Failed]];
   gaps = Expand[h[[high]] - e0];
   If[AnyTrue[gaps, PossibleZeroQ], Message[SchriefferWolff::gap]; Return[$Failed]];
   orders = blochOrders[Normal[v[[low, low]]], v[[high, high]], Normal[v[[high, low]]], Normal[v[[low, high]]], 1/gaps, n];
   total = If[ListQ[order], Last[orders], Total[orders] + e0 IdentityMatrix[Length[low]]]; states = OccupationBasis[sector][[low]];
   If[TrueQ[OptionValue["Matrix"]], {Map[effectiveCoefficient, total, {2}], states}, localStrings[total, states, space]]];

(* the space of the modes on which the operators act, each of them read by itself: c[i, s] with spin 1/2, c[i], c[i, f] with any flavours, c[i, o, s] *)
clusterOf[list_List] := Module[{modes, labels},
   modes = Union[Cases[ToLadderBasis /@ Union[Cases[list, FermiWick`Private`$opPattern, {0, Infinity}]], (c | cDag)[l__] :> {l}, {0, Infinity}]];
   labels = If[SameQ @@ Length /@ modes && modes =!= {}, Union /@ Transpose[modes], {}];
   Switch[Length[labels],
    1, FockSpace[labels[[1]], "Spins" -> None],
    2, FockSpace[labels[[1]], "Spins" -> If[SubsetQ[$Spins, labels[[2]]], $Spins, labels[[2]]]],
    3, FockSpace[labels[[1]], "Orbitals" -> labels[[2]], "Spins" -> If[SubsetQ[$Spins, labels[[3]]], $Spins, labels[[3]]]],
    _, Message[SchriefferWolff::modes]; Throw[$Failed, fwFail]]];
(* the states that V joins to those chosen, in any number of steps *)
reachedStates[v_, low_] := With[{step = SparseArray[Join[v["NonzeroPositions"], Reverse /@ v["NonzeroPositions"], Transpose[{low, low}]] -> 1, Dimensions[v]]},
   Flatten[Position[FixedPoint[Unitize[# + step . #] &, Normal[SparseArray[List /@ low -> 1, Length[v]]]], 1]]];
(* does a Hermitian operator commute with the spin rotations? With S^z, and with S^+ from every S^z >= 0 (or -1/2) to the next one *)
spinRotationsQ[space_, electrons_, terms_] := AllTrue[terms, opDeltaSz[space, #[[2]]] == 0 &] &&
   AllTrue[Range[-Mod[electrons, 2]/2, Min[electrons, space["Count"] - electrons]/2 - 1], Function[sz,
     Module[{from = FockSector[space, "N" -> electrons, "Sz" -> sz], to = FockSector[space, "N" -> electrons, "Sz" -> sz + 1], raise},
      raise = fockOperator[{from, to}, Table[{1, {a, -(a + 1)}}, {a, 1, space["Count"], 2}]];
      AllTrue[(fockOperator[{to, to}, terms] . raise - raise . fockOperator[{from, from}, terms])["NonzeroValues"], PossibleZeroQ[Expand[#]] &]]]];
commonFactor[coefficients_] := With[{f = DeleteDuplicates[Replace[coefficients, {_?NumericQ x_ :> x, _?NumericQ -> 1}, {1}]]}, If[Length[f] == 1, First[f], 1]];

(* the orders 1 ... n of the effective Hamiltonian, from the blocks of V and the vector 1/(h - e0) of the states of Q *)
blochOrders[vpp_, _, _, _, {}, n_] := PadRight[{vpp}, n, {0 vpp}];                        (* no other states: nothing to eliminate *)
blochOrders[vpp_, vqq_, vqp_, vpq_, inverse_, n_] := Module[{w, v, norm, root, inverseRoot, one = IdentityMatrix[Length[vpp]], none = 0 vpp},
   v[1] = vpp; v[m_] := v[m] = Expand[vpq . w[m - 1]];
   w[1] = -inverse vqp;
   Do[w[k] = Expand[-inverse (vqq . w[k - 1] - Sum[w[j] . v[k - j], {j, k - 1}])], {k, 2, n - 1}];
   norm[k_] := norm[k] = If[k < 2, none, Expand[Sum[Transpose[lehmannConj[w[j]]] . w[k - j], {j, k - 1}]]];
   root[0] = inverseRoot[0] = one;                                                      (* M^(1/2) and M^(-1/2), order by order *)
   Do[root[k] = Expand[(norm[k] - Sum[root[j] . root[k - j], {j, k - 1}])/2];
    inverseRoot[k] = Expand[-Sum[root[j] . inverseRoot[k - j], {j, k}]], {k, n - 1}];
   Table[Expand[Sum[root[i] . v[k - i - l] . inverseRoot[l], {i, 0, k - 1}, {l, 0, k - 1 - i}]], {k, n}]];

(* A matrix on the spin states that commutes with the spin rotations is a combination of products of S_i.S_j on disjoint pairs, times S_i.(S_j x S_k) if it
   is not real. No term has more than `most` spins. *)
spinInvariants[matrix_, sector_, low_, sites_, most_] := Module[{pair, triple, products, operators, columns, rows, solution, size = Min[Length[sites], most]},
   pair[a_, b_] := pair[a, b] = Normal[FockMatrix[SdotS[a, b], {sector, sector}][[low, low]]];
   triple[a_, b_, d_] := triple[a, b, d] = Normal[FockMatrix[SdotScrossS[a, b, d], {sector, sector}][[low, low]]];
   products = {#, matchings[#]} & /@ Subsets[sites, {2, size, 2}];
   operators = Join[{{}}, Join @@ products[[All, 2]]];
   If[! FreeQ[matrix, _Complex],
    operators = Join[operators, Join @@ Table[Join @@ (Function[t, Prepend[#, t] & /@ matchings[Complement[s, t]]] /@ Subsets[s, {3}]), {s, Subsets[sites, {3, size, 2}]}]]];
   columns = Table[Flatten[Fold[Dot, IdentityMatrix[Length[low]], If[Length[#] == 3, triple @@ #, pair @@ #] & /@ o]], {o, operators}];
   (* among more than four spins with a triple product (and more than six without) the products are not independent: the first ones are kept *)
   With[{independent = independentRows[columns]}, columns = columns[[independent]]; operators = operators[[independent]]];
   rows = independentRows[Transpose[columns]];
   solution = Inverse[Transpose[columns][[rows]]] . Flatten[matrix][[rows]];
   If[! AllTrue[Flatten[matrix] - solution . columns, PossibleZeroQ[Expand[#]] &], Message[SchriefferWolff::form]; Return[$Failed]];
   gathered[effectiveCoefficient /@ solution, Map[If[Length[#] == 3, SdotScrossS @@ #, SdotS @@ #] &, operators, {2}]]];
matchings[{}] = {{}};
matchings[{a_, rest__}] := Join @@ Table[Prepend[#, {a, b}] & /@ matchings[DeleteCases[{rest}, b]], {b, {rest}}];
independentRows[m_] := With[{r = RowReduce[Transpose[m]]}, Flatten[FirstPosition[#, 1, Nothing] & /@ r]];

(* A matrix between states that are all the combinations of some local ones is a sum of products of local operators. Each site has a basis of them, as many as the
   matrices on its states; the coefficients are found one site at a time, from the last one. An operator that changes the parity of the number of electrons
   on a site takes a sign from the electrons of the sites before it: O_1 ** O_2 acts as (O_1 (-1)^N_1) x O_2. *)
localBasis[i_] := With[{oneSpin = Function[s, {1, nOp[i, s], cDag[i, s], c[i, s]}], up = SpinUp, dn = SpinDown}, {      (* for spin 1/2: {states of the site, operators}; a state is {n_up, n_down} *)
   {{{0, 1}, {1, 0}}, {1, SzOp[i], SpOp[i], SmOp[i]}},
   {{{0, 0}, {1, 1}}, {1, nTotOp[i], Bdag[i], B[i]}},
   {{{0, 0}, {1, 0}}, oneSpin[up]}, {{{0, 1}, {1, 1}}, oneSpin[up]}, {{{0, 0}, {0, 1}}, oneSpin[dn]}, {{{1, 0}, {1, 1}}, oneSpin[dn]},
   {{{0, 0}, {0, 1}, {1, 0}}, {1, nTotOp[i], SzOp[i], SpOp[i], SmOp[i], cDag[i, up], cDag[i, dn], c[i, up], c[i, dn]}},
   {{{0, 1}, {1, 0}, {1, 1}}, {1, nTotOp[i], SzOp[i], SpOp[i], SmOp[i], cDag[i, up] ** nOp[i, dn], cDag[i, dn] ** nOp[i, up], nOp[i, dn] ** c[i, up], nOp[i, up] ** c[i, dn]}},
   {{{0, 0}, {0, 1}, {1, 0}, {1, 1}}, {1, nTotOp[i], SzOp[i], DOp[i], SpOp[i], SmOp[i], Bdag[i], B[i], cDag[i, up], cDag[i, dn], c[i, up], c[i, dn],
     cDag[i, up] ** nOp[i, dn], cDag[i, dn] ** nOp[i, up], nOp[i, dn] ** c[i, up], nOp[i, up] ** c[i, dn]}}}];
(* for any other site, and any states: the products that create one of the states and annihilate one of them, independent because each has its own matrix element, and the
   others that it has are between states with more electrons *)
localOperators[single_, states_] := Which[
   Length[states] == 1, {1},                                                            (* one state only: nothing acts on this site *)
   single["Shape"][[2 ;;]] === {1, 2}, SelectFirst[localBasis[single["Sites"][[1]]], First[#] === states &][[2]],
   True, Flatten[Table[productOf[Join[cDag @@@ Pick[single["Modes"], s, 1], Reverse[Pick[single["Modes"], r, 1]]]], {s, states}, {r, states}]]];
oddQ[operator_] := OddQ[Count[operator, _c | _cDag, {0, Infinity}]];
localStrings[matrix_, states_, space_] := Module[{sites = space["Sites"], local, found, bases, terms},
   local = Transpose[Partition[#, space["Count"]/Length[sites]] & /@ states]; found = Union /@ local;
   If[Length[states] != Times @@ (Length /@ found), Message[SchriefferWolff::product]; Return[$Failed]];
   (* the rows of the inverse give the coefficients from the elements of a matrix on the states of a site *)
   bases = Table[With[{single = FockSpace[{sites[[k]]}, "Orbitals" -> space["Orbitals"], "Spins" -> space["Spins"]], positions = 1 + FromDigits[#, 2] & /@ found[[k]]},
      With[{operators = localOperators[single, found[[k]]]},
       {operators, Inverse[Transpose[Flatten[Normal[If[# === 1, IdentityMatrix[single["Dimension"]], FockMatrix[#, {FockSector[single], FockSector[single]}]]][[positions, positions]]] & /@ operators]],
        Total[found[[k]], {2}]}]], {k, Length[sites]}];
   terms = exchanges[{effectiveCoefficient[First[#]], Last[#]} & /@ (creatorsFirst /@ stringsOf[matrix, bases])];
   gathered[terms[[All, 1]], terms[[All, 2]]]];
(* the operators that change the parity stand on different sites and anticommute: those that create go first, as one writes a hopping *)
creatorsFirst[{coefficient_, string_}] := Module[{at = Flatten[Position[string, _?oddQ, {1}, Heads -> False]], order, new = string},
   order = Ordering[Boole[FreeQ[#, _cDag]] & /@ string[[at]]];
   new[[at]] = string[[at[[order]]]];
   at = Flatten[Position[new, _B | _Bdag, {1}, Heads -> False]]; new[[at]] = SortBy[new[[at]], Head[#] === B &];        (* the pairs commute *)
   {coefficient Signature[order], new}];
(* S^z S^z on two sites, with S^+ S^- and S^- S^+ on the same sites, half its coefficient and the same other operators, is an exchange S.S *)
exchanges[terms_] := Module[{all = AssociationThread[terms[[All, 2]], terms[[All, 1]]], flipped, list},
   flipped[string_, {p_, q_}] := {ReplacePart[string, {p -> SpOp @@ string[[p]], q -> SmOp @@ string[[q]]}], ReplacePart[string, {p -> SmOp @@ string[[p]], q -> SpOp @@ string[[q]]}]};
   Do[If[KeyExistsQ[all, string] && AllTrue[flipped[string, at], KeyExistsQ[all, #] && PossibleZeroQ[Expand[2 all[#] - all[string]]] &],
      all[Delete[ReplacePart[string, First[at] -> SdotS @@ (First /@ string[[at]])], Last[at]]] = all[string];
      KeyDropFrom[all, Append[flipped[string, at], string]]],
    {string, Keys[all]}, {at, Subsets[Flatten[Position[string, _SzOp, {1}, Heads -> False]], {2}]}];
   list = KeyValueMap[{#2, #1} &, all];
   If[Length[list] < Length[terms], exchanges[list], list]];                        (* once more: a product of two exchanges *)
stringsOf[m_, {}] := {{m[[1, 1]], {}}};
stringsOf[m_, {before___, {operators_, inverse_, _}}] := Module[{d = Sqrt[Length[operators]], big, parts, sign},
   big = Length[m]/d;
   (* the elements between the states of the last site, for every pair of states of the others *)
   parts = inverse . Table[m[[r ;; ;; d, s ;; ;; d]], {r, d}, {s, d}] ~Flatten~ 1;
   sign = If[{before} === {}, {1}, (-1)^Flatten[Outer[Plus, Sequence @@ ({before}[[All, 3]])]]];
   Join @@ MapThread[Function[{o, part}, With[{rest = Expand[If[oddQ[o], # sign & /@ part, part]]},
       If[AllTrue[Flatten[rest], PossibleZeroQ], {}, {#[[1]], If[o === 1, #[[2]], Append[#[[2]], o]]} & /@ stringsOf[rest, {before}]]]], {operators, parts}]];

(* the sum of the products of operators, those with the same coefficient written together: J (S_1.S_2 + S_2.S_3 + ...) *)
gathered[coefficients_, products_] := With[{terms = Select[Transpose[{coefficients, productOf /@ products}], ! PossibleZeroQ[First[#]] &]},
   Total[#[[1, 1]] Total[#[[All, 2]]] & /@ GatherBy[terms, First]]];
productOf[{}] = 1; productOf[{x_}] := x; productOf[l_List] := NonCommutativeMultiply @@ l;
effectiveCoefficient[x_] := If[FreeQ[x, Complex], Expand[x], Simplify[ExpToTrig[Expand[x]]]];
SchriefferWolff::modes = "The ladder operators must all have the same number of labels: c[i, s], c[i], or c[i, o, s].";
SchriefferWolff::number = "The Hamiltonian must conserve the number of electrons.";
SchriefferWolff::exact = "The Hamiltonian has approximate numbers: write them as fractions, or as symbols to be given a value afterwards.";
SchriefferWolff::large = "The Hamiltonian must be the sum of a part proportional to `1`, with numbers as its other coefficients, and of a part without it.";
SchriefferWolff::electrons = "There are no states with `1` electrons in `2` modes.";
SchriefferWolff::diagonal = "The terms proportional to `1` must be diagonal in the occupations of the modes.";
SchriefferWolff::spins = "The lowest level of the terms proportional to `1` has empty or doubly occupied sites: the effective Hamiltonian is not one of spins. \"Matrix\" -> True gives its matrix.";
SchriefferWolff::projector = "The projector must have the values 0 and 1 on the states of the occupations, and 1 at least on one.";
SchriefferWolff::level = "The states chosen do not have the same energy in the large part of the Hamiltonian: put what splits them in the perturbation.";
SchriefferWolff::gap = "Some of the other states, with the same number of electrons, have the same energy as those chosen in the large part of the Hamiltonian.";
SchriefferWolff::product = "The states chosen are not all the combinations of some states of each site: \"Matrix\" -> True gives the matrix.";
SchriefferWolff::form = "The effective Hamiltonian could not be written with products of spin operators.";

(* ================================================================= argument guards ======================================================== *)
(* Every public function: a failure deep inside (e.g. a sector that cannot be built, a mode that is not in the space) returns
   $Failed from the outermost call, and a call that matches no definition gives a message and $Failed instead of staying
   unevaluated. *)
General::args = "Invalid arguments in `1`. The forms accepted are given by ?`2`.";
FockSpace[args___] /; ! MatchQ[{args}, {_Association} | {_List, OptionsPattern[]}] := (Message[FockSpace::args, {args}]; $Failed);
$fockPublic = {ModeIndex, OccupationBasis, BasisState, StateToKet, FockMatrix, FockExpectation, ReducedDensityMatrix, EntanglementEntropy, ToPauliStrings, FromPauliStrings, SpinSquared, ParticleHoleOperator, TimeReversal, SectorBlock, LowestStates, LehmannGreen, GreenMatrix, PartitionFunction, GrandPotential, SchriefferWolff, SpectralFunction};
Scan[Function[f,
   f[args___] := (Message[f::args, HoldForm[f[args]], f]; $Failed);
   DownValues[f] = Prepend[DownValues[f], HoldPattern[f[args___]] :> Block[{$fwInside = True}, Catch[f[args], fwFail]] /; ! TrueQ[$fwInside]]],
  $fockPublic];

End[];
EndPackage[];
