(* Checks the examples of README.md, in one fresh kernel with the paclet of this repository. The blocks of the opening and of the section Examples are run in
   order, and the LaTeX of what each one gives must be the formula printed after it (as GitHub receives it: ^{\ast} for ^*, \\{ for \{; broken in lines
   with aligned if it is long). The block of WickTeX must give the LaTeX that its picture is drawn from (Showcase/examples/wicktex_typeset.tex).
     math -script Development/check_readme.wl            checks
     math -script Development/check_readme.wl --fill     writes the formulas where the page has $$?$$, then checks *)

root = ParentDirectory[DirectoryName[$InputFileName]];
PacletDirectoryLoad[FileNameJoin[{root, "FermiWick"}]];
Needs["FermiWick`"]; Needs["FermiWick`Fock`"];   (* the contexts before the code is parsed *)
readme = Import[FileNameJoin[{root, "README.md"}], "Text", CharacterEncoding -> "UTF8"];
fail = 0;
fill = MemberQ[$CommandLine, "--fill"];
drawn = Import[FileNameJoin[{root, "Showcase", "examples", "wicktex_typeset.tex"}], "Text"];
section = First[StringSplit[readme, "\n## ", 2]] <> "\n\n" <> First[StringCases[readme, "## A first example" ~~ Shortest[x__] ~~ "\n## " :> x]];
(*the code blocks, each with the formula that follows it before the next block (or None)*)
pieces = StringCases[section, RegularExpression["```mathematica\\n([\\s\\S]*?)```"] :> "$1"];
formulas = Map[First[StringCases[#, RegularExpression["^```[\\s\\S]*?```([\\s\\S]*?)(?:```|$)"] :> "$1"], ""] &,
   StringCases[section, RegularExpression["```mathematica[\\s\\S]*?(?=```mathematica|$)"]]];
formulaOf[s_String] := First[StringCases[s, RegularExpression["\\$\\$([^$]+)\\$\\$"] :> "$1"], None];
fromGitHub[f_String] := StringReplace[f, {"\\begin{aligned}" -> "", "\\end{aligned}" -> "", "\\\\\\\\" -> "", "&" -> "", "^{\\ast}" -> "^*", "\\\\{" -> "\\{", "\\\\}" -> "\\}", "\\thinspace " -> "\\,"}];
docPost[t_String] := StringReplace[t, {"\\text{Jc}" -> "J_\\chi", "\\left\\{" -> "\\left\\{", ",\\frac" -> ",\\frac"}];
Do[
  With[{code = pieces[[block$]], expected = formulaOf[formulas[[block$]]]},
   Module[{res, got},
    res = Check[ToExpression[code], $Failed];
    If[fill && expected === "?", readme = StringReplace[readme, code <> "```\n\n$$?$$" -> code <> "```\n\n$$" <> StringReplace[docPost[ToTeX[res]], {"^*" -> "^{\\ast}", "\\{" -> "\\\\{", "\\}" -> "\\\\}", "\\," -> "\\thinspace "}] <> "$$"]; Continue[]];
    If[StringContainsQ[code, "WickTeX["], If[res === StringTrim[drawn], Print["ok   block ", block$, ", as its picture"], fail++; Print["FAIL block ", block$, ": its LaTeX is not the one of the picture"]]; Continue[]];
    If[res === $Failed, fail++; Print["FAIL block ", block$, ": messages"],
     If[expected === None, Print["ok   block ", block$, If[MemberQ[{Graphics, Legended}, Head[res]], " (a plot: python3 Development/readme_pictures.py)", " (no formula)"]],
      got = docPost[ToTeX[res]];
      If[StringDelete[got, " "] === StringDelete[fromGitHub[expected], " "], Print["ok   block ", block$],
       fail++; Print["FAIL block ", block$, "\n  README: ", fromGitHub[expected], "\n  gives:  ", got]]]]]],
  {block$, Length[pieces]}];
If[fill, Export[FileNameJoin[{root, "README.md"}], readme, "Text", CharacterEncoding -> "UTF8"]];
Print[If[fail == 0, "README: all blocks give what is shown", "README: " <> ToString[fail] <> " block(s) differ"]];
Exit[If[fail == 0, 0, 1]];
