#!/bin/sh
# Checks that every command of the documents gives what the documents show, in fresh kernels:
#  - the showcase and the manual: their examples are run again and every output must equal the one in examples/;
#  - the guided tour Examples.wl runs as a script without messages;
#  - the first example of the README gives the formulas printed after its code;
#  - every guide (Documentation/guides/*.md) gives what it shows after each block (Development/check_guides.wl), three pages at a
#    time: a kernel for each, all together, would fill the memory of a small computer.
# The first three run at the same time, each in its own kernel; then the guides.
# Run from anywhere:  sh Development/check_docs.sh      (exit status 0 when everything passes)
cd "$(dirname "$0")/.." || exit 1
status=0
tmp=$(mktemp -d)
SRC=Documentation/examples.wl OUT=$tmp/Documentation math -script Development/run_examples.wl > $tmp/Documentation.log 2>&1 &
{ SRC=Showcase/examples.wl OUT=$tmp/Showcase math -script Development/run_examples.wl > $tmp/Showcase.log 2>&1
  SRC=Showcase/problems.wl OUT=$tmp/Showcase math -script Development/run_examples.wl > $tmp/problems.log 2>&1; } &      # the problems of its first section
math -script Examples.wl > $tmp/tour.log 2>&1 &
{ math -script Development/check_readme.wl > $tmp/readme.log 2>&1; echo $? > $tmp/readme.status; } &
wait
for doc in Showcase Documentation; do
  n=$(ls $doc/examples | wc -l)
  if diff -r -q $doc/examples $tmp/$doc > $tmp/$doc.diff; then echo "ok   $doc: $n files, all as published"
  else echo "FAIL $doc: outputs differ from the published ones:"; sed 's/^/     /' $tmp/$doc.diff; status=1; fi
done
out=$(grep -v '^$' $tmp/tour.log)
if [ -z "$out" ]; then echo "ok   Examples.wl: runs without messages"; else echo "FAIL Examples.wl:"; echo "$out" | head -20; status=1; fi
grep -v '^$' $tmp/readme.log | sed 's/^/     /'; [ "$(cat $tmp/readme.status)" = 0 ] || status=1
export tmp; ls Documentation/guides/*.md | xargs -P 3 -I{} sh -c 'math -script Development/check_guides.wl "{}" > "$tmp/guide_$(basename "{}").log" 2>&1'
for page in Documentation/guides/*.md; do log="$tmp/guide_$(basename "$page").log"; tail -1 "$log" | sed 's/^/     /'
  grep -q '^ok ' "$log" || { grep -v '^$' "$log" | head -20 | sed 's/^/     /'; status=1; }; done
if out=$(python3 Development/check_consistency.py 2>&1); then echo "ok   $out"; else echo "FAIL $out"; status=1; fi
if out=$(python3 Development/make_site.py --check 2>&1); then echo "ok   $out"; else echo "FAIL $out"; status=1; fi
rm -rf $tmp
exit $status
