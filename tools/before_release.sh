#!/bin/bash
# before_release -- the long form of the checks that ctest runs in short. Run from the top of the repository, after a build:
#     tools/before_release.sh <build folder>
# 1. ctest, every test.
# 2. rules_check (tools/rules_check.py) on 300,000 small maps of every kind, eight seeds side by side. ctest runs 6,000.
# Exit status 0 only if all of it passes.
set -u
build=${1:?usage: tools/before_release.sh <build folder>}
here=$(cd "$(dirname "$0")" && pwd)
fail=0
(cd "$build" && ctest -j "$(nproc)" > ctest_before_release.txt 2>&1) || fail=1
tail -3 "$build/ctest_before_release.txt"
kinds=free,levels,plain,zeros,net,biglevels,bigplain,bigzeros,bignet
pids=()
for seed in 101 102 103 104 105 106 107 108; do
  python3 "$here/rules_check.py" "$build/rules_check_dump.exe" $seed 37500 $kinds 2 > "$build/rules_check_$seed.txt" 2>&1 &
  pids+=($!)
done
for p in "${pids[@]}"; do wait "$p" || fail=1; done
grep -h "^RULES-CHECK" "$build"/rules_check_1??.txt | sed -E 's/;.*//'
grep -h "^BAD" "$build"/rules_check_1??.txt | head
[ $fail -eq 0 ] && echo "BEFORE-RELEASE: all passed" || echo "BEFORE-RELEASE: FAILED"
exit $fail
