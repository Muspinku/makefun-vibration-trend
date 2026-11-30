#!/bin/bash
# Test main.py against the 8 dev cases using the kit's reference checker.
KIT=~/workspace/goals/makefun-token-radar/kits/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08-kit
PY=~/workspace/tools/cpython-3.13.18/python/bin/python3.13
BUILD=~/workspace/goals/makefun-token-radar/builds/vibration-trend
TMP=/tmp/vib-test
rm -rf "$TMP"; mkdir -p "$TMP/in" "$TMP/out"
pass=0; fail=0
for i in 1 2 3 4 5 6 7 8; do
  cp "$KIT/examples/input/dev-$i.in" "$TMP/in/"
  rm -f "$TMP/out/"*
  start=$(date +%s%N)
  MAKEFUN_INPUT_DIR="$TMP/in" MAKEFUN_OUTPUT_DIR="$TMP/out" "$PY" "$BUILD/main.py"
  rc=$?
  end=$(date +%s%N)
  ms=$(( (end-start)/1000000 ))
  rm -f "$TMP/in/dev-$i.in"
  if [ $rc -ne 0 ]; then echo "dev-$i: CRASH rc=$rc"; fail=$((fail+1)); continue; fi
  out=$(cat "$TMP/out/dev-$i.out" 2>/dev/null)
  exp=$(cat "$KIT/examples/reference/dev-$i.out")
  res=$(node "$KIT/examples/reference/checker/main.ts" "$KIT/examples/input/dev-$i.in" "$KIT/examples/reference/dev-$i.out" "$TMP/out/dev-$i.out" 2>&1)
  crc=$?
  if [ $crc -eq 0 ]; then st=PASS; pass=$((pass+1)); else st="FAIL($res)"; fail=$((fail+1)); fi
  echo "dev-$i: $st ${ms}ms got=$out exp=$exp"
done
echo "TOTAL: $pass pass, $fail fail"
