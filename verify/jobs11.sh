#!/bin/bash
J=$1; set -- $J
out=j11/$(echo "$J" | tr ' ' '_').out
[ -s "$out" ] && grep -q "unfinished stack 0" "$out" && exit 0
./km11 $@ 1e-4 2000000000 > "$out" 2> "${out%.out}.err"
