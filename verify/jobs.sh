#!/bin/bash
# one job = one sub-box; prints its own final certification line
J=$1; set -- $J
out=jobs/$(echo "$J" | tr ' ' '_').out
[ -s "$out" ] && grep -q "unfinished stack 0" "$out" && exit 0
./km3 $@ 1e-4 2000000000 > "$out" 2>/dev/null
