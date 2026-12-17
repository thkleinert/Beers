#!/bin/bash
# usage: lanes.sh <jobsfile> <lane> <nlanes> ; job line: arm|mode|inst|tl
cd ~/run/c461b; i=0
while IFS="|" read arm mode inst tl; do
  [ -z "$inst" ] && continue
  if [ $((i % $3)) -eq $2 ]; then
    out=out/$arm-$mode; mkdir -p $out
    if ! grep -q "^exit" $out/$inst.log 2>/dev/null; then
      E="BEERS_ALLOW_MIP_LP=1 BEERS_PADM_DEBUG=1 BEERS_PADM_SUBSOLVE_TRACE=1"
      [ "$arm" = dev ] && E="BEERS_ALLOW_MIP_LP=1"
      env $E timeout 900 ./$arm/build/bin/beers -i ~/repositories/bobilib/full/$inst -r $mode -t $tl -j 1 -V > $out/$inst.log 2>&1
      echo "exit $?" >> $out/$inst.log
    fi
  fi
  i=$((i+1))
done < $1
touch $1.lane$2.done
