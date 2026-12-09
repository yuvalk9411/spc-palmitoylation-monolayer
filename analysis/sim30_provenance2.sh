#!/bin/bash
cd ~/gromacs_projects/monolayer_benchmark

echo "== title line (line 1) of each start file - often says where it came from =="
for f in sim30_*/rep*_raw.gro sim30_*/rep*_start.gro; do echo "$f : $(head -1 "$f")"; done

echo; echo "== are raw and start identical? are the 3 replicas different? =="
for s in sim30_none sim30_cys sim30_cyspnd; do
  for r in 1 2 3; do
    cmp -s $s/rep${r}_raw.gro $s/rep${r}_start.gro && echo "$s rep$r: raw == start" || echo "$s rep$r: raw differs from start"
  done
  cmp -s $s/rep1_start.gro $s/rep2_start.gro && echo "$s: rep1 == rep2 (!)" || echo "$s: rep1 differs from rep2"
done

echo; echo "== how s1 was set up (velocities, continuation, time step, start time) =="
for s in sim30_none sim30_cys sim30_cyspnd; do
  echo "--- $s/ladder_r1/s1.tpr"
  gmx dump -s $s/ladder_r1/s1.tpr 2>/dev/null | grep -E "^\s*(tinit|delta-t|nsteps|continuation|gen-vel|gen-seed)\s*="
done

echo; echo "== lines in diagnose_full.txt that mention sim30 (with 3 lines around each) =="
grep -n -B3 -A3 -i "sim30" diagnose_full.txt | head -80
