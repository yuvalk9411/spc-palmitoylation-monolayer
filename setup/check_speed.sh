#!/bin/bash
echo "== CPU (lscpu) =="
lscpu | grep -E "Model name|^CPU\(s\)|Thread\(s\) per core|Core\(s\) per socket|Socket|MHz|Flags" | cut -c1-160 | sed 's/Flags:.*\(avx[0-9a-z_]*\).*/Flags: (has some avx)/'
lscpu | grep -o -E "avx512[a-z_]*|avx2|avx " | sort -u | tr '\n' ' '; echo
echo
echo "== GROMACS build and hardware (from nvt1.log header) =="
grep -E "SIMD instructions|Hardware detected|CPU info|Vendor|Brand|Family|Features|Logical cpus|Physical cores|Hardware threads|Using .*OpenMP|Using .*MPI|GPU|Pinning|pin" build_monolayer/nvt1.log | cut -c1-170 | head -n 25
echo
echo "== Current run speed =="
tr '\r' '\n' < build_monolayer/nvt1_run.out | tail -n 2
date
echo
echo "== WSL memory/CPU limits =="
cat /proc/meminfo | head -n 2
nproc
