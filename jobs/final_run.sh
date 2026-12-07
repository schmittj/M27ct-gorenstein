#!/bin/bash
# Frozen end-to-end run for (g,n,r) = (2,7,4).  usage: final_run.sh CODEDIR OUTDIR
# OUTDIR must not exist (no checkpoint from an earlier run is ever reused).
set -euo pipefail
. /userdata/schmittj/g27/env.sh
unset PYTHONOPTIMIZE || true
CODE=$1; OUT=$2
ADM=/userdata/schmittj/g27/admcycles-master
ADM_COMMIT=1e4b71c4d5611508370c86ab0c3ce0bd33999cfe
case "$CODE$OUT" in /*) ;; *) echo "absolute paths required"; exit 1;; esac
[ -e "$CODE/admcycles" ] && { echo "CODEDIR must not contain an admcycles package"; exit 1; }
export G27_ADMCYCLES=$ADM
[ -e "$OUT" ] && { echo "output directory exists; refusing to run"; exit 1; }
mkdir -p $OUT/s1 $OUT/s2 $OUT/s3 $OUT/s4 $OUT/s5
cd $OUT
python $CODE/jobs/manifest.py $CODE $ADM $ADM_COMMIT > manifest.txt
(cd s1 && nice -n 5 python $CODE/jobs/stage1.py $CODE > stage1.log 2>&1)
chmod a-w s1/gens274.pkl s1/orbits274.pkl
ORB=$(sha256sum s1/orbits274.pkl | cut -d' ' -f1)
echo "orbit list sha256 $ORB" >> manifest.txt
check_orb() { [ "$(sha256sum s1/orbits274.pkl | cut -d' ' -f1)" = "$ORB" ] || { echo "orbit list changed"; exit 1; }; }
check_orb
(cd s2 && nice -n 5 python $CODE/jobs/stage2.py $CODE $OUT/s1 56 65521 > stage2.log 2>&1)
check_orb
(cd s4 && nice -n 5 python $CODE/jobs/stage4_verify.py $CODE $OUT/s1 $OUT/s2 12 > stage4.log 2>&1)
check_orb
(cd s3 && nice -n 5 python $CODE/jobs/stage3a.py $CODE $OUT/s1 20 1_8_3 > stage3a.log 2>&1)
check_orb
(cd s3 && nice -n 5 python $CODE/jobs/stage3b.py $CODE $OUT/s1 $OUT/s3 40 > stage3b.log 2>&1)
check_orb
(cd s3 && nice -n 5 python $CODE/jobs/stage3c.py $CODE $OUT/s1 $OUT/s3 15 65521 $OUT/s4/pair_ranks.pkl > stage3c_65521.log 2>&1) &
P1=$!
(cd s3 && nice -n 5 python $CODE/jobs/stage3c.py $CODE $OUT/s1 $OUT/s3 15 65519 $OUT/s4/pair_ranks.pkl > stage3c_65519.log 2>&1) &
P2=$!
wait $P1
wait $P2
check_orb
(cd s5 && nice -n 5 python $CODE/jobs/stage5_orthogonality.py $OUT/s1 $OUT/s2 $OUT/s3 > stage5.log 2>&1)
check_orb
sha256sum s1/gens274.pkl s1/orbits274.pkl s4/pair_ranks.pkl s3/int274.pkl s3/lowgens.pkl >> manifest.txt
# the code and the library must not have changed during the run
python $CODE/jobs/manifest.py $CODE $ADM $ADM_COMMIT > manifest_end.txt
diff <(grep -v "^host" manifest_end.txt) <(head -n $(wc -l < manifest_end.txt) manifest.txt | grep -v "^host")
# explicit targets
grep -qx "CERTIFIED LOWER BOUND 52330 primes 65521 65519 generators 1036115" s4/stage4.log
grep -qx "CERTIFIED UPPER BOUND 52330 prime 65521 generators 1036115" s3/stage3c_65521.log
grep -qx "CERTIFIED UPPER BOUND 52330 prime 65519 generators 1036115" s3/stage3c_65519.log
grep -qx "ALL RELATIONS ORTHOGONAL TO ALL PAIRING ROWS" s5/stage5.log
grep -q "^admcycles DR modules loaded from $(realpath $ADM)/admcycles/DR$" s3/stage3a.log
sha256sum s2/rows/*.pkl s3/types/*.pkl s3/glued/*.pkl | sha256sum | sed "s/-/digest of all row, type and glued files/" >> manifest.txt
echo "FINAL RUN COMPLETE: dim R^4(M_{2,7}^ct) = 52330 = rank of the pairing; manifest sha256 $(sha256sum manifest.txt | cut -d' ' -f1)" > final.log
