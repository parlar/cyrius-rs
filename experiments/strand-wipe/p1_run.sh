#!/bin/bash
# P1: base and new build on 115 benchmark BAMs
B=/home/parlar_ai/dev/cyrius-rs/benchmark; S=/home/parlar_ai/cyrius-research/strand-wipe
N=$(ls $B/*_pgx_regions.bam | sed 's#.*/##;s/_pgx_regions.bam//' | grep -vE '^(NA07056|NA21781)$')
for w in base new; do
  echo "$N" | xargs -P 10 -I{} sh -c 'RAYON_NUM_THREADS=2 '$S/bin/$w' -i '$B'/{}_pgx_regions.bam -o '$S/p1/$w' --id {} --countFilePath '$B/count_files' --strand-bias-all --fuzzy-match --changepoint-hybrid --het-check > '$S/p1/$w'/{}.log 2>&1 || echo FAIL {} >> '$S/p1/$w.fail
done
echo done
