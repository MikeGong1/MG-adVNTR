#!/bin/bash
set -euo pipefail
# 先过滤 FLAG，再按连续同名分组。包含同一端缺失质量、并列、
# 两端颠倒、反向、次要比对、补充比对和两端标志同时出现的记录。
python -B - <<'PY'
with open('fixture.fa','w') as f:
    f.write('>chr1\n'+'ACGT'*50+'\n')
rows = [
    ('r1', 133, 'AAAA', '*'), ('r1', 69, 'TTTT', '*'),
    ('ignore', 260, 'GATT', 'IIII'), ('r1', 69, 'ACGT', 'IIII'),
    ('r1', 69, 'GTAC', '!!!!'), ('r1', 133, 'AAAA', '!!!!'),
    ('r1', 4, 'TGGA','*'), ('r1', 197, 'CCTA','IIII'),
    ('rev', 20, 'ACGTNMRWSYKVHDB', 'I'*15), ('ignore2', 2052, 'AGGG', '*'),
    ('r2', 4, 'GATC','!!!!'), ('r2', 4, 'TTTT','IIII'),
    ('r1', 69, 'CCCG','IIII'), ('zero', 4, 'GGGC','*'), ('zero', 4, 'AAGA','*')]
with open('fixture.sam','w') as f:
    f.write('@HD\tVN:1.5\tSO:unsorted\n@SQ\tSN:chr1\tLN:200\n')
    for i, (name,flag,seq,qual) in enumerate(rows):
        # 在同名候选间跨过已比对记录与切片，质量游标仍按原物理序号定位。
        if i == 2:
            for j in range(10008):
                f.write('mapped{}\t0\tchr1\t1\t60\t4M\t*\t0\t0\tACGT\tIIII\n'.format(j))
        f.write('{}\t{}\t*\t0\t0\t*\t*\t0\t0\t{}\t{}\n'.format(name,flag,seq,qual))
PY
samtools faidx fixture.fa
samtools view -C -T fixture.fa -o fixture.cram fixture.sam
samtools bam2fq --reference fixture.fa -f 4 fixture.cram | paste - - - - | sed 's/^@/>/g' | cut -f1-2 | tr '\t' '\n' > original.fa
ADVNTR_CPU_REPORT=1 ./advntr-unmapped fixture.cram fixture.fa > candidate.fa
cmp original.fa candidate.fa
echo "FASTA_COMPARISON_PASS $(wc -c <candidate.fa) bytes"
