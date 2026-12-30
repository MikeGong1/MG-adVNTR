#!/bin/bash
# 在 Slurm 单核运行节点中为多参考 CRAM 另建私有入口，保留原 1.9 安装。
# 依次传入旧入口目录、adVNTR 环境、共享 HTS 前缀、
# 构建共享 HTS 时的依赖前缀、官方 HTSlib 1.25 归档和新入口目录，均为绝对路径。
set -euo pipefail
umask 077
src=$(cd "$(dirname "$0")" && pwd -P)
old=$1
envdir=$2
hts=$3
deps=$4
archive=$5
out=$6
export TMPDIR
TMPDIR=$(mktemp -d "/tmp/ad-hts125.XXXXXXXX")
cd "$TMPDIR"
export PATH="$envdir/bin:$PATH" PYTHONDONTWRITEBYTECODE=1
export REF_CACHE="$TMPDIR/ref/%2s/%2s/%s" XDG_CACHE_HOME="$TMPDIR/cache"
echo "158c271e4e2986bb2dd11283b640edc10c56695b293df77a109ce99480303730  $archive" | sha256sum -c -
tar xjf "$archive"
grep -Fx 'Version: 1.25' "$hts/lib/pkgconfig/htslib.pc"
for header in hts.h sam.h cram.h; do
    cmp "htslib-1.25/htslib/$header" "$hts/include/htslib/$header"
done
"${CXX:-g++}" -O3 -march=x86-64-v2 -std=c++14 -DADVNTR_HTSLIB_125 \
    -Ihtslib-1.25 "$src/unmapped.cpp" "$hts/lib/libhts.a" \
    -L"$hts/lib" -L"$deps/lib" -Wl,-rpath,"$hts/lib:$deps/lib" -Wl,-rpath-link,"$deps/lib" \
    -lpthread -l:libz.so.1 -lm -lbz2 -l:liblzma.so.5 -ldeflate -lcurl -lcrypto -o advntr-unmapped
unset LD_LIBRARY_PATH
ldd ./advntr-unmapped | grep -F "$hts/lib/libdeflate.so.0"
sed "s|^python -B|$envdir/bin/python -B|" "$src/check_unmapped.sh" > check.sh
bash check.sh
"$old/advntr-unmapped" fixture.cram fixture.fa > baseline.fa
cmp baseline.fa candidate.fa
mkdir "$out"
cp advntr-unmapped "$out/"
for f in lib adVNTR-Filtering; do ln -s "$old/$f" "$out/$f"; done
ln -s "$old/revision" "$out/caller-revision"
sed "s|^environment=.*$|environment=\"$envdir\"|" "$old/advntr-cpu" > "$out/advntr-cpu"
chmod 700 "$out/advntr-cpu"
sha256sum "$out/advntr-unmapped"
