#!/bin/bash
# 为现有的 1.25 提取入口单独构建与旧 pysam 兼容的 1.9 读取层。
# 参数为已验证的提取入口、Python 环境、旧 HTS 源码目录、新版依赖和新入口，均用绝对路径。
set -euo pipefail
umask 077
src=$(cd "$(dirname "$0")" && pwd -P)
base=$1
e=$2
headers=$3
deps=$4
out=$5
work=$(mktemp -d "/tmp/ad-windows.XXXXXXXX")
cd "$work"
echo "98989d92f06ef184e155d591386d666ae089eba9c7039719b68f40af187ff11f  $headers/cram/cram_io.c" | sha256sum -c -
grep -Fx 'Version: 1.9' "$e/lib/pkgconfig/htslib.pc"
for header in hts.h sam.h cram.h; do cmp "$headers/htslib/$header" "$e/include/htslib/$header"; done
cp "$headers/cram/cram_io.c" .
git apply --no-index --check "$src/cram19.patch"
git apply --no-index "$src/cram19.patch"
sha256sum cram_io.c
"${CC:-gcc}" -O3 -fPIC -march=x86-64-v2 -fno-fast-math -ffp-contract=off \
    -I"$headers" -I"$deps/include" -DHAVE_LIBDEFLATE=1 -c cram_io.c -o cram_io.o
cp "$e/lib/libhts.a" oldpic.a
ar r oldpic.a cram_io.o
"${CC:-gcc}" -shared -Wl,-z,defs,-soname,libhts.so.2 -o libhts.so.2 \
    -Wl,--whole-archive oldpic.a -Wl,--no-whole-archive \
    -L"$deps/lib" -L"$e/lib" -Wl,-rpath,"$deps/lib:$e/lib" -ldeflate -lz -llzma -lbz2 -lpthread -ldl -lm
unset LD_LIBRARY_PATH
ldd ./libhts.so.2 | grep -F "$deps/lib/libdeflate.so.0"
"$e/bin/python" -sB - <<'PY'
import ctypes
from pathlib import Path
hts=Path.cwd()/'libhts.so.2'
library=ctypes.CDLL(str(hts))
library.hts_version.restype=ctypes.c_char_p
assert library.hts_version()==b'1.9'
import pysam
assert {line.split()[-1] for line in open('/proc/self/maps') if '/libhts.so.' in line}=={str(hts)}
PY
mkdir "$out"
cp libhts.so.2 "$out/"
for f in lib adVNTR-Filtering advntr-unmapped caller-revision; do ln -s "$base/$f" "$out/$f"; done
sed "s|^environment=.*$|environment=\"$e\"|" "$src/advntr-private-reader" > "$out/advntr-cpu"
chmod 700 "$out/advntr-cpu"
